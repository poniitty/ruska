# pair_sample.R: near-coincident Landsat scene pairs of different sensors at sampled points worldwide,
# read straight from the Microsoft Planetary Computer (Landsat Collection 2 Level-2), for the global
# sensor-offset prior of ruska. Only the scenes of candidate pairs are read, and only a small chip
# (default 5 x 5 km) of each; nothing else is downloaded.
#
# Output: one <point_id>.rds per point in the same structure as inst/scripts/pair_extract.R (so
# pair_analyse.R runs on it unchanged) plus the atmospheric QA values of both scenes per pixel
# (OLI qa_aerosol; TM / ETM+ atmos_opacity and cloud_qa; atran for all) and per-pair geometry.
#
# Workflow (interactive, RStudio on Roihu / Puhti):
#   source("pair_sample.R")
#   pts <- sample_pair_points(n = 200, file = "pair_points.csv", workers = 4)   # step 1 (resumable)
#   res <- run_pair_sampling(pts, out_dir = "pairs_global", workers = 4)       # steps 2-5 (resumable)
#   # then pair_analyse.R on out_dir
#
# Needs: terra, sf, rstac (as snowman), future.apply for workers > 1. GDAL signs the Planetary Computer
# URLs itself (/vsicurl?pc_url_signing=yes&pc_collection=...), as in snowman.
#
# All network access goes through ps_search(), ps_read() and ps_point_value(): they are the only
# functions that touch the Planetary Computer.

suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

ps_stac_url <- "https://planetarycomputer.microsoft.com/api/stac/v1/"
ps_band_assets <- c(blue = "blue", green = "green", red = "red", nir = "nir08", swir1 = "swir16", swir2 = "swir22")
ps_qa_assets <- c(qa = "qa_pixel", radsat = "qa_radsat")
ps_atm_assets <- c(qaer = "qa_aerosol", opac = "atmos_opacity", cqa = "cloud_qa", atran = "atran")
ps_clear_codes <- c(5440L, 21824L)   # clear land, low cloud / shadow / snow (/ cirrus) confidence
# Workers single-threaded and spread over the job's CPUs (Roihu sets OMP_NUM_THREADS / OMP_PROC_BIND, so
# plain multisession workers each start 8 OpenMP threads pinned to the same cores): ruska's set_workers()
# and worker_setup() where ruska is installed, else thread variables set to 1 for the workers.
script_plan <- function(workers) {
  if (requireNamespace("ruska", quietly = TRUE)) return(ruska:::set_workers(workers))
  envs <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
            OMP_PROC_BIND = "false", KMP_AFFINITY = "disabled")
  future::plan(future::multisession, workers = workers, rscript_envs = envs)
  function() future::plan(future::sequential)
}
worker_init <- function() {
  if (requireNamespace("ruska", quietly = TRUE)) try(ruska:::worker_setup(), silent = TRUE)
  invisible(NULL)
}

ps_sat_map <- c("landsat-4" = "LT04", "landsat-5" = "LT05", "landsat-7" = "LE07",
                "landsat-8" = "LC08", "landsat-9" = "LC09")

# ---------------------------------------------------------------------------------------------------
# network layer (the only functions that contact the Planetary Computer)
# ---------------------------------------------------------------------------------------------------

# GDAL settings as in snowman (only HTTP retries). Do not set CPL_VSIL_CURL_ALLOWED_EXTENSIONS: GDAL then
# checks the extension of the whole "/vsicurl?pc_url_signing=...&url=..." string and reports every
# signed file as missing ("file does not exist"); the extra settings of an earlier version are cleared.
ps_gdal_setup <- function() {
  Sys.unsetenv(c("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", "GDAL_DISABLE_READDIR_ON_OPEN", "VSI_CACHE"))
  Sys.setenv(GDAL_HTTP_MAX_RETRY = "10", GDAL_HTTP_RETRY_DELAY = "5")
}

# retries: getOption("ps.retries", 6) attempts, waits from getOption("ps.wait", 10) s doubling; the point
# characterisation sets 2 attempts and 2 s, so that a request that always fails costs seconds, not minutes
ps_retry <- function(fun, max_retries = getOption("ps.retries", 6), label = "request") {
  base <- getOption("ps.wait", 10)
  for (i in seq_len(max_retries)) {
    res <- try(fun(), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    if (i == max_retries) stop(label, " failed after ", max_retries, " attempts: ", trimws(as.character(res)))
    Sys.sleep(min(300, base * 2^(i - 1)) * stats::runif(1, 0.75, 1.25))
  }
}

# STAC search; returns a list of features (all pages)
ps_search <- function(collection, bbox, start = "1982-01-01", end = Sys.Date(), limit = 1000,
                      max_retries = getOption("ps.retries", 6)) {
  dt <- paste0(format(as.Date(start), "%Y-%m-%d"), "T00:00:00Z/", format(as.Date(end), "%Y-%m-%d"), "T23:59:59Z")
  it <- ps_retry(function() {
    rstac::stac(ps_stac_url) |>
      rstac::stac_search(collections = collection, bbox = as.numeric(bbox), datetime = dt, limit = limit) |>
      rstac::get_request() |>
      rstac::items_fetch(progress = FALSE)
  }, max_retries = max_retries, label = paste("STAC search", collection))
  it$features
}

ps_vsi <- function(href, collection) {
  paste0("/vsicurl?pc_url_signing=yes&pc_collection=", collection, "&url=", href)
}

# read assets of one feature onto the template grid; returns a matrix (cells x assets), NA where the
# feature has no such asset. Opening a remote file costs ~1.5 s of mostly waiting, so the assets are read
# in parallel (forked processes, getOption("ps.read_cores", 4); 1 = one after another).
ps_read <- function(feature, assets, template, collection = "landsat-c2-l2", method = "near",
                    max_retries = getOption("ps.retries", 4), cores = getOption("ps.read_cores", 4)) {
  out <- matrix(NA_real_, ncell(template), length(assets), dimnames = list(NULL, names(assets)))
  have <- which(assets %in% names(feature$assets))
  if (!length(have)) return(out)
  tdef <- list(ext = as.vector(ext(template)), nrow = nrow(template), ncol = ncol(template), crs = crs(template))
  one <- function(k) {
    tmpl <- rast(ext(tdef$ext), nrows = tdef$nrow, ncols = tdef$ncol, crs = tdef$crs)
    u <- ps_vsi(feature$assets[[assets[[k]]]]$href, collection)
    ps_retry(function() {
      r <- rast(u)
      cut <- ext(project(as.polygons(ext(tmpl), crs = crs(tmpl)), crs(r))) + 2 * res(r)[1]
      r <- crop(r, cut, snap = "out")
      values(project(r, tmpl, method = method), mat = FALSE)
    }, max_retries = max_retries, label = paste("read", assets[[k]]))
  }
  vals <- if (cores > 1 && length(have) > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(have, function(k) tryCatch(one(k), error = function(e) e),
                       mc.cores = min(cores, length(have)), mc.preschedule = FALSE)
  } else lapply(have, function(k) tryCatch(one(k), error = function(e) e))
  for (j in seq_along(have)) {
    v <- vals[[j]]
    if (inherits(v, "error") || is.null(v)) stop(if (inherits(v, "error")) conditionMessage(v) else "parallel read failed")
    out[, have[j]] <- v
  }
  out
}

# value of a raster asset at a lon / lat point (first feature that covers it)
ps_point_value <- function(collection, asset, lon, lat) {
  f <- ps_search(collection, c(lon, lat, lon, lat) + c(-1e-4, -1e-4, 1e-4, 1e-4), "2000-01-01", Sys.Date(), limit = 10)
  if (!length(f)) return(NA_real_)
  for (ft in f) {
    if (!asset %in% names(ft$assets)) next
    v <- ps_retry(function() {
      r <- rast(ps_vsi(ft$assets[[asset]]$href, collection))
      p <- project(vect(cbind(lon, lat), crs = "EPSG:4326"), crs(r))
      extract(r, p)[1, 2]
    }, label = paste("point", collection))
    if (!is.na(v)) return(as.numeric(v))
  }
  NA_real_
}

# ---------------------------------------------------------------------------------------------------
# step 1: points where pairs can exist
# ---------------------------------------------------------------------------------------------------

# rough treeline elevation (m) by absolute latitude, for the "target domain" (open natural landscapes
# above the treeline, tundra); only used to stratify the sample
treeline_m <- function(alat) approx(c(0, 20, 45, 60, 68, 90), c(3800, 3800, 2000, 600, 0, 0), xout = alat, rule = 2)$y

# ESA WorldCover classes: 10 tree, 20 shrub, 30 grass, 40 crop, 50 built, 60 bare / sparse, 70 snow / ice,
# 80 water, 90 wetland, 95 mangrove, 100 moss / lichen
point_domain <- function(wc, elev, lat) {
  open <- wc %in% c(20, 30, 60, 90, 100)
  ifelse(is.na(wc) | wc %in% c(50, 70, 80), "excluded",
         ifelse(open & (abs(lat) >= 60 | (!is.na(elev) & elev >= treeline_m(abs(lat)) - 300)), "target", "other"))
}

# Mountain regions (rough boxes, lon1, lon2, lat1, lat2) for the second candidate stream: uniform random
# points almost never fall above the treeline at low latitudes, so part of the candidates are drawn
# inside these boxes; they are used for the target domain only. Edit freely.
mountain_boxes <- data.frame(
  name = c("Andes north", "Andes central", "Andes south", "East African highlands", "Ethiopian highlands",
           "Himalaya-Tibet", "Pamir-Tien Shan", "New Guinea", "Mexican highlands", "Rockies", "Alps",
           "Caucasus", "Atlas", "Drakensberg-Lesotho", "Southern Alps NZ"),
  lon1 = c(-80, -72, -73, 29, 36, 75, 68, 136, -104, -115, 6, 40, -8, 27, 168),
  lon2 = c(-70, -64, -68, 38, 42, 100, 82, 148, -96, -104, 14, 48, -3, 31, 172),
  lat1 = c(-15, -28, -42, -10, 6, 27, 37, -7, 17, 36, 45.5, 41, 30, -31, -45),
  lat2 = c(8, -15, -28, 2, 15, 37, 44, -3, 21, 45, 47.5, 44, 34, -28, -42))

# band_draw = TRUE: each candidate first draws an absolute-latitude band with equal probability, then a
# position area-uniformly inside it (both hemispheres as far as lat_range allows), so the polar bands get
# as many candidates as the tropics instead of their small share of the Earth's area
candidate_stream <- function(n, lat_range, mountain_share, boxes = mountain_boxes, bands = NULL, band_draw = FALSE) {
  zr <- sin(lat_range * pi / 180)
  lat <- asin(zr[1] + stats::runif(n) * diff(zr)) * 180 / pi
  if (band_draw && !is.null(bands)) {
    nb <- length(bands) - 1
    b <- sample.int(nb, n, replace = TRUE)
    for (k in seq_len(nb)) {
      i <- which(b == k)
      if (!length(i)) next
      # the band's parts in each hemisphere, clipped to lat_range, area-weighted
      parts <- rbind(c(bands[k], bands[k + 1]), c(-bands[k + 1], -bands[k]))
      parts[, 1] <- pmax(parts[, 1], lat_range[1]); parts[, 2] <- pmin(parts[, 2], lat_range[2])
      parts <- parts[parts[, 2] > parts[, 1], , drop = FALSE]
      if (!nrow(parts)) next
      w <- abs(sin(parts[, 2] * pi / 180) - sin(parts[, 1] * pi / 180))
      h <- sample.int(nrow(parts), length(i), replace = TRUE, prob = w)
      z1 <- sin(parts[h, 1] * pi / 180); z2 <- sin(parts[h, 2] * pi / 180)
      lat[i] <- asin(z1 + stats::runif(length(i)) * (z2 - z1)) * 180 / pi
    }
  }
  lon <- stats::runif(n, -180, 180)
  src <- rep("uniform", n)
  m <- stats::runif(n) < mountain_share
  if (any(m)) {
    w <- (boxes$lon2 - boxes$lon1) * abs(sin(boxes$lat2 * pi / 180) - sin(boxes$lat1 * pi / 180))
    b <- sample.int(nrow(boxes), sum(m), replace = TRUE, prob = w)
    lon[m] <- stats::runif(sum(m), boxes$lon1[b], boxes$lon2[b])
    z1 <- sin(boxes$lat1[b] * pi / 180); z2 <- sin(boxes$lat2[b] * pi / 180)
    lat[m] <- asin(z1 + stats::runif(sum(m)) * (z2 - z1)) * 180 / pi
    src[m] <- "mountain"
  }
  data.frame(lon = lon, lat = lat, source = src)
}

characterise_point <- function(lon, lat, path_years = c("2014-01-01", "2015-12-31"), retries = 2, wait = 2,
                               relief = FALSE) {
  ps_gdal_setup()
  op <- options(ps.retries = retries, ps.wait = wait); on.exit(options(op))
  err <- character(0)
  step <- function(label, expr) tryCatch(expr, error = function(e) { err <<- c(err, paste0(label, ": ", conditionMessage(e))); NULL })
  t0 <- Sys.time()
  wc <- step("worldcover", ps_point_value("esa-worldcover", "map", lon, lat))
  row <- data.frame(lon = lon, lat = lat, worldcover = if (is.null(wc)) NA_real_ else wc, elev = NA_real_,
                    n_paths = NA_integer_, error = NA_character_, seconds = NA_real_)
  if (!is.null(wc) && !is.na(wc) && !wc %in% c(70, 80)) {
    el <- step("dem", ps_point_value("cop-dem-glo-30", "data", lon, lat))
    if (!is.null(el)) row$elev <- el
    f <- step("landsat", ps_search("landsat-c2-l2", c(lon, lat, lon, lat) + c(-1e-4, -1e-4, 1e-4, 1e-4),
                                   path_years[1], path_years[2], limit = 200))
    if (!is.null(f)) row$n_paths <- length(unique(vapply(f, function(x) as.integer(x$properties$`landsat:wrs_path`), integer(1))))
    if (relief) {
      # relief (5-95 % elevation range) and share of slopes > 20 deg on the 5 km chip, from a 90 m DEM read
      rl <- step("relief", {
        tm <- chip_template(lon, lat, 5000, reso = 90)
        fd <- ps_search("cop-dem-glo-30", template_bbox_ll(tm), "2000-01-01", Sys.Date(), limit = 5)
        v <- ps_read(fd[[1]], c(elev = "data"), tm, collection = "cop-dem-glo-30", method = "bilinear")[, 1]
        r <- rast(tm, vals = v)
        sl <- values(terrain(r, "slope", unit = "degrees"), mat = FALSE)
        c(diff(stats::quantile(v, c(0.05, 0.95), na.rm = TRUE)), mean(sl > 20, na.rm = TRUE))
      })
      row$relief <- if (is.null(rl)) NA_real_ else unname(rl[1])
      row$steep_share <- if (is.null(rl)) NA_real_ else unname(rl[2])
    }
  }
  if (relief) for (k in c("relief", "steep_share")) if (is.null(row[[k]])) row[[k]] <- NA_real_
  if (length(err)) row$error <- substr(paste(err, collapse = " | "), 1, 500)
  row$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  row
}

# Times each request type on one point and prints what fails (run this first on a new machine):
# diagnose_pair_access(), or with a point of your choice
diagnose_pair_access <- function(lon = 20.85, lat = 69.05) {
  ps_gdal_setup()
  op <- options(ps.retries = 1); on.exit(options(op))
  tm <- function(label, expr) {
    t0 <- Sys.time()
    v <- tryCatch(expr, error = function(e) structure(conditionMessage(e), class = "err"))
    cat(sprintf("%-38s %6.1f s  %s\n", label, as.numeric(difftime(Sys.time(), t0, units = "secs")),
                if (inherits(v, "err")) paste("FAILED:", substr(v, 1, 300)) else "ok"))
    invisible(v)
  }
  bb <- c(lon, lat, lon, lat) + c(-1e-4, -1e-4, 1e-4, 1e-4)
  f1 <- tm("STAC search esa-worldcover", ps_search("esa-worldcover", bb, "2000-01-01", Sys.Date(), limit = 10))
  if (!inherits(f1, "err") && length(f1)) {
    cat("   assets:", paste(names(f1[[1]]$assets), collapse = ", "), "\n")
    tm("open WorldCover COG + read point", ps_point_value("esa-worldcover", "map", lon, lat))
  }
  f2 <- tm("STAC search cop-dem-glo-30", ps_search("cop-dem-glo-30", bb, "2000-01-01", Sys.Date(), limit = 10))
  if (!inherits(f2, "err") && length(f2)) {
    cat("   assets:", paste(names(f2[[1]]$assets), collapse = ", "), "\n")
    tm("open DEM COG + read point", ps_point_value("cop-dem-glo-30", "data", lon, lat))
  }
  f3 <- tm("STAC search landsat 2014-2015", ps_search("landsat-c2-l2", bb, "2014-01-01", "2015-12-31", limit = 200))
  if (!inherits(f3, "err") && length(f3)) {
    cat("   items:", length(f3), " paths:", paste(sort(unique(vapply(f3, function(x) as.integer(x$properties$`landsat:wrs_path`), integer(1)))), collapse = ","), "\n")
    cat("   assets:", paste(names(f3[[1]]$assets), collapse = ", "), "\n")
    tmpl <- chip_template(lon, lat, 1500)
    tm("read 1.5 km chip, red band", ps_read(f3[[1]], c(red = "red"), tmpl))
  }
  invisible(NULL)
}

# Draws random points (uniform on the sphere between lat_range, plus a share mountain_share inside the
# mountain_boxes for the target domain), characterises them (WorldCover
# class, elevation, number of WRS paths covering the point) and selects n points: target_share in the
# target domain, the rest elsewhere, each spread evenly over the absolute-latitude bands (unfilled band
# quotas go to the others). Only points covered by >= min_paths WRS paths are kept (pairs of different
# sensors <= 3 days apart need two adjacent paths). Candidates are appended to `file` as they are
# characterised, so the function can be stopped and rerun.
#
# Global, polar-inclusive set-up (2026-12-13, second sampling round): band_draw = TRUE, finer polar bands,
# lat_range to -80 (ice-free Antarctica: WorldCover bare / moss classes; snow and ice stay excluded),
# relief = TRUE with steep_share of the target points drawn from steep terrain (relief >= min_relief m on
# the 5 km chip), `avoid` = earlier points (data frame with lon, lat) kept >= avoid_km away, and
# id_prefix so that the new files do not clash with earlier ones, e.g.
#   old <- read.csv("pair_points.csv")
#   pts <- sample_pair_points(n = 300, bands = c(0, 15, 30, 45, 55, 62, 68, 74, 90), lat_range = c(-80, 83),
#                             band_draw = TRUE, relief = TRUE, steep_share = 0.5, avoid = old,
#                             id_prefix = "g2_", file = "pair_points2_candidates.csv", seed = 2, workers = 8)
sample_pair_points <- function(n = 200, target_share = 0.6, bands = c(0, 15, 30, 45, 60, 70, 90),
                               lat_range = c(-56, 83), min_paths = 2, max_candidates = 8000, batch = 20,
                               mountain_share = 0.3, file = "pair_points_candidates.csv", seed = 1,
                               workers = 1, verbose = TRUE, band_draw = FALSE, relief = FALSE,
                               steep_share = 0, min_relief = 300, avoid = NULL, avoid_km = 20,
                               id_prefix = "p", band_tries = 250) {
  cand <- if (file.exists(file)) read.csv(file) else NULL
  set.seed(seed)
  # the candidate stream is reproducible: draw all positions up front, continue where the file ends
  cs <- candidate_stream(max_candidates, lat_range, mountain_share, bands = bands, band_draw = band_draw)
  if (!is.null(avoid) && nrow(avoid)) {
    # drop candidates within avoid_km of earlier points (great-circle distance)
    r <- pi / 180
    near <- vapply(seq_len(nrow(cs)), function(i) {
      d <- 6371 * acos(pmin(1, sin(cs$lat[i] * r) * sin(avoid$lat * r) +
                              cos(cs$lat[i] * r) * cos(avoid$lat * r) * cos((cs$lon[i] - avoid$lon) * r)))
      any(d < avoid_km)
    }, logical(1))
    cs <- cs[!near, , drop = FALSE]
  }
  lat_all <- cs$lat; lon_all <- cs$lon
  done <- if (is.null(cand)) 0 else nrow(cand)
  usable <- function(cand) {
    ok <- cand[cand$domain != "excluded" & !is.na(cand$n_paths) & cand$n_paths >= min_paths, ]
    ok[ok$domain == "target" | ok$source == "uniform", ]   # mountain-stream points only for the target domain
  }
  quota <- function(cand) {
    if (is.null(cand)) return(FALSE)
    ok <- usable(cand)
    ok$band <- cut(abs(ok$lat), bands, include.lowest = TRUE)
    nt <- round(n * target_share)
    if (steep_share > 0 && "relief" %in% names(ok)) {
      ns <- round(nt * steep_share)
      steep <- ok$domain == "target" & !is.na(ok$relief) & ok$relief >= min_relief
      if (sum(steep) < ns) return(FALSE)
    }
    # a band counts as filled when it holds its share, or when it has had band_tries candidates (land and sea)
    # and still does not: some bands cannot fill (no "other" domain poleward of 60 degrees, little land at
    # 55-62 S, no WorldCover / DEM over Antarctica), and select_pair_points() gives their quota to the others
    lv <- levels(ok$band)
    tried <- table(factor(cut(abs(cand$lat), bands, include.lowest = TRUE), levels = lv))
    filled <- function(cnt, share) all(cnt >= share | tried >= band_tries)
    tb <- table(factor(ok$band[ok$domain == "target"], levels = lv))
    ob <- table(factor(ok$band[ok$domain == "other"], levels = lv))
    filled(tb, ceiling(nt / length(lv))) && filled(ob, ceiling((n - nt) / length(lv))) &&
      sum(tb) >= nt && sum(ob) >= n - nt
  }
  if (workers > 1) {
    restore <- script_plan(workers)
    on.exit(restore(), add = TRUE)
  }
  max_candidates <- min(max_candidates, nrow(cs))
  while (done < max_candidates && !quota(cand)) {
    idx <- (done + 1):min(done + batch, max_candidates)
    one <- function(i) {
      if (workers > 1) worker_init()
      r <- tryCatch(characterise_point(lon_all[i], lat_all[i], relief = relief),
                    error = function(e) data.frame(lon = lon_all[i], lat = lat_all[i], worldcover = NA, elev = NA,
                                                   n_paths = NA, error = conditionMessage(e), seconds = NA))
      for (k in c("error", "seconds")) if (is.null(r[[k]])) r[[k]] <- NA
      if (verbose && workers == 1)
        message(sprintf("  candidate %d (%.2f, %.2f): class %s, elev %s, paths %s, %s s%s", i, r$lon, r$lat,
                        r$worldcover, round(r$elev), r$n_paths, r$seconds, if (is.na(r$error)) "" else paste0(" | ", r$error)))
      r
    }
    rows <- if (workers > 1) future.apply::future_lapply(idx, one, future.seed = TRUE,
                                                         future.globals = structure(TRUE, add = ls(globalenv())),
                                                         future.packages = c("terra", "sf"))
            else lapply(idx, one)
    rows <- do.call(rbind, rows)
    rows$cand <- idx
    rows$source <- cs$source[idx]
    rows$domain <- point_domain(rows$worldcover, rows$elev, rows$lat)
    write.table(rows, file, sep = ",", row.names = FALSE, col.names = !file.exists(file), append = file.exists(file))
    cand <- rbind(cand, rows)
    done <- max(idx)
    u <- usable(cand)
    message(sprintf("%d candidates: %d land, %d usable (target %d, other %d), %d with errors", done,
                    sum(!is.na(cand$worldcover) & cand$worldcover != 80), nrow(u),
                    sum(u$domain == "target"), sum(u$domain == "other"),
                    if ("error" %in% names(cand)) sum(!is.na(cand$error)) else 0))
    if ("error" %in% names(rows) && mean(!is.na(rows$error)) > 0.5)
      warning("most candidates of this batch failed, e.g.: ", rows$error[!is.na(rows$error)][1],
              "\nRun diagnose_pair_access() to see which request fails.", call. = FALSE, immediate. = TRUE)
  }
  select_pair_points(usable(cand), n, target_share, bands, min_paths, seed, steep_share = steep_share,
                     min_relief = min_relief, id_prefix = id_prefix)
}

select_pair_points <- function(cand, n, target_share, bands, min_paths, seed = 1, steep_share = 0,
                               min_relief = 300, id_prefix = "p") {
  set.seed(seed)
  ok <- cand[cand$domain != "excluded" & !is.na(cand$n_paths) & cand$n_paths >= min_paths, ]
  ok$band <- cut(abs(ok$lat), bands, include.lowest = TRUE)
  pick <- function(d, m) {
    if (!nrow(d) || m <= 0) return(d[0, ])
    sp <- split(d, d$band, drop = TRUE)
    q <- setNames(rep(0, length(sp)), names(sp)); left <- m
    while (left > 0) {                                   # even quotas, the rest to bands that have more
      room <- vapply(names(sp), function(b) nrow(sp[[b]]) - q[[b]], numeric(1))
      if (!any(room > 0)) break
      give <- names(room)[room > 0]
      add <- pmin(room[give], max(1, floor(left / length(give))))
      add <- add[seq_len(min(length(add), left))]
      q[names(add)] <- q[names(add)] + add; left <- m - sum(q)
    }
    do.call(rbind, lapply(names(sp), function(b) sp[[b]][sample.int(nrow(sp[[b]]), q[[b]]), , drop = FALSE]))
  }
  nt <- round(n * target_share)
  tgt <- ok[ok$domain == "target", ]
  if (steep_share > 0 && "relief" %in% names(tgt)) {
    st <- !is.na(tgt$relief) & tgt$relief >= min_relief
    tg1 <- pick(tgt[st, ], round(nt * steep_share))
    tg <- rbind(tg1, pick(tgt[!(rownames(tgt) %in% rownames(tg1)), ], nt - nrow(tg1)))
  } else tg <- pick(tgt, nt)
  ot <- pick(ok[ok$domain == "other", ], n - nrow(tg))
  out <- rbind(tg, ot)
  out$point_id <- sprintf("%s%05d", id_prefix, out$cand)
  rownames(out) <- NULL
  out[, intersect(c("point_id", "lon", "lat", "worldcover", "elev", "n_paths", "relief", "steep_share", "domain",
                    "band", "source"), names(out))]
}

# ---------------------------------------------------------------------------------------------------
# steps 2-4: candidates, chips, terrain
# ---------------------------------------------------------------------------------------------------

sensor_class <- function(satid, date) {
  out <- rep(NA_character_, length(satid))
  out[satid %in% c("LT04", "LT05")] <- "TM"
  out[satid == "LE07"] <- ifelse(date[satid == "LE07"] >= as.Date("2020-01-01"), "ETMd", "ETM")
  out[satid == "LC08"] <- "OLI8"
  out[satid == "LC09"] <- "OLI9"
  out
}

# Evening (off-nominal) Landsat 8 / 9 acquisitions (evening = TRUE in sample_point()): above ~74 N Landsat 8 and
# 9 also image in the evening from other paths (sun lower, from the west-northwest); ruska treats them as their own
# sensor class "OLIe" (sensor_class() in R/sensors.R). An OLI acquisition is off-nominal when its local mean solar
# time (UTC + longitude / 15) is more than `min_off` hours from the circular median of the area's OLI acquisitions.
# Same rule as ruska, but per area and with `min_n` evening acquisitions needed (default 5).
evening_class <- function(d, lon, min_off = 3, min_n = 5) {
  oli <- which(d$class %in% c("OLI8", "OLI9") & !is.na(d$time_utc))
  d$solar_hour <- (as.numeric(format(d$time_utc, "%H")) + as.numeric(format(d$time_utc, "%M")) / 60 + lon / 15) %% 24
  if (length(oli) < 10) return(d)
  h <- d$solar_hour[oli]
  m <- (atan2(mean(sin(h * pi / 12)), mean(cos(h * pi / 12))) * 12 / pi) %% 24
  m <- (m + stats::median(((h - m + 12) %% 24) - 12)) %% 24
  off <- oli[abs(((h - m + 12) %% 24) - 12) > min_off]
  if (length(off) >= min_n) d$class[off] <- "OLIe"
  d
}

# 30 m chip grid in the point's UTM zone, aligned with the Landsat Collection 2 pixel grid
chip_template <- function(lon, lat, size = 5000, reso = 30, origin = c(15, 15)) {
  zone <- floor((lon + 180) / 6) + 1
  epsg <- (if (lat >= 0) 32600 else 32700) + zone
  xy <- sf::st_coordinates(sf::st_transform(sf::st_sfc(sf::st_point(c(lon, lat)), crs = 4326), epsg))
  h <- size / 2
  snap_down <- function(v, o) floor((v - o) / reso) * reso + o
  snap_up <- function(v, o) ceiling((v - o) / reso) * reso + o
  e <- c(snap_down(xy[1] - h, origin[1]), snap_up(xy[1] + h, origin[1]),
         snap_down(xy[2] - h, origin[2]), snap_up(xy[2] + h, origin[2]))
  rast(ext(e), resolution = reso, crs = paste0("EPSG:", epsg))
}

template_bbox_ll <- function(template) {
  as.vector(ext(project(as.polygons(ext(template), crs = crs(template)), "EPSG:4326")))[c(1, 3, 2, 4)]
}

feature_table <- function(features) {
  g <- function(x, k) { v <- x$properties[[k]]; if (is.null(v) || !length(v)) NA else v[[1]] }
  if (!length(features)) return(NULL)
  d <- data.frame(
    id = vapply(features, function(x) as.character(x$id), character(1)),
    satid = unname(ps_sat_map[vapply(features, function(x) as.character(g(x, "platform")), character(1))]),
    path = vapply(features, function(x) as.integer(g(x, "landsat:wrs_path")), integer(1)),
    row = vapply(features, function(x) as.integer(g(x, "landsat:wrs_row")), integer(1)),
    datetime = vapply(features, function(x) as.character(g(x, "datetime")), character(1)),
    cloud = vapply(features, function(x) as.numeric(g(x, "eo:cloud_cover")), numeric(1)),
    sun_elev = vapply(features, function(x) as.numeric(g(x, "view:sun_elevation")), numeric(1)),
    sun_az = vapply(features, function(x) as.numeric(g(x, "view:sun_azimuth")), numeric(1)),
    off_nadir = vapply(features, function(x) as.numeric(g(x, "view:off_nadir")), numeric(1)),
    tier = vapply(features, function(x) as.character(g(x, "landsat:collection_category")), character(1)),
    stringsAsFactors = FALSE)
  d$date <- as.Date(substr(d$datetime, 1, 10))
  d$time_utc <- as.POSIXct(substr(gsub("T", " ", d$datetime), 1, 19), tz = "UTC")
  d$class <- sensor_class(d$satid, d$date)
  d$acq <- paste(d$satid, sprintf("%03d", d$path), format(d$date, "%Y%m%d"), sep = "_")   # one overpass
  d$feature <- seq_along(features)
  d
}

# acquisitions (satellite, path, date; rows of one overpass merged) and their pair candidates
find_pair_candidates <- function(scenes, max_days = 3, max_pairs = 40, max_cloud = 80, min_sun = 10,
                                 try_factor = 3, tiers = "T1", combos = NULL, months = NULL) {
  s <- scenes[!is.na(scenes$class) & (is.na(scenes$cloud) | scenes$cloud <= max_cloud) &
                (is.na(scenes$sun_elev) | scenes$sun_elev >= min_sun) &
                (is.null(tiers) | is.na(scenes$tier) | scenes$tier %in% tiers) &
                (is.null(months) | as.integer(format(scenes$date, "%m")) %in% months), ]
  if (!nrow(s)) return(NULL)
  a <- do.call(rbind, lapply(split(s, s$acq), function(x)
    data.frame(acq = x$acq[1], class = x$class[1], date = x$date[1], cloud = min(x$cloud, na.rm = FALSE),
               path = x$path[1])))
  a$q <- 1 - ifelse(is.na(a$cloud), 50, a$cloud) / 100
  d <- as.numeric(a$date)
  m <- abs(outer(d, d, "-")) <= max_days & outer(a$class, a$class, "!=")
  m[lower.tri(m, diag = TRUE)] <- FALSE
  w <- which(m, arr.ind = TRUE)
  if (!nrow(w)) return(NULL)
  flip <- a$class[w[, 1]] > a$class[w[, 2]]
  ia <- ifelse(flip, w[, 2], w[, 1]); ib <- ifelse(flip, w[, 1], w[, 2])
  p <- data.frame(acq_a = a$acq[ia], acq_b = a$acq[ib], class_a = a$class[ia], class_b = a$class[ib],
                  date_a = a$date[ia], date_b = a$date[ib], path_a = a$path[ia], path_b = a$path[ib],
                  q = pmin(a$q[ia], a$q[ib]), stringsAsFactors = FALSE)
  p$combo <- paste(p$class_a, p$class_b, sep = "-")
  # only the wanted sensor combinations (either order)
  if (!is.null(combos)) p <- p[p$combo %in% combos | paste(p$class_b, p$class_a, sep = "-") %in% combos, , drop = FALSE]
  if (!nrow(p)) return(NULL)
  p$year <- as.integer(format(p$date_a, "%Y"))
  out <- lapply(split(p, p$combo), function(x) {
    x <- x[order(x$year, -x$q), ]
    x$rank <- ave(x$q, x$year, FUN = seq_along)
    x <- x[order(x$rank, -x$q), ]
    head(x, try_factor * max_pairs)
  })
  p <- do.call(rbind, out)
  rownames(p) <- NULL
  p
}

# one acquisition on the chip grid: its rows merged (first non-NA value)
read_acquisition <- function(features, scenes, acq, assets, template) {
  rows <- scenes$feature[scenes$acq == acq]
  v <- NULL
  for (k in rows) {
    x <- ps_read(features[[k]], assets, template)
    if (is.null(v)) v <- x else { na <- is.na(v[, 1]); v[na, ] <- x[na, ] }
    if (!anyNA(v[, 1])) break
  }
  v
}

# elevation, slope, aspect from the Copernicus 30 m DEM on the chip grid (terrain from an extended
# grid, so slope and aspect are defined at the chip edges)
chip_terrain <- function(template, margin = 3, horizon_m = 0) {
  margin <- max(margin, ceiling(horizon_m / res(template)[1]) + 2)
  big <- extend(rast(template), margin)
  f <- ps_search("cop-dem-glo-30", template_bbox_ll(big), "2000-01-01", Sys.Date(), limit = 20)
  if (!length(f)) return(NULL)
  dem <- NULL
  for (ft in f) {
    v <- ps_read(ft, c(elev = "data"), big, collection = "cop-dem-glo-30", method = "bilinear")
    if (is.null(dem)) dem <- v[, 1] else { na <- is.na(dem); dem[na] <- v[na, 1] }
  }
  r <- rast(big, vals = dem); names(r) <- "elev"
  ter <- c(r, terrain(r, v = c("slope", "aspect"), unit = "degrees"))
  out <- values(crop(ter, template), mat = TRUE)
  if (horizon_m > 0) attr(out, "dem") <- list(z = as.matrix(r, wide = TRUE), margin = margin, reso = res(template)[1],
                                              ncol = ncol(template), horizon_m = horizon_m)
  out
}

# Horizon angle (degrees above the horizontal) towards azimuth az for chip cells `cells`, by marching along
# the azimuth on the extended DEM (nearest cell, steps of one pixel up to horizon_m). A cell is in cast
# shadow when its horizon angle towards the sun exceeds the sun elevation.
horizon_angle <- function(dem, cells, az) {
  if (is.null(dem)) return(rep(NA_real_, length(cells)))
  rr <- (cells - 1) %/% dem$ncol + 1 + dem$margin
  cc <- (cells - 1) %% dem$ncol + 1 + dem$margin
  z0 <- dem$z[cbind(rr, cc)]
  best <- rep(-90, length(cells))
  sa <- sin(az * pi / 180); ca <- cos(az * pi / 180)
  for (d in seq(dem$reso, dem$horizon_m, by = dem$reso)) {
    r2 <- round(rr - ca * d / dem$reso); c2 <- round(cc + sa * d / dem$reso)
    ok <- r2 >= 1 & r2 <= nrow(dem$z) & c2 >= 1 & c2 <= ncol(dem$z)
    z <- rep(NA_real_, length(cells)); z[ok] <- dem$z[cbind(r2[ok], c2[ok])]
    a <- atan((z - z0) / d) * 180 / pi
    best <- pmax(best, a, na.rm = TRUE)
  }
  best[!is.finite(z0)] <- NA
  best
}

# ---------------------------------------------------------------------------------------------------
# step 5: one point
# ---------------------------------------------------------------------------------------------------

sample_point <- function(point_id, lon, lat, out_dir, size = 5000, max_days = 3, max_pairs = 40,
                         max_placebo = 15, horizon_m = 0,
                         n_pix = 1000, min_pix = 200, max_cloud = 80, min_sun = 10, seed = 1,
                         start = "1982-01-01", end = Sys.Date(), atm = TRUE, verbose = TRUE,
                         evening = FALSE, combos = NULL, months = NULL) {
  f_out <- file.path(out_dir, paste0(point_id, ".rds"))
  if (file.exists(f_out)) return(data.frame(area = point_id, status = "exists"))
  t0 <- Sys.time()
  ps_gdal_setup()
  set.seed(seed)
  tmpl <- chip_template(lon, lat, size)
  feats <- ps_search("landsat-c2-l2", template_bbox_ll(tmpl), start, end)
  sc <- feature_table(feats)
  if (is.null(sc)) return(data.frame(area = point_id, status = "no scenes"))
  if (evening) {
    sc <- evening_class(sc, lon)
    if (!any(sc$class == "OLIe", na.rm = TRUE)) return(data.frame(area = point_id, status = "no evening scenes", n_scenes = nrow(sc)))
  }
  p <- find_pair_candidates(sc, max_days, max_pairs, max_cloud, min_sun, combos = combos, months = months)
  if (is.null(p)) return(data.frame(area = point_id, status = "no pairs", n_scenes = nrow(sc)))

  tv <- tryCatch(chip_terrain(tmpl, horizon_m = horizon_m), error = function(e) NULL)
  dem_h <- if (is.null(tv)) NULL else attr(tv, "dem")
  if (is.null(tv)) tv <- matrix(NA_real_, ncell(tmpl), 3, dimnames = list(NULL, c("elev", "slope", "aspect")))

  assets <- c(ps_band_assets, ps_qa_assets, if (atm) ps_atm_assets)
  bands <- names(ps_band_assets)
  pix <- vector("list", nrow(p))
  p$pair <- seq_len(nrow(p)); p$n_clear <- NA_integer_; p$n_sampled <- 0L; p$error <- NA_character_
  done <- setNames(integer(length(unique(p$combo))), unique(p$combo))
  # Two stages per acquisition (an acquisition can be part of several pairs, so both are cached):
  # QA_PIXEL first (one read), the other assets only for pairs with >= min_pix pixels clear in both
  # scenes. Most candidates fail on clouds over the chip, and opening a remote asset costs ~1.5 s.
  qa_cache <- new.env(); full_cache <- new.env()
  rest <- assets[names(assets) != "qa"]
  get_qa <- function(acq) {
    if (is.null(qa_cache[[acq]])) assign(acq, read_acquisition(feats, sc, acq, assets["qa"], tmpl)[, 1], envir = qa_cache)
    qa_cache[[acq]]
  }
  get_full <- function(acq) {
    if (is.null(full_cache[[acq]])) assign(acq, read_acquisition(feats, sc, acq, rest, tmpl), envir = full_cache)
    full_cache[[acq]]
  }
  n_reads <- 0L
  cap <- function(combo) if (combo == "OLI8-OLI9") max_placebo else max_pairs   # placebo: fewer pairs
  for (k in seq_len(nrow(p))) {
    if (done[p$combo[k]] >= cap(p$combo[k])) next
    res <- tryCatch({
      qa_a <- get_qa(p$acq_a[k]); qa_b <- get_qa(p$acq_b[k])
      ok <- qa_a %in% ps_clear_codes & qa_b %in% ps_clear_codes
      p$n_clear[k] <- sum(ok)
      if (sum(ok) < min_pix) NULL else {
        va <- get_full(p$acq_a[k]); vb <- get_full(p$acq_b[k])
        okb <- function(v) rowSums(v[, bands, drop = FALSE] > 0 & v[, bands, drop = FALSE] < 65535, na.rm = TRUE) == 6
        ok <- ok & (is.na(va[, "radsat"]) | va[, "radsat"] == 0) & (is.na(vb[, "radsat"]) | vb[, "radsat"] == 0) &
          okb(va) & okb(vb)
        ok[is.na(ok)] <- FALSE
        idx <- which(ok)
        p$n_clear[k] <- length(idx)
        if (length(idx) >= min_pix) {
          if (length(idx) > n_pix) idx <- sort(sample(idx, n_pix))
          a <- va[idx, , drop = FALSE]; b <- vb[idx, , drop = FALSE]
          storage.mode(a) <- "integer"; storage.mode(b) <- "integer"
          cols <- c(bands, if (atm) names(ps_atm_assets))
          a <- a[, cols, drop = FALSE]; b <- b[, cols, drop = FALSE]
          colnames(a) <- paste0("a_", cols); colnames(b) <- paste0("b_", cols)
          p$n_sampled[k] <- length(idx)
          out_k <- data.frame(pair = k, cell = idx, round(tv[idx, , drop = FALSE], 1), a, b)
          if (horizon_m > 0) {
            # horizon angle towards each scene's sun (degrees); cast shadow where it exceeds the sun elevation
            az_a <- sc$sun_az[match(p$acq_a[k], sc$acq)]; az_b <- sc$sun_az[match(p$acq_b[k], sc$acq)]
            out_k$hz_a <- round(horizon_angle(dem_h, idx, az_a), 1)
            out_k$hz_b <- round(horizon_angle(dem_h, idx, az_b), 1)
          }
          out_k
        } else NULL
      }
    }, error = function(e) { p$error[k] <<- conditionMessage(e); NULL })
    pix[[k]] <- res
    if (!is.null(res)) done[p$combo[k]] <- done[p$combo[k]] + 1L
    # free cached acquisitions no later candidate needs
    later <- if (k < nrow(p)) unique(c(p$acq_a[(k + 1):nrow(p)], p$acq_b[(k + 1):nrow(p)])) else character(0)
    rm(list = setdiff(ls(full_cache), later), envir = full_cache)
    if (verbose && k %% 25 == 0)
      message(sprintf("  %s: %d / %d candidates, %d good pairs, %.1f min", point_id, k, nrow(p), sum(done),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  p <- p[!is.na(p$n_clear) | !is.na(p$error), ]
  pix <- do.call(rbind, pix)

  # per-pair geometry: sun elevation difference, view side (path of a minus path of b)
  first <- function(acq, col) sc[[col]][match(acq, sc$acq)]
  p$sun_a <- first(p$acq_a, "sun_elev"); p$sun_b <- first(p$acq_b, "sun_elev")
  p$dsun <- p$sun_a - p$sun_b
  p$dpath <- p$path_a - p$path_b
  # pair_analyse.R / pair_extract.R names
  p$file_a <- p$acq_a; p$file_b <- p$acq_b
  scenes <- sc[sc$acq %in% c(p$acq_a, p$acq_b), ]
  scenes$file <- scenes$acq
  scenes <- scenes[!duplicated(scenes$acq), setdiff(names(scenes), "feature")]

  out <- list(area = point_id, lonlat = c(lon, lat), crs = crs(tmpl), ext = as.vector(ext(tmpl)),
              nrow = nrow(tmpl), ncol = ncol(tmpl), scenes = scenes, pairs = p, pix = pix,
              dn_scale = c(mult = 2.75e-5, add = -0.2), dem_source = "cop-dem-glo-30",
              atm_assets = if (atm) ps_atm_assets else NULL,
              atm_scale = c(opac = 0.001, atran = 1e-4),
              settings = list(size = size, max_days = max_days, max_pairs = max_pairs, max_placebo = max_placebo,
                              horizon_m = horizon_m,
                              n_pix = n_pix, read_cores = getOption("ps.read_cores", 4),
                              min_pix = min_pix, max_cloud = max_cloud, min_sun = min_sun,
                              clear_codes = ps_clear_codes, seed = seed, source = "planetary-computer",
                              evening = evening, combos = combos, months = months),
              made = Sys.time())
  saveRDS(out, f_out)
  tab <- table(p$combo[p$n_sampled > 0])
  data.frame(area = point_id, status = "ok", n_scenes = nrow(sc), n_pairs = sum(p$n_sampled > 0),
             combos = paste(names(tab), tab, sep = ":", collapse = " "), errors = sum(!is.na(p$error)),
             minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

# points: data frame with point_id, lon, lat (e.g. from sample_pair_points()); script: this file, sourced
# by the workers
run_pair_sampling <- function(points, out_dir = "pairs_global", workers = 1, script = NULL, ...) {
  dir.create(file.path(out_dir, "progress"), showWarnings = FALSE, recursive = TRUE)
  if (is.null(script)) script <- ps_script_path
  args <- list(...)
  one <- function(i) {
    pt <- points[i, ]
    r <- tryCatch(do.call(sample_point, c(list(pt$point_id, pt$lon, pt$lat, out_dir), args)),
                  error = function(e) data.frame(area = pt$point_id, status = conditionMessage(e)))
    r
  }
  if (workers > 1) {
    restore <- script_plan(workers)
    on.exit(restore(), add = TRUE)
    # one task per point (future.chunk.size = 1): a point's messages arrive when it is done, and each point
    # writes progress/<point_id>.txt when it starts and when it ends
    read_cores <- getOption("ps.read_cores", 4)
    res <- future.apply::future_lapply(seq_len(nrow(points)), function(i) {
      source(script, local = TRUE)
      worker_init()
      options(ps.read_cores = read_cores)
      pt <- points[i, ]
      pf <- file.path(out_dir, "progress", paste0(pt$point_id, ".txt"))
      writeLines(paste(format(Sys.time()), "started"), pf)
      r <- tryCatch(do.call(sample_point, c(list(pt$point_id, pt$lon, pt$lat, out_dir), args)),
                    error = function(e) data.frame(area = pt$point_id, status = conditionMessage(e)))
      cat(paste(format(Sys.time()), "finished:", r$status, if (!is.null(r$n_pairs)) paste(r$n_pairs, "pairs"),
                if (!is.null(r$minutes)) paste(r$minutes, "min")), file = pf, append = TRUE, sep = "\n")
      message(pt$point_id, ": ", r$status, if (!is.null(r$n_pairs)) paste0(", ", r$n_pairs, " pairs, ", r$minutes, " min"))
      r
    }, future.seed = TRUE, future.chunk.size = 1,
    future.globals = list(points = points, out_dir = out_dir, args = args, script = script, read_cores = read_cores))
  } else {
    res <- lapply(seq_len(nrow(points)), function(i) {
      r <- one(i); message(points$point_id[i], ": ", r$status, if (!is.null(r$n_pairs)) paste0(", ", r$n_pairs, " pairs")); r
    })
  }
  cols <- c("area", "status", "n_scenes", "n_pairs", "combos", "errors", "minutes")
  res <- do.call(rbind, lapply(res, function(r) { r[setdiff(cols, names(r))] <- NA; r[, cols] }))
  f_log <- file.path(out_dir, "pair_sampling_log.csv")
  write.table(res, f_log, sep = ",", row.names = FALSE, col.names = !file.exists(f_log), append = file.exists(f_log))
  res
}

ps_script_path <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
