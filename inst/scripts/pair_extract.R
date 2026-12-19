# pair_extract.R: near-coincident Landsat scene pairs of different sensors, per study area, for
# testing and pooling the ruska sensor harmonisation (offsets of TM / ETM+ / OLI by region).
#
# Run interactively (RStudio on Puhti / Roihu) with Allas configured as for the earlier work
# (allas-conf, so that /vsis3/ and aws.s3 work). For each area it reads image_info.csv, finds pairs
# of scenes from different sensor classes at most `max_days` apart (adjacent paths, L7/L8 under-flights),
# and from each pair takes a random sample of pixels that are clear in both scenes. Output: one
# <area>.rds per area in `out_dir` (a few MB each) and pair_extract_log.csv.
#
# Clear = QA_PIXEL exactly a standard clear-land code (5440 TM/ETM+, 21824 OLI: clear, low cloud,
# shadow, snow and cirrus confidence) and QA_RADSAT 0 (or NA where 0 is the file's no-data value), all
# six bands non-fill (> 0, < 65535) in both scenes. Layer suffixes "_max" (older GEE exports) are dropped.
#
# Usage:
#   source("pair_extract.R")
#   areas <- pilot_areas(study_areas, n = 30)   # or a vector of area names
#   run_pair_extract(areas, study_areas, out_dir = "pairs", workers = 4)
# Then send me the out_dir as a tar (pilot: expect ~50-150 MB).

suppressPackageStartupMessages({
  library(terra)
  library(sf)
  if (requireNamespace("aws.s3", quietly = TRUE)) library(aws.s3)
})

Sys.setenv("AWS_S3_ENDPOINT" = "a3s.fi")
landsat_dir <- "/vsis3/"
dem_dir <- "/vsis3/RESICLIM_dems/"

band_map <- list(
  TM  = c(blue = "SR_B1", green = "SR_B2", red = "SR_B3", nir = "SR_B4", swir1 = "SR_B5", swir2 = "SR_B7"),
  OLI = c(blue = "SR_B2", green = "SR_B3", red = "SR_B4", nir = "SR_B5", swir1 = "SR_B6", swir2 = "SR_B7")
)
clear_codes <- c(5440L, 21824L)
bands <- names(band_map$TM)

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


# Sensor classes as in ruska: ETM+ from 2020 (orbit drift) separately; L8 and L9 kept apart (placebo pair)
sensor_class <- function(satid, date) {
  out <- rep(NA_character_, length(satid))
  out[satid %in% c("LT04", "LT05")] <- "TM"
  out[satid == "LE07"] <- ifelse(date[satid == "LE07"] >= as.Date("2020-01-01"), "ETMd", "ETM")
  out[satid == "LC08"] <- "OLI8"
  out[satid == "LC09"] <- "OLI9"
  out
}

# Solar elevation and azimuth (deg, azimuth clockwise from north); low-precision almanac, ~0.1 deg
sun_position <- function(time_utc, lat, lon) {
  n <- as.numeric(time_utc) / 86400 + 2440587.5 - 2451545
  L <- (280.460 + 0.9856474 * n) %% 360
  g <- ((357.528 + 0.9856003 * n) %% 360) * pi / 180
  lam <- (L + 1.915 * sin(g) + 0.020 * sin(2 * g)) * pi / 180
  eps <- (23.439 - 4e-7 * n) * pi / 180
  ra <- atan2(cos(eps) * sin(lam), cos(lam))
  dec <- asin(sin(eps) * sin(lam))
  gmst <- (18.697374558 + 24.06570982441908 * n) %% 24
  ha <- (gmst * 15 + lon) * pi / 180 - ra
  la <- lat * pi / 180
  el <- asin(sin(la) * sin(dec) + cos(la) * cos(dec) * cos(ha))
  az <- atan2(-sin(ha), cos(la) * tan(dec) - sin(la) * cos(ha))
  data.frame(sun_elev = el * 180 / pi, sun_az = (az * 180 / pi) %% 360)
}

# About n areas spread evenly over latitude (always including those named in `include`)
pilot_areas <- function(study_areas, n = 30,
                        include = c("kilpisjarvi", "adventdalen", "rastigaisa", "kilimanjaro")) {
  xy <- st_coordinates(st_transform(study_areas, 4326))
  o <- order(xy[, 2])
  pick <- study_areas$name[o[unique(round(seq(1, length(o), length.out = n)))]]
  unique(c(intersect(include, study_areas$name), pick))
}

# Elevation, slope and aspect on the Landsat grid. COPDEM.tif (Copernicus GLO-30, snowman from December 2026)
# or ALOSDEM.tif (30 m, larger than the area) is used as before; if the area has neither, dem10.tif (10 m) in the same folder is averaged to a 30 m grid aligned
# with the Landsat template (extended by `margin` cells so that slope and aspect are defined at the edges)
# before slope and aspect are computed, so they describe 30 m terrain like ALOSDEM's.
# dem10.tif holds centimetres (Allas areas: values up to 571700 in the Himalaya), hence dem10_scale 0.01.
area_terrain <- function(areaid, tmpl, margin = 3, dem10_scale = 0.01) {
  for (src in c("COPDEM", "ALOSDEM")) {
    dem <- tryCatch(rast(paste0(dem_dir, areaid, "/", src, ".tif")), error = function(e) NULL)
    if (!is.null(dem)) {
      ter <- c(dem, terrain(dem, v = c("slope", "aspect"), unit = "degrees"))
      return(list(terrain = resample(ter, tmpl, method = "bilinear"), source = src))
    }
  }
  f10 <- paste0(dem_dir, areaid, "/dem10.tif")
  dem10 <- tryCatch(rast(f10), error = function(e) NULL)
  if (is.null(dem10)) stop("no COPDEM.tif, ALOSDEM.tif or dem10.tif for ", areaid)
  dem10 <- dem10 * dem10_scale
  big <- extend(rast(tmpl), margin)                     # 30 m grid aligned with the Landsat pixels
  dem30 <- if (same.crs(dem10, big)) {
    resample(crop(dem10, ext(big), snap = "out"), big, method = "average")
  } else {
    project(dem10, big, method = "average")
  }
  names(dem30) <- "elev"
  ter <- c(dem30, terrain(dem30, v = c("slope", "aspect"), unit = "degrees"))
  list(terrain = crop(ter, tmpl), source = "dem10")
}

read_scene <- function(areaid, file) {
  r <- rast(paste0(landsat_dir, "landsat_", areaid, "/", file))
  names(r) <- sub("_max$", "", names(r))
  r
}

scene_values <- function(r, cls) {
  map <- if (cls %in% c("OLI8", "OLI9")) band_map$OLI else band_map$TM
  v <- values(r[[c(unname(map), "QA_PIXEL", "QA_RADSAT")]], mat = TRUE)
  colnames(v) <- c(bands, "qa", "radsat")
  v
}

select_pairs <- function(s, max_days, max_pairs, min_q, min_sun = 10, tiers = "T1") {
  s <- s[!is.na(s$class) & s$q >= min_q & s$sun_elev >= min_sun, ]
  if (!is.null(tiers) && !is.null(s$tier)) s <- s[is.na(s$tier) | s$tier %in% tiers, ]   # Tier 2: geometry unreliable
  if (nrow(s) < 2) return(NULL)
  d <- as.numeric(s$date)
  m <- abs(outer(d, d, "-")) <= max_days & outer(s$class, s$class, "!=")
  m[lower.tri(m, diag = TRUE)] <- FALSE
  w <- which(m, arr.ind = TRUE)
  if (!nrow(w)) return(NULL)
  # orient each pair alphabetically by class (a = first)
  flip <- s$class[w[, 1]] > s$class[w[, 2]]
  ia <- ifelse(flip, w[, 2], w[, 1]); ib <- ifelse(flip, w[, 1], w[, 2])
  p <- data.frame(file_a = s$file[ia], file_b = s$file[ib], class_a = s$class[ia], class_b = s$class[ib],
                  date_a = s$date[ia], date_b = s$date[ib], q = pmin(s$q[ia], s$q[ib]))
  p$combo <- paste(p$class_a, p$class_b, sep = "-")
  p$year <- as.integer(format(p$date_a, "%Y"))
  # candidates per combination in order of trial, spread over years: best pair of each year first, then the
  # second...; extract_area() works down the list until max_pairs pairs gave clear pixels (snow-covered
  # scenes have low cloud and fill shares but no clear land), trying at most 3 x max_pairs
  out <- lapply(split(p, p$combo), function(x) {
    x <- x[order(x$year, -x$q), ]
    x$rank <- ave(x$q, x$year, FUN = seq_along)
    x <- x[order(x$rank, -x$q), ]
    head(x, 3 * max_pairs)
  })
  p <- do.call(rbind, out)
  rownames(p) <- NULL
  p
}

extract_area <- function(areaid, lonlat, out_dir, max_days = 3, max_pairs = 40, n_pix = 1000,
                         min_pix = 200, min_q = 0.15, seed = 1) {
  f_out <- file.path(out_dir, paste0(areaid, ".rds"))
  if (file.exists(f_out)) return(data.frame(area = areaid, status = "exists"))
  t0 <- Sys.time()
  Sys.setenv("AWS_S3_ENDPOINT" = "a3s.fi")
  set.seed(seed)
  s <- read.csv(text = get_object(object = "image_info.csv", bucket = paste0("landsat_", areaid),
                                  region = "", as = "text"), stringsAsFactors = FALSE)
  s$date <- as.Date(s$date)
  s$class <- sensor_class(s$satid, s$date)
  s$q <- (1 - s$cloud_proportion) * (1 - s$fill_proportion)
  hms <- substr(s$time, 1, 6)
  s$time_utc <- as.POSIXct(paste(s$date, hms), format = "%Y-%m-%d %H%M%S", tz = "UTC")
  s <- cbind(s, sun_position(s$time_utc, lonlat[2], lonlat[1]))
  p <- select_pairs(s, max_days, max_pairs, min_q)
  if (is.null(p)) return(data.frame(area = areaid, status = "no pairs", n_scenes = nrow(s)))

  # template grid and terrain (DEM is larger: resampled to the Landsat grid)
  tmpl <- read_scene(areaid, p$file_a[1])[[1]]
  dm <- area_terrain(areaid, tmpl)
  ter <- dm$terrain
  tv <- values(ter, mat = TRUE)
  colnames(tv) <- c("elev", "slope", "aspect")

  pix <- vector("list", nrow(p))
  p$pair <- seq_len(nrow(p))   # id used in pix$pair
  p$n_clear <- NA_integer_; p$n_sampled <- 0L; p$error <- NA_character_
  done <- setNames(integer(length(unique(p$combo))), unique(p$combo))
  for (k in seq_len(nrow(p))) {
    if (done[p$combo[k]] >= max_pairs) next
    res <- tryCatch({
      va <- scene_values(read_scene(areaid, p$file_a[k]), p$class_a[k])
      vb <- scene_values(read_scene(areaid, p$file_b[k]), p$class_b[k])
      ok <- va[, "qa"] %in% clear_codes & vb[, "qa"] %in% clear_codes &
        (is.na(va[, "radsat"]) | va[, "radsat"] == 0) & (is.na(vb[, "radsat"]) | vb[, "radsat"] == 0) &
        rowSums(va[, bands] > 0 & va[, bands] < 65535, na.rm = TRUE) == 6 &
        rowSums(vb[, bands] > 0 & vb[, bands] < 65535, na.rm = TRUE) == 6
      ok[is.na(ok)] <- FALSE
      idx <- which(ok)
      p$n_clear[k] <- length(idx)
      if (length(idx) >= min_pix) {
        if (length(idx) > n_pix) idx <- sort(sample(idx, n_pix))
        a <- va[idx, bands]; b <- vb[idx, bands]
        storage.mode(a) <- "integer"; storage.mode(b) <- "integer"
        colnames(a) <- paste0("a_", bands); colnames(b) <- paste0("b_", bands)
        p$n_sampled[k] <- length(idx)
        data.frame(pair = k, cell = idx, round(tv[idx, , drop = FALSE], 1), a, b)
      } else NULL
    }, error = function(e) { p$error[k] <<- conditionMessage(e); NULL })
    pix[[k]] <- res
    if (!is.null(res)) done[p$combo[k]] <- done[p$combo[k]] + 1L
  }
  p <- p[!is.na(p$n_clear) | !is.na(p$error), ]   # pairs actually tried
  pix <- do.call(rbind, pix)
  keep <- c("file", "satid", "class", "path", "row", "tier", "date", "time_utc", "sun_elev", "sun_az",
            "fill_proportion", "cloud_proportion")
  out <- list(area = areaid, lonlat = lonlat, crs = crs(tmpl), ext = as.vector(ext(tmpl)),
              nrow = nrow(tmpl), ncol = ncol(tmpl), scenes = s[, intersect(keep, names(s))],
              pairs = p, pix = pix, dn_scale = c(mult = 2.75e-5, add = -0.2), dem_source = dm$source,
              settings = list(max_days = max_days, max_pairs = max_pairs, n_pix = n_pix, min_pix = min_pix,
                              min_q = min_q, clear_codes = clear_codes, seed = seed),
              made = Sys.time())
  saveRDS(out, f_out)
  tab <- table(p$combo[p$n_sampled > 0])
  data.frame(area = areaid, status = "ok", n_scenes = nrow(s), n_pairs = sum(p$n_sampled > 0),
             combos = paste(names(tab), tab, sep = ":", collapse = " "),
             errors = sum(!is.na(p$error)),
             minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

run_pair_extract <- function(areas, study_areas, out_dir = "pairs", workers = 1, ...) {
  dir.create(out_dir, showWarnings = FALSE)
  xy <- st_coordinates(st_transform(study_areas, 4326))
  rownames(xy) <- study_areas$name
  miss <- setdiff(areas, rownames(xy))
  if (length(miss)) stop("unknown areas: ", paste(miss, collapse = ", "))
  one <- function(a) tryCatch(extract_area(a, xy[a, 1:2], out_dir, ...),
                              error = function(e) data.frame(area = a, status = conditionMessage(e)))
  if (workers > 1) {
    restore <- script_plan(workers)
    on.exit(restore(), add = TRUE)
    res <- future.apply::future_lapply(areas, function(a, ...) { worker_init(); one(a) }, future.seed = TRUE,
                                       future.globals = structure(TRUE, add = c("extract_area", "select_pairs",
                                         "read_scene", "scene_values", "sensor_class", "sun_position", "area_terrain", "worker_init",
                                         "band_map", "clear_codes", "bands", "landsat_dir", "dem_dir")),
                                       future.packages = c("terra", "aws.s3"))
  } else {
    res <- lapply(areas, function(a) { r <- one(a); message(a, ": ", r$status); r })
  }
  res <- do.call(rbind, lapply(res, function(r) { r[setdiff(c("area", "status", "n_scenes", "n_pairs", "combos",
    "errors", "minutes"), names(r))] <- NA; r }))
  f_log <- file.path(out_dir, "pair_extract_log.csv")
  write.csv(res, f_log, row.names = FALSE)
  res
}
