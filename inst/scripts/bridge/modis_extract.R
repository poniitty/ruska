# modis_extract.R: MODIS reflectance over a snowman site on the dates of its Landsat scenes, read from the
# Microsoft Planetary Computer, for the MODIS bridge of the Landsat sensor offsets (modis_bridge.R).
#
# Why: above about 72 degrees Landsat 7 stopped acquiring after 2014, so Landsat 7 and 8 overlap only in
# 2013-2014 there and the ETM+ - OLI offset of a high-Arctic site rests on the global pair prior and a few
# regional pairs. MODIS observed continuously from 2000 (Terra) and 2002 (Aqua), so each Landsat scene can be
# compared with MODIS of the same day: ETM+ - OLI = mean(ETM+ - MODIS, 2000-2013) - mean(OLI - MODIS,
# 2013-2026), with the scene as the unit of replication. It needs MODIS to be stable over 2000-2026, which the
# bridge checks itself (trends of OLI - MODIS within 2013-2026 and ETM+ - MODIS within 2000-2013, Terra vs Aqua).
#
# Products (only small chips around the site are read; nothing else is downloaded):
#   nbar  = MCD43A4 v6.1 (Terra + Aqua, BRDF-adjusted to nadir view and local solar noon, daily from a
#           16-day window): stable geometry, the main product of the bridge
#   daily = MOD09GA / MYD09GA v6.1 (one observation per day and platform, with view and sun zenith and the
#           state flags): instantaneous, a check of the NBAR result (optional, about 3x the reading)
#
# Workflow (interactive, RStudio on Roihu):
#   source("modis_extract.R")
#   diagnose_modis()                         # once: prints the asset names of one item of each collection
#   run_modis_sites(base = "/scratch/.../snowman_sites", sites = c("Svalbard", "Kilpisjarvi"),
#                   out_dir = "modis_bridge", workers = 8)
#   # one <site>_modis.rds per site (resumable: a finished site is skipped, a site in progress continues)
#
# Needs: terra, sf, rstac (as snowman), future.apply for workers > 1. GDAL signs the Planetary Computer URLs
# itself (/vsicurl?pc_url_signing=yes&pc_collection=...), as in snowman and pair_sample.R.

suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

me_stac_url <- "https://planetarycomputer.microsoft.com/api/stac/v1/"
me_collections <- c(nbar = "modis-43A4-061", daily = "modis-09GA-061")
# asset name patterns (checked by diagnose_modis()); MODIS bands 1 red, 2 NIR, 3 blue, 4 green, 6 SWIR1, 7 SWIR2
me_bands <- c(red = 1, nir = 2, blue = 3, green = 4, swir1 = 6)   # SWIR2 not used by the bridge
me_quality_bands <- c("red", "nir")                                 # the bridge uses the quality of red and NIR
me_nbar_assets <- function(b) c(paste0("Nadir_Reflectance_Band", b), paste0("BRDF_Albedo_Band_Mandatory_Quality_Band", b))
me_daily_band <- function(b) sprintf("sur_refl_b%02d_1", b)
me_daily_extra <- c(state = "state_1km_1", vza = "SensorZenith_1", sza = "SolarZenith_1",
                    vaa = "SensorAzimuth_1", saa = "SolarAzimuth_1")
# global MODIS sinusoidal grid (500 m)
me_sin_crs <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
me_res <- 463.312716525
me_x0 <- -20015109.354
me_y0 <- 10007554.677

# ---------------------------------------------------------------------------------------------------
# network layer (the only functions that contact the Planetary Computer)
# ---------------------------------------------------------------------------------------------------
me_gdal_setup <- function() {
  Sys.unsetenv(c("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", "GDAL_DISABLE_READDIR_ON_OPEN", "VSI_CACHE"))
  Sys.setenv(GDAL_HTTP_MAX_RETRY = "10", GDAL_HTTP_RETRY_DELAY = "5")
  # with plain signed /vsicurl/ URLs (token access) GDAL need not list the folder or probe side-car files (they
  # return 403 and cost a request each)
  if (!identical(getOption("me.access"), "gdal")) Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR")
  # fewer requests per file: no HEAD request for the size, merged ranges, HTTP/2 multiplexing, a block cache
  Sys.setenv(CPL_VSIL_CURL_USE_HEAD = "NO", GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES", GDAL_HTTP_MULTIPLEX = "YES",
             GDAL_HTTP_VERSION = "2", VSI_CACHE = "TRUE", GDAL_INGESTED_BYTES_AT_OPEN = "32768")
}

me_retry <- function(fun, max_retries = getOption("me.retries", 6), label = "request") {
  base <- getOption("me.wait", 10)
  for (i in seq_len(max_retries)) {
    res <- try(fun(), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    if (i == max_retries) stop(label, " failed after ", max_retries, " attempts: ", trimws(as.character(res)))
    Sys.sleep(min(300, base * 2^(i - 1)) * stats::runif(1, 0.75, 1.25))
  }
}

me_search <- function(collection, bbox, start, end, limit = 1000) {
  dt <- paste0(format(as.Date(start), "%Y-%m-%d"), "T00:00:00Z/", format(as.Date(end), "%Y-%m-%d"), "T23:59:59Z")
  it <- me_retry(function() {
    rstac::stac(me_stac_url) |>
      rstac::stac_search(collections = collection, bbox = as.numeric(bbox), datetime = dt, limit = limit) |>
      rstac::get_request() |>
      rstac::items_fetch(progress = FALSE)
  }, label = paste("STAC search", collection))
  it$features
}

# Access: GDAL's own Planetary Computer signing ("gdal", as snowman) failed for the MODIS COGs on Roihu ("file does
# not exist"), so by default the URL is signed here with a SAS token of the collection ("token": GET
# .../api/sas/v1/token/<collection>, cached per process and renewed 5 min before it expires) and read as /vsicurl/.
options(me.access = getOption("me.access", "token"))
me_tokens <- new.env()
# SAS token for the storage account and container of an asset URL (https://<account>.blob.core.windows.net/
# <container>/...): GET .../api/sas/v1/token/<account>/<container>. The collection-level token
# (.../token/<collection>) was rejected for the MODIS COGs (403 AuthenticationFailed).
me_token <- function(href) {
  m <- regmatches(href, regexec("^https://([^.]+)\\.blob\\.core\\.windows\\.net/([^/]+)/", href))[[1]]
  if (length(m) < 3) stop("Not a blob URL: ", href)
  key <- paste(m[2], m[3], sep = "/")
  tk <- me_tokens[[key]]
  if (!is.null(tk) && Sys.time() < tk$expiry - 300) return(tk$token)
  j <- me_retry(function() jsonlite::fromJSON(paste0("https://planetarycomputer.microsoft.com/api/sas/v1/token/", key)),
                label = paste("SAS token", key))
  ex <- as.POSIXct(sub("Z$", "", j[["msft:expiry"]]), format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  if (is.na(ex)) ex <- Sys.time() + 1800
  assign(key, list(token = j$token, expiry = ex), envir = me_tokens)
  j$token
}
me_vsi <- function(href, collection) {
  if (identical(getOption("me.access"), "gdal"))
    return(paste0("/vsicurl?pc_url_signing=yes&pc_collection=", collection, "&url=", href))
  paste0("/vsicurl/", href, if (grepl("\\?", href)) "&" else "?", me_token(href))
}

me_read_asset <- function(feature, asset, target, collection) {
  if (!asset %in% names(feature$assets)) return(rep(NA_real_, ncell(target)))
  u <- me_vsi(feature$assets[[asset]]$href, collection)
  me_retry(function() {
    r <- rast(u)
    # raw digital numbers (reflectance x 10000): the COGs carry scale 0.0001, which terra applies, and the values are
    # stored as integers (a first run stored all reflectances as 0)
    terra::scoff(r) <- cbind(1, 0)
    if (!same.crs(r, target)) crs(r) <- me_sin_crs   # HDF-derived COGs can carry a slightly different spheroid string
    e <- intersect(ext(r), ext(target) + 2 * me_res)
    if (is.null(e)) return(rep(NA_real_, ncell(target)))
    r <- crop(r, e, snap = "out")
    values(resample(r, target, method = "near"), mat = FALSE)
  }, max_retries = getOption("me.read_retries", 4), label = paste("read", asset))
}

# ---------------------------------------------------------------------------------------------------
# site, grid and dates
# ---------------------------------------------------------------------------------------------------

# the site's 30 m grid (first image of snowman's imagery folder; the ruska cube uses the same grid)
me_site_template <- function(site_dir) {
  f <- list.files(file.path(site_dir, "imagery"), pattern = "\\.tif$", full.names = TRUE)
  if (!length(f)) stop("No images in ", file.path(site_dir, "imagery"))
  r <- rast(f[1])
  rast(ext(r), nrows = nrow(r), ncols = ncol(r), crs = crs(r))
}

# 500 m sinusoidal cells covering the site (+ one cell), aligned with the global MODIS grid
me_target <- function(site_template, margin = 1) {
  p <- project(as.polygons(ext(site_template), crs = crs(site_template)), me_sin_crs)
  e <- as.vector(ext(p))
  x1 <- me_x0 + (floor((e[1] - me_x0) / me_res) - margin) * me_res
  x2 <- me_x0 + (ceiling((e[2] - me_x0) / me_res) + margin) * me_res
  y1 <- me_y0 - (ceiling((me_y0 - e[3]) / me_res) + margin) * me_res
  y2 <- me_y0 - (floor((me_y0 - e[4]) / me_res) - margin) * me_res
  rast(ext(x1, x2, y1, y2), resolution = me_res, crs = me_sin_crs)
}

me_bbox_ll <- function(template) {
  as.vector(ext(project(as.polygons(ext(template), crs = crs(template)), "EPSG:4326")))[c(1, 3, 2, 4)]
}

# Landsat scene dates of the site (snowman's scene table), from MODIS's start on, plus regular dates every
# `step` days in `regular_months` (for a MODIS-only trend of the site, independent of Landsat; NBAR covers
# 16 days, so step 8 loses nothing)
me_dates <- function(site_dir, months = NULL, start = as.Date("2000-02-24"), step = 8, regular_months = 6:9,
                     end = Sys.Date()) {
  s <- utils::read.csv(file.path(site_dir, "imagery", "lss_final.csv"), stringsAsFactors = FALSE)
  d <- sort(unique(as.Date(substr(s$date, 1, 10))))
  if (!is.null(step) && step > 0) {
    reg <- seq(start, end, by = step)
    reg <- reg[as.integer(format(reg, "%m")) %in% regular_months]
    d <- sort(unique(c(d, reg)))
  }
  d <- d[d >= start & d <= end]
  if (!is.null(months)) d <- d[as.integer(format(d, "%m")) %in% months]
  d
}

# ---------------------------------------------------------------------------------------------------
# reading
# ---------------------------------------------------------------------------------------------------

me_item_date <- function(f) as.Date(substr(f$properties$datetime %||% f$properties$start_datetime, 1, 10))
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

me_platform <- function(f) {
  p <- tolower(as.character(f$properties$platform %||% ""))
  if (grepl("terra", p) || grepl("^MOD", f$id)) "terra" else if (grepl("aqua", p) || grepl("^MYD", f$id)) "aqua" else p
}

# one product on one date: matrix (cells x layers) on the target grid; items of several tiles merged
me_read_date <- function(feats, assets, target, collection) {
  out <- matrix(NA_real_, ncell(target), length(assets), dimnames = list(NULL, names(assets)))
  for (f in feats) {
    v <- vapply(seq_along(assets), function(k) me_read_asset(f, assets[[k]], target, collection), numeric(ncell(target)))
    v <- matrix(v, ncell(target))
    fill <- is.na(out[, 1])
    out[fill, ] <- v[fill, ]
    if (!anyNA(out[, 1])) break
  }
  out
}

# all products of one site; resumable through a partial file
modis_site <- function(site_dir, out_file, products = c("nbar", "daily"), months = NULL, workers = 1,
                       chunk = 50, step = 8, regular_months = 6:9) {
  me_gdal_setup()
  site <- basename(site_dir)
  tmpl <- me_site_template(site_dir)
  target <- me_target(tmpl)
  bbox <- me_bbox_ll(tmpl)
  dates <- me_dates(site_dir, months, step = step, regular_months = regular_months)   # NBAR: Landsat + regular dates
  ldates <- me_dates(site_dir, months, step = 0)                                         # daily: Landsat dates only
  part <- paste0(out_file, ".part.rds")
  res <- if (file.exists(part)) readRDS(part) else list(site = site, dates = dates, products = list())
  for (pr in products) {
    coll <- me_collections[[pr]]
    if (is.null(res$products[[pr]])) {
      message(site, ": searching ", coll)
      dd <- if (pr == "daily") ldates else dates
      yrs <- sort(unique(format(dd, "%Y")))
      feats <- list()
      for (y in yrs) {
        dy <- dd[format(dd, "%Y") == y]
        ft <- me_search(coll, bbox, min(dy), max(dy))
        keep <- vapply(ft, function(f) me_item_date(f) %in% dy, logical(1))
        feats <- c(feats, ft[keep])
      }
      fd <- as.Date(vapply(feats, function(f) format(me_item_date(f)), character(1)))
      plat <- vapply(feats, me_platform, character(1))
      res$products[[pr]] <- list(collection = coll, feats = feats, fdate = fd, platform = plat, done = list())
      saveRDS(res, part)
    }
    P <- res$products[[pr]]
    if (pr == "nbar") {
      # 5 bands + 2 quality layers = 7 files per date (was 12)
      assets <- c(stats::setNames(paste0("Nadir_Reflectance_Band", me_bands), paste0("nbar_", names(me_bands))),
                  stats::setNames(paste0("BRDF_Albedo_Band_Mandatory_Quality_Band", me_bands[me_quality_bands]),
                                  paste0("q_", me_quality_bands)))
      keys <- format(sort(unique(P$fdate)))
      groups <- lapply(keys, function(k) which(format(P$fdate) == k))
    } else {
      assets <- c(setNames(me_daily_band(me_bands), paste0("sr_", names(me_bands))), me_daily_extra)
      keys <- unique(paste(format(P$fdate), P$platform))
      groups <- lapply(keys, function(k) which(paste(format(P$fdate), P$platform) == k))
    }
    todo <- setdiff(keys, names(P$done))
    message(site, " ", pr, ": ", length(todo), " of ", length(keys), " date(s) to read")
    if (!length(todo)) next
    tdef <- list(ext = as.vector(ext(target)), nrow = nrow(target), ncol = ncol(target))
    one <- function(k) {
      me_gdal_setup()
      tg <- rast(ext(tdef$ext), nrows = tdef$nrow, ncols = tdef$ncol, crs = me_sin_crs)
      tryCatch(me_read_date(P$feats[groups[[match(k, keys)]]], assets, tg, P$collection),
               error = function(e) structure(conditionMessage(e), class = "me_error"))
    }
    for (i in seq(1, length(todo), by = chunk)) {
      ks <- todo[i:min(length(todo), i + chunk - 1)]
      vals <- if (workers > 1) future.apply::future_lapply(ks, one, future.seed = TRUE,
                                                          future.packages = c("terra")) else lapply(ks, one)
      for (j in seq_along(ks)) res$products[[pr]]$done[[ks[j]]] <- vals[[j]]
      saveRDS(res, part)
      message(site, " ", pr, ": ", length(res$products[[pr]]$done), " of ", length(keys), " done")
    }
  }
  # final structure: per product an array (key x cell x layer), with the grid and the keys
  out <- list(site = site, created = Sys.time(), site_crs = crs(tmpl), site_ext = as.vector(ext(tmpl)),
              grid = list(ext = as.vector(ext(target)), nrow = nrow(target), ncol = ncol(target), crs = me_sin_crs),
              dates = dates, landsat_dates = ldates)
  for (pr in names(res$products)) {
    P <- res$products[[pr]]
    ok <- vapply(P$done, function(x) is.matrix(x), logical(1))
    errs <- P$done[!ok]
    keys <- names(P$done)[ok]
    if (!length(keys)) next
    arr <- simplify2array(P$done[keys])             # cell x layer x key
    arr <- aperm(arr, c(3, 1, 2))
    dimnames(arr) <- list(keys, NULL, colnames(P$done[[keys[1]]]))
    if (pr == "nbar") {
      rl <- arr[, , grep("^nbar_", dimnames(arr)[[3]]), drop = FALSE]
      if (max(rl, na.rm = TRUE) <= 1) stop("Reflectances are scaled to 0-1, not digital numbers: check terra::scoff()")
    }
    storage.mode(arr) <- "integer"
    out[[pr]] <- list(values = arr, keys = keys, errors = unlist(errs))
  }
  saveRDS(out, out_file)
  unlink(part)
  invisible(out)
}

run_modis_sites <- function(base, sites, out_dir = "modis_bridge", products = c("nbar", "daily"), months = 5:10,
                            workers = 16, step = 8, regular_months = 6:9) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (workers > 1) {
    envs <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", OMP_PROC_BIND = "false", KMP_AFFINITY = "disabled")
    future::plan(future::multisession, workers = workers, rscript_envs = envs)
    on.exit(future::plan(future::sequential), add = TRUE)
  }
  for (s in sites) {
    f <- file.path(out_dir, paste0(s, "_modis.rds"))
    if (file.exists(f)) { message(s, ": done already"); next }
    t0 <- Sys.time()
    modis_site(file.path(base, s), f, products = products, months = months, workers = workers, step = step,
               regular_months = regular_months)
    message(s, ": finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
  invisible(list.files(out_dir, pattern = "_modis\\.rds$", full.names = TRUE))
}

# prints the assets of one item of each collection and reads one small chip, so that the asset names and
# the access can be checked before a long run
diagnose_modis <- function(lon = 15.6, lat = 78.17, date = as.Date("2016-07-20")) {
  me_gdal_setup()
  cat("GDAL", terra::gdal(), " terra", as.character(utils::packageVersion("terra")), "\n")
  for (pr in names(me_collections)) {
    f <- me_search(me_collections[[pr]], c(lon, lat, lon, lat) + c(-0.01, -0.01, 0.01, 0.01), date, date)
    cat("\n", pr, me_collections[[pr]], ":", length(f), "item(s) on", format(date), "\n")
    if (!length(f)) next
    cat(" id:", f[[1]]$id, " platform:", me_platform(f[[1]]), "\n assets:", paste(names(f[[1]]$assets), collapse = ", "), "\n")
    tmpl <- rast(ext(project(vect(cbind(lon, lat), crs = "EPSG:4326"), me_sin_crs)) + 1500, resolution = me_res,
                 crs = me_sin_crs)
    a <- if (pr == "nbar") me_nbar_assets(1)[1] else me_daily_band(1)
    for (acc in c("token", "gdal")) {
      old <- options(me.access = acc, me.read_retries = 1)
      v <- try(me_read_asset(f[[1]], a, tmpl, me_collections[[pr]]), silent = TRUE)
      options(old)
      cat(" read", a, "(access", acc, "):", if (inherits(v, "try-error")) as.character(v) else paste(utils::head(v, 6), collapse = " "), "\n")
    }
  }
  invisible(NULL)
}

# HTTP-level check of one asset: status code and headers of a 1 kB range request, signed and unsigned, and GDAL's
# own error with CPL_DEBUG on (for when rast() says "file does not exist")
diagnose_http <- function(lon = 15.6, lat = 78.17, date = as.Date("2016-07-20"), collection = me_collections[["nbar"]],
                          asset = "Nadir_Reflectance_Band1") {
  f <- me_search(collection, c(lon, lat, lon, lat) + c(-0.01, -0.01, 0.01, 0.01), date, date)
  href <- f[[1]]$assets[[asset]]$href
  cat("href:", href, "\n")
  get <- function(u) {
    h <- curl::new_handle(range = "0-1023", followlocation = TRUE)
    r <- try(curl::curl_fetch_memory(u, handle = h), silent = TRUE)
    if (inherits(r, "try-error")) return(paste("curl error:", as.character(r)))
    paste0("status ", r$status_code, ", ", length(r$content), " bytes, type ",
           curl::parse_headers_list(r$headers)[["content-type"]] %||% "?",
           if (r$status_code >= 400) paste0("\n  body: ", substr(rawToChar(r$content), 1, 300)) else "")
  }
  tk <- me_token(href)
  tkc <- try(jsonlite::fromJSON(paste0("https://planetarycomputer.microsoft.com/api/sas/v1/token/", collection))$token,
             silent = TRUE)
  cat("unsigned:", get(href), "\n")
  cat("signed (account/container token):", get(paste0(href, "?", tk)), "\n")
  if (!inherits(tkc, "try-error")) cat("signed (collection token):       ", get(paste0(href, "?", tkc)), "\n")
  cat("proxy env:", paste(Sys.getenv(c("https_proxy", "HTTPS_PROXY", "no_proxy")), collapse = " | "), "\n")
  old <- Sys.getenv("CPL_DEBUG")
  Sys.setenv(CPL_DEBUG = "ON", CPL_CURL_VERBOSE = "NO")
  r <- try(terra::describe(paste0("/vsicurl/", href, "?", tk)), silent = TRUE)
  Sys.setenv(CPL_DEBUG = old)
  cat("gdalinfo:", if (inherits(r, "try-error")) as.character(r) else paste(utils::head(r, 8), collapse = "\n"), "\n")
  invisible(href)
}
