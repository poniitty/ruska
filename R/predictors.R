# Environmental predictors of a site for the post-hoc analyses (2026-12-21): topography, hydrology, land
# cover, solar radiation, snow (snowman, kinos) and the treeline, on the cube grid, in results/predictors.tif.

#' Environmental predictors of a site
#'
#' Builds the predictor layers that [greening_drivers()] and [treeline_greening()] use, on the cube grid,
#' from snowman's files and, where they exist, kinos' results:
#' * topography from the DEM (`predictors/COPDEM.tif`, else `ALOSDEM.tif`): `elevation` (m), `slope`
#'   (degrees), `northness`, `eastness` (sine of the slope times cosine / sine of the aspect: 0 on flat
#'   ground, +-1 on vertical faces), `northness_hill`, `eastness_hill` (the same of the hillside, the DEM
#'   smoothed over `hill_m`), `tpi_small`, `tpi_large` (elevation minus the mean within `tpi_m` metres:
#'   hollows negative, ridges positive), `twi` (topographic wetness index, ln(a / tan slope) with the D8
#'   upslope area per unit contour width a), `solar` (clear-sky direct radiation on the slope over the
#'   season window relative to flat ground, without cast shadows), `dist_stream` (m to the nearest cell
#'   with an upslope area of at least `stream_km2`);
#' * water and land cover: `dist_water` (m to water: ruska's water pixels or ESA WorldCover water),
#'   `landcover` (WorldCover code: 10 tree, 20 shrub, 30 grass, 60 bare, 70 snow and ice, 90 wetland,
#'   100 moss and lichen ...), `tree_share` (share of tree cover within `share_m` metres);
#' * snow: `snow_scd`, `snow_melt`, `snow_onset` (multi-year snow-cover days, melt-out and onset day from
#'   snowman's `snow_variables.tif`, where `snowman::calc_snow_variables()` has been run), and kinos' snow
#'   trends per decade (`kinos_scd_trend`, `kinos_sdd_trend`, `kinos_onset_trend`, from the longest period
#'   of `<site>/kinos/results/maps/trends_*.tif`) where kinos has been run in the same site folder;
#' * `dz_treeline` (m above the elevational treeline) where [find_treeline()] found one.
#'
#' @param cube A cube (or its directory).
#' @param hill_m,tpi_m,share_m Scales (m): hillside aspect, topographic position (two scales), tree share.
#' @param stream_km2 Upslope area from which a cell is a stream (km2).
#' @param force Build again even if `results/predictors.tif` is newer than its sources.
#' @return The SpatRaster (also `results/predictors.tif`), invisibly.
#' @examples
#' \dontrun{
#' # snowman's predictors/ (COPDEM.tif, ESALC.tif) must exist
#' p <- site_predictors(cube)
#' }
#' @export
site_predictors <- function(cube, hill_m = 300, tpi_m = c(150, 1000), share_m = 300, stream_km2 = 0.1,
                            force = FALSE) {
  cube <- open_cube(cube)
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  out_f <- out_path_peek(cube, "predictors.tif")
  srcs <- predictor_sources(cube)
  if (!force && file.exists(out_f) && all(file.mtime(srcs[file.exists(srcs)]) <= file.mtime(out_f))) {
    return(invisible(terra::rast(out_f)))
  }
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  on_grid <- function(r, method) {
    if (terra::compareGeom(r, tmpl, stopOnError = FALSE)) return(r)
    terra::project(r, tmpl, method = method)
  }
  L <- list()
  dem_f <- site_dem(cube)
  res <- terra::res(tmpl)[1]
  if (!is.null(dem_f)) {
    dem <- on_grid(terra::rast(dem_f)[[1]], "bilinear")
    names(dem) <- "elevation"
    ter <- terra::terrain(dem, v = c("slope", "aspect"), unit = "radians")
    L$elevation <- dem
    L$slope <- ter$slope * 180 / pi
    L$northness <- sin(ter$slope) * cos(ter$aspect)
    L$eastness <- sin(ter$slope) * sin(ter$aspect)
    hs <- smooth_mean(dem, hill_m)
    th <- terra::terrain(hs, v = c("slope", "aspect"), unit = "radians")
    L$northness_hill <- sin(th$slope) * cos(th$aspect)
    L$eastness_hill <- sin(th$slope) * sin(th$aspect)
    L$tpi_small <- dem - smooth_mean(dem, tpi_m[1])
    L$tpi_large <- dem - smooth_mean(dem, tpi_m[2])
    acc <- d8_accumulation(dem)                         # upslope cells incl. the cell itself
    a <- acc * res                                      # upslope area per unit contour width (m)
    L$twi <- log(a / terra::clamp(tan(ter$slope), lower = 0.001))
    st <- terra::ifel(acc * res^2 / 1e6 >= stream_km2, 1, NA)
    if (terra::global(st, "notNA")[1, 1] > 0) L$dist_stream <- terra::distance(st)
    L$solar <- solar_index(cube, ter$slope, ter$aspect)
  } else {
    message("No DEM in ", file.path(site_dir, "predictors"), ": no topographic predictors")
  }
  lc <- landcover_codes(cube)
  wf <- ruska_file(cube, "water.tif")
  wat <- if (file.exists(wf)) terra::values(terra::rast(wf, lyrs = 1), mat = FALSE) >= 0.5 else rep(FALSE, terra::ncell(tmpl))
  if (!is.null(lc)) wat <- wat | (!is.na(lc) & lc == 80)
  if (any(wat %in% TRUE)) {
    w <- terra::rast(tmpl, vals = ifelse(wat %in% TRUE, 1, NA))
    L$dist_water <- terra::distance(w)
  }
  if (!is.null(lc)) {
    L$landcover <- terra::rast(tmpl, vals = lc)
    tr <- terra::rast(tmpl, vals = ifelse(is.na(lc), NA, as.numeric(lc == 10)))
    L$tree_share <- smooth_mean(tr, share_m)
  }
  # snow: snowman's multi-year snow variables, kinos' snow trends
  sv_f <- file.path(site_dir, "snow_variables.tif")
  if (file.exists(sv_f)) {
    sv <- terra::rast(sv_f)
    for (nm in intersect(c("scd", "melt", "ns"), names(sv))) {
      L[[paste0("snow_", c(scd = "scd", melt = "melt", ns = "onset")[[nm]])]] <- on_grid(sv[[nm]], "bilinear")
    }
  }
  kf <- kinos_trend_file(site_dir)
  if (!is.null(kf)) {
    kr <- terra::rast(kf)
    for (nm in intersect(c("scd_trend", "sdd_trend", "onset_trend"), names(kr))) {
      L[[paste0("kinos_", nm)]] <- on_grid(kr[[nm]], "bilinear")
    }
  }
  tl <- ruska_file(cube, "treeline.tif")
  if (file.exists(tl)) L$dz_treeline <- terra::rast(tl)[["dz_treeline"]]
  if (!length(L)) stop("No predictors could be made for ", cube$meta$site_name, call. = FALSE)
  for (nm in names(L)) names(L[[nm]]) <- nm
  out <- terra::rast(unname(L))
  f <- out_path(cube, "predictors.tif")
  terra::writeRaster(out, f, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  message("Predictors written (", terra::nlyr(out), " layers: ", paste(names(out), collapse = ", "), ")")
  invisible(terra::rast(f))
}

# Internal: where a results file is written, without creating the folder or removing an old copy
out_path_peek <- function(cube, name) file.path(ruska_dirs(cube)$results, name)

# Internal: files the predictors are made from (rebuilt when one is newer)
predictor_sources <- function(cube) {
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  c(site_dem(cube), file.path(site_dir, "predictors", "ESALC.tif"), file.path(site_dir, "snow_variables.tif"),
    kinos_trend_file(site_dir), ruska_file(cube, "water.tif"), ruska_file(cube, "treeline.tif"))
}

# Internal: kinos' snow trend map of the longest period (<site>/kinos/results/maps/trends_<y1>_<y2>.tif)
kinos_trend_file <- function(site_dir) {
  f <- list.files(file.path(site_dir, "kinos", "results", "maps"), pattern = "^trends_[0-9]{4}_[0-9]{4}\\.tif$",
                  full.names = TRUE)
  if (!length(f)) return(NULL)
  y <- regmatches(basename(f), regexpr("[0-9]{4}_[0-9]{4}", basename(f)))
  len <- vapply(strsplit(y, "_"), function(p) diff(as.numeric(p)), numeric(1))
  f[which.max(len)]
}

# Internal: mean within a circle of radius r_m (m), on a coarser grid where the window would be large
smooth_mean <- function(r, r_m) {
  res <- terra::res(r)[1]
  r_m <- min(r_m, 0.5 * res * min(terra::nrow(r), terra::ncol(r)))     # a site smaller than the window
  fact <- max(1L, floor(r_m / (4 * res)))
  a <- if (fact > 1) terra::aggregate(r, fact, mean, na.rm = TRUE) else r
  w <- terra::focalMat(a, r_m, type = "circle")
  w[w > 0] <- 1
  s <- terra::focal(a, w, fun = "mean", na.rm = TRUE)
  if (fact > 1) s <- terra::resample(s, r, method = "bilinear")
  s
}

# Internal: D8 flow accumulation (number of upslope cells incl. the cell itself); pits and flats end paths
d8_accumulation <- function(dem) {
  nr <- terra::nrow(dem); nc <- terra::ncol(dem)
  z <- terra::values(dem, mat = FALSE)
  n <- length(z)
  ok <- which(is.finite(z))
  # steepest downslope neighbour of every cell (distance-weighted drop)
  rr <- (seq_len(n) - 1L) %/% nc + 1L; cc <- (seq_len(n) - 1L) %% nc + 1L
  best <- rep(NA_integer_, n); bdrop <- rep(0, n)
  for (dr in -1:1) for (dc in -1:1) {
    if (dr == 0 && dc == 0) next
    r2 <- rr + dr; c2 <- cc + dc
    inside <- r2 >= 1 & r2 <= nr & c2 >= 1 & c2 <= nc
    j <- ifelse(inside, (r2 - 1L) * nc + c2, NA_integer_)
    drop <- (z - z[j]) / sqrt(dr^2 + dc^2)
    better <- !is.na(drop) & drop > bdrop
    best[better] <- j[better]; bdrop[better] <- drop[better]
  }
  acc <- rep(1, n)
  ord <- ok[order(z[ok], decreasing = TRUE)]
  to <- best[ord]
  for (i in seq_along(ord)) {
    t <- to[i]
    if (!is.na(t)) acc[t] <- acc[t] + acc[ord[i]]
  }
  acc[!is.finite(z)] <- NA
  terra::rast(dem, vals = acc)
}

# Internal: clear-sky direct beam on the slope relative to flat ground, summed over the season window
# (every 7th day, every 30 min of daylight), without cast shadows
solar_index <- function(cube, slope, aspect) {
  e <- cube$meta$extent
  ctr <- terra::project(terra::vect(cbind(mean(e[1:2]), mean(e[3:4])), crs = cube$meta$crs), "EPSG:4326")
  lat <- terra::geom(ctr)[1, "y"] * pi / 180
  doys <- season_window_doys(cube)
  s <- terra::values(slope, mat = FALSE); a <- terra::values(aspect, mat = FALSE)
  num <- numeric(length(s)); den <- 0
  days <- if (doys[2] >= doys[1]) seq(doys[1], doys[2], by = 7) else
    ((seq(doys[1], doys[2] + 365, by = 7) - 1) %% 365) + 1
  for (d in days) {
    decl <- 23.44 * pi / 180 * sin(2 * pi * (284 + d) / 365)
    for (h in seq(-11.75, 11.75, by = 0.5)) {
      ha <- h * 15 * pi / 180
      sin_el <- sin(lat) * sin(decl) + cos(lat) * cos(decl) * cos(ha)
      if (sin_el <= 0.05) next
      el <- asin(sin_el)
      az <- atan2(-cos(decl) * sin(ha), cos(lat) * sin(decl) - sin(lat) * cos(decl) * cos(ha))
      az <- (az + 2 * pi) %% (2 * pi)
      cosi <- pmax(0, sin_el * cos(s) + cos(el) * sin(s) * cos(az - a))
      tr <- 0.75^(1 / sin_el)                          # clear-sky transmittance by air mass
      num <- num + tr * cosi; den <- den + tr * sin_el
    }
  }
  terra::rast(slope, vals = ifelse(is.finite(s), num / den, NA))
}

# Internal: the season window of the site as days of the year (priors), else June-August; may wrap
# over the year's end (then the second day is smaller)
season_window_doys <- function(cube) {
  pf <- file.path(cube$dir, "priors.rds")
  if (file.exists(pf)) {
    ax <- readRDS(pf)$axis
    if (!is.null(ax$window) && all(is.finite(ax$window))) return(round(season_doy(ax$window, ax$start_doy)))
  }
  c(152, 243)
}
