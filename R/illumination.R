# Illumination geometry of the observations: terrain from the site's DEM and the scenes' sun angles.
# Used by the sensor harmonisation (sensor_offsets(), pm_block_data()): the sensor-independent
# illumination terms are estimated together with the sensor offsets, so that a sensor observing under a
# different sun (Landsat 7's drifted orbit, the few near-noon paths of the early years at high latitude)
# is not mistaken for a sensor difference, and the reflectance-scaled indices (NIRv) do not carry the
# terrain illumination of the scene into the curves.

#' Terrain layers of a cube (slope and aspect)
#'
#' Computes slope and aspect (radians) on the cube grid from a DEM and writes them as terrain.tif in the
#' cube directory. By default the DEM is snowman's DEM of the site ([site_dem()]: `predictors/COPDEM.tif`,
#' Copernicus GLO-30, or `predictors/ALOSDEM.tif` of older snowman versions). terrain.tif is recomputed when
#' the DEM file is newer than it (e.g. a site moved from ALOS to Copernicus); the illumination terms of the
#' harmonisation then change, so rerun [sensor_offsets()] and the later steps.
#'
#' @param cube A cube (see [open_cube()]) or its directory.
#' @param dem DEM file or SpatRaster (default [site_dem()]).
#' @param force Recompute when terrain.tif exists.
#' @return The terrain.tif file name (invisibly), or NULL when no DEM was found.
#' @export
terrain_layers <- function(cube, dem = NULL, force = FALSE) {
  cube <- open_cube(cube)
  f <- file.path(cube$dir, "terrain.tif")
  if (is.null(dem)) {
    dem <- site_dem(cube)
    if (is.null(dem)) return(invisible(if (file.exists(f)) f else NULL))
    if (file.exists(f) && !force && file.mtime(dem) > file.mtime(f)) {
      message("terrain.tif is older than ", basename(dem), ": recomputed from it; rerun sensor_offsets() and the ",
              "later steps so that the illumination terms use the new terrain")
      force <- TRUE
    }
  }
  if (file.exists(f) && !force) return(invisible(f))
  if (is.character(dem)) dem <- terra::rast(dem)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  if (!terra::compareGeom(dem, tmpl, stopOnError = FALSE)) {
    # slopes from the DEM's own grid (a buffer of one cell), then onto the cube grid
    e <- terra::ext(tmpl) + 2 * max(terra::res(dem))
    dem <- terra::crop(terra::project(dem, terra::crs(tmpl)), e)
    sl <- terra::resample(terra::terrain(dem, "slope", unit = "radians"), tmpl)
    as <- terra::resample(terra::terrain(dem, "aspect", unit = "radians"), tmpl)
  } else {
    sl <- terra::terrain(dem, "slope", unit = "radians")
    as <- terra::terrain(dem, "aspect", unit = "radians")
  }
  r <- c(sl, as)
  # edge cells (no neighbours): flat
  v <- terra::values(r)
  v[is.na(v[, 1]), 1] <- 0
  v[is.na(v[, 2]), 2] <- 0
  terra::values(r) <- v
  names(r) <- c("slope", "aspect")
  terra::writeRaster(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
  invisible(f)
}

#' The DEM of a cube's site
#'
#' snowman's DEM in the site's predictors folder: `COPDEM.tif` (Copernicus GLO-30, snowman from December 2026)
#' when it exists, else `ALOSDEM.tif` (ALOS World 3D, earlier snowman versions).
#'
#' @param cube A cube (see [open_cube()]) or its directory.
#' @return The file name, or NULL when the site has neither.
#' @export
site_dem <- function(cube) {
  cube <- open_cube(cube)
  if (is.null(cube$meta$base_dir) || is.null(cube$meta$site_name)) return(NULL)
  pd <- file.path(cube$meta$base_dir, cube$meta$site_name, "predictors")
  for (f in file.path(pd, c("COPDEM.tif", "ALOSDEM.tif"))) if (file.exists(f)) return(f)
  NULL
}

# Internal: terrain features of every cell (matrix: elevation in m, slope in radians, northness = sin(slope)
# x cos(aspect)) from snowman's DEM, for the clusters; NULL without a DEM
terrain_features <- function(cube, dem = NULL) {
  if (is.null(terrain_layers(cube, dem = dem))) return(NULL)
  tv <- terra::values(terra::rast(file.path(cube$dir, "terrain.tif")))
  if (is.null(dem)) dem <- site_dem(cube)
  if (is.null(dem)) return(NULL)
  if (is.character(dem)) dem <- terra::rast(dem)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  el <- if (terra::compareGeom(dem, tmpl, stopOnError = FALSE)) dem else terra::project(dem, tmpl, method = "bilinear")
  e <- terra::values(el)[, 1]
  e[!is.finite(e)] <- stats::median(e, na.rm = TRUE)
  cbind(elevation = e, slope = tv[, 1], northness = sin(tv[, 1]) * cos(tv[, 2]))
}

# Internal: the typical sun geometry of each scene's day of year (harmonic regression over the cube's
# scenes: elevation, and the azimuth through its sine and cosine), so that only the differences between
# scenes of the same season (overpass time, path, orbit drift) remain as illumination departures
sun_typical <- function(scenes) {
  a <- 2 * pi * scenes$doy / 365.25
  H <- cbind(1, sapply(1:3, function(k) cbind(sin(k * a), cos(k * a))))
  H <- matrix(H, nrow(scenes))
  # multi-sensor (Landsat) cubes: the typical sun is the reference sensor's (OLI), so that dsun is the sun
  # elevation difference that an earlier or later overpass than OLI's makes (as dsun of the global pair model)
  ref <- rep(TRUE, nrow(scenes))
  # (nominal-time OLI scenes only: off-nominal evening acquisitions at high latitude, class OLIe, would pull
  # the typical sun towards a mixture of two overpass times and azimuths)
  cls <- sensor_class(scenes)
  if (!is.null(cls) && sum(cls == "OLI", na.rm = TRUE) >= 30 &&
      length(unique(stats::na.omit(scenes$sensor))) > 1) ref <- !is.na(cls) & cls == "OLI"
  fit <- function(y) {
    ok <- is.finite(y) & ref
    co <- qr.coef(qr(H[ok, , drop = FALSE]), y[ok])
    co[is.na(co)] <- 0
    drop(H %*% co)
  }
  az <- scenes$sun_azimuth * pi / 180
  list(el = fit(scenes$sun_elevation), az = atan2(fit(sin(az)), fit(cos(az))) * 180 / pi)
}

# Internal: illumination covariates of the observations of rows row..row+nrows-1 at scenes cols:
# dcosi = terrain part of the local illumination cos(i) minus that under the season's typical sun
# (pixel x scene; 0 without terrain), dsun = sun elevation minus the season's typical (degrees, by scene),
# sec = 1 / sin(sun elevation) - 1 / sin(35 deg) (air mass; by scene)
illum_covariates <- function(cube, row, nrows, cols) {
  sc <- cube$scenes
  st <- sun_typical(sc)
  el <- sc$sun_elevation[cols] * pi / 180
  az <- sc$sun_azimuth[cols] * pi / 180
  el0 <- st$el[cols] * pi / 180
  az0 <- st$az[cols] * pi / 180
  out <- list(dsun = sc$sun_elevation[cols] - st$el[cols], sec = 1 / sin(pmax(el, 0.05)) - 1 / sin(35 * pi / 180),
              dcosi = NULL)
  f <- file.path(cube$dir, "terrain.tif")
  if (file.exists(f)) {
    tv <- terra::values(terra::rast(f), row = row, nrows = nrows, mat = TRUE)
    sl <- tv[, 1]
    as <- tv[, 2]
    sl[!is.finite(sl)] <- 0
    as[!is.finite(as)] <- 0
    # cos(i) - sin(el): the part of the illumination that a flat surface does not have
    ci <- function(e, a) outer(cos(sl) - 1, sin(e)) + outer(sin(sl), cos(e)) * cos(outer(-as, a, "+"))
    out$dcosi <- ci(el, az) - ci(el0, az0)
    # cos(i) itself (sun incidence on the slope; pixel x scene): the sensors' offsets differ with it
    out$ci <- outer(cos(sl), sin(el)) + outer(sin(sl), cos(el)) * cos(outer(-as, az, "+"))
    # deep shade (max(0, 0.3 - cos i)) minus that under the typical sun: the non-linear part of the
    # illumination physics, shared by all sensors (781-area pairs: NDVI -0.02..-0.07 per unit)
    ci0 <- outer(cos(sl), sin(el0)) + outer(sin(sl), cos(el0)) * cos(outer(-as, az0, "+"))
    # pmax() keeps the attributes of its first argument (here the scalar), so the matrix shape is restored:
    # sensor_data() indexes it with a (pixel, scene) matrix index, which on a plain vector returns twice as
    # many values and doubled every observation of step 1 (2026-12-13 to 2026-12-23)
    out$ddark <- matrix(pmax(0, 0.3 - out$ci) - pmax(0, 0.3 - ci0), nrow(out$ci), ncol(out$ci))
    out$ddark[!is.finite(out$ddark)] <- 0
    # cos i under the typical (OLI) sun of the day: the pixel's own terrain shading, independent of the
    # scene's acquisition time (the key of the shade-darkness surface, shade_key = "intrinsic")
    out$ci0 <- ci0
  }
  out
}
