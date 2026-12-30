# Reading the outputs of the sibling package kinos (daily weather and yearly snow maps) onto the cube grid.

#' Weather and snow from kinos on the cube grid
#'
#' Reads what kinos wrote for the same site: the daily weather of the landscape (ERA5-Land cells,
#' `kinos/weather/cells.csv` and `daily.csv.gz`) and the yearly snow maps (`kinos/results/maps/
#' <metric>_annual.tif`: snow disappearance `sdd`, and where present onset `onset` and duration `scd`,
#' in days of kinos' hydrological year; a melt-out of 366 or more, kinos' code for snow that survived the
#' summer, is read as no melt-out). The weather of the landscape is the weighted mean of its cells
#' (kinos' weights) at their weighted mean elevation; air temperature at a pixel is taken from it with
#' kinos' lapse rate (`weather$lapse_rate` in `kinos.rds`, -6.5 degC per km by default). Snow days are
#' converted to dates, so they can be placed in ruska's season-years whatever kinos' hydrological year.
#'
#' Climate never enters ruska's phenology models: these inputs serve only [climate_response()], which
#' relates the fitted greenness to climate afterwards.
#'
#' @param cube A cube (or its directory).
#' @param kinos_dir kinos' folder of the site. Default `<base_dir>/<site>/kinos`.
#' @param hydro_start_month First month of kinos' hydrological year (named by the year it ends in).
#'   Default from `kinos.rds`, else 9 (September).
#' @param lapse_rate Temperature lapse rate (degC per m). Default from `kinos.rds`, else -0.0065.
#' @param fill_gaps Fill the land pixels that kinos' snow maps leave out (forests, built-up land): each such
#'   pixel gets a mean over the years from a regression on terrain (elevation, slope, northness, eastness,
#'   topographic position) fitted on the open ground, plus the residuals of the nearby open ground, and each
#'   year the anomaly of the nearby open ground (block means on a grid of up to ~150 cells across). The
#'   filled values are the snow such a pixel would have on open ground nearby, not a measurement under the
#'   canopy; `snow_imputed` marks them.
#' @return A list of class `ruska_kinos`: `daily` (data frame: date, T (degC), P (mm), SW (W m-2), Td,
#'   VPD (kPa), landscape means at `z_ref`), `z_ref`, `lapse_rate`, `hydro_start_month`, `snow` (a list of
#'   matrices, pixels x hydrological years, of dates as numbers (days since 1970-01-01): `sdd`, and
#'   `onset` where present), `snow_years`, `snow_imputed` (logical per pixel: filled by `fill_gaps`), `elev` (pixel elevation on the cube grid, m, from the site DEM)
#'   and `dir`.
#' @examples
#' \dontrun{
#' # after kinos' weather and maps for the same site
#' kn <- read_kinos(cube)
#' range(kn$daily$date); dim(kn$snow$sdd)
#' }
#' @export
read_kinos <- function(cube, kinos_dir = NULL, hydro_start_month = NULL, lapse_rate = NULL, fill_gaps = TRUE) {
  cube <- open_cube(cube)
  if (is.null(kinos_dir)) kinos_dir <- file.path(cube$meta$base_dir, cube$meta$site_name, "kinos")
  wf <- file.path(kinos_dir, "weather", c("cells.csv", "daily.csv.gz"))
  if (!all(file.exists(wf))) stop("kinos weather not found in ", file.path(kinos_dir, "weather"),
                                  " (run kinos' get_weather() for the site, or give kinos_dir)")
  ks <- file.path(kinos_dir, "kinos.rds")
  kset <- if (file.exists(ks)) tryCatch(readRDS(ks), error = function(e) NULL) else NULL
  if (is.null(hydro_start_month)) {
    hydro_start_month <- kset$detected$season$hydro_start_month
    if (is.null(hydro_start_month) || is.na(hydro_start_month)) hydro_start_month <- 9L
  }
  if (is.null(lapse_rate)) {
    lapse_rate <- kset$settings$weather$lapse_rate
    if (is.null(lapse_rate)) lapse_rate <- -0.0065
  }
  cells <- utils::read.csv(wf[1])
  d <- utils::read.csv(gzfile(wf[2]))
  d$date <- as.Date(d$date)
  w <- cells$weight[match(d$cell_id, cells$cell_id)]
  w[is.na(w)] <- 0
  vars <- intersect(c("T", "P", "SW", "Td", "VPD"), names(d))
  # variables without values, or with values for a part of the days only, are left out: weather from daily rasters has no
  # humidity, for example
  lack <- vars[vapply(vars, function(v) mean(!is.finite(d[[v]])) > 0.05, logical(1))]
  if (length(lack)) message("The weather of kinos has no complete series of ", paste(lack, collapse = ", "), ": left out")
  vars <- setdiff(vars, lack)
  key <- as.integer(d$date)
  sw <- tapply(w, key, sum)
  daily <- data.frame(date = as.Date(as.integer(names(sw)), origin = "1970-01-01"))
  for (v in vars) {
    x <- d[[v]]; ok <- !is.na(x)
    num <- tapply((x * w)[ok], key[ok], sum)
    den <- tapply(w[ok], key[ok], sum)
    daily[[v]] <- as.numeric(num[match(names(sw), names(num))] / den[match(names(sw), names(den))])
  }
  daily <- daily[order(daily$date), ]
  # fill single missing days so that the cumulative sums of the windows work on a regular calendar
  full <- data.frame(date = seq(min(daily$date), max(daily$date), by = 1))
  daily <- merge(full, daily, all.x = TRUE)
  for (v in vars) if (anyNA(daily[[v]])) daily[[v]] <- stats::approx(seq_along(daily[[v]]), daily[[v]],
                                                                       seq_along(daily[[v]]), rule = 2)$y
  z_ref <- sum(cells$elev * cells$weight) / sum(cells$weight)

  tmpl <- cube_template(cube)
  snow <- list(); snow_years <- NULL
  mapped <- list()                                               # pixels that kinos has values for
  for (m in c("sdd", "onset")) {
    f <- file.path(kinos_dir, "results", "maps", paste0(m, "_annual.tif"))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    r <- on_grid(r, tmpl, method = "near")
    yrs <- as.integer(names(r))
    v <- terra::values(r)
    mapped[[m]] <- rowSums(!is.na(v)) > 0
    # kinos writes 367 where the snow survived the summer (its yearly maps smooth that value, so a cell at
    # the edge of perennial snow can hold 366.x): no melt-out date, not a melt-out in early autumn
    if (m == "sdd") v[!is.na(v) & v >= 366] <- NA
    start <- as.numeric(as.Date(sprintf("%d-%02d-01", yrs - (hydro_start_month > 1L), hydro_start_month)))
    snow[[m]] <- sweep(v, 2, start - 1, "+")
    colnames(snow[[m]]) <- yrs
    snow_years <- yrs
  }
  if (!length(snow)) warning("no kinos snow maps (results/maps/sdd_annual.tif): snow features will be NA")
  dem <- site_dem(cube)
  demr <- if (!is.null(dem)) on_grid(terra::rast(dem)[[1]], tmpl, method = "bilinear") else NULL
  elev <- if (!is.null(demr)) as.numeric(terra::values(demr)) else rep(z_ref, terra::ncell(tmpl))
  # kinos leaves forests (and built-up land) out of its snow maps: fill those land pixels (fill_snow_gaps()). Ground whose
  # snow survives every summer is no such gap: kinos has values there, and it stays without a melt-out date
  imputed <- rep(FALSE, terra::ncell(tmpl))
  if (fill_gaps && length(snow) && !is.null(demr)) {
    land <- snow_land(cube, tmpl)
    topo <- topo_covariates(demr)
    for (m in names(snow)) {
      undated <- mapped[[m]] & rowSums(is.finite(snow[[m]])) == 0
      f <- fill_snow_gaps(snow[[m]], topo, terra::nrow(tmpl), terra::ncol(tmpl), land & !undated)
      snow[[m]] <- f$values
      imputed <- imputed | f$imputed
    }
    if (any(imputed)) message("kinos snow maps filled for ", sum(imputed), " land pixels without snow values (",
                              round(100 * mean(imputed[land]), 1), " % of land; forests)")
  }
  structure(list(daily = daily, z_ref = z_ref, lapse_rate = lapse_rate, hydro_start_month = hydro_start_month,
                 snow = snow, snow_years = snow_years, snow_imputed = imputed, elev = elev, dir = kinos_dir),
            class = "ruska_kinos")
}

# Internal: land pixels for snow gap filling (not water, shore, built-up land or fields)
snow_land <- function(cube, tmpl) {
  m <- read_water_mask(cube, 1, terra::nrow(tmpl))
  land <- if (is.null(m)) rep(TRUE, terra::ncell(tmpl)) else !m
  lc <- landcover_codes(cube)
  if (!is.null(lc)) land <- land & !(lc %in% c(40, 50, 80))
  land
}

# Internal: fill the land pixels that have no value in any year of a yearly snow matrix (pixels x years,
# dates as numbers): the pixel's mean over the years from a regression on terrain plus the nearby open
# ground's residuals (impute_surface()), plus each year's anomaly of the nearby open ground
# (spread_stack()). Pixels with values in some years keep their values (a missing year can mean no snow).
fill_snow_gaps <- function(S, topo, nr, nc, land) {
  has <- rowSums(is.finite(S)) > 0
  gap <- land & !has
  if (!any(gap) || sum(has) < 50) return(list(values = S, imputed = gap & FALSE))
  # per year relative to its column (dates differ by year), so means and anomalies are in days
  base <- apply(S, 2, stats::median, na.rm = TRUE)
  base[!is.finite(base)] <- 0
  D <- sweep(S, 2, base, "-")
  mu <- rowMeans(D, na.rm = TRUE); mu[!has] <- NA
  mfill <- impute_surface(mu, topo, nr, nc, land | has)
  A <- D - mu
  Af <- spread_stack(A, nr, nc, known = has, gap = gap)
  S2 <- S
  S2[gap, ] <- sweep(Af[gap, , drop = FALSE] + mfill[gap], 2, base, "+")
  list(values = S2, imputed = gap)
}

#' @export
print.ruska_kinos <- function(x, ...) {
  cat("kinos inputs:", format(min(x$daily$date)), "to", format(max(x$daily$date)), "daily weather at",
      round(x$z_ref), "m; snow maps:", paste(names(x$snow), collapse = ", "),
      if (length(x$snow_years)) paste0("(", min(x$snow_years), "-", max(x$snow_years), ")"), "\n")
  invisible(x)
}

# Internal: a one-layer raster with the cube's grid
cube_template <- function(cube) {
  f <- ruska_file(cube, "water.tif")
  if (!file.exists(f)) f <- file.path(cube$dir, "B04.tif")
  terra::rast(f)[[1]]
}

# Internal: a raster on the cube's grid (cropped when the grids are aligned, else projected / resampled)
on_grid <- function(r, tmpl, method = "near") {
  if (!terra::same.crs(r, tmpl)) return(terra::project(r, tmpl, method = method))
  rx <- terra::res(r); tx <- terra::res(tmpl)
  dx <- (terra::xmin(tmpl) - terra::xmin(r)) / tx[1]; dy <- (terra::ymax(r) - terra::ymax(tmpl)) / tx[2]
  aligned <- all(abs(rx - tx) < 1e-6) && abs(dx - round(dx)) < 1e-6 && abs(dy - round(dy)) < 1e-6
  if (aligned) {
    out <- terra::extend(terra::crop(r, tmpl, snap = "near"), tmpl)
    if (isTRUE(terra::compareGeom(out, tmpl, stopOnError = FALSE))) return(out)
  }
  terra::resample(r, tmpl, method = method)
}
