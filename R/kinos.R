# Reading the outputs of the sibling package kinos (daily weather and yearly snow maps) onto the cube grid.

#' Weather and snow from kinos on the cube grid
#'
#' Reads what kinos wrote for the same site: the daily weather of the landscape (ERA5-Land cells,
#' `kinos/weather/cells.csv` and `daily.csv.gz`) and the yearly snow maps (`kinos/results/maps/
#' <metric>_annual.tif`: snow disappearance `sdd`, and where present onset `onset` and duration `scd`,
#' in days of kinos' hydrological year). The weather of the landscape is the weighted mean of its cells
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
#' @return A list of class `ruska_kinos`: `daily` (data frame: date, T (degC), P (mm), SW (W m-2), Td,
#'   VPD (kPa), landscape means at `z_ref`), `z_ref`, `lapse_rate`, `hydro_start_month`, `snow` (a list of
#'   matrices, pixels x hydrological years, of dates as numbers (days since 1970-01-01): `sdd`, and
#'   `onset` where present), `snow_years`, `elev` (pixel elevation on the cube grid, m, from the site DEM)
#'   and `dir`.
#' @examples
#' \dontrun{
#' # after kinos' weather and maps for the same site
#' kn <- read_kinos(cube)
#' range(kn$daily$date); dim(kn$snow$sdd)
#' }
#' @export
read_kinos <- function(cube, kinos_dir = NULL, hydro_start_month = NULL, lapse_rate = NULL) {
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
  for (m in c("sdd", "onset")) {
    f <- file.path(kinos_dir, "results", "maps", paste0(m, "_annual.tif"))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    r <- on_grid(r, tmpl, method = "near")
    yrs <- as.integer(names(r))
    v <- terra::values(r)
    start <- as.numeric(as.Date(sprintf("%d-%02d-01", yrs - (hydro_start_month > 1L), hydro_start_month)))
    snow[[m]] <- sweep(v, 2, start - 1, "+")
    colnames(snow[[m]]) <- yrs
    snow_years <- yrs
  }
  if (!length(snow)) warning("no kinos snow maps (results/maps/sdd_annual.tif): snow features will be NA")
  dem <- site_dem(cube)
  elev <- if (!is.null(dem)) as.numeric(terra::values(on_grid(terra::rast(dem), tmpl, method = "bilinear"))) else
    rep(z_ref, terra::ncell(tmpl))
  structure(list(daily = daily, z_ref = z_ref, lapse_rate = lapse_rate, hydro_start_month = hydro_start_month,
                 snow = snow, snow_years = snow_years, elev = elev, dir = kinos_dir), class = "ruska_kinos")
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
