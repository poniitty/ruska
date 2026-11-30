#' Solar position
#'
#' Approximate solar elevation and azimuth (low-precision astronomical formulas, accurate to a few
#' tenths of a degree, which is ample for screening and illumination). Used by [build_cube()] for
#' scenes whose catalogue entry lacks the sun angles.
#'
#' @param time Times (POSIXct, or anything `as.POSIXct()` takes; interpreted as UTC).
#' @param lon,lat Longitude and latitude (degrees).
#' @return A list with `elevation` (degrees above the horizon) and `azimuth` (degrees clockwise
#'   from north).
#' @export
#' @examples
#' solar_position(as.POSIXct("2021-07-01 10:20", tz = "UTC"), lon = 20.82, lat = 69.06)
solar_position <- function(time, lon, lat) {
  t <- as.POSIXct(time, tz = "UTC")
  n <- as.numeric(t) / 86400 + 2440587.5 - 2451545.0     # days since J2000.0
  rad <- pi / 180
  L <- (280.460 + 0.9856474 * n) %% 360                   # mean longitude
  g <- ((357.528 + 0.9856003 * n) %% 360) * rad           # mean anomaly
  lambda <- (L + 1.915 * sin(g) + 0.020 * sin(2 * g)) * rad
  eps <- (23.439 - 0.0000004 * n) * rad
  ra <- atan2(cos(eps) * sin(lambda), cos(lambda))
  dec <- asin(sin(eps) * sin(lambda))
  gmst <- (18.697374558 + 24.06570982441908 * n) %% 24
  ha <- ((gmst * 15 + lon) * rad) - ra
  la <- lat * rad
  el <- asin(sin(la) * sin(dec) + cos(la) * cos(dec) * cos(ha))
  az <- atan2(-sin(ha), tan(dec) * cos(la) - sin(la) * cos(ha))
  list(elevation = el / rad, azimuth = (az / rad) %% 360)
}

# Internal: acquisition time (UTC) from the date and the HHMMSS time of the file name
s2_acquisition_time <- function(date, time) {
  as.POSIXct(paste(format(as.Date(date)), sprintf("%06d", as.integer(time))), format = "%Y-%m-%d %H%M%S",
             tz = "UTC")
}
