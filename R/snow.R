#' Snow melt-out and snow-on dates per pixel and season-year
#'
#' Estimates, for every pixel and season-year, the day the pixel became snow-free in spring (melt-out)
#' and the day persistent snow returned in autumn (snow-on), with the interval that brackets each. The
#' snow state of every clear observation comes from the snowman snow probability (`p_snow`; snow at
#' >= `p_snow_min`, snow-free below `p_snow_free`, in between ambiguous and skipped); scenes without a
#' snowman classification fall back to Sen2Cor's SCL (11 snow, 4/5 snow-free), which is less reliable.
#' Clear means a snowman cloud probability <= `max_p_cloud` (SCL not cloud, shadow, cirrus or no data
#' for unclassified scenes) and the sun at least `min_sun` degrees high.
#'
#' Melt-out is searched in spring (from the start of the season-year to the pixel's typical NDVI peak):
#' the last snow observation (`melt_lo`) and the first snow-free one after it (`melt_hi`) bracket it,
#' and `melt_doy` is their midpoint. A single snow observation with snow-free ones within `ephemeral`
#' days on both sides is a passing snowfall and does not count. `melt_se` = (melt_hi - melt_lo) /
#' sqrt(12), the standard deviation of a date spread evenly over the bracket. When the first clear spring
#' observation is already snow-free, the melt-out was earlier (`melt_flag` 1, only `melt_hi`); when
#' snow lasts through spring (`melt_flag` 2, only `melt_lo`); bracketed: `melt_flag` 0. Snow-on is the
#' mirror image after the NDVI peak (`snowon_*`; flag 1: snow already at the first clear autumn
#' observation after the peak, 2: no snow observed by the end of the season-year).
#'
#' This is an output only: the phenology models use snow only to exclude observations. Melt-out here is
#' the day the pixel became mostly snow-free (snowman's snow class), so sub-pixel snow patches can
#' remain; under dense canopies (birch forest) the ground snow is partly hidden and melt-out may be
#' read early.
#'
#' @param cube A `ruska_cube`.
#' @param p_snow_min,p_snow_free Snowman snow probability (%) for snow and for snow-free.
#' @param max_p_cloud Largest snowman cloud probability (%) of a clear observation.
#' @param min_sun Lowest sun elevation (degrees).
#' @param ephemeral Days: a lone snow observation with snow-free ones this close on both sides is
#'   ignored.
#' @param file Output file name in the cube folder.
#' @param rows Rows per block.
#' @return The written `SpatRaster` (invisibly). Layers per season-year `<year>_melt_doy`, `_melt_lo`,
#'   `_melt_hi`, `_melt_se`, `_melt_flag`, `_snowon_doy`, `_snowon_lo`, `_snowon_hi`, `_snowon_flag`, and
#'   over the years `melt_median`, `melt_sd`, `melt_n` (bracketed years only; days of year).
#' @export
snow_dates <- function(cube, p_snow_min = 50, p_snow_free = 20, max_p_cloud = 30, min_sun = 5,
                       ephemeral = 10, file = "snow.tif", rows = 25) {
  cube <- open_cube(cube)
  f <- function(n) file.path(cube$dir, n)
  axis <- if (file.exists(f("priors.rds"))) readRDS(f("priors.rds"))$axis else season_axis(cube)
  ss <- read_screening(cube)
  years <- axis$years
  ny <- length(years)
  sc <- cube$scenes
  has <- if (is.null(sc$has_class)) rep(TRUE, nrow(sc)) else sc$has_class
  sun_ok <- is.na(sc$sun_elevation) | sc$sun_elevation >= min_sun
  ynames <- c("melt_doy", "melt_lo", "melt_hi", "melt_se", "melt_flag", "snowon_doy", "snowon_lo",
              "snowon_hi", "snowon_flag")
  lnames <- c(as.vector(t(outer(years, ynames, paste, sep = "_"))), "melt_median", "melt_sd", "melt_n")
  tmpl <- terra::rast(f("SCL.tif"), lyrs = 1)
  out <- terra::rast(tmpl, nlyrs = length(lnames))
  names(out) <- lnames
  terra::writeStart(out, f(file), overwrite = TRUE, datatype = "FLT4S",
                    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "INTERLEAVE=BAND"))
  on.exit(try(terra::writeStop(out), silent = TRUE), add = TRUE)
  wf <- f("water.tif")
  wmask <- if (file.exists(wf)) terra::rast(wf)[["water_mask"]]
  base <- terra::rast(f("baseline.tif"))
  nr <- cube$meta$nrow
  for (r0 in seq(1, nr, by = rows)) {
    nrr <- min(rows, nr - r0 + 1)
    q <- read_cube(cube, row = r0, nrows = nrr, bands = character(0), qa = TRUE)$qa
    npix <- nrow(q$SCL)
    hasm <- matrix(has, npix, length(has), byrow = TRUE)
    sunm <- matrix(sun_ok, npix, length(sun_ok), byrow = TRUE)
    clear_c <- !is.na(q$p_cloud) & q$p_cloud <= max_p_cloud & !is.na(q$p_snow) & !(q$SCL %in% c(0L, 1L))
    clear_s <- q$SCL %in% c(4L, 5L, 11L)
    clear <- ifelse(hasm, clear_c, clear_s) & sunm
    snow <- ifelse(hasm, q$p_snow >= p_snow_min, q$SCL == 11L)
    free <- ifelse(hasm, q$p_snow < p_snow_free, q$SCL %in% c(4L, 5L))
    state <- matrix(NA_real_, npix, ncol(clear))
    state[clear & snow] <- 1
    state[clear & free] <- 0
    if (!is.null(wmask)) {
      wm <- terra::values(wmask, row = r0, nrows = nrr, mat = FALSE)
      state[!is.na(wm) & wm == 1, ] <- NA
    }
    bv <- terra::values(base, row = r0, nrows = nrr, mat = TRUE)
    pk <- pixel_peak(season_coef(bv, ss), axis)
    pk[!is.finite(pk)] <- mean(axis$window)
    res <- matrix(NA_real_, npix, length(lnames))
    melt_all <- matrix(NA_real_, npix, ny)
    for (yi in seq_len(ny)) {
      j <- which(axis$season_year == years[yi])
      if (!length(j)) next
      j <- j[order(axis$s[j])]
      s <- axis$s[j]
      st <- state[, j, drop = FALSE]
      st <- drop_ephemeral(st, s, ephemeral, value = 1)
      spring <- outer(pk, s, ">=")
      m <- bracket_transition(st, s, spring, from = 1)
      st_a <- drop_ephemeral(state[, j, drop = FALSE], s, ephemeral, value = 1)
      a <- bracket_transition(st_a, s, !spring, from = 0)
      sd2doy <- function(x) ifelse(is.na(x), NA, season_doy(x, axis$start_doy))
      mid <- (m$lo + m$hi) / 2
      off <- (yi - 1) * length(ynames)
      res[, off + 1] <- sd2doy(round(mid))
      res[, off + 2] <- sd2doy(m$lo)
      res[, off + 3] <- sd2doy(m$hi)
      res[, off + 4] <- (m$hi - m$lo) / sqrt(12)
      res[, off + 5] <- m$flag
      res[, off + 6] <- sd2doy(round((a$lo + a$hi) / 2))
      res[, off + 7] <- sd2doy(a$lo)
      res[, off + 8] <- sd2doy(a$hi)
      res[, off + 9] <- a$flag
      melt_all[, yi] <- ifelse(m$flag %in% 0, mid, NA)
    }
    nok <- rowSums(!is.na(melt_all))
    med <- apply(melt_all, 1, stats::median, na.rm = TRUE)
    sdv <- apply(melt_all, 1, stats::sd, na.rm = TRUE)
    res[, length(lnames) - 2] <- ifelse(nok > 0, season_doy(round(med), axis$start_doy), NA)
    res[, length(lnames) - 1] <- ifelse(nok >= 3, sdv, NA)
    res[, length(lnames)] <- nok
    terra::writeValues(out, res, r0, nrr)
  }
  terra::writeStop(out)
  message("Snow dates written: ", file)
  invisible(terra::rast(f(file)))
}

# Internal: lone observations of `value` (1 snow) between observations of the other state within
# `days` on both sides set to the other state (state: pixel x scene, NA = no clear observation; s:
# season days, increasing)
drop_ephemeral <- function(st, s, days, value = 1) {
  n <- ncol(st)
  if (n < 3) return(st)
  # previous and next observed state and its day, per pixel
  prev_v <- prev_s <- matrix(NA_real_, nrow(st), n)
  cur_v <- cur_s <- rep(NA_real_, nrow(st))
  for (k in seq_len(n)) {
    prev_v[, k] <- cur_v
    prev_s[, k] <- cur_s
    o <- !is.na(st[, k])
    cur_v[o] <- st[o, k]
    cur_s[o] <- s[k]
  }
  next_v <- next_s <- matrix(NA_real_, nrow(st), n)
  cur_v <- cur_s <- rep(NA_real_, nrow(st))
  for (k in n:1) {
    next_v[, k] <- cur_v
    next_s[, k] <- cur_s
    o <- !is.na(st[, k])
    cur_v[o] <- st[o, k]
    cur_s[o] <- s[k]
  }
  sm <- matrix(s, nrow(st), n, byrow = TRUE)
  lone <- !is.na(st) & st == value & !is.na(prev_v) & prev_v != value & !is.na(next_v) & next_v != value &
    (sm - prev_s) <= days & (next_s - sm) <= days
  st[lone] <- 1 - value
  st
}

# Internal: the transition from state `from` to the other within the columns `inside` (pixel x scene
# logical): the last `from` observation (lo) and the first observation of the other state after it (hi).
# Melt-out: from = 1 (snow) in spring; snow-on: from = 0 (snow-free) after the NDVI peak. Returns lo, hi
# (season days) and flag (0 bracketed, 1 no `from` observation: transition before the first observation,
# 2 no other state after the last `from`, NA no observations).
bracket_transition <- function(st, s, inside, from = 1) {
  st[!inside] <- NA
  npix <- nrow(st)
  n <- ncol(st)
  idx <- matrix(seq_len(n), npix, n, byrow = TRUE)
  obs <- !is.na(st)
  any_obs <- rowSums(obs) > 0
  is_from <- obs & st == from
  is_to <- obs & st != from
  last_from <- ifelse(rowSums(is_from) > 0, n + 1 - max.col(is_from[, n:1, drop = FALSE], "first"), NA)
  after <- is_to & idx > ifelse(is.na(last_from), 0, last_from)
  first_to <- ifelse(rowSums(after) > 0, max.col(after, "first"), NA)
  lo <- ifelse(is.na(last_from), NA, s[pmax(last_from, 1)])
  hi <- ifelse(is.na(first_to), NA, s[pmax(first_to, 1)])
  flag <- ifelse(!any_obs, NA, ifelse(is.na(last_from), 1, ifelse(is.na(first_to), 2, 0)))
  list(lo = lo, hi = hi, flag = flag)
}
