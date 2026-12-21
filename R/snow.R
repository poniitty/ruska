#' Snow melt-out and snow-on dates per pixel and season-year
#'
#' Estimates, for every pixel and season-year, the day the pixel became snow-free in spring (melt-out)
#' and the day persistent snow returned in autumn (snow-on), with the interval that brackets each. The
#' snow state of every clear observation comes from the snowman snow probability (`p_snow`; snow at
#' at least `p_snow_min`, snow-free below `p_snow_free`, in between ambiguous and skipped); scenes without a
#' snowman classification fall back to Sen2Cor's SCL (11 snow, 4/5 snow-free), which is less reliable.
#' Clear means a snowman cloud probability <= `max_p_cloud` (SCL not cloud, shadow, cirrus or no data
#' for unclassified scenes) and the sun at least `min_sun` degrees high. Scenes that failed [geometry_check()]
#' are not used.
#'
#' The snow-free season of a pixel-year is its longest run of snow-free observations (by the days it
#' spans). Melt-out is bracketed by the last snow observation before that run (`melt_lo`) and the run's
#' first observation (`melt_hi`), `melt_doy` being their midpoint; snow-on is the mirror image after the
#' run (`snowon_*`). The run does not depend on the vegetation: an earlier rule searched melt-out only up
#' to the pixel's NDVI peak, which on bare rock and in deep shadow (flat, noisy NDVI) can fall on any
#' day, so melt-out was missed or read far too early. A false snow-free observation in winter (shadowed
#' snow) makes a short run, not the summer. Passing snowfalls do not split the summer: a single snow
#' observation with snow-free ones within `ephemeral` days on both sides, and an episode of up to two
#' snow observations between runs of at least two snow-free observations each, the two runs at most
#' 2 x `ephemeral` days apart, count as snow-free. Very dark observations (B08 < `dark_nir`: deep
#' shadow, where the snow class is unreliable) are treated as unknown.
#'
#' `melt_se` = (melt_hi - melt_lo) / sqrt(12), the standard deviation of a date spread evenly over the
#' bracket. Flags: 0 bracketed; 1 no snow observed before the run (melt-out before the first clear
#' observation: only `melt_hi`) or, for snow-on, no snow-free observation at all; 2 no snow-free run
#' (snow all season: only `melt_lo`) or, for snow-on, no snow after the run by the end of the season-year;
#' 3 bracketed, but the bracket is wider than `max_bracket` days (dates NA, bounds kept). The medians
#' over the years use the bracketed years only and need at least `min_years` of them.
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
#'   ignored (and a short snow episode between snow-free runs at most twice this far apart).
#' @param dark_nir Observations darker than this in B08 (reflectance) are treated as unknown (0: off).
#' @param max_bracket Widest bracket (days) for a dated melt-out or snow-on.
#' @param min_years Least bracketed years for `melt_median` (`melt_n` holds the count either way).
#' @param file Output file name in the results folder ([ruska_dirs()]).
#' @param rows Rows per block.
#' @return The written `SpatRaster` (invisibly). Layers per season-year `<year>_melt_doy`, `_melt_lo`,
#'   `_melt_hi`, `_melt_se`, `_melt_flag`, `_snowon_doy`, `_snowon_lo`, `_snowon_hi`, `_snowon_flag`, and
#'   over the years `melt_median`, `melt_sd`, `melt_n` (bracketed years only; days of year).
#' @examples
#' \dontrun{
#' screen_cube(cube); cluster_pixels(cube)   # needs the screening and stage-1 baselines
#' sn <- snow_dates(cube)
#' }
#' @export
snow_dates <- function(cube, p_snow_min = 50, p_snow_free = 20, max_p_cloud = 30, min_sun = 5,
                       ephemeral = 10, dark_nir = 0.03, max_bracket = 30, min_years = 3,
                       file = "snow.tif", rows = 25) {
  cube <- open_cube(cube)
  f <- function(n) ruska_file(cube, n)
  axis <- if (file.exists(f("priors.rds"))) readRDS(f("priors.rds"))$axis else season_axis(cube)
  years <- axis$years
  ny <- length(years)
  sc <- cube$scenes
  has <- if (is.null(sc$has_class)) rep(TRUE, nrow(sc)) else sc$has_class
  sun_ok <- is.na(sc$sun_elevation) | sc$sun_elevation >= min_sun
  # scenes that failed geometry_check() (misplaced, e.g. Landsat Tier 2) would put snow in the wrong place
  if (!is.null(sc$geom_ok)) sun_ok <- sun_ok & (is.na(sc$geom_ok) | as.logical(sc$geom_ok))
  ynames <- c("melt_doy", "melt_lo", "melt_hi", "melt_se", "melt_flag", "snowon_doy", "snowon_lo",
              "snowon_hi", "snowon_flag")
  lnames <- c(as.vector(t(outer(years, ynames, paste, sep = "_"))), "melt_median", "melt_sd", "melt_n")
  tmpl <- terra::rast(f("SCL.tif"), lyrs = 1)
  out <- terra::rast(tmpl, nlyrs = length(lnames))
  names(out) <- lnames
  of <- out_path(cube, file)
  terra::writeStart(out, of, overwrite = TRUE, datatype = "FLT4S",
                    gdal = c(result_gdal(), "INTERLEAVE=BAND"))
  on.exit(try(terra::writeStop(out), silent = TRUE), add = TRUE)
  wf <- f("water.tif")
  wmask <- if (file.exists(wf)) terra::rast(wf)[["water_mask"]]
  nr <- cube$meta$nrow
  for (r0 in seq(1, nr, by = rows)) {
    nrr <- min(rows, nr - r0 + 1)
    rq <- read_cube(cube, row = r0, nrows = nrr, bands = if (dark_nir > 0) "B08" else character(0), qa = TRUE)
    q <- rq$qa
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
    if (dark_nir > 0) state[!is.na(rq$refl$B08) & rq$refl$B08 < dark_nir] <- NA
    rm(rq)
    if (!is.null(wmask)) {
      wm <- terra::values(wmask, row = r0, nrows = nrr, mat = FALSE)
      state[!is.na(wm) & wm == 1, ] <- NA
    }
    res <- matrix(NA_real_, npix, length(lnames))
    melt_all <- matrix(NA_real_, npix, ny)
    sd2doy <- function(x) ifelse(is.na(x), NA, season_doy(x, axis$start_doy))
    for (yi in seq_len(ny)) {
      j <- which(axis$season_year == years[yi])
      if (!length(j)) next
      j <- j[order(axis$s[j])]
      s <- axis$s[j]
      st <- drop_ephemeral(state[, j, drop = FALSE], s, ephemeral, value = 1)
      st <- drop_snow_episodes(st, s, 2 * ephemeral)
      r <- snow_free_season(st, s)
      off <- (yi - 1) * length(ynames)
      wide_m <- r$melt_flag %in% 0 & (r$melt_hi - r$melt_lo) > max_bracket
      wide_a <- r$on_flag %in% 0 & (r$on_hi - r$on_lo) > max_bracket
      r$melt_flag[wide_m] <- 3
      r$on_flag[wide_a] <- 3
      mid <- ifelse(r$melt_flag %in% 0, (r$melt_lo + r$melt_hi) / 2, NA)
      mid_a <- ifelse(r$on_flag %in% 0, (r$on_lo + r$on_hi) / 2, NA)
      res[, off + 1] <- sd2doy(round(mid))
      res[, off + 2] <- sd2doy(r$melt_lo)
      res[, off + 3] <- sd2doy(r$melt_hi)
      res[, off + 4] <- ifelse(r$melt_flag %in% 0, (r$melt_hi - r$melt_lo) / sqrt(12), NA)
      res[, off + 5] <- r$melt_flag
      res[, off + 6] <- sd2doy(round(mid_a))
      res[, off + 7] <- sd2doy(r$on_lo)
      res[, off + 8] <- sd2doy(r$on_hi)
      res[, off + 9] <- r$on_flag
      melt_all[, yi] <- mid
    }
    nok <- rowSums(!is.na(melt_all))
    med <- apply(melt_all, 1, stats::median, na.rm = TRUE)
    sdv <- apply(melt_all, 1, stats::sd, na.rm = TRUE)
    res[, length(lnames) - 2] <- ifelse(nok >= min_years, season_doy(round(med), axis$start_doy), NA)
    res[, length(lnames) - 1] <- ifelse(nok >= 3, sdv, NA)
    res[, length(lnames)] <- nok
    terra::writeValues(out, res, r0, nrr)
  }
  terra::writeStop(out)
  message("Snow dates written: ", file)
  invisible(terra::rast(of))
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

# Internal: short snow episodes inside the summer set to snow-free (state: pixel x scene, 1 snow, 0
# snow-free, NA unknown; s: season days, increasing): up to two snow observations between two runs of at
# least two snow-free observations each, the runs' facing observations at most `gap` days apart. A
# single snow-free observation does not count as a run, so a false snow-free observation in winter
# cannot pull melt-out earlier.
drop_snow_episodes <- function(st, s, gap) {
  n <- ncol(st)
  npix <- nrow(st)
  if (n < 5) return(st)
  obs <- !is.na(st)
  # forward: length of the snow-free run ending at the last snow-free observation before each column,
  # its day, and the snow observations since
  prev_run <- prev_day <- prev_snow <- matrix(NA_real_, npix, n)
  run <- rep(0, npix); last_free <- rep(NA_real_, npix); nsnow <- rep(0, npix); runlen_at_free <- rep(0, npix)
  for (k in seq_len(n)) {
    prev_run[, k] <- runlen_at_free
    prev_day[, k] <- last_free
    prev_snow[, k] <- nsnow
    o <- obs[, k]
    fr <- o & st[, k] == 0
    sn <- o & st[, k] == 1
    run[fr] <- ifelse(nsnow[fr] > 0, 1, run[fr] + 1)
    runlen_at_free[fr] <- run[fr]
    last_free[fr] <- s[k]
    nsnow[fr] <- 0
    nsnow[sn] <- nsnow[sn] + 1
    run[sn] <- 0
  }
  # backward: length of the snow-free run starting at the first snow-free observation after each
  # column, and its day
  next_run <- next_day <- matrix(NA_real_, npix, n)
  run <- rep(0, npix); first_free <- rep(NA_real_, npix); runlen_at_free <- rep(0, npix)
  seen_snow <- rep(FALSE, npix)
  for (k in n:1) {
    next_run[, k] <- runlen_at_free
    next_day[, k] <- first_free
    o <- obs[, k]
    fr <- o & st[, k] == 0
    sn <- o & st[, k] == 1
    run[fr] <- ifelse(seen_snow[fr], 1, run[fr] + 1)
    runlen_at_free[fr] <- run[fr]
    first_free[fr] <- s[k]
    seen_snow[fr] <- FALSE
    seen_snow[sn] <- TRUE
    run[sn] <- 0
  }
  # the episode's snow count: snow observations since the previous snow-free one, plus those up to the
  # next one (counted backwards via the forward counter at the next snow-free observation)
  total <- matrix(NA_real_, npix, n)
  nxt <- rep(NA_real_, npix)
  for (k in n:1) {
    o <- obs[, k]
    fr <- o & st[, k] == 0
    total[, k] <- nxt
    nxt[fr] <- prev_snow[fr, k]
  }
  sn_all <- obs & st == 1
  epi <- sn_all & prev_run >= 2 & next_run >= 2 & !is.na(prev_day) & !is.na(next_day) &
    (next_day - prev_day) <= gap & !is.na(total) & total <= 2
  st[epi] <- 0
  st
}

# Internal: the snow-free season of every pixel: its longest run of snow-free observations (by days
# spanned, ties by observations) and the snow observations around it. Returns melt_lo / melt_hi /
# melt_flag and on_lo / on_hi / on_flag in season days (see snow_dates() for the flags).
snow_free_season <- function(st, s) {
  npix <- nrow(st)
  n <- ncol(st)
  obs <- !is.na(st)
  cur_start <- cur_end <- cur_snow <- rep(NA_real_, npix)
  cur_n <- rep(0, npix)
  best_start <- best_end <- best_snow <- rep(NA_real_, npix)
  best_n <- best_span <- rep(-1, npix)
  last_snow <- rep(NA_real_, npix)
  close_run <- function(idx) {
    span <- cur_end[idx] - cur_start[idx]
    better <- span > best_span[idx] | (span == best_span[idx] & cur_n[idx] > best_n[idx])
    b <- idx[better]
    best_start[b] <<- cur_start[b]; best_end[b] <<- cur_end[b]; best_snow[b] <<- cur_snow[b]
    best_n[b] <<- cur_n[b]; best_span[b] <<- span[better]
    cur_n[idx] <<- 0
  }
  for (k in seq_len(n)) {
    fr <- which(obs[, k] & st[, k] == 0)
    sn <- which(obs[, k] & st[, k] == 1)
    new <- fr[cur_n[fr] == 0]
    cur_start[new] <- s[k]
    cur_snow[new] <- last_snow[new]
    cur_end[fr] <- s[k]
    cur_n[fr] <- cur_n[fr] + 1
    open <- sn[cur_n[sn] > 0]
    if (length(open)) close_run(open)
    last_snow[sn] <- s[k]
  }
  open <- which(cur_n > 0)
  if (length(open)) close_run(open)
  # first snow after the season
  on_hi <- rep(NA_real_, npix)
  for (k in n:1) {
    sn <- obs[, k] & st[, k] == 1 & !is.na(best_end) & s[k] > best_end
    on_hi[sn] <- s[k]
  }
  any_obs <- rowSums(obs) > 0
  has_run <- best_n > 0
  any_snow <- rowSums(obs & st == 1) > 0
  melt_flag <- ifelse(!any_obs, NA, ifelse(!has_run, 2, ifelse(is.na(best_snow), 1, 0)))
  on_flag <- ifelse(!any_obs, NA, ifelse(!has_run, 1, ifelse(is.na(on_hi), 2, 0)))
  melt_lo <- ifelse(has_run, best_snow, ifelse(any_snow, last_snow, NA))
  list(melt_lo = melt_lo, melt_hi = ifelse(has_run, best_start, NA), melt_flag = melt_flag,
       on_lo = ifelse(has_run, best_end, NA), on_hi = on_hi, on_flag = on_flag)
}
