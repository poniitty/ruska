# ==========================================================================
# Synthetic Sentinel-2 site in snowman's file format, with known truth
#
# Used in the tests and for trying the workflow without downloading data.
# Surface reflectance is a linear mixture of endmember spectra: green leaves,
# yellow and red autumn leaves, background (litter, lichen, soil), snow and
# water. Vegetation types differ in phenology, autumn colour and sensitivity
# to a drought year. Every scene is then contaminated with opaque and thin
# cloud, cloud shadow, haze and partial snow, and gets an imperfect SCL and
# imperfect snowman probabilities, so that the masks and the screening can be
# evaluated against the truth.
# ==========================================================================

# Endmember reflectances in the order of s2_refl_bands
# (B01, B02, B03, B04, B05, B06, B07, B08, B8A, B09, B11, B12)
sim_endmembers <- rbind(
  green  = c(0.030, 0.040, 0.090, 0.040, 0.120, 0.350, 0.450, 0.480, 0.490, 0.470, 0.240, 0.110),
  yellow = c(0.050, 0.060, 0.160, 0.180, 0.250, 0.330, 0.380, 0.400, 0.410, 0.400, 0.320, 0.180),
  red    = c(0.040, 0.040, 0.050, 0.100, 0.180, 0.300, 0.380, 0.400, 0.410, 0.400, 0.300, 0.160),
  bg     = c(0.080, 0.100, 0.140, 0.170, 0.200, 0.220, 0.240, 0.250, 0.260, 0.250, 0.300, 0.250),
  snow   = c(0.900, 0.900, 0.880, 0.850, 0.830, 0.800, 0.780, 0.750, 0.720, 0.600, 0.100, 0.080),
  water  = c(0.050, 0.060, 0.050, 0.030, 0.020, 0.015, 0.010, 0.010, 0.010, 0.005, 0.003, 0.002),
  cloud  = c(0.550, 0.550, 0.550, 0.550, 0.550, 0.560, 0.560, 0.570, 0.570, 0.500, 0.450, 0.350),
  haze   = c(0.070, 0.060, 0.040, 0.025, 0.018, 0.012, 0.010, 0.008, 0.008, 0.005, 0.002, 0.001)
)
colnames(sim_endmembers) <- s2_refl_bands

# Vegetation types: peak leaf cover, green-up and autumn colour dates (day of year), days from
# colouring to leaf fall, autumn colour (shares of yellow and red leaves; the rest turns to background),
# the relative drop of peak leaf cover in a drought year and the sensitivity of the timing to the
# landscape's spring and autumn timing anomalies
sim_types <- data.frame(
  type = c("birch_forest", "heath", "meadow", "barren"),
  gmax = c(0.80, 0.55, 0.65, 0.08),
  sos = c(158, 168, 172, 175),
  eos = c(250, 248, 238, 240),
  fall = c(14, 25, 18, 15),
  yellow = c(0.90, 0.25, 0.60, 0.50),
  red = c(0.10, 0.75, 0.00, 0.50),
  drought = c(0.05, 0.25, 0.35, 0.10),
  spring_sens = c(0.8, 1.0, 1.3, 1.0),   # response to the landscape's spring timing anomaly
  autumn_sens = c(1.0, 0.7, 1.0, 1.0),   # and to its autumn timing anomaly
  stringsAsFactors = FALSE
)

# Internal: smooth random field (box blur of white noise, repeated), scaled to mean 0 and sd 1
sim_field <- function(nr, nc, scale = 6) {
  pad <- 3 * scale
  m <- matrix(stats::rnorm((nr + 2 * pad) * (nc + 2 * pad)), nr + 2 * pad, nc + 2 * pad)
  k <- rep(1 / (2 * scale + 1), 2 * scale + 1)
  for (i in 1:3) {
    m <- t(apply(m, 1, function(v) stats::filter(v, k, circular = TRUE)))
    m <- apply(m, 2, function(v) stats::filter(v, k, circular = TRUE))
  }
  m <- m[pad + seq_len(nr), pad + seq_len(nc)]
  (m - mean(m)) / stats::sd(as.vector(m))
}

logistic <- function(x) 1 / (1 + exp(-x))

# Internal: approximate solar elevation (degrees) at about 10:30 local solar time
sim_sun <- function(doy, lat) {
  dec <- 23.44 * sin(2 * pi * (284 + doy) / 365) * pi / 180
  la <- lat * pi / 180
  h <- -22.5 * pi / 180
  asin(sin(la) * sin(dec) + cos(la) * cos(dec) * cos(h)) * 180 / pi
}

#' Cover fractions of a synthetic site on given dates
#'
#' Evaluates the noise-free surface of a site simulated with [simulate_s2_site()]: the fractions of
#' green leaves, autumn-coloured leaves, background and snow of every pixel on every date, and the
#' resulting clean reflectances or indices. Used to compare fitted phenology with the truth.
#'
#' @param truth The truth object returned by [simulate_s2_site()] (also saved as `truth.rds` in the
#'   site folder).
#' @param dates Dates (Date vector).
#' @param indices Indices to return (see [ruska_indices()]); NULL returns the reflectances instead.
#' @param snow Include snow in the surface? FALSE (default) gives the snow-free vegetation signal,
#'   the target of the phenology models.
#' @return A named list of pixel x date matrices (indices or bands).
#' @export
synthetic_truth <- function(truth, dates, indices = default_indices(), snow = FALSE) {
  dates <- as.Date(dates)
  p <- truth$pixels
  n <- nrow(p)
  refl <- lapply(s2_refl_bands, function(b) matrix(NA_real_, n, length(dates)))
  names(refl) <- s2_refl_bands
  for (j in seq_along(dates)) {
    s <- sim_surface(p, dates[j], truth$years, include_snow = snow, timing = truth$timing)
    for (b in s2_refl_bands) refl[[b]][, j] <- s$refl[, b]
  }
  if (is.null(indices)) return(refl)
  calc_indices(refl, indices)
}

# Internal: the green-up and autumn-colour dates of all pixels in a year (shifts from the timing
# table, or one landscape shift in truth objects of older versions)
sim_timing <- function(p, yr, years, timing = NULL) {
  ye <- years[match(yr, years$year), ]
  if (is.na(ye$year)) ye <- data.frame(year = yr, shift = 0, drought = FALSE)
  if (!is.null(timing) && !is.na(yi <- match(yr, years$year))) {
    d_sp <- timing$spring[, yi]
    d_au <- timing$autumn[, yi]
  } else {
    d_sp <- d_au <- rep(ye$shift, nrow(p))
  }
  melt <- p$melt + d_sp
  sos <- pmax(p$sos + d_sp, melt + 5)                 # no green-up under snow
  eos <- p$eos + d_au - if (isTRUE(ye$drought)) 20 * p$drought else 0
  list(sos = sos, eos = eos, melt = melt, d_sp = d_sp, d_au = d_au, ye = ye)
}

# Internal: noise-free surface of all pixels on one date: fractions and reflectances (n x 12)
sim_surface <- function(p, date, years, include_snow = TRUE, timing = NULL) {
  doy <- as.integer(format(date, "%j"))
  yr <- as.integer(format(date, "%Y"))
  tm <- sim_timing(p, yr, years, timing)
  ye <- tm$ye
  gmax <- p$gmax * if (isTRUE(ye$drought)) (1 - p$drought) else 1
  if (!is.null(ye$level) && !is.na(ye$level) && ye$level != 0 && !is.null(p$level_sens))
    gmax <- gmax * (1 + ye$level * p$level_sens)
  if (!is.null(p$tr_gmax)) gmax <- gmax * (1 + p$tr_gmax * (yr - p$tr_mid) / 10)
  eos <- tm$eos
  sos <- tm$sos
  r_sp <- if (is.null(ye$spring_rate) || is.na(ye$spring_rate)) 1 else ye$spring_rate
  r_au <- if (is.null(ye$autumn_rate) || is.na(ye$autumn_rate)) 1 else ye$autumn_rate
  leaf <- gmax * logistic((doy - sos) / (5 * r_sp)) * (1 - logistic((doy - (eos + p$fall)) / (4 * r_au)))
  ev <- timing$events
  if (!is.null(ev) && nrow(ev) && any(ev$year == yr)) {
    e <- ev[ev$year == yr, , drop = FALSE]
    i <- match(e$cell, p$cell)
    leaf[i] <- leaf[i] * (1 - e$severity * logistic((doy - e$doy) / 2))
  }
  # slow recovery after the event year: the lost share decays with the recovery time scale (years)
  if (!is.null(ev) && nrow(ev) && !is.null(ev$recovery) && any(ev$year < yr & ev$recovery > 0)) {
    e <- ev[ev$year < yr & ev$recovery > 0, , drop = FALSE]
    i <- match(e$cell, p$cell)
    ok <- !is.na(i)
    loss <- e$severity * (1 - e$completeness) + e$severity * e$completeness * exp(-(yr - e$year) / e$recovery)
    leaf[i[ok]] <- leaf[i[ok]] * (1 - loss[ok])
  }
  col <- logistic((doy - eos) / (4 * r_au))
  green <- leaf * (1 - col)
  colour <- leaf * col
  bg <- 1 - leaf
  E <- sim_endmembers
  veg <- outer(green, E["green", ]) +
    outer(colour * p$yellow, E["yellow", ]) + outer(colour * p$red, E["red", ]) +
    outer(colour * (1 - p$yellow - p$red) + bg, E["bg", ])
  # snow cover: melt in spring and onset in autumn over about a week, partial in between
  melt <- tm$melt
  onset <- p$onset + tm$d_au
  fsnow <- pmin(1, pmax(0, (melt + 4 - doy) / 8)) + pmin(1, pmax(0, (doy - onset + 4) / 8))
  fsnow <- pmin(1, fsnow)
  if (!include_snow) fsnow[] <- 0
  surf <- veg * (1 - fsnow) + outer(fsnow, E["snow", ])
  # lake: open water when snow-free (ice is covered by snow)
  lake <- p$type == "lake"
  if (any(lake)) {
    surf[lake, ] <- outer(1 - fsnow[lake], E["water", ]) + outer(fsnow[lake], E["snow", ])
  }
  list(refl = surf, fsnow = fsnow, green = green, colour = colour, lake = lake)
}

#' Simulate a Sentinel-2 site in snowman's file format
#'
#' Writes a synthetic site with known phenology into `<base_dir>/<site_name>`, in the format of
#' `snowman::extract_sentinel2()` and `snowman::classify_sentinel2()`: images (all bands and SCL),
#' classifications (class probabilities) and the scene table `imagery/s2s_final.csv`. The truth is
#' returned and saved as `truth.rds` in the site folder.
#'
#' The landscape has four vegetation types (birch forest with yellow autumn colours, dwarf-shrub
#' heath with red colours, meadow and barren ground) and a lake. Pixels vary smoothly in peak cover,
#' timing and snow melt (late-melting snowbeds). Years differ in spring and autumn timing (landscape
#' shifts to which the vegetation types respond with different sensitivities, plus small pixel-level
#' deviations; snow melt shifts with spring), and one year is a drought
#' year in which peak cover drops and senescence comes earlier, most in meadows and heaths. Scenes
#' are contaminated with opaque and thin cloud, cloud shadow, haze and partial snow; SCL and the
#' snowman probabilities detect them imperfectly (e.g. SCL misses most haze, the classifier keeps
#' hazy pixels as land). Scenes from 25 January 2022 carry the +1000 offset of processing baseline
#' 04.00.
#'
#' @param base_dir Base directory (as `base_sentinel2_dir` in snowman).
#' @param site_name Site name (default "synthetic").
#' @param nrow,ncol Size of the site in 10 m pixels (default 40 x 40).
#' @param years Years to simulate (default 2019-2023).
#' @param revisit Mean interval between acquisitions in days (default 2).
#' @param drought_year The drought year (default: the middle year); NA for none.
#' @param defoliation Abrupt drops to simulate (default none): a list with `year`, `doy` (day the leaves
#'   are lost, +-2 days), `severity` (share of leaf cover lost, varying 0.7-1.3 times between pixels),
#'   `type` (vegetation type, default "birch_forest") and `share` (share of that type's pixels, in a
#'   patch), and optionally `recovery` (default 0: back to normal the next year): the time scale (years)
#'   over which the lost leaf cover returns in the following years, with `completeness` (default 1) the
#'   share of the loss that returns (below 1: a lasting lower state). The truth's `events` lists the
#'   affected cells.
#' @param scene_noise Subtle scene-wide artefacts (default 0, none): in every scene the path radiance of
#'   the atmospheric correction is off by a normal error with this standard deviation (in units of the
#'   haze spectrum, whose blue reflectance is 0.07; e.g. 0.1 shifts blue by about 0.007 and NDVI of dense
#'   vegetation by about 0.02) and all bands are scaled by 1 + a normal error with a fifth of it. Too
#'   weak for the screening, such errors are what the scene offsets of [cluster_priors()] absorb. The
#'   errors are in `truth$scenes` (`path`, `gain`).
#' @param rate_sd Year-to-year differences in the speed of green-up and senescence (default 0, none): in
#'   every season-year the time scales of green-up and of senescence and colouring are multiplied by
#'   exp(N(0, rate_sd)) across the landscape, around unchanged half-way days (e.g. 0.2: a typical year's
#'   green-up 20 % faster or slower). The factors are in `truth$years` (`spring_rate`, `autumn_rate`).
#' @param year_effects Optional data frame of given year effects (`year` and any of `spring`, `autumn`:
#'   landscape shifts in days, replacing the random ones; `level`: relative change of the peak leaf cover,
#'   e.g. 0.1 for 10 % greener), for tests of climate responses. Pixels respond to the level with a
#'   smoothly varying sensitivity (`truth$pixels$level_sens`, mean 1).
#' @param trends Optional long-term linear trends (per decade, centred on the middle year), as a list with
#'   any of `gmax` (relative change of peak greenness), `spring` and `autumn` (days), each c(mean, sd):
#'   pixel values are mean + sd x a smooth random field (or a vector of per-pixel values, in row order). Saved in the truth's pixels as tr_gmax, tr_spring,
#'   tr_autumn. Default NULL (none), so other sites are unchanged.
#' @param dates Optional acquisition dates (default NULL: random, one every `revisit` days on average), e.g.
#'   the scene dates of a real site, to replay its sampling; dates outside `years` or with the sun below 3
#'   degrees are dropped.
#' @param cloud Optional cloud cover (0-1) for each of `dates`, e.g. a real site's cloud fractions (default
#'   NULL: drawn at random).
#' @param seed Random seed.
#' @return The truth (invisibly): a list with `pixels` (one row per pixel: type and phenology
#'   parameters), `years` (landscape spring and autumn shifts in days, drought year), `timing`
#'   (pixel x year matrices `spring` and `autumn`: the shifts of green-up and autumn colouring of
#'   every pixel), `scenes` (the scenes written, with their
#'   contamination), `contamination` (pixel x scene codes: 0 clean, 1 opaque cloud, 2 thin cloud,
#'   3 cloud shadow, 4 haze, 5 snow, 6 water, 7 no data, 8 atmospheric over-correction) and the grid.
#' @export
simulate_s2_site <- function(base_dir, site_name = "synthetic", nrow = 40, ncol = 40, years = 2019:2023,
                             revisit = 2, drought_year = NULL, defoliation = NULL, scene_noise = 0, rate_sd = 0,
                             trends = NULL, dates = NULL, cloud = NULL, year_effects = NULL, seed = 1) {
  set.seed(seed)
  if (is.null(drought_year)) drought_year <- years[ceiling(length(years) / 2)]
  n <- nrow * ncol
  lat <- 69.06

  # --- landscape -----------------------------------------------------------
  f_elev <- as.vector(t(sim_field(nrow, ncol, scale = max(2, round(min(nrow, ncol) / 6)))))
  f_wet <- as.vector(t(sim_field(nrow, ncol, scale = max(2, round(min(nrow, ncol) / 8)))))
  f_snow <- as.vector(t(sim_field(nrow, ncol, scale = 3)))
  type <- ifelse(f_elev > 0.8, "barren", ifelse(f_elev < -0.4, "birch_forest", "heath"))
  type[f_wet > 0.9 & type != "barren"] <- "meadow"
  rc <- expand.grid(col = seq_len(ncol), row = seq_len(nrow))
  lake <- ((rc$row - nrow * 0.85)^2 + (rc$col - ncol * 0.15)^2) < (min(nrow, ncol) * 0.1)^2
  type[lake] <- "lake"

  ti <- match(type, sim_types$type)
  ti[is.na(ti)] <- match("barren", sim_types$type)   # lake pixels: placeholders, not used
  v1 <- as.vector(t(sim_field(nrow, ncol, scale = 3)))
  v2 <- as.vector(t(sim_field(nrow, ncol, scale = 3)))
  pixels <- data.frame(
    cell = seq_len(n), row = rc$row, col = rc$col, type = type,
    gmax = pmin(0.95, sim_types$gmax[ti] * exp(0.1 * v1)),
    sos = sim_types$sos[ti] + 4 * v2,
    eos = sim_types$eos[ti] + 3 * v1,
    fall = sim_types$fall[ti],
    yellow = sim_types$yellow[ti], red = sim_types$red[ti],
    drought = sim_types$drought[ti],
    melt = 145 + 8 * f_elev + 12 * pmax(f_snow, 0),
    onset = 282 - 4 * f_elev,
    stringsAsFactors = FALSE
  )
  pixels$sos <- pmax(pixels$sos, pixels$melt + 5)   # no green-up under snow
  pixels$spring_sens <- sim_types$spring_sens[ti]
  pixels$autumn_sens <- sim_types$autumn_sens[ti]
  # timing anomalies of the years: landscape spring and autumn shifts (days), to which the vegetation
  # types respond with their own sensitivities, plus small smooth pixel-level deviations
  yrs <- data.frame(year = years, spring = round(stats::rnorm(length(years), 0, 7)),
                    autumn = round(stats::rnorm(length(years), 0, 5)), drought = years %in% drought_year)
  # given year effects (only when asked for, so other sites are unchanged): landscape spring and autumn
  # shifts and a greenness level (relative change of the peak leaf cover), to which pixels respond with a
  # smoothly varying sensitivity (level_sens, mean 1)
  if (!is.null(year_effects)) {
    m <- match(yrs$year, year_effects$year)
    for (v in intersect(c("spring", "autumn", "level"), names(year_effects)))
      yrs[[v]] <- ifelse(is.na(m), if (v == "level") 0 else yrs[[v]], year_effects[[v]][m])
    if (is.null(yrs$level)) yrs$level <- 0
    pixels$level_sens <- 1 + 0.5 * as.vector(t(sim_field(nrow, ncol, scale = 4)))
  }
  yrs$shift <- yrs$spring
  ny <- length(years)
  timing <- list(spring = matrix(0, n, ny), autumn = matrix(0, n, ny))
  for (yi in seq_len(ny)) {
    timing$spring[, yi] <- yrs$spring[yi] * pixels$spring_sens + 2 * as.vector(t(sim_field(nrow, ncol, 3)))
    timing$autumn[, yi] <- yrs$autumn[yi] * pixels$autumn_sens + 1.5 * as.vector(t(sim_field(nrow, ncol, 3)))
  }
  # long-term trends (only when asked for, so other sites are unchanged): per decade, centred on the
  # middle year; timing trends enter the timing table, the greenness trend sim_surface() through tr_gmax
  if (!is.null(trends)) {
    ymid <- mean(range(years))
    tr <- function(nm) {
      x <- trends[[nm]]
      if (is.null(x)) return(rep(0, n))
      if (length(x) == n) return(x)                     # given per pixel (e.g. a slope-aspect pattern)
      x[1] + (if (length(x) > 1) x[2] else 0) * as.vector(t(sim_field(nrow, ncol, scale = 4)))
    }
    pixels$tr_gmax <- tr("gmax")
    pixels$tr_spring <- tr("spring")
    pixels$tr_autumn <- tr("autumn")
    pixels$tr_mid <- ymid
    for (yi in seq_len(ny)) {
      dec <- (years[yi] - ymid) / 10
      timing$spring[, yi] <- timing$spring[, yi] + pixels$tr_spring * dec
      timing$autumn[, yi] <- timing$autumn[, yi] + pixels$tr_autumn * dec
    }
  }
  # abrupt drops: patches of one vegetation type lose a share of their leaves from a given day on
  # (e.g. moth defoliation of mountain birch); only drawn when asked for, so other sites are unchanged
  events <- data.frame(cell = integer(0), year = integer(0), doy = numeric(0), severity = numeric(0))
  if (!is.null(defoliation)) {
    df <- utils::modifyList(list(year = years[length(years)], doy = 185, severity = 0.5, type = "birch_forest",
                                 share = 0.4, recovery = 0, completeness = 1), defoliation)
    f_patch <- as.vector(t(sim_field(nrow, ncol, scale = 4)))
    cand <- which(pixels$type %in% df$type)
    if (length(cand)) {
      hit <- cand[f_patch[cand] >= stats::quantile(f_patch[cand], 1 - df$share)]
      events <- data.frame(cell = hit, year = df$year, doy = df$doy + round(stats::rnorm(length(hit), 0, 2)),
                           severity = pmin(0.9, df$severity * stats::runif(length(hit), 0.7, 1.3)),
                           recovery = df$recovery, completeness = df$completeness)
    }
  }
  timing$events <- events
  # year-to-year differences in the speed of green-up and senescence (only drawn when asked for, so
  # other sites are unchanged): the logistic scales of the year are multiplied by exp(N(0, rate_sd)),
  # landscape-wide, around the unchanged half-way days
  if (rate_sd > 0) {
    yrs$spring_rate <- round(exp(stats::rnorm(ny, 0, rate_sd)), 2)
    yrs$autumn_rate <- round(exp(stats::rnorm(ny, 0, rate_sd)), 2)
  }

  # --- acquisitions ----------------------------------------------------------
  if (is.null(dates)) {
    all_days <- seq(as.Date(paste0(min(years), "-01-01")), as.Date(paste0(max(years), "-12-31")), by = 1)
    keep <- stats::runif(length(all_days)) < 1 / revisit
    dates <- all_days[keep]
    cloud <- NULL
  } else {
    dates <- as.Date(dates)
    if (!is.null(cloud) && length(cloud) != length(dates)) stop("`cloud` must have one value per date", call. = FALSE)
    ok <- as.integer(format(dates, "%Y")) %in% years
    dates <- dates[ok]
    if (!is.null(cloud)) cloud <- cloud[ok]
  }
  doys <- as.integer(format(dates, "%j"))
  sun <- sim_sun(doys, lat)
  if (!is.null(cloud)) cloud <- cloud[sun > 3]
  dates <- dates[sun > 3]
  sun <- sun[sun > 3]
  ns <- length(dates)
  satid <- sample(c("S2A", "S2B"), ns, replace = TRUE)
  time <- sprintf("10%02d%02d", sample(0:59, ns, replace = TRUE), sample(0:59, ns, replace = TRUE))
  orbit <- sample(c(22L, 79L, 108L, 122L), ns, replace = TRUE)
  baseline <- ifelse(dates >= s2_offset_date, "05.09", "02.12")
  offset <- s2_offset(baseline, dates)
  files <- sprintf("%s_MSIL2A_T34WDA_%s_%s_%sGMT.tif", satid, format(dates, "%Y%m%d"),
                   format(dates + 2, "%Y%m%d"), time)

  site_dir <- file.path(base_dir, site_name)
  img_dir <- file.path(site_dir, "imagery")
  cls_dir <- file.path(site_dir, "classifications")
  dir.create(img_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cls_dir, recursive = TRUE, showWarnings = FALSE)
  tmpl <- terra::rast(nrows = nrow, ncols = ncol, xmin = 492000, xmax = 492000 + 10 * ncol,
                      ymin = 7666000 - 10 * nrow, ymax = 7666000, crs = "EPSG:32634")

  contamination <- matrix(0L, n, ns)
  scene_err <- matrix(c(0, 1), ns, 2, byrow = TRUE, dimnames = list(NULL, c("path", "gain")))
  written <- logical(ns)
  cloud_frac <- numeric(ns)
  E <- sim_endmembers
  for (j in seq_len(ns)) {
    s <- sim_surface(pixels, dates[j], yrs, include_snow = TRUE, timing = timing)
    refl <- s$refl
    code <- integer(n)
    code[s$fsnow > 0.05] <- 5L
    code[s$lake & s$fsnow <= 0.05] <- 6L

    # clouds: a smooth field thresholded at the scene's cloud cover; a fringe of thin cloud
    # haze (e.g. smoke) comes mostly on otherwise clear days
    hazy_scene <- stats::runif(1) < 0.08
    cc <- if (stats::runif(1) < (if (hazy_scene) 0.7 else 0.35)) 0 else stats::rbeta(1, 0.8, 1.2)
    if (!is.null(cloud)) cc <- min(max(cloud[j], 0), 0.99)
    fld <- as.vector(t(sim_field(nrow, ncol, scale = max(2, round(min(nrow, ncol) / 5)))))
    thr <- stats::quantile(fld, 1 - cc, names = FALSE)
    opaque <- cc > 0 & fld > thr
    thin_t <- if (cc > 0) pmax(0, pmin(1, (fld - (thr - 0.6)) / 0.6)) * !opaque else numeric(n)
    thin <- thin_t > 0.05
    # shadows: the cloud mask shifted by a few pixels
    sh_r <- rc$row + 4
    sh_c <- rc$col - 3
    src <- (sh_c - 1) + (sh_r - 1) * ncol + 1
    inside <- sh_r <= nrow & sh_c >= 1
    shadow <- logical(n)
    shadow[inside] <- (opaque | thin_t > 0.5)[src[inside]]
    shadow <- shadow & !opaque & !thin
    # haze over the whole scene in some scenes
    haze_h <- if (hazy_scene) {
      stats::runif(1, 0.4, 1.2) * (0.75 + 0.25 * as.vector(t(sim_field(nrow, ncol, scale = 4))))
    } else numeric(n)
    haze <- haze_h > 0.1

    refl[shadow, ] <- refl[shadow, ] * 0.3 + outer(rep(0.01, sum(shadow)), E["haze", ] / 0.07 * 0.3)
    refl <- refl + outer(pmax(haze_h, 0), E["haze", ])
    # atmospheric over-correction in some clear scenes: too much path radiance removed, blue clipped
    # to the minimum, red darkened, NDVI inflated
    overcorr_h <- if (!hazy_scene && stats::runif(1) < 0.05) stats::runif(1, 1, 1.6) else 0
    refl <- refl - overcorr_h * outer(rep(1, n), E["haze", ])
    # subtle scene-wide errors of the atmospheric correction and illumination (only when asked for, so
    # other sites are unchanged): path radiance off by a_t haze units, all bands scaled by g_t
    if (scene_noise > 0) {
      a_t <- stats::rnorm(1, 0, scene_noise)
      g_t <- 1 + stats::rnorm(1, 0, scene_noise / 5)
      refl <- refl * g_t + a_t * outer(rep(1, n), E["haze", ])
      scene_err[j, ] <- c(a_t, g_t)
    }
    tt <- ifelse(opaque, stats::runif(n, 0.92, 1), thin_t * 0.6)
    refl <- refl * (1 - tt) + outer(tt, E["cloud", ])
    refl <- refl + matrix(stats::rnorm(n * 12, 0, 0.003), n, 12) * (1 + 3 * refl)
    refl <- pmin(pmax(refl, 0.0001), 1.2)

    if (overcorr_h > 0) code[code == 0L] <- 8L
    code[haze] <- 4L
    code[shadow] <- 3L
    code[thin] <- 2L
    code[opaque] <- 1L

    # no-data swath edge in a few scenes
    nodata <- logical(n)
    if (stats::runif(1) < 0.05) nodata <- (rc$col + rc$row) < stats::runif(1, 0.3, 0.8) * (nrow + ncol)
    code[nodata] <- 7L

    # SCL, imperfectly
    ndvi_o <- (refl[, "B08"] - refl[, "B04"]) / (refl[, "B08"] + refl[, "B04"])
    scl <- ifelse(ndvi_o > 0.35, 4L, 5L)
    u <- stats::runif(n)
    scl[s$lake & s$fsnow <= 0.05] <- 6L
    scl[s$fsnow > 0.5] <- 11L
    scl[s$fsnow > 0.2 & s$fsnow <= 0.5 & u < 0.5] <- 11L
    scl[haze & u < 0.15] <- 10L
    scl[shadow & u < 0.7] <- 3L
    scl[shadow & u >= 0.7 & u < 0.9] <- 2L
    scl[thin & thin_t > 0.5 & u < 0.6] <- 8L
    scl[thin & thin_t <= 0.5 & u < 0.3] <- 10L
    scl[opaque] <- ifelse(u[opaque] < 0.8, 9L, 8L)
    scl[!opaque & !thin & u > 0.99] <- 8L   # commission errors
    # Sen2Cor false alarms: cloud shadow over dense dark vegetation, thin cirrus
    u2 <- stats::runif(n)
    clean_px <- !opaque & !thin & !shadow & !haze & s$fsnow <= 0.05 & !s$lake
    scl[clean_px & ndvi_o > 0.6 & u2 < 0.05] <- 3L
    scl[clean_px & u2 > 0.98] <- 10L
    scl[nodata] <- 0L

    # snowman probabilities, imperfectly (hazy pixels stay land by design)
    clamp100 <- function(x) as.integer(round(pmin(100, pmax(0, x))))
    p_cloud <- clamp100(ifelse(opaque, stats::runif(n, 85, 99), 100 * thin_t * 1.1 + stats::rnorm(n, 0, 4)) +
                          ifelse(haze, stats::runif(n, 5, 25), 0))
    p_snow <- clamp100(115 * s$fsnow * (1 - tt) + abs(stats::rnorm(n, 0, 1.5)))
    p_water <- clamp100(ifelse(s$lake & s$fsnow <= 0.05, 95, stats::runif(n, 0, 3)))
    p_artif <- integer(n)
    p_land <- clamp100(100 - p_cloud - p_snow - p_water)
    probs <- cbind(p_land, p_water, p_snow, p_cloud, p_artif)
    cls <- max.col(probs, ties.method = "first")

    clear <- !(opaque | thin | shadow | nodata)
    if (mean(clear) < 0.05) next   # snowman rejects scenes with less than 5 % clear area
    written[j] <- TRUE
    contamination[, j] <- code
    cloud_frac[j] <- mean(opaque | thin)

    dn <- round(refl * 10000) + offset[j]
    dn <- pmin(pmax(dn, 1), 65535)
    dn[nodata, ] <- NA
    img <- terra::rast(tmpl, nlyrs = 13)
    terra::values(img) <- cbind(dn, ifelse(nodata, NA, scl))
    names(img) <- s2_band_order
    terra::writeRaster(img, file.path(img_dir, files[j]), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
    cl <- terra::rast(tmpl, nlyrs = 6)
    cv <- cbind(cls, probs)
    cv[nodata, ] <- NA
    terra::values(cl) <- cv
    names(cl) <- s2_class_layers
    terra::writeRaster(cl, file.path(cls_dir, files[j]), datatype = "INT1U", overwrite = TRUE)
  }

  scenes <- data.frame(
    file = files, date = dates, satid = satid, tile = "T34WDA", PROCESSING_BASELINE = baseline,
    SUN_ELEVATION = round(sun, 2), SUN_AZIMUTH = 165, RELATIVE_ORBIT = orbit,
    CLOUD_COVER = round(100 * cloud_frac, 1), stringsAsFactors = FALSE
  )[written, ]
  utils::write.csv(scenes, file.path(img_dir, "s2s_final.csv"), row.names = FALSE)
  if (scene_noise > 0) scenes <- cbind(scenes, scene_err[written, , drop = FALSE])

  truth <- list(pixels = pixels, years = yrs, timing = timing, events = events, scenes = scenes, contamination = contamination[, written, drop = FALSE],
                nrow = nrow, ncol = ncol, crs = "EPSG:32634", extent = as.vector(terra::ext(tmpl)),
                seed = seed)
  saveRDS(truth, file.path(site_dir, "truth.rds"))
  message("Synthetic site written: ", site_dir, " (", sum(written), " scenes, ", n, " pixels)")
  invisible(truth)
}
