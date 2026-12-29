#' Estimate sensor offsets and illumination terms of a multi-sensor cube (Landsat)
#'
#' Estimates, per index, how much each sensor reads above or below the reference sensor, and the
#' sensor-independent effects of the illumination geometry, from the kept in-season observations of
#' evenly spaced rows (departures from each pixel's stage-1 baseline, pooled over all years):
#'
#' offset_s = a_s + b_s x (level - 0.5) + c_s x (m - m_site),
#' illumination = g1 x dcosi + g2 x dcosi x (level - 0.5) + d1 x dsun + d2 x dsun x (level - 0.5),
#'
#' with level the pixel's stage-1 NDVI baseline at the day of the observation, m = 1 / sin(sun elevation)
#' (air mass) and m_site its median over the site's kept in-season observations (so a_s is the offset under
#' the site's typical sun), dcosi the terrain part of
#' the local illumination cos(i) minus that under the season's typical sun (DEM: [terrain_layers()]),
#' and dsun the sun elevation minus the season's typical one (/ 10 degrees). The sun term c_s exists
#' because Collection 2 surface reflectance comes from two atmospheric corrections (LEDAPS for Landsat
#' 4-7, LaSRC for Landsat 8-9) whose differences grow at low sun; the illumination terms because
#' sensors of different eras observed under different suns (Landsat 7's drifted orbit; at high latitude
#' the few near-noon paths of the early years against the many paths of Landsat 8-9).
#'
#' Estimation in two steps, so that every term is identified by the data that can identify it:
#' 1. Observations, with cluster x season-year effects absorbed (robust weighted least squares,
#'    standard errors clustered by scene): b_s, c_s and the illumination terms (the sensor terms only from
#'    cluster-years observed by more than one sensor), combined with their priors.
#' 2. Scene x cluster means of the departures corrected by step 1: a_s against smooth cluster trends
#'    (linear + random-walk deviations) with independent year anomalies and scene noise (variances from
#'    the reference sensor), and a prior. A sensor that shares many years with the reference is
#'    identified by those years; one that shares few is identified by the continuity of the trend, and
#'    with neither its offset stays near the prior with the prior's uncertainty, which [fit_trends()]
#'    carries into the trend standard errors. Pixels are not the unit of replication: scene-wide
#'    departures (atmosphere, haze, phenology of the day) are shared by all pixels of a scene.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [screen_cube()] and [cluster_pixels()].
#' @param vars Indices (default those the cube's bands allow).
#' @param reference Reference sensor (default "OLI").
#' @param n_rows Number of evenly spaced rows to use (default 40).
#' @param priors Prior means and standard deviations of the sensor terms (default [sensor_priors()] of the
#'   cube: the global pair-based prior at the site's greenness and latitude).
#' @param rw_scale Random-walk flexibility of the cluster trends in step 2, as the standard deviation of
#'   the yearly second differences relative to the year-anomaly standard deviation (default 1; smaller
#'   values trust a straight trend more and give smaller offset uncertainties).
#' @param shape How each sensor's offset may change through the season: "season" (default; quadratic in
#'   the position in the season window, centred so that `offset` is the season mean), "sun" (quadratic in
#'   the air mass, centred on the site's median) or "none". Estimated from shared years only (step 1). At
#'   Kilpisjarvi the offsets grew late in the season (lower sun, senescence), at Pizol they peaked in
#'   mid-summer (full canopy) and the air-mass terms predicted that wrongly; see [sensor_robustness()].
#' @param illumination Estimate the illumination terms (default TRUE; terrain terms only where a DEM is
#'   found, see [terrain_layers()]).
#' @param dem DEM for [terrain_layers()] (default [site_dem()]: predictors/COPDEM.tif, else ALOSDEM.tif).
#' @param ... Passed to the estimation: `group` ("pixel", default: sensors compared within the same pixel,
#'   season-year and 20-day window; "cluster": within the same cluster), `offset_source` ("auto", default: from
#'   the shared windows of step 1 where a sensor shares at least `min_overlap_years` (3) season-years with
#'   the others, else from step 2; "trend": always step 2; "overlap": always step 1; with fewer shared years
#'   the level and season terms, too, stay at their priors), `bin_days`,
#'   `shape_z`, `continuity` ("diagnostic", default: an offset that only trend continuity could identify,
#'   i.e. without enough shared years or pairs, stays at the prior, and the continuity estimate is reported
#'   as continuity_offset / continuity_z; "update": it moves the offset, as before). In a sampling-replay simulation (Kilpisjarvi calendar, simulated band gains) step 2
#'   under-estimated the TM offset by 0.02 NDVI, the shared windows by 0.005.
#' @param pairs "auto" (default): where near-simultaneous scene pairs of two sensors (within `pair_days`,
#'   at least `min_pairs` pairs per sensor combination) tie a sensor to the reference, its offset function
#'   (offset, level slope and curvature, season shape) is estimated from the pairs' pixel differences
#'   instead of the windows (see R/sensorpairfit.R; at Kilpisjarvi the window fit over-corrected in early
#'   and mid season). "none": windows only. Only with `shape = "season"`.
#' @param terrain_terms Sensor-specific cos i terms: "linear" (cillum), "all" (cillum + deep-shade hinge
#'   cdark), "none"; default "none" with the shade surface, "linear" without.
#' @param shade "surface" (default): the global shade-darkness surface of NDVI ([shade_surface()]) is part of
#'   the correction; "none".
#' @param shade_key Which brightness and shading the shade-darkness surface is looked up by. "intrinsic"
#'   (default): the pixel's own, i.e. its stage-1 near-infrared baseline on the day and cos i under the typical
#'   OLI sun, so that darkness caused by the acquisition (an earlier overpass with a lower sun: late Landsat 7
#'   saw the sun 20-35 degrees lower than OLI at Kilimanjaro) is left to the shared illumination terms. "observed":
#'   each observation's own near-infrared and cos i (runs before 2026-12-23).
#' @param periods "global" (default): the Landsat 5 TM calibration by period from the global ETM+ - TM pairs
#'   ([sensor_periods()]): TM observations of 1999-2011 get a correction by period (the TM offset is their
#'   centre), and early TM (class TM0, before 1999) takes the TM offset plus the 1999-2001 value with an extra
#'   uncertainty; "none": no period terms (TM0 then takes TM's offset with the same extra uncertainty).
#' @param geometry Correct the sensors' systematic sub-pixel position offsets (default TRUE; needs geometry.csv
#'   from [geometry_check()], whose offsets are measured by `snowman::locate_landsat()`): per sensor class the median
#'   remaining shift of its Tier 1 scenes against the OLI reference ([geometry_vectors()]); the models then add the expected
#'   misregistration error -(gradient of the pixel's stage-1 baseline) . shift to each observation's correction,
#'   which matters at sharp edges (snowbeds, shores, treeline). No resampling.
#' @param sharpness Estimate and correct the sensors' sharpness differences (default TRUE; [sensor_sharpness()]):
#'   TM and ETM+ blur the landscape more than OLI, which shows at narrow features (verges, stream banks,
#'   snowbed margins) as k x Laplacian of the local pattern; the models remove it from every observation.
#' @param max_obs Most observations read for the estimation (memory: ~2 kB each; default 8e5).
#' @param pair_days,min_pairs Largest days between the scenes of a pair (default 3) and fewest pairs per
#'   sensor combination (default 8).
#' @return A list of class ruska_sensors (also saved as sensors.rds in the cube directory): `coef` (per
#'   index and sensor: offset a, slope b, sun term sec c, their posterior standard deviations, the
#'   overlap-only offset estimate, shared scenes and years, the prior and the share of the offset's
#'   information that came from the data), `illum` (illumination terms per index), `vc` (scene noise and
#'   year-anomaly standard deviations), `reference`, `terrain`.
#' @examples
#' \dontrun{
#' # Landsat cubes: after screen_cube() and cluster_pixels(), before cluster_priors()
#' so <- sensor_offsets(cube)              # global prior + the site's own pairs
#' so$coef
#' sensor_pairs(cube)                       # check against near-coincident pairs
#' }
#' @export
sensor_offsets <- function(cube, vars = NULL, reference = "OLI", n_rows = 40, priors = NULL,
                           rw_scale = 1, shape = c("season", "sun", "none"), illumination = TRUE, dem = NULL,
                           pairs = c("auto", "none"), pair_days = 3, min_pairs = 8, terrain_terms = NULL,
                           shade = c("surface", "none"), periods = c("global", "none"), geometry = TRUE,
                           sharpness = TRUE, max_obs = 8e5, shade_key = c("intrinsic", "observed"), ...) {
  shade_key <- match.arg(shade_key)
  shape <- match.arg(shape)
  pairs <- match.arg(pairs)
  shade <- match.arg(shade)
  periods <- match.arg(periods)
  cube <- open_cube(cube)
  per <- if (periods == "global") sensor_periods() else NULL
  if (is.null(priors)) priors <- sensor_priors(cube, periods = per)
  dd <- sensor_data(cube, vars, n_rows, illumination, dem, max_obs = max_obs)
  # Landsat 5 calibration by period (global table): removed from the TM departures before estimation, so that
  # the TM offset is the centre of its periods, and added back in sensor_correction()
  sc_year <- as.numeric(format(as.Date(cube$scenes$date), "%Y"))
  if (!is.null(per)) for (v in intersect(dd$vars, unique(per$var))) {
    j <- dd$d$sensor == "TM"
    dd$d[[v]][j] <- dd$d[[v]][j] - period_delta(per, v, "TM", sc_year[dd$d$scene[j]])
  }
  # shade-darkness surface (R/shade.R): removed from the NDVI departures before estimation, so that the
  # offsets describe sunlit, bright-enough pixels and the surface carries the rest
  sf <- if (shade == "surface") shade_surface() else NULL
  if (!is.null(sf)) {
    kk <- shade_keys(shade_key, dd$d$ci, dd$d$nir, dd$d$ci0, dd$d$nir0)
    for (v in intersect(unique(sf$var), names(dd$d)))
      dd$d[[v]] <- dd$d[[v]] - shade_obs(sf[sf$var == v, ], dd$d$sensor, kk$ci, kk$nir)
  }
  # low sun (global table, held fixed like the timing term): a sensor difference growing below 30 degrees of
  # sun elevation, lowsun x max(0, 30 - sun) / 10 (NDVI ETM+ - OLI -0.0095; fit_global_model.R); removed from
  # the departures before estimation and added back in sensor_correction()
  if (!is.null(priors$lowsun) && !is.null(dd$d$sun)) {
    ls_obs <- pmax(0, 30 - dd$d$sun) / 10
    for (v in intersect(dd$vars, unique(priors$var))) {
      pr <- priors[priors$var == v & priors$lowsun != 0, , drop = FALSE]
      for (k in seq_len(nrow(pr))) {
        j <- dd$d$sensor == pr$sensor[k]
        dd$d[[v]][j] <- dd$d[[v]][j] - pr$lowsun[k] * ls_obs[j]
      }
    }
  }
  # with the surface the cos i terms would count the shade twice: none by default
  if (is.null(terrain_terms)) terrain_terms <- if (is.null(sf)) "linear" else "none"
  # the pair fit estimates only the sensor-specific terrain terms that the correction applies (a free term that
  # is then dropped bends the offset: Kilimanjaro's late ETM+ pairs, 12 pairs at sun 25-40 deg, took a deep-shade
  # term of -0.31 and an offset of -0.078 where the pairs' own median was +0.013)
  tt_pairs <- if (isTRUE(terrain_terms)) "all" else if (isFALSE(terrain_terms)) "none" else terrain_terms
  nog <- setdiff(dd$vars, unique(priors$var))
  if (length(nog) && any(priors$var != "default"))
    message("No global sensor prior for ", paste(nog, collapse = ", "), ": wide default prior (offset 0, sd 0.05), so ",
            "their correction rests on the site's own pairs and shared years. Refit the global model with these ",
            "indices (inst/scripts/pairs/fit_global_model.R) before using their trends.")
  so <- sensor_estimate(dd, reference = reference, priors = priors, rw_scale = rw_scale, shape = shape, ...)
  so$scene_time <- scene_time(cube$scenes$date)
  so$scene_sun <- cube$scenes$sun_elevation
  if (!is.null(priors$lowsun)) so$coef$lowsun <- priors$lowsun[match(paste(so$coef$var, so$coef$sensor),
                                                                        paste(priors$var, priors$sensor))]
  so <- window_drift(cube, so, priors)
  so$terrain_terms <- tt_pairs
  if (pairs == "auto" && shape == "season") so <- apply_pair_offsets(cube, so, dd$vars, reference, priors,
                                                                     pair_days, min_pairs, shade = sf, periods = per,
                                                                     key = shade_key)
  so$shade <- sf
  so$key_shade <- shade_key   # not "shade_key": so$shade would partially match it when the surface is off
  so$priors <- priors
  so$periods <- per
  so <- early_tm_offsets(so, per)
  so$scene_year <- sc_year
  so$geom <- if (isTRUE(geometry)) geometry_vectors(cube) else NULL
  if (isTRUE(geometry) && is.null(so$geom)) {
    txt <- paste0("The offsets of a few metres between the sensors are not corrected: ", if (snowman_checked(cube$scenes))
      "no clear, snow-free Tier 1 scene in which snowman could measure one well" else
        "they are not measured yet. Run snowman::locate_landsat() (version 0.3.0 or later), build_cube() and this step again")
    # (an area of less than 2000 pixels is too small to measure them)
    if (cube$meta$nrow * cube$meta$ncol >= 2000) warning(txt, call. = FALSE) else message(txt)
  }
  # sensor-specific terrain terms (cillum, cdark) are kept as estimates but not applied unless asked: at Pizol
  # they made ETMd and OLI disagree on the north-south contrast in the same years (z 1.7 -> 3.4), and in the
  # terrain simulator (no sensor-specific terrain effect) the pairs gave ETMd / TM cdark +0.03 / +0.04: the terms
  # absorb non-linear illumination physics x differing overpass times (2026-12-13)
  # terrain_terms: "linear" (default) applies cillum only; the deep-shade term cdark is estimated and stored
  # (cdark_est) but not applied: its per-area estimates depend on their precision (781-area pairs: precise
  # areas ~0, imprecise -0.14..-0.24; inverse-variance mean -0.006 vs random-effects -0.10), so its form is
  # open (2026-12-13; pair_bins.R). TRUE / "all" applies both, FALSE / "none" neither.
  if (isTRUE(terrain_terms)) terrain_terms <- "all"
  if (isFALSE(terrain_terms)) terrain_terms <- "none"
  terrain_terms <- match.arg(terrain_terms, c("linear", "all", "none"))
  off_terms <- switch(terrain_terms, linear = "cdark", all = character(0), none = c("cillum", "cdark"))
  if (length(off_terms)) {
    for (nm in off_terms) if (!is.null(so$coef[[nm]])) {
      so$coef[[paste0(nm, "_est")]] <- so$coef[[nm]]
      so$coef[[nm]] <- 0
    }
  }
  so$terrain_terms <- terrain_terms
  saveRDS(so, file.path(cube$dir, "sensors.rds"))
  # sensor sharpness (TM / ETM+ blur relative to OLI): estimated on the harmonised departures just saved
  if (isTRUE(sharpness) && file.exists(file.path(cube$dir, "baseline.tif"))) {
    sh <- tryCatch(sensor_sharpness(cube, vars = dd$vars), error = function(e) {
      message("Sensor sharpness not estimated: ", conditionMessage(e)); NULL })
    if (!is.null(sh)) so$sharp <- sh
  }
  far <- if (is.null(so$coef$prior_z)) NULL else so$coef[is.finite(so$coef$prior_z) & abs(so$coef$prior_z) > 2.5, , drop = FALSE]
  if (length(far) && nrow(far)) {
    message("Local pair offsets far from the global prior (|z| > 2.5): ",
            paste(sprintf("%s %s z %.1f", far$sensor, far$var, far$prior_z), collapse = ", "),
            "; check the pairs (haze, few pairs, phenology between the dates) before trusting the trends")
  }
  weak <- so$coef[so$coef$data_share < 0.5, , drop = FALSE]
  if (nrow(weak)) {
    message("Sensor offsets resting mostly on the prior (data share < 0.5): ",
            paste(unique(paste(weak$sensor, weak$var)), collapse = ", "),
            "; their uncertainty enters the trend standard errors")
  }
  so
}

# Internal: decimal years of dates
scene_time <- function(date) {
  d <- as.Date(date)
  y <- as.numeric(format(d, "%Y"))
  y + (as.numeric(format(d, "%j")) - 0.5) / ifelse(y %% 4 == 0, 366, 365)
}

# Internal: the drift of a sensor's offset (late ETM+, per year from 2021.5) for sensors estimated from the
# windows: the prior's drift, with the window offset (the mean over the sensor's kept in-season observations)
# recentred to 2021.5; and the terrain term (cillum) from the prior
window_drift <- function(cube, so, priors) {
  if (is.null(priors$drift)) return(so)
  cc <- so$coef
  cc$drift <- 0
  cc$drift_sd <- 0
  f <- file.path(cube$dir, "screen_scenes.csv")
  nk <- if (file.exists(f)) utils::read.csv(f)$n_kept else rep(1, nrow(cube$scenes))
  nk[!is.finite(nk)] <- 0
  sens <- sensor_class(cube$scenes)
  cc$cillum <- 0
  cc$cillum_sd <- 0
  cc$cdark <- 0
  cc$cdark_sd <- 0
  for (i in seq_len(nrow(cc))) {
    p <- priors[priors$var == cc$var[i] & priors$sensor == cc$sensor[i], , drop = FALSE]
    if (nrow(p) && !is.null(p$cillum) && is.finite(p$cillum[1])) {
      cc$cillum[i] <- p$cillum[1]
      cc$cillum_sd[i] <- p$cillum_sd[1]
    }
    if (nrow(p) && !is.null(p$cdark) && is.finite(p$cdark[1])) {
      cc$cdark[i] <- p$cdark[1]
      cc$cdark_sd[i] <- p$cdark_sd[1]
    }
    if (!nrow(p) || !is.finite(p$drift[1]) || p$drift[1] == 0) next
    j <- which(sens == cc$sensor[i] & nk > 0)
    if (!length(j)) next
    tm <- stats::weighted.mean(so$scene_time[j], nk[j]) - 2021.5
    cc$drift[i] <- p$drift[1]
    cc$drift_sd[i] <- p$drift_sd[1]
    cc$offset[i] <- cc$offset[i] - p$drift[1] * tm
  }
  so$coef <- cc
  so
}

# Internal: replaces the window estimates of the sensors that near-simultaneous scene pairs tie to the
# reference (pair_offsets()) by the pair estimates; the window values are kept as window_offset etc.
apply_pair_offsets <- function(cube, so, vars, reference, priors, pair_days = 3, min_pairs = 8, shade = NULL,
                               periods = NULL, key = shade_key(so)) {
  pd <- sensor_pair_data(cube, vars, max_days = pair_days)
  if (is.null(pd)) return(so)
  # Landsat 5 calibration by period (TM side of a pair)
  if (!is.null(periods) && !is.null(pd$date_a)) {
    ya <- as.numeric(format(as.Date(pd$date_a), "%Y"))
    for (v in intersect(vars, intersect(names(pd), unique(periods$var)))) {
      pd[[v]] <- pd[[v]] - ifelse(pd$sensor_a == "TM", period_delta(periods, v, "TM", ya), 0) +
        ifelse(pd$sensor_b == "TM", period_delta(periods, v, "TM", ya), 0)
    }
  }
  # acquisition timing: the global timing term (sensor-independent) removed from every index's differences
  # (the step-1 values, i.e. the global prior updated by the site's own observations, as in the correction)
  if (!is.null(pd$dsun) && !is.null(so$illum$dsun)) {
    for (v in intersect(vars, names(pd))) {
      j <- which(so$illum$var == v)
      if (!length(j)) next
      s1 <- pd$dsun / 10
      lvv <- if (!is.null(pd$level)) pmin(pmax(pd$level, 0), 0.9) - 0.5 else 0
      pd[[v]] <- pd[[v]] - so$illum$dsun[j[1]] * s1 - so$illum$dsun_lev[j[1]] * s1 * lvv
    }
  }
  if (!is.null(shade) && !is.null(pd$ndvi) && !is.null(pd$nir_a)) {
    ca <- if (is.null(pd$ci)) NULL else pd$ci + pd$dci / 2
    cb <- if (is.null(pd$ci)) NULL else pd$ci - pd$dci / 2
    for (v in intersect(unique(shade$var), names(pd))) {
      sv <- shade[shade$var == v, ]
      ka <- shade_keys(key, ca, pd$nir_a, pd$ci0_a, pd$nir0_a)
      kb <- shade_keys(key, cb, pd$nir_b, pd$ci0_b, pd$nir0_b)
      pd[[v]] <- pd[[v]] - shade_obs(sv, pd$sensor_a, ka$ci, ka$nir) + shade_obs(sv, pd$sensor_b, kb$ci, kb$nir)
    }
  }
  if (!is.null(priors$lowsun) && !is.null(pd$sun_a)) {
    for (v in intersect(vars, names(pd))) {
      la <- priors$lowsun[match(paste(v, pd$sensor_a), paste(priors$var, priors$sensor))]
      lb <- priors$lowsun[match(paste(v, pd$sensor_b), paste(priors$var, priors$sensor))]
      la[!is.finite(la)] <- 0; lb[!is.finite(lb)] <- 0
      pd[[v]] <- pd[[v]] - la * pmax(0, 30 - pd$sun_a) / 10 + lb * pmax(0, 30 - pd$sun_b) / 10
    }
  }
  # evening Landsat 8 / 9: a robust mean over its many pairs with midday scenes (evening_offsets()); the other
  # sensors by the joint pair model
  ev <- pd$sensor_a == "OLIe" | pd$sensor_b == "OLIe"
  pe <- if (any(ev)) evening_offsets(pd[ev, , drop = FALSE], vars, priors, min_pairs = min_pairs) else NULL
  po <- if (any(!ev)) pair_offsets(pd[!ev, , drop = FALSE], so, vars, reference, priors, min_pairs = min_pairs) else NULL
  if (!is.null(pe)) {
    if (is.null(po)) po <- pe else {
      for (nm in setdiff(names(po), names(pe))) pe[[nm]] <- NA
      for (nm in setdiff(names(pe), names(po))) po[[nm]] <- NA
      po <- rbind(po, pe[, names(po)])
    }
  }
  so$pairs <- list(n_pairs = length(unique(pd$pair)), max_days = pair_days, estimate = po)
  if (is.null(po)) return(so)
  cc <- so$coef
  for (nm in c("window_offset", "window_slope", "window_curv", "window_shape1", "window_shape2")) {
    if (is.null(cc[[nm]])) cc[[nm]] <- cc[[sub("window_", "", nm)]]
  }
  if (is.null(cc$n_pairs)) cc$n_pairs <- 0L
  for (nm in c("pair_offset", "pair_offset_se", "prior_z", "haze")) if (is.null(cc[[nm]])) cc[[nm]] <- NA_real_
  for (i in seq_len(nrow(po))) {
    j <- which(cc$var == po$var[i] & cc$sensor == po$sensor[i])
    if (!length(j)) next
    for (nm in c("offset", "slope", "curv", "shape1", "shape2", "offset_sd", "slope_sd", "curv_sd", "shape1_sd", "shape2_sd",
                 "drift", "drift_sd", "cillum", "cillum_sd", "cdark", "cdark_sd"))
      if (!is.null(po[[nm]])) cc[j, nm] <- po[i, nm]
    cc$n_pairs[j] <- po$n_pairs[i]
    cc$pair_offset[j] <- po$pair_offset[i]
    cc$pair_offset_se[j] <- po$pair_offset_se[i]
    cc$prior_z[j] <- po$prior_z[i]
    cc$haze[j] <- po$haze[i]
    cc$offset_source[j] <- if (po$sensor[i] == "OLIe") "pair-mean" else "pairs"
    cc$data_share[j] <- 1 - po$offset_sd[i]^2 / cc$prior_sd[j]^2
  }
  so$coef <- cc
  so$version <- 7L
  so
}

# Internal: the observation table of sensor_offsets(): departures of the kept in-season observations of
# evenly spaced rows from the stage-1 baselines, with level, cluster, scene, sensor class, satellite,
# season-year, season day and the illumination covariates
sensor_data <- function(cube, vars = NULL, n_rows = 40, illumination = TRUE, dem = NULL, max_obs = 1.2e6, codes = 1:2) {
  if (is.null(vars)) vars <- default_indices(cube)
  ss <- read_screening(cube)
  vars <- intersect(vars, ss$fit_vars)
  sc <- cube$scenes
  sens_cl <- sensor_class(sc)
  if (length(unique(sens_cl)) < 2) stop("The cube holds one sensor only", call. = FALSE)
  terrain <- illumination && !is.null(terrain_layers(cube, dem = dem))
  x_site <- site_sec(cube)
  if (!illumination) unlink(file.path(cube$dir, "terrain.tif"))
  ax <- season_axis(cube)
  bas <- terra::rast(file.path(cube$dir, "baseline.tif"))
  k <- ss$k
  cf <- ruska_file(cube, "cluster.tif")
  cl <- if (file.exists(cf)) terra::values(terra::rast(cf), mat = FALSE) else rep(1L, terra::ncell(bas))
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  rows <- unique(round(seq(1, cube$meta$nrow, length.out = min(n_rows, cube$meta$nrow))))
  # rows in an interleaved order (every 8th first, then those between), so that stopping at max_obs
  # observations (memory: ~1 kB per observation in the estimation) still spreads them over the site
  ord <- order(bit_reverse_rank(length(rows)))
  rows <- rows[ord]
  rules <- model_rules(ss$screen_args)
  out <- vector("list", length(rows))
  n_obs <- 0
  for (j in seq_along(rows)) {
    if (n_obs >= max_obs) break
    r <- rows[j]
    b <- read_cube(cube, r, 1, qa = FALSE)
    ix <- calc_indices(b$refl, vars)
    code <- read_screen(cube, r, 1)
    keep <- matrix(code %in% codes, nrow(code)) & matrix(inwin, nrow(code), ncol(code), byrow = TRUE)
    keep <- keep & !rule_drop(b$refl, sc$sun_elevation, rules, vars)
    v_b <- terra::values(bas, row = r, nrows = 1, mat = TRUE)
    lev <- predict_baseline(v_b[, paste0("ndvi", sprintf("_c%02d", seq_len(k))), drop = FALSE], sc$doy)
    nir0 <- baseline_nir(v_b, sc$doy, k)
    cells <- (r - 1) * cube$meta$ncol + seq_len(cube$meta$ncol)
    i <- which(keep, arr.ind = TRUE)
    if (!nrow(i)) next
    res <- sapply(vars, function(v) {
      pred <- predict_baseline(v_b[, paste0(v, sprintf("_c%02d", seq_len(k))), drop = FALSE], sc$doy)
      (ix[[v]] - pred)[i]
    })
    if (!is.matrix(res)) res <- matrix(res, ncol = length(vars))
    colnames(res) <- vars
    il <- illum_covariates(cube, r, 1, seq_len(nrow(sc)))
    out[[j]] <- data.frame(res, level = lev[i], cluster = cl[cells[i[, 1]]], cell = cells[i[, 1]], scene = i[, 2],
                           sensor = sens_cl[i[, 2]], satid = sc$satid[i[, 2]], year = ax$season_year[i[, 2]],
                           s = ax$s[i[, 2]], sun = sc$sun_elevation[i[, 2]],
                           sec = il$sec[i[, 2]] - x_site, dsun = il$dsun[i[, 2]] / 10,
                           dcosi = if (is.null(il$dcosi)) 0 else il$dcosi[i],
                           ddark = if (is.null(il$ddark)) 0 else matrix(il$ddark, nrow(il$ci))[i],
                           ci = if (is.null(il$ci)) NA_real_ else il$ci[i],
                           ci0 = if (is.null(il$ci0)) NA_real_ else il$ci0[i],
                           nir = if (is.null(b$refl$B08)) NA_real_ else b$refl$B08[i],
                           nir0 = if (is.null(nir0)) NA_real_ else nir0[i])
    n_obs <- n_obs + nrow(i)
  }
  d <- do.call(rbind, out)
  if (anyDuplicated(d[, c("cell", "scene")])) stop("sensor_data(): duplicated observations (internal error)", call. = FALSE)
  d <- d[!is.na(d$cluster) & !is.na(d$level), , drop = FALSE]
  d$lev <- pmin(pmax(d$level, 0), 0.9) - 0.5
  list(d = d, vars = vars, x_site = x_site, terrain = terrain, illumination = illumination,
       window = ax$window, s_scene = ax$s)
}

# Internal: the illumination and brightness covariates of sensor_correction() for the observations of
# sensor_data() (as one row), the same as pm_block_data() gives it, so that the diagnostics judge the correction
# that the models apply (without nir0 and ci0 the shade-darkness surface would be looked up by the observed
# instead of the pixel's own brightness)
obs_covariates <- function(d, sd, so) {
  one <- function(x) if (!is.null(x) && any(is.finite(x))) matrix(x, 1)
  ter <- isTRUE(so$terrain)
  list(dsun = d$dsun * 10, sec = d$sec + sd$x_site, dcosi = if (ter) one(d$dcosi), ddark = if (ter) one(d$ddark),
       ci = if (ter) one(d$ci), ci0 = if (ter) one(d$ci0), nir = one(d$nir), nir0 = one(d$nir0))
}

# Internal: ranks 1..n in bit-reversed order (0, n/2, n/4, 3n/4, ...), for spreading a prefix over 1..n
bit_reverse_rank <- function(n) {
  if (n <= 1) return(seq_len(n))
  b <- ceiling(log2(n))
  rv <- vapply(0:(2^b - 1), function(x) sum(((x %/% 2^(0:(b - 1))) %% 2) * 2^((b - 1):0)), numeric(1))
  keep <- rv[rv < n] + 1
  r <- integer(n)
  r[keep] <- seq_len(n)
  r
}

# Internal: the estimation of sensor_offsets() on a sensor_data() table (steps 1 and 2); `sec_term = FALSE`
# leaves the sensors' sun terms out (fixed at 0)
sensor_estimate <- function(dd, reference = "OLI", priors = sensor_priors(), rw_scale = 1,
                            shape = c("season", "sun", "none"), step2 = c("shared", "independent"),
                            bin_days = 20, shape_z = 3, group = c("pixel", "cluster"),
                            offset_source = c("auto", "trend", "overlap"), min_overlap_years = 3,
                            continuity = c("diagnostic", "update")) {
  continuity <- match.arg(continuity)
  group <- match.arg(group)
  offset_source <- match.arg(offset_source)
  step2 <- match.arg(step2)
  shape <- match.arg(shape)
  sec_term <- shape != "none"
  u_scene <- season_position(dd$s_scene, dd$window)
  # the two shape covariates of the sensor offsets: air mass (centred on the site's median) and its
  # square, or the position in the season window u (-1..1) and u^2 - 1/3
  dd$d$x1 <- if (shape == "sun") dd$d$sec else u_scene[dd$d$scene]
  dd$d$x2 <- if (shape == "sun") dd$d$sec^2 else u_scene[dd$d$scene]^2 - 1 / 3
  d <- dd$d
  vars <- dd$vars
  x_site <- dd$x_site
  terrain <- dd$terrain
  illumination <- dd$illumination
  # step 1 compares sensors within the same cluster, season-year and window of `bin_days` (so that a
  # season displaced from the pooled baseline, sampled at different dates by the two sensors, is not read
  # as a sensor difference or a seasonal shape); shared years are counted on cluster-years
  # (by default the same pixel: level differences between pixels of a cluster then cannot be read as a
  # level dependence of the sensor difference; the cluster grouping is kept for comparison)
  unit <- if (group == "pixel" && !is.null(d$cell)) d$cell else d$cluster
  d$g <- if (is.null(bin_days)) paste(unit, d$year) else paste(unit, d$year, floor(d$s / bin_days))
  d$gy <- paste(d$cluster, d$year)
  sens <- setdiff(sort(unique(d$sensor)), reference)
  gs <- unique(data.frame(g = d$g, s = d$sensor))
  ns_g <- table(gs$g)
  d$shared <- as.vector(ns_g[d$g]) > 1
  coef <- list()
  illum <- list()
  vcs <- list()
  for (v in vars) {
    y <- d[[v]]
    ok <- !is.na(y) & abs(y) < 0.3
    x <- d[ok, , drop = FALSE]
    y <- y[ok]
    # step 1: sensor shape terms and illumination, cluster x season-year effects absorbed
    use <- sens[vapply(sens, function(s) sum(x$sensor == s & x$shared) >= 200, logical(1))]
    X <- cbind(lev = x$lev)
    for (s in use) {
      is_s <- as.numeric(x$sensor == s)
      m <- cbind(is_s, is_s * x$lev, is_s * x$lev^2, if (sec_term) cbind(is_s * x$x1, is_s * x$x2))
      colnames(m) <- paste0(s, c("_offset", "_slope", "_curv", if (sec_term) c("_shape1", "_shape2")))
      X <- cbind(X, m)
    }
    if (illumination) {
      X <- cbind(X, dsun = x$dsun, dsun_lev = x$dsun * x$lev)
      if (terrain) {
        X <- cbind(X, dcosi = x$dcosi, dcosi_lev = x$dcosi * x$lev)
        if (!is.null(x$ddark) && isTRUE(stats::sd(x$ddark, na.rm = TRUE) > 1e-6))
          X <- cbind(X, ddark = ifelse(is.finite(x$ddark), x$ddark, 0))
      }
    }
    w <- rep(1, length(y))
    multi <- as.vector(table(x$g)[x$g]) > 1          # single observations of a group carry no information
    for (it in 1:3) {
      fit <- fe_wls(y, X, x$g, w, cluster = x$scene)
      e <- fit$resid
      s_e <- 1.4826 * stats::median(abs(e[multi]))
      if (!is.finite(s_e) || s_e <= 0) s_e <- stats::sd(e[multi])
      if (getOption("ruska.debug_fe", FALSE)) message("step 1 it ", it, ": s_e ", signif(s_e, 3), ", NA resid ", sum(!is.finite(e)))
      u <- e / (4 * s_e)
      w <- ifelse(is.finite(u) & abs(u) < 1, (1 - u^2)^2, 0)
    }
    co <- fit$coef
    se <- fit$se
    pr <- function(s, term) {
      p <- priors[priors$var == v & priors$sensor == s, , drop = FALSE]
      if (!nrow(p)) p <- priors[priors$var == "default" & priors$sensor == "default", , drop = FALSE]
      if (is.null(p[[term]])) return(c(mean = 0, sd = if (term == "curv") 0.3 else 0.03))
      out <- c(mean = p[[term]][1], sd = p[[paste0(term, "_sd")]][1])
      # pooled priors (pool_sensor_offsets()): the offset depends on the site's typical sun
      if (term == "offset" && !is.null(p$offset_site_sec) && is.finite(p$offset_site_sec[1])) {
        out[["mean"]] <- out[["mean"]] + p$offset_site_sec[1] * x_site
        out[["sd"]] <- sqrt(out[["sd"]]^2 + p$v_aa[1] + 2 * x_site * p$v_ab[1] + x_site^2 * p$v_bb[1])
      }
      out
    }
    post <- function(est, est_se, p) {
      if (!is.finite(est) || !is.finite(est_se)) return(c(p[["mean"]], p[["sd"]]))
      prec <- 1 / est_se^2 + 1 / p[["sd"]]^2
      c((est / est_se^2 + p[["mean"]] / p[["sd"]]^2) / prec, sqrt(1 / prec))
    }
    # a sensor that shares only a year or two with the others cannot tell a dependence on the level or the
    # season from the errors of its few shared scenes, and clustered standard errors of one to three scenes
    # come out far too small (synthetic sites on Svalbard's calendar, one shared year: level slopes of -0.3
    # and -0.55 where the truth was 0, and season-mean trends 0.04-0.07 per decade too low). Like its offset,
    # these terms then stay at their priors
    n_shared <- vapply(sens, function(s) length(unique(x$year[x$sensor == s & x$shared])), numeric(1))
    local <- intersect(use, sens[offset_source == "overlap" | n_shared >= min_overlap_years])
    shp <- lapply(stats::setNames(sens, sens), function(s) {
      nm <- paste0(s, c("_offset", "_slope", "_shape1", "_shape2"))
      # the season shape of the global prior is known well enough to be used without local evidence
      known <- sec_term && shape == "season" && pr(s, "shape2")[["sd"]] < 0.025
      if (s %in% local) {
        # the seasonal shape is kept only where the data show it clearly (|z| > shape_z for either term);
        # a weak shape would mostly trade off against the timing of the season-years
        keep_shape <- known || (sec_term && any(abs(co[nm[3:4]] / se[nm[3:4]]) > shape_z, na.rm = TRUE))
        list(overlap = co[nm[1]], overlap_se = se[nm[1]], slope = post(co[nm[2]], se[nm[2]], pr(s, "slope")),
             curv = post(co[paste0(s, "_curv")], se[paste0(s, "_curv")], pr(s, "curv")),
             sec = if (keep_shape) post(co[nm[3]], se[nm[3]], pr(s, "shape1")) else c(0, 0),
             sec2 = if (keep_shape) post(co[nm[4]], se[nm[4]], pr(s, "shape2")) else c(0, 0),
             shape_z = if (sec_term) max(abs(co[nm[3:4]] / se[nm[3:4]]), na.rm = TRUE) else NA)
      } else {
        list(overlap = if (s %in% use) co[nm[1]] else NA, overlap_se = if (s %in% use) se[nm[1]] else NA,
             slope = unname(pr(s, "slope")), curv = unname(pr(s, "curv")),
             sec = if (known) unname(pr(s, "shape1")) else c(0, 0),
             sec2 = if (known) unname(pr(s, "shape2")) else c(0, 0), shape_z = NA)
      }
    })
    il <- c(dsun = 0, dsun_lev = 0, dcosi = 0, dcosi_lev = 0, ddark = 0)
    hit <- intersect(names(il), names(co))
    il[hit] <- co[hit]
    # the terrain illumination term with the global prior: within-scene pairs of 781 areas, the index change
    # per unit cos(i) whatever the sensor (dci; NDVI +0.028, sd 0.021; also in the L8 - L9 placebo)
    if ("dcosi" %in% hit && !is.null(priors$dci)) {
      pdci <- priors$dci[priors$var == v & is.finite(priors$dci)]
      sdci <- priors$dci_sd[priors$var == v & is.finite(priors$dci)]
      if (length(pdci)) il[["dcosi"]] <- post(co[["dcosi"]], se[["dcosi"]], c(mean = pdci[1], sd = sdci[1]))[1]
    }
    # acquisition timing (sun elevation relative to the reference sensor's typical one, / 10 deg) with the
    # global prior from the pairs (g1, g2 of fit_global_model.R; NDVI -0.0074, level -0.0095): replaces the
    # late-ETM+ drift. Used also where step 1 could not estimate it (single-sensor seasons, few scenes).
    il_est <- c(dsun = NA, dsun_lev = NA)
    if (!is.null(priors$dsun)) {
      j <- which(priors$var == v & is.finite(priors$dsun))
      if (length(j)) {
        # held at the global value: within a site the sun elevation of a scene goes with its season and
        # weather, so the time-series estimate is confounded (Kilpisjarvi NDVI -0.019 vs -0.0074 from
        # same-day pairs); the site's own estimate is kept as dsun_est for diagnostics
        for (tt in c("dsun", "dsun_lev")) {
          il_est[[tt]] <- if (tt %in% hit) co[[tt]] else NA
          il[[tt]] <- if (illumination) priors[[tt]][j[1]] else 0
        }
      }
    } else {
      # no global timing term (literature priors): the site's own estimate is confounded with the sensor
      # offsets (sun elevation relative to OLI's typical one differs systematically by sensor), so it is
      # kept as a diagnostic only (synthetic site without any sun effect: NDVI -1.6 per 10 deg, which
      # turned the trends)
      for (tt in c("dsun", "dsun_lev")) {
        il_est[[tt]] <- if (tt %in% hit) co[[tt]] else NA
        il[[tt]] <- 0
      }
    }
    # and its deep-shade counterpart (ddark; NDVI -0.02..-0.07; estimated best from pairs lit differently)
    if (!is.null(priors$ddark)) {
      pdd <- priors$ddark[priors$var == v & is.finite(priors$ddark)]
      sdd <- priors$ddark_sd[priors$var == v & is.finite(priors$ddark)]
      if (length(pdd)) {
        il[["ddark"]] <- if ("ddark" %in% hit) post(co[["ddark"]], se[["ddark"]], c(mean = pdd[1], sd = sdd[1]))[1]
                         else if (terrain) pdd[1] else 0
      }
    }
    illum[[v]] <- data.frame(var = v, t(il), dsun_est = il_est[["dsun"]], dsun_lev_est = il_est[["dsun_lev"]],
                             row.names = NULL)
    # step 2: scene x cluster means of the departures with the shape and illumination terms removed
    adj <- co[["lev"]] * x$lev + il[["dsun"]] * x$dsun + il[["dsun_lev"]] * x$dsun * x$lev +
      il[["dcosi"]] * x$dcosi + il[["dcosi_lev"]] * x$dcosi * x$lev +
      il[["ddark"]] * (if (is.null(x$ddark)) 0 else x$ddark)
    for (s in sens) {
      j <- x$sensor == s
      adj[j] <- adj[j] + shp[[s]]$slope[1] * x$lev[j] + shp[[s]]$curv[1] * x$lev[j]^2 +
        shp[[s]]$sec[1] * x$x1[j] + shp[[s]]$sec2[1] * x$x2[j]
    }
    gs <- paste(x$scene, x$cluster)
    sw <- rowsum(w, gs)[, 1]
    keep_g <- sw >= 5
    alpha <- (rowsum(w * (y - adj), gs)[, 1] / pmax(sw, 1e-12))[keep_g]
    first <- !duplicated(gs)
    key <- x[first, c("scene", "cluster", "sensor", "year")]
    key <- key[match(names(alpha), gs[first]), ]
    pa <- lapply(stats::setNames(sens, sens), function(s) pr(s, "offset"))
    sb <- if (step2 == "shared") offset_trend_fit(alpha, key, sens, reference, pa, rw_scale) else
      offset_trend_fit_indep(alpha, key, sens, reference, pa, rw_scale)
    vcs[[v]] <- data.frame(var = v, noise_sd = sb$vc[["se"]], cluster_year_sd = sb$vc[["sy"]],
                           year_sd = if (is.na(sb$vc["sY"])) NA else sb$vc[["sY"]],
                           scene_sd = if (is.na(sb$vc["sS"])) NA else sb$vc[["sS"]], row.names = NULL)
    for (s in sens) {
      shared_sc <- unique(x$scene[x$sensor == s & x$shared])
      n_sy <- length(unique(x$year[x$sensor == s & x$shared]))
      # offsets from the shared windows (step 1) instead of step 2: always ("overlap"), or where the sensor
      # shares at least min_overlap_years season-years with the others ("auto"); standard deviation the
      # larger of the two estimates', combined with the prior
      src <- "trend"
      # the trend-continuity estimate (step 2) as such, with the prior taken out again (diagnostic)
      cont_prec <- 1 / sb$sd[[s]]^2 - 1 / pa[[s]][["sd"]]^2
      cont <- if (is.finite(cont_prec) && cont_prec > 1e-6) {
        c((sb$coef[[s]] / sb$sd[[s]]^2 - pa[[s]][["mean"]] / pa[[s]][["sd"]]^2) / cont_prec, sqrt(1 / cont_prec))
      } else c(NA_real_, NA_real_)
      cont_z <- (cont[1] - pa[[s]][["mean"]]) / sqrt(cont[2]^2 + pa[[s]][["sd"]]^2)
      if (offset_source != "trend" && is.finite(shp[[s]]$overlap) &&
          (offset_source == "overlap" || n_sy >= min_overlap_years)) {
        se_o <- max(shp[[s]]$overlap_se, sb$sd[[s]])
        po <- post(shp[[s]]$overlap, se_o, pa[[s]])
        sb$coef[[s]] <- po[1]
        sb$sd[[s]] <- po[2]
        src <- "overlap"
      }
      # continuity alone does not move the offset (placebo eras at Svalbard and Mt Elgon: z up to 14; the
      # trend itself is confounded with the step between eras): the prior stands, the continuity estimate is
      # kept as a diagnostic (continuity_offset, continuity_z)
      if (src == "trend" && continuity == "diagnostic" && s != reference) {
        sb$coef[[s]] <- pa[[s]][["mean"]]
        sb$sd[[s]] <- pa[[s]][["sd"]]
        src <- "prior"
      }
      coef[[length(coef) + 1]] <- data.frame(
        var = v, sensor = s, reference = reference,
        offset = sb$coef[[s]], slope = shp[[s]]$slope[1], curv = shp[[s]]$curv[1], shape1 = shp[[s]]$sec[1],
        shape2 = shp[[s]]$sec2[1],
        offset_sd = sb$sd[[s]], slope_sd = shp[[s]]$slope[2], curv_sd = shp[[s]]$curv[2], shape1_sd = shp[[s]]$sec[2],
        shape2_sd = shp[[s]]$sec2[2], shape_z = shp[[s]]$shape_z,
        overlap_offset = unname(shp[[s]]$overlap), overlap_se = unname(shp[[s]]$overlap_se),
        prior_offset = pa[[s]][["mean"]], prior_sd = pa[[s]][["sd"]],
        data_share = 1 - sb$sd[[s]]^2 / pa[[s]][["sd"]]^2,
        n = sum(x$sensor == s), scenes = length(unique(x$scene[x$sensor == s])),
        shared_scenes = length(shared_sc), shared_years = n_sy, offset_source = src,
        continuity_offset = cont[1], continuity_sd = cont[2], continuity_z = cont_z,
        row.names = NULL)
    }
  }
  so <- list(version = 4L, reference = reference, site_sec = x_site, shape = shape, season_u = u_scene,
             coef = do.call(rbind, coef),
             illum = do.call(rbind, illum), vc = do.call(rbind, vcs), terrain = terrain, illumination = illumination,
             rw_scale = rw_scale, priors = priors, created = Sys.time())
  class(so) <- "ruska_sensors"
  so
}

#' @export
print.ruska_sensors <- function(x, ...) {
  cat("Sensor offsets vs", x$reference, "(index units at NDVI level 0.5, season mean; shape terms:",
      if (is.null(x$shape)) "sun" else x$shape, ")\n")
  cc <- x$coef
  num <- intersect(c("offset", "offset_sd", "slope", "curv", "shape1", "shape2", "overlap_offset", "data_share"), names(cc))
  cc[num] <- lapply(cc[num], round, 4)
  print(cc[c("var", "sensor", num, "shared_scenes", "shared_years")], row.names = FALSE)
  cat("Illumination terms (terrain:", x$terrain, ")\n")
  il <- x$illum
  il[-1] <- lapply(il[-1], round, 4)
  print(il, row.names = FALSE)
  if (!is.null(x$sharp) && nrow(x$sharp)) {
    cat("Sharpness vs", x$reference, "(k per unit Laplacian of the baseline; TM through ETM+)\n")
    sh <- x$sharp[c("var", "sensor", "k", "k_se", "k_data", "k_data_se", "groups", "source")]
    sh[c("k", "k_se", "k_data", "k_data_se")] <- lapply(sh[c("k", "k_se", "k_data", "k_data_se")], round, 4)
    print(sh, row.names = FALSE)
  }
  invisible(x)
}

#' Prior distributions of the Landsat sensor terms
#'
#' Prior means and standard deviations of the sensor offsets (a, index units at NDVI 0.5), level slopes
#' (b, per NDVI unit) and curvatures (c, per squared NDVI unit around 0.5) of each sensor class relative to
#' OLI, used by [sensor_offsets()].
#'
#' `source = "global"` (default) reads the global prior fitted to near-simultaneous scene pairs of 808 areas
#' worldwide (inst/extdata/sensor_prior_global.csv, made by inst/scripts/pairs/fit_global_prior.R): per
#' index and sensor class the offset in clean air (pair differences regressed on the blue difference of the
#' two scenes, evaluated at the blue difference the two sensors show when both scenes have low aerosol), a
#' meta-regression of the offset on landscape greenness and |latitude|, and the between-area standard
#' deviation tau. With a cube, the prior mean is the meta-regression's prediction for the site's greenness
#' (median over pixels of the stage-1 NDVI baseline in the season window) and latitude, and the prior
#' standard deviation sqrt(prediction variance + tau^2 + source_sd^2): local data may move the offset
#' as far as areas actually differ from each other, not further unless they are precise. NDVI at 0.5:
#' ETM+ about -0.047, late ETM+ -0.037, TM -0.074 below OLI, tau 0.016-0.020. Also the haze slope of the
#' pair differences per unit blue difference (`haze`, `haze_sd`) and the clean-air blue excess over OLI
#' (`blue0`), used by the local pair fit. The season shape (`shape1`, `shape2`: linear and centred quadratic
#' in the season position) is that of the pairs: offsets are smallest in mid-summer (NDVI, areas >= 40 N, ETM+
#' - OLI -0.043 May-June, -0.038 July-mid August, -0.046 later; spring has the same sun as mid-summer, so not
#' sun alone). `drift` (per year, from 2021.5) for late ETM+ (+0.004 NDVI per year within areas). `cillum`:
#' change of the offset per unit cos(i) (sun incidence on the slope, minus 0.6) from within-scene variation of
#' the pairs (inst/scripts/pairs/pair_terrain.R, 781 areas), and `cdark`: per unit of max(0, 0.3 - cos i), as
#' the differences sit mostly in deep shade and at low sun (NDVI ETM+ - OLI -0.014 at cos i < 0.3 vs +0.005
#' above 0.7; NDVI cdark ETM+ -0.061, TM -0.102); `dci`: the index change per unit difference of the two
#' scenes' cos(i) (sensor-independent, also in the L8 - L9 placebo: the prior of the site's terrain
#' illumination term and a nuisance of the pair fit).
#'
#' `source = "literature"`: the earlier wide priors (offsets from Roy et al. 2016 and Ju & Masek 2016, sd
#' 0.05), for sensitivity runs.
#'
#' Rows with var and sensor "default" apply to all others (offset 0, sd 0.05; placebo sensors of
#' [sensor_robustness()] fall there).
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [screen_cube()]; NULL gives the prior at
#'   greenness 0.5 and latitude 60 degrees.
#' @param source "global" (default) or "literature".
#' @param file The global prior table (default the package's).
#' @param periods The Landsat 5 period table ([sensor_periods()]); its early-TM row sets the prior of class TM0
#'   (TM's prior + the 1999-2001 value, sd widened by the period range). Evening OLI (OLIe) gets offset 0 +- 0.03.
#' @return A data frame with var, sensor, offset, offset_sd, slope, slope_sd, curv, curv_sd, shape1,
#'   shape1_sd, shape2, shape2_sd, and for the global prior haze, haze_sd, blue0, tau, version; attribute
#'   `site` (greenness, latitude).
#' @export
sensor_priors <- function(cube = NULL, source = c("global", "literature"), file = NULL, periods = sensor_periods()) {
  source <- match.arg(source)
  shp <- data.frame(shape1 = 0, shape1_sd = 0.03, shape2 = 0, shape2_sd = 0.03)
  dflt <- data.frame(var = "default", sensor = "default", offset = 0, offset_sd = 0.05, slope = 0, slope_sd = 0.1,
                     curv = 0, curv_sd = 0.3, shp, stringsAsFactors = FALSE)
  if (source == "literature") {
    lit <- data.frame(var = "ndvi", sensor = c("ETM", "ETMd", "TM", "TM0"), offset = c(-0.015, -0.015, -0.03, -0.03),
                      offset_sd = 0.05, slope = 0, slope_sd = 0.1, curv = 0, curv_sd = 0.3, shp,
                      stringsAsFactors = FALSE)
    return(rbind(lit, dflt))
  }
  if (is.null(file)) file <- system.file("extdata", "sensor_prior_global.csv", package = "ruska")
  if (!nzchar(file) || !file.exists(file)) stop("Global sensor prior table not found: ", file, call. = FALSE)
  g <- utils::read.csv(file, stringsAsFactors = FALSE)
  site <- if (is.null(cube)) c(greenness = 0.5, abs_lat = 60) else site_covariates(cube)
  x <- c(1, site[["greenness"]] - 0.5, (site[["abs_lat"]] - 60) / 10, max(0, site[["abs_lat"]] - 68) / 10)
  mu <- g$offset + g$offset_lv * x[2] + g$offset_lat * x[3]
  pv <- g$v_int + x[2]^2 * g$v_lv + x[3]^2 * g$v_lat + 2 * x[2] * g$c_int_lv + 2 * x[3] * g$c_int_lat +
    2 * x[2] * x[3] * g$c_lv_lat
  # high-Arctic hinge (tables from 2026-12-14 on): offsets grow steeply above 68 degrees
  if (!is.null(g$offset_hlat)) {
    h0 <- function(k) { z <- g[[k]]; z[!is.finite(z)] <- 0; z }
    mu <- mu + h0("offset_hlat") * x[4]
    pv <- pv + x[4]^2 * h0("v_hlat") + 2 * x[4] * h0("c_int_hlat") + 2 * x[2] * x[4] * h0("c_lv_hlat") +
      2 * x[3] * x[4] * h0("c_lat_hlat")
  }
  if (!is.null(g$shape2)) shp <- data.frame(shape1 = g$shape1, shape1_sd = g$shape1_sd, shape2 = g$shape2,
                                            shape2_sd = g$shape2_sd)
  out <- data.frame(var = g$var, sensor = g$sensor, offset = mu, offset_sd = sqrt(pv + g$tau^2 + g$source_sd^2),
                    slope = g$slope, slope_sd = g$slope_sd, curv = g$curv, curv_sd = g$curv_sd, shp,
                    drift = if (is.null(g$drift)) 0 else g$drift, drift_sd = if (is.null(g$drift_sd)) 0 else g$drift_sd,
                    cillum = if (is.null(g$cillum)) 0 else g$cillum, cillum_sd = if (is.null(g$cillum_sd)) 0 else g$cillum_sd,
                    cdark = if (is.null(g$cdark)) 0 else g$cdark, cdark_sd = if (is.null(g$cdark_sd)) 0 else g$cdark_sd,
                    dci = if (is.null(g$dci)) NA else g$dci, dci_sd = if (is.null(g$dci_sd)) NA else g$dci_sd,
                    ddark = if (is.null(g$ddark)) NA else g$ddark, ddark_sd = if (is.null(g$ddark_sd)) NA else g$ddark_sd,
                    dsun = if (is.null(g$dsun)) NA else g$dsun, dsun_sd = if (is.null(g$dsun_sd)) NA else g$dsun_sd,
                    dsun_lev = if (is.null(g$dsun_lev)) NA else g$dsun_lev,
                    dsun_lev_sd = if (is.null(g$dsun_lev_sd)) NA else g$dsun_lev_sd,
                    haze = g$haze, haze_sd = g$haze_sd, blue0 = g$blue0, tau = g$tau, version = g$version,
                    lowsun = if (is.null(g$lowsun)) 0 else ifelse(is.finite(g$lowsun), g$lowsun, 0),
                    stringsAsFactors = FALSE)
  dflt$lowsun <- 0
  dflt[c("drift", "drift_sd", "cillum", "cillum_sd", "cdark", "cdark_sd", "dci", "dci_sd", "ddark", "ddark_sd",
         "dsun", "dsun_sd", "dsun_lev", "dsun_lev_sd", "haze", "haze_sd", "blue0", "tau", "version")] <-
    list(0, 0, 0, 0, 0, 0, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, g$version[1])
  out <- add_class_priors(out, periods)
  out <- rbind(out, dflt)
  attr(out, "site") <- site
  out
}

# Internal: priors of the classes that are not in the global table: early TM (TM0) = TM's prior plus the
# 1999-2001 period value, with the extra calibration uncertainty of sensor_periods(); evening OLI (OLIe) =
# offset 0 +- 0.03 (its timing part is in the sensor-independent timing term; what remains is estimated from
# the site's OLIe - OLI pairs and shared years), no level, season or terrain terms of its own a priori
add_class_priors <- function(out, periods = NULL) {
  tm <- out[out$sensor == "TM", , drop = FALSE]
  if (nrow(tm) && !any(out$sensor == "TM0")) {
    t0 <- tm
    t0$sensor <- "TM0"
    if (!is.null(periods)) for (i in seq_len(nrow(t0))) {
      p <- periods[periods$var == t0$var[i] & periods$sensor == "TM0", , drop = FALSE]
      if (!nrow(p)) next
      t0$offset[i] <- t0$offset[i] + p$delta[1]
      t0$offset_sd[i] <- sqrt(t0$offset_sd[i]^2 + p$delta_sd[1]^2 + p$extra_sd[1]^2)
    }
    out <- rbind(out, t0)
  }
  if (!any(out$sensor == "OLIe")) {
    vs <- unique(out$var[out$sensor != "default"])
    if (length(vs)) {
      oe <- out[match(vs, out$var), , drop = FALSE]
      oe$sensor <- "OLIe"
      num0 <- c("offset", "slope", "curv", "shape1", "shape2", "drift", "drift_sd", "cillum", "cillum_sd", "cdark",
                "cdark_sd", "lowsun")
      for (nm in intersect(num0, names(oe))) oe[[nm]] <- 0
      oe$offset_sd <- 0.03
      if (!is.null(oe$slope_sd)) oe$slope_sd <- 0.05
      if (!is.null(oe$curv_sd)) oe$curv_sd <- 0.1
      if (!is.null(oe$shape1_sd)) oe$shape1_sd <- 0.03
      if (!is.null(oe$shape2_sd)) oe$shape2_sd <- 0.03
      if (!is.null(oe$blue0)) oe$blue0 <- 0
      out <- rbind(out, oe)
    }
  }
  out
}

#' Landsat 5 TM calibration by period
#'
#' Reads the global table of the TM correction by period (inst/extdata/sensor_period_global.csv, made by
#' inst/scripts/pairs/fit_tm_periods.R from near-simultaneous ETM+ - TM pairs of 1999-2011): per index the
#' change of TM's offset in 1999-2001, 2002-04, 2005-08 and 2009-11 relative to its mean over the pairs (NDVI
#' -0.0006 / +0.0022 / +0.0014 / -0.0021; NDMI +0.009 / +0.004 / -0.002 / -0.003: a hump in all bands, SWIR1 most,
#' with the overpass time held, i.e. what the USGS lifetime gain model of Landsat 5 leaves), and for early TM (TM0,
#' before 1999; no pairs) the 1999-2001 value with an extra standard deviation equal to the range of the period
#' values (`extra_sd`; NDVI 0.004, NIRv 0.004, NDMI 0.012).
#'
#' @param file The table (default the package's).
#' @return A data frame (var, sensor, from_year, to_year, delta, delta_sd, extra_sd, n_pairs, version), or NULL.
#' @export
sensor_periods <- function(file = NULL) {
  if (is.null(file)) file <- system.file("extdata", "sensor_period_global.csv", package = "ruska")
  if (!nzchar(file) || !file.exists(file)) return(NULL)
  utils::read.csv(file, stringsAsFactors = FALSE)
}

# Internal: the period correction of one index and sensor at the given calendar years (0 outside the table)
period_delta <- function(per, v, sensor, year) {
  out <- numeric(length(year))
  if (is.null(per)) return(out)
  p <- per[per$var == v & per$sensor == sensor, , drop = FALSE]
  for (i in seq_len(nrow(p))) {
    j <- !is.na(year) & year >= p$from_year[i] & year <= p$to_year[i]
    out[j] <- p$delta[i]
  }
  out
}

# Internal: early TM (TM0) takes the site's TM offset function (estimated from TM - ETM+ pairs and shared years
# of 1999-2011) plus the 1999-2001 period value, with the extra calibration uncertainty; where the site has no
# TM of 1999-2011, TM0 keeps its own estimate (the prior). offset_parent / offset_extra_sd tell fit_trends()
# that TM0's error is TM's plus its own.
early_tm_offsets <- function(so, per = NULL) {
  cc <- so$coef
  if (!any(cc$sensor == "TM0") || !any(cc$sensor == "TM")) return(so)
  cc$offset_parent <- NA_character_
  cc$offset_extra_sd <- NA_real_
  for (v in unique(cc$var)) {
    i0 <- which(cc$var == v & cc$sensor == "TM0")
    i1 <- which(cc$var == v & cc$sensor == "TM")
    if (length(i0) != 1 || length(i1) != 1) next
    p <- if (is.null(per)) NULL else per[per$var == v & per$sensor == "TM0", , drop = FALSE]
    d0 <- if (length(p) && nrow(p)) p$delta[1] else 0
    ex <- if (length(p) && nrow(p)) sqrt(p$delta_sd[1]^2 + p$extra_sd[1]^2) else 0
    if (!length(p) || !nrow(p)) {
      pe <- if (is.null(per)) NULL else per[per$sensor == "TM0", , drop = FALSE]
      ex <- if (length(pe) && nrow(pe)) max(pe$extra_sd) else 0.01
    }
    keep <- c("n", "scenes", "shared_scenes", "shared_years", "continuity_offset", "continuity_sd", "continuity_z",
              "overlap_offset", "overlap_se", "prior_offset", "prior_sd")
    old <- cc[i0, intersect(keep, names(cc)), drop = FALSE]
    cc[i0, ] <- cc[i1, ]
    cc$sensor[i0] <- "TM0"
    cc[i0, names(old)] <- old
    cc$offset[i0] <- cc$offset[i1] + d0
    cc$offset_sd[i0] <- sqrt(cc$offset_sd[i1]^2 + ex^2)
    cc$offset_source[i0] <- paste0(cc$offset_source[i1], "+period")
    cc$offset_parent[i0] <- "TM"
    cc$offset_extra_sd[i0] <- ex
    if (!is.null(cc$prior_sd)) cc$data_share[i0] <- 1 - cc$offset_sd[i0]^2 / cc$prior_sd[i0]^2
  }
  so$coef <- cc
  so
}

# Internal: the site covariates of the global sensor prior: greenness (median over land pixels of the mean
# stage-1 NDVI baseline over the in-window scene dates; the pair areas' greenness is the mean level of
# their clear in-season pair pixels) and |latitude| of the site centre
site_covariates <- function(cube) {
  cube <- open_cube(cube)
  r <- terra::rast(file.path(cube$dir, "baseline.tif"))
  e <- terra::ext(r)
  ctr <- terra::vect(cbind(mean(c(e[1], e[2])), mean(c(e[3], e[4]))), crs = terra::crs(r))
  ll <- terra::geom(terra::project(ctr, "EPSG:4326"))
  ss <- read_screening(cube)
  ax <- season_axis(cube)
  sc <- cube$scenes
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  doy <- unique(sc$doy[inwin])
  doy <- doy[unique(round(seq(1, length(doy), length.out = min(60, length(doy)))))]
  nm <- paste0("ndvi", sprintf("_c%02d", seq_len(ss$k)))
  nr <- terra::nrow(r)
  rows <- unique(round(seq(1, nr, length.out = min(nr, 40))))
  lv <- unlist(lapply(rows, function(i) {
    cf <- terra::values(r[[nm]], row = i, nrows = 1, mat = TRUE)
    wm <- read_water_mask(cube, i, 1)
    m <- rowMeans(predict_baseline(cf, doy))
    if (!is.null(wm)) m[as.vector(wm)] <- NA
    m
  }))
  c(greenness = stats::median(lv, na.rm = TRUE), abs_lat = abs(unname(ll[1, "y"])), lat = unname(ll[1, "y"]))
}

# Internal: clean-air blue excess over OLI (reflectance) per sensor class, when no prior table gives it
landsat_blue0 <- c(TM0 = 0.010, TM = 0.010, ETM = 0.006, ETMd = 0.006, OLIe = 0, OLI = 0)

# Internal: step 2 of sensor_offsets(): sensor offsets from scene x cluster means alpha (key: scene,
# cluster, sensor, year) against per-cluster linear trends with random-walk (RW2) deviations, independent
# year anomalies (sd sy) and scene noise (sd se), both from the reference sensor; offsets with normal
# priors pa (list of c(mean, sd) per sensor). Generalised least squares with these variances; returns the
# posterior means and standard deviations of the offsets.
offset_trend_fit <- function(alpha, key, sens, reference, pa, rw_scale = 1) {
  cls <- sort(unique(key$cluster))
  yrs <- seq(min(key$year), max(key$year))
  scn <- sort(unique(key$scene))
  nc <- length(cls)
  ny <- length(yrs)
  nsc <- length(scn)
  ci <- match(key$cluster, cls)
  yi <- match(key$year, yrs)
  si <- match(key$scene, scn)
  cy <- (ci - 1) * ny + yi
  t <- (yrs - mean(yrs)) / 10
  # variance components from the reference sensor's departures from per-cluster linear trends, by pair
  # covariances: same scene / other cluster = scene + landscape-year; same year / other scene / other
  # cluster = landscape-year; same cluster-year / other scene = landscape-year + cluster-year
  o <- which(key$sensor == reference)
  r <- rep(NA_real_, length(alpha))
  for (k in seq_len(nc)) {
    j <- o[ci[o] == k]
    if (length(j) >= 3) r[j] <- stats::residuals(stats::lm(alpha[j] ~ t[yi[j]]))
  }
  ok <- which(!is.na(r))
  pairs <- function(g) {
    s1 <- rowsum(r[ok], g[ok])[, 1]
    s2 <- rowsum(r[ok]^2, g[ok])[, 1]
    n <- as.numeric(table(g[ok])[names(s1)])
    c(sum((s1^2 - s2) / 2), sum(n * (n - 1) / 2))
  }
  # pair sums within groups, then differences of nested groupings
  p_scene <- pairs(si)                         # same scene (any cluster; clusters differ within a scene)
  p_cy <- pairs(cy)                            # same cluster-year (other scenes, same cluster)
  p_year <- pairs(yi)                          # same year (any scene, any cluster)
  p_sc_cy <- c(0, 0)                           # same scene and same cluster: none (one alpha per pair)
  # same year, other scene, other cluster = year pairs - scene pairs - cluster-year pairs
  oth <- p_year - p_scene - p_cy
  cov_scene_year <- if (p_scene[2] > 0) p_scene[1] / p_scene[2] else 0
  cov_year <- if (oth[2] > 0) oth[1] / oth[2] else 0
  cov_cy <- if (p_cy[2] > 0) p_cy[1] / p_cy[2] else 0
  v_tot <- mean(r[ok]^2)
  sY2 <- max(cov_year, 0)
  sS2 <- max(cov_scene_year - sY2, 0)
  sy2 <- max(cov_cy - sY2, 0)
  se2 <- max(v_tot - sY2 - sS2 - sy2, 0.25 * v_tot)
  fl <- 0.01 * v_tot
  sY2 <- max(sY2, fl); sS2 <- max(sS2, fl); sy2 <- max(sy2, fl)
  ns <- length(sens)
  n <- length(alpha)
  # unknowns: offsets | cluster intercepts, slopes | landscape RW2 deviations | landscape-year anomalies |
  # cluster-year anomalies | scene effects
  j_tr <- ns + seq_len(2 * nc)
  j_rw <- ns + 2 * nc + seq_len(ny)
  j_Y <- max(j_rw) + seq_len(ny)
  j_cy <- max(j_Y) + seq_len(nc * ny)
  j_s <- max(j_cy) + seq_len(nsc)
  p <- max(j_s)
  X <- matrix(0, n, p)
  for (s in seq_len(ns)) X[key$sensor == sens[s], s] <- 1
  X[cbind(seq_len(n), ns + 2 * ci - 1)] <- 1
  X[cbind(seq_len(n), ns + 2 * ci)] <- t[yi]
  X[cbind(seq_len(n), j_rw[yi])] <- 1
  X[cbind(seq_len(n), j_Y[yi])] <- 1
  X[cbind(seq_len(n), j_cy[cy])] <- 1
  X[cbind(seq_len(n), j_s[si])] <- 1
  P <- matrix(0, p, p)
  mu0 <- numeric(p)
  for (s in seq_len(ns)) {
    P[s, s] <- 1 / pa[[s]][["sd"]]^2
    mu0[s] <- pa[[s]][["mean"]]
  }
  diag(P)[j_tr] <- 1e-2
  R <- diag(1 / (25 * (sY2 + sy2)), ny)
  if (ny >= 3) R <- R + crossprod(diff(diag(ny), differences = 2)) / (rw_scale^2 * (sY2 + sy2))
  P[j_rw, j_rw] <- R
  diag(P)[j_Y] <- 1 / sY2
  diag(P)[j_cy] <- 1 / sy2
  diag(P)[j_s] <- 1 / sS2
  A <- crossprod(X) / se2 + P
  b <- crossprod(X, alpha) / se2 + P %*% mu0
  ch <- chol(A)
  co <- backsolve(ch, forwardsolve(t(ch), b))[, 1]
  V <- chol2inv(ch)
  list(coef = stats::setNames(co[seq_len(ns)], sens), sd = stats::setNames(sqrt(diag(V))[seq_len(ns)], sens),
       vc = c(se = sqrt(se2), sy = sqrt(sy2), sY = sqrt(sY2), sS = sqrt(sS2)))
}

# Internal: the earlier step 2 with independent cluster-year anomalies and scene x cluster noise (kept for
# comparison; its offset standard deviations were 2-3 times too small in placebo tests)
offset_trend_fit_indep <- function(alpha, key, sens, reference, pa, rw_scale = 1) {
  cls <- sort(unique(key$cluster))
  yrs <- seq(min(key$year), max(key$year))
  nc <- length(cls)
  ny <- length(yrs)
  ci <- match(key$cluster, cls)
  yi <- match(key$year, yrs)
  cy <- (ci - 1) * ny + yi
  o <- key$sensor == reference
  n_cy <- tabulate(cy[o], nc * ny)
  ss_cy <- rowsum(alpha[o], cy[o])[, 1]
  m_cy <- ss_cy / n_cy[as.integer(names(ss_cy))]
  dev <- alpha[o] - m_cy[as.character(cy[o])]
  df <- sum(n_cy[n_cy > 0] - 1)
  se2 <- if (df > 2) sum(dev^2) / df else stats::var(alpha)
  idx <- as.integer(names(m_cy))
  cc <- (idx - 1) %/% ny + 1
  ty <- (idx - 1) %% ny + 1
  res <- unlist(lapply(split(seq_along(m_cy), cc), function(ii) {
    if (length(ii) < 3) return(numeric(0))
    stats::residuals(stats::lm(m_cy[ii] ~ ty[ii]))
  }))
  sy2 <- if (length(res) > 3) max(mean(res^2) - se2 * mean(1 / n_cy[idx]), (0.1 * sqrt(se2))^2) else se2
  t <- (yrs - mean(yrs)) / 10
  ns <- length(sens)
  n <- length(alpha)
  # unknowns: offsets | cluster intercepts and slopes | RW deviations (cluster x year) | year anomalies
  p <- ns + 2 * nc + 2 * nc * ny
  X <- matrix(0, n, p)
  for (s in seq_len(ns)) X[key$sensor == sens[s], s] <- 1
  X[cbind(seq_len(n), ns + 2 * ci - 1)] <- 1
  X[cbind(seq_len(n), ns + 2 * ci)] <- t[yi]
  X[cbind(seq_len(n), ns + 2 * nc + cy)] <- 1
  X[cbind(seq_len(n), ns + 2 * nc + nc * ny + cy)] <- 1
  P <- matrix(0, p, p)
  mu0 <- numeric(p)
  for (s in seq_len(ns)) {
    P[s, s] <- 1 / pa[[s]][["sd"]]^2
    mu0[s] <- pa[[s]][["mean"]]
  }
  diag(P)[ns + seq_len(2 * nc)] <- 1e-2
  R <- diag(1 / (25 * sy2), ny)
  if (ny >= 3) R <- R + crossprod(diff(diag(ny), differences = 2)) / (rw_scale^2 * sy2)
  for (k in seq_len(nc)) {
    j <- ns + 2 * nc + (k - 1) * ny + seq_len(ny)
    P[j, j] <- R
  }
  ja <- ns + 2 * nc + nc * ny + seq_len(nc * ny)
  diag(P)[ja] <- 1 / sy2
  A <- crossprod(X) / se2 + P
  b <- crossprod(X, alpha) / se2 + P %*% mu0
  ch <- chol(A)
  co <- backsolve(ch, forwardsolve(t(ch), b))[, 1]
  V <- chol2inv(ch)
  list(coef = stats::setNames(co[seq_len(ns)], sens), sd = stats::setNames(sqrt(diag(V))[seq_len(ns)], sens),
       vc = c(se = sqrt(se2), sy = sqrt(sy2)))
}

# Internal: weighted least squares with absorbed group effects (within transformation); standard errors
# clustered by `cluster` when given (e.g. scenes, whose pixels share departures), else naive
fe_wls <- function(y, X, g, w, cluster = NULL) {
  g <- as.integer(factor(g))
  sw <- rowsum(w, g)[, 1]
  dm <- function(z) z - (rowsum(w * z, g)[, 1] / pmax(sw, 1e-12))[g]
  yd <- dm(y)
  Xd <- apply(X, 2, dm)
  if (!is.matrix(Xd)) Xd <- matrix(Xd, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  A <- crossprod(Xd * w, Xd)
  # a tiny ridge keeps terms the data do not identify (e.g. a sensor sharing one year) solvable: their
  # estimates go to ~0 with huge SEs, so the priors decide them downstream
  A <- A + diag(1e-9 * max(diag(A), 1e-12), ncol(A))
  co <- solve(A, crossprod(Xd * w, yd))[, 1]
  e <- yd - Xd %*% co
  Ai <- solve(A)
  if (is.null(cluster)) {
    df <- max(1, sum(w > 0) - ncol(X) - length(unique(g[w > 0])))
    s2 <- sum(w * e^2) / df
    se <- sqrt(diag(Ai) * s2)
  } else {
    U <- rowsum(Xd * (w * e[, 1]), cluster)
    G <- nrow(U)
    V <- Ai %*% crossprod(U) %*% Ai * G / max(G - 1, 1)
    se <- sqrt(diag(V))
  }
  # terms without information in the weighted data (a column constant within every group, or all its
  # observations down-weighted to 0): the clustered sandwich gives them SE 0, which would let their ~0
  # estimate override the priors downstream; they get an infinite SE instead
  info <- colSums(Xd^2 * w)
  se[!(info > 1e-8 * max(info, 1e-12))] <- Inf
  names(se) <- colnames(X)
  list(coef = co, se = se, resid = e[, 1])
}

# Internal: the sensor harmonisation of a cube (sensors.rds), as a list like that of sensor_offsets()
# (older tables of offsets and slopes are converted: no sun or illumination terms), or NULL for
# single-sensor cubes or when none has been estimated
sensor_table <- function(cube) {
  # cube$sensor_file: an alternative harmonisation (trend_sensitivity())
  f <- file.path(cube$dir, if (is.null(cube$sensor_file)) "sensors.rds" else cube$sensor_file)
  if (!file.exists(f) || length(unique(sensor_class(cube$scenes))) < 2) return(NULL)
  so <- readRDS(f)
  if (is.data.frame(so)) {
    if (!nrow(so)) return(NULL)
    so$offset_sd <- so$offset_se
    so <- list(version = 1L, reference = so$reference[1], coef = so, terrain = FALSE, illumination = FALSE,
               illum = data.frame(var = unique(so$var), dsun = 0, dsun_lev = 0, dcosi = 0, dcosi_lev = 0))
  }
  # versions 1-2: air-mass shape terms named sec / sec2
  if (is.null(so$shape)) so$shape <- "sun"
  cc <- so$coef
  if (is.null(cc$shape1)) {
    cc$shape1 <- if (is.null(cc$sec)) 0 else cc$sec
    cc$shape1_sd <- if (is.null(cc$sec_sd)) 0 else cc$sec_sd
    cc$shape2 <- if (is.null(cc$sec2)) 0 else cc$sec2
    cc$shape2_sd <- if (is.null(cc$sec2_sd)) 0 else cc$sec2_sd
  }
  # versions before 7 knew no early-TM class: TM0 scenes take TM's correction (as they did then)
  if (any(cc$sensor == "TM") && !any(cc$sensor == "TM0")) {
    t0 <- cc[cc$sensor == "TM", , drop = FALSE]
    t0$sensor <- "TM0"
    cc <- rbind(cc, t0)
  }
  so$coef <- cc
  so
}

# Internal: the two shape covariates of the sensor offsets at scenes cols (list x1, x2): air mass centred on
# the site's median and its square, or the season position u and u^2 - 1/3
shape_covariates <- function(so, il, cols) {
  if (identical(so$shape, "season") && !is.null(so$season_u)) {
    u <- so$season_u[cols]
    list(x1 = u, x2 = u^2 - 1 / 3)
  } else {
    x0 <- if (is.null(so$site_sec)) 0 else so$site_sec
    list(x1 = il$sec - x0, x2 = (il$sec - x0)^2)
  }
}

# Internal: position of season days s in the season window, -1 at its start and 1 at its end (clamped
# to -1.2..1.2 outside)
season_position <- function(s, window) {
  pmin(pmax(2 * (s - window[1]) / (window[2] - window[1]) - 1, -1.2), 1.2)
}

# Internal: the harmonisation correction (index units, pixel x obs) of one variable: the offsets of the
# observations' sensors at their greenness levels and sun elevations, plus the illumination terms. so: a
# sensor_table(); sens: the observations' sensor classes (by scene); lev: greenness levels (pixel x obs);
# il: illum_covariates() of the same observations. NULL if nothing applies.
sensor_correction <- function(so, v, sens, lev, il, cols = NULL) {
  cc <- so$coef[so$coef$var == v, , drop = FALSE]
  ia <- so$illum[so$illum$var == v, , drop = FALSE]
  hit <- intersect(unique(sens), cc$sensor)
  if (!length(hit) && (!nrow(ia) || all(unlist(ia[-1]) == 0))) return(NULL)
  lv <- pmin(pmax(lev, 0), 0.9) - 0.5
  if (is.null(cols)) cols <- seq_along(sens)
  sh <- shape_covariates(so, il, cols)
  off <- matrix(0, nrow(lev), ncol(lev))
  for (s in hit) {
    j <- which(sens == s)
    r <- cc[cc$sensor == s, ][1, ]
    cv <- if (is.null(r$curv) || !is.finite(r$curv)) 0 else r$curv
    dr <- if (is.null(r$drift) || !is.finite(r$drift) || is.null(so$scene_time)) 0 else
      r$drift * (so$scene_time[cols][j] - 2021.5)
    # Landsat 5 calibration by period (TM, 1999-2011)
    if (!is.null(so$periods) && !is.null(so$scene_year) && s %in% so$periods$sensor[so$periods$extra_sd == 0])
      dr <- dr + period_delta(so$periods, v, s, so$scene_year[cols][j])
    off[, j] <- r$offset + r$slope * lv[, j, drop = FALSE] + cv * lv[, j, drop = FALSE]^2 +
      matrix(r$shape1 * sh$x1[j] + r$shape2 * sh$x2[j] + dr, nrow(lev), length(j), byrow = TRUE)
    ls <- if (is.null(r$lowsun) || !is.finite(r$lowsun) || is.null(so$scene_sun)) 0 else r$lowsun
    if (ls != 0) off[, j] <- off[, j] + matrix(ls * pmax(0, 30 - so$scene_sun[cols][j]) / 10, nrow(lev),
                                               length(j), byrow = TRUE)
    # terrain: the offset changes with the sun's incidence on the slope (shaded slopes read differently)
    # the differences sit mostly in deep shade / low sun: linear part + max(0, 0.3 - cos i)
    cl <- if (is.null(r$cillum) || !is.finite(r$cillum)) 0 else r$cillum
    cd <- if (is.null(r$cdark) || !is.finite(r$cdark)) 0 else r$cdark
    if (!is.null(il$ci) && (cl != 0 || cd != 0)) {
      ci <- il$ci[, j, drop = FALSE]
      ci[!is.finite(ci)] <- 0.6
      off[, j] <- off[, j] + cl * (ci - 0.6) + cd * pmax(0, 0.3 - ci)
    }
    # shade-darkness surface (NDVI; R/shade.R): by the observation's own NIR reflectance and cos i
    if (!is.null(so$shade) && v %in% so$shade$var && !is.null(il$nir)) {
      kk <- shade_keys(shade_key(so), il$ci, il$nir, il$ci0, il$nir0)
      off[, j] <- off[, j] + shade_lookup(so$shade[so$shade$var == v, ], s,
                                          if (is.null(kk$ci)) NULL else kk$ci[, j, drop = FALSE],
                                          kk$nir[, j, drop = FALSE])
    }
  }
  if (nrow(ia)) {
    ds <- matrix(il$dsun / 10, nrow(lev), ncol(lev), byrow = TRUE)
    off <- off + ia$dsun * ds + ia$dsun_lev * ds * lv
    if (!is.null(il$dcosi)) off <- off + ia$dcosi * il$dcosi + ia$dcosi_lev * il$dcosi * lv
    if (!is.null(il$ddark) && !is.null(ia$ddark) && is.finite(ia$ddark)) off <- off + ia$ddark * il$ddark
  }
  off
}

# Internal: the sensor class of every scene for the harmonisation: the instrument, with
#  - Landsat 7 scenes from 2020 on as "ETMd": its drifting orbit (earlier overpasses, higher sun zenith)
#    changed its reflectances noticeably from 2020 (Qiu et al. 2021);
#  - TM scenes before 1999 as "TM0" (`split_tm`): no other sensor flew then, so their correction cannot be
#    checked against pairs, and Landsat 5's calibration changed most in its first years (the 2007 revision
#    changed 1984-1991 gains by up to 15 %, Chander et al. 2007); TM0 takes TM's offset plus a calibration
#    prior with a wider uncertainty (sensor_offsets());
#  - off-nominal OLI acquisitions as "OLIe" (`split_oli`): at high latitude (Svalbard, > ~74 N) Landsat 8-9
#    also image in the evening from other paths (sun lower and from the west-northwest); in the same cluster,
#    year and 20-day window they read NDVI +0.043 above the midday scenes at Svalbard, and they exist for no
#    other sensor, so a growing share of them is a false trend. An OLI scene is off-nominal when its local
#    solar time (scenes$solar_hour, from open_cube()) is more than 3 h from the median of the site's OLI
#    scenes; at least 10 such scenes are needed, otherwise they stay OLI.
sensor_class <- function(scenes, split_tm = TRUE, split_oli = TRUE) {
  s <- scenes$sensor
  if (is.null(s)) return(s)
  drift <- !is.na(scenes$satid) & scenes$satid == "LE07" & as.Date(scenes$date) >= as.Date("2020-01-01")
  s[drift] <- "ETMd"
  if (split_tm) {
    early <- !is.na(s) & s == "TM" & as.Date(scenes$date) < as.Date("1999-01-01")
    s[early] <- "TM0"
  }
  if (split_oli && !is.null(scenes$solar_hour)) {
    oli <- which(!is.na(s) & s == "OLI" & is.finite(scenes$solar_hour))
    if (length(oli) >= 30) {
      h <- scenes$solar_hour[oli]
      # circular median: the median of the departures from the circular mean
      a <- h * pi / 12
      m <- (atan2(mean(sin(a)), mean(cos(a))) * 12 / pi) %% 24
      m <- (m + stats::median(((h - m + 12) %% 24) - 12)) %% 24
      d <- abs(((h - m + 12) %% 24) - 12)
      off <- oli[d > 3]
      if (length(off) >= 10) s[off] <- "OLIe"
    }
  }
  s
}

# Internal: the classes that stand for one instrument (for era summaries and the shade surface)
sensor_family <- function(cls) {
  f <- cls
  f[f %in% c("TM0")] <- "TM"
  f[f %in% c("ETMd")] <- "ETM"
  f[f %in% c("OLIe")] <- "OLI"
  f
}
