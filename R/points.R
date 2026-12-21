#' Index time series and season metrics at points
#'
#' For each point (e.g. field plots or PhenoCam sites in a GeoPackage), takes the pixel the point falls
#' in and returns the fitted daily curve of every variable in every season-year, the kept observations
#' and, optionally, the season metrics of [fit_pixels()] with their standard errors.
#'
#' The curves cover each season-year's window (`axis$window` of the priors); outside it (the unobserved
#' winter at gap sites) there are no rows. Uncertainty of a curve value is summarised simply, from the
#' pixel's own data:
#' * `resid_sd`: robust residual SD of the pixel's kept observations around its fitted curves (MAD over
#'   all years, index units): the typical scatter of a single observation;
#' * `n_eff`: triangular-weighted number of kept observations within `window` days of the date in the
#'   same season-year (1 at the date, falling to 0 at `window` days);
#' * `days_to_obs`: days to the nearest kept observation of that season-year;
#' * `se`: `resid_sd / sqrt(max(n_eff, 1))`, a rough local standard error of the curve value. It ignores
#'   the priors (which narrow it in data gaps) and errors shared by a cluster-year (which widen it), so
#'   treat it as a ranking of data support; the posterior SEs of the metrics (`n_draws` in [fit_pixels()])
#'   are the model-based ones.
#'
#' Anomalies are relative to the pixel's typical curve and split into four additive parts,
#' `anomaly = anom_timing_shared + anom_timing_local + anom_level_shared + anom_level_local`:
#' * timing, shared: the typical curve shifted by the pixel's cluster's spring and autumn shifts of that
#'   season-year (scaled by the pixel's sensitivity tau), minus the typical curve: an earlier or later
#'   season common to similar vegetation in the landscape (weather, snowmelt);
#' * timing, local: the further change from the pixel's own shifts;
#' * level, shared: the cluster's level anomaly of the season-year (greener or browner year for that
#'   vegetation, scaled by the pixel's sensitivity b);
#' * level, local: the pixel's own deviation from that (site conditions, damage, microclimate).
#' Flexible-mode pixels have no timing parts.
#'
#' The phenological state (greenness and moisture indices; NA for colour indices) describes where the
#' season-year curve is on the date: `stage` is the position between the season's minimum on that side
#' of the peak (0) and the peak (1); `phase` is "before" (stage < 0.15 before the peak), "green-up",
#' "peak" (stage >= 0.9), "senescence" or "after" (stage < 0.15 after the peak), with the 15 / 90 %
#' thresholds of the MODIS and HLS phenology products; `days_since_up` counts from the day the curve
#' passed half-way to the peak (the season-year's `up_doy`). `rate` is the slope of the curve.
#'
#' @param cube A `ruska_cube` with pixel models ([fit_pixels()]).
#' @param points Points: a path to a vector file (e.g. GeoPackage; see `layer`), a `SpatVector` or an `sf`
#'   object. Reprojected to the cube's coordinate system. Polygons are reduced to their centroids.
#' @param layer Layer of the file (default: the first).
#' @param id Name of the attribute column that identifies the points (default: the row number, `point`).
#' @param vars Variables (default: all fitted ones).
#' @param step Spacing (days) of the curves.
#' @param window Half-width (days) for `n_eff`.
#' @param metrics Also return the season metrics (and their SEs and the support, where present).
#' @param obs Also return the kept observations.
#' @return A list of data frames: `curves` (id, var, season_year, date, doy, value, typical (the pixel's
#'   typical curve: its normal year), the anomaly `value - typical` and its additive parts (see Details),
#'   rate (index units per day), stage, phase, days_since_up (see Details), spring_shift, autumn_shift,
#'   resid_sd, n_eff, days_to_obs, se), `obs` (id, var,
#'   date, season_year, value, fitted, resid_sd, screening code, transient blue of the screening), `metrics` (id, var, season_year (NA for the
#'   typical curve), metric, value, se, support), and `points` (id, cell, x, y in the cube's system,
#'   class of [cluster_pixels()]; cell NA outside the cube), and, when [snow_dates()] has been run, `snow`
#'   (per point and season-year melt-out and snow-on days with their brackets, SE and flags). Points
#'   outside the cube or on unfitted pixels (water, no data) get no curves. Static pixels (class 1, bare
#'   ground) get their stage-1 baseline as the typical curve, raised or lowered per season-year by its
#'   level departure (all of it in `anom_level_local`), no state or shifts, and no colour curves.
#' @examples
#' \dontrun{
#' fit_pixels(cube)
#' ex <- extract_points(cube, "plots.gpkg", id = "plot")
#' per <- summarise_periods(ex, periods)    # periods: id, start, end
#' }
#' @export
extract_points <- function(cube, points, layer = NULL, id = NULL, vars = NULL, step = 1, window = 15,
                           metrics = TRUE, obs = TRUE) {
  st <- pixel_fit_state(cube)
  cube <- st$cube
  if (is.null(vars)) vars <- names(st$fit)
  miss <- setdiff(vars, names(st$fit))
  if (length(miss)) stop("Not fitted: ", paste(miss, collapse = ", "), call. = FALSE)
  pts <- if (is.character(points)) {
    if (is.null(layer)) terra::vect(points) else terra::vect(points, layer = layer)
  } else if (inherits(points, "SpatVector")) points else terra::vect(points)
  if (terra::geomtype(pts) != "points") pts <- terra::centroids(pts)
  tmpl <- st$baseline
  pts <- terra::project(pts, terra::crs(tmpl))
  xy <- terra::crds(pts)
  ids <- if (is.null(id)) seq_len(nrow(xy)) else {
    if (!id %in% names(pts)) stop("No column ", id, " in the points", call. = FALSE)
    pts[[id, drop = TRUE]]
  }
  idn <- if (is.null(id)) "point" else id
  cells <- terra::cellFromXY(tmpl, xy)
  clsf <- ruska_file(cube, "class.tif")
  pcls <- if (file.exists(clsf)) terra::extract(terra::rast(clsf, lyrs = 1), cells)[, 1] else rep(NA_integer_, length(cells))
  ptab <- data.frame(id = ids, cell = cells, x = xy[, 1], y = xy[, 2], class = pcls)
  names(ptab)[1] <- idn
  if (anyNA(cells)) warning(sum(is.na(cells)), " point(s) outside the cube", call. = FALSE)
  axis <- st$priors$axis
  cv_all <- ob_all <- list()
  ok <- which(!is.na(cells))
  po <- if (length(ok)) point_obs(st, cells[ok], vars)
  if (length(ok)) {
    cc <- cells[ok]
    st$pre <- list(cells = cc, baseline = terra::extract(st$baseline, cc))
    if (!is.null(st$cluster)) st$pre$cluster <- terra::extract(st$cluster, cc)
    if (!is.null(st$drops)) st$pre$drops <- terra::extract(st$drops, cc)
    for (v in vars) st$pre[[paste0("fit_", v)]] <- terra::extract(st$fit[[v]], cc)
  }
  for (ii in seq_along(ok)) {
    i <- ok[ii]
    cv <- pixel_fit(cube, cell = cells[i], var = vars, step = step, state = st, series = FALSE)$curves
    if (is.null(cv$var)) cv <- cbind(var = vars, cv)
    if (all(is.na(cv$fitted))) {
      # static pixels (bare ground) are not modelled: typical curve = stage-1 baseline, each season-year
      # shifted by its level departure (fit_pixels()); colour indices are left out
      if (!isTRUE(pcls[i] == 1L)) next
      cv <- static_curves(st, cells[i], vars, step)
      if (is.null(cv)) next
    }
    o <- po[[ii]]
    kept <- o$used
    for (v in vars) {
      c1 <- cv[cv$var == v, ]
      if (!nrow(c1)) next
      t1 <- as.numeric(c1$date)
      ko <- kept & is.finite(o[[v]])
      od <- as.numeric(o$date[ko])
      fit_o <- stats::approx(t1, c1$fitted, od)$y      # NA outside the windows (and across winter gaps)
      fit_o[!(o$season_year[ko] %in% c1$season_year)] <- NA
      e <- o[[v]][ko] - fit_o
      rsd <- stats::mad(e, na.rm = TRUE)
      inw <- !is.na(fit_o)
      od <- od[inw]
      oy <- o$season_year[ko][inw]
      neff <- dto <- numeric(nrow(c1))
      for (yr in unique(c1$season_year)) {
        r <- which(c1$season_year == yr)
        oo <- od[oy == yr]
        if (!length(oo)) {
          neff[r] <- 0
          dto[r] <- NA
          next
        }
        d <- abs(outer(t1[r], oo, "-"))
        dim(d) <- c(length(r), length(oo))
        neff[r] <- rowSums(matrix(pmax(0, 1 - d / window), nrow(d)))
        dto[r] <- apply(d, 1, min)
      }
      stt <- curve_state(c1$fitted, c1$season_year, as.numeric(c1$date), state = !is_colour_index(v))
      cv_all[[length(cv_all) + 1]] <- data.frame(
        id = ids[i], var = v, season_year = c1$season_year, date = c1$date, doy = c1$doy,
        value = c1$fitted, typical = c1$typical, anomaly = c1$fitted - c1$typical,
        anom_timing_shared = c1$shifted_shared - c1$typical, anom_timing_local = c1$shifted - c1$shifted_shared,
        anom_level_shared = c1$prior, anom_level_local = c1$own,
        rate = stt$rate, stage = stt$stage, phase = stt$phase, days_since_up = stt$days_since_up,
        spring_shift = c1$spring_shift, autumn_shift = c1$autumn_shift,
        resid_sd = rsd, n_eff = neff, days_to_obs = dto, se = rsd / sqrt(pmax(neff, 1)))
      if (obs && any(ko)) {
        ob_all[[length(ob_all) + 1]] <- data.frame(
          id = ids[i], var = v, date = o$date[ko], season_year = o$season_year[ko], value = o[[v]][ko],
          fitted = fit_o, resid_sd = rsd, screen = o$screen[ko], tblue = o$tblue[ko])
      }
    }
  }
  bind <- function(l) {
    d <- do.call(rbind, c(l, make.row.names = FALSE))
    if (!is.null(d)) names(d)[1] <- idn
    d
  }
  res <- list(curves = bind(cv_all), obs = if (obs) bind(ob_all), points = ptab)
  if (metrics && length(ok)) res$metrics <- point_metrics(cube, cells[ok], ids[ok], idn, vars)
  snf <- ruska_file(cube, "snow.tif")
  if (length(ok) && file.exists(snf)) res$snow <- point_snow(terra::rast(snf), cells[ok], ids[ok], idn, axis$years)
  res
}

# Internal: season metrics, their SEs and the support at the given cells, long format.
point_metrics <- function(cube, cells, ids, idn, vars) {
  f <- function(n) ruska_file(cube, n)
  sup <- if (file.exists(f("support.tif"))) terra::extract(terra::rast(f("support.tif")), cells)
  out <- list()
  for (v in vars) {
    mf <- f(paste0("metrics_", v, ".tif"))
    if (!file.exists(mf)) next
    m <- terra::extract(terra::rast(mf), cells)
    uf <- f(paste0("uncertainty_", v, ".tif"))
    u <- if (file.exists(uf)) terra::extract(terra::rast(uf), cells)
    nm <- names(m)
    yr <- suppressWarnings(as.integer(sub("^([0-9]{4})_.*$", "\\1", nm)))
    met <- ifelse(is.na(yr), sub("^typical_", "", nm), sub("^[0-9]{4}_", "", nm))
    for (j in seq_along(nm)) {
      se <- if (!is.null(u) && paste0(nm[j], "_se") %in% names(u)) u[[paste0(nm[j], "_se")]] else NA_real_
      sp <- if (!is.na(yr[j]) && !is.null(sup) && paste0(yr[j], "_n") %in% names(sup)) sup[[paste0(yr[j], "_n")]] else NA_real_
      out[[length(out) + 1]] <- data.frame(id = ids, var = v, season_year = yr[j], metric = met[j],
                                           value = m[[j]], se = se, support = sp)
    }
  }
  d <- do.call(rbind, c(out, make.row.names = FALSE))
  if (!is.null(d)) {
    names(d)[1] <- idn
    d <- d[order(d[[1]], d$var, d$season_year, na.last = FALSE), ]
    rownames(d) <- NULL
  }
  d
}

# Internal: curves of a static pixel (class 1) in the layout of pixel_fit()$curves: the stage-1 baseline
# as the typical curve, each season-year raised or lowered by its level departure (year mean - typical
# mean in metrics_<v>.tif); timing parts 0, shifts NA; colour indices left out
static_curves <- function(st, cell, vars, step) {
  axis <- st$priors$axis
  k <- st$ss$k
  bv <- as.matrix(terra::extract(st$baseline, cell))
  out <- list()
  sg <- seq(axis$window[1], axis$window[2], by = step)
  doy <- season_doy(sg, axis$start_doy)
  for (v in vars[!vapply(vars, is_colour_index, TRUE)]) {
    cf <- bv[, paste0(v, sprintf("_c%02d", seq_len(k))), drop = FALSE]
    if (!all(is.finite(cf))) next
    tv <- as.vector(predict_baseline(cf, doy))
    mf <- file.path(st$cube$dir, paste0("metrics_", v, ".tif"))
    mv <- if (file.exists(mf)) unlist(terra::extract(terra::rast(mf), cell)) else NULL
    for (y in axis$years) {
      off <- if (!is.null(mv)) mv[paste0(y, "_mean")] - mv["typical_mean"] else 0
      if (!is.finite(off)) off <- 0
      out[[length(out) + 1]] <- data.frame(
        var = v, season_year = y, date = as.Date(season_dates(axis, y, sg), origin = "1970-01-01"), doy = doy, fitted = tv + off,
        typical = tv, shifted_shared = tv, shifted = tv, prior = 0, own = off,
        spring_shift = NA_real_, autumn_shift = NA_real_)
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Internal: the observations of the given cells as the pixel models used them: indices from the bands
# they need, the cached final screening codes (written if missing or stale), kept = codes 1 and 2, minus
# the low-sun blue > red and the dark observations (see pm_block_data()). Reads only the tiles holding the points.
point_obs <- function(st, cells, vars) {
  cube <- st$cube
  sa <- st$pf$screen_args
  if (is.null(sa)) sa <- st$priors$settings$screen_args
  if (is.null(sa)) sa <- list()
  rules <- model_rules(sa)
  sa <- sa[setdiff(names(sa), model_rule_names)]
  args <- utils::modifyList(list(local = TRUE, radius = 300, max_share = 0.5, min_eval = 30, local_blue = 1,
                                 scene_share = 0.8, scene_blue = 2), sa)
  cf <- screen_cache_valid(cube, args)
  if (is.null(cf)) {
    message("Caching the screening codes")
    cf <- cache_screen(cube, sa)
  }
  ext <- function(f) {
    m <- as.matrix(terra::extract(terra::rast(f), cells))
    dimnames(m) <- NULL
    m
  }
  codes <- ext(cf)
  off <- cube$scenes$offset
  rb <- union(index_bands(vars), rule_bands(rules, vars))
  refl <- stats::setNames(lapply(rb, function(b) {
    pmax(sweep(ext(file.path(cube$dir, paste0(b, ".tif"))), 2, off, "-"), 1) / 10000
  }), rb)
  used <- codes == 1L | codes == 2L
  used[is.na(used)] <- FALSE
  used[rule_drop(refl, cube$scenes$sun_elevation, rules, vars)] <- FALSE
  ind <- calc_indices(refl[index_bands(vars)], vars)
  sy <- st$priors$axis$season_year
  tbf <- file.path(cube$dir, "tblue.tif")
  tb <- if (file.exists(tbf)) {
    m <- ext(tbf)
    matrix(decode_tblue(m), nrow(m))
  } else matrix(NA_real_, length(cells), nrow(cube$scenes))
  lapply(seq_along(cells), function(i) {
    d <- data.frame(date = cube$scenes$date, season_year = sy, screen = codes[i, ], used = used[i, ],
                    tblue = tb[i, ])
    for (v in vars) d[[v]] <- ind[[v]][i, ]
    d
  })
}

#' Scenes that sit below the fitted curves across the landscape
#'
#' Multi-day haze or thin-cloud episodes can pass the screening when whole runs of scenes are affected
#' (neighbouring dates are hazy too) and the per-observation departures stay under the thresholds; they
#' then pull the season-year curves down a little (Varangerbotn, 13-17 Aug 2020: kept NDVI 1.6-2.1
#' baseline scales low across the landscape, blue only +0.4-0.7). This check takes a regular sample of
#' pixels, compares every kept observation with the pixel's fitted curve (residual / the pixel's robust
#' residual SD) and flags scenes whose median standardised residual is below `z`. Real abrupt damage
#' (defoliation, fire) does not show here, because the curves follow it; haze is transient. Flagged scenes
#' within `gap` days of each other form an episode (at least `min_scenes`). Metric anomalies late in the season of a year with an
#' episode should be read with care (a slight early-senescence / low-level bias). Only scenes in the
#' season window are judged.
#'
#' @param cube A `ruska_cube` with pixel models.
#' @param n_pixels Pixels in the regular sample.
#' @param var Variable (default NDVI).
#' @param z Threshold of the scene's median standardised residual (default -2; at Varangerbotn 5 % of
#'   the scenes were below -2.4, the August 2020 haze scenes at -4 to -5).
#' @param min_obs Least sampled kept observations for a scene to be judged.
#' @param gap Days between flagged scenes that join them into one episode.
#' @param min_scenes Least flagged scenes in an episode (single low scenes are common and weigh little
#'   against the robust, smooth curves).
#' @return A list: `scenes` (date, season_year, n, median standardised residual `z`, median transient
#'   blue `tblue`, `flag`) and `episodes` (season_year, start, end, number of flagged scenes, mean z,
#'   share of the season-year's sampled kept observations in them).
#' @examples
#' \dontrun{
#' fit_pixels(cube)
#' hz <- scene_check(cube)
#' }
#' @export
scene_check <- function(cube, n_pixels = 300, var = "ndvi", z = -2, min_obs = 20, gap = 7, min_scenes = 2) {
  cube <- open_cube(cube)
  mr <- terra::rast(ruska_file(cube, paste0("metrics_", var, ".tif")), lyrs = 1)
  cells <- terra::spatSample(mr, min(n_pixels, terra::ncell(mr)), method = "regular", cells = TRUE,
                             na.rm = TRUE)[, 1]
  pts <- terra::vect(terra::xyFromCell(mr, cells), crs = terra::crs(mr))
  ex <- suppressWarnings(extract_points(cube, pts, vars = var, metrics = FALSE, obs = TRUE))
  o <- ex$obs[is.finite(ex$obs$fitted) & ex$obs$resid_sd > 0, ]
  # only the season window: winter scenes (low sun, snow at the edges) are not used for the metrics,
  # and their departures say nothing about the season-year's anomalies (Alps: a January episode)
  axis <- season_axis(cube)
  s_obs <- axis$s[match(o$date, cube$scenes$date)]
  o <- o[is.finite(s_obs) & s_obs >= axis$window[1] & s_obs <= axis$window[2], ]
  o$z <- (o$value - o$fitted) / o$resid_sd
  sc <- do.call(rbind, lapply(split(o, o$date), function(d) {
    data.frame(date = d$date[1], season_year = d$season_year[1], n = nrow(d), z = stats::median(d$z),
               tblue = stats::median(d$tblue, na.rm = TRUE))
  }))
  sc$flag <- sc$n >= min_obs & sc$z < z
  rownames(sc) <- NULL
  f <- sc[sc$flag, ]
  ep <- if (nrow(f)) {
    grp <- cumsum(c(TRUE, diff(as.numeric(f$date)) > gap))
    nyr <- tapply(sc$n, sc$season_year, sum)
    e <- do.call(rbind, lapply(split(f, grp), function(d) {
      data.frame(season_year = d$season_year[1], start = min(d$date), end = max(d$date), scenes = nrow(d),
                 z = mean(d$z), obs_share = sum(d$n) / nyr[[as.character(d$season_year[1])]])
    }))
    e[e$scenes >= min_scenes, , drop = FALSE]
  } else NULL
  if (is.null(ep) || !nrow(ep)) ep <- data.frame(season_year = integer(0), start = as.Date(character(0)),
                                                 end = as.Date(character(0)), scenes = integer(0),
                                                 z = numeric(0), obs_share = numeric(0))
  rownames(ep) <- NULL
  list(scenes = sc, episodes = ep)
}

# Internal: rate, stage, phase and days since half-way green-up of season-year curves (x on dates t)
curve_state <- function(x, sy, t, state = TRUE, low = 0.15, high = 0.9) {
  n <- length(x)
  rate <- stage <- dsu <- rep(NA_real_, n)
  phase <- rep(NA_character_, n)
  for (yr in unique(sy)) {
    r <- which(sy == yr & is.finite(x))
    if (length(r) < 3) next
    xr <- x[r]
    tr <- t[r]
    rate[r] <- c((xr[2] - xr[1]) / (tr[2] - tr[1]), (xr[-(1:2)] - xr[seq_len(length(r) - 2)]) /
                   (tr[-(1:2)] - tr[seq_len(length(r) - 2)]),
                 (xr[length(r)] - xr[length(r) - 1]) / (tr[length(r)] - tr[length(r) - 1]))
    if (!state) next
    j <- which.max(xr)
    lo1 <- min(xr[seq_len(j)])
    lo2 <- min(xr[j:length(xr)])
    before <- seq_along(xr) <= j
    base <- ifelse(before, lo1, lo2)
    sg <- (xr - base) / pmax(xr[j] - base, 1e-9)
    stage[r] <- sg
    phase[r] <- ifelse(sg >= high, "peak", ifelse(before, ifelse(sg < low, "before", "green-up"),
                                                  ifelse(sg < low, "after", "senescence")))
    u <- which(before & sg >= 0.5)[1]
    if (!is.na(u)) dsu[r] <- tr - tr[u]
  }
  list(rate = rate, stage = stage, phase = phase, days_since_up = dsu)
}

#' Summaries of the point curves over sampling periods
#'
#' Summarises the output of [extract_points()] over given periods per point, for example the weekly
#' intervals of biodiversity sampling: for each period and index the mean of the fitted value, of its
#' anomaly and the anomaly's four parts, of the rate, the stage and phase at the period's middle, the
#' kept observations within the period, and the mean local standard error.
#'
#' @param ex The result of [extract_points()].
#' @param periods A data frame with the point identifier (the `id` column of `extract_points()`, or
#'   `point`), `start` and `end` (dates; inclusive), and any other columns (kept).
#' @return A data frame: one row per period and index.
#' @export
summarise_periods <- function(ex, periods) {
  cv <- ex$curves
  idn <- names(cv)[1]
  if (!idn %in% names(periods)) stop("periods needs the point identifier column ", idn, call. = FALSE)
  if (!all(c("start", "end") %in% names(periods))) stop("periods needs columns start and end", call. = FALSE)
  periods$start <- as.Date(periods$start)
  periods$end <- as.Date(periods$end)
  num <- c("value", "anomaly", "anom_timing_shared", "anom_timing_local", "anom_level_shared",
           "anom_level_local", "rate", "se")
  out <- list()
  for (i in seq_len(nrow(periods))) {
    p <- periods[i, , drop = FALSE]
    sel <- cv[[idn]] == p[[idn]] & cv$date >= p$start & cv$date <= p$end
    if (!any(sel)) next
    d <- cv[sel, , drop = FALSE]
    mid <- p$start + as.numeric(p$end - p$start) / 2
    for (v in unique(d$var)) {
      dv <- d[d$var == v, , drop = FALSE]
      m <- vapply(num, function(cn) mean(dv[[cn]], na.rm = TRUE), 0)
      k <- which.min(abs(as.numeric(dv$date - mid)))
      nobs <- if (!is.null(ex$obs)) {
        sum(ex$obs[[idn]] == p[[idn]] & ex$obs$var == v & ex$obs$date >= p$start & ex$obs$date <= p$end)
      } else NA_integer_
      out[[length(out) + 1]] <- cbind(p, data.frame(var = v, t(m), stage_mid = dv$stage[k],
                                                    phase_mid = dv$phase[k], n_obs = nobs, days_covered = nrow(dv)))
    }
  }
  res <- do.call(rbind, c(out, make.row.names = FALSE))
  if (!is.null(res)) names(res)[names(res) %in% num] <- paste0("mean_", names(res)[names(res) %in% num])
  res
}

# Internal: snow dates at the given cells, one row per point and season-year
point_snow <- function(sr, cells, ids, idn, years) {
  v <- terra::extract(sr, cells)
  out <- do.call(rbind, lapply(years, function(y) {
    nm <- paste0(y, c("_melt_doy", "_melt_lo", "_melt_hi", "_melt_se", "_melt_flag", "_snowon_doy",
                      "_snowon_lo", "_snowon_hi", "_snowon_flag"))
    if (!all(nm %in% names(v))) return(NULL)
    d <- data.frame(id = ids, season_year = y, v[, nm])
    names(d) <- c(idn, "season_year", sub(paste0("^", y, "_"), "", nm))
    d
  }))
  out[order(out[[1]], out$season_year), ]
}
