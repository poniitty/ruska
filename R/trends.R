#' Fit long-term trends of the seasonal curves (Landsat)
#'
#' For multi-decadal (Landsat) cubes: per pixel and index, the typical seasonal curve is allowed to change
#' slowly and linearly over the years, in four interpretable ways, and the year-to-year variation is kept
#' as anomalies around that trend:
#'
#' y = typ(doy - shift) x level + e, with
#' shift = tau x D_c(year) + (beta_sp x h + beta_au x (1 - h)) x t + own year shifts,
#' level: the seasonal amplitude scaled by (1 + b x A_c(year) + beta_amp x t), plus beta_lev x t,
#'
#' where t is the time from the reference year in decades, D_c and A_c the cluster's shifts and level
#' anomalies of the year (from [cluster_priors()]), h the spring weight of the observation, and the own
#' year shifts and own level curves are shrunk towards zero as in [fit_pixels()]. A year with one or two
#' observations therefore cannot pull the trend: it is explained by its cluster's (early or late, green or
#' brown) year and the pixel's trend line.
#'
#' The cluster priors carry the year-to-year anomalies only: by default each cluster's linear trend (an
#' equal-weight regression of its yearly shifts and level anomalies on time) is removed from them, and the
#' pixel's trend coefficients are its total trends, with a prior centred on the landscape's mean trend.
#' Clusters are similar in their seasonal curves (largely their greenness), which is no reason to expect
#' similar trends; shrinking pixel trends towards cluster trends made the trend maps follow the clusters.
#' The prior widths (the spread of the pixels' trends) are estimated from the data by default: EM on a
#' pilot sample of rows. `cluster_trend = TRUE` gives the earlier set-up (pixel deviations from the cluster
#' trends, fixed widths), for comparison.
#'
#' From the trend curves the function derives the trends (per decade) of the season-window mean
#' (integral greenness divided by the window length), the median over the window, the peak, the seasonal
#' amplitude (peak minus the window minimum), the peak day, the half-way days of green-up and senescence
#' and the season length between them, as differences between the curves 1 decade apart around the
#' reference year. Standard errors come from posterior draws of the pixel coefficients, of the cluster
#' trends removed from the priors (their year scatter, widened for the lag-1 autocorrelation of the yearly
#' values: green and brown years come in runs), of the landscape trend (prior mean, in proportion to
#' the prior's share of the posterior) and of the sensor offsets.
#'
#' Multi-sensor cubes are harmonised with the sensor offsets of [sensor_offsets()] (sensors.rds, made by
#' [cluster_priors()] if missing) before fitting.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [cluster_priors()].
#' @param vars Indices (default the non-colour indices of the priors).
#' @param t0 Reference year (default the middle of the season-years).
#' @param prior_sd "auto" (default: estimated, see `pilot_pixels`) or prior standard deviations of the
#'   pixels' trends around the landscape mean (around the cluster trends with `cluster_trend = TRUE`), per
#'   decade: spring and autumn shift (days), amplitude (relative) and level (index units).
#' @param cluster_trend FALSE (default): detrended cluster priors, pixel totals with a prior centred on the
#'   landscape trend. TRUE: the earlier set-up, pixel deviations from their cluster's trend.
#' @param year_weight,year_weight_cap Equal weight per season-year (default TRUE): a pixel's observations in a
#'   year are weighted by its mean number of kept observations per observed year divided by that year's
#'   number, bounded by 1 / cap and cap (default 4), so that the trend describes the years rather than the
#'   data-rich recent era (Landsat 8-9). On the synthetic spatial test (4 seeds) the amplitude-trend error fell
#'   from 0.007 to 0.004 per decade and the spring-shift slopes from 0.89 to 1.01; at Kilpisjarvi observation
#'   weighting had made pixel trends ~40 % steeper than the equal-year cluster trends.
#' @param pilot_pixels,em_steps Size of the pilot sample (pixels, in evenly spaced rows) and number of EM
#'   steps (pilot fits) for `prior_sd = "auto"`; the estimates are bounded (shifts 1-30 d, amplitude
#'   0.02-1, level 0.001-0.02 per decade; for amplitude-form indices the level trend
#'   stays centred on 0 with width at most 0.01) and saved in trends.rds (`prior_sd`, `prior_mean`, `em`).
#' @param lambda,mu Smoothing and shrinkage of the own year curves (default as [fit_pixels()]: from
#'   smoothing.rds or 100, and 0.1).
#' @param rho,rho_tau,own_sd Shrinkage of b, tau and the own year shifts, as in [fit_pixels()].
#' @param n_draws Posterior draws for the standard errors (default 30).
#' @param step Day step of the grid for the metrics (default 0.5).
#' @param uncertain_weight,screen_args Observation weights and screening arguments (default those of the
#'   priors).
#' @param min_rel_amp Timing trends (shifts, peak, half-way days, season length) are left out (NA) where the
#'   relative seasonal amplitude (max - min) / max of the pixel's stage-1 NDVI baseline in the season window
#'   is below this (default 0.2; weakly seasonal tropical-mountain or evergreen pixels, whose half-way days
#'   jump between seasons). Written as typical_ndvi_rel_amp.
#' @param year_range First and last season-year of the trend period (e.g. c(1999, 2026)): the
#'   observations and the cluster years outside it take no part in the trends (the typical curves and
#'   priors are unchanged). `NULL` (default): the period that [trend_period()] finds from the amount of
#'   data (early eras with mostly unobserved season-years are left out); if no period of at least 15
#'   years qualifies, no trends are estimated (old outputs of the main run are removed and the reason is
#'   written to `summary/landscape_trends.csv`). `"all"`: every season-year (the behaviour before
#'   2026-12-23). Within-era runs (`sensors`) keep to the period too.
#' @param period Arguments passed to [trend_period()] (e.g. `list(min_share = 0.5)`).
#' @param sensors Optional sensor classes whose observations alone are used (e.g. "OLI", or c("ETM",
#'   "ETMd")): a within-era trend, see [fit_era_trends()]. The period defaults to the season-years in
#'   which these sensors observed; the sensor correction is still applied (its offsets cancel within one
#'   sensor, its overpass-time, low-sun and darkness terms do not), and the offset uncertainty enters the
#'   standard errors only through the shares of the sensors kept (ETM vs ETMd).
#' @param weak_mode Pixels whose relative NDVI amplitude is below `min_rel_amp` (weakly or irregularly
#'   seasonal) are fitted without timing (default TRUE): no cluster or own shifts, no timing trends, no
#'   one-peak shape constraint and an additive level, as in the flexible mode of [cluster_priors()]
#'   (`general = "weak"` does the same for whole clusters already in the priors). Their level, mean, median,
#'   peak and amplitude trends are kept.
#' @param sparse Thresholds for sparse or no vegetation, from the pixel's stage-1 NDVI baseline in the season
#'   window: peak below `peak` (default 0.25) or seasonal range below `amp` (default 0.08). At Kilpisjarvi
#'   pixels below 0.4 typical peak NDVI (boulder fields, rock) had negative trends (season mean -0.003 per
#'   decade, 22-35 % significant) although same-day image pairs of 994 areas show the sensor correction
#'   right at low NDVI; a few hundredths of NDVI of seasonal signal are as easily changed by lichen, moisture,
#'   illumination or snow remnants as by vegetation. NULL: no flag.
#' @param sparse_action "mask" (default): no trends for sparse pixels, only their typical values and the
#'   `sparse` layer; "flag": trends kept, `sparse` layer 1.
#' @param min_season Pixels whose typical season (half-way green-up to half-way senescence) is shorter than
#'   this many days (late snowbeds) get no timing trends (default 40); their level, peak and integral trends
#'   are kept. Their melt-out trend ([sen_trends()] on snow.tif) describes their timing better.
#' @param memmax,max_cells,workers Memory per worker (GB), block size override and parallel workers.
#' @param pixels Optional: fit only evenly spaced rows holding about this many pixels (sensitivity runs; the
#'   other pixels are NA).
#' @param priors_file,suffix The priors to use (default priors.rds) and a suffix for the output files
#'   (trend_<var><suffix>.tif, trends<suffix>.rds), so that alternative runs do not overwrite the main one.
#'   With a cube whose `sensor_file` is set, the observations are harmonised with that sensor table (see
#'   [trend_sensitivity()]).
#' @param landscape Also the landscape trends (default TRUE): the mean of the pixels' trends of each metric
#'   with a standard error in which the error components that all pixels share are drawn once for the whole
#'   site: the removed cluster trends (their year scatter; one draw for all clusters, i.e. fully correlated
#'   between clusters, conservative), the landscape prior mean and each sensor's offset. A pixel's own
#'   standard error tells how well its trend is known, not whether the landscape trend differs from 0: the
#'   pixels of a site share these errors, so most pixels can pass |z| > 2 while the landscape trend does not.
#'   `se_sensor` is the part of the SE from the sensor offsets alone. In trends.rds as `landscape`; printed.
#'   Costs about two more trend-metric evaluations per draw.
#' @param min_early_years Determined landscape springs / autumns (cluster_priors()) needed in the first half of the
#'   trend period for the timing trends, and the peak and amplitude trends that move with them, to count as
#'   reliable (default 5). The landscape table gets `early_years` and `reliable`, and fit_trends() warns when they
#'   are too few. In sampling replays on the Svalbard calendar (2-4 determined springs before the middle) the
#'   landscape spring trend had the wrong sign in 2 of 5 runs with z 4-8, the peak trend with it, while the
#'   season-mean trend stayed within its SE (RMS z 0.7). Svalbard_sub has 0.
#' @return Invisibly, the file names. Writes to the results folder ([ruska_dirs()]; with a `suffix` to
#'   `results/sensitivity/`) trend_<var>.tif (layers named by metric_trend, metric_trend_se, typical_metric,
#'   and n_obs, n_years, first_year, last_year) and trends.rds; without a suffix also the landscape trends
#'   and their timing support to `summary/` (landscape_trends.csv, timing_support.csv).
#' @examples
#' \dontrun{
#' # Landsat: after sensor_offsets() and cluster_priors()
#' tr <- fit_trends(cube, workers = 2, memmax = 3)
#' tr$landscape                              # also summary/landscape_trends.csv
#' fit_trends(cube, year_range = c(1999, 2026), pixels = 3000, suffix = "_y99")
#' }
#' @export
fit_trends <- function(cube, vars = NULL, t0 = NULL, prior_sd = "auto", cluster_trend = FALSE,
                       pilot_pixels = 2000, em_steps = 3, year_weight = TRUE, year_weight_cap = 4,
                       lambda = NULL, mu = 0.1, rho = 10, rho_tau = 10, own_sd = 5, n_draws = 30, step = 0.5,
                       uncertain_weight = NULL, screen_args = NULL, min_rel_amp = 0.2, year_range = NULL,
                       sensors = NULL, weak_mode = TRUE, sparse = c(peak = 0.25, amp = 0.08),
                       sparse_action = c("mask", "flag"), min_season = 40, memmax = 2, max_cells = NULL, workers = 1, pixels = NULL, priors_file = "priors.rds",
                       suffix = "", landscape = TRUE, min_early_years = 5, period = list()) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, priors_file)
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  priors <- readRDS(pf)
  if (is.null(priors$timing)) stop("fit_trends() needs priors with timing", call. = FALSE)
  if (identical(year_range, "all")) {
    year_range <- NULL
  } else if (is.null(year_range)) {
    # the trend period from the amount of data (trend_period()); within-era runs keep to it too
    tp <- do.call(trend_period, c(list(cube, priors_file = priors_file), period))
    if (!tp$ok) {
      message("No trends estimated (", tp$reason, ")")
      if (!nzchar(suffix) && is.null(sensors)) trends_not_estimated(cube, tp$reason)
      return(invisible(structure(list(ok = FALSE, reason = tp$reason, period = tp), class = "ruska_no_trends")))
    }
    if (is.null(sensors)) year_range <- c(tp$start, tp$end) else {
      sc_cls <- sensor_class(cube$scenes)
      inw <- priors$axis$s >= priors$axis$window[1] & priors$axis$s <= priors$axis$window[2]
      sy <- priors$axis$season_year[sc_cls %in% sensors & inw]
      sy <- sy[sy >= tp$start & sy <= tp$end]
      if (!length(sy)) {
        msg <- sprintf("no season-years of %s in the trend period %d-%d", paste(sensors, collapse = ", "), tp$start, tp$end)
        message("No trends estimated (", msg, ")")
        return(invisible(structure(list(ok = FALSE, reason = msg, period = tp), class = "ruska_no_trends")))
      }
      year_range <- range(sy)
    }
  }
  ss <- read_screening(cube)
  if (is.null(vars)) vars <- priors$vars[!vapply(priors$vars, is_colour_index, logical(1))]
  vars <- intersect(vars, priors$vars)
  if (is.null(uncertain_weight)) uncertain_weight <- priors$settings$uncertain_weight
  if (is.null(screen_args)) screen_args <- priors$settings$screen_args
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  sparse_action <- match.arg(sparse_action)
  if (is.null(sparse)) sparse <- c(0, 0)
  keep_sensor <- NULL
  if (!is.null(sensors)) {
    sc_cls <- sensor_class(cube$scenes)
    keep_sensor <- sc_cls %in% sensors
    if (!any(keep_sensor)) stop("No scenes of sensor(s) ", paste(sensors, collapse = ", "), call. = FALSE)
    if (is.null(year_range)) {
      inw <- axis$s >= axis$window[1] & axis$s <= axis$window[2]
      year_range <- range(axis$season_year[keep_sensor & inw])
    }
  }
  if (is.null(t0)) t0 <- if (is.null(year_range)) mean(range(years)) else mean(year_range)
  if (is.null(lambda)) {
    sf <- file.path(cube$dir, "smoothing.rds")
    lambda <- if (file.exists(sf)) readRDS(sf)$lambda else 100
  }
  pen <- year_penalties(k, lambda, mu, vars)
  auto_sd <- identical(prior_sd, "auto")
  sd0 <- if (auto_sd) trend_sd_start() else utils::modifyList(trend_sd_default(), as.list(prior_sd))
  width <- if (is.null(priors$settings$width)) 10 else priors$settings$width
  sg <- seq(axis$window[1], axis$window[2], by = step)
  inyr <- if (is.null(year_range)) rep(TRUE, ny) else years >= year_range[1] & years <= year_range[2]
  ctr <- lapply(stats::setNames(vars, vars), function(v) cluster_trends(priors, v, t0, sg, inyr))
  trend <- list(tau = (axis$season_year - t0) / 10,
                prec = lapply(stats::setNames(vars, vars), function(v) vapply(sd0, function(x) 1 / x^2, numeric(1))))
  priors_fit <- priors
  if (!cluster_trend) {
    # the cluster priors carry the year-to-year anomalies (early / late, green / brown years), not the
    # trend: each cluster's linear trends are removed from its yearly shifts and level anomalies, and the
    # pixel's total trend is estimated with a prior centred on the landscape trend
    priors_fit <- detrend_priors(priors, ctr, t0)
    trend$lev_ct <- lapply(ctr, function(ct) ct[, "amp"])
    trend$mean0 <- lapply(stats::setNames(vars, vars), function(v) landscape_mean0(ctr[[v]], v %in% priors$amplitude))
    trend$mean0_se <- lapply(stats::setNames(vars, vars), function(v) landscape_mean0(ctr[[v]], v %in% priors$amplitude, se = TRUE))
  }
  sens_unc <- sensor_trend_sensitivity(cube, priors, vars, t0, inyr, sensors)
  lnames <- trend_layer_names()
  memmax <- check_memmax(memmax, workers)
  settings <- list(rho = rho, rho_tau = rho_tau, own_sd = own_sd, width = width, n_draws = n_draws,
                   uncertain_weight = uncertain_weight, screen_args = screen_args, sens_unc = sens_unc,
                   min_rel_amp = min_rel_amp, year_range = year_range, cluster_trend = cluster_trend,
                   keep_sensor = keep_sensor, weak_mode = weak_mode, sparse_peak = sparse[1], sparse_amp = sparse[2],
                   sparse_action = sparse_action, min_season = min_season,
                   year_weight = year_weight, year_weight_cap = year_weight_cap)
  if (landscape) {
    # landscape-level draws: the parts of a pixel's trend error that all pixels share are drawn once per
    # draw for the whole site (the same numbers in every block): the error of the removed cluster trends
    # (their year scatter; one draw for all clusters, since a landscape's clusters share the weather of a
    # year: conservative), of the landscape prior mean and of each sensor's offset
    nd0 <- max(2, n_draws)
    settings$land <- lapply(stats::setNames(vars, vars), function(v) {
      ns <- if (is.null(sens_unc[[v]])) 0 else ncol(sens_unc[[v]]$h)
      list(zc = matrix(stats::rnorm(3 * nd0), 3, nd0), zm = matrix(stats::rnorm(3 * nd0), 3, nd0),
           zs = matrix(stats::rnorm(max(ns, 1) * nd0), max(ns, 1), nd0))
    })
  }
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  nw <- max(1, future::nbrOfWorkers())
  par <- nw > 1
  em <- NULL
  if (auto_sd) {
    # prior widths from the data: the spread of the pixels' trends around the landscape mean, by EM on a
    # pilot sample of evenly spaced rows (posterior means and variances of the pilot fits)
    pr <- pilot_rows(cube, pilot_pixels)
    message("Trend prior widths: pilot fits on ", length(pr), " rows, ", em_steps, " EM steps")
    em <- list()
    for (step_i in seq_len(em_steps)) {
      st <- utils::modifyList(settings, list(pilot = TRUE, n_draws = 2))
      res <- future.apply::future_lapply(pr, function(r) {
        if (par) worker_setup()
        trend_block(cube, r, 1, vars, ss, priors_fit, st, pen, trend, sg, ctr, t0)
      }, future.seed = TRUE)
      for (v in vars) {
        pm <- do.call(rbind, lapply(res, `[[`, v))
        upd <- trend_em_update(pm, sd_now = 1 / sqrt(trend$prec[[v]]), amp = v %in% priors$amplitude,
                               cluster_trend = cluster_trend,
                               mean0 = if (cluster_trend) c(sp = 0, au = 0, amp = 0, lev = 0) else trend$mean0[[v]])
        trend$prec[[v]] <- 1 / upd$sd^2
        if (!cluster_trend) trend$mean0[[v]] <- upd$mean
        em[[v]] <- rbind(em[[v]], data.frame(step = step_i, t(upd$sd_eff), n = upd$n,
                                             mean_sp = upd$mean[["sp"]], mean_au = upd$mean[["au"]],
                                             mean_amp = upd$mean[["amp"]], mean_lev = upd$mean[["lev"]]))
      }
    }
    for (v in vars) {
      e <- em[[v]][nrow(em[[v]]), ]
      message(sprintf("  %s: between-pixel sd per decade spring %.1f d, autumn %.1f d, amplitude %.3f, level %.4f",
                      v, e$sp, e$au, e$amp, e$lev))
    }
  }
  prior_sd <- lapply(trend$prec, function(x) 1 / sqrt(x))
  subset <- !is.null(pixels)
  blocks <- if (subset) data.frame(row = pilot_rows(cube, pixels), nrows = 1L) else
    pm_blocks(cube, memmax, 520, 5000, ny, screen_args, max_cells)
  files <- unname(vapply(paste0("trend_", vars, suffix, ".tif"), function(n) out_path(cube, n, result_where(suffix)), ""))
  tmpl <- terra::rast(file.path(cube$dir, "baseline.tif"))[[1]]
  nc <- cube$meta$ncol
  if (subset) {
    # a sample of evenly spaced rows (sensitivity runs): results collected and written at the end, NA elsewhere
    acc <- lapply(stats::setNames(vars, vars), function(v) matrix(NA_real_, terra::ncell(tmpl), length(lnames)))
  } else {
    outs <- lapply(files, function(f) {
      r <- terra::rast(tmpl, nlyrs = length(lnames))
      names(r) <- lnames
      terra::writeStart(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = c(result_gdal(), "INTERLEAVE=PIXEL"))
      r
    })
    names(outs) <- vars
    on.exit(for (r in outs) try(terra::writeStop(r), silent = TRUE), add = TRUE)
  }
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  message("Trend models: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows, ", nw, " at a time")
  land_acc <- list()
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  t_start <- Sys.time()
  for (bi in seq_along(batches)) {
    bt <- batches[[bi]]
    res <- future.apply::future_lapply(bt, function(b) {
      if (par) worker_setup()
      trend_block(cube, blocks$row[b], blocks$nrows[b], vars, ss, priors_fit, settings, pen, trend, sg, ctr, t0)
    }, future.seed = TRUE)
    for (i in seq_along(bt)) {
      b <- bt[i]
      wm <- read_water_mask(cube, blocks$row[b], blocks$nrows[b])
      for (v in vars) {
        m <- res[[i]][[v]]
        la <- attr(m, "land")
        if (!is.null(la)) land_acc[[v]] <- if (is.null(land_acc[[v]])) la else
          Map(`+`, land_acc[[v]], la[names(land_acc[[v]])])
        if (!is.null(wm) && any(wm)) m[wm, ] <- NA
        if (subset) {
          acc[[v]][(blocks$row[b] - 1) * nc + seq_len(blocks$nrows[b] * nc), ] <- m
        } else terra::writeValues(outs[[v]], m, blocks$row[b], blocks$nrows[b])
      }
    }
    el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    done <- max(bt)
    message(sprintf("  %d of %d blocks done (%s%s)", done, nrow(blocks), format_minutes(el / 60),
                    if (done < nrow(blocks)) paste0(", about ", format_minutes(el / 60 / done * (nrow(blocks) - done)), " left") else ""))
  }
  if (subset) {
    for (v in vars) {
      r <- terra::rast(tmpl, nlyrs = length(lnames))
      terra::values(r) <- acc[[v]]
      names(r) <- lnames
      terra::writeRaster(r, files[match(v, vars)], overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
    }
  } else for (v in vars) terra::writeStop(outs[[v]])
  land_tab <- landscape_trend_table(land_acc, amplitude = priors$amplitude)
  tsup <- timing_support(priors, inyr)
  if (!is.null(land_tab)) {
    land_tab <- add_timing_support(land_tab, tsup, min_early_years)
    land_tab <- timing_applicability(land_tab)
    # the season-years the trends describe: every table of trends says its period
    land_tab$period_start <- tsup$period[1]
    land_tab$period_end <- tsup$period[2]
    message("Landscape trends ", tsup$period[1], "-", tsup$period[2], " per decade (mean over pixels; SE with the shared ",
            "errors: cluster years, landscape prior, sensor offsets):")
    show <- land_tab[land_tab$metric %in% c("mean", "peak", "amplitude_rel", "spring_shift", "autumn_shift"), ]
    for (i in seq_len(nrow(show))) message(sprintf("  %-5s %-13s %9.4f  SE %.4f (sensor offsets %.4f)  z %5.1f  %d px%s",
      show$var[i], show$metric[i], show$trend[i], show$se[i], show$se_sensor[i], show$z[i], show$n[i],
      if (!is.null(show$note) && !is.na(show$note[i])) paste0("  (", show$note[i], ")") else if (isFALSE(show$reliable[i])) "  (few early years: not reliable)" else ""))
  }
  if (any(tsup$early < min_early_years))
    warning(sprintf(paste0("Only %d spring / %d autumn season-years with determined landscape timing in the first half of ",
                           "the trend period (%s): the timing trends (shifts, half-way and peak days, season length) and the ",
                           "peak and amplitude trends rest on too few early years (sampling replays: wrong sign in 2 of 5 runs ",
                           "with 2-4). The season-mean / integral trends are robust. For timing, fit the period with determined ",
                           "years (year_range = c(%d, %d)) or treat these trends as such."),
                    tsup$early[1], tsup$early[2], paste(tsup$period, collapse = "-"), tsup$first_det, tsup$period[2]),
            call. = FALSE)
  saveRDS(list(t0 = t0, prior_sd = prior_sd, prior_mean = trend$mean0, em = em, cluster_trend = cluster_trend,
               landscape = land_tab, timing_support = tsup, period = tsup$period,
               lambda = lambda, mu = mu, cluster = ctr, vars = vars, year_range = year_range,
               sensors_used = sensors, weak_mode = weak_mode, min_rel_amp = min_rel_amp,
               sensors = sensor_table(cube), rows = if (subset) blocks$row else NULL, priors_file = priors_file,
               created = Sys.time()), out_path(cube, paste0("trends", suffix, ".rds"), result_where(suffix)))
  if (!nzchar(suffix)) {
    write_summary_csv(cube, land_tab, "landscape_trends.csv")
    write_summary_csv(cube, timing_support_table(tsup), "timing_support.csv")
  }
  message("Trends written: ", paste(basename(files), collapse = ", "))
  invisible(files)
}

# Internal: names of the layers of trend_<var>.tif
trend_layer_names <- function() {
  par <- c("spring_shift", "autumn_shift", "amplitude_rel", "level")
  met <- c("mean", "median", "peak", "amplitude", "peak_doy", "up_doy", "down_doy", "season_length",
           "integral", "integral_small")
  c(paste0(par, "_trend"), paste0(par, "_trend_se"), paste0(met, "_trend"), paste0(met, "_trend_se"),
    paste0("typical_", met), "typical_ndvi_rel_amp", "n_obs", "n_years", "first_year", "last_year", "sparse")
}

# Internal: prior widths of the trend coefficients (per decade): fixed defaults (deviations from the
# cluster trends in the old set-up) and the wider start of the EM estimation
trend_sd_default <- function() list(sp = 10, au = 10, amp = 0.25, lev = 0.01)
trend_sd_start <- function() list(sp = 15, au = 15, amp = 0.5, lev = 0.02)

# Internal: bounds of the EM-estimated prior widths (per decade); the level width is capped because
# amplitude and level trade off within the season window when both are loose
trend_sd_bounds <- function() list(lo = c(sp = 1, au = 1, amp = 0.02, lev = 0.001),
                                   hi = c(sp = 30, au = 30, amp = 1, lev = 0.02))

# Internal: priors with each cluster's linear trends (cluster_trends(), per decade) removed from its yearly
# shifts; the level trends are removed in the pixel model (trend$lev_ct), at the observations
detrend_priors <- function(priors, ctr, t0) {
  tt <- (priors$axis$years - t0) / 10
  for (v in names(ctr)) {
    D <- priors$timing[[v]]
    if (is.null(D) || dim(D)[3] != 2) next
    ct <- ctr[[v]]
    for (i in seq_len(dim(D)[1])) {
      D[i, , 1] <- D[i, , 1] - ct[i, "sp"] * tt
      D[i, , 2] <- D[i, , 2] - ct[i, "au"] * tt
    }
    priors$timing[[v]] <- D
  }
  priors
}

# Internal: the landscape's trends (cluster 0 of cluster_trends()) as prior means (or their standard errors)
# of a pixel's trend coefficients (sp, au, amp, lev); the cluster level trend is relative (amp) in the
# amplitude form, additive (lev) otherwise
landscape_mean0 <- function(ct, amp, se = FALSE) {
  nm <- if (se) c("sp_se", "au_se", "amp_se") else c("sp", "au", "amp")
  x <- ct[1, nm]
  c(sp = x[[1]], au = x[[2]], amp = if (amp) x[[3]] else 0, lev = if (amp) 0 else x[[3]])
}

# Internal: rows of a pilot sample (about n pixels, evenly spaced rows away from the edges)
pilot_rows <- function(cube, n) {
  nr <- max(1, min(cube$meta$nrow, round(n / cube$meta$ncol)))
  unique(round(seq(1, cube$meta$nrow, length.out = nr + 2)[-c(1, nr + 2)]))
}

# Internal: columns of the pilot output of trend_block()
pilot_columns <- function() c("b_sp", "b_au", "b_amp", "b_lev", "v_sp", "v_au", "v_amp", "v_lev", "s2", "ok_t", "ok_l")

# Internal: one EM step for the prior of the pixels' trend coefficients. pm: pilot output (posterior means
# b_*, effective posterior variances v_* = sigma^2 x inverse, sigma^2 s2, usable flags ok_t / ok_l). Under
# the model's convention the effective prior variance of a pixel is s2 / prec, so the EM estimate of the
# between-pixel variance tau^2 = mean((b - mean)^2 + v) is turned into a width sd = tau / sqrt(median s2).
# Returns the new width (model units), the effective width tau, the means and the pixel count.
trend_em_update <- function(pm, sd_now, amp, cluster_trend = FALSE, mean0 = c(sp = 0, au = 0, amp = 0, lev = 0)) {
  bd <- trend_sd_bounds()
  nm <- c("sp", "au", "amp", "lev")
  sd <- sd_now
  sd_eff <- stats::setNames(rep(NA_real_, 4), nm)
  mn <- stats::setNames(as.numeric(mean0[nm]), nm)      # kept where too few pixels inform a coefficient
  n <- 0
  s2m <- stats::median(pm[, "s2"], na.rm = TRUE)
  for (j in nm) {
    ok <- pm[, if (j %in% c("sp", "au")) "ok_t" else "ok_l"] > 0 & is.finite(pm[, paste0("b_", j)]) &
      is.finite(pm[, paste0("v_", j)])
    if ((j == "amp" && !amp) || sum(ok) < 50) next
    b <- pm[ok, paste0("b_", j)]
    vv <- pm[ok, paste0("v_", j)]
    # amplitude-form indices: the level trend stays centred on 0 with at most the default width, since a
    # free level mean drifts against the amplitude trend (within the season window the two trade off:
    # synthetic amplitude trends +0.015 / decade too high with a free level mean)
    fix_lev <- amp && j == "lev"
    m <- if (cluster_trend || fix_lev) mean0[[j]] else mean(b)
    tau2 <- mean((b - m)^2 + vv)
    sd_eff[[j]] <- sqrt(tau2)
    hi <- if (fix_lev) trend_sd_default()$lev else bd$hi[[j]]
    sd[[j]] <- min(max(sqrt(tau2 / s2m), bd$lo[[j]]), hi)
    mn[[j]] <- m
    n <- max(n, sum(ok))
  }
  list(sd = sd, sd_eff = sd_eff, mean = mn, n = n)
}

# Internal: per cluster (0 = landscape) the linear trends (per decade) of the yearly cluster shifts (from
# NDVI's timing, weighted by the phase's timing information, determined years only) and of the yearly
# mean level anomaly over the season window (relative amplitude for amplitude-form indices), with
# standard errors from the scatter of the years around the line
cluster_trends <- function(priors, v, t0, sg, inyr = NULL) {
  ncl <- priors$n_clusters + 1
  years <- priors$axis$years
  tt <- (years - t0) / 10
  # residuals of the yearly values around their lines (cluster x year x spring / autumn / level)
  E <- array(NA_real_, c(ncl, length(years), 3))
  D <- priors$timing[[v]]
  tv <- timing_info_var(priors, v)
  info <- priors$info[[tv]]
  det <- priors$determined[[tv]]
  wls <- function(y, w, s2_min = 0) {
    ok <- is.finite(y) & is.finite(w) & w > 0
    if (sum(ok) < 4) return(c(0, NA))
    x <- tt[ok]
    y <- y[ok]
    w <- w[ok] / mean(w[ok])
    xb <- sum(w * x) / sum(w)
    sxx <- sum(w * (x - xb)^2)
    b <- sum(w * (x - xb) * (y - sum(w * y) / sum(w))) / sxx
    e <- y - (sum(w * y) / sum(w)) - b * (x - xb)
    s2 <- max(sum(w * e^2) / (length(y) - 2), s2_min)
    r <- c(b, sqrt(s2 / sxx))
    attr(r, "resid") <- replace(rep(NA_real_, length(ok)), which(ok), e)
    r
  }
  lev <- sapply(years, function(y) rowMeans(prior_at(priors, v, rep(y, length(sg)), sg)))
  if (!is.matrix(lev)) lev <- matrix(lev, ncl)
  out <- matrix(NA_real_, ncl, 6, dimnames = list(NULL, c("sp", "sp_se", "au", "au_se", "amp", "amp_se")))
  # the yearly shifts are shrunk (landscape towards its line, clusters towards the landscape); their spread
  # around the line is therefore too small, and so was the trend's standard error (sampling-replay
  # simulation: landscape spring trend errors 1.6 x their SE). The shrinkage is undone with each
  # season-year's data share lam before the regression (priors$lam; capped at 1 / 0.25)
  lam <- if (!is.null(priors$lam)) priors$lam[[tv]] else NULL
  # the prior of the timing trends, as for the line that undetermined years follow (cluster_priors(timing_sd = ))
  tsd <- if (is.null(priors$settings$trend_sd)) Inf else priors$settings$trend_sd
  # kept observations per cluster and season-year (in the season window), for the level weights of
  # clusters without timing
  Nobs <- NULL
  Nv <- priors$N[[v]]
  if (!is.null(Nv) && ncol(Nv) == length(priors$axis$season_year)) {
    ax <- priors$axis
    inw <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
    Nobs <- vapply(years, function(y) rowSums(Nv[, ax$season_year == y & inw, drop = FALSE]), numeric(ncl))
    if (!is.matrix(Nobs)) Nobs <- matrix(Nobs, ncl)
  }
  raw_land <- NULL
  for (i in seq_len(ncl)) {
    # determined years count equally: their spread around the line (weather) is much larger than their
    # estimation error, so information weights would let the data-rich recent years decide the trend
    for (h in 1:2) {
      w <- if (!is.null(det)) as.numeric(det[i, , h]) else rep(1, length(years))
      if (!is.null(info)) w[!(info[i, , h] > 0)] <- 0
      if (!is.null(inyr)) w[!inyr] <- 0
      y <- D[i, , h]
      if (!is.null(lam) && all(dim(lam)[1:2] == dim(D)[1:2])) {
        lm_h <- pmax(lam[i, , h], 0.25)
        if (i == 1) {
          b <- wls(y, w)[1]
          ok <- w > 0
          a <- if (any(ok)) mean(y[ok] - b * tt[ok]) else 0
          centre <- a + b * tt
          y <- centre + (y - centre) / lm_h
          if (is.null(raw_land)) raw_land <- array(NA_real_, c(length(years), 2))
          raw_land[, h] <- y
        } else if (!is.null(raw_land)) {
          y <- raw_land[, h] + (y - D[1, , h]) / lm_h
        }
      }
      f <- wls(y, w, s2_min = if (is.finite(tsd)) 16 else 0)    # as in timing_line(): at least 4 days
      out[i, (h - 1) * 2 + 1:2] <- f
      if (!is.null(attr(f, "resid"))) E[i, , h] <- attr(f, "resid")
    }
    w <- if (!is.null(info)) as.numeric(rowSums(info[i, , , drop = FALSE][1, , ]) > 0) else rep(1, length(years))
    if (!any(w > 0) && !is.null(Nobs)) {
      # a cluster without timing (flexible mode: its shifts are fixed at 0, so it has no timing information)
      # still has level information in every season-year with observations; without this its level trend
      # was 0 with no error, and the trends of all-flexible sites were near 0 with tiny SEs
      w <- as.numeric(Nobs[i, ] > 0)
    }
    if (!is.null(inyr)) w[!inyr] <- 0
    f <- wls(lev[i, ], w)
    out[i, 5:6] <- f
    if (!is.null(attr(f, "resid"))) E[i, , 3] <- attr(f, "resid")
  }
  # good and bad years come in runs (at Kilpisjarvi the lag-1 autocorrelation of the yearly NDVI levels is
  # about 0.3, that of the shifts 0): the scatter of the years then understates the error of a trend
  ac <- vapply(1:3, function(h) pooled_ac1(matrix(E[, , h], ncl)), numeric(1))
  for (h in 1:3) out[, 2 * h] <- out[, 2 * h] * ac_inflation(ac[h])
  if (is.finite(tsd)) {
    # where few years fix a timing trend, it and its error stay within what the prior allows; too few years:
    # no trend, known to +-trend_sd only. Clusters without timing (flexible mode) have neither
    gen <- if (is.null(priors$general)) rep(FALSE, ncl - 1) else priors$general
    timed <- c(!all(gen) || !length(gen), !gen)
    for (h in 1:2) {
      share <- trend_prior_share(out[, 2 * h], tsd)
      share[is.na(share)] <- 0
      out[, 2 * h - 1] <- ifelse(share > 0, out[, 2 * h - 1] * share, 0)
      out[, 2 * h] <- ifelse(share > 0, out[, 2 * h] * sqrt(share), tsd)
      out[!timed, 2 * h - 1:0] <- 0
    }
  }
  out[is.na(out)] <- 0
  attr(out, "ac1") <- stats::setNames(ac, c("spring", "autumn", "level"))
  out
}

# Internal: lag-1 autocorrelation of yearly residuals around fitted lines, pooled over the series (rows of e;
# columns = consecutive years, NA = left out), with the small-sample bias of such residuals undone (Kendall
# 1954: -(2 + 4 rho) / n for a fitted mean and slope); 0 when negative or when there are too few pairs.
# Simulated with 36 years and rho 0.35: a trend's 95 % interval covers 81 % without and 93 % with it.
pooled_ac1 <- function(e, max_rho = 0.7) {
  e <- as.matrix(e)
  ny <- ncol(e)
  if (ny < 3) return(0)
  a <- e[, -1, drop = FALSE]
  b <- e[, -ny, drop = FALSE]
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 8) return(0)
  v <- mean(e[is.finite(e)]^2)
  if (!(v > 0)) return(0)
  r <- mean((a * b)[ok]) / v
  n <- rowSums(is.finite(e))
  min(max(r + (2 + 4 * r) / mean(n[n > 0]), 0), max_rho)
}

# Internal: factor by which the standard error of a linear trend grows with the lag-1 autocorrelation of its
# yearly residuals
ac_inflation <- function(rho) sqrt((1 + rho) / (1 - rho))

# Internal: sensitivity of the cluster level trends (per decade) to an error in each sensor's offset, and
# the offsets' uncertainty (sensor_offsets()). Per cluster, the equal-weight regression on time (as in
# cluster_trends()) of each sensor's share of the season-year's kept in-window observations. Returns, per
# variable, list(h = cluster x sensor matrix, sd = offset standard deviations incl. the sun term at the
# sensor's mean sun), or NULL for single-sensor cubes.
sensor_trend_sensitivity <- function(cube, priors, vars, t0, inyr = NULL, sensors = NULL) {
  so <- sensor_table(cube)
  if (is.null(so) || is.null(so$coef$offset_sd)) return(NULL)
  ax <- priors$axis
  sc <- cube$scenes
  sens <- sensor_class(sc)
  f <- file.path(cube$dir, "screen_scenes.csv")
  nk <- if (file.exists(f)) utils::read.csv(f)$n_kept else sc$valid_fraction * (1 - sc$cloud_fraction)
  nk[!is.finite(nk)] <- 0
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  nk[!inwin] <- 0
  if (!is.null(sensors)) nk[!sens %in% sensors] <- 0
  years <- ax$years
  tt <- (years - t0) / 10
  il <- illum_covariates(cube, 1, 1, seq_len(nrow(sc)))
  ncl <- priors$n_clusters + 1
  out <- list()
  for (v in vars) {
    cc <- so$coef[so$coef$var == v, , drop = FALSE]
    if (!nrow(cc)) next
    tot_y <- vapply(years, function(y) sum(nk[ax$season_year == y]), numeric(1))
    share <- sapply(cc$sensor, function(s) vapply(years, function(y) sum(nk[ax$season_year == y & sens == s]), numeric(1)) / pmax(tot_y, 1))
    share <- matrix(share, length(years))
    tv <- timing_info_var(priors, v)
    info <- priors$info[[tv]]
    h <- matrix(0, ncl, nrow(cc))
    for (i in seq_len(ncl)) {
      w <- if (!is.null(info)) as.numeric(rowSums(info[i, , , drop = FALSE][1, , ]) > 0) else rep(1, length(years))
      if (!any(w > 0)) w <- rep(1, length(years))      # a cluster without timing (flexible): every observed year
      w[tot_y == 0] <- 0
      if (!is.null(inyr)) w[!inyr] <- 0
      if (sum(w > 0) < 4) next
      xb <- sum(w * tt) / sum(w)
      h[i, ] <- colSums(w * (tt - xb) * share) / sum(w * (tt - xb)^2)
    }
    sh <- shape_covariates(so, il, seq_len(nrow(sc)))
    sd <- vapply(seq_len(nrow(cc)), function(i) {
      j <- sens == cc$sensor[i] & nk > 0
      m1 <- if (any(j)) stats::weighted.mean(sh$x1[j], nk[j]) else 0
      m2 <- if (any(j)) stats::weighted.mean(sh$x2[j], nk[j]) else 0
      sqrt(cc$offset_sd[i]^2 + (m1 * cc$shape1_sd[i])^2 + (m2 * cc$shape2_sd[i])^2)
    }, numeric(1))
    out[[v]] <- c(independent_offset_errors(h, sd, cc), list(sensors = cc$sensor))
  }
  out
}

# Internal: the offset errors of sensor_trend_sensitivity() as independent parts. The offsets of a chain of sensors
# share errors: a child's offset is its parent's plus a difference of its own, so that h_parent e_parent + h_child
# (e_parent + e_child) = (h_parent + h_child) e_parent + h_child e_child. The chain is early TM - TM (its offset
# plus the period prior) - ETM+ - OLI: Landsat 5 never flew with OLI, so its offset to OLI is that of ETM+ plus the
# difference TM - ETM+ (pairs, shared years and the global prior alike). TM and ETM+ both leave the record as OLI
# takes over, so their errors mostly add up; drawn independently they gave landscape errors up to 9 % too small at
# four test sites. h: cluster x sensor; sd: per sensor; cc: the sensors' rows of the coefficient table.
independent_offset_errors <- function(h, sd, cc) {
  if (!is.null(cc$offset_parent)) for (i in which(!is.na(cc$offset_parent))) {
    ip <- match(cc$offset_parent[i], cc$sensor)
    if (is.na(ip)) next
    h[, ip] <- h[, ip] + h[, i]
    sd[i] <- if (is.finite(cc$offset_extra_sd[i])) cc$offset_extra_sd[i] else 0
  }
  i5 <- match("TM", cc$sensor); i7 <- match("ETM", cc$sensor)
  if (!is.na(i5) && !is.na(i7) && is.finite(sd[i5]) && is.finite(sd[i7])) {
    h[, i7] <- h[, i7] + h[, i5]
    sd[i5] <- sqrt(max(sd[i5]^2 - sd[i7]^2, 0))
  }
  list(h = h, sd = sd)
}

# Internal: the variable whose timing information (priors$info, priors$determined) describes variable v:
# v itself where its information was computed, else the timing variable (NDVI), whose shifts all
# indices share; the non-timing indices carry all-zero information
timing_info_var <- function(priors, v) {
  inf <- priors$info[[v]]
  if (!is.null(inf) && any(inf > 0, na.rm = TRUE)) v else priors$settings$timing_vars[1]
}

# Internal: trend models of one block (see fit_trends())
trend_block <- function(cube, row, nrows, vars, ss, priors, settings, pen, trend, sg, ctr, t0) {
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  d <- pm_block_data(cube, row, nrows, vars, ss, settings$uncertain_weight, settings$screen_args)
  if (!is.null(settings$year_range) && length(d$cols)) {
    # only the season-years of the trend period take part
    out_yr <- axis$season_year[d$cols] < settings$year_range[1] | axis$season_year[d$cols] > settings$year_range[2]
    d$w[, out_yr] <- 0
    for (v in names(d$z)) d$z[[v]][, out_yr] <- 0
  }
  if (!is.null(settings$keep_sensor) && length(d$cols)) {
    # within-era trends: only the observations of the chosen sensors
    out_s <- !settings$keep_sensor[d$cols]
    d$w[, out_s] <- 0
    for (v in names(d$z)) d$z[[v]][, out_s] <- 0
  }
  if (isTRUE(settings$weak_mode) && !is.null(settings$min_rel_amp) && settings$min_rel_amp > 0) {
    # weakly or irregularly seasonal pixels: fitted without timing (see general_pixels())
    rel0 <- ndvi_rel_amp(d$bv, ss, priors$axis, seq(priors$axis$window[1], priors$axis$window[2], by = 1))
    d$weak <- !is.na(rel0) & rel0 < settings$min_rel_amp
  }
  if (isTRUE(settings$year_weight) && length(d$cols)) {
    # equal weight per season-year: a pixel's observations in a year are weighted by (its mean number of
    # kept observations per observed year) / (that year's number), bounded by year_weight_cap, so that the
    # trend describes the years, not the data-rich recent era
    sy0 <- axis$season_year[d$cols]
    pos <- d$w > 0
    ny_obs <- sapply(axis$years, function(y) rowSums(pos[, sy0 == y, drop = FALSE]))
    if (!is.matrix(ny_obs)) ny_obs <- matrix(ny_obs, d$npix)
    mean_n <- rowSums(ny_obs) / pmax(rowSums(ny_obs > 0), 1)
    cap <- if (is.null(settings$year_weight_cap)) 4 else settings$year_weight_cap
    for (yi in seq_along(axis$years)) {
      j <- which(sy0 == axis$years[yi])
      if (!length(j)) next
      f <- pmin(pmax(mean_n / pmax(ny_obs[, yi], 1), 1 / cap), cap)
      d$w[, j] <- d$w[, j] * f
    }
  }
  npix <- d$npix
  nl <- length(trend_layer_names())
  out <- lapply(stats::setNames(vars, vars), function(v) matrix(NA_real_, npix, nl))
  if (!length(d$cols)) {
    # rows without any usable observation (water, no data): no trends, and no pixels for the pilot fits
    if (isTRUE(settings$pilot)) return(lapply(out, function(x) matrix(NA_real_, 0, length(pilot_columns()),
                                                                      dimnames = list(NULL, pilot_columns()))))
    return(out)
  }
  cols <- d$cols
  sy <- axis$season_year[cols]
  jy <- lapply(years, function(y) which(sy == y))
  Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
  fit <- pm_fit_timing(d, priors, axis, ss, cube$scenes$doy, Xy, jy, pen, settings$rho, typ = priors$settings$typ,
                       rho_tau = settings$rho_tau, own_sd = settings$own_sd, robust = TRUE, width = settings$width,
                       trend = trend)
  # support: kept observations in the season window
  inwin <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
  wk <- d$w > 0 & matrix(inwin, npix, length(cols), byrow = TRUE)
  n_obs <- rowSums(wk)
  yr_obs <- vapply(seq_len(ny), function(y) rowSums(wk[, jy[[y]], drop = FALSE]) > 0, logical(npix))
  if (!is.matrix(yr_obs)) yr_obs <- matrix(yr_obs, npix)
  n_years <- rowSums(yr_obs)
  first <- ifelse(n_years > 0, years[max.col(yr_obs, ties.method = "first")], NA)
  last <- ifelse(n_years > 0, years[ny + 1 - max.col(yr_obs[, ny:1, drop = FALSE], ties.method = "first")], NA)
  hs_g <- spring_weight(pixel_peak(season_coef(d$bv, ss), axis), sg, settings$width)
  Dg <- matrix(season_doy(sg, axis$start_doy), npix, length(sg), byrow = TRUE)
  cl1 <- d$cl + 1
  rel <- ndvi_rel_amp(d$bv, ss, axis, sg)
  sparse <- sparse_pixels(d$bv, ss, axis, sg, settings$sparse_peak, settings$sparse_amp)
  if (isTRUE(settings$pilot)) {
    # pilot fits for the prior widths: posterior means and effective variances of the trend coefficients
    gpx <- general_pixels(priors, d$cl, d$weak)
    return(lapply(stats::setNames(vars, vars), function(v) {
      p <- fit$par[[v]]
      s2 <- if (is.null(p$s2)) rep(1, npix) else p$s2
      dv <- t(apply(p$Ainv, 1, diag))
      if (!is.matrix(dv) || ncol(dv) != 4) dv <- matrix(dv, npix, 4)
      # pixels without timing (flexible or weakly seasonal) have an additive level, not an amplitude: their
      # coefficients mean something else and stay out of the widths (which keep their start values when
      # every pixel is such)
      ok <- n_obs >= 3 & !d$static & !gpx
      cbind(b_sp = p$beta[, "sp"], b_au = p$beta[, "au"], b_amp = p$beta[, "amp"], b_lev = p$beta[, "lev"],
            v_sp = dv[, 1] * s2, v_au = dv[, 2] * s2, v_amp = dv[, 3] * s2, v_lev = dv[, 4] * s2, s2 = s2,
            ok_t = ok & !is.na(rel) & rel >= settings$min_rel_amp, ok_l = ok)
    }))
  }
  tmask <- timing_mask_block(cube, row, nrows)
  for (v in vars) {
    p <- fit$par[[v]]
    amp <- v %in% priors$amplitude
    ct <- ctr[[v]][cl1, , drop = FALSE]
    old_ct <- isTRUE(settings$cluster_trend)
    tot <- if (old_ct) {
      cbind(sp = p$tau * ct[, "sp"] + p$beta[, "sp"], au = p$tau * ct[, "au"] + p$beta[, "au"],
            amp = (if (amp) p$b * ct[, "amp"] else 0) + p$beta[, "amp"],
            lev = p$beta[, "lev"] + (if (amp) 0 else p$b * ct[, "amp"]))
    } else {
      # detrended priors: the pixel's coefficients are its total trends
      p$beta[, c("sp", "au", "amp", "lev"), drop = FALSE]
    }
    # posterior draws of the totals: pixel deviations (sigma^2 x inverse of the penalised system) and
    # cluster trends
    nd <- max(2, settings$n_draws)
    s2 <- if (is.null(p$s2)) rep(1, npix) else p$s2
    sc <- d$scale[, v]
    draws <- array(NA_real_, c(npix, 4, nd))
    for (i in seq_len(npix)) {
      S <- p$Ainv[i, , ] * s2[i]
      if (anyNA(S)) next
      S <- (S + t(S)) / 2 + diag(1e-12, 4)
      ch <- tryCatch(chol(S), error = function(e) NULL)
      if (is.null(ch)) next
      draws[i, , ] <- t(matrix(stats::rnorm(4 * nd), nd, 4) %*% ch)
    }
    # cluster-trend draws independent per pixel: the standard errors are per pixel, and draws shared by the
    # pixels of a block would give every block slightly different standard errors (block-shaped patches in
    # significance maps)
    zc <- array(stats::rnorm(npix * 3 * nd), c(npix, 3, nd))
    zc2 <- array(stats::rnorm(npix * 3 * nd), c(npix, 3, nd))
    fl <- curve_floor(p$typ)
    # sensor-offset uncertainty: an offset error delta_s moves the cluster's yearly levels by delta_s x the
    # sensor's share of the year's observations, and so the level trend by delta_s x h (regression of the
    # shares on time); in the amplitude form relative to the pixel's mean seasonal amplitude
    su <- settings$sens_unc[[v]]
    sens_lev <- matrix(0, npix, nd)
    if (!is.null(su)) {
      hs_px <- su$h[cl1, , drop = FALSE]
      for (s in seq_len(ncol(hs_px))) sens_lev <- sens_lev + hs_px[, s] * su$sd[s] * matrix(stats::rnorm(npix * nd), npix, nd)
      if (amp) {
        ubar <- rowMeans(cyclic_eval(p$typ, Dg, deriv = FALSE)$val - fl)
        sens_lev <- sens_lev / pmax(ubar, 0.02)
      }
    }
    # detrended priors: the uncertainty of the prior mean (the landscape trend) reaches a pixel in
    # proportion to the prior's share of its posterior (effective posterior / prior variance = Ainv x prec)
    if (!old_ct) {
      tp <- if (is.list(trend$prec)) trend$prec[[v]] else trend$prec
      kf <- t(apply(p$Ainv, 1, diag))
      if (!is.matrix(kf) || ncol(kf) != 4) kf <- matrix(kf, npix, 4)
      kf <- pmin(pmax(sweep(kf, 2, unlist(tp[c("sp", "au", "amp", "lev")]), `*`), 0), 1)
      kf[is.na(kf)] <- 1
      m0se <- trend$mean0_se[[v]]
    }
    tot_draw <- function(j) {
      dz <- draws[, , j]
      if (!old_ct) {
        # the pixel follows its cluster's detrended year anomalies (tau x D', b x A'), so an error in the
        # removed cluster trend reaches its trend in full (scaled by tau / b), plus the prior-mean part
        zm <- zc2[, , j]
        return(cbind(sp = tot[, "sp"] + dz[, 1] + p$tau * ct[, "sp_se"] * zc[, 1, j] + kf[, 1] * m0se[["sp"]] * zm[, 1],
                     au = tot[, "au"] + dz[, 2] + p$tau * ct[, "au_se"] * zc[, 2, j] + kf[, 2] * m0se[["au"]] * zm[, 2],
                     amp = tot[, "amp"] + dz[, 3] + (if (amp) p$b * ct[, "amp_se"] * zc[, 3, j] + kf[, 3] * m0se[["amp"]] * zm[, 3] + sens_lev[, j] else 0),
                     lev = tot[, "lev"] + dz[, 4] + (if (amp) 0 else p$b * ct[, "amp_se"] * zc[, 3, j] + kf[, 4] * m0se[["lev"]] * zm[, 3] + sens_lev[, j])))
      }
      cbind(sp = tot[, "sp"] + dz[, 1] + p$tau * ct[, "sp_se"] * zc[, 1, j],
            au = tot[, "au"] + dz[, 2] + p$tau * ct[, "au_se"] * zc[, 2, j],
            amp = tot[, "amp"] + dz[, 3] + (if (amp) p$b * ct[, "amp_se"] * zc[, 3, j] + sens_lev[, j] else 0),
            lev = tot[, "lev"] + dz[, 4] + (if (amp) 0 else p$b * ct[, "amp_se"] * zc[, 3, j] + sens_lev[, j]))
    }
    m0 <- trend_curve_metrics(p$typ, fl, tot * 0, hs_g, Dg, sg, axis$start_doy, 0, amp)
    base_typ <- row_min(cyclic_eval(p$typ, Dg, deriv = FALSE)$val)
    tr <- trend_metric_slopes(p$typ, fl, tot, hs_g, Dg, sg, axis$start_doy, amp, base_typ)
    tab_typ <- curve_table(p$typ)
    trd <- sapply(seq_len(nd), function(j) {
      td <- tot_draw(j)
      td[is.na(td)] <- tot[is.na(td)]
      trend_metric_slopes(p$typ, fl, td, hs_g, Dg, sg, axis$start_doy, amp, base_typ, tab_typ)
    }, simplify = "array")
    tr_se <- sd3(trd)
    par_draw <- sapply(seq_len(nd), function(j) tot_draw(j), simplify = "array")
    par_se <- sd3(par_draw)
    out[[v]] <- cbind(tot, par_se, tr, tr_se, m0, rel, n_obs, n_years, first, last, sparse = as.numeric(sparse))
    bad <- n_obs < 3 | d$static
    out[[v]][bad, seq_len(ncol(out[[v]]) - 5)] <- NA
    ln <- trend_layer_names()
    if (ncol(out[[v]]) != length(ln)) stop("internal: trend columns ", ncol(out[[v]]), " vs layer names ", length(ln))
    # sparse or no vegetation (boulder fields, rock, bare soil): no trends by default; their seasonal
    # signal is a few hundredths of NDVI, comparable with surface, illumination and correction effects
    if (identical(settings$sparse_action, "mask") && any(sparse)) {
      keep <- c(grep("^typical_", ln, value = TRUE), "n_obs", "n_years", "first_year", "last_year", "sparse")
      out[[v]][sparse, !ln %in% keep] <- NA
    }
    # very short seasons (late snowbeds): few observations inside the season, timing trends not reliable
    if (!is.null(settings$min_season) && settings$min_season > 0) {
      tsl <- out[[v]][, match("typical_season_length", ln)]
      short <- !is.na(tsl) & tsl < settings$min_season
      tc <- c(paste0(c("spring_shift", "autumn_shift"), "_trend"), paste0(c("spring_shift", "autumn_shift"), "_trend_se"),
              paste0(c("peak_doy", "up_doy", "down_doy", "season_length"), "_trend"),
              paste0(c("peak_doy", "up_doy", "down_doy", "season_length"), "_trend_se"))
      out[[v]][short, match(tc, ln)] <- NA
    }
    # weakly seasonal pixels (tropical mountains without a dry or cold season, evergreen canopies): their
    # half-way dates jump between seasons and wrap around the season-year, so no timing trends
    if (!is.null(settings$min_rel_amp) && settings$min_rel_amp > 0) {
      low <- !is.na(rel) & rel < settings$min_rel_amp
      tcols <- c(paste0(c("spring_shift", "autumn_shift"), "_trend"), paste0(c("spring_shift", "autumn_shift"), "_trend_se"),
                 paste0(c("peak_doy", "up_doy", "down_doy", "season_length"), "_trend"),
                 paste0(c("peak_doy", "up_doy", "down_doy", "season_length"), "_trend_se"),
                 paste0("typical_", c("peak_doy", "up_doy", "down_doy", "season_length")))
      out[[v]][low, match(tcols, trend_layer_names())] <- NA
    }
    # timing that fit_pixels() left out (no season to time: too weak against the noise, or not repeating
    # between years, fit_pixels(max_timing_sd)): no timing trends either
    if (!is.null(tmask)) {
      tl <- trend_layer_names()
      grp <- list(up = c("spring_shift", "up_doy", "season_length"), down = c("autumn_shift", "down_doy", "season_length"),
                  peak = "peak_doy")
      for (g in names(grp)) {
        bad <- tmask[, g]
        if (!any(bad)) next
        cc <- match(c(paste0(grp[[g]], "_trend"), paste0(grp[[g]], "_trend_se"),
                      paste0("typical_", setdiff(grp[[g]], c("spring_shift", "autumn_shift")))), tl)
        out[[v]][bad, cc[!is.na(cc)]] <- NA
      }
    }
    # landscape-level sums: per draw the pixels' trends with the shared error components common to all
    # pixels (settings$land), so that their mean over the site has the right uncertainty; a second set with
    # the sensor-offset errors alone gives the harmonisation's share
    L <- settings$land[[v]]
    if (!is.null(L)) {
      ln <- trend_layer_names()
      cols <- match(paste0(c("spring_shift", "autumn_shift", "amplitude_rel", "level", "mean", "median", "peak",
                             "amplitude", "peak_doy", "up_doy", "down_doy", "season_length", "integral",
                             "integral_small"), "_trend"), ln)
      est <- out[[v]][, cols, drop = FALSE]
      wm <- read_water_mask(cube, row, nrows)
      if (!is.null(wm)) est[wm, ] <- NA
      ok <- is.finite(est)
      ndl <- min(nd, ncol(L$zc))
      ub <- if (amp) pmax(rowMeans(cyclic_eval(p$typ, Dg, deriv = FALSE)$val - fl), 0.02) else NULL
      sens_l <- function(j) {
        s <- numeric(npix)
        if (!is.null(su)) {
          hp <- su$h[cl1, , drop = FALSE]
          for (si in seq_len(ncol(hp))) s <- s + hp[, si] * su$sd[si] * L$zs[si, j]
          if (amp) s <- s / ub
        }
        s
      }
      land_draw <- function(j, sensor_only = FALSE) {
        sl <- sens_l(j)
        if (sensor_only) {
          td <- tot
          if (amp) td[, "amp"] <- td[, "amp"] + sl else td[, "lev"] <- td[, "lev"] + sl
          return(td)
        }
        dz <- draws[, , j]
        zc <- L$zc[, j]
        zm <- L$zm[, j]
        cs <- p$tau * ct[, "sp_se"] * zc[1]
        ca <- p$tau * ct[, "au_se"] * zc[2]
        cm <- p$b * ct[, "amp_se"] * zc[3]
        if (!old_ct) {
          cs <- cs + kf[, 1] * m0se[["sp"]] * zm[1]
          ca <- ca + kf[, 2] * m0se[["au"]] * zm[2]
          cm <- cm + (if (amp) kf[, 3] * m0se[["amp"]] else kf[, 4] * m0se[["lev"]]) * zm[3]
        }
        td <- cbind(sp = tot[, "sp"] + dz[, 1] + cs, au = tot[, "au"] + dz[, 2] + ca,
                    amp = tot[, "amp"] + dz[, 3] + (if (amp) cm + sl else 0),
                    lev = tot[, "lev"] + dz[, 4] + (if (amp) 0 else cm + sl))
        td[is.na(td)] <- tot[is.na(td)]
        td
      }
      one_set <- function(sensor_only) {
        vapply(seq_len(ndl), function(j) {
          td <- land_draw(j, sensor_only)
          m <- cbind(td, trend_metric_slopes(p$typ, fl, td, hs_g, Dg, sg, axis$start_doy, amp, base_typ, tab_typ))
          m[!ok] <- 0
          colSums(m)
        }, numeric(length(cols)))
      }
      e0 <- est
      e0[!ok] <- 0
      attr(out[[v]], "land") <- list(est = colSums(e0), n = colSums(ok), full = one_set(FALSE),
                                     sensor = if (is.null(su)) matrix(0, length(cols), ndl) else one_set(TRUE))
    }
  }
  out
}

# Internal: season-years with determined landscape timing (cluster_priors()) in the first and second half of the
# trend period, per phase (spring, autumn), and the first determined year of both phases
timing_support <- function(priors, inyr = NULL) {
  yrs <- priors$axis$years
  tv <- timing_info_var(priors, if ("ndvi" %in% priors$vars) "ndvi" else priors$vars[1])
  det <- priors$determined[[tv]]
  if (is.null(inyr)) inyr <- rep(TRUE, length(yrs))
  per <- range(yrs[inyr])
  mid <- mean(per)
  if (is.null(det)) return(list(early = c(spring = NA, autumn = NA), late = c(spring = NA, autumn = NA), period = per,
                                first_det = per[1]))
  e <- vapply(1:2, function(h) sum(det[1, inyr & yrs <= mid, h]), numeric(1))
  l <- vapply(1:2, function(h) sum(det[1, inyr & yrs > mid, h]), numeric(1))
  # the earliest year from which on at least 75 % of the season-years have a determined spring
  ys <- yrs[inyr]
  ds <- det[1, inyr, 1]
  share <- vapply(seq_along(ys), function(i) mean(ds[i:length(ys)]), numeric(1))
  ok <- which(share >= 0.75)
  list(early = stats::setNames(e, c("spring", "autumn")), late = stats::setNames(l, c("spring", "autumn")),
       period = per, first_det = if (length(ok)) ys[min(ok)] else per[1])
}

# Internal: timing_support() as a table (summary/timing_support.csv)
timing_support_table <- function(tsup) {
  data.frame(phase = c("spring", "autumn"), period_start = tsup$period[1], period_end = tsup$period[2],
             determined_first_half = unname(tsup$early[c("spring", "autumn")]),
             determined_second_half = unname(tsup$late[c("spring", "autumn")]),
             first_mostly_determined_year = tsup$first_det)
}

# Internal: determined early years behind each landscape metric (sampling replays on the Svalbard calendar,
# 2-4 determined springs before the period's middle: landscape spring trend of the wrong sign in 2 of 5 runs,
# with z 4-8, and the peak trend with it; the season mean stayed within its SE)
add_timing_support <- function(tab, tsup, min_early) {
  sp <- tsup$early[["spring"]]
  au <- tsup$early[["autumn"]]
  tab$early_years <- NA_real_
  tab$early_years[tab$metric %in% c("spring_shift", "up_doy")] <- sp
  tab$early_years[tab$metric %in% c("autumn_shift", "down_doy")] <- au
  tab$early_years[tab$metric %in% c("peak_doy", "season_length", "peak", "amplitude", "amplitude_rel")] <- min(sp, au)
  tab$reliable <- is.na(tab$early_years) | tab$early_years >= min_early
  tab
}

# Internal: landscape trends from the summed draws of all blocks (fit_trends(landscape = TRUE))
# For amplitude-form indices (`amplitude`) the level coefficient is a nuisance held near 0 by a narrow prior;
# its trend reaches the site through mean, median and integral, so its own row (which carries none of the
# shared errors and would show a spuriously large z) is left out.
landscape_trend_table <- function(acc, amplitude = character(0)) {
  if (!length(acc)) return(NULL)
  met <- c("spring_shift", "autumn_shift", "amplitude_rel", "level", "mean", "median", "peak", "amplitude",
           "peak_doy", "up_doy", "down_doy", "season_length", "integral", "integral_small")
  out <- lapply(names(acc), function(v) {
    a <- acc[[v]]
    n <- a$n
    est <- a$est / pmax(n, 1)
    full <- sweep(a$full, 1, pmax(n, 1), "/")
    sens <- sweep(a$sensor, 1, pmax(n, 1), "/")
    se <- apply(full, 1, stats::sd)
    se_s <- apply(sens, 1, stats::sd)
    d <- data.frame(var = v, metric = met, trend = est, se = se, se_sensor = se_s, z = est / se, n = n)
    d[n > 0 & !(v %in% amplitude & met == "level"), , drop = FALSE]
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# Internal: metrics of the trend curves at time t (decades from the reference year): the typical curve
# shifted by the timing trends, its seasonal amplitude scaled by the amplitude trend, plus the level trend
trend_curve_metrics <- function(typ, fl, tot, hs_g, Dg, sg, start_doy, t, amp, base = NULL, tab = NULL) {
  sh <- (tot[, "sp"] * hs_g + tot[, "au"] * (1 - hs_g)) * t
  # tab: the typical curves tabulated per day (curve_table()), used for the posterior draws (linear
  # interpolation between days, as in fit_pixels()); the estimates themselves use the spline
  val <- if (is.null(tab)) cyclic_eval(typ, Dg - sh, deriv = FALSE)$val else table_eval(tab, Dg - sh)
  cv <- if (amp) val + (tot[, "amp"] * (val - fl) + tot[, "lev"]) * t else val + tot[, "lev"] * t
  cm <- curve_metrics(cv, sg, start_doy)
  med <- row_median(cv)
  amp_m <- cm[, "peak"] - row_min(cv)
  # area under the curve over the season window (index x days; the "large integral" of TIMESAT) and above
  # the typical curve's minimum in the window (the "small integral": the seasonal part only, against a
  # base that is the same for every year, so a lift of the whole season counts as well)
  stp <- if (length(sg) > 1) sg[2] - sg[1] else 1
  if (is.null(base)) base <- row_min(cyclic_eval(typ, Dg, deriv = FALSE)$val)
  cbind(cm[, "mean", drop = FALSE], median = med, cm[, "peak", drop = FALSE], amplitude = amp_m,
        cm[, c("peak_doy", "up_doy", "down_doy"), drop = FALSE], season_length = cm[, "down_doy"] - cm[, "up_doy"],
        integral = rs_(cv) * stp, integral_small = rs_(pmax(cv - base, 0)) * stp)
}

# Internal: trends per decade of the curve metrics: difference of the trend curves half a decade either
# side of the reference year
trend_metric_slopes <- function(typ, fl, tot, hs_g, Dg, sg, start_doy, amp, base = NULL, tab = NULL) {
  if (is.null(base)) base <- row_min(cyclic_eval(typ, Dg, deriv = FALSE)$val)
  a <- trend_curve_metrics(typ, fl, tot, hs_g, Dg, sg, start_doy, 0.5, amp, base, tab)
  b <- trend_curve_metrics(typ, fl, tot, hs_g, Dg, sg, start_doy, -0.5, amp, base, tab)
  a - b
}

#' Within-era trends: one trend per sensor generation
#'
#' Runs [fit_trends()] once per sensor era with only that era's observations (default TM, ETM+ incl. the
#' drifted late Landsat 7, and OLI), each over the season-years in which the sensor observed. The sensor
#' offsets cancel within an era, so the era trends do not depend on them; the comparison of the eras with
#' the full-period trend is a diagnostic of the correction, and in data-rich eras (OLI) a description of the
#' recent trend. Outputs trend_<var>_era_<name>.tif and trends_era_<name>.rds (results/sensitivity/), and the
#' main maps of the key metrics per era, results/trend_<var>_eras.tif, with summary/era_trends.csv
#' ([era_trend_maps()]). Each era is a full fit_trends() run: about as long as the main trend run per era.
#'
#' @param cube A ruska cube after [cluster_priors()] (and, for Landsat, [sensor_offsets()]).
#' @param eras Named list of sensor classes per era.
#' @param min_years Eras with fewer observed season-years within the trend period ([trend_period()]) are
#'   skipped (default 8).
#' @param maps,map_vars,map_metrics Write the main era maps and table ([era_trend_maps()]).
#' @param period Arguments passed to [trend_period()].
#' @param ... Passed to [fit_trends()] (e.g. pixels, workers, vars).
#' @return Invisibly, the trend files per era.
#' @examples
#' \dontrun{
#' fit_era_trends(cube)                     # after cluster_priors()
#' }
#' @export
fit_era_trends <- function(cube, eras = list(TM = c("TM0", "TM"), ETM = c("ETM", "ETMd"), OLI = c("OLI", "OLIe")),
                           min_years = 8, maps = TRUE, map_vars = "ndvi", map_metrics = c("mean", "integral", "peak"),
                           period = list(), ...) {
  cube <- open_cube(cube)
  pr <- readRDS(file.path(cube$dir, "priors.rds"))
  ax <- pr$axis
  cls <- sensor_class(cube$scenes)
  inw <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  # only the season-years of the trend period that are observed count (trend_period())
  tp <- do.call(trend_period, c(list(cube), period))
  if (!tp$ok) {
    message("No era trends (", tp$reason, ")")
    return(invisible(list()))
  }
  obs <- tp$years$season_year[tp$years$in_period & tp$years$observed]
  out <- list()
  for (nm in names(eras)) {
    yrs <- intersect(unique(ax$season_year[cls %in% eras[[nm]] & inw]), obs)
    if (length(yrs) < min_years) {
      message("Era ", nm, ": ", length(yrs), " observed season-years in the trend period, skipped")
      next
    }
    message("Era ", nm, ": ", min(yrs), "-", max(yrs), " (", length(yrs), " observed season-years)")
    out[[nm]] <- fit_trends(cube, sensors = eras[[nm]], year_range = range(yrs), suffix = paste0("_era_", nm), ...)
  }
  if (maps && length(out)) era_trend_maps(cube, eras = names(out), vars = map_vars, metrics = map_metrics)
  invisible(out)
}

#' Sensor-era trend maps of the key metrics
#'
#' Collects the within-era trends of [fit_era_trends()] (one fit per sensor generation, from that sensor's
#' observations only, so free of the sensor harmonisation) into one main map per index,
#' `results/trend_<var>_eras.tif`, beside the full-period `trend_<var>.tif`. Layers per era (TM, ETM, OLI):
#' `<era>_<metric>_trend` and `<era>_<metric>_trend_se` (per decade; default metrics season-mean, integral
#' and peak), and `<era>_first_year` / `<era>_last_year` (the season-years with the pixel's observations in
#' that era), so the map itself says which period each trend describes. The landscape trends per era, with
#' their periods, go to `summary/era_trends.csv`. A short era (ETM+ about 1999-2013 at high latitudes, few TM
#' years at some sites) gives wide SEs: read the trend with its SE and period.
#' @param cube A cube after [fit_era_trends()].
#' @param eras Era names (as in fit_era_trends()).
#' @param vars Indices.
#' @param metrics Metrics (layers `<metric>_trend` of the trend files).
#' @return Invisibly, the landscape table.
#' @examples
#' \dontrun{
#' fit_era_trends(cube)                     # writes the maps too
#' era_trend_maps(cube, metrics = c("mean", "integral", "peak", "amplitude_rel"))
#' }
#' @export
era_trend_maps <- function(cube, eras = c("TM", "ETM", "OLI"), vars = "ndvi",
                           metrics = c("mean", "integral", "peak")) {
  cube <- open_cube(cube)
  land <- list()
  for (v in vars) {
    L <- list()
    for (e in eras) {
      f <- ruska_file(cube, paste0("trend_", v, "_era_", e, ".tif"))
      if (!file.exists(f)) next
      r <- terra::rast(f)
      for (m in metrics) for (k in paste0(m, c("_trend", "_trend_se"))) if (k %in% names(r)) {
        x <- r[[k]]; names(x) <- paste0(e, "_", k); L[[length(L) + 1]] <- x
      }
      for (k in c("first_year", "last_year")) if (k %in% names(r)) {
        x <- r[[k]]; names(x) <- paste0(e, "_", k); L[[length(L) + 1]] <- x
      }
      tf <- ruska_file(cube, paste0("trends_era_", e, ".rds"))
      if (file.exists(tf)) {
        tr <- readRDS(tf)
        lt <- tr$landscape
        if (!is.null(lt)) {
          lt <- lt[lt$var == v & lt$metric %in% metrics, , drop = FALSE]
          if (nrow(lt)) {
            per <- trend_period_of(tr, cube)
            lt$period_start <- per[1]; lt$period_end <- per[2]
            land[[length(land) + 1]] <- cbind(era = e, lt)
          }
        }
      }
    }
    if (!length(L)) {
      message("No era trends of ", v, ": run fit_era_trends() first")
      next
    }
    R <- terra::rast(L)
    of <- out_path(cube, paste0("trend_", v, "_eras.tif"), "results")
    terra::writeRaster(R, of, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
    message("Era trend maps: ", basename(of), " (", terra::nlyr(R), " layers)")
  }
  tab <- if (length(land)) do.call(rbind, land) else NULL
  if (!is.null(tab)) {
    rownames(tab) <- NULL
    write_summary_csv(cube, tab, "era_trends.csv")
    for (i in seq_len(nrow(tab))) message(sprintf("  %-4s %d-%d %-5s %-9s %9.4f  SE %.4f", tab$era[i], tab$period_start[i],
                                                  tab$period_end[i], tab$var[i], tab$metric[i], tab$trend[i], tab$se[i]))
  }
  invisible(tab)
}


# Internal: sparse or no vegetation from the stage-1 NDVI baseline in the season window
sparse_pixels <- function(bv, ss, axis, sg, peak = 0.25, amp = 0.08) {
  cn <- paste0("ndvi", sprintf("_c%02d", seq_len(ss$k)))
  if (is.null(peak) || !all(cn %in% colnames(bv))) return(rep(FALSE, nrow(bv)))
  cv <- bv[, cn, drop = FALSE] %*% t(cyclic_basis(season_doy(sg, axis$start_doy), ss$k))
  mx <- apply(cv, 1, max)
  s <- !is.na(mx) & (mx < peak | mx - apply(cv, 1, min) < amp)
  s
}

# Internal: standard deviation over the third dimension of an array (NA removed; NA with fewer than 2
# values), as apply(a, c(1, 2), sd, na.rm = TRUE) without the per-cell function calls
sd3 <- function(a) {
  dm <- dim(a)
  m <- matrix(a, dm[1] * dm[2], dm[3])
  ok <- !is.na(m)
  n <- .rowSums(ok, nrow(m), ncol(m))
  m[!ok] <- 0
  mu <- .rowSums(m, nrow(m), ncol(m)) / n
  dv <- (m - mu) * ok
  v <- .rowSums(dv * dv, nrow(m), ncol(m)) / (n - 1)
  v[n < 2] <- NA
  out <- sqrt(v)
  dim(out) <- dm[1:2]
  dimnames(out) <- dimnames(a)[1:2]
  out
}

# Internal: the main trend run found no adequate period: remove its old outputs (which would otherwise be
# read as current) and say why in the summary
trends_not_estimated <- function(cube, reason) {
  rd <- ruska_dirs(cube)
  old <- c(list.files(rd$results, pattern = "^trend_[a-z0-9]+\\.tif$", full.names = TRUE),
           file.path(rd$results, "trends.rds"),
           list.files(cube$dir, pattern = "^trend_[a-z0-9]+\\.tif$", full.names = TRUE), file.path(cube$dir, "trends.rds"))
  old <- old[file.exists(old)]
  if (length(old)) {
    unlink(old)
    message("Old trend outputs removed: ", paste(basename(old), collapse = ", "))
  }
  write_summary_csv(cube, data.frame(var = NA, metric = NA, trend = NA, se = NA, reliable = FALSE, note = reason),
                    "landscape_trends.csv")
}

# Internal: pixels of rows row..row+nrows-1 whose NDVI timing fit_pixels() left out although the pixel was
# fitted (typical mean finite, typical green-up / senescence / peak day NA): a logical matrix with columns
# up, down, peak; NULL without metrics_ndvi.tif
timing_mask_block <- function(cube, row, nrows) {
  f <- ruska_file(cube, "metrics_ndvi.tif")
  if (!file.exists(f)) return(NULL)
  r <- terra::rast(f)
  need <- c("typical_mean", "typical_up_doy", "typical_down_doy", "typical_peak_doy")
  if (!all(need %in% names(r))) return(NULL)
  v <- terra::values(r[[need]], row = row, nrows = nrows, mat = TRUE)
  fitted <- is.finite(v[, 1])
  cbind(up = fitted & is.na(v[, 2]), down = fitted & is.na(v[, 3]), peak = fitted & is.na(v[, 4]))
}

# Internal: landscape timing trends only where most pixels have a season to time. If fewer than 3 in 4 as many
# pixels have a timing trend as have a season-mean trend (fit_pixels() left the rest out: too weak a
# season, or timing that jumps between years), the landscape mean of the few would not describe the site:
# its timing rows get NA and a note (Kilimanjaro moorland)
timing_applicability <- function(tab, min_share = 0.75) {
  tab$note <- if (is.null(tab$note)) NA_character_ else tab$note
  tim <- c("spring_shift", "autumn_shift", "up_doy", "down_doy", "peak_doy", "season_length")
  for (v in unique(tab$var)) {
    nm <- tab$n[tab$var == v & tab$metric == "mean"]
    if (!length(nm) || !is.finite(nm) || nm == 0) next
    i <- which(tab$var == v & tab$metric %in% tim)
    sh <- tab$n[i] / nm
    na <- is.na(sh) | sh < min_share
    if (!any(na)) next
    j <- i[na]
    tab$note[j] <- sprintf("timing not applicable: %.0f %% of the pixels have a season whose timing repeats between years",
                           100 * ifelse(is.na(sh[na]), 0, sh[na]))
    for (cc in intersect(c("trend", "se", "se_sensor", "z"), names(tab))) tab[[cc]][j] <- NA
    tab$reliable[j] <- FALSE
  }
  tab
}
