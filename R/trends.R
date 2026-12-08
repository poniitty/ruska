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
#' brown) year and the pixel's trend line. The pixel trend coefficients are deviations from the cluster's
#' trend; the reported totals add the cluster's own linear trend (weighted regression of its yearly shifts
#' and level anomalies on time), scaled by the pixel's tau and b.
#'
#' From the trend curves the function derives the trends (per decade) of the season-window mean
#' (integral greenness divided by the window length), the median over the window, the peak, the seasonal
#' amplitude (peak minus the window minimum), the peak day, the half-way days of green-up and senescence
#' and the season length between them, as differences between the curves 1 decade apart around the
#' reference year. Standard errors come from posterior draws of the pixel coefficients and of the cluster
#' trends; they do not include the uncertainty of the sensor offsets yet.
#'
#' Multi-sensor cubes are harmonised with the sensor offsets of [sensor_offsets()] (sensors.rds, made by
#' [cluster_priors()] if missing) before fitting.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [cluster_priors()].
#' @param vars Indices (default the non-colour indices of the priors).
#' @param t0 Reference year (default the middle of the season-years).
#' @param prior_sd Prior standard deviations of the pixels' deviations from the cluster trends, per
#'   decade: spring and autumn shift (days), amplitude (relative) and level (index units). Weak by default.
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
#' @param year_range Optional first and last season-year of the trend period (e.g. c(1999, 2026)): the
#'   observations and the cluster years outside it take no part in the trends (the typical curves and
#'   priors are unchanged). For sensitivity analyses: an early era whose sensor offset or year anomalies
#'   are not identified (placebo checks of [sensor_robustness()]) can be left out.
#' @param memmax,max_cells,workers Memory per worker (GB), block size override and parallel workers.
#' @return Invisibly, the file names. Writes trend_<var>.tif (layers named by metric_trend,
#'   metric_trend_se, typical_metric, and n_obs, n_years, first_year, last_year).
#' @export
fit_trends <- function(cube, vars = NULL, t0 = NULL,
                       prior_sd = c(sp = 10, au = 10, amp = 0.25, lev = 0.01),
                       lambda = NULL, mu = 0.1, rho = 10, rho_tau = 10, own_sd = 5, n_draws = 30, step = 0.5,
                       uncertain_weight = NULL, screen_args = NULL, min_rel_amp = 0.2, year_range = NULL,
                       memmax = 2, max_cells = NULL, workers = 1) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, "priors.rds")
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  priors <- readRDS(pf)
  if (is.null(priors$timing)) stop("fit_trends() needs priors with timing", call. = FALSE)
  ss <- read_screening(cube)
  if (is.null(vars)) vars <- priors$vars[!vapply(priors$vars, is_colour_index, logical(1))]
  vars <- intersect(vars, priors$vars)
  if (is.null(uncertain_weight)) uncertain_weight <- priors$settings$uncertain_weight
  if (is.null(screen_args)) screen_args <- priors$settings$screen_args
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  if (is.null(t0)) t0 <- if (is.null(year_range)) mean(range(years)) else mean(year_range)
  if (is.null(lambda)) {
    sf <- file.path(cube$dir, "smoothing.rds")
    lambda <- if (file.exists(sf)) readRDS(sf)$lambda else 100
  }
  pen <- year_penalties(k, lambda, mu, vars)
  prior_sd <- utils::modifyList(list(sp = 10, au = 10, amp = 0.25, lev = 0.01), as.list(prior_sd))
  trend <- list(tau = (axis$season_year - t0) / 10, prec = vapply(prior_sd, function(x) 1 / x^2, numeric(1)))
  width <- if (is.null(priors$settings$width)) 10 else priors$settings$width
  sg <- seq(axis$window[1], axis$window[2], by = step)
  inyr <- if (is.null(year_range)) rep(TRUE, ny) else years >= year_range[1] & years <= year_range[2]
  ctr <- lapply(stats::setNames(vars, vars), function(v) cluster_trends(priors, v, t0, sg, inyr))
  sens_unc <- sensor_trend_sensitivity(cube, priors, vars, t0, inyr)
  lnames <- trend_layer_names()
  memmax <- check_memmax(memmax, workers)
  blocks <- pm_blocks(cube, memmax, 520, 5000, ny, screen_args, max_cells)
  files <- file.path(cube$dir, paste0("trend_", vars, ".tif"))
  tmpl <- terra::rast(file.path(cube$dir, "baseline.tif"))[[1]]
  outs <- lapply(files, function(f) {
    r <- terra::rast(tmpl, nlyrs = length(lnames))
    names(r) <- lnames
    terra::writeStart(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "INTERLEAVE=PIXEL"))
    r
  })
  names(outs) <- vars
  on.exit(for (r in outs) try(terra::writeStop(r), silent = TRUE), add = TRUE)
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  nw <- max(1, future::nbrOfWorkers())
  par <- nw > 1
  message("Trend models: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows, ", nw, " at a time")
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  t_start <- Sys.time()
  settings <- list(rho = rho, rho_tau = rho_tau, own_sd = own_sd, width = width, n_draws = n_draws,
                   uncertain_weight = uncertain_weight, screen_args = screen_args, sens_unc = sens_unc,
                   min_rel_amp = min_rel_amp, year_range = year_range)
  for (bi in seq_along(batches)) {
    bt <- batches[[bi]]
    res <- future.apply::future_lapply(bt, function(b) {
      if (par) worker_setup()
      trend_block(cube, blocks$row[b], blocks$nrows[b], vars, ss, priors, settings, pen, trend, sg, ctr, t0)
    }, future.seed = TRUE)
    for (i in seq_along(bt)) {
      b <- bt[i]
      wm <- read_water_mask(cube, blocks$row[b], blocks$nrows[b])
      for (v in vars) {
        m <- res[[i]][[v]]
        if (!is.null(wm) && any(wm)) m[wm, ] <- NA
        terra::writeValues(outs[[v]], m, blocks$row[b], blocks$nrows[b])
      }
    }
    el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    done <- max(bt)
    message(sprintf("  %d of %d blocks done (%s%s)", done, nrow(blocks), format_minutes(el / 60),
                    if (done < nrow(blocks)) paste0(", about ", format_minutes(el / 60 / done * (nrow(blocks) - done)), " left") else ""))
  }
  for (v in vars) terra::writeStop(outs[[v]])
  saveRDS(list(t0 = t0, prior_sd = prior_sd, lambda = lambda, mu = mu, cluster = ctr, vars = vars,
               sensors = sensor_table(cube), created = Sys.time()), file.path(cube$dir, "trends.rds"))
  message("Trends written: ", paste(basename(files), collapse = ", "))
  invisible(files)
}

# Internal: names of the layers of trend_<var>.tif
trend_layer_names <- function() {
  par <- c("spring_shift", "autumn_shift", "amplitude_rel", "level")
  met <- c("mean", "median", "peak", "amplitude", "peak_doy", "up_doy", "down_doy", "season_length")
  c(paste0(par, "_trend"), paste0(par, "_trend_se"), paste0(met, "_trend"), paste0(met, "_trend_se"),
    paste0("typical_", met), "typical_ndvi_rel_amp", "n_obs", "n_years", "first_year", "last_year")
}

# Internal: per cluster (0 = landscape) the linear trends (per decade) of the yearly cluster shifts (from
# NDVI's timing, weighted by the phase's timing information, determined years only) and of the yearly
# mean level anomaly over the season window (relative amplitude for amplitude-form indices), with
# standard errors from the scatter of the years around the line
cluster_trends <- function(priors, v, t0, sg, inyr = NULL) {
  ncl <- priors$n_clusters + 1
  years <- priors$axis$years
  tt <- (years - t0) / 10
  D <- priors$timing[[v]]
  tv <- timing_info_var(priors, v)
  info <- priors$info[[tv]]
  det <- priors$determined[[tv]]
  wls <- function(y, w) {
    ok <- is.finite(y) & is.finite(w) & w > 0
    if (sum(ok) < 4) return(c(0, NA))
    x <- tt[ok]
    y <- y[ok]
    w <- w[ok] / mean(w[ok])
    xb <- sum(w * x) / sum(w)
    sxx <- sum(w * (x - xb)^2)
    b <- sum(w * (x - xb) * (y - sum(w * y) / sum(w))) / sxx
    e <- y - (sum(w * y) / sum(w)) - b * (x - xb)
    s2 <- sum(w * e^2) / (length(y) - 2)
    c(b, sqrt(s2 / sxx))
  }
  lev <- sapply(years, function(y) rowMeans(prior_at(priors, v, rep(y, length(sg)), sg)))
  if (!is.matrix(lev)) lev <- matrix(lev, ncl)
  out <- matrix(NA_real_, ncl, 6, dimnames = list(NULL, c("sp", "sp_se", "au", "au_se", "amp", "amp_se")))
  # the yearly shifts are shrunk (landscape towards its line, clusters towards the landscape); their spread
  # around the line is therefore too small, and so was the trend's standard error (sampling-replay
  # simulation: landscape spring trend errors 1.6 x their SE). The shrinkage is undone with each
  # season-year's data share lam before the regression (priors$lam; capped at 1 / 0.25)
  lam <- if (!is.null(priors$lam)) priors$lam[[tv]] else NULL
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
      out[i, (h - 1) * 2 + 1:2] <- wls(y, w)
    }
    w <- if (!is.null(info)) as.numeric(rowSums(info[i, , , drop = FALSE][1, , ]) > 0) else rep(1, length(years))
    if (!is.null(inyr)) w[!inyr] <- 0
    out[i, 5:6] <- wls(lev[i, ], w)
  }
  out[is.na(out)] <- 0
  out
}

# Internal: sensitivity of the cluster level trends (per decade) to an error in each sensor's offset, and
# the offsets' uncertainty (sensor_offsets()). Per cluster, the equal-weight regression on time (as in
# cluster_trends()) of each sensor's share of the season-year's kept in-window observations. Returns, per
# variable, list(h = cluster x sensor matrix, sd = offset standard deviations incl. the sun term at the
# sensor's mean sun), or NULL for single-sensor cubes.
sensor_trend_sensitivity <- function(cube, priors, vars, t0, inyr = NULL) {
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
    out[[v]] <- list(h = h, sd = sd, sensors = cc$sensor)
  }
  out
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
  npix <- d$npix
  nl <- length(trend_layer_names())
  out <- lapply(stats::setNames(vars, vars), function(v) matrix(NA_real_, npix, nl))
  if (!length(d$cols)) return(out)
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
  for (v in vars) {
    p <- fit$par[[v]]
    amp <- v %in% priors$amplitude
    ct <- ctr[[v]][cl1, , drop = FALSE]
    tot <- cbind(sp = p$tau * ct[, "sp"] + p$beta[, "sp"], au = p$tau * ct[, "au"] + p$beta[, "au"],
                 amp = (if (amp) p$b * ct[, "amp"] else 0) + p$beta[, "amp"],
                 lev = p$beta[, "lev"] + (if (amp) 0 else p$b * ct[, "amp"]))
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
    tot_draw <- function(j) {
      dz <- draws[, , j]
      cbind(sp = tot[, "sp"] + dz[, 1] + p$tau * ct[, "sp_se"] * zc[, 1, j],
            au = tot[, "au"] + dz[, 2] + p$tau * ct[, "au_se"] * zc[, 2, j],
            amp = tot[, "amp"] + dz[, 3] + (if (amp) p$b * ct[, "amp_se"] * zc[, 3, j] + sens_lev[, j] else 0),
            lev = tot[, "lev"] + dz[, 4] + (if (amp) 0 else p$b * ct[, "amp_se"] * zc[, 3, j] + sens_lev[, j]))
    }
    m0 <- trend_curve_metrics(p$typ, fl, tot * 0, hs_g, Dg, sg, axis$start_doy, 0, amp)
    tr <- trend_metric_slopes(p$typ, fl, tot, hs_g, Dg, sg, axis$start_doy, amp)
    trd <- sapply(seq_len(nd), function(j) {
      td <- tot_draw(j)
      td[is.na(td)] <- tot[is.na(td)]
      trend_metric_slopes(p$typ, fl, td, hs_g, Dg, sg, axis$start_doy, amp)
    }, simplify = "array")
    tr_se <- apply(trd, c(1, 2), stats::sd, na.rm = TRUE)
    par_draw <- sapply(seq_len(nd), function(j) tot_draw(j), simplify = "array")
    par_se <- apply(par_draw, c(1, 2), stats::sd, na.rm = TRUE)
    out[[v]] <- cbind(tot, par_se, tr, tr_se, m0, rel, n_obs, n_years, first, last)
    bad <- n_obs < 3 | d$static
    out[[v]][bad, seq_len(ncol(out[[v]]) - 4)] <- NA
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
  }
  out
}

# Internal: metrics of the trend curves at time t (decades from the reference year): the typical curve
# shifted by the timing trends, its seasonal amplitude scaled by the amplitude trend, plus the level trend
trend_curve_metrics <- function(typ, fl, tot, hs_g, Dg, sg, start_doy, t, amp) {
  sh <- (tot[, "sp"] * hs_g + tot[, "au"] * (1 - hs_g)) * t
  val <- cyclic_eval(typ, Dg - sh, deriv = FALSE)$val
  cv <- if (amp) val + (tot[, "amp"] * (val - fl) + tot[, "lev"]) * t else val + tot[, "lev"] * t
  cm <- curve_metrics(cv, sg, start_doy)
  med <- apply(cv, 1, stats::median)
  amp_m <- cm[, "peak"] - apply(cv, 1, min)
  cbind(cm[, "mean", drop = FALSE], median = med, cm[, "peak", drop = FALSE], amplitude = amp_m,
        cm[, c("peak_doy", "up_doy", "down_doy"), drop = FALSE], season_length = cm[, "down_doy"] - cm[, "up_doy"])
}

# Internal: trends per decade of the curve metrics: difference of the trend curves half a decade either
# side of the reference year
trend_metric_slopes <- function(typ, fl, tot, hs_g, Dg, sg, start_doy, amp) {
  a <- trend_curve_metrics(typ, fl, tot, hs_g, Dg, sg, start_doy, 0.5, amp)
  b <- trend_curve_metrics(typ, fl, tot, hs_g, Dg, sg, start_doy, -0.5, amp)
  a - b
}
