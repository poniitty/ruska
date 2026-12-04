# Abrupt surface changes (fire scars, harvests, clear-cuts, mowing) found as steps in an index time series

# Internal: steps down in each pixel's series of kept observations (val: index values, pixel x scene;
# keep: logical, pixel x scene; dates: numeric dates of the scenes; in time order or not). A step at
# observation k: the median of the previous `n_pre` kept observations (all within `pre_days` days before
# it) minus its value is at least `thr`, and the next `n_post` kept observations (within `post_days`
# days) stay at least thr / 2 below that median, so a single dark scene is not a step. thr = max(min_thr,
# k_scale x the pixel's robust scale of successive differences). After a step the next `gap` days are
# skipped. With `red` (red reflectance), the ratio of red in the step and the next observations to red
# before the step is returned too (`red`). With `nir` (NIR reflectance, pixel x scene), NIR must also fall by at least `nir_drop` of its
# median before the step and stay at least half that low. Returns per pixel and season-year the day of year of the first step, its size (index units)
# and the number of steps (NA / 0 where none).
detect_steps <- function(val, keep, dates, axis, cols, years = axis$years, nir = NULL, nir_drop = 0.15, red = NULL,
                         n_pre = 3, n_post = 2, pre_days = 60, post_days = 30, min_thr = 0.08, k_scale = 4,
                         gap = 60) {
  npix <- nrow(val)
  ny <- length(years)
  out_doy <- out_size <- out_red <- matrix(NA_real_, npix, ny)
  out_n <- matrix(0, npix, ny)
  o <- order(dates)
  val <- val[, o, drop = FALSE]
  if (!is.null(nir)) nir <- nir[, o, drop = FALSE]
  if (!is.null(red)) red <- red[, o, drop = FALSE]
  keep <- keep[, o, drop = FALSE]
  dates <- dates[o]
  yi <- match(axis$season_year[cols][o], years)
  doy <- as.integer(format(as.Date(dates, origin = "1970-01-01"), "%j"))
  for (i in seq_len(npix)) {
    j <- which(keep[i, ] & is.finite(val[i, ]))
    m <- length(j)
    if (m < n_pre + n_post + 1) next
    v <- val[i, j]
    dt <- dates[j]
    dv <- diff(v)
    rs <- stats::mad(dv) / sqrt(2)
    thr <- max(min_thr, k_scale * (if (is.finite(rs)) rs else 0))
    last <- -Inf
    for (k in (n_pre + 1):(m - n_post)) {
      if (dt[k] - last < gap) next
      p <- (k - n_pre):(k - 1)
      if (dt[k] - dt[p[1]] > pre_days) next
      pre <- stats::median(v[p])
      if (pre - v[k] < thr) next
      q <- (k + 1):(k + n_post)
      if (dt[q[n_post]] - dt[k] > post_days) next
      if (any(pre - v[q] < thr / 2)) next
      if (!is.null(nir)) {
        # fire scars and harvests remove green biomass, so NIR falls too; drying after a rain pulse
        # lowers NDMI mostly through SWIR
        np <- stats::median(nir[i, j[p]])
        if (!(nir[i, j[k]] < (1 - nir_drop) * np) || any(nir[i, j[q]] > (1 - nir_drop / 2) * np)) next
      }
      y <- yi[j[k]]
      last <- dt[k]
      if (is.na(y)) next
      if (out_n[i, y] == 0) {
        out_doy[i, y] <- doy[j[k]]
        out_size[i, y] <- pre - v[k]
        # red after / before: char darkens the visible bands, removal of green biomass (harvest, mowing,
        # grazing) uncovers brighter litter and soil
        if (!is.null(red)) out_red[i, y] <- mean(red[i, j[c(k, q)]]) / stats::median(red[i, j[p]])
      }
      out_n[i, y] <- out_n[i, y] + 1
    }
  }
  list(doy = out_doy, size = out_size, n = out_n, red = out_red)
}

# Internal: steps of a block's pixels (see detect_steps()) from NDMI departures from the stage-1
# baselines and NIR, as one pixel x (4 * years) matrix: step_doy, step_size, step_n, step_type per season-year
block_steps <- function(cube, row, nrows, ss, axis, settings) {
  ny <- length(axis$years)
  d <- pm_block_data(cube, row, nrows, "ndmi", ss, settings$uncertain_weight, settings$screen_args)
  out <- matrix(NA_real_, d$npix, 4 * ny)
  if (!length(d$cols)) return(out)
  cols <- d$cols
  rf <- read_cube(cube, row = row, nrows = nrows, bands = c("B04", "B08"), qa = FALSE)$refl
  st <- detect_steps(d$z$ndmi * d$scale[, "ndmi"], d$w > 0, as.numeric(cube$scenes$date[cols]), axis, cols,
                     nir = rf$B08[, cols, drop = FALSE], red = rf$B04[, cols, drop = FALSE])
  # type: 1 darkening (fire scar; also flooding), 2 brightening (harvest, mowing, grazing, clear-cut)
  type <- ifelse(is.na(st$doy), NA, ifelse(st$red < 1.1, 1, 2))
  for (y in seq_len(ny)) out[, 4 * (y - 1) + 1:4] <- cbind(st$doy[, y], st$size[, y], st$n[, y], type[, y])
  out
}

#' Diagnose a site: which model mode suits its clusters
#'
#' Run after [screen_cube()] and [cluster_pixels()]. Describes every cluster from the stage-1 baselines
#' and a sample of observations, and suggests the model mode:
#'
#' * `"seasonal"`: the timing model (`cluster_priors(timing = TRUE)`, [fit_pixels()] with timing): one
#'   season per year whose timing and greenness vary between years, as in tundra, alpine and boreal
#'   landscapes and in most natural vegetation with one growing season;
#' * `"flexible"`: no timing shifts, no shape constraint and data-led season-year curves
#'   (`cluster_priors(general = )`), which follow curves of any shape (several green-ups a year,
#'   harvests, frequent disturbance, erratic rain pulses) less precisely, with multi-peak metrics.
#'
#' The modes describe what the model assumes, not whether the vegetation is natural: a natural savanna
#' with two rainy seasons and frequent grazing can need the flexible mode. This diagnosis is a quick first
#' guess from the stage-1 baselines; the recommended choice compares the held-out error of the two modes
#' per cluster (`tune_smoothing(compare_modes = TRUE)`, then `cluster_priors(general = "fit")`).
#'
#' A cluster is "flexible" when its typical curve has two or more peaks in at least `max_multi` of its
#' pixels, when abrupt surface changes (steps, as in `events.tif`) occur in at least `max_steps` of its
#' pixel-years, or when its seasonal amplitude is less than `min_snr` residual scales (no season to time).
#' The site's suggestion is "seasonal" when at least `min_natural` of the pixels are in seasonal clusters.
#'
#' @param cube A screened and clustered `ruska_cube`.
#' @param n_rows Rows sampled (evenly spaced) for the observation-based statistics (default 15).
#' @param max_multi,max_steps,min_snr,min_natural Thresholds (defaults 0.3, 0.35, 3, 0.7). Steps in
#'   35 % of the pixel-years separate annual harvests (cropland: 34-62 %) from fire-prone natural
#'   grassland (GoldenGate, fires every 1-4 years: 2-30 %), whose single season the timing model fits
#'   (the fire scars are flagged in `events.tif` and stay in the curves).
#' @param save Save as `diagnosis.rds` in the cube directory (default `TRUE`).
#' @return A list: `clusters` (a data frame per cluster: pixels, median amplitude, amplitude in
#'   residual scales, share of pixels with several peaks, share of pixel-years with steps, kept
#'   observations per pixel-year, suggested mode and reasons), `mode` (site suggestion), `share_seasonal`.
#' @export
diagnose_site <- function(cube, n_rows = 15, max_multi = 0.3, max_steps = 0.35, min_snr = 3, min_natural = 0.7,
                          save = TRUE) {
  cube <- open_cube(cube)
  ss <- read_screening(cube)
  if (!file.exists(file.path(cube$dir, "cluster.tif"))) stop("Run cluster_pixels() first", call. = FALSE)
  axis <- season_axis(cube)
  nr <- cube$meta$nrow
  rows <- unique(round(seq(1, nr, length.out = min(nr, n_rows))))
  sg <- seq(axis$window[1], axis$window[2], by = 2)
  Xg <- cyclic_basis(season_doy(sg, axis$start_doy), ss$k)
  st <- NULL
  for (r in rows) {
    d <- pm_block_data(cube, r, 1, "ndmi", ss, 0.5)
    cf <- season_coef(d$bv, ss)
    cv <- cf %*% t(Xg)
    pkm <- peak_metrics(cv, sg, axis$start_doy)
    amp <- apply(cv, 1, function(x) diff(range(x)))
    snr <- amp / d$bv[, if ("ndvi" %in% ss$fit_vars) "ndvi_scale" else paste0(ss$fit_vars[1], "_scale")]
    steps <- matrix(0, d$npix, length(axis$years))
    kept <- rep(0, d$npix)
    if (length(d$cols)) {
      nir <- read_cube(cube, row = r, nrows = 1, bands = "B08", qa = FALSE)$refl$B08[, d$cols, drop = FALSE]
      s <- detect_steps(d$z$ndmi * d$scale[, "ndmi"], d$w > 0, as.numeric(cube$scenes$date[d$cols]), axis,
                        d$cols, nir = nir)
      steps <- s$n > 0
      kept <- rowSums(d$w > 0)
    }
    st <- rbind(st, data.frame(cl = d$cl, amp = amp, snr = snr, multi = pkm[, "n_peaks"] >= 2,
                               steps = rowMeans(steps), kept = kept / length(axis$years)))
  }
  st <- st[st$cl > 0 & is.finite(st$amp), ]
  cl <- do.call(rbind, lapply(split(st, st$cl), function(x) {
    data.frame(cluster = x$cl[1], pixels = nrow(x), amp = stats::median(x$amp), snr = stats::median(x$snr),
               multi = mean(x$multi, na.rm = TRUE), steps = mean(x$steps), kept = stats::median(x$kept))
  }))
  why <- character(nrow(cl))
  why[cl$multi >= max_multi] <- paste0(why[cl$multi >= max_multi], "several peaks; ")
  why[cl$steps >= max_steps] <- paste0(why[cl$steps >= max_steps], "frequent abrupt changes; ")
  why[cl$snr < min_snr] <- paste0(why[cl$snr < min_snr], "weak seasonality; ")
  cl$mode <- ifelse(nzchar(why), "flexible", "seasonal")
  cl$reason <- sub("; $", "", why)
  sh <- sum(cl$pixels[cl$mode == "seasonal"]) / sum(cl$pixels)
  if (sh >= min_natural) {
    # in a natural landscape a cluster with weak seasonality only (rock, sparse heath) stays natural: its
    # shifts then come mostly from the landscape's priors
    weak <- cl$mode == "flexible" & cl$reason == "weak seasonality"
    cl$mode[weak] <- "seasonal"
    cl$reason[weak] <- "weak seasonality (seasonal landscape)"
  }
  out <- list(clusters = cl, mode = if (sh >= min_natural) "seasonal" else "flexible", share_seasonal = sh,
              axis_rule = axis$rule,
              settings = list(max_multi = max_multi, max_steps = max_steps, min_snr = min_snr,
                              min_natural = min_natural), created = Sys.time())
  if (save) saveRDS(out, file.path(cube$dir, "diagnosis.rds"))
  out
}
