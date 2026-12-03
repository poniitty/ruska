# Abrupt surface changes (fire scars, harvests, clear-cuts, mowing) found as steps in an index time series

# Internal: steps down in each pixel's series of kept observations (val: index values, pixel x scene;
# keep: logical, pixel x scene; dates: numeric dates of the scenes; in time order or not). A step at
# observation k: the median of the previous `n_pre` kept observations (all within `pre_days` days before
# it) minus its value is at least `thr`, and the next `n_post` kept observations (within `post_days`
# days) stay at least thr / 2 below that median, so a single dark scene is not a step. thr = max(min_thr,
# k_scale x the pixel's robust scale of successive differences). After a step the next `gap` days are
# skipped. With `nir` (NIR reflectance, pixel x scene), NIR must also fall by at least `nir_drop` of its
# median before the step and stay at least half that low. Returns per pixel and season-year the day of year of the first step, its size (index units)
# and the number of steps (NA / 0 where none).
detect_steps <- function(val, keep, dates, axis, cols, years = axis$years, nir = NULL, nir_drop = 0.15,
                         n_pre = 3, n_post = 2, pre_days = 60, post_days = 30, min_thr = 0.08, k_scale = 4,
                         gap = 60) {
  npix <- nrow(val)
  ny <- length(years)
  out_doy <- out_size <- matrix(NA_real_, npix, ny)
  out_n <- matrix(0, npix, ny)
  o <- order(dates)
  val <- val[, o, drop = FALSE]
  if (!is.null(nir)) nir <- nir[, o, drop = FALSE]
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
      }
      out_n[i, y] <- out_n[i, y] + 1
    }
  }
  list(doy = out_doy, size = out_size, n = out_n)
}

# Internal: steps of a block's pixels (see detect_steps()) from NDMI departures from the stage-1
# baselines and NIR, as one pixel x (3 * years) matrix: step_doy, step_size, step_n per season-year
block_steps <- function(cube, row, nrows, ss, axis, settings) {
  ny <- length(axis$years)
  d <- pm_block_data(cube, row, nrows, "ndmi", ss, settings$uncertain_weight, settings$screen_args)
  out <- matrix(NA_real_, d$npix, 3 * ny)
  if (!length(d$cols)) return(out)
  cols <- d$cols
  nir <- read_cube(cube, row = row, nrows = nrows, bands = "B08", qa = FALSE)$refl$B08[, cols, drop = FALSE]
  st <- detect_steps(d$z$ndmi * d$scale[, "ndmi"], d$w > 0, as.numeric(cube$scenes$date[cols]), axis, cols,
                     nir = nir)
  for (y in seq_len(ny)) out[, 3 * (y - 1) + 1:3] <- cbind(st$doy[, y], st$size[, y], st$n[, y])
  out
}
