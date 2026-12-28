# Resistance and recovery of pixels after browning events.

#' Resistance and recovery after browning events
#'
#' For every pixel with a significant drop ([annual_drops()]), measures how deep it fell and how it came
#' back, from its yearly position within the landscape ([relative_change()]: yearly value relative to the
#' rest of the landscape, so a landscape-wide year cancels and the recovery is not credited to a run of good
#' summers). Drop years without a tested normal year between them form one event (e.g. two years of a moth
#' outbreak, or a deficit that lasts); per event:
#'
#' * `pre`: the pixel's mean position over the `pre_years` before the event (at least 2 years with data);
#' * `resistance`: the drop, pre minus the lowest position in the first three years of the event (index
#'   units; larger = less resistant), and `resistance_rel`, the drop relative to the pixel's typical
#'   seasonal amplitude;
#' * a recovery curve after the lowest year, position = trough + A (1 - exp(-k / tau)) for k years later,
#'   fitted by weighted least squares (tau on a grid of 0.5-50 years, A linear):
#'   `tau` (years; small = fast), `completeness` = A / drop (1 = back to the pre-event position, below 1 = a
#'   new, lower state, above 1 = overshoot), `recovered_5` (fitted share of the drop regained after 5
#'   years) and `years_to_80` (fitted years to regain 80 %; NA when the fitted curve never gets there);
#' * `rec_1_2`, `rec_4_6`, `rec_9_11`, `rec_14_16`: model-free recovered shares, the mean position 1-2,
#'   4-6, 9-11 and 14-16 years after the trough relative to the drop (0 = still at the trough, 1 = back at
#'   the pre-event position; NA where those years lie beyond the record or lack data). They describe a
#'   fast regrowth with a lasting deficit (e.g. 0.75 already after 1-2 years, still 0.75 after 15) that a
#'   single exponential curve cannot;
#' * `rec_noise`: the recovered share that noise alone would give to a pixel that did not recover at all. The
#'   lowest of up to three noisy years that passed a drop test is on average too low, and the next years
#'   come back by that much (about 0.13 for drops of 4 standard errors, 0.1 for drops of 7). Read the
#'   recovered shares against it;
#' * `n_post`: years with data after the trough. Events with fewer than `min_post` such years are
#'   censored: their pre and resistance are kept, the recovery measures are NA.
#'
#' The drops must come from `annual_drops(baseline = "before")` (its default), which finds a drop whether
#' the pixel recovers or not. With drops from the smooth path (the only kind until 2026-12-24) lasting drops
#' are missing, and the recovered shares describe the pixels that recovered fast.
#'
#' The yearly position is the smoothed path plus the year's departure from it (`<year>_rel` + `_anom`), i.e.
#' the year's own value, weighted by its own precision. The curve is a description, not a process model: with Landsat's
#' sparse years, `tau` is uncertain for slow recoveries; `recovered_5` and `completeness` are the more
#' robust measures.
#'
#' @param cube A cube (or its directory) after [relative_change()] and [annual_drops()].
#' @param var Index (default NDVI).
#' @param pre_years Years before the event that define the pre-event position.
#' @param min_post Years with data needed after the trough for the recovery measures.
#' @param max_years Years after the trough that enter the curve.
#' @param z The threshold of the drop test (as in [annual_drops()]; for `rec_noise`).
#' @param suffix Suffix of the relative-change and drop outputs.
#' @return A data frame, one row per pixel-event (cell, x, y, cluster, event_start, event_end, trough_year,
#'   pre, resistance, resistance_rel, tau, completeness, recovered_5, years_to_80, rec_1_2, rec_4_6,
#'   rec_9_11, rec_14_16, rec_noise, n_post), written as
#'   `results/recovery_<var>.csv.gz`; a raster `results/recovery_<var>.tif` of the largest event per
#'   pixel; and `summary/recovery_<var>.csv` per event start year and cluster (medians and pixel counts).
#' @examples
#' \dontrun{
#' relative_change(cube)
#' annual_drops(cube)
#' rec <- recovery(cube)
#' aggregate(recovered_5 ~ event_start, rec, median)
#' }
#' @export
recovery <- function(cube, var = "ndvi", pre_years = 5, min_post = 3, max_years = 20, z = 3, suffix = "") {
  horizons <- list(c(1, 2), c(4, 6), c(9, 11), c(14, 16))
  cube <- open_cube(cube)
  yf <- ruska_file(cube, paste0("relchange_", var, suffix, "_years.tif"))
  df <- ruska_file(cube, paste0("drops_relchange_", var, suffix, ".tif"))
  if (!file.exists(yf)) stop("relchange_", var, suffix, "_years.tif not found: run relative_change() first")
  if (!file.exists(df)) stop("drops_relchange_", var, suffix, ".tif not found: run annual_drops() first")
  ry <- terra::rast(yf); dr <- terra::rast(df)
  years <- as.integer(names(dr))
  years <- years[paste0(years, "_rel") %in% names(ry)]
  D <- terra::values(dr[[as.character(years)]])
  ev_cells <- which(rowSums(is.finite(D) & D < 0) > 0)
  cl <- terra::values(terra::rast(ruska_file(cube, "cluster.tif")))[, 1]
  mf <- ruska_file(cube, paste0("metrics_", var, ".tif"))
  amp <- rep(NA_real_, nrow(D))
  if (file.exists(mf)) {
    mr <- terra::rast(mf)
    if (all(c("typical_peak", "typical_mean") %in% names(mr))) {
      tv <- terra::values(mr[[c("typical_peak", "typical_mean")]])
      amp <- 2 * (tv[, 1] - tv[, 2])       # rough seasonal amplitude: twice peak minus mean
    }
  }
  if (!length(ev_cells)) {
    message("No significant drops: nothing to measure")
    return(invisible(data.frame()))
  }
  P <- terra::values(ry[[paste0(years, "_rel")]])[ev_cells, , drop = FALSE] +
    terra::values(ry[[paste0(years, "_anom")]])[ev_cells, , drop = FALSE]
  S <- terra::values(ry[[paste0(years, "_se")]])[ev_cells, , drop = FALSE]
  # the standard error of the year's own value: anom_z = anom / sqrt(its variance + the path's variance)
  if (all(paste0(years, "_anom_z") %in% names(ry))) {
    V <- (terra::values(ry[[paste0(years, "_anom")]])[ev_cells, , drop = FALSE] /
            terra::values(ry[[paste0(years, "_anom_z")]])[ev_cells, , drop = FALSE])^2 - S^2
    ok <- is.finite(V) & V > 0
    V[!ok] <- if (any(ok)) stats::median(V[ok]) else NA
    if (any(ok)) S <- sqrt(V)
  }
  Dv <- D[ev_cells, , drop = FALSE]
  taus <- exp(seq(log(0.5), log(50), length.out = 60))
  rows <- list()
  for (i in seq_along(ev_cells)) {
    drop_yr <- which(is.finite(Dv[i, ]) & Dv[i, ] < 0)
    # one event: drop years with no tested normal year between them (a year without data does not end it)
    ends <- vapply(seq_along(drop_yr)[-1], function(q) {
      any(Dv[i, drop_yr[q - 1] + seq_len(drop_yr[q] - drop_yr[q - 1] - 1)] %in% 0)
    }, logical(1))
    runs <- split(drop_yr, cumsum(c(1, ends)))
    for (r in runs) {
      a <- min(r); b <- max(r)
      pre_i <- max(1, a - pre_years):(a - 1)
      pre_i <- pre_i[pre_i >= 1 & pre_i < a]
      pv <- unname(P[i, pre_i]); ps <- unname(S[i, pre_i])
      okp <- is.finite(pv)
      if (sum(okp) < 2) next
      wp <- 1 / pmax(ps[okp], 1e-4)^2
      pre <- sum(wp * pv[okp]) / sum(wp)
      # trough: the lowest observed of the event's first three years (drops judged with neighbours in Landsat 7
      # scan-line gaps can have no position of their own in any year of the run: no event to follow then)
      r3 <- r[years[r] - years[a] <= 2 & is.finite(P[i, r])]
      tr <- r3[which.min(P[i, r3])]
      if (!length(tr)) next
      drop <- unname(pre - P[i, tr])
      if (drop <= 0) next
      # what noise alone returns after a trough that is the lowest of length(r3) years (expected minimum of as
      # many normal values) and that passed the test (inverse Mills ratio; the test's standard error, with the
      # uncertainty of the level before, is about 1.3 times that of the year itself)
      zt <- drop / S[i, tr] - 1.3 * z
      noise <- S[i, tr] * (c(0, 0.56, 0.85)[length(r3)] + stats::dnorm(zt) / max(stats::pnorm(zt), 1e-10)) / drop
      post <- if (tr < length(years)) (tr + 1):min(length(years), tr + max_years) else integer(0)
      k <- post - tr
      y <- P[i, post]; s <- S[i, post]
      ok <- is.finite(y) & is.finite(s)
      res <- c(tau = NA, completeness = NA, recovered_5 = NA, years_to_80 = NA)
      # model-free recovered shares: mean position in windows of years after the trough, relative to the drop
      emp <- vapply(horizons, function(hz) {
        j <- which(k >= hz[1] & k <= hz[2] & is.finite(y) & is.finite(s))
        if (!length(j)) return(NA_real_)
        wj <- 1 / pmax(s[j], 1e-4)^2
        (sum(wj * y[j]) / sum(wj) - P[i, tr]) / drop
      }, 0)
      if (sum(ok) >= min_post && length(post)) {
        k <- k[ok]; y <- y[ok] - P[i, tr]; w <- 1 / pmax(s[ok], 1e-4)^2
        best <- c(Inf, NA, NA)
        for (tau in taus) {
          g <- 1 - exp(-k / tau)
          A <- sum(w * g * y) / sum(w * g^2)
          sse <- sum(w * (y - A * g)^2)
          if (is.finite(sse) && sse < best[1]) best <- c(sse, A, tau)
        }
        A <- best[2]; tau <- best[3]
        comp <- A / drop
        rec5 <- comp * (1 - exp(-5 / tau))
        y80 <- if (is.finite(comp) && comp > 0.8) -tau * log(1 - 0.8 / comp) else NA
        res <- c(tau = tau, completeness = comp, recovered_5 = rec5, years_to_80 = y80)
      }
      rows[[length(rows) + 1]] <- data.frame(cell = ev_cells[i], cluster = cl[ev_cells[i]],
        event_start = years[a], event_end = years[b], trough_year = years[tr], pre = pre, resistance = drop,
        resistance_rel = drop / amp[ev_cells[i]], tau = res[["tau"]], completeness = res[["completeness"]],
        recovered_5 = res[["recovered_5"]], years_to_80 = res[["years_to_80"]],
        rec_1_2 = emp[1], rec_4_6 = emp[2], rec_9_11 = emp[3], rec_14_16 = emp[4], rec_noise = min(noise, 1),
        n_post = sum(ok))
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) { message("No measurable events"); return(invisible(data.frame())) }
  xy <- terra::xyFromCell(dr, out$cell)
  out$x <- xy[, 1]; out$y <- xy[, 2]
  rf <- result_where(suffix)
  f <- out_path(cube, paste0("recovery_", var, suffix, ".csv.gz"), rf)
  con <- gzfile(f, "w"); utils::write.csv(out, con, row.names = FALSE); close(con)
  # raster of the largest event per pixel
  big <- out[order(out$cell, -out$resistance), ]
  big <- big[!duplicated(big$cell), ]
  lay <- c("event_start", "resistance", "resistance_rel", "tau", "completeness", "recovered_5", "years_to_80",
           "rec_1_2", "rec_4_6", "rec_9_11", "rec_14_16", "rec_noise", "n_post")
  R <- terra::rast(dr[[1]], nlyrs = length(lay)); names(R) <- lay
  M <- matrix(NA_real_, terra::ncell(R), length(lay))
  M[big$cell, ] <- as.matrix(big[, lay])
  terra::values(R) <- M
  terra::writeRaster(R, out_path(cube, paste0("recovery_", var, suffix, ".tif"), rf), overwrite = TRUE,
                     gdal = result_gdal())
  med <- function(x) stats::median(x, na.rm = TRUE)
  sm <- do.call(rbind, lapply(split(out, list(out$event_start, out$cluster), drop = TRUE), function(d)
    data.frame(event_start = d$event_start[1], cluster = d$cluster[1], n_pixels = nrow(d),
               n_measured = sum(is.finite(d$recovered_5)), resistance = med(d$resistance),
               resistance_rel = med(d$resistance_rel), recovered_5 = med(d$recovered_5),
               completeness = med(d$completeness), tau = med(d$tau), years_to_80 = med(d$years_to_80),
               rec_1_2 = med(d$rec_1_2), rec_4_6 = med(d$rec_4_6), rec_9_11 = med(d$rec_9_11),
               rec_14_16 = med(d$rec_14_16), rec_noise = med(d$rec_noise))))
  sm <- sm[order(sm$event_start, sm$cluster), ]
  # the record the recovery is followed in (later horizons are missing where it ends)
  sm <- cbind(sm[, 1, drop = FALSE], period_start = min(years), period_end = max(years), sm[, -1, drop = FALSE])
  write_summary_csv(cube, sm, paste0("recovery_", var, suffix, ".csv"))
  invisible(out)
}
