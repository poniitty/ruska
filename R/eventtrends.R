#' How much of a trend comes from browning events
#'
#' Splits each pixel's trend into a background trend and the part that its browning events (significant
#' drops and the years until it recovered) add to it. The full trend is the least-squares slope of the
#' pixel's yearly metric ([fit_pixels()], e.g. the season mean NDVI) over the trend period
#' ([trend_period()]), every season-year with equal weight. The background trend replaces the event years
#' by what the pixel would have done without the event: its own line over the other years, relative to its
#' cluster's year-to-year values (the cluster's pixels without events in that year: the shared weather),
#' plus the cluster's slope over all years. (Simply dropping the event years changes the slope by the
#' weather of the dropped years; on a synthetic site with defoliation in the last 5 of 18 years that put the
#' background at +0.028 instead of +0.011 / decade.) The event effect is the difference (negative: the events pull the trend
#' down). A drop year comes from [annual_drops()] (by default its "relchange" maps: drops relative to the
#' rest of the landscape, i.e. local events; use `source = "anomaly"` for drops of the pixel against its
#' own typical year, which also catches landscape-wide events). After a drop, the following years stay
#' left out until the metric has regained `recovered` (default 75 %) of the drop, for at most
#' `max_after` years from the event's first year: an event's effect on a trend includes the slow regrowth.
#' A drop that has not been regained by then is a lasting one (`n_lasting`): the later years count for the
#' background trend again, but on a level of their own (one slope before and after the event, with a step
#' between), and the step belongs to the event's effect.
#'
#' The landscape values come from the landscape-mean series of all fitted pixels (years a pixel lacks
#' filled by its own line), once as observed and once with every left-out pixel-year replaced by that
#' pixel's background value: their
#' slopes are the landscape trend and its background, their difference the event effect, each with an
#' SE from the scatter of the series about its line (years as units, so landscape-wide year anomalies
#' are in it; widened for their lag-1 autocorrelation). These yearly-metric slopes are close to, but not the same as, [fit_trends()]' trends
#' (no typical-curve model, no priors); compare the two only through the event share.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory; [fit_pixels()] and [annual_drops()] (with
#'   the same `var` and `source`) must have run.
#' @param var Index (default "ndvi").
#' @param metric Yearly metric of [fit_pixels()] (default "mean"; "peak" works too).
#' @param source Which drop maps define the events: "relchange" (default) or "anomaly" (see [annual_drops()]).
#' @param max_after Years after an event's first drop year that can be left out as recovery (default 5; 0:
#'   only the drop years, and no lasting events).
#' @param recovered Share of the drop that must be regained before a year counts as background again
#'   (default 0.75).
#' @param min_support Kept observations a season-year needs in the window to count (default 2).
#' @param min_years Fewest years of a pixel's background fit (default 8).
#' @param year_range Optional c(first, last) season-year; default the period of [trend_period()].
#' @param rows_per_block Rows processed at a time (default 40).
#' @return Invisibly, the landscape table. Writes `results/event_trends_<var>.tif` (layers `trend_all`,
#'   `trend_background`, `event_effect` with their `_se`, `n_years`, `n_event_years` (drop years),
#'   `n_excluded` (drop and recovery years), `first_event`, `n_lasting` (events not regained); per decade,
#'   index units) and
#'   `summary/event_trends_<var>.csv` (landscape and per cluster: trends, event effect, event share, share
#'   of pixels with events, period).
#' @examples
#' \dontrun{
#' # after fit_pixels() and annual_drops()
#' et <- event_trends(cube)
#' et[et$level == "landscape", c("trend_all", "trend_background", "event_effect", "event_share")]
#' }
#' @export
event_trends <- function(cube, var = "ndvi", metric = "mean", source = c("relchange", "anomaly"), max_after = 5, recovered = 0.75,
                         min_support = 2, min_years = 8, year_range = NULL, rows_per_block = 40) {
  cube <- open_cube(cube)
  source <- match.arg(source)
  mf <- ruska_file(cube, paste0("metrics_", var, ".tif"))
  df <- ruska_file(cube, paste0("drops_", source, "_", var, ".tif"))
  sf <- ruska_file(cube, "support.tif")
  if (!file.exists(mf)) stop("Run fit_pixels() first (", basename(mf), " not found)", call. = FALSE)
  if (!file.exists(df)) stop("Run annual_drops(cube, \"", var, "\", source = \"", source, "\") first", call. = FALSE)
  if (is.null(year_range)) {
    tp <- trend_period(cube)
    if (!tp$ok) {
      message("No event trends (", tp$reason, ")")
      return(invisible(NULL))
    }
    year_range <- c(tp$start, tp$end)
  }
  mr <- terra::rast(mf); dr <- terra::rast(df)
  sr <- if (file.exists(sf)) terra::rast(sf) else NULL
  yrs <- as.integer(sub(paste0("_", metric, "$"), "", grep(paste0("^[0-9]{4}_", metric, "$"), names(mr), value = TRUE)))
  yrs <- yrs[yrs >= year_range[1] & yrs <= year_range[2]]
  if (length(yrs) < min_years) stop("Fewer than ", min_years, " season-years with ", metric, " in the period", call. = FALSE)
  dyrs <- intersect(yrs, as.integer(names(dr)))
  cl <- terra::values(terra::rast(ruska_file(cube, "cluster.tif")))[, 1]
  # vegetated pixels only: static (bare) and masked pixels have no trend of their own to split
  cf <- ruska_file(cube, "class.tif")
  veg <- if (file.exists(cf)) terra::values(terra::rast(cf)[[1]])[, 1] %in% 2:4 else !is.na(cl)
  nr <- terra::nrow(mr); nc <- terra::ncol(mr)
  lay <- c("trend_all", "trend_all_se", "trend_background", "trend_background_se", "event_effect",
           "event_effect_se", "n_years", "n_event_years", "n_excluded", "first_event", "n_lasting")
  out <- matrix(NA_real_, nr * nc, length(lay), dimnames = list(NULL, lay))
  ny <- length(yrs)
  read_block <- function(r0, nrb) {
    Y <- terra::values(mr[[paste0(yrs, "_", metric)]], row = r0, nrows = nrb, mat = TRUE)
    if (!is.null(sr)) {
      S <- terra::values(sr[[paste0(yrs, "_n")]], row = r0, nrows = nrb, mat = TRUE)
      Y[is.na(S) | S < min_support] <- NA
    }
    D <- matrix(NA_real_, nrow(Y), ny)
    D[, match(dyrs, yrs)] <- terra::values(dr[[as.character(dyrs)]], row = r0, nrows = nrb, mat = TRUE)
    ev <- !is.na(D) & D < 0
    c(list(Y = Y, ev = ev), event_exclusion(Y, ev, D, max_after, recovered))
  }
  # pass 1: the cluster's year values without its event years (the shared weather of each year), so that a
  # pixel's left-out years are replaced by its background line plus that year's cluster anomaly, not
  # simply dropped (dropping the last years of a period changes the slope by the years' weather alone)
  ncl <- max(cl, na.rm = TRUE)
  csum <- matrix(0, ncl + 1, ny); ccnt <- matrix(0, ncl + 1, ny)
  starts <- seq(1, nr, by = rows_per_block)
  for (r0 in starts) {
    nrb <- min(rows_per_block, nr - r0 + 1)
    cells <- (r0 - 1) * nc + seq_len(nrb * nc)
    bl <- read_block(r0, nrb)
    # pixels with any event stay out of the cluster's year values altogether (a lasting deficit after
    # the recovery years would otherwise lower the counterfactual of the others)
    use <- is.finite(bl$Y) & rowSums(bl$ev) == 0 & veg[cells]
    k <- cl[cells]; k[is.na(k)] <- 0L
    pm <- rowSums(ifelse(use, bl$Y, 0)) / pmax(rowSums(use), 1)       # each pixel's own mean: no composition effect
    Yu <- ifelse(use, bl$Y - pm, 0)
    g <- rowsum(Yu, k, reorder = TRUE); gi <- as.integer(rownames(g)) + 1L
    csum[gi, ] <- csum[gi, ] + g
    g <- rowsum(use * 1, k, reorder = TRUE)
    ccnt[gi, ] <- ccnt[gi, ] + g
  }
  cyear <- csum / ccnt
  cyear[ccnt < 10] <- NA
  land_y <- colSums(csum) / colSums(ccnt)
  for (i in seq_len(ncl + 1)) cyear[i, is.na(cyear[i, ])] <- land_y[is.na(cyear[i, ])]
  cyear[is.na(cyear)] <- 0
  sum_all <- sum_bg <- numeric(ny); cnt <- 0
  for (r0 in starts) {
    nrb <- min(rows_per_block, nr - r0 + 1)
    cells <- (r0 - 1) * nc + seq_len(nrb * nc)
    bl <- read_block(r0, nrb); Y <- bl$Y; ev <- bl$ev; ex <- bl$ex; stage <- bl$stage
    k <- cl[cells]; k[is.na(k)] <- 0L
    C <- cyear[k + 1L, , drop = FALSE]
    m_all <- is.finite(Y)
    m_bg <- m_all & !ex
    fa <- ols_rows(Y, m_all, yrs)
    # background: the pixel relative to its cluster's year anomalies over its non-event years (with a level
    # of their own after an event that was not regained), plus the cluster's own slope over all years
    fb <- ols_rows(Y - C, m_bg, yrs, stage)
    b_bg <- fb$b + ols_rows(C, m_all, yrs)$b
    ok <- fa$n >= min_years & fb$n >= min_years & veg[cells]
    ca <- fa$h - fb$h
    eff <- fa$b - b_bg
    none <- rowSums((ex | stage > 0) & m_all) == 0      # no event years: background = observed trend
    b_bg[none] <- fa$b[none]; eff[none] <- 0
    eff_se <- sqrt(fb$s2 * rowSums(ca^2, na.rm = TRUE))
    eff_se[none] <- 0
    o <- cbind(10 * fa$b, 10 * fa$se, 10 * b_bg, 10 * ifelse(none, fa$se, fb$se), 10 * eff, 10 * eff_se, fa$n, rowSums(ev & m_all),
               rowSums(ex & m_all), ifelse(rowSums(ev) > 0, yrs[max.col(ev, ties.method = "first")], NA),
               stage[, ny])
    o[!ok, 1:6] <- NA
    o[!ok & fa$n == 0, 7:11] <- NA
    out[cells, ] <- o
    # landscape series over all fitted pixels: missing years filled by the pixel's own line (as observed:
    # its full-trend line; background: its background line plus the cluster's year values), left-out
    # years on the background line, so that the set of pixels is the same in every year
    full <- ok
    if (any(full)) {
      Ya <- Y[full, , drop = FALSE]
      la <- fa$a[full] + outer(fa$b[full], yrs)
      Ya[!m_all[full, , drop = FALSE]] <- la[!m_all[full, , drop = FALSE]]
      Yb <- Ya
      lb <- fb$a[full] + outer(fb$b[full], yrs) + C[full, , drop = FALSE]
      nb <- (!m_bg[full, , drop = FALSE] | stage[full, , drop = FALSE] > 0) & !none[full]
      Yb[nb] <- lb[nb]
      sum_all <- sum_all + colSums(Ya)
      sum_bg <- sum_bg + colSums(Yb)
      cnt <- cnt + sum(full)
    }
  }
  r <- terra::rast(mr, nlyrs = length(lay))
  names(r) <- lay
  terra::values(r) <- out
  f <- out_path(cube, paste0("event_trends_", var, ".tif"))
  terra::writeRaster(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  # tables: landscape (series) and per cluster (pixel means)
  land <- if (cnt > 0) landscape_event_trend(sum_all / cnt, sum_bg / cnt, yrs) else NULL
  okp <- is.finite(out[, "trend_all"])
  summ <- function(i, level, id) {
    data.frame(level = level, cluster = id, n_px = sum(i),
               trend_all = mean(out[i, "trend_all"]), trend_background = mean(out[i, "trend_background"]),
               event_effect = mean(out[i, "event_effect"]),
               event_share = mean(out[i, "event_effect"]) / mean(out[i, "trend_all"]),
               share_px_with_events = mean(out[i, "n_event_years"] > 0),
               share_px_lasting = mean(out[i, "n_lasting"] > 0),
               share_px_effect_sig = mean(out[i, "n_excluded"] > 0 &
                                         abs(out[i, "event_effect"]) > 2 * out[i, "event_effect_se"], na.rm = TRUE))
  }
  tab <- summ(okp, "pixels", NA)
  for (k in sort(unique(cl[okp & !is.na(cl)]))) tab <- rbind(tab, summ(okp & !is.na(cl) & cl == k, "cluster", k))
  if (!is.null(land)) {
    tab <- rbind(data.frame(level = "landscape", cluster = NA, n_px = cnt, trend_all = land$all, trend_background = land$bg,
                            event_effect = land$eff, event_share = land$eff / land$all,
                            share_px_with_events = mean(out[okp, "n_event_years"] > 0),
                            share_px_lasting = mean(out[okp, "n_lasting"] > 0), share_px_effect_sig = NA),
                 tab)
    tab$trend_all_se <- c(land$all_se, rep(NA, nrow(tab) - 1))
    tab$trend_background_se <- c(land$bg_se, rep(NA, nrow(tab) - 1))
    tab$event_effect_se <- c(land$eff_se, rep(NA, nrow(tab) - 1))
  }
  tab$var <- var; tab$metric <- metric; tab$source <- source
  tab$period_start <- min(yrs); tab$period_end <- max(yrs)
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(x) signif(x, 4))
  write_summary_csv(cube, tab, paste0("event_trends_", var, ".csv"))
  if (!is.null(land)) {
    message(sprintf("%s %s trend %d-%d per decade: %.4f (SE %.4f) = background %.4f (SE %.4f) + events %.4f (SE %.4f); %.0f %% of pixels had an event",
                    var, metric, min(yrs), max(yrs), land$all, land$all_se, land$bg, land$bg_se, land$eff, land$eff_se,
                    100 * tab$share_px_with_events[1]))
  }
  invisible(tab)
}

# Internal: years left out of the background fit (ex): drop years, and after each event the following years
# until the metric has regained `recovered` of the drop below the pre-event level (median of up to 3 earlier
# non-event years), at most max_after years from the event's first year. An event not regained by then is a
# lasting one: the years after it get the next stage number (0 before any such event), on which they have a
# level of their own in the background fit.
event_exclusion <- function(Y, ev, D, max_after = 5, recovered = 0.75) {
  ex <- ev
  stage <- matrix(0L, nrow(Y), ncol(Y))
  if (max_after <= 0) return(list(ex = ex, stage = stage))
  ny <- ncol(Y)
  for (i in which(rowSums(ev) > 0)) {
    y <- Y[i, ]
    dy <- which(ev[i, ])
    first <- dy[1]
    for (q in seq_along(dy)) {
      t <- dy[q]
      if (q > 1 && t - dy[q - 1] > 1 && !all(ex[i, (dy[q - 1] + 1):(t - 1)])) first <- t      # a new event
      if (q < length(dy) && dy[q + 1] == t + 1) next                                       # still down
      prev <- which(seq_len(ny) < first & !ev[i, ] & is.finite(y))
      prev <- utils::tail(prev, 3)
      if (!length(prev)) next
      pre <- stats::median(y[prev])
      thr <- pre + (1 - recovered) * D[i, t]           # D < 0
      k <- t + 1
      back <- FALSE
      while (k <= ny && k - first <= max_after) {
        if (ev[i, k]) break                          # a new drop starts its own run
        if (is.finite(y[k]) && y[k] >= thr) {
          back <- TRUE
          break
        }
        ex[i, k] <- TRUE
        k <- k + 1
      }
      # not regained within max_after years: the rest of the record is the pixel's new level, unless it lies
      # back above the threshold as a whole
      if (!back && k <= ny && !ev[i, k]) {
        rest <- y[k:ny]
        rest <- rest[is.finite(rest) & !ev[i, k:ny]]
        if (length(rest) && stats::median(rest) < thr) stage[i, k:ny] <- stage[i, k:ny] + 1L
      }
    }
  }
  list(ex = ex, stage = stage)
}

# Internal: per row the least-squares line of y on years over the cells where m is TRUE: intercept a (of the
# first stage), slope b (per year), its SE, residual variance s2, number of years n and the slope weights h
# (b = h . y). With `stage` (integer matrix), each stage of a row has its own intercept and all share the
# slope.
ols_rows <- function(Y, m, years, stage = NULL) {
  Tm <- matrix(years, nrow(Y), length(years), byrow = TRUE)
  n <- rowSums(m)
  Y0 <- ifelse(m, Y, 0)
  dt <- dy <- matrix(0, nrow(Y), ncol(Y))
  a0t <- a0y <- numeric(nrow(Y))
  lev <- numeric(nrow(Y))                              # stages with data
  gs <- if (is.null(stage)) 0L else seq(0L, max(stage))
  for (g in gs) {
    mg <- if (is.null(stage)) m else m & stage == g
    ng <- rowSums(mg)
    tb <- rowSums(Tm * mg) / pmax(ng, 1)
    yb <- rowSums(Y0 * mg) / pmax(ng, 1)
    dt <- dt + (Tm - tb) * mg
    dy <- dy + (Y0 - yb) * mg
    lev <- lev + (ng > 0)
    if (g == 0L) {
      a0t <- tb
      a0y <- yb
    }
  }
  sxx <- rowSums(dt^2)
  b <- rowSums(dt * dy) / sxx
  a <- a0y - b * a0t
  s2 <- rowSums((dy - b * dt)^2) / pmax(n - lev - 1, 1)
  h <- dt / sxx
  b[n < 3 | sxx <= 0] <- NA
  list(a = a, b = b, se = sqrt(s2 / sxx), s2 = s2, n = n, h = h)
}

# Internal: landscape trend, background trend and event effect from the landscape-mean series (years as
# units; standard errors widened for the autocorrelation of the residuals), per decade
landscape_event_trend <- function(y_all, y_bg, years) {
  f <- function(y) {
    m <- stats::lm(y ~ years)
    s <- summary(m)$coefficients
    e <- rep(NA_real_, diff(range(years)) + 1)
    e[years - min(years) + 1] <- stats::residuals(m)
    c(10 * s[2, 1], 10 * s[2, 2] * ac_inflation(pooled_ac1(matrix(e, 1))))
  }
  a <- f(y_all); b <- f(y_bg); e <- f(y_all - y_bg)
  list(all = a[1], all_se = a[2], bg = b[1], bg_se = b[2], eff = e[1], eff_se = e[2])
}
