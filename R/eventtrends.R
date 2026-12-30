#' How much of a trend comes from browning events
#'
#' Splits each pixel's trend into a background trend and the part that its browning events add to it. The full
#' trend is the least-squares slope of the pixel's yearly metric ([fit_pixels()], e.g. the season mean NDVI) over
#' the trend period ([trend_period()]), every season-year with equal weight. The background trend is the slope of
#' the same series with all years from the pixel's first event on replaced by its course without the event. The
#' event effect is the difference (negative: the events pull the trend down): the drop itself, the regrowth
#' and whatever is left of the loss.
#'
#' **Events** are the drop years of the relative-change maps of [annual_drops()], i.e. drops relative to the rest of
#' the landscape. A bad year of the whole landscape is no event: no undisturbed pixel would tell the course
#' without it, and it belongs to the scatter of the years. For the same reason pixels with an event get no
#' result where nearly their whole cluster was hit (fewer than 10 pixels, or 5 %, without an event).
#'
#' **The course without the event** is the course of the cluster (the year values of its pixels without events:
#' the shared weather and change) plus the pixel's own level and slope relative to it. The level comes from the
#' undisturbed years before the first event (at least `min_before`), the slope from these and from the
#' years more than `max_after` after the last drop, on a level of their own (after the regrowth). A pixel has few
#' such years, so the own slope is drawn towards the cluster's by the weight of its evidence, t^2 / (t^2 + se^2):
#' se is its standard error, t the spread of the true own slopes in the cluster (from the pixels without events).
#'
#' No rule decides when a pixel has recovered: every departure after the first drop counts for the event,
#' in either direction, also one with another cause. (Counting a pixel as recovered once three quarters of the
#' drop were back, as ruska did up to 0.0.4, booked the rest of the loss to the background. In a long record this rest is most
#' of the effect: an event in the middle hardly bends a linear trend, but a lasting step there does.)
#'
#' The standard errors combine the scatter of the years around the expected course (that of the cluster's
#' pixels without events, widened for the lag-1 correlation of the years) with the spread of the own slopes. Events
#' planted in the real series of 3000 Kilpisjarvi pixels (nine kinds: early, late, passing, staying) were
#' found without bias (at most 0.0002 NDVI per decade, error per pixel 0.002-0.003), and 1.96 standard errors held
#' the truth in 89-97 % of the pixels.
#'
#' The landscape values come from the landscape-mean series of all fitted pixels, once as observed and once with
#' the years since the events replaced. Years a pixel lacks are filled alike in both (by its own line or, where
#' it had an event, by its course without the event, after the last drop at the level found since). The errors of
#' the two trends come from the scatter of the series about its line (years as units, so landscape-wide year
#' anomalies are in it; widened for their lag-1 correlation), the error of the effect from the year-to-year
#' scatter that the event pixels share before their events. These yearly-metric slopes are close to, but not the
#' same as, [fit_trends()]' trends (no typical-curve model, no priors); compare the two only through the event
#' share.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory; [fit_pixels()], [relative_change()] and
#'   [annual_drops()] (with the same `var`) must have run.
#' @param var Index (default "ndvi").
#' @param metric Yearly metric of [fit_pixels()] (default "mean"; "peak" works too).
#' @param max_after Years after an event's last drop in which regrowth can bend the pixel's course: they do not
#'   inform its own slope (default 5).
#' @param min_support Kept observations a season-year needs in the window to count (default 2).
#' @param min_years Fewest years of a pixel's trend (default 8).
#' @param min_before Fewest undisturbed years before a pixel's first event (default 3).
#' @param year_range Optional c(first, last) season-year; default the period of [trend_period()].
#' @param rows_per_block Rows processed at a time (default 40).
#' @param source Only "relchange"; "anomaly" (up to ruska 0.0.4) gives a message and no result.
#' @return Invisibly, the table. Writes `results/event_trends_<var>.tif` and `summary/event_trends_<var>.csv`
#'   (landscape and per cluster: trends, event effect, event share, share of pixels with events, period). Layers
#'   (per decade, index units): `trend_all`, `trend_background`, `event_effect` with their `_se`; `n_years`,
#'   `n_event_years` (drop years), `n_excluded` (years with data from the first drop on), `first_event`;
#'   `legacy`, `legacy_se`: the mean departure from the course without the event in the years after the last
#'   drop (index units; negative: not all of the loss has been regained).
#' @examples
#' \dontrun{
#' # after fit_pixels() and annual_drops()
#' et <- event_trends(cube)
#' et[et$level == "landscape", c("trend_all", "trend_background", "event_effect", "event_share")]
#' }
#' @export
event_trends <- function(cube, var = "ndvi", metric = "mean", max_after = 5, min_support = 2, min_years = 8,
                         min_before = 3, year_range = NULL, rows_per_block = 40, source = "relchange") {
  if (!identical(source, "relchange")) {
    message("No event trends for source = \"", source, "\": bad years of the whole landscape leave no undisturbed pixels to compare with")
    return(invisible(NULL))
  }
  cube <- open_cube(cube)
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
           "event_effect_se", "n_years", "n_event_years", "n_excluded", "first_event", "legacy", "legacy_se")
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
    list(Y = Y, ev = !is.na(D) & D < 0)
  }
  # pass 1: the cluster's year values (the shared weather and change) from its pixels without any event: one with
  # a loss that stays would lower the expected course of the others
  ncl <- max(cl, na.rm = TRUE)
  csum <- matrix(0, ncl + 1, ny); ccnt <- matrix(0, ncl + 1, ny)
  starts <- seq(1, nr, by = rows_per_block)
  for (r0 in starts) {
    nrb <- min(rows_per_block, nr - r0 + 1)
    cells <- (r0 - 1) * nc + seq_len(nrb * nc)
    bl <- read_block(r0, nrb)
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
  # pass 2: how the pixels without events depart from their cluster: scatter of the years, spread of the slopes
  dep <- matrix(0, ncl + 1, 4); npx <- numeric(ncl + 1); res <- list()
  keep <- max(1, ceiling(nr * nc / 20000))
  for (r0 in starts) {
    nrb <- min(rows_per_block, nr - r0 + 1)
    cells <- (r0 - 1) * nc + seq_len(nrb * nc)
    bl <- read_block(r0, nrb)
    k <- cl[cells]; k[is.na(k)] <- 0L
    N <- bl$Y - cyear[k + 1L, , drop = FALSE]
    f <- ols_rows(N, is.finite(N), yrs)
    fit <- veg[cells] & f$n >= min_years & is.finite(f$b)
    npx <- npx + tabulate(k[fit] + 1L, ncl + 1)
    i <- which(fit & rowSums(bl$ev) == 0)
    if (!length(i)) next
    g <- rowsum(cbind(f$b[i]^2, f$se[i]^2, f$s2[i], 1), k[i])
    dep[as.integer(rownames(g)) + 1L, ] <- dep[as.integer(rownames(g)) + 1L, ] + g
    i <- i[cells[i] %% keep == 0]
    e <- matrix(NA_real_, length(i), diff(range(yrs)) + 1)
    e[, yrs - min(yrs) + 1] <- N[i, , drop = FALSE] - f$a[i] - outer(f$b[i], yrs)
    res[[length(res) + 1]] <- e
  }
  cs <- cluster_scatter(dep, if (length(res)) pooled_ac1(do.call(rbind, res)) else 0)
  control <- dep[, 4] >= pmax(10, 0.05 * npx)           # enough pixels without an event to tell the cluster's course
  # pass 3: the pixels
  sum_all <- sum_bg <- numeric(ny); cnt <- 0
  H <- (yrs - mean(yrs)) / sum((yrs - mean(yrs))^2)      # the landscape series has a value in every year
  shared <- list(w = numeric(ny), r = numeric(ny), n = numeric(ny))
  for (r0 in starts) {
    nrb <- min(rows_per_block, nr - r0 + 1)
    cells <- (r0 - 1) * nc + seq_len(nrb * nc)
    bl <- read_block(r0, nrb); Y <- bl$Y; ev <- bl$ev
    k <- cl[cells]; k[is.na(k)] <- 0L
    C <- cyear[k + 1L, , drop = FALSE]
    has <- is.finite(Y)
    fa <- ols_rows(Y, has, yrs)
    x <- event_course(Y - C, ev, yrs, max_after, cs$s2[k + 1L], cs$t2[k + 1L])
    hit <- x$hit
    ok <- fa$n >= min_years & (!hit | (x$n0 >= min_before & control[k + 1L])) & veg[cells]
    # effect: what the years since the first drop, against the course without the event, add to the slope
    h <- ifelse(has, fa$h, 0)
    dev <- ifelse(has, Y - C - x$own, 0)
    eff <- rowSums(h * x$since * dev)
    we <- x$weights(h * x$since)
    eff_se <- sqrt(x$s2 * rowSums(we$g^2) + we$left)
    bg_se <- ifelse(hit, sqrt(x$s2 * rowSums((h - we$g)^2) + we$left + ols_rows(C, has, yrs)$se^2), fa$se)
    # what is left of the loss after the last drop
    late <- has & x$late
    nl <- rowSums(late)
    leg <- ifelse(nl > 0, rowSums(late * dev) / pmax(nl, 1), NA)
    wl <- x$weights(late / pmax(nl, 1))
    leg_se <- ifelse(nl > 0, sqrt(x$s2 * rowSums(wl$g^2) + wl$left), NA)
    o <- cbind(10 * fa$b, 10 * fa$se, 10 * (fa$b - eff), 10 * bg_se, 10 * eff, 10 * eff_se, fa$n, rowSums(ev),
               rowSums(x$since & has), ifelse(hit, yrs[x$first], NA), leg, leg_se)
    o[!ok, c(1:6, 11:12)] <- NA
    o[!ok & fa$n == 0, 7:10] <- NA
    out[cells, ] <- o
    # landscape series over all fitted pixels, once as observed and once with the years since the events on the
    # course without them. The set of pixels must be the same in every year, so years without data are filled
    # alike in both: by the pixel's own line or, where it had an event, by its course without the event (after
    # the last drop at the level found since)
    if (any(ok)) {
      P <- (C + x$own)[ok, , drop = FALSE]
      Ya <- Y[ok, , drop = FALSE]
      fill <- fa$a[ok] + outer(fa$b[ok], yrs)
      E <- hit[ok]
      fill[E, ] <- (P + x$late[ok, , drop = FALSE] * ifelse(is.na(leg), 0, leg)[ok])[E, ]
      Ya[!has[ok, ]] <- fill[!has[ok, ]]
      Yb <- Ya
      Yb[x$since[ok, ]] <- P[x$since[ok, ]]
      sum_all <- sum_all + colSums(Ya)
      sum_bg <- sum_bg + colSums(Yb)
      cnt <- cnt + sum(ok)
      i <- which(ok & hit)
      if (length(i)) {
        g <- x$weights(matrix(H, nrow(Y), ny, byrow = TRUE) * x$since * has)$g
        shared$w <- shared$w + colSums(g[i, , drop = FALSE])
        shared$r <- shared$r + colSums((dev * x$und)[i, , drop = FALSE])
        shared$n <- shared$n + colSums(x$und[i, , drop = FALSE])
      }
    }
  }
  r <- terra::rast(mr, nlyrs = length(lay))
  names(r) <- lay
  terra::values(r) <- out
  f <- out_path(cube, paste0("event_trends_", var, ".tif"))
  terra::writeRaster(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  # tables: landscape (series) and per cluster (pixel means)
  lost <- sum(npx[!control] - dep[!control, 4]) / max(sum(npx), 1)
  if (lost > 0.01) {
    message(sprintf("%.0f %% of the pixels left out: nearly all pixels of their cluster had an event, so none shows its course without it",
                    100 * lost))
  }
  shared$w <- shared$w / max(cnt, 1)
  land <- if (cnt > 0) landscape_event_trend(sum_all / cnt, sum_bg / cnt, yrs, shared) else NULL
  okp <- is.finite(out[, "trend_all"])
  low <- function(i) mean((out[i, "legacy"] < -2 * out[i, "legacy_se"]) %in% TRUE)
  left <- function(i) if (any(is.finite(out[i, "legacy"]))) mean(out[i, "legacy"], na.rm = TRUE) else NA
  summ <- function(i, level, id) {
    data.frame(level = level, cluster = id, n_px = sum(i),
               trend_all = mean(out[i, "trend_all"]), trend_background = mean(out[i, "trend_background"]),
               event_effect = mean(out[i, "event_effect"]),
               event_share = mean(out[i, "event_effect"]) / mean(out[i, "trend_all"]),
               share_px_with_events = mean(out[i, "n_event_years"] > 0),
               share_px_legacy = low(i), legacy = left(i),
               share_px_effect_sig = mean(out[i, "n_excluded"] > 0 &
                                         abs(out[i, "event_effect"]) > 2 * out[i, "event_effect_se"], na.rm = TRUE))
  }
  tab <- summ(okp, "pixels", NA)
  for (k in sort(unique(cl[okp & !is.na(cl)]))) tab <- rbind(tab, summ(okp & !is.na(cl) & cl == k, "cluster", k))
  if (!is.null(land)) {
    tab <- rbind(data.frame(level = "landscape", cluster = NA, n_px = cnt, trend_all = land$all, trend_background = land$bg,
                            event_effect = land$eff, event_share = land$eff / land$all,
                            share_px_with_events = mean(out[okp, "n_event_years"] > 0),
                            share_px_legacy = low(okp), legacy = left(okp), share_px_effect_sig = NA),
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

# Internal: per pixel (row) the course without its events, relative to its cluster. N: yearly values minus the
# cluster's year values; ev: drop years; s2, t2: variance of the years around a line and of the true own slopes in
# the pixel's cluster (cluster_scatter()). Returns hit (has an event), first (column of the first drop), since / late
# (years from the first drop on / after the last one), und (undisturbed years with data) and their number n0, own
# (the pixel's own level and slope relative to the cluster, for every year), s2, and weights(a): for a sum over the
# years of a x (value - course), the weights g of the years' scatter in it (through the values, the level and the
# slope) and the variance `left` from the part of the own slope that was drawn away.
event_course <- function(N, ev, yrs, max_after, s2, t2) {
  Tm <- matrix(yrs, nrow(N), length(yrs), byrow = TRUE)
  has <- is.finite(N)
  hit <- rowSums(ev) > 0
  first <- max.col(ev, ties.method = "first"); last <- max.col(ev, ties.method = "last")
  since <- hit & Tm >= yrs[first]
  late <- hit & Tm > yrs[last]
  und <- has & !since
  far <- has & hit & Tm > yrs[last] + max_after
  f <- ols_rows(N, und | far, yrs, far * 1L)
  kk <- ifelse((und | far) & is.finite(f$h), f$h, 0)
  w <- t2 / (t2 + s2 * rowSums(kk^2))
  w[!is.finite(w) | !is.finite(f$b)] <- 0
  n0 <- rowSums(und)
  dt <- Tm - rowSums(Tm * und) / pmax(n0, 1)
  own <- rowSums(ifelse(und, N, 0)) / pmax(n0, 1) + ifelse(w > 0, w * f$b, 0) * dt
  weights <- function(a) {
    q <- rowSums(a * dt)
    list(g = a - und * (rowSums(a) / pmax(n0, 1)) - kk * (q * w), left = (q * (1 - w))^2 * t2)
  }
  list(hit = hit, first = first, since = since, late = late, und = und, n0 = n0, own = own, s2 = s2, weights = weights)
}

# Internal: per cluster the variance of a pixel's years around its line relative to the cluster (s2) and of the
# pixels' true own slopes (t2, by moments), from the sums over the pixels without events (columns: squared slope,
# its squared standard error, residual variance, number of pixels). Both allow for the lag-1 correlation ac of the
# years; clusters with fewer than `min_px` pixels take the values of all pixels.
cluster_scatter <- function(sums, ac = 0, min_px = 100) {
  f2 <- ac_inflation(ac)^2
  v <- function(x) if (x[4] > 0) c(f2 * x[3], max(0, x[1] - f2 * x[2])) / x[4] else c(0, 0)
  out <- t(apply(sums, 1, v))
  few <- sums[, 4] < min_px
  out[few, ] <- rep(v(colSums(sums)), each = sum(few))
  list(s2 = out[, 1], t2 = out[, 2])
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

# Internal: landscape trend, background trend and event effect from the landscape-mean series, per decade. The
# errors of the two trends come from the scatter of the series (years as units; widened for the autocorrelation
# of the residuals). The error of the effect comes from the scatter that the event pixels share: `shared` has per
# year the sum of their departures from the expected course before their events (r) with the number of pixels (n),
# and the weight of a shared departure in the landscape's effect (w).
landscape_event_trend <- function(y_all, y_bg, years, shared) {
  span <- function(v) {
    e <- rep(NA_real_, diff(range(years)) + 1)
    e[years - min(years) + 1] <- v
    matrix(e, 1)
  }
  f <- function(y) {
    m <- stats::lm(y ~ years)
    s <- summary(m)$coefficients
    c(10 * s[2, 1], 10 * s[2, 2] * ac_inflation(pooled_ac1(span(stats::residuals(m)))))
  }
  a <- f(y_all); b <- f(y_bg)
  few <- shared$n < max(1, min(10, max(shared$n) / 2))
  v <- ifelse(few, NA, shared$r / pmax(shared$n, 1))
  se <- if (all(shared$w == 0)) 0 else if (sum(!few) < 4) NA else
    10 * sqrt(sum(v^2, na.rm = TRUE) / (sum(!few) - 2) * sum(shared$w^2)) * ac_inflation(pooled_ac1(span(v)))
  list(all = a[1], all_se = a[2], bg = b[1], bg_se = b[2], eff = a[1] - b[1], eff_se = se)
}
