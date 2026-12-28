#' Annual maps of significant drops
#'
#' Marks, for every season-year, the pixels whose index was significantly lower than expected, and sums
#' their area. Three definitions, each answering its own question:
#'
#' * `"relchange"` (default; needs [relative_change()]): the year's position within the landscape (the
#'   landscape-wide year effects of weather and sensor are removed by the scene terms) against the
#'   pixel's own level in the years before. A local drop: outbreaks, browning, disturbance. Slow changes do
#'   not count (the level follows them), and a drop shared by the whole landscape does not either.
#' * `"anomaly"` (needs [fit_pixels()] with `n_draws` > 0): the year's metric (default the season mean)
#'   against the pixel's typical value, in the pixel's own standard errors. An absolute drop, so a dry
#'   year that hits the whole landscape counts, and so does the low end of a long-term trend (with a 40-year
#'   Landsat record the early years of a greening pixel look low). The SEs leave out the shared
#'   cluster-year uncertainty (see `fit_pixels()`), so landscape-wide low years pass the test in most
#'   pixels. With Landsat the timing model reads much of a drop after the peak as an early autumn (synthetic
#'   defoliation: season-mean drop -0.03 here vs -0.13 in `"relchange"`).
#' * `"abrupt"` (needs [fit_pixels()]): the within-season drops of `drops.tif` (a run of low observations
#'   after normal ones, which does not recover). Strict: with Landsat's few observations per season it
#'   finds little, and damage before the peak is not an abrupt drop by design.
#'
#' The level before (`baseline = "before"`): a random-walk level with the yearly variation estimated by
#' [relative_change()], filtered forward through the years, so that a year is judged by nothing that
#' comes after it. In a drop year the level stays where it was, so the years that follow are still compared
#' with the state before the event and count as drop years until the pixel is back (or no longer
#' significantly below). After `hold_years` such years the low level is taken as the pixel's new level.
#' The first `min_before` observed years of a pixel cannot be judged. Until 2026-12-24 drops were departures
#' from the smooth path through all years (`baseline = "smooth"`). That path follows a drop that lasts, so
#' only drops with a quick recovery were found: in simulations with a drop of 7 standard errors, all of those
#' that were gone after a year or two, 9 % of those that recovered over a decade and none of those that did
#' not recover; against the years before, all of them, at a similar rate of false alarms (0.03 against
#' 0.02 % of the pixel-years). At Kilpisjarvi (Landsat) 13 % of the pixels fell in 2004 and 5 % in 2013, while
#' rises of the same size (`share_rise`) stayed below 0.8 % in every year.
#'
#' A pixel-year is tested when it has data (for `"relchange"` and `"anomaly"` at least `min_obs` kept
#' observations); it is a drop when its z value is below `-z` and the drop is at least `min_drop` index
#' units.
#'
#' With `spatial` (default), pixel-years below `min_obs` (Landsat 7's scan-line gaps after 2003, cloud
#' edges) are judged with their neighbours: their own anomaly, if any, is combined with the precision-weighted
#' mean anomaly of the well-observed pixels of the same cluster within `radius` pixels (empirical Bayes; the
#' prior's width is the real variation between neighbours, estimated per year from the well-observed pixels).
#' Only the measurement part of the uncertainty is pooled, so the test still compares the drop with normal
#' year-to-year variation. Pixels without any observation get the neighbours' value and its uncertainty.
#' Well-observed pixels keep their own test, so the edges of a drop patch are not smeared. The basis of every
#' pixel-year is in `drops_<source>_<var>_basis.tif` (0 own observations, 1 pooled with fewer than `min_obs`,
#' 2 neighbours only) and the pooled area in the table.
#'
#' @param cube A `ruska_cube` or its directory.
#' @param var Index (default "ndvi").
#' @param source "relchange", "anomaly" or "abrupt" (see above).
#' @param z Significance threshold in standard errors (default 3, one-sided). On a synthetic Landsat
#'   site without events (`"relchange"`) 0.2 % of the pixels per year passed it, 1.2 % passed z 2; the
#'   planted defoliation was found equally at both.
#' @param min_drop Smallest drop counted, in index units (default 0.03; with the `z` test this keeps
#'   tiny but precise departures of well-observed pixels out).
#' @param metric For `"anomaly"`: the yearly metric of [fit_pixels()] (default "mean"; "peak" also has SEs).
#' @param min_obs Fewest observations (effective, for `"relchange"`; kept in the season window, for
#'   `"anomaly"`) for a pixel-year to be tested (default 2). The effective count of `"relchange"` is
#'   lowered by its robust annual means when a drop splits the season into a normal and a low half
#'   (synthetic defoliation: 2.6 effective vs 5.4 for undamaged birch), so 3 missed a quarter of them.
#' @param spatial Judge pixel-years below `min_obs` with their neighbours (see above; not for `"abrupt"`).
#' @param radius,min_neighbours Neighbourhood in pixels (default 3, i.e. 7 x 7) and the fewest well-observed
#'   neighbours of the same cluster needed.
#' @param baseline For `"relchange"`: compare a year with the pixel's level in the years `"before"` it (default)
#'   or with its `"smooth"` path through all years (see above).
#' @param min_before Observed years a pixel needs before its first test (default 3; `baseline = "before"`).
#' @param hold_years Drop years after which a low level counts as the pixel's new level (default 5).
#' @param years Season-years to map (default all).
#' @param suffix Suffix of the [relative_change()] run to read (default "").
#' @param plot Write figures (default TRUE).
#' @param max_maps Most years shown in the map figure (default 12; those with the largest area).
#' @return Invisibly, the table per season-year: `season_year`, `source`, `var`, `n_tested`, `n_drop`,
#'   `share` (of the tested pixels), `area_ha`, `tested_ha`, `area_ha_pooled` (of `area_ha`, from pixels
#'   judged with their neighbours), `n_pooled`, `n_new` and `area_new_ha` (pixels whose event starts in that
#'   year; the others were already down), `n_rise` and `share_rise` (pixels as far above their level by the
#'   same rule: about the rate of false alarms, because abrupt rises are rare), `median_drop` and `p10_drop` (index units, negative),
#'   `median_z`. Writes `results/drops_<source>_<var>.tif` (one layer per season-year: the drop
#'   in index units where significant, 0 where tested and not, NA where not tested),
#'   `summary/drop_area_<source>_<var>.csv` and, with `plot`, `figures/drop_area_<source>_<var>.png` (area
#'   per year) and `figures/drop_maps_<source>_<var>.png` (maps of the years with the largest area).
#' @examples
#' \dontrun{
#' relative_change(cube)                     # for source = "relchange"
#' d <- annual_drops(cube)
#' fit_pixels(cube, n_draws = 10)            # for source = "anomaly"
#' annual_drops(cube, source = "anomaly")
#' }
#' @export
annual_drops <- function(cube, var = "ndvi", source = c("relchange", "anomaly", "abrupt"), z = 3,
                         min_drop = 0.03, metric = "mean", min_obs = 2, spatial = TRUE, radius = 3, min_neighbours = 5,
                         baseline = c("before", "smooth"), min_before = 3, hold_years = 5,
                         years = NULL, suffix = "", plot = TRUE, max_maps = 12) {
  cube <- open_cube(cube)
  source <- match.arg(source)
  baseline <- match.arg(baseline)
  forward <- source == "relchange" && baseline == "before"
  need <- function(f, how) {
    p <- ruska_file(cube, f)
    if (!file.exists(p)) stop(f, " not found: run ", how, " first", call. = FALSE)
    terra::rast(p)
  }
  if (source == "relchange") {
    r <- need(paste0("relchange_", var, suffix, "_years.tif"), "relative_change()")
    nm <- names(r)
    yrs <- as.integer(sub("_anom$", "", grep("^[0-9]{4}_anom$", nm, value = TRUE)))
    if (!any(grepl("^[0-9]{4}_anom_z$", nm))) {
      stop("relchange_", var, suffix, "_years.tif has no _anom_z layers (made by an older ruska): rerun ",
           "relative_change()", call. = FALSE)
    }
    get <- function(y) list(d = paste0(y, "_anom"), z = paste0(y, "_anom_z"), n = paste0(y, "_n"))
    # the year-anomaly variance in the relchange SEs: real variation, so it is not pooled (see spatial)
    rcs <- tryCatch(readRDS(ruska_file(cube, paste0("relchange", suffix, ".rds"))), error = function(e) NULL)
    eta2 <- if (!is.null(rcs$eta) && var %in% names(rcs$eta)) rcs$eta[[var]]^2 else 0
    tau <- if (!is.null(rcs$tau) && var %in% names(rcs$tau)) rcs$tau[[var]] else NA_real_
    if (forward && !is.finite(tau)) {
      stop("relchange", suffix, ".rds with the yearly variation of ", var, " not found: rerun relative_change()", call. = FALSE)
    }
  } else if (source == "anomaly") {
    r <- need(paste0("metrics_", var, ".tif"), "fit_pixels()")
    u <- need(paste0("uncertainty_", var, ".tif"), "fit_pixels(n_draws = 10)")
    s <- need("support.tif", "fit_pixels()")
    tm <- paste0("typical_", metric)
    if (!tm %in% names(r)) stop("metrics_", var, ".tif has no ", tm, call. = FALSE)
    yrs <- as.integer(sub(paste0("_", metric, "_se$"), "",
                          grep(paste0("^[0-9]{4}_", metric, "_se$"), names(u), value = TRUE)))
    if (!length(yrs)) stop("uncertainty_", var, ".tif has no ", metric, " SEs (fit_pixels(n_draws > 0))", call. = FALSE)
  } else {
    r <- need("drops.tif", "fit_pixels()")
    yrs <- as.integer(sub("_drop_n$", "", grep("^[0-9]{4}_drop_n$", names(r), value = TRUE)))
  }
  if (source != "relchange") eta2 <- 0
  spatial <- isTRUE(spatial) && source != "abrupt"
  cl <- NULL
  if (spatial) {
    cf <- ruska_file(cube, "cluster.tif")
    if (file.exists(cf)) cl <- terra::values(terra::rast(cf), mat = FALSE)
  }
  all_yrs <- sort(yrs)
  if (!is.null(years)) yrs <- intersect(yrs, years)
  if (!length(yrs)) stop("no season-years to map", call. = FALSE)
  yrs <- sort(yrs)
  tmpl <- r[[1]]
  cell_ha <- if (terra::is.lonlat(tmpl)) {
    terra::values(terra::cellSize(tmpl, unit = "ha"), mat = FALSE)
  } else {
    rep(prod(terra::res(tmpl)) / 1e4, terra::ncell(tmpl))
  }
  out <- matrix(NA_real_, terra::ncell(tmpl), length(yrs), dimnames = list(NULL, as.character(yrs)))
  basis <- out
  tab <- vector("list", length(yrs))
  # with the level of the years before, the filter runs through every year, mapped or not
  if (forward) st <- drops_start(terra::ncell(tmpl))
  in_event <- rep(FALSE, terra::ncell(tmpl))
  for (y in if (forward) all_yrs[all_yrs <= max(yrs)] else yrs) {
    i <- match(y, yrs)
    if (forward) {
      v <- terra::values(r[[paste0(y, c("_rel", "_se", "_anom", "_anom_z", "_n"))]])
      m <- v[, 1] + v[, 3]
      n <- v[, 5]
      # variance of the year's value: relative_change() wrote anom_z = anom / sqrt(variance + se^2)
      R <- (v[, 3] / v[, 4])^2 - v[, 2]^2
      R[!is.finite(R) & is.finite(m)] <- stats::median(R[is.finite(R)])
      R <- pmax(R, eta2, 1e-8)
      st$P <- st$P + tau^2
      ready <- st$k >= min_before
      d <- ifelse(ready, m - st$a, NA_real_)
      se <- sqrt(st$P + R)
      zz <- d / se
      tested <- is.finite(zz) & is.finite(n) & n >= min_obs
    } else if (source == "relchange") {
      g <- get(y)
      v <- terra::values(r[[c(g$d, g$z, g$n)]])
      d <- v[, 1]
      zz <- v[, 2]
      n <- v[, 3]
      se <- abs(d / zz)
      tested <- is.finite(d) & is.finite(zz) & is.finite(n) & n >= min_obs
    } else if (source == "anomaly") {
      yy <- paste0(y, "_", metric)
      d <- terra::values(r[[yy]], mat = FALSE) - terra::values(r[[tm]], mat = FALSE)
      se <- terra::values(u[[paste0(yy, "_se")]], mat = FALSE)
      sn <- paste0(y, "_n")
      n <- if (sn %in% names(s)) terra::values(s[[sn]], mat = FALSE) else rep(Inf, length(d))
      zz <- d / se
      tested <- is.finite(d) & is.finite(zz) & se > 0 & is.finite(n) & n >= min_obs
      d[!is.finite(se) | se <= 0] <- NA
    } else {
      v <- terra::values(r[[paste0(y, c("_drop_n", "_drop_size"))]])
      tested <- is.finite(v[, 1])
      d <- ifelse(v[, 1] > 0, v[, 2], 0)
      zz <- ifelse(v[, 1] > 0, -Inf, 0)
    }
    bs <- rep(NA_real_, length(d))
    bs[tested] <- 0
    if (spatial) {
      sp <- pool_neighbours(d, se, n, tested, eta2, nrow = terra::nrow(tmpl), ncol = terra::ncol(tmpl), cl = cl,
                            radius = radius, min_nb = min_neighbours)
      j <- which(!tested & is.finite(sp$m))
      d[j] <- sp$m[j]
      zz[j] <- sp$z[j]
      bs[j] <- ifelse(is.finite(n[j]) & n[j] > 0, 1, 2)
      tested[j] <- TRUE
    }
    hit <- tested & zz < -z & d <= -min_drop
    if (source == "abrupt") hit <- tested & v[, 1] > 0
    # the same rule upwards: in years without events about the rate of false alarms
    rise <- tested & zz > z & d >= min_drop
    if (forward) st <- drops_update(st, m, R, hit, tested, hold_years = hold_years)
    new <- hit & !in_event
    in_event[hit] <- TRUE
    in_event[tested & !hit] <- FALSE
    if (is.na(i)) next
    o <- rep(NA_real_, length(d))
    o[tested] <- 0
    o[hit] <- d[hit]
    out[, i] <- o
    basis[, i] <- bs
    dh <- d[hit]
    tab[[i]] <- data.frame(season_year = y, source = source, var = var, n_tested = sum(tested), n_drop = sum(hit),
                           share = if (any(tested)) round(mean(hit[tested]), 5) else NA_real_,
                           area_ha = round(sum(cell_ha[hit]), 2), tested_ha = round(sum(cell_ha[tested]), 1),
                           area_ha_pooled = round(sum(cell_ha[hit & bs %in% 1:2]), 2),
                           n_pooled = sum(tested & bs %in% 1:2), n_new = sum(new),
                           area_new_ha = round(sum(cell_ha[new]), 2), n_rise = sum(rise),
                           share_rise = if (any(tested) && source != "abrupt") round(mean(rise[tested]), 5) else NA_real_,
                           median_drop = if (length(dh)) round(stats::median(dh), 4) else NA_real_,
                           p10_drop = if (length(dh)) round(stats::quantile(dh, 0.1, names = FALSE), 4) else NA_real_,
                           median_z = if (length(dh) && source != "abrupt") round(stats::median(zz[hit]), 2) else NA_real_)
  }
  tab <- do.call(rbind, tab)
  rr <- terra::rast(tmpl, nlyrs = length(yrs))
  terra::values(rr) <- out
  names(rr) <- as.character(yrs)
  sfx <- paste0(source, "_", var, suffix)
  terra::writeRaster(rr, out_path(cube, paste0("drops_", sfx, ".tif"), result_where(suffix)), overwrite = TRUE,
                     datatype = "FLT4S", gdal = result_gdal())
  if (spatial) {
    rb <- terra::rast(tmpl, nlyrs = length(yrs))
    terra::values(rb) <- basis
    names(rb) <- as.character(yrs)
    terra::writeRaster(rb, out_path(cube, paste0("drops_", sfx, "_basis.tif"), result_where(suffix)), overwrite = TRUE,
                       datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE")
  }
  write_summary_csv(cube, tab, paste0("drop_area_", sfx, ".csv"))
  if (plot) drops_plot(cube, rr, tab, sfx, var, max_maps)
  big <- tab[is.finite(tab$share) & tab$share > 0.01, ]
  message(sprintf("Significant %s drops (%s, z < -%g, >= %g): %d of %d season-years with > 1 %% of the pixels%s",
                  var, source, z, min_drop, nrow(big), nrow(tab),
                  if (nrow(big)) paste0(": ", paste0(big$season_year, " (", round(100 * big$share, 1), " %, ",
                                                    round(big$area_ha), " ha)", collapse = ", ")) else ""))
  invisible(tab)
}

# Internal: figures of annual_drops(): area per season-year, and maps of the years with the largest area
drops_plot <- function(cube, rr, tab, sfx, var, max_maps = 12) {
  f <- out_path(cube, paste0("drop_area_", sfx, ".png"), "figures")
  grDevices::png(f, width = 9, height = 4, units = "in", res = 150)
  op <- graphics::par(mar = c(3, 4.5, 2.5, 1), las = 1)
  sh <- 100 * tab$share
  # season-years with (almost) no tested pixels: their share is noise, and no bar would read as "no drop"
  nd <- which(tab$n_tested < 0.05 * max(tab$n_tested, 1))
  sh[!is.finite(sh) | seq_along(sh) %in% nd] <- 0
  ymax <- max(1.2, sh * 1.1)
  # events that started in the year (dark) and pixels still down from an earlier year (light)
  sn <- if (is.null(tab$n_new)) sh else sh * ifelse(tab$n_drop > 0, tab$n_new / pmax(tab$n_drop, 1), 0)
  graphics::barplot(rbind(sn, sh - sn), names.arg = tab$season_year, col = c("firebrick", "#e8a99a"), border = NA, ylim = c(0, ymax),
                    ylab = "% of tested pixels (n.d.: hardly any data)",
                    main = paste0("Pixels with a significant ", var, " drop (", tab$source[1], ")"), cex.main = 1)
  graphics::abline(h = 1, lty = 2, col = "grey40")
  if (any(sh > sn)) graphics::legend("topright", c("started this year", "still down from an earlier year"), bty = "n", border = NA,
                                     fill = c("firebrick", "#e8a99a"), cex = 0.8)
  if (length(nd)) {
    bx <- graphics::barplot(sh, plot = FALSE)
    graphics::text(bx[nd], 0.02 * ymax, "n.d.", srt = 90, adj = 0, cex = 0.55, col = "grey45", xpd = TRUE)
  }
  if (!any(tab$n_drop > 0)) graphics::mtext("no drops in any season-year", side = 3, line = -2, col = "grey30")
  graphics::par(op)
  grDevices::dev.off()
  by <- if (is.null(tab$area_new_ha)) tab$area_ha else tab$area_new_ha       # the years with the largest new events
  sel <- utils::head(order(-by), max_maps)
  sel <- sort(sel[by[sel] > 0])
  if (!length(sel)) return(invisible(NULL))
  nc <- min(4, length(sel))
  nr <- ceiling(length(sel) / nc)
  f <- out_path(cube, paste0("drop_maps_", sfx, ".png"), "figures")
  grDevices::png(f, width = 3.2 * nc, height = 3 * nr + 0.3, units = "in", res = 150)
  op <- graphics::par(mfrow = c(nr, nc), mar = c(1, 1, 2, 3.5))
  dv <- terra::values(rr[[sel]])
  lo <- min(stats::quantile(dv[is.finite(dv) & dv < 0], 0.05, names = FALSE), -0.05)
  cols <- c(grDevices::hcl.colors(20, "Reds 3"), "grey90")
  for (i in sel) {
    x <- terra::clamp(rr[[i]], lower = lo, values = TRUE)
    terra::plot(x, range = c(lo, 0), col = cols, axes = FALSE, legend = i == sel[length(sel)],
                main = paste0(tab$season_year[i], ": ", round(tab$area_ha[i]), " ha (", round(100 * tab$share[i], 1), " %)"),
                cex.main = 0.9, colNA = "white")
  }
  graphics::par(op)
  grDevices::dev.off()
  invisible(NULL)
}

# Internal: the forward filter behind annual_drops(baseline = "before"): every pixel's level a with its
# variance P (a random walk: the caller adds tau^2 per year), the observed years k that made it, and, while
# the pixel is down, the number of drop years (held) and their weighted sum (hs, hw)
drops_start <- function(np) {
  list(a = rep(NA_real_, np), P = rep(NA_real_, np), k = numeric(np), held = numeric(np), hs = numeric(np),
       hw = numeric(np))
}

# Internal: take one year into the filter. m: the pixels' values of the year (NA: none), R: their variance,
# hit: drop this year, tested: whether the year could be judged. A drop leaves the level as it was; other
# years update it, odd ones with less weight (Student t, nu, as in relative_change()), except years of a
# pixel that is down which could not be judged. After hold_years drop years the mean of these years becomes
# the level.
drops_update <- function(st, m, R, hit, tested = rep(TRUE, length(m)), nu = 4, hold_years = 5) {
  obs <- is.finite(m) & is.finite(R) & R > 0
  new <- which(obs & is.na(st$a))
  up <- which(obs & !is.na(st$a) & !hit & (tested | st$held == 0))
  st$a[new] <- m[new]
  st$P[new] <- R[new]
  st$k[new] <- 1
  if (length(up)) {
    lam <- (nu + 1) / (nu + (m[up] - st$a[up])^2 / (st$P[up] + R[up]))
    K <- st$P[up] / (st$P[up] + R[up] / lam)
    st$a[up] <- st$a[up] + K * (m[up] - st$a[up])
    st$P[up] <- (1 - K) * st$P[up]
    st$k[up] <- st$k[up] + 1
    st$held[up] <- st$hs[up] <- st$hw[up] <- 0
  }
  h <- which(hit & obs)
  st$held[h] <- st$held[h] + 1
  st$hs[h] <- st$hs[h] + m[h] / R[h]
  st$hw[h] <- st$hw[h] + 1 / R[h]
  low <- which(st$held >= hold_years)
  st$a[low] <- st$hs[low] / st$hw[low]
  st$P[low] <- 1 / st$hw[low]
  st$held[low] <- st$hs[low] <- st$hw[low] <- 0
  st
}

# Internal: for pixels without enough observations of their own, combine their own anomaly (if any) with
# the precision-weighted mean anomaly of neighbours of the same cluster within `radius` px that have enough
# observations (empirical Bayes). Only the measurement part of the SEs is pooled; the year-anomaly variance
# eta2 (real variation between years) stays in the test. The prior's width is the real variation between
# neighbours: the robust spread of (pixel - neighbour mean) among well-observed pixels, minus their
# measurement variance, at least the median measurement variance (with a quarter of it, pixels judged by
# their neighbours were flagged 7 x as often as well-observed ones in quiet years at Kilpisjarvi; with the
# full median as often). Returns the posterior mean
# and z per pixel (NA where fewer than `min_nb` neighbours).
pool_neighbours <- function(d, se, n, tested, eta2, nrow, ncol, cl = NULL, radius = 3, min_nb = 5,
                            tau_floor = 1) {
  N <- length(d)
  mv <- pmax(se^2 - eta2, 1e-10)
  ok <- tested & is.finite(d) & is.finite(mv)
  w <- ifelse(ok, 1 / mv, 0)
  wd <- ifelse(ok, w * d, 0)
  sw <- swd <- cnt <- numeric(N)
  rr <- (seq_len(N) - 1) %/% ncol + 1
  cc <- (seq_len(N) - 1) %% ncol + 1
  for (dy in -radius:radius) for (dx in -radius:radius) {
    if (dx == 0 && dy == 0) next
    r2 <- rr + dy; c2 <- cc + dx
    inb <- r2 >= 1 & r2 <= nrow & c2 >= 1 & c2 <= ncol
    i <- which(inb)
    j <- (r2[i] - 1) * ncol + c2[i]
    same <- if (is.null(cl)) rep(TRUE, length(i)) else (!is.na(cl[i]) & !is.na(cl[j]) & cl[i] == cl[j])
    i <- i[same]; j <- j[same]
    sw[i] <- sw[i] + w[j]
    swd[i] <- swd[i] + wd[j]
    cnt[i] <- cnt[i] + ok[j]
  }
  has <- cnt >= min_nb & sw > 0
  nb <- ifelse(has, swd / pmax(sw, 1e-300), NA_real_)
  vnb <- ifelse(has, 1 / pmax(sw, 1e-300), NA_real_)
  ref <- ok & has
  tau2 <- if (sum(ref) >= 50) {
    rdev <- d[ref] - nb[ref]
    stats::mad(rdev)^2 - stats::median(mv[ref] + vnb[ref])          # mad() is on the scale of an SD
  } else NA_real_
  floor <- tau_floor * stats::median(mv[ok])
  if (!is.finite(tau2) || tau2 < floor) tau2 <- floor
  P <- tau2 + vnb
  own <- is.finite(d) & is.finite(mv) & !(tested)
  m <- v <- rep(NA_real_, N)
  a <- has & own
  m[a] <- (d[a] / mv[a] + nb[a] / P[a]) / (1 / mv[a] + 1 / P[a])
  v[a] <- 1 / (1 / mv[a] + 1 / P[a])
  b <- has & !tested & !own
  m[b] <- nb[b]
  v[b] <- P[b]
  list(m = m, z = m / sqrt(v + eta2), tau = sqrt(tau2))
}
