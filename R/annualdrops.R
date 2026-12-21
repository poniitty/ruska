#' Annual maps of significant drops
#'
#' Marks, for every season-year, the pixels whose index was significantly lower than expected, and sums
#' their area. Three definitions, each answering its own question:
#'
#' * `"relchange"` (default; needs [relative_change()]): the year's departure from the pixel's own
#'   smooth multi-year path, after the landscape-wide year effects (weather, sensor) are removed by the
#'   scene terms. A local, transient drop: outbreaks, browning, disturbance that the pixel recovers from
#'   or that starts a new level (the step is then also in `break_*`). Long-term trends do not count, and
#'   a drop shared by the whole landscape does not either.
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
#' A pixel-year is tested when it has data (for `"relchange"` and `"anomaly"` at least `min_obs` kept
#' observations); it is a drop when its z value is below `-z` and the drop is at least `min_drop` index
#' units.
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
#' @param years Season-years to map (default all).
#' @param suffix Suffix of the [relative_change()] run to read (default "").
#' @param plot Write figures (default TRUE).
#' @param max_maps Most years shown in the map figure (default 12; those with the largest area).
#' @return Invisibly, the table per season-year: `season_year`, `source`, `var`, `n_tested`, `n_drop`,
#'   `share` (of the tested pixels), `area_ha`, `tested_ha`, `median_drop` and `p10_drop` (index units,
#'   negative), `median_z`. Writes `results/drops_<source>_<var>.tif` (one layer per season-year: the drop
#'   in index units where significant, 0 where tested and not, NA where not tested),
#'   `summary/drop_area_<source>_<var>.csv` and, with `plot`, `figures/drop_area_<source>_<var>.png` (area
#'   per year) and `figures/drop_maps_<source>_<var>.png` (maps of the years with the largest area).
#' @export
annual_drops <- function(cube, var = "ndvi", source = c("relchange", "anomaly", "abrupt"), z = 3,
                         min_drop = 0.03, metric = "mean", min_obs = 2, years = NULL, suffix = "", plot = TRUE,
                         max_maps = 12) {
  cube <- open_cube(cube)
  source <- match.arg(source)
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
  if (!is.null(years)) yrs <- intersect(yrs, years)
  if (!length(yrs)) stop("no season-years to map", call. = FALSE)
  tmpl <- r[[1]]
  cell_ha <- if (terra::is.lonlat(tmpl)) {
    terra::values(terra::cellSize(tmpl, unit = "ha"), mat = FALSE)
  } else {
    rep(prod(terra::res(tmpl)) / 1e4, terra::ncell(tmpl))
  }
  out <- matrix(NA_real_, terra::ncell(tmpl), length(yrs), dimnames = list(NULL, as.character(yrs)))
  tab <- vector("list", length(yrs))
  for (i in seq_along(yrs)) {
    y <- yrs[i]
    if (source == "relchange") {
      g <- get(y)
      v <- terra::values(r[[c(g$d, g$z, g$n)]])
      d <- v[, 1]
      zz <- v[, 2]
      tested <- is.finite(d) & is.finite(zz) & is.finite(v[, 3]) & v[, 3] >= min_obs
    } else if (source == "anomaly") {
      yy <- paste0(y, "_", metric)
      d <- terra::values(r[[yy]], mat = FALSE) - terra::values(r[[tm]], mat = FALSE)
      se <- terra::values(u[[paste0(yy, "_se")]], mat = FALSE)
      sn <- paste0(y, "_n")
      n <- if (sn %in% names(s)) terra::values(s[[sn]], mat = FALSE) else rep(Inf, length(d))
      zz <- d / se
      tested <- is.finite(d) & is.finite(zz) & se > 0 & is.finite(n) & n >= min_obs
    } else {
      v <- terra::values(r[[paste0(y, c("_drop_n", "_drop_size"))]])
      tested <- is.finite(v[, 1])
      d <- ifelse(v[, 1] > 0, v[, 2], 0)
      zz <- ifelse(v[, 1] > 0, -Inf, 0)
    }
    hit <- tested & zz < -z & d <= -min_drop
    if (source == "abrupt") hit <- tested & v[, 1] > 0
    o <- rep(NA_real_, length(d))
    o[tested] <- 0
    o[hit] <- d[hit]
    out[, i] <- o
    dh <- d[hit]
    tab[[i]] <- data.frame(season_year = y, source = source, var = var, n_tested = sum(tested), n_drop = sum(hit),
                           share = if (any(tested)) round(mean(hit[tested]), 5) else NA_real_,
                           area_ha = round(sum(cell_ha[hit]), 2), tested_ha = round(sum(cell_ha[tested]), 1),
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
  graphics::barplot(sh, names.arg = tab$season_year, col = "firebrick", border = NA, ylim = c(0, ymax),
                    ylab = "% of tested pixels (n.d.: hardly any data)",
                    main = paste0("Pixels with a significant ", var, " drop (", tab$source[1], ")"), cex.main = 1)
  graphics::abline(h = 1, lty = 2, col = "grey40")
  if (length(nd)) {
    bx <- graphics::barplot(sh, plot = FALSE)
    graphics::text(bx[nd], 0.02 * ymax, "n.d.", srt = 90, adj = 0, cex = 0.55, col = "grey45", xpd = TRUE)
  }
  if (!any(tab$n_drop > 0)) graphics::mtext("no drops in any season-year", side = 3, line = -2, col = "grey30")
  graphics::par(op)
  grDevices::dev.off()
  sel <- utils::head(order(-tab$area_ha), max_maps)
  sel <- sort(sel[tab$area_ha[sel] > 0])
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
