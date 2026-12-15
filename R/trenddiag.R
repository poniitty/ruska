#' Diagnostics of long-term trends against the single-sensor record (Landsat)
#'
#' Model-light checks of a multi-sensor trend analysis, run after [fit_trends()] (or after
#' [sensor_offsets()] alone). They use the kept observations of the peak season (by default the middle
#' third of the season window) as departures from each pixel's stage-1 baseline, summarised per cluster
#' (0 = whole landscape) and season-year by medians:
#'
#' * Within-sensor trends: the trend of each sensor era on its own (TM, ETM+, OLI). No harmonisation is
#'   involved, so a pattern that appears in them is in the data. Short eras swing with decadal
#'   variability, so these are checks, not estimates of the long-term trend.
#' * Residual sensor offsets: per cluster, the sensor offsets left after the harmonisation, from the years
#'   two sensors share (year fixed effects; the harmonised record should give 0). A residual that changes
#'   with the cluster's greenness means the level dependence of the correction is wrong, which feeds a
#'   spurious association between trend and greenness.
#' * The full-period trend of the harmonised series and, where trend_<var>.tif exists, the model's median
#'   pixel trends per cluster, next to the within-sensor trends.
#'
#' Flags (plain-language) mark residual offsets (|z| > 2 at landscape level), a level dependence of the
#' residual offsets across clusters (|z| > 3 and |r| > 0.7: the clusters share scenes and years, so their
#' residuals are not independent and the z values are optimistic), and a full-period trend whose sign none
#' of the significant within-sensor trends shares (the trend would come from the steps between eras).
#'
#' @param cube A cube (see [open_cube()]) or its directory, with sensors.rds.
#' @param vars Indices (default "ndvi").
#' @param season Part of the season window used, as fractions (default the middle third, c(1, 2) / 3).
#' @param min_obs Minimum kept observations per cluster, season-year and sensor (default 20).
#' @param n_rows Rows read for the observation table (default 50; see [sensor_offsets()]).
#' @param write Write trend_diagnostics.json (machine-readable), trend_diagnostics.txt (summary) and CSV
#'   tables into the cube's `diagnostics/` folder (default TRUE).
#' @return Invisibly, a list per variable with `eras` (within-sensor and full-period trends per cluster),
#'   `residual` (residual offsets per cluster and sensor), `level_dependence`, `model` (the model's median
#'   pixel trends per cluster, if available) and `flags`.
#' @export
trend_diagnostics <- function(cube, vars = "ndvi", season = c(1, 2) / 3, min_obs = 20, n_rows = 50, write = TRUE) {
  cube <- open_cube(cube)
  so <- sensor_table(cube)
  if (is.null(so)) stop("trend_diagnostics() needs a multi-sensor cube with sensors.rds", call. = FALSE)
  sd <- sensor_data(cube, vars = vars, n_rows = n_rows, illumination = TRUE)
  d <- sd$d
  w <- sd$window
  lim <- w[1] + diff(w) * season
  d <- d[d$s >= lim[1] & d$s <= lim[2], , drop = FALSE]
  ref <- if (is.null(so$reference)) "OLI" else so$reference
  out <- list()
  for (v in intersect(vars, sd$vars)) {
    # harmonised departures: the correction at each observation (its sensor, level, season position, sun)
    il <- list(dsun = d$dsun * 10, sec = d$sec + sd$x_site, dcosi = matrix(d$dcosi, 1),
               ddark = if (!is.null(d$ddark)) matrix(d$ddark, 1),
               ci = if (isTRUE(so$terrain) && !is.null(d$ci)) matrix(d$ci, 1),
               nir = if (!is.null(d$nir)) matrix(d$nir, 1))
    off <- sensor_correction(so, v, d$sensor, matrix(d$level, 1), il, cols = d$scene)
    corr <- d[[v]] - (if (is.null(off)) 0 else off[1, ])
    tp <- typical_peak_by_cell(cube, v)
    dd <- data.frame(raw = d[[v]], corr = corr, cluster = d$cluster, year = d$year, sensor = d$sensor,
                     tpeak = if (is.null(tp)) NA_real_ else tp[d$cell], level = d$level)
    dd <- rbind(dd, transform(dd, cluster = 0L))
    cy <- stats::aggregate(cbind(raw, corr) ~ cluster + year + sensor, dd, stats::median)
    cy$n <- stats::aggregate(raw ~ cluster + year + sensor, dd, length)$raw
    cy <- cy[cy$n >= min_obs, , drop = FALSE]
    clinfo <- stats::aggregate(cbind(tpeak, level) ~ cluster, dd, stats::median, na.action = stats::na.pass)
    eras <- diag_eras(cy)
    res <- diag_residual(cy, ref)
    ldep <- diag_level_dependence(res, clinfo)
    model <- diag_model_trends(cube, v)
    flags <- diag_flags(eras, res, ldep)
    out[[v]] <- list(eras = merge(eras, clinfo, by = "cluster", all.x = TRUE),
                     residual = merge(res, clinfo, by = "cluster", all.x = TRUE),
                     level_dependence = ldep, model = model, flags = flags,
                     settings = list(season = season, window = lim, min_obs = min_obs, reference = ref,
                                     corrected_with = if (!is.null(so$version)) paste0("sensors.rds version ", so$version) else "sensors.rds"))
  }
  class(out) <- "ruska_trend_diagnostics"
  if (write) {
    dir <- file.path(cube$dir, "diagnostics")
    dir.create(dir, showWarnings = FALSE)
    for (v in names(out)) {
      utils::write.csv(out[[v]]$eras, file.path(dir, paste0("trend_eras_", v, ".csv")), row.names = FALSE)
      utils::write.csv(out[[v]]$residual, file.path(dir, paste0("residual_offsets_", v, ".csv")), row.names = FALSE)
    }
    writeLines(to_json(c(list(site = cube$site, created = format(Sys.time())), unclass(out))),
               file.path(dir, "trend_diagnostics.json"))
    writeLines(utils::capture.output(print(out)), file.path(dir, "trend_diagnostics.txt"))
  }
  invisible(out)
}

#' @export
print.ruska_trend_diagnostics <- function(x, ...) {
  for (v in names(x)) {
    e <- x[[v]]
    cat("Trend diagnostics,", v, "(peak season, cluster-year medians; trends per decade)\n")
    land <- e$eras[e$eras$cluster == 0, , drop = FALSE]
    cat("\nLandscape trends by sensor era (no harmonisation) and of the harmonised full record:\n")
    print(format(land[, intersect(c("series", "years", "first", "last", "slope", "se"), names(land))], digits = 3),
          row.names = FALSE)
    cat("\nResidual sensor offsets after harmonisation (shared years; should be ~0):\n")
    r <- e$residual
    print(format(r[r$cluster == 0, intersect(c("sensor", "offset", "se", "z", "years"), names(r))], digits = 3),
          row.names = FALSE)
    if (!is.null(e$level_dependence)) {
      cat("\nResidual offsets across clusters vs cluster greenness (slope per unit typical peak):\n")
      print(format(e$level_dependence, digits = 3), row.names = FALSE)
    }
    if (!is.null(e$model)) {
      cat("\nModel median pixel trends per cluster:\n")
      print(format(e$model, digits = 3), row.names = FALSE)
    }
    cat("\nFlags:", if (length(e$flags)) "" else "none", "\n")
    for (f in e$flags) cat(" -", f, "\n")
    cat("\n")
  }
  invisible(x)
}

# Internal: per cluster the trends (per decade) of each sensor era on its own (raw departures) and of the
# harmonised record over all years
diag_eras <- function(cy) {
  fit <- function(x, y) {
    if (length(unique(x$year)) < 5) return(NULL)
    f <- stats::lm(y ~ I((x$year - 2000) / 10), weights = sqrt(x$n))
    co <- summary(f)$coef
    data.frame(years = length(unique(x$year)), first = min(x$year), last = max(x$year), slope = co[2, 1], se = co[2, 2])
  }
  out <- list()
  for (cl in sort(unique(cy$cluster))) {
    x <- cy[cy$cluster == cl, , drop = FALSE]
    for (s in sort(unique(x$sensor))) {
      xs <- x[x$sensor == s, , drop = FALSE]
      r <- fit(xs, xs$raw)
      if (!is.null(r)) out[[length(out) + 1]] <- data.frame(cluster = cl, series = s, r)
    }
    # harmonised: one value per year (observation-weighted mean over sensors)
    ya <- stats::aggregate(cbind(cn = corr * n, n) ~ year, x, sum)
    ya$corr <- ya$cn / ya$n
    r <- fit(ya, ya$corr)
    if (!is.null(r)) out[[length(out) + 1]] <- data.frame(cluster = cl, series = "harmonised", r)
  }
  do.call(rbind, out)
}

# Internal: per cluster the sensor offsets left after the harmonisation, against the reference sensor, from
# the shared years (cluster-year-sensor medians, year fixed effects, weights sqrt(n))
diag_residual <- function(cy, ref) {
  out <- list()
  for (cl in sort(unique(cy$cluster))) {
    x <- cy[cy$cluster == cl, , drop = FALSE]
    if (!(ref %in% x$sensor) || length(unique(x$sensor)) < 2) next
    x$sensor <- stats::relevel(factor(x$sensor), ref)
    yrs_multi <- names(which(table(x$year) > 1))
    if (!length(yrs_multi)) next
    f <- tryCatch(stats::lm(corr ~ factor(year) + sensor, x, weights = sqrt(n)), error = function(e) NULL)
    if (is.null(f)) next
    co <- summary(f)$coef
    for (s in setdiff(levels(x$sensor), ref)) {
      nm <- paste0("sensor", s)
      if (!nm %in% rownames(co)) next
      sh <- length(intersect(x$year[x$sensor == s], x$year[x$sensor != s]))
      out[[length(out) + 1]] <- data.frame(cluster = cl, sensor = s, offset = co[nm, 1], se = co[nm, 2],
                                           z = co[nm, 1] / co[nm, 2], years = sh)
    }
  }
  if (!length(out)) return(data.frame(cluster = integer(0), sensor = character(0), offset = numeric(0),
                                      se = numeric(0), z = numeric(0), years = integer(0)))
  do.call(rbind, out)
}

# Internal: per sensor, the regression of the clusters' residual offsets on their typical peak (weights
# 1 / se^2): a slope means the level dependence of the correction is off
diag_level_dependence <- function(res, clinfo) {
  r <- merge(res[res$cluster > 0, , drop = FALSE], clinfo, by = "cluster")
  out <- list()
  for (s in unique(r$sensor)) {
    x <- r[r$sensor == s & is.finite(r$tpeak) & is.finite(r$se) & r$se > 0, , drop = FALSE]
    if (nrow(x) < 4 || stats::sd(x$tpeak) == 0) next
    f <- stats::lm(offset ~ tpeak, x, weights = 1 / se^2)
    co <- summary(f)$coef
    out[[length(out) + 1]] <- data.frame(sensor = s, clusters = nrow(x), slope = co[2, 1], se = co[2, 2],
                                         z = co[2, 1] / co[2, 2], r = stats::cor(x$offset, x$tpeak))
  }
  if (length(out)) do.call(rbind, out) else NULL
}

# Internal: median pixel trends per cluster (and landscape) from trend_<var>.tif, if it exists
diag_model_trends <- function(cube, v) {
  f <- file.path(cube$dir, paste0("trend_", v, ".tif"))
  cf <- file.path(cube$dir, "cluster.tif")
  if (!file.exists(f) || !file.exists(cf)) return(NULL)
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  keep <- intersect(c("peak_trend", "mean_trend", "amplitude_rel_trend", "spring_shift_trend", "autumn_shift_trend"), names(r))
  m <- terra::values(r[[keep]])
  cl <- terra::values(terra::rast(cf)[[1]])[, 1]
  ok <- is.finite(cl) & cl > 0 & is.finite(m[, 1])
  if (!any(ok)) return(NULL)
  agg <- function(idx) apply(m[idx, , drop = FALSE], 2, stats::median, na.rm = TRUE)
  out <- rbind(c(cluster = 0, n = sum(ok), agg(ok)),
               do.call(rbind, lapply(sort(unique(cl[ok])), function(k) c(cluster = k, n = sum(ok & cl == k), agg(ok & cl == k)))))
  as.data.frame(out)
}

# Internal: plain-language flags
diag_flags <- function(eras, res, ldep) {
  fl <- character(0)
  r0 <- res[res$cluster == 0, , drop = FALSE]
  for (i in seq_len(nrow(r0))) if (is.finite(r0$z[i]) && abs(r0$z[i]) > 2)
    fl <- c(fl, sprintf("Residual %s offset %+.3f (z %.1f, %d shared years): the harmonisation does not remove the sensor difference here",
                        r0$sensor[i], r0$offset[i], r0$z[i], r0$years[i]))
  if (!is.null(ldep)) for (i in seq_len(nrow(ldep))) if (is.finite(ldep$z[i]) && abs(ldep$z[i]) > 3 && abs(ldep$r[i]) > 0.7)
    fl <- c(fl, sprintf("Residual %s offsets change with cluster greenness (slope %+.3f per unit peak NDVI, z %.1f): the level dependence of the correction is off, and trends may follow greenness spuriously",
                        ldep$sensor[i], ldep$slope[i], ldep$z[i]))
  for (cl in sort(unique(eras$cluster))) {
    e <- eras[eras$cluster == cl, , drop = FALSE]
    h <- e[e$series == "harmonised", , drop = FALSE]
    w <- e[e$series != "harmonised" & abs(e$slope / e$se) > 2, , drop = FALSE]
    if (nrow(h) && nrow(w) && abs(h$slope / h$se) > 2 && all(sign(w$slope) != sign(h$slope)))
      fl <- c(fl, sprintf("Cluster %d: harmonised trend %+.3f per decade has the opposite sign of every significant within-sensor trend: it comes from the steps between eras",
                          cl, h$slope))
  }
  fl
}

# Internal: the typical (stage-1 baseline) peak of variable v in the season window per cell, from
# trend_<var>.tif if present, else NULL
typical_peak_by_cell <- function(cube, v) {
  f <- file.path(cube$dir, paste0("trend_", v, ".tif"))
  if (!file.exists(f)) f <- file.path(cube$dir, "trend_ndvi.tif")
  if (!file.exists(f)) return(NULL)
  r <- tryCatch(terra::rast(f), error = function(e) NULL)
  if (is.null(r) || !"typical_peak" %in% names(r)) return(NULL)
  terra::values(r[["typical_peak"]])[, 1]
}

# Internal: a minimal JSON writer for nested lists, data frames (arrays of records), vectors and scalars
to_json <- function(x, indent = 0) {
  pad <- strrep("  ", indent)
  pad1 <- strrep("  ", indent + 1)
  esc <- function(s) paste0("\"", gsub("[\u0001-\u001f]", " ", gsub("\"", "\\\\\"", gsub("\\\\", "\\\\\\\\", s))), "\"")
  atom <- function(v) {
    if (is.null(v) || length(v) == 0) return("null")
    if (is.factor(v)) v <- as.character(v)
    if (is.logical(v)) return(ifelse(is.na(v), "null", ifelse(v, "true", "false")))
    if (is.numeric(v)) return(ifelse(is.finite(v), format(signif(v, 6), scientific = FALSE, trim = TRUE), "null"))
    ifelse(is.na(v), "null", esc(as.character(v)))
  }
  if (is.null(x)) return("null")
  if (is.data.frame(x)) {
    if (!nrow(x)) return("[]")
    rows <- vapply(seq_len(nrow(x)), function(i)
      paste0(pad1, "{", paste0(esc(names(x)), ": ", vapply(x, function(col) atom(col[i]), ""), collapse = ", "), "}"), "")
    return(paste0("[\n", paste(rows, collapse = ",\n"), "\n", pad, "]"))
  }
  if (is.list(x)) {
    if (!length(x)) return("[]")
    nm <- names(x)
    items <- vapply(seq_along(x), function(i) to_json(x[[i]], indent + 1), "")
    if (is.null(nm) || all(nm == "")) return(paste0("[\n", paste0(pad1, items, collapse = ",\n"), "\n", pad, "]"))
    return(paste0("{\n", paste0(pad1, esc(nm), ": ", items, collapse = ",\n"), "\n", pad, "}"))
  }
  a <- atom(x)
  if (length(x) == 1 && is.null(names(x))) return(a)
  if (!is.null(names(x))) return(paste0("{", paste0(esc(names(x)), ": ", a, collapse = ", "), "}"))
  paste0("[", paste(a, collapse = ", "), "]")
}
