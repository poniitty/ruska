#' Robust (Theil-Sen) trends of yearly metrics
#'
#' The model trends of [fit_trends()] are linear changes of the pixel's seasonal curve fitted to all
#' observations (with robust observation weights and equal weight per year): a year with an outbreak, a
#' drought or a snow-rich summer pulls them like any other year. This function gives the robust
#' alternative common in the literature: per pixel the Theil-Sen slope (median of all pairwise slopes
#' between years; Sen 1968) of yearly metrics, with its rank-based 95 % interval and the Mann-Kendall z.
#' A few unusual years barely move it, so it describes the typical increase or decrease.
#'
#' The yearly metrics come from [fit_pixels()] (metrics_<var>.tif: season mean, peak, ... per
#' season-year), so run that first, e.g. `fit_pixels(cube, vars = "ndvi", n_draws = 0)`. Years with fewer
#' than `min_support` kept observations in the season window (support.tif) are left out, because their
#' yearly curves lean on the cluster priors. The season mean is also given as the integral over the
#' season window (index x days, the "large integral"). With `snow = TRUE` and snow.tif from
#' [snow_dates()], the melt-out day gets its Sen slope too (years where melt-out was bracketed).
#'
#' Intervals and z assume independent years, but green and brown years often come in runs. Both are
#' therefore widened for the lag-1 autocorrelation of the detrended yearly values, one value per metric
#' estimated over a sample of the site's pixels (a single pixel's 30-40 years cannot tell it).
#'
#' @param cube A ruska cube.
#' @param vars Indices (default "ndvi").
#' @param metrics Yearly metrics (default season mean and peak).
#' @param min_support Minimum kept observations in the season window for a year to count (default 3).
#' @param min_years Minimum years per pixel (default 10).
#' @param year_range c(first, last) season-year; `NULL` (default) the period of [trend_period()], as in
#'   [fit_trends()] (if none qualifies, nothing is written); `"all"` every season-year.
#' @param snow Also the melt-out day from snow.tif (default TRUE when it exists).
#' @param rows_per_block Rows read at a time.
#' @return Invisibly, the paths of sen_<var>.tif (and sen_melt.tif). Layers per metric: `<metric>_sen`
#'   (per decade), `_sen_lo`, `_sen_hi` (95 %), `_mk_z`, `_n_years`.
#' @examples
#' \dontrun{
#' fit_pixels(cube, n_draws = 10)
#' sen_trends(cube)
#' }
#' @export
sen_trends <- function(cube, vars = "ndvi", metrics = c("mean", "peak"), min_support = 3, min_years = 10,
                       year_range = NULL, snow = file.exists(ruska_file(cube, "snow.tif")),
                       rows_per_block = 20) {
  cube <- open_cube(cube)
  pr <- readRDS(file.path(cube$dir, "priors.rds"))
  if (identical(year_range, "all")) {
    year_range <- NULL
  } else if (is.null(year_range)) {
    tp <- trend_period(cube)
    if (!tp$ok) {
      message("No Theil-Sen trends (", tp$reason, ")")
      return(invisible(character(0)))
    }
    year_range <- c(tp$start, tp$end)
  }
  win_days <- diff(pr$axis$window) + 1
  sup <- terra::rast(ruska_file(cube, "support.tif"))
  sy <- as.integer(sub("_n$", "", names(sup)))
  files <- character(0)
  run <- function(src, lay_of, years, ok_of, out_file, mets, scale) {
    lnames <- as.vector(t(outer(mets, c("sen", "sen_lo", "sen_hi", "mk_z", "n_years"), paste, sep = "_")))
    out <- terra::rast(src, nlyrs = length(lnames))
    names(out) <- lnames
    terra::writeStart(out, out_file, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
    nr <- terra::nrow(src)
    rd <- function(m, r0, nrb, okm) {
      sl <- src[[lay_of(m)]]
      terra::readStart(sl); on.exit(terra::readStop(sl))
      y <- terra::readValues(sl, row = r0, nrows = nrb, mat = TRUE) * scale[[m]]
      y[!okm] <- NA
      y
    }
    # lag-1 autocorrelation of the detrended yearly values, over up to 10 rows across the site
    smp <- unique(round(seq(1, nr, length.out = min(10, nr))))
    oks <- lapply(smp, function(r) ok_of(r, 1))
    ac <- vapply(mets, function(m) {
      y <- do.call(rbind, lapply(seq_along(smp), function(q) rd(m, smp[q], 1, oks[[q]])))
      pooled_ac1(detrended_years(y, years, min_years))
    }, numeric(1))
    if (any(ac > 0.05)) message("Lag-1 autocorrelation of the yearly values (intervals and z widened): ",
                                paste(mets, round(ac, 2), collapse = ", "))
    for (r0 in seq(1, nr, by = rows_per_block)) {
      nrb <- min(rows_per_block, nr - r0 + 1)
      okm <- ok_of(r0, nrb)
      res <- lapply(mets, function(m) sen_rows(rd(m, r0, nrb, okm), years, min_years, ac[[m]]))
      terra::writeValues(out, do.call(cbind, res), r0, nrb)
    }
    terra::writeStop(out)
    out_file
  }
  for (v in vars) {
    mf <- ruska_file(cube, paste0("metrics_", v, ".tif"))
    if (!file.exists(mf)) stop("metrics_", v, ".tif not found: run fit_pixels(cube, vars = \"", v, "\") first", call. = FALSE)
    mr <- terra::rast(mf)
    yrs <- sort(unique(as.integer(sub("_mean$", "", grep("^[0-9]{4}_mean$", names(mr), value = TRUE)))))
    yrs <- intersect(yrs, sy)
    if (!is.null(year_range)) yrs <- yrs[yrs >= year_range[1] & yrs <= year_range[2]]
    lay <- function(m) paste0(yrs, "_", m)
    mets <- c(metrics, if ("mean" %in% metrics) "integral")
    lay_of <- function(m) lay(if (m == "integral") "mean" else m)
    scale <- stats::setNames(as.list(ifelse(mets == "integral", win_days, 1)), mets)
    sup_y <- sup[[paste0(yrs, "_n")]]
    ok_of <- function(r0, nrb) {
      terra::readStart(sup_y); on.exit(terra::readStop(sup_y))
      x <- terra::readValues(sup_y, row = r0, nrows = nrb, mat = TRUE)
      !is.na(x) & x >= min_support
    }
    files <- c(files, run(mr, lay_of, yrs, ok_of, out_path(cube, paste0("sen_", v, ".tif")), mets, scale))
  }
  sf <- ruska_file(cube, "snow.tif")
  if (isTRUE(snow) && file.exists(sf)) {
    sr <- terra::rast(sf)
    yrs <- sort(as.integer(sub("_melt_doy$", "", grep("^[0-9]{4}_melt_doy$", names(sr), value = TRUE))))
    if (!is.null(year_range)) yrs <- yrs[yrs >= year_range[1] & yrs <= year_range[2]]
    ok_of <- function(r0, nrb) {
      fr <- sr[[paste0(yrs, "_melt_flag")]]
      terra::readStart(fr); on.exit(terra::readStop(fr))
      f <- terra::readValues(fr, row = r0, nrows = nrb, mat = TRUE)
      !is.na(f) & f == 0
    }
    files <- c(files, run(sr, function(m) paste0(yrs, "_melt_doy"), yrs, ok_of, out_path(cube, "sen_melt.tif"),
                          "melt", list(melt = 1)))
  }
  message("Robust trends written: ", paste(basename(files), collapse = ", "))
  invisible(files)
}

# Internal: yearly values minus each row's least-squares line, with a column for every year from the first to
# the last (for the autocorrelation); rows with fewer than min_years values left out
detrended_years <- function(y, years, min_years = 10) {
  m <- is.finite(y)
  y <- y[rowSums(m) >= min_years, , drop = FALSE]
  m <- is.finite(y)
  e <- matrix(NA_real_, nrow(y), diff(range(years)) + 1)
  if (!nrow(y)) return(e)
  f <- ols_rows(y, m, years)
  e[, years - min(years) + 1] <- ifelse(m, y - f$a - outer(f$b, years), NA)
  e
}

# Internal: Theil-Sen slope per decade, its 95 % rank interval and the Mann-Kendall z for every row of y
# (pixels x years; NA = year left out); both widened for the lag-1 autocorrelation `ac` of the yearly values
sen_rows <- function(y, years, min_years = 10, ac = 0) {
  n <- nrow(y)
  out <- matrix(NA_real_, n, 5)
  ij <- which(upper.tri(diag(length(years))), arr.ind = TRUE)
  dt <- years[ij[, 2]] - years[ij[, 1]]
  ny <- rowSums(is.finite(y))
  use <- which(ny >= min_years)
  if (!length(use)) return(out)
  for (b in split(use, ceiling(seq_along(use) / 2000))) {
    d <- y[b, ij[, 2], drop = FALSE] - y[b, ij[, 1], drop = FALSE]
    sl <- sweep(d, 2, dt, "/")
    s_mk <- rowSums(sign(d), na.rm = TRUE)
    nn <- ny[b]
    v_mk <- nn * (nn - 1) * (2 * nn + 5) / 18 * ac_inflation(ac)^2
    z <- (s_mk - sign(s_mk)) / sqrt(v_mk)
    cc <- 1.96 * sqrt(v_mk)
    res <- t(vapply(seq_along(b), function(k) {
      s <- sort(sl[k, ])
      N <- length(s)
      lo <- max(1, floor((N - cc[k]) / 2))
      hi <- min(N, ceiling((N + cc[k]) / 2) + 1)
      c(stats::median(s), s[lo], s[hi])
    }, numeric(3)))
    out[b, ] <- cbind(res * 10, z, nn)
  }
  out
}
