#' Model-free check of the sensor offsets with near-simultaneous scene pairs
#'
#' Scenes of two sensor classes taken within `max_days` of each other (at high latitude adjacent paths
#' overlap, so Landsat 7 and 8, or 5 and 7, often see a site a day apart; Landsat 7 and 8 were also flown in
#' tandem in spring 2013) see nearly the same surface. For every such pair in the season window, the
#' pixels kept by the screening in both scenes give the direct difference of the two sensors, after the
#' change of each pixel's stage-1 baseline between the two dates is removed (phenology over 1-2 days). This
#' needs no model of years, trends or clusters, so it is an independent check of [sensor_offsets()]: the
#' pair differences are set against the differences that the fitted harmonisation predicts for the same
#' observations (sensor offsets at their levels and dates, minus the illumination terms of both scenes).
#' Pairs, not pixels, are the units: each pair's median is one value.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [sensor_offsets()].
#' @param vars Indices (default "ndvi" and "nirv").
#' @param max_days Largest time between the scenes of a pair (default 1).
#' @param min_pixels Smallest number of pixels kept in both scenes (default 500).
#' @return A list of class ruska_sensor_pairs: `pairs` (one row per pair and index: dates, sensors, days apart,
#'   pixels, median level, observed median difference after the baseline change, predicted median difference)
#'   and `summary` (per sensor combination and index: number of pairs, mean observed and predicted differences,
#'   the standard error of the observed mean over pairs, and z = (observed - predicted) / SE).
#' @examples
#' \dontrun{
#' sensor_offsets(cube)
#' chk <- sensor_pairs(cube, max_days = 3)
#' chk$summary
#' }
#' @export
sensor_pairs <- function(cube, vars = c("ndvi", "nirv"), max_days = 1, min_pixels = 500) {
  cube <- open_cube(cube)
  so <- sensor_table(cube)
  if (is.null(so)) stop("Run sensor_offsets() first", call. = FALSE)
  ss <- read_screening(cube)
  vars <- intersect(vars, ss$fit_vars)
  sc <- cube$scenes
  sens <- sensor_class(sc)
  ax <- season_axis(cube)
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  dt <- as.numeric(as.Date(sc$date))
  idx <- which(inwin & sc$valid_fraction > 0)
  pr <- list()
  for (a in idx) for (b in idx) {
    if (b <= a || sens[a] == sens[b] || abs(dt[a] - dt[b]) > max_days) next
    pr[[length(pr) + 1]] <- c(a, b)
  }
  if (!length(pr)) stop("No scene pairs of different sensors within ", max_days, " d", call. = FALSE)
  pr <- do.call(rbind, pr)
  # order each pair so that the reference sensor (or the newer sensor) comes second
  rank <- c(TM0 = 0, TM = 1, ETM = 2, ETMd = 3, OLIe = 3.5, OLI = 4)
  swap <- rank[sens[pr[, 1]]] > rank[sens[pr[, 2]]]
  pr[swap, ] <- pr[swap, 2:1]
  cols <- sort(unique(as.vector(pr)))
  bands <- union(index_bands(vars), "B08")
  rd <- function(f) {
    r <- terra::rast(file.path(cube$dir, f), lyrs = cols)
    m <- terra::values(r, mat = TRUE)
    dimnames(m) <- NULL
    m
  }
  refl <- lapply(stats::setNames(bands, bands), function(b) pmax(sweep(rd(paste0(b, ".tif")), 2, sc$offset[cols], "-"), 1) / 10000)
  ix <- calc_indices(refl, vars)
  cf <- file.path(cube$dir, "codes.tif")
  code <- if (file.exists(cf)) rd("codes.tif") else read_screen(cube, 1, cube$meta$nrow)[, cols]
  keep <- matrix(code %in% 1:2, nrow(code))
  bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")))
  basef <- function(v) predict_baseline(bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE], sc$doy[cols])
  lev <- basef("ndvi")
  il <- illum_covariates(cube, 1, cube$meta$nrow, cols)
  if (!isTRUE(so$terrain)) il$dcosi <- il$ci <- il$ci0 <- il$ddark <- NULL
  il$nir <- refl$B08
  il$nir0 <- baseline_nir(bv, sc$doy[cols], ss$k)
  wm <- read_water_mask(cube, 1, cube$meta$nrow)
  if (!is.null(wm)) keep[wm, ] <- FALSE
  out <- list()
  for (v in vars) {
    base <- basef(v)
    corr <- sensor_correction(so, v, sens[cols], lev, il, cols)
    if (is.null(corr)) corr <- matrix(0, nrow(lev), ncol(lev))
    for (k in seq_len(nrow(pr))) {
      i <- match(pr[k, 1], cols)
      j <- match(pr[k, 2], cols)
      ok <- keep[, i] & keep[, j] & is.finite(ix[[v]][, i]) & is.finite(ix[[v]][, j]) & is.finite(base[, i])
      if (sum(ok) < min_pixels) next
      obs <- (ix[[v]][ok, i] - ix[[v]][ok, j]) - (base[ok, i] - base[ok, j])
      pred <- corr[ok, i] - corr[ok, j]
      out[[length(out) + 1]] <- data.frame(var = v, date1 = sc$date[pr[k, 1]], sensor1 = sens[pr[k, 1]],
                                           date2 = sc$date[pr[k, 2]], sensor2 = sens[pr[k, 2]],
                                           days = abs(dt[pr[k, 1]] - dt[pr[k, 2]]), pixels = sum(ok),
                                           sun1 = sc$sun_elevation[pr[k, 1]], sun2 = sc$sun_elevation[pr[k, 2]],
                                           level = stats::median(lev[ok, i]), observed = stats::median(obs),
                                           predicted = stats::median(pred))
    }
  }
  pairs <- if (length(out)) do.call(rbind, out) else NULL
  smry <- NULL
  if (!is.null(pairs)) {
    key <- paste(pairs$var, pairs$sensor1, pairs$sensor2)
    smry <- do.call(rbind, lapply(split(pairs, key), function(p) {
      n <- nrow(p)
      se <- if (n > 1) stats::sd(p$observed) / sqrt(n) else NA
      data.frame(var = p$var[1], sensor1 = p$sensor1[1], sensor2 = p$sensor2[1], pairs = n,
                 observed = mean(p$observed), predicted = mean(p$predicted), se = se,
                 z = (mean(p$observed) - mean(p$predicted)) / se, sd_pairs = if (n > 1) stats::sd(p$observed) else NA)
    }))
    rownames(smry) <- NULL
  }
  res <- list(pairs = pairs, summary = smry, max_days = max_days)
  class(res) <- "ruska_sensor_pairs"
  res
}

#' @export
print.ruska_sensor_pairs <- function(x, ...) {
  cat("Near-simultaneous scene pairs (<=", x$max_days, "d): sensor1 - sensor2, after the baseline change\n")
  s <- x$summary
  if (is.null(s)) return(invisible(x))
  num <- vapply(s, is.numeric, logical(1))
  s[num] <- lapply(s[num], function(v) signif(v, 3))
  print(s, row.names = FALSE)
  invisible(x)
}
