#' Aspect diagnostics: do north- and south-facing slopes differ between sensor eras?
#'
#' A sensor correction that is the same on every slope can create artificial differences between the trends
#' of pole-facing and equator-facing slopes, where the sensors' differences depend on illumination (pairs
#' of 40 areas: ETM+ and TM read shaded slopes lower, relative to OLI, than sunlit ones), and so can changes
#' in when the images were taken (overpass drift, season of the observations, paths). This function looks
#' at the kept in-season observations as the models use them (harmonised by the site's sensor correction,
#' departures from the stage-1 baseline) and contrasts steep pole-facing with steep equator-facing pixels,
#' and east- with west-facing ones, within the same cluster, season-year and third of the season:
#'
#' - `eras`: mean contrast per sensor class and third of the season (over season-years);
#' - `same_years`: the contrast seen by two sensors in the same season-years and thirds, its difference
#'   (paired by year) and z. Where the correction is right for both slopes, the two sensors see the same
#'   contrast; a difference is a sensor x terrain error that remains, and it becomes a trend contrast of
#'   about difference x the change in sensor share;
#' - `within`: the mid-season contrast's trend within each sensor era (per decade): a change seen by one
#'   sensor alone cannot come from the steps between sensors;
#' - `illumination`: per sensor and third, the mean cos(i) and the share of shaded (cos i < 0.15)
#'   observations on pole-facing slopes: changes in acquisition illumination over the eras;
#' - `flags`: plain-language warnings.
#'
#' @param cube A cube (see [open_cube()]) with sensors.rds and terrain.tif.
#' @param var Index (default "ndvi").
#' @param n_rows Rows read (evenly spaced; default 75).
#' @param min_slope Slope (degrees) of steep pixels (default 20).
#' @param harmonised Use the corrected observations (default TRUE; FALSE: raw departures).
#' @return A list of class ruska_aspect_diagnostics; also saved in diagnostics/aspect_<var>.rds and .csv.
#' @export
aspect_diagnostics <- function(cube, var = "ndvi", n_rows = 75, min_slope = 20, harmonised = TRUE) {
  cube <- open_cube(cube)
  so <- sensor_table(cube)
  tf <- file.path(cube$dir, "terrain.tif")
  if (!file.exists(tf)) terrain_layers(cube)
  if (!file.exists(tf)) stop("No terrain (terrain.tif / predictors/COPDEM.tif or ALOSDEM.tif)", call. = FALSE)
  sd <- sensor_data(cube, vars = var, n_rows = n_rows, illumination = TRUE)
  d <- sd$d
  y <- d[[var]]
  if (harmonised && !is.null(so)) {
    il <- list(dsun = d$dsun * 10, sec = d$sec + sd$x_site, dcosi = matrix(d$dcosi, 1),
               ddark = if (!is.null(d$ddark)) matrix(d$ddark, 1),
               ci = if (isTRUE(so$terrain)) matrix(d$ci, 1),
               nir = if (!is.null(d$nir)) matrix(d$nir, 1))
    off <- sensor_correction(so, var, d$sensor, matrix(d$level, 1), il, cols = d$scene)
    if (!is.null(off)) y <- y - off[1, ]
  }
  te <- terra::values(terra::rast(tf))
  sl <- te[d$cell, 1] * 180 / pi
  asp <- te[d$cell, 2] * 180 / pi
  lat <- site_covariates(cube)[["lat"]]
  asp_pole <- if (lat >= 0) asp else (asp + 180) %% 360
  face <- ifelse(sl < min_slope, NA, c("pole", "east", "equator", "west")[1 + floor(((asp_pole + 45) %% 360) / 90)])
  if (lat < 0) face <- ifelse(face == "east", "west", ifelse(face == "west", "east", face))
  w <- sd$window
  part <- cut(d$s, c(-Inf, w[1] + diff(w) / 3, w[2] - diff(w) / 3, Inf), labels = c("early", "mid", "late"))
  rel <- y - stats::ave(y, d$cluster, d$year, part)       # within cluster x season-year x third
  x <- data.frame(rel = rel, face = face, sensor = d$sensor, year = d$year, part = part, ci = d$ci)
  contrast <- function(a, b) {
    z <- x[x$face %in% c(a, b) & is.finite(x$rel), ]
    if (sum(z$face == a) < 20 || sum(z$face == b) < 20) return(NULL)
    m <- stats::aggregate(rel ~ year + part + sensor + face, z, stats::median)
    wd <- stats::reshape(m, idvar = c("year", "part", "sensor"), timevar = "face", direction = "wide")
    na <- paste0("rel.", a); nb <- paste0("rel.", b)
    if (!all(c(na, nb) %in% names(wd))) return(NULL)
    wd$c <- wd[[na]] - wd[[nb]]
    wd[is.finite(wd$c), c("year", "part", "sensor", "c")]
  }
  out <- list(var = var, lat = lat, harmonised = harmonised)
  for (k in list(c("pole", "equator", "ns"), c("east", "west", "ew"))) {
    cc <- contrast(k[1], k[2])
    if (is.null(cc) || !nrow(cc)) next
    eras <- do.call(rbind, lapply(split(cc, list(cc$sensor, cc$part), drop = TRUE), function(e)
      data.frame(contrast = k[3], sensor = e$sensor[1], part = e$part[1], mean = mean(e$c),
                 se = stats::sd(e$c) / sqrt(nrow(e)), years = nrow(e))))
    sens <- unique(cc$sensor)
    sy <- list()
    for (a in sens) for (b in sens) {
      if (a >= b) next
      m <- merge(cc[cc$sensor == a, ], cc[cc$sensor == b, ], by = c("year", "part"))
      if (nrow(m) < 3) next
      dd <- m$c.x - m$c.y
      sy[[length(sy) + 1]] <- data.frame(contrast = k[3], sensor_a = a, sensor_b = b, diff = mean(dd),
                                         se = stats::sd(dd) / sqrt(length(dd)), n = length(dd),
                                         z = mean(dd) / (stats::sd(dd) / sqrt(length(dd))))
    }
    mid <- cc[cc$part == "mid", ]
    within <- do.call(rbind, lapply(split(mid, mid$sensor), function(e) {
      if (nrow(e) < 5) return(NULL)
      f <- summary(stats::lm(c ~ I(year / 10), e))$coefficients
      data.frame(contrast = k[3], sensor = e$sensor[1], per_decade = f[2, 1], se = f[2, 2], years = nrow(e))
    }))
    out$eras <- rbind(out$eras, eras)
    out$same_years <- rbind(out$same_years, if (length(sy)) do.call(rbind, sy))
    out$within <- rbind(out$within, within)
  }
  p <- x[x$face %in% "pole" & is.finite(x$ci), ]
  if (nrow(p)) {
    out$illumination <- do.call(rbind, lapply(split(p, list(p$sensor, p$part), drop = TRUE), function(e)
      data.frame(sensor = e$sensor[1], part = e$part[1], mean_ci = mean(e$ci), shaded = mean(e$ci < 0.15),
                 n = nrow(e))))
  }
  fl <- character(0)
  if (!is.null(out$same_years)) for (i in seq_len(nrow(out$same_years))) {
    r <- out$same_years[i, ]
    if (is.finite(r$z) && abs(r$z) > 2)
      fl <- c(fl, sprintf("%s contrast: %s and %s disagree in the same years by %.4f (z %.1f): a sensor x terrain error remains; trend contrasts of that order per unit sensor-share change are suspect",
                          toupper(r$contrast), r$sensor_a, r$sensor_b, r$diff, r$z))
  }
  out$flags <- fl
  class(out) <- "ruska_aspect_diagnostics"
  dir.create(file.path(cube$dir, "diagnostics"), showWarnings = FALSE)
  saveRDS(out, file.path(cube$dir, "diagnostics", paste0("aspect_", var, ".rds")))
  for (nm in c("eras", "same_years", "within", "illumination")) {
    if (!is.null(out[[nm]])) utils::write.csv(out[[nm]], file.path(cube$dir, "diagnostics", paste0("aspect_", var, "_", nm, ".csv")),
                                              row.names = FALSE)
  }
  if (length(fl)) message(paste(fl, collapse = "\n"))
  out
}

#' @export
print.ruska_aspect_diagnostics <- function(x, ...) {
  cat("Aspect diagnostics (", x$var, if (x$harmonised) ", harmonised" else ", raw", "; latitude ", round(x$lat, 1), ")\n", sep = "")
  if (!is.null(x$same_years)) { cat("\nSame years, two sensors:\n"); print(x$same_years, digits = 3, row.names = FALSE) }
  if (!is.null(x$within)) { cat("\nWithin-era trends of the mid-season contrast (per decade):\n"); print(x$within, digits = 3, row.names = FALSE) }
  if (length(x$flags)) cat("\n", paste(x$flags, collapse = "\n"), "\n", sep = "")
  invisible(x)
}
