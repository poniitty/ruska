# MODIS as an independent check of the Landsat harmonisation (optional).
#
# MCD43A4 NBAR (Nadir BRDF-Adjusted Reflectance, 500 m, daily, 2000-) is one calibrated record over the whole
# Landsat 5 / 7 / 8-9 overlap, made by a different processing chain. Comparing every Landsat scene with MODIS of
# the same day over the same 500 m cells gives each sensor's mean "Landsat - MODIS"; differences between the
# sensors are their offsets, with no Landsat overlap or pairs needed. ruska uses it as a check (modis_check())
# and, if asked, as extra evidence for the offsets (apply_modis_offsets()). The MODIS file is extracted outside
# ruska (inst/scripts/bridge/modis_extract.R; later snowman).

#' Check the Landsat harmonisation against MODIS NBAR
#'
#' Every Landsat scene of a multi-sensor cube that has MODIS MCD43A4 NBAR of the same day is compared with it
#' over the site's 500 m MODIS cells. Per cell and scene the kept Landsat pixels (screening code 1, minus the
#' model-stage rules) are averaged as reflectance (cells at least `min_cover` covered), and the index of the
#' averaged reflectance is compared with MODIS's (quality <= `quality_max`, snow-free: NDSI < 0, blue < 0.15).
#' The harmonisation the models apply (sensors.rds: offset functions, period, low-sun, timing, terrain,
#' shade-darkness and geometry terms) is averaged over the same pixels. Per scene the medians over cells are
#' one observation (the scene is the unit of replication); the part `window` of the season window is used.
#'
#' Results:
#' - `offsets`: per index and sensor the raw bridge offset vs the reference sensor (difference of the sensors'
#'   biweight means of "Landsat - MODIS", after a common quadratic in the season position), the
#'   harmonisation's mean offset at the same cells and scenes, and the residual (bridge - harmonisation, from a
#'   robust regression of the harmonised "Landsat - MODIS" on sensor), its SE and z, without and with a common
#'   linear drift (`residual_drift`): MODIS (Terra / Aqua) or the reference sensor may drift slightly, and
#'   that drift is confounded with the offsets of sensors in other eras.
#' - `trends`: per index the trend per decade of "Landsat - MODIS" before (`raw`) and after (`harmonised`)
#'   the harmonisation, within sensors (`within`, the common drift) and of the reference sensor alone. With a
#'   correct harmonisation and a stable MODIS the harmonised trend is 0: it is the error of the harmonised
#'   level trends over the MODIS period on these cells.
#' - `series`: the MODIS-only landscape series and its trend per decade (index of the season-year's middle
#'   part, median over the site's cells), an independent level trend for 2000-.
#'
#' Pre-1999 Landsat 5 (TM0) and the years before MODIS cannot be checked this way.
#'
#' @param cube A cube (or its directory) with screening, clusters' baselines and sensors.rds.
#' @param modis Path of a MODIS file (inst/scripts/bridge/modis_extract.R) or the list read from it: site
#'   grid (`grid`: ext, nrow, ncol, crs of the MODIS cells), `nbar` with `keys` (dates) and `values` (date x cell
#'   x layer, layers nbar_red, nbar_nir, nbar_blue, nbar_green, nbar_swir1 as reflectance x 10000, q_red, q_nir
#'   the BRDF quality).
#' @param vars Indices to check (NDVI, NIRv, NDMI).
#' @param min_cover Share of a MODIS cell's footprint covered by kept Landsat pixels.
#' @param window Part of the season window used (season position 0-1).
#' @param min_cells Cells a scene needs.
#' @param quality_max Highest MODIS BRDF quality kept (0 full inversion, 1 magnitude inversion).
#' @param table Reuse the bridge table (modis_bridge.rds) when it is newer than sensors.rds and the MODIS file.
#' @param save Write modis_check.rds into the cube.
#' @return A list (class "ruska_modis_check") with offsets, trends, series, scenes (per-scene medians) and
#'   settings.
#' @examples
#' \dontrun{
#' # MCD43A4 extraction of the site (e.g. inst/scripts/bridge/modis_extract.R)
#' chk <- modis_check(cube, "kilpisjarvi_modis.rds")
#' chk
#' }
#' @export
modis_check <- function(cube, modis, vars = c("ndvi", "nirv", "ndmi"), min_cover = 0.8,
                        window = c(0.15, 0.85), min_cells = 5, quality_max = 1L, table = TRUE, save = TRUE) {
  cube <- open_cube(cube)
  so <- sensor_table(cube)
  if (is.null(so)) stop("modis_check() needs a multi-sensor cube with sensors.rds (run sensor_offsets())")
  mfile <- if (is.character(modis)) modis else NA_character_
  tf <- file.path(cube$dir, "modis_bridge.rds")
  sf <- file.path(cube$dir, if (is.null(cube$sensor_file)) "sensors.rds" else cube$sensor_file)
  fresh <- table && file.exists(tf) && file.mtime(tf) > file.mtime(sf) &&
    (is.na(mfile) || file.mtime(tf) > file.mtime(mfile))
  bt <- if (fresh) readRDS(tf) else NULL
  if (!is.null(bt) && !all(paste0("c_", vars) %in% names(bt))) bt <- NULL
  if (is.null(bt)) {
    if (is.character(modis)) modis <- readRDS(modis)
    bt <- modis_bridge_table(cube, modis, vars = vars, min_cover = min_cover, quality_max = quality_max)
    if (save) saveRDS(bt, tf)
  }
  ref <- so$reference
  if (is.null(ref)) ref <- "OLI"
  b <- bt[bt$wpos >= window[1] & bt$wpos <= window[2] & !is.na(bt$sensor), ]
  if (!any(b$sensor == ref)) stop("No ", ref, " scene in the MODIS bridge")
  offs <- trends <- per_scene <- list()
  for (v in vars) {
    d <- modis_index(b$l_red, b$l_nir, b$l_swir1, v) - modis_index(b$m_red, b$m_nir, b$m_swir1, v)
    z <- data.frame(scene = b$scene, sensor = b$sensor, year = b$year, wpos = b$wpos, d = d, c = b[[paste0("c_", v)]])
    z <- z[is.finite(z$d) & is.finite(z$c), ]
    # a common smooth in the season position (fitted on the reference): MODIS NBAR mixes 16 days
    f <- stats::lm(d ~ poly(wpos, 2, raw = TRUE), z[z$sensor == ref, ])
    z$d <- z$d - stats::predict(f, z)
    ps <- stats::aggregate(cbind(d, c) ~ scene + sensor + year, z, stats::median)
    ps$cells <- stats::aggregate(d ~ scene + sensor + year, z, length)$d
    ps <- ps[ps$cells >= min_cells, ]
    if (!any(ps$sensor == ref)) next
    ps$y <- ps$d - ps$c
    ps$t <- (ps$year - 2013) / 10
    ps$var <- v
    per_scene[[v]] <- ps
    sens <- setdiff(sort(unique(ps$sensor)), ref)
    ps$g <- factor(ps$sensor, levels = c(ref, sens))
    m0 <- robust_lm(y ~ g, ps)
    m1 <- robust_lm(y ~ g + t, ps)
    mr <- bw_location(ps$d[ps$sensor == ref])
    mc <- mean(ps$c[ps$sensor == ref])
    for (s in sens) {
      x <- ps[ps$sensor == s, ]
      ms <- bw_location(x$d)
      k <- paste0("g", s)
      offs[[length(offs) + 1]] <- data.frame(var = v, sensor = s, n_scenes = nrow(x),
        years = paste(range(x$year), collapse = "-"),
        bridge = ms[["est"]] - mr[["est"]], bridge_se = sqrt(ms[["se"]]^2 + mr[["se"]]^2),
        harmonisation = mean(x$c) - mc,
        residual = m0$coef[k, 1], residual_se = m0$coef[k, 2], z = m0$coef[k, 1] / m0$coef[k, 2],
        residual_drift = m1$coef[k, 1], residual_drift_se = m1$coef[k, 2],
        source = so$coef$offset_source[match(paste(v, s), paste(so$coef$var, so$coef$sensor))])
    }
    tr <- function(f, dd) {
      if (nrow(dd) < 5 || length(unique(dd$year)) < 3) return(c(NA, NA))
      co <- robust_lm(f, dd)$coef
      co["t", 1:2]
    }
    a <- tr(d ~ t, ps); h <- tr(y ~ t, ps); w <- tr(y ~ t + g, ps); o <- tr(y ~ t, ps[ps$sensor == ref, ])
    trends[[v]] <- data.frame(var = v, raw = a[1], raw_se = a[2], harmonised = h[1], harmonised_se = h[2],
                              within = w[1], within_se = w[2], reference = o[1], reference_se = o[2],
                              years = paste(range(ps$year), collapse = "-"), scenes = nrow(ps))
  }
  out <- list(offsets = do.call(rbind, offs), trends = do.call(rbind, trends),
              scenes = do.call(rbind, per_scene), series = NULL,
              settings = list(modis = mfile, vars = vars, min_cover = min_cover, window = window,
                              min_cells = min_cells, quality_max = quality_max, reference = ref,
                              sensors_file = sf, sensors_time = file.mtime(sf),
                              modis_applied = isTRUE(so$modis$applied)))
  rownames(out$offsets) <- rownames(out$trends) <- NULL
  if (!is.list(modis) && is.character(mfile) && !is.na(mfile)) modis <- readRDS(mfile)
  if (is.list(modis)) {
    out$series <- tryCatch(lapply(stats::setNames(vars, vars), function(v) modis_series(cube, modis, v)),
                           error = function(e) NULL)
  }
  class(out) <- "ruska_modis_check"
  if (save) saveRDS(out, file.path(cube$dir, "modis_check.rds"))
  out
}

#' @export
print.ruska_modis_check <- function(x, ...) {
  cat("Landsat harmonisation vs MODIS NBAR (reference ", x$settings$reference, ")\n", sep = "")
  o <- x$offsets
  if (!is.null(o) && nrow(o)) {
    cat("Residual offsets (bridge - harmonisation, index units):\n")
    print(data.frame(var = o$var, sensor = o$sensor, scenes = o$n_scenes, years = o$years,
                     bridge = round(o$bridge, 4), harmonisation = round(o$harmonisation, 4),
                     residual = round(o$residual, 4), se = round(o$residual_se, 4), z = round(o$z, 1),
                     source = o$source), row.names = FALSE)
  }
  t <- x$trends
  if (!is.null(t) && nrow(t)) {
    cat("Trend of Landsat - MODIS on the same cells and dates, per decade:\n")
    print(data.frame(var = t$var, years = t$years, raw = round(t$raw, 4), harmonised = round(t$harmonised, 4),
                     se = round(t$harmonised_se, 4), within_sensors = round(t$within, 4)), row.names = FALSE)
  }
  if (length(x$series)) {
    cat("MODIS-only landscape trend per decade:\n")
    for (v in names(x$series)) {
      s <- x$series[[v]]
      cat(sprintf("  %-5s %+.4f +- %.4f (%d season-years, %d cells)\n", v, s$trend, s$trend_se, nrow(s$years), s$cells))
    }
  }
  invisible(x)
}

#' Use the MODIS check as evidence for the sensor offsets
#'
#' Combines each sensor's offset in sensors.rds with the MODIS residual of [modis_check()] by precision: the
#' offset moves by w x residual with w = sd^2 / (sd^2 + se^2), and its sd shrinks to 1 / sqrt(1 / sd^2 +
#' 1 / se^2). The level, season, terrain and other terms stay. Sensors without MODIS overlap keep their
#' offsets, except that TM0 (Landsat 5 before 1999, tied to TM) moves with TM. Off by default (the check is a
#' diagnostic): MODIS cells mix land covers, and MODIS or the reference sensor may drift (see the `within`
#' trend of the check), which this combination treats as part of the offsets. It helps most where local pairs
#' are missing (high-Arctic sites). sensors.rds is rewritten (the previous one kept as sensors_premodis.rds),
#' so cluster_priors() and fit_trends() have to be rerun. It refuses to apply twice.
#'
#' @param cube A cube with sensors.rds and modis_check.rds.
#' @param check A [modis_check()] result (default: modis_check.rds of the cube).
#' @param sensors Sensors to update (default: all checked).
#' @param vars Indices to update (default: all checked).
#' @param drift Use the residuals with the common drift term (`TRUE`) or without (`FALSE`, default).
#' @param max_z Leave a sensor unchanged where |residual| / combined sd exceeds this (a conflict to look at,
#'   not to average away).
#' @return The updated table of offsets (invisibly).
#' @examples
#' \dontrun{
#' chk <- modis_check(cube, "kilpisjarvi_modis.rds")
#' apply_modis_offsets(cube, chk)           # then rerun cluster_priors() and fit_trends()
#' }
#' @export
apply_modis_offsets <- function(cube, check = NULL, sensors = NULL, vars = NULL, drift = FALSE, max_z = 4) {
  cube <- open_cube(cube)
  sf <- file.path(cube$dir, "sensors.rds")
  if (is.null(check)) {
    f <- file.path(cube$dir, "modis_check.rds")
    if (!file.exists(f)) stop("No modis_check.rds: run modis_check() first")
    check <- readRDS(f)
  }
  so <- readRDS(sf)
  if (!is.list(so) || is.data.frame(so)) stop("sensors.rds is of an old version: rerun sensor_offsets()")
  if (isTRUE(so$modis$applied)) stop("The MODIS evidence is already in sensors.rds (", so$modis$time, ")")
  if (isTRUE(check$settings$modis_applied) || file.mtime(sf) > check$settings$sensors_time + 1)
    stop("modis_check() was run against another sensors.rds: rerun it first")
  o <- check$offsets
  if (!is.null(sensors)) o <- o[o$sensor %in% sensors, ]
  if (!is.null(vars)) o <- o[o$var %in% vars, ]
  cc <- so$coef
  res_col <- if (drift) "residual_drift" else "residual"
  se_col <- if (drift) "residual_drift_se" else "residual_se"
  o$updated <- FALSE
  if (is.null(cc$modis_shift)) cc$modis_shift <- 0
  for (i in seq_len(nrow(o))) {
    j <- which(cc$var == o$var[i] & cc$sensor == o$sensor[i])
    r <- o[[res_col]][i]; se <- o[[se_col]][i]
    if (length(j) != 1 || !is.finite(r) || !is.finite(se) || se <= 0) next
    sd0 <- cc$offset_sd[j]
    if (!is.finite(sd0) || sd0 <= 0) next
    if (abs(r) / sqrt(sd0^2 + se^2) > max_z) {
      message("MODIS: ", o$var[i], " ", o$sensor[i], " residual ", round(r, 4), " is ", round(abs(r) / sqrt(sd0^2 + se^2), 1),
              " combined SDs from the offset: left unchanged")
      next
    }
    w <- sd0^2 / (sd0^2 + se^2)
    shift <- w * r
    cc$offset[j] <- cc$offset[j] + shift
    cc$offset_sd[j] <- 1 / sqrt(1 / sd0^2 + 1 / se^2)
    cc$modis_shift[j] <- shift
    # classes tied to this one (TM0 = TM + calibration period delta)
    if (!is.null(cc$offset_parent)) {
      k <- which(cc$var == o$var[i] & !is.na(cc$offset_parent) & cc$offset_parent == o$sensor[i] &
                 !(cc$sensor %in% o$sensor[o$var == o$var[i]]))
      for (kk in k) {
        cc$offset[kk] <- cc$offset[kk] + shift
        cc$offset_sd[kk] <- sqrt(cc$offset_sd[j]^2 + max(0, cc$offset_sd[kk]^2 - sd0^2))
        cc$modis_shift[kk] <- shift
      }
    }
    cc$offset_source[j] <- paste0(cc$offset_source[j], "+modis")
    o$updated[i] <- TRUE
  }
  if (!any(o$updated)) {
    message("MODIS: nothing updated")
    return(invisible(cc))
  }
  file.copy(sf, file.path(cube$dir, "sensors_premodis.rds"), overwrite = TRUE)
  so$coef <- cc
  so$modis <- list(applied = TRUE, time = Sys.time(), drift = drift, used = o[o$updated, ])
  saveRDS(so, sf)
  message("MODIS evidence added to ", sum(o$updated), " offsets; rerun cluster_priors() and fit_trends()")
  invisible(cc)
}

# Internal: indices from reflectance columns
modis_index <- function(red, nir, swir1 = NULL, v = "ndvi") {
  switch(v,
         ndvi = (nir - red) / (nir + red),
         nirv = nir * (nir - red) / (nir + red),
         ndmi = (nir - swir1) / (nir + swir1),
         stop("modis_check() handles ndvi, nirv and ndmi"))
}

# Internal: biweight location and SE of x
bw_location <- function(x, c = 6, iter = 10) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) return(c(est = if (n) mean(x) else NA, se = NA, n = n))
  m <- stats::median(x)
  s <- stats::mad(x)
  if (!is.finite(s) || s == 0) s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(c(est = m, se = 0, n = n))
  for (i in seq_len(iter)) {
    u <- (x - m) / (c * s)
    w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    m <- sum(w * x) / sum(w)
  }
  u <- (x - m) / (9 * s)
  a <- abs(u) < 1
  bv <- n * sum(((x - m)^2 * (1 - u^2)^4)[a]) / (sum(((1 - u^2) * (1 - 5 * u^2))[a]))^2
  c(est = m, se = sqrt(bv / n), n = n)
}

# Internal: biweight-weighted least squares (IRLS); coef = estimate and SE table
robust_lm <- function(f, d, c = 6, iter = 10) {
  d$.w <- 1
  for (i in seq_len(iter)) {
    m <- stats::lm(f, d, weights = .w)
    r <- stats::resid(m)
    s <- stats::mad(r)
    if (!is.finite(s) || s == 0) break
    u <- r / (c * s)
    d$.w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  list(model = m, coef = summary(m)$coefficients)
}

# Internal: MODIS cell of every cube pixel, and the cells whose whole footprint lies in the cube
modis_cells <- function(cube, grid) {
  tg <- terra::rast(terra::ext(grid$ext), nrows = grid$nrow, ncols = grid$ncol, crs = grid$crs)
  tmpl <- terra::rast(file.path(cube$dir, "B04.tif"), lyrs = 1)
  xy <- terra::xyFromCell(tmpl, seq_len(terra::ncell(tmpl)))
  xs <- terra::project(xy, from = terra::crs(tmpl), to = grid$crs)
  mcell <- terra::cellFromXY(tg, xs)
  foot <- tabulate(mcell, terra::ncell(tg))
  full <- stats::quantile(foot[foot > 0], 0.9)
  list(mcell = mcell, foot = foot, full = full, n = terra::ncell(tg))
}

# Internal: the bridge table: one row per scene x MODIS cell, Landsat kept reflectance means, the mean
# harmonisation of the same pixels per index (c_<var>), MODIS NBAR reflectance and quality
modis_bridge_table <- function(cube, modis, vars = c("ndvi", "nirv", "ndmi"), min_cover = 0.8, quality_max = 1L,
                               rows_per_block = 15, start = as.Date("2000-02-24"), screen_args = list()) {
  P <- modis$nbar
  if (is.null(P)) stop("No NBAR in the MODIS file")
  mc <- modis_cells(cube, modis$grid)
  sc <- cube$scenes
  key <- format(as.Date(sc$date))
  use <- which(key %in% P$keys & as.Date(sc$date) >= start)
  if (!length(use)) stop("No Landsat scene on a MODIS date")
  pk <- match(key[use], P$keys)
  ss <- read_screening(cube)
  so <- sensor_table(cube)
  sens <- sensor_class(sc)[use]
  rules <- model_rules(screen_args)
  bands <- c("B02", "B03", "B04", "B08", "B11")
  nm <- mc$n
  S <- lapply(stats::setNames(bands, bands), function(b) matrix(0, nm, length(use)))
  C <- lapply(stats::setNames(vars, vars), function(v) matrix(0, nm, length(use)))
  N <- matrix(0, nm, length(use))
  Xb <- cyclic_basis(sc$doy[use], ss$k)
  nr <- cube$meta$nrow
  for (r0 in seq(1, nr, by = rows_per_block)) {
    n <- min(rows_per_block, nr - r0 + 1)
    blk <- read_cube(cube, row = r0, nrows = n, bands = bands, qa = FALSE)
    refl <- lapply(blk$refl, function(m) m[, use, drop = FALSE])
    codes <- do.call(read_screen, c(list(cube, row = r0, nrows = n), screen_args))[, use, drop = FALSE]
    keep <- codes == 1L & !rule_drop(refl, sc$sun_elevation[use], rules, "ndvi")
    cells <- (r0 - 1) * cube$meta$ncol + seq_len(nrow(codes))
    m <- mc$mcell[cells]
    # the harmonisation of every pixel and scene, as pm_block_data() applies it
    bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")), row = r0, nrows = n, mat = TRUE)
    lev <- bv[, paste0("ndvi", sprintf("_c%02d", seq_len(ss$k))), drop = FALSE] %*% t(Xb)
    il <- illum_covariates(cube, r0, n, use)
    if (!isTRUE(so$terrain)) il$dcosi <- il$ci <- il$ci0 <- il$ddark <- NULL
    il$nir <- refl$B08
    il$nir0 <- baseline_nir(bv, sc$doy[use], ss$k)
    off <- lapply(stats::setNames(vars, vars), function(v) {
      o <- sensor_correction(so, v, sens, lev, il, use)
      go <- geometry_correction(cube, so$geom, v, sens, Xb, r0, n, ss$k)
      if (!is.null(go)) o <- if (is.null(o)) go else o + go
      sh <- sharpness_correction(cube, so$sharp, v, sens, Xb, r0, n, ss$k)
      if (!is.null(sh)) o <- if (is.null(o)) sh else o + sh
      if (is.null(o)) matrix(0, nrow(lev), ncol(lev)) else o
    })
    for (j in seq_along(use)) {
      k <- which(keep[, j] & !is.na(m) & is.finite(refl$B04[, j]) & is.finite(refl$B08[, j]))
      if (!length(k)) next
      N[, j] <- N[, j] + tabulate(m[k], nm)
      for (b in bands) {
        s <- rowsum(refl[[b]][k, j], m[k], reorder = FALSE, na.rm = TRUE)
        ii <- as.integer(rownames(s))
        S[[b]][ii, j] <- S[[b]][ii, j] + s[, 1]
      }
      for (v in vars) {
        s <- rowsum(off[[v]][k, j], m[k], reorder = FALSE, na.rm = TRUE)
        ii <- as.integer(rownames(s))
        C[[v]][ii, j] <- C[[v]][ii, j] + s[, 1]
      }
    }
  }
  cover <- N / mc$full
  ok <- which(cover >= min_cover & mc$foot >= 0.95 * mc$full, arr.ind = TRUE)
  if (!nrow(ok)) stop("No MODIS cell covered by kept Landsat pixels")
  lay <- dimnames(P$values)[[3]]
  mget <- function(nm) {
    if (!nm %in% lay) return(rep(NA_real_, nrow(ok)))
    P$values[cbind(pk[ok[, 2]], ok[, 1], match(nm, lay))]
  }
  mrefl <- function(nm) { v <- mget(nm); v[v == 32767 | v < -100] <- NA; v / 10000 }
  sj <- use[ok[, 2]]
  out <- data.frame(scene = sj, date = as.Date(sc$date[sj]), year = sc$year[sj], doy = sc$doy[sj],
                    sensor = sens[ok[, 2]], sun = sc$sun_elevation[sj], mcell = ok[, 1], cover = cover[ok],
                    l_blue = S$B02[ok] / N[ok], l_green = S$B03[ok] / N[ok], l_red = S$B04[ok] / N[ok],
                    l_nir = S$B08[ok] / N[ok], l_swir1 = S$B11[ok] / N[ok],
                    m_blue = mrefl("nbar_blue"), m_green = mrefl("nbar_green"), m_red = mrefl("nbar_red"),
                    m_nir = mrefl("nbar_nir"), m_swir1 = mrefl("nbar_swir1"),
                    q = pmax(mget("q_red"), mget("q_nir")))
  for (v in vars) out[[paste0("c_", v)]] <- C[[v]][ok] / N[ok]
  if (max(out$m_red, na.rm = TRUE) <= 0) stop("MODIS reflectances are all 0 (a file extracted with the scale applied?)")
  out <- out[is.finite(out$m_red) & is.finite(out$m_nir) & !is.na(out$q) & out$q <= quality_max, ]
  ndsi <- (out$m_green - out$m_swir1) / (out$m_green + out$m_swir1)
  out <- out[is.finite(ndsi) & ndsi < 0 & out$m_blue < 0.15, ]
  ax <- season_axis(cube)
  out$s <- ax$s[out$scene]
  out$wpos <- (out$s - ax$window[1]) / diff(ax$window)
  out
}

# Internal: MODIS-only landscape series: per MODIS date in the middle part `season` of the season window the
# median index over the cells whose footprint lies in the cube (quality <= quality_max, snow-free), the
# season-year means, and their trend per decade
modis_series <- function(cube, modis, v = "ndvi", season = c(1, 2) / 3, quality_max = 1L, min_dates = 3) {
  P <- modis$nbar
  mc <- modis_cells(cube, modis$grid)
  inside <- which(mc$foot >= 0.95 * mc$full)
  lay <- dimnames(P$values)[[3]]
  gv <- function(nm) {
    x <- matrix(P$values[, inside, match(nm, lay)], length(P$keys), length(inside))
    x[x == 32767] <- NA
    x / 10000
  }
  red <- gv("nbar_red"); nir <- gv("nbar_nir"); sw <- gv("nbar_swir1"); gr <- gv("nbar_green")
  q <- pmax(matrix(P$values[, inside, match("q_red", lay)], length(P$keys)),
            matrix(P$values[, inside, match("q_nir", lay)], length(P$keys)))
  x <- modis_index(red, nir, sw, v)
  x[!(q <= quality_max) | !((gr - sw) / (gr + sw) < 0)] <- NA
  d <- as.Date(P$keys)
  ax <- season_axis(cube)
  shifted <- d - (ax$start_doy - 1)
  s <- as.integer(format(shifted, "%j"))
  sy <- as.integer(format(shifted, "%Y"))
  lim <- ax$window[1] + diff(ax$window) * season
  ok <- rowSums(is.finite(x)) >= 0.5 * length(inside) & s >= lim[1] & s <= lim[2]
  if (!any(ok)) stop("No usable MODIS date over the site")
  pd <- data.frame(date = d, season_year = sy, s = s,
                   value = apply(x, 1, function(r) if (any(is.finite(r))) stats::median(r, na.rm = TRUE) else NA),
                   cells = rowSums(is.finite(x)))[ok, ]
  yr <- stats::aggregate(value ~ season_year, pd, mean)
  yr$n_dates <- stats::aggregate(value ~ season_year, pd, length)$value
  yr <- yr[yr$n_dates >= min_dates, ]
  tr <- if (nrow(yr) >= 5) summary(stats::lm(value ~ I((season_year - 2013) / 10), yr))$coef[2, 1:2] else c(NA, NA)
  list(dates = pd, years = yr, trend = tr[[1]], trend_se = tr[[2]], cells = length(inside))
}
