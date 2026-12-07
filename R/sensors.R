#' Estimate sensor offsets of a multi-sensor cube (Landsat)
#'
#' Estimates, per index, how much each sensor reads above or below the reference sensor, as a linear
#' function of the greenness level: offset_s(level) = a_s + b_s x (level - 0.5), with level the pixel's
#' stage-1 NDVI baseline at the day of the observation. The data are the kept in-season observations of
#' evenly spaced rows, as departures from each pixel's stage-1 baseline (pooled over all years). Year
#' effects (per cluster and season-year by default) are absorbed, so the offsets are identified only by
#' sensors observing in the same years; greening, browning and weather therefore do not enter them.
#' Robust (biweight) weights limit the influence of remaining contamination.
#'
#' This is the landscape-level estimate used to judge the size of the sensor differences and to start the
#' trend model; the trend model itself re-estimates the sensor terms together with the trends.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [screen_cube()] and [cluster_pixels()].
#' @param vars Indices (default those the cube's bands allow).
#' @param reference Reference sensor (default "OLI").
#' @param n_rows Number of evenly spaced rows to use (default 40).
#' @param effects Year effects to absorb: "cluster_year" (default) or "year".
#' @param min_share A sensor needs at least this share of the observations shared with other sensors in
#'   the same years (default 0.01).
#' @return A data frame (also saved as sensors.rds in the cube directory) with var, sensor, offset (at
#'   NDVI 0.5), slope (per NDVI unit), their standard errors (naive, i.e. too small: observations are
#'   correlated), n (observations) and years (season-years with this sensor and another one).
#' @export
sensor_offsets <- function(cube, vars = NULL, reference = "OLI", n_rows = 40,
                           effects = c("cluster_year", "year"), min_share = 0.01) {
  cube <- open_cube(cube)
  effects <- match.arg(effects)
  if (is.null(vars)) vars <- default_indices(cube)
  ss <- read_screening(cube)
  vars <- intersect(vars, ss$fit_vars)
  sc <- cube$scenes
  if (length(unique(sensor_class(sc))) < 2) stop("The cube holds one sensor only", call. = FALSE)
  ax <- season_axis(cube)
  bas <- terra::rast(file.path(cube$dir, "baseline.tif"))
  k <- ss$k
  cf <- file.path(cube$dir, "cluster.tif")
  cl <- if (file.exists(cf)) terra::values(terra::rast(cf), mat = FALSE) else rep(1L, terra::ncell(bas))
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  sens_cl <- sensor_class(sc)
  rows <- unique(round(seq(1, cube$meta$nrow, length.out = min(n_rows, cube$meta$nrow))))
  rules <- model_rules(ss$screen_args)
  out <- vector("list", length(rows))
  for (j in seq_along(rows)) {
    r <- rows[j]
    b <- read_cube(cube, r, 1, qa = FALSE)
    ix <- calc_indices(b$refl, vars)
    code <- read_screen(cube, r, 1)
    keep <- matrix(code %in% 1:2, nrow(code)) & matrix(inwin, nrow(code), ncol(code), byrow = TRUE)
    keep <- keep & !rule_drop(b$refl, sc$sun_elevation, rules, vars)
    v_b <- terra::values(bas, row = r, nrows = 1, mat = TRUE)
    lev <- predict_baseline(v_b[, paste0("ndvi", sprintf("_c%02d", seq_len(k))), drop = FALSE], sc$doy)
    cells <- (r - 1) * cube$meta$ncol + seq_len(cube$meta$ncol)
    i <- which(keep, arr.ind = TRUE)
    if (!nrow(i)) next
    res <- sapply(vars, function(v) {
      pred <- predict_baseline(v_b[, paste0(v, sprintf("_c%02d", seq_len(k))), drop = FALSE], sc$doy)
      (ix[[v]] - pred)[i]
    })
    if (!is.matrix(res)) res <- matrix(res, ncol = length(vars))
    colnames(res) <- vars
    out[[j]] <- data.frame(res, level = lev[i], cluster = cl[cells[i[, 1]]],
                           sensor = sens_cl[i[, 2]], year = ax$season_year[i[, 2]])
  }
  d <- do.call(rbind, out)
  d <- d[!is.na(d$cluster) & !is.na(d$level), , drop = FALSE]
  d$g <- if (effects == "year") d$year else paste(d$cluster, d$year)
  # sensors sharing years with others
  sens <- setdiff(sort(unique(d$sensor)), reference)
  shared <- tapply(d$sensor, d$g, function(z) length(unique(z)) > 1)
  d$shared <- shared[as.character(d$g)]
  tab <- list()
  for (v in vars) {
    y <- d[[v]]
    ok <- !is.na(y) & abs(y) < 0.3
    x <- d[ok, , drop = FALSE]
    y <- y[ok]
    lev <- pmin(pmax(x$level, 0), 0.9) - 0.5
    use <- sens[vapply(sens, function(s) mean(x$sensor == s & x$shared) >= min_share, logical(1))]
    X <- cbind(lev = lev, do.call(cbind, lapply(use, function(s) {
      m <- cbind(as.numeric(x$sensor == s), (x$sensor == s) * lev)
      colnames(m) <- paste0(s, c("_offset", "_slope"))
      m
    })))
    w <- rep(1, length(y))
    for (it in 1:3) {
      fit <- fe_wls(y, X, x$g, w)
      e <- fit$resid
      s <- 1.4826 * stats::median(abs(e))
      u <- e / (4 * s)
      w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    }
    for (s in use) {
      tab[[length(tab) + 1]] <- data.frame(
        var = v, sensor = s, reference = reference,
        offset = fit$coef[paste0(s, "_offset")], slope = fit$coef[paste0(s, "_slope")],
        offset_se = fit$se[paste0(s, "_offset")], slope_se = fit$se[paste0(s, "_slope")],
        n = sum(x$sensor == s), years = length(unique(x$year[x$sensor == s & x$shared])),
        row.names = NULL)
    }
  }
  tab <- do.call(rbind, tab)
  attr(tab, "effects") <- effects
  saveRDS(tab, file.path(cube$dir, "sensors.rds"))
  tab
}

# Internal: weighted least squares with absorbed group effects (within transformation)
fe_wls <- function(y, X, g, w) {
  g <- as.integer(factor(g))
  sw <- rowsum(w, g)[, 1]
  dm <- function(z) z - (rowsum(w * z, g)[, 1] / pmax(sw, 1e-12))[g]
  yd <- dm(y)
  Xd <- apply(X, 2, dm)
  if (!is.matrix(Xd)) Xd <- matrix(Xd, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  A <- crossprod(Xd * w, Xd)
  co <- solve(A, crossprod(Xd * w, yd))[, 1]
  e <- yd - Xd %*% co
  df <- max(1, sum(w > 0) - ncol(X) - length(unique(g[w > 0])))
  s2 <- sum(w * e^2) / df
  list(coef = co, se = sqrt(diag(solve(A)) * s2), resid = e[, 1])
}

# Internal: the sensor offsets of a cube (sensors.rds), or NULL for single-sensor cubes or when none have
# been estimated
sensor_table <- function(cube) {
  f <- file.path(cube$dir, "sensors.rds")
  if (!file.exists(f) || length(unique(sensor_class(cube$scenes))) < 2) return(NULL)
  so <- readRDS(f)
  if (!nrow(so)) NULL else so
}

# Internal: offsets (index units) of the observations (pixel x scene) from a sensor table of one variable,
# the observations' sensors (by scene) and greenness levels (pixel x scene); NULL if none applies
sensor_offset_matrix <- function(so_v, sens, lev) {
  hit <- intersect(unique(sens), so_v$sensor)
  if (!length(hit)) return(NULL)
  off <- matrix(0, nrow(lev), ncol(lev))
  lv <- pmin(pmax(lev, 0), 0.9) - 0.5
  for (s in hit) {
    j <- which(sens == s)
    r <- so_v[so_v$sensor == s, ][1, ]
    off[, j] <- r$offset + r$slope * lv[, j, drop = FALSE]
  }
  off
}

# Internal: the sensor class of every scene for the harmonisation: the instrument, with Landsat 7 scenes
# from 2020 on as a class of their own ("ETMd"), as its drifting orbit (earlier overpasses, higher sun
# zenith) changed its reflectances noticeably from 2020 (Qiu et al. 2021)
sensor_class <- function(scenes) {
  s <- scenes$sensor
  drift <- !is.na(scenes$satid) & scenes$satid == "LE07" & as.Date(scenes$date) >= as.Date("2020-01-01")
  s[drift] <- "ETMd"
  s
}
