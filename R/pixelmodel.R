# ==========================================================================
# Stages 3-4: cluster priors and pixel models
#
# For every pixel and variable:
#
#   y(t) = base(doy) + b * A_c(t) + g_y(s) + e
#
#   base   the pixel's typical seasonal curve (stage 1 baseline)
#   A_c    the anomaly of the pixel's cluster in season-year y (stage 3): how
#          the year departed from typical for pixels of the same kind
#   b      the pixel's sensitivity to its cluster's anomalies (shrunk to 1)
#   g_y    the pixel's own anomaly in season-year y, beyond b * A_c: a smooth
#          curve over the season, shrunk to zero
#
# In a well-observed year the pixel follows its own data; in a data-poor year
# g_y shrinks towards zero and the pixel follows its typical curve plus its
# cluster's anomaly. The data support of every pixel-year is reported with
# the metrics, because cloudiness correlates with weather and the prior
# dominates where data are few.
#
# Season-years start in the middle of the landscape's longest gap without
# kept observations (mid-winter in snowy landscapes), so no season is cut in
# two, in either hemisphere. s is the day within the season-year.
#
# Everything is fitted on standardised residuals (y - base) / scale, with the
# pixel's robust residual scale from stage 1, so the penalties are in units of
# observation precision. Observations kept as uncertain by the screening get
# lower weight (uncertain_weight).
# ==========================================================================

#' Season-years of a screened cube
#'
#' Defines the season-years of a landscape from the timing of its kept observations: each season-year
#' starts in the middle of the longest period of the year without kept observations (5-day bins with
#' less than 1 % of the busiest bin), e.g. mid-winter in snowy landscapes, so that no growing season is
#' cut in two (also in the Southern Hemisphere). A season-year is labelled with the calendar year in
#' which it starts.
#'
#' @param cube A screened `ruska_cube` (see [screen_cube()]).
#' @return A list: `start_doy` (day of year on which season-years start), `season_year` and `s` (the
#'   season-year and the day within it, 1-366, of every scene), `window` (days within the season-year
#'   covering 96 % of the kept observations of the landscape, used for the metrics) and `years`.
#' @export
season_axis <- function(cube) {
  cube <- open_cube(cube)
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  doy <- cube$scenes$doy
  bin <- 5
  nb <- ceiling(366 / bin)
  b <- pmin(nb, floor((doy - 1) / bin) + 1)
  cnt <- as.numeric(tapply(sc$n_kept, factor(b, levels = seq_len(nb)), sum))
  cnt[is.na(cnt)] <- 0
  has <- cnt > 0.01 * max(cnt)
  run <- best <- best_end <- 0
  for (i in c(seq_len(nb), seq_len(nb))) {
    run <- if (has[i]) 0 else min(run + 1, nb)
    if (run > best) {
      best <- run
      best_end <- i
    }
  }
  centre <- if (best > 0) best_end - (best - 1) / 2 else which.min(cnt)
  start_doy <- round(((centre - 1) %% nb) * bin + bin / 2 + 1)
  shifted <- cube$scenes$date - (start_doy - 1)
  sy <- as.integer(format(shifted, "%Y"))
  s <- as.integer(format(shifted, "%j"))
  w <- sc$n_kept
  ss <- rep(s, round(w / max(1, max(w)) * 2000))
  window <- if (length(ss)) round(stats::quantile(ss, c(0.02, 0.98), names = FALSE)) else c(1, 366)
  list(start_doy = start_doy, season_year = sy, s = s, window = window, years = sort(unique(sy[w > 0])))
}

# Internal: day of year of days s within season-years starting on start_doy
season_doy <- function(s, start_doy) ((s + start_doy - 2) %% 365) + 1

#' B-spline basis within a season-year
#'
#' Cubic B-splines with `k` basis functions over days 1-366 of a season-year (not cyclic: each
#' season-year has its own curve).
#'
#' @param s Day within the season-year.
#' @param k Number of basis functions (default 48, knot spacing about 8 days: needed to follow shifts
#'   of a few days in a steep green-up).
#' @return A matrix with `length(s)` rows and `k` columns.
#' @export
year_basis <- function(s, k = 48) {
  h <- 367 / (k - 3)
  knots <- seq(-3 * h, 367 + 3 * h, length.out = k + 4)
  splines::splineDesign(knots, s, ord = 4, outer.ok = TRUE)
}

# Internal: penalty of the season-year curves: second differences (smoothness) and a ridge (shrinkage
# to zero, i.e. towards the prior)
year_penalty <- function(k, lambda, mu) {
  D <- diff(diag(k), differences = 2)
  lambda * crossprod(D) + mu * diag(k)
}

# Internal: X'WX of every pixel for a banded basis (cubic B-splines overlap with 3 neighbours), as
# rows of length k^2
wcross_banded <- function(W, X, band = 3) {
  k <- ncol(X)
  pr <- expand.grid(i = seq_len(k), d = 0:band)
  pr$j <- pr$i + pr$d
  pr <- pr[pr$j <= k, ]
  Zs <- Matrix::Matrix(X[, pr$i, drop = FALSE] * X[, pr$j, drop = FALSE], sparse = TRUE)
  Gb <- as.matrix(W %*% Zs)
  G <- matrix(0, nrow(W), k * k)
  G[, (pr$j - 1) * k + pr$i] <- Gb
  G[, (pr$i - 1) * k + pr$j] <- Gb
  G
}

# Internal: band storage [n, k, bw + 1] (element [, i, d + 1] = A[i, i - d]) of the banded systems of
# the season-year curves: X'WX (from wcross_banded's products) plus the penalty
band_system <- function(W, X, pen, bw = 3) {
  k <- ncol(X)
  n <- nrow(W)
  B <- array(0, c(n, k, bw + 1))
  pr <- expand.grid(i = seq_len(k), d = 0:bw)
  pr$j <- pr$i + pr$d
  pr <- pr[pr$j <= k, ]
  Zs <- Matrix::Matrix(X[, pr$i, drop = FALSE] * X[, pr$j, drop = FALSE], sparse = TRUE)
  Gb <- as.matrix(W %*% Zs)
  for (m in seq_len(nrow(pr))) {
    # element (j, i) of the lower triangle, j = i + d
    B[, pr$j[m], pr$d[m] + 1] <- Gb[, m] + pen[pr$j[m], pr$i[m]]
  }
  B
}

# Internal: batched banded Cholesky factorisation (band storage as in band_system)
chol_band_many <- function(B) {
  d <- dim(B)
  k <- d[2]
  bw <- d[3] - 1
  L <- array(0, d)
  for (j in seq_len(k)) {
    s <- B[, j, 1]
    for (m in seq_len(min(bw, j - 1))) s <- s - L[, j, m + 1]^2
    L[, j, 1] <- sqrt(pmax(s, 1e-10))
    for (dd in seq_len(min(bw, k - j))) {
      i <- j + dd
      v <- B[, i, dd + 1]
      # sum over columns c < j that are within the band of both rows i and j
      for (c0 in seq_len(j - 1)) {
        if (i - c0 > bw || j - c0 > bw) next
        v <- v - L[, i, i - c0 + 1] * L[, j, j - c0 + 1]
      }
      L[, i, dd + 1] <- v / L[, j, 1]
    }
  }
  L
}

# Internal: solves the banded systems given their factors; b: matrix [n, k]
chol_band_solve <- function(L, b) {
  d <- dim(L)
  k <- d[2]
  bw <- d[3] - 1
  y <- matrix(0, d[1], k)
  for (i in seq_len(k)) {
    s <- b[, i]
    for (m in seq_len(min(bw, i - 1))) s <- s - L[, i, m + 1] * y[, i - m]
    y[, i] <- s / L[, i, 1]
  }
  x <- matrix(0, d[1], k)
  for (i in k:1) {
    s <- y[, i]
    for (m in seq_len(min(bw, k - i))) s <- s - L[, i + m, m + 1] * x[, i + m]
    x[, i] <- s / L[, i, 1]
  }
  x
}

# Internal: the data of a block for stages 3-4: observation weights from the screening, standardised
# residuals from the baselines (z, NA as 0 with weight 0), residual scales, baseline coefficients and
# clusters. Built one variable at a time to keep memory low.
pm_block_data <- function(cube, row, nrows, vars, ss, uncertain_weight, screen_args = list()) {
  codes <- do.call(read_screen, c(list(cube, row = row, nrows = nrows), screen_args))
  npix <- nrow(codes)
  ns <- ncol(codes)
  w <- matrix(0, npix, ns)
  w[codes == 1L] <- 1
  w[codes == 2L] <- uncertain_weight
  rm(codes)
  cols <- which(colSums(w) > 0)
  bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")), row = row, nrows = nrows, mat = TRUE)
  cl_file <- file.path(cube$dir, "cluster.tif")
  cl <- if (file.exists(cl_file)) {
    terra::values(terra::rast(cl_file), row = row, nrows = nrows, mat = FALSE)
  } else rep(NA, npix)
  cl[is.na(cl)] <- 0
  out <- list(cols = cols, npix = npix, cl = as.integer(cl), bv = bv)
  if (length(cols) == 0) return(out)
  w <- w[, cols, drop = FALSE]
  refl <- read_cube(cube, row = row, nrows = nrows, bands = index_bands(vars), qa = FALSE)$refl
  if (length(cols) < ns) for (b in names(refl)) refl[[b]] <- refl[[b]][, cols, drop = FALSE]
  ind <- calc_indices(refl, vars)
  rm(refl)
  Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
  scale <- matrix(NA_real_, npix, length(vars), dimnames = list(NULL, vars))
  for (v in vars) scale[, v] <- bv[, paste0(v, "_scale")]
  w[!apply(is.finite(scale), 1, all), ] <- 0
  z <- list()
  for (v in vars) {
    cf <- bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
    z[[v]] <- (ind[[v]] - cf %*% t(Xb)) / scale[, v]
    ind[[v]] <- NA
    w[!is.finite(z[[v]])] <- 0
    }
  rm(ind)
  for (v in vars) z[[v]][w == 0] <- 0
  c(out, list(w = w, z = z, scale = scale))
}

# Internal: a function returning the standardised prior anomalies of a variable for the pixels of a
# block (pixel x scene, NA as 0)
pm_prior_fun <- function(d, priors, sy, s) {
  function(v) {
    P <- prior_at(priors, v, sy, s)[d$cl + 1, , drop = FALSE] / d$scale[, v]
    P[!is.finite(P)] <- 0
    P
  }
}

# Internal: blocks of rows for stages 3-4, sized so that a worker process needs about memmax GB. Per
# pixel, measured on a 501-pixel-wide synthetic site: about `per_scene` bytes per scene of the cube (the
# block data, the residual matrices and their temporaries) plus `per_year` bytes per season-year (the
# banded factors and the season-year coefficients); 12 bytes per pixel-scene for reading the screening
# codes, which include a halo of rows for the local area flags; and about 0.5 GB fixed (R, packages, the
# GDAL cache, the moving-window chunks of read_screen()). max_cells, if given, overrides.
pm_blocks <- function(cube, memmax, per_scene, per_year = 0, n_years = 1, screen_args = list(),
                      max_cells = NULL) {
  if (!is.null(max_cells)) return(cube_blocks(cube, max_cells))
  nc <- cube$meta$ncol
  ns <- nrow(cube$scenes)
  local <- if (is.null(screen_args$local)) TRUE else screen_args$local
  radius <- if (is.null(screen_args$radius)) 300 else screen_args$radius
  h <- if (local) max(1, round(radius / cube$meta$res[1])) else 0
  avail <- memmax * 1e9 - 0.5e9 - 12 * 2 * h * nc * ns
  rows <- floor(avail / (nc * (ns * (per_scene + 12) + per_year * n_years)))
  if (rows < 1) {
    warning("memmax = ", memmax, " GB is too small for one row of ", nc, " pixels and ", ns,
            " scenes; using single rows", call. = FALSE)
    rows <- 1
  }
  cube_blocks(cube, rows * nc)
}

# Internal: limit GDAL's block cache (by default 5 % of the RAM that GDAL sees, in every process: on a
# large node much more than a job's share); returns the old size (MB)
limit_gdal_cache <- function(mb = 256) {
  old <- terra::gdalCache()
  terra::gdalCache(mb)
  invisible(old)
}

#' Cluster priors: the anomalies of every cluster in every season-year
#'
#' Stage 3 of the workflow. For every cluster of [cluster_pixels()] (and for the whole landscape, as
#' cluster 0, used for pixels without a cluster), averages the departures of the kept observations
#' from their pixels' baselines scene by scene (robustly: departures clipped at 3 residual scales),
#' and smooths them into one anomaly curve per season-year. These curves are what pixels borrow in
#' data-poor years ([fit_pixels()]).
#'
#' Years in which a cluster has fewer than 3 scenes with at least `min_n` observations get the
#' landscape's curve for that year.
#'
#' @param cube A screened and clustered `ruska_cube`.
#' @param vars Variables (must have been fitted in [screen_cube()]; default [default_indices()]).
#' @param k Basis size of the season-year curves (see [year_basis()]).
#' @param lambda,mu Smoothness and shrinkage of the cluster curves (relative to the number of scenes).
#' @param min_n Smallest (weighted) number of observations of a cluster in a scene for the scene to
#'   be used.
#' @param uncertain_weight Weight of observations kept as uncertain by the screening (default 0.5).
#' @param screen_args List of arguments for [read_screen()] (area-flag thresholds).
#' @param memmax Approximate memory (GB) per worker, which sets the number of rows per block (default 2).
#' @param max_cells Pixels per block, overriding `memmax`.
#' @param workers Number of parallel workers.
#' @return The priors (invisibly), also saved as `priors.rds` in the cube directory.
#' @export
cluster_priors <- function(cube, vars = default_indices(), k = 48, lambda = 0.3, mu = 0.01, min_n = 20,
                           uncertain_weight = 0.5, screen_args = list(), memmax = 2, max_cells = NULL,
                           workers = 1) {
  cube <- open_cube(cube)
  ss <- readRDS(file.path(cube$dir, "screen.rds"))
  miss <- setdiff(vars, ss$fit_vars)
  if (length(miss)) stop("Not fitted in the screening: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!file.exists(file.path(cube$dir, "clusters.rds"))) stop("Run cluster_pixels() first", call. = FALSE)
  ncl <- nrow(readRDS(file.path(cube$dir, "clusters.rds"))$centers)
  axis <- season_axis(cube)
  ns <- nrow(cube$scenes)
  blocks <- pm_blocks(cube, memmax, 130, screen_args = screen_args, max_cells = max_cells)
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  par <- future::nbrOfWorkers() > 1
  message("Cluster priors: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows")
  parts <- future.apply::future_lapply(seq_len(nrow(blocks)), function(b) {
    if (par) limit_gdal_cache()
    d <- pm_block_data(cube, blocks$row[b], blocks$nrows[b], vars, ss, uncertain_weight, screen_args)
    S <- lapply(vars, function(v) matrix(0, ncl + 1, ns))
    N <- lapply(vars, function(v) matrix(0, ncl + 1, ns))
    names(S) <- names(N) <- vars
    if (length(d$cols) == 0) return(list(S = S, N = N))
    M <- matrix(0, d$npix, ncl + 1)
    M[, 1] <- 1
    inc <- d$cl > 0
    M[cbind(which(inc), d$cl[inc] + 1)] <- 1
    for (v in vars) {
      rc <- pmax(pmin(d$z[[v]], 3), -3) * d$scale[, v]
      rc[d$w == 0] <- 0
      S[[v]][, d$cols] <- crossprod(M, d$w * rc)
      N[[v]][, d$cols] <- crossprod(M, d$w)
    }
    list(S = S, N = N)
  }, future.seed = TRUE)
  S <- lapply(vars, function(v) Reduce(`+`, lapply(parts, function(p) p$S[[v]])))
  N <- lapply(vars, function(v) Reduce(`+`, lapply(parts, function(p) p$N[[v]])))
  names(S) <- names(N) <- vars

  ny <- length(axis$years)
  coef <- list()
  for (v in vars) {
    a <- S[[v]] / N[[v]]
    a[N[[v]] < min_n] <- NA
    cf <- array(0, c(ncl + 1, ny, k))
    for (c0 in c(0, seq_len(ncl))) {
      for (yi in seq_len(ny)) {
        j <- which(axis$season_year == axis$years[yi] & !is.na(a[c0 + 1, ]))
        if (length(j) < 3) {
          if (c0 > 0) cf[c0 + 1, yi, ] <- cf[1, yi, ]
          next
        }
        X <- year_basis(axis$s[j], k)
        A <- crossprod(X) + length(j) / k * year_penalty(k, lambda, mu)
        cf[c0 + 1, yi, ] <- solve(A, crossprod(X, a[c0 + 1, j]))
      }
    }
    coef[[v]] <- cf
  }
  priors <- list(axis = axis, k = k, vars = vars, n_clusters = ncl, coef = coef, N = N,
                 settings = list(lambda = lambda, mu = mu, min_n = min_n, uncertain_weight = uncertain_weight,
                                 screen_args = screen_args), created = Sys.time())
  saveRDS(priors, file.path(cube$dir, "priors.rds"))
  message("Cluster priors written: ", ncl, " clusters, ", ny, " season-years")
  invisible(priors)
}

# Internal: prior anomalies of every cluster (rows, cluster 0 first) at given scenes or days
prior_at <- function(priors, v, season_year, s) {
  yi <- match(season_year, priors$axis$years)
  X <- year_basis(s, priors$k)
  out <- matrix(0, priors$n_clusters + 1, length(s))
  for (y in unique(yi[!is.na(yi)])) {
    j <- which(yi == y)
    out[, j] <- priors$coef[[v]][, y, , drop = TRUE] %*% t(X[j, , drop = FALSE])
  }
  out
}

# Internal: the core fit of a block, one variable at a time and one season-year at a time, so that only
# a few pixel x scene matrices are in memory at once. z: list (variable) of pixel x scene matrices of
# standardised residuals (NA as 0); Pfun(v): the standardised prior anomalies of variable v (pixel x
# scene, NA as 0); W: weights; Xy, jy: basis and scene columns of every season-year. Returns b (pixel x
# variable), g (list variable -> list year -> pixel x k), the final weights and, with keep_pred, the
# predictions b * P + own anomaly (list variable -> pixel x scene).
pm_fit_core <- function(z, Pfun, W, Xy, jy, pen, rho, niter = 3, robust = TRUE, keep_pred = FALSE) {
  vars <- names(z)
  npix <- nrow(W)
  ny <- length(Xy)
  W0 <- W
  passes <- if (robust) 2 else 1
  for (pass in seq_len(passes)) {
    last <- pass == passes
    L <- lapply(seq_len(ny), function(y) {
      if (!length(jy[[y]])) return(NULL)
      chol_band_many(band_system(W[, jy[[y]], drop = FALSE], Xy[[y]], pen))
    })
    b <- matrix(1, npix, length(vars), dimnames = list(NULL, vars))
    g <- lapply(vars, function(v) vector("list", ny))
    names(g) <- vars
    pred <- NULL
    if (last && keep_pred) {
      pred <- lapply(vars, function(v) matrix(0, npix, ncol(W)))
      names(pred) <- vars
    }
    e2 <- if (!last) matrix(0, npix, ncol(W)) else NULL
    for (v in vars) {
      P <- Pfun(v)
      for (it in seq_len(niter)) {
        num <- den <- 0
        for (y in seq_len(ny)) {
          j <- jy[[y]]
          if (!length(j)) next
          Wj <- W[, j, drop = FALSE]
          Pj <- P[, j, drop = FALSE]
          zj <- z[[v]][, j, drop = FALSE]
          g[[v]][[y]] <- chol_band_solve(L[[y]], (Wj * (zj - b[, v] * Pj)) %*% Xy[[y]])
          WP <- Wj * Pj
          num <- num + rowSums(WP * (zj - g[[v]][[y]] %*% t(Xy[[y]])))
          den <- den + rowSums(WP * Pj)
        }
        b[, v] <- (num + rho) / (den + rho)
      }
      if (!last || keep_pred) {
        for (y in seq_len(ny)) {
          j <- jy[[y]]
          if (!length(j)) next
          pj <- b[, v] * P[, j, drop = FALSE] + g[[v]][[y]] %*% t(Xy[[y]])
          if (!last) e2[, j] <- e2[, j] + (z[[v]][, j, drop = FALSE] - pj)^2
          if (!is.null(pred)) pred[[v]][, j] <- pj
        }
      }
      rm(P)
    }
    if (!last) {
      W <- W0 * biweight(sqrt(e2 / length(vars)), 4)
      rm(e2)
    }
  }
  list(b = b, g = g, w = W, pred = pred)
}

# Internal: metrics of curves (pixel x day matrix on the days sg of the season-year): mean, peak,
# timing of the peak (middle of the days within 10 % of the amplitude from it), and the days when the curve first rises above and last falls below half-way
# between its value at the window edge and the peak
curve_metrics <- function(cv, sg, start_doy) {
  n <- nrow(cv)
  ng <- ncol(cv)
  ok <- stats::complete.cases(cv)
  out <- matrix(NA_real_, n, 5, dimnames = list(NULL, c("mean", "peak", "peak_doy", "up_doy", "down_doy")))
  if (!any(ok)) return(out)
  x <- cv[ok, , drop = FALSE]
  m <- nrow(x)
  pk <- max.col(x, ties.method = "first")
  peak <- x[cbind(seq_len(m), pk)]
  # timing of the peak: the middle of the days within 10 % of the amplitude from the peak (stable on
  # flat-topped curves, where the single highest day is arbitrary)
  amp <- peak - pmin(x[, 1], x[, ng])
  near <- x >= peak - 0.1 * amp
  pk_mid <- round(rowSums(near * matrix(seq_len(ng), m, ng, byrow = TRUE)) / pmax(rowSums(near), 1))
  thr_up <- x[, 1] + 0.5 * (peak - x[, 1])
  thr_dn <- x[, ng] + 0.5 * (peak - x[, ng])
  idx <- matrix(seq_len(ng), m, ng, byrow = TRUE)
  above_up <- x >= thr_up & idx <= pk
  above_dn <- x >= thr_dn & idx >= pk
  up <- max.col(above_up, ties.method = "first")
  dn <- ng + 1 - max.col(above_dn[, ng:1, drop = FALSE], ties.method = "first")
  out[ok, "mean"] <- rowMeans(x)
  out[ok, "peak"] <- peak
  out[ok, "peak_doy"] <- season_doy(sg[pk_mid], start_doy)
  out[ok, "up_doy"] <- season_doy(sg[up], start_doy)
  out[ok, "down_doy"] <- season_doy(sg[dn], start_doy)
  out
}

#' Fit the pixel models
#'
#' Stage 4 of the workflow. For every pixel and variable, fits
#' `y = base(doy) + b * A_c(t) + g_y(s) + e`: the pixel's typical curve (stage 1), its sensitivity `b`
#' to the anomaly `A_c` of its cluster in the season-year (stage 3, [cluster_priors()]), and its own
#' anomaly `g_y` in the season-year, a smooth curve shrunk towards zero. Fitted on standardised
#' residuals with the screening's weights (uncertain observations down-weighted), with one robust
#' reweighting.
#'
#' From the fitted curves, metrics of every season-year are computed over the landscape's season
#' window (see [season_axis()]): the season mean, the peak and its day, and the days on which the curve
#' rises above and falls below half-way between its value at the window edge and the peak. The same
#' metrics of the typical curve, and the number of kept observations of every pixel-year in the window
#' (data support), are written too. Anomalies are year metrics minus typical metrics.
#'
#' Writes into the cube directory, for every variable: `metrics_<var>.tif` (layers `typical_mean`,
#' `typical_peak`, `typical_peak_doy`, `typical_up_doy`, `typical_down_doy`, then the same for every
#' season-year, e.g. `2021_peak`) and `fit_<var>.tif` (`b` and the coefficients of the season-year
#' curves); and `support.tif` (kept observations per pixel-year in the window, e.g. `2021_n`).
#'
#' @param cube A screened, clustered `ruska_cube` with cluster priors.
#' @param vars Variables (default: those of the priors).
#' @param lambda,mu Smoothness and shrinkage (towards the prior) of the pixels' season-year curves, in
#'   units of observation precision (see [calibrate_pixel_model()]).
#' @param rho Shrinkage of the sensitivity `b` towards 1.
#' @param uncertain_weight Weight of observations kept as uncertain (default: as in the priors).
#' @param robust One robust reweighting (default TRUE).
#' @param step Spacing (days) of the daily grid for the metrics.
#' @param screen_args List of arguments for [read_screen()] (default: as in the priors).
#' @param memmax Approximate memory (GB) per worker, which sets the number of rows per block (default 2).
#'   The main R session needs a few GB more for the results of a batch of blocks, so with `w`
#'   workers plan for about `w * memmax + 4` GB in total.
#' @param max_cells Pixels per block, overriding `memmax`.
#' @param workers Number of parallel workers.
#' @return The cube, invisibly.
#' @export
fit_pixels <- function(cube, vars = NULL, lambda = 1, mu = 3, rho = 10, uncertain_weight = NULL,
                       robust = TRUE, step = 2, screen_args = NULL, memmax = 2, max_cells = NULL, workers = 1) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, "priors.rds")
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  priors <- readRDS(pf)
  ss <- readRDS(file.path(cube$dir, "screen.rds"))
  if (is.null(vars)) vars <- priors$vars
  miss <- setdiff(vars, priors$vars)
  if (length(miss)) stop("No priors for: ", paste(miss, collapse = ", "), call. = FALSE)
  if (is.null(uncertain_weight)) uncertain_weight <- priors$settings$uncertain_weight
  if (is.null(screen_args)) screen_args <- priors$settings$screen_args
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  pen <- year_penalty(k, lambda, mu)
  sg <- seq(axis$window[1], axis$window[2], by = step)

  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  # striped, not tiled: blocks of rows then complete whole strips instead of keeping partly written
  # tiles of hundreds of layers in memory
  wopt <- setdiff(cube_gdal_options(), "TILED=YES")
  mnames <- c(paste0("typical_", c("mean", "peak", "peak_doy", "up_doy", "down_doy")),
              as.vector(t(outer(years, c("mean", "peak", "peak_doy", "up_doy", "down_doy"), paste, sep = "_"))))
  fnames <- c("b", as.vector(t(outer(years, sprintf("g%02d", seq_len(k)), paste, sep = "_"))))
  open_out <- function(name, lyr) {
    r <- terra::rast(tmpl, nlyrs = length(lyr))
    names(r) <- lyr
    terra::writeStart(r, file.path(cube$dir, name), overwrite = TRUE, datatype = "FLT4S", gdal = wopt)
    r
  }
  out_m <- lapply(vars, function(v) open_out(paste0("metrics_", v, ".tif"), mnames))
  out_f <- lapply(vars, function(v) open_out(paste0("fit_", v, ".tif"), fnames))
  names(out_m) <- names(out_f) <- vars
  out_s <- open_out("support.tif", paste0(years, "_n"))

  settings <- list(vars = vars, lambda = lambda, mu = mu, rho = rho, uncertain_weight = uncertain_weight,
                   robust = robust, step = step, screen_args = screen_args)
  blocks <- pm_blocks(cube, memmax, 170, 5000, ny, screen_args, max_cells)
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  nw <- max(1, future::nbrOfWorkers())
  par <- nw > 1
  message("Pixel models: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows")
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  for (bt in batches) {
    res <- future.apply::future_lapply(bt, function(b) {
      if (par) limit_gdal_cache()
      fit_block(cube, blocks$row[b], blocks$nrows[b], vars, ss, priors, settings, pen, sg)
    }, future.seed = TRUE)
    for (i in seq_along(bt)) {
      b <- bt[i]
      for (v in vars) {
        terra::writeValues(out_m[[v]], res[[i]]$metrics[[v]], blocks$row[b], blocks$nrows[b])
        terra::writeValues(out_f[[v]], res[[i]]$coef[[v]], blocks$row[b], blocks$nrows[b])
      }
      terra::writeValues(out_s, res[[i]]$support, blocks$row[b], blocks$nrows[b])
    }
    rm(res)
  }
  for (v in vars) {
    terra::writeStop(out_m[[v]])
    terra::writeStop(out_f[[v]])
  }
  terra::writeStop(out_s)
  saveRDS(c(settings, list(created = Sys.time())), file.path(cube$dir, "pixelfit.rds"))
  message("Pixel models written: ", length(vars), " variables, ", ny, " season-years")
  invisible(cube)
}

# Internal: pixel models of one block
fit_block <- function(cube, row, nrows, vars, ss, priors, settings, pen, sg) {
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  d <- pm_block_data(cube, row, nrows, vars, ss, settings$uncertain_weight, settings$screen_args)
  npix <- d$npix
  doy_g <- season_doy(sg, axis$start_doy)
  Xg <- year_basis(sg, k)
  Xbg <- cyclic_basis(doy_g, ss$k)
  metrics <- coef <- list()
  support <- matrix(0, npix, ny)
  fit <- NULL
  if (length(d$cols)) {
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    fit <- pm_fit_core(d$z, pm_prior_fun(d, priors, sy, axis$s[cols]), d$w, Xy, jy, pen, settings$rho,
                       robust = settings$robust)
    d$z <- NULL
    inwin <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
    for (y in seq_len(ny)) support[, y] <- rowSums(d$w[, jy[[y]][inwin[jy[[y]]]], drop = FALSE] > 0)
  }
  for (v in vars) {
    cf <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
    base_g <- cf %*% t(Xbg)
    sc <- d$bv[, paste0(v, "_scale")]
    mv <- curve_metrics(base_g, sg, axis$start_doy)
    gv <- matrix(NA_real_, npix, ny * k)
    bv <- rep(NA_real_, npix)
    for (y in seq_len(ny)) {
      cv <- base_g
      if (!is.null(fit) && !is.null(fit$g[[v]][[y]])) {
        Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
        cv <- base_g + fit$b[, v] * Ag + sc * (fit$g[[v]][[y]] %*% t(Xg))
        gv[, (y - 1) * k + seq_len(k)] <- fit$g[[v]][[y]]
      } else if (!is.null(fit)) {
        Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
        cv <- base_g + fit$b[, v] * Ag
      }
      mv <- cbind(mv, curve_metrics(cv, sg, axis$start_doy))
    }
    if (!is.null(fit)) bv <- fit$b[, v]
    metrics[[v]] <- mv
    coef[[v]] <- cbind(bv, gv)
  }
  list(metrics = metrics, coef = coef, support = support)
}

#' Fitted curves of one pixel
#'
#' Reconstructs the fitted curves of one pixel from the stored pixel models, for plotting: the curve
#' of every season-year, the typical curve and the observations with their screening codes.
#'
#' @param cube A `ruska_cube` with pixel models ([fit_pixels()]).
#' @param cell Cell number of the pixel (or `x`, `y`).
#' @param x,y Coordinates of the pixel.
#' @param var Variable (default "ndvi").
#' @param step Spacing (days) of the curves.
#' @return A list: `curves` (data frame: season-year, date, day of year, fitted value, typical value,
#'   prior part `b * A_c`) and `obs` (the pixel series of [pixel_series()] with `season_year`).
#' @export
pixel_fit <- function(cube, cell = NULL, x = NULL, y = NULL, var = "ndvi", step = 1) {
  cube <- open_cube(cube)
  priors <- readRDS(file.path(cube$dir, "priors.rds"))
  ss <- readRDS(file.path(cube$dir, "screen.rds"))
  obs <- pixel_series(cube, x = x, y = y, cell = cell, indices = priors$vars)
  cell <- obs$cell[1]
  axis <- priors$axis
  k <- priors$k
  bv <- terra::extract(terra::rast(file.path(cube$dir, "baseline.tif")), cell)
  fv <- unlist(terra::extract(terra::rast(file.path(cube$dir, paste0("fit_", var, ".tif"))), cell))
  clf <- file.path(cube$dir, "cluster.tif")
  cl <- if (file.exists(clf)) unlist(terra::extract(terra::rast(clf), cell)) else NA
  cl <- ifelse(is.na(cl), 0L, as.integer(cl))
  cf <- as.matrix(bv[, paste0(var, sprintf("_c%02d", seq_len(ss$k)))])
  sc <- bv[[paste0(var, "_scale")]]
  sg <- seq(axis$window[1], axis$window[2], by = step)
  doy_g <- season_doy(sg, axis$start_doy)
  base_g <- as.vector(cf %*% t(cyclic_basis(doy_g, ss$k)))
  curves <- list()
  for (yi in seq_along(axis$years)) {
    yr <- axis$years[yi]
    A <- prior_at(priors, var, rep(yr, length(sg)), sg)[cl + 1, ]
    g <- fv[1 + (yi - 1) * k + seq_len(k)]
    own <- if (all(is.na(g))) 0 else as.vector(year_basis(sg, k) %*% g) * sc
    pri <- fv[1] * A
    start <- as.Date(sprintf("%d-01-01", yr)) + (axis$start_doy - 1)
    curves[[yi]] <- data.frame(season_year = yr, date = start + sg - 1, doy = doy_g,
                               fitted = base_g + pri + own, typical = base_g, prior = pri)
  }
  obs$season_year <- axis$season_year
  list(curves = do.call(rbind, curves), obs = obs)
}

#' Calibrate the smoothness and shrinkage of the pixel models
#'
#' Chooses `lambda` and `mu` of [fit_pixels()] by cross-validation: on a sample of rows, a share of the
#' kept observations is held out, the pixel models are fitted with every combination of the candidate
#' values, and the held-out observations are predicted. Small `mu` lets pixels follow their own data;
#' large `mu` pulls them towards their typical curve plus their cluster's anomaly.
#'
#' @param cube A `ruska_cube` with cluster priors.
#' @param vars Variables to evaluate (default "ndvi").
#' @param lambda,mu Candidate values.
#' @param n_rows Number of randomly chosen rows (default 10).
#' @param holdout Share of kept observations held out (default 0.1).
#' @param rho Shrinkage of `b` (as in [fit_pixels()]).
#' @param seed Random seed.
#' @return A data frame with one row per combination and the root mean square error of the held-out
#'   observations (in index units, per variable and averaged over variables after scaling by each
#'   variable's median residual scale), sorted from best to worst.
#' @export
calibrate_pixel_model <- function(cube, vars = "ndvi", lambda = c(1, 3, 10, 30), mu = c(0.1, 0.3, 1, 3, 10),
                                  n_rows = 10, holdout = 0.1, rho = 10, seed = 1) {
  cube <- open_cube(cube)
  priors <- readRDS(file.path(cube$dir, "priors.rds"))
  ss <- readRDS(file.path(cube$dir, "screen.rds"))
  axis <- priors$axis
  k <- priors$k
  set.seed(seed)
  rows <- sort(sample.int(cube$meta$nrow, min(n_rows, cube$meta$nrow)))
  grid <- expand.grid(lambda = lambda, mu = mu)
  sse <- matrix(0, nrow(grid), length(vars), dimnames = list(NULL, vars))
  nobs <- numeric(length(vars))
  scl <- matrix(NA_real_, 0, length(vars))
  for (r in rows) {
    d <- pm_block_data(cube, r, 1, vars, ss, priors$settings$uncertain_weight, priors$settings$screen_args)
    if (!length(d$cols)) next
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(axis$years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    Pfun <- pm_prior_fun(d, priors, sy, axis$s[cols])
    ho <- d$w > 0 & matrix(stats::runif(length(d$w)) < holdout, nrow(d$w))
    wt <- d$w
    wt[ho] <- 0
    scl <- rbind(scl, d$scale)
    for (gi in seq_len(nrow(grid))) {
      fit <- pm_fit_core(d$z, Pfun, wt, Xy, jy, year_penalty(k, grid$lambda[gi], grid$mu[gi]), rho,
                         robust = FALSE, keep_pred = TRUE)
      for (v in vars) {
        e <- (d$z[[v]] - fit$pred[[v]]) * d$scale[, v]
        sse[gi, v] <- sse[gi, v] + sum(e[ho]^2, na.rm = TRUE)
      }
    }
    for (v in seq_along(vars)) nobs[v] <- nobs[v] + sum(ho)
  }
  rmse <- sqrt(sweep(sse, 2, pmax(nobs, 1), "/"))
  med <- apply(scl, 2, stats::median, na.rm = TRUE)
  out <- cbind(grid, rmse, rel = rowMeans(sweep(rmse, 2, med, "/")))
  out[order(out$rel), , drop = FALSE]
}
