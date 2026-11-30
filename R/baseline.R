# ==========================================================================
# Stage 1: robust seasonal baseline per pixel
#
# Each variable (bands and indices) of a pixel is fitted with one smooth
# seasonal curve over day of year, pooled over all years: a cyclic cubic
# P-spline (periodic B-splines with a second-order difference penalty). The
# baseline is the pixel's typical seasonal course; departures from it are what
# the screening (stage 2) examines.
#
# All pixels of a block share the basis, so X'WX of every pixel comes from one
# matrix product (W %*% Z, Z holding the products of basis columns), and the
# small penalised systems are solved with a batched Cholesky factorisation,
# vectorised over pixels. All variables share the observation weights, so
# one factorisation per pixel serves them all.
#
# Robustness: iteratively reweighted fits with a biweight on a combined
# standardised residual of the screening variables, so that an observation
# contaminated in one band is downweighted in all.
# ==========================================================================

#' Cyclic cubic B-spline basis over the year
#'
#' Periodic cubic B-splines with `k` equally spaced knots over a period of 365.25 days. The basis
#' functions sum to one everywhere, so no separate intercept is needed.
#'
#' @param doy Day of year (may be fractional).
#' @param k Number of basis functions (knots), default 24 (spacing about 15 days).
#' @param period Length of the cycle in days (default 365.25).
#' @return A matrix with `length(doy)` rows and `k` columns.
#' @export
#' @examples
#' X <- cyclic_basis(1:365, k = 12)
#' range(rowSums(X))
cyclic_basis <- function(doy, k = 24, period = 365.25) {
  h <- period / k
  u <- outer(doy, (seq_len(k) - 1) * h, "-") / h       # distance to each knot, in knot spacings
  u <- ((u + k / 2) %% k) - k / 2                      # periodic: wrapped to [-k/2, k/2)
  a <- abs(u)
  out <- ifelse(a < 1, 2 / 3 - a^2 + a^3 / 2, ifelse(a < 2, (2 - a)^3 / 6, 0))
  matrix(out, nrow = length(doy), ncol = k)
}

# Internal: cyclic first-order difference penalty matrix (k x k). Added (weight kappa) to the
# second-order penalty, so that the curve bridges long gaps without data (e.g. snow-covered winters)
# nearly flat between the values at their ends, instead of extrapolating the steep slopes of green-up
# and senescence into the gap.
cyclic_penalty1 <- function(k) {
  D <- matrix(0, k, k)
  for (i in seq_len(k)) {
    D[i, i] <- -1
    D[i, (i %% k) + 1] <- 1
  }
  crossprod(D)
}

# Internal: cyclic second-order difference penalty matrix (k x k)
cyclic_penalty <- function(k) {
  D <- matrix(0, k, k)
  for (i in seq_len(k)) {
    D[i, ((i - 2) %% k) + 1] <- 1
    D[i, i] <- -2
    D[i, (i %% k) + 1] <- 1
  }
  crossprod(D)
}

# Internal: batched Cholesky factorisation. A: array [n, p, p] of symmetric positive definite
# matrices. Returns the lower factors L (array [n, p, p]).
chol_many <- function(A) {
  n <- dim(A)[1]
  p <- dim(A)[2]
  L <- array(0, c(n, p, p))
  for (j in seq_len(p)) {
    s <- A[, j, j]
    if (j > 1) s <- s - rowSums(L[, j, seq_len(j - 1), drop = FALSE]^2)
    d <- sqrt(pmax(s, 1e-10))
    L[, j, j] <- d
    if (j < p) {
      for (i in (j + 1):p) {
        v <- A[, i, j]
        if (j > 1) v <- v - rowSums(L[, i, seq_len(j - 1), drop = FALSE] * L[, j, seq_len(j - 1), drop = FALSE])
        L[, i, j] <- v / d
      }
    }
  }
  L
}

# Internal: solves A x = b for all n systems, given the Cholesky factors of A. b: matrix [n, p].
chol_solve_many <- function(L, b) {
  n <- dim(L)[1]
  p <- dim(L)[2]
  y <- matrix(0, n, p)
  for (i in seq_len(p)) {
    s <- b[, i]
    if (i > 1) s <- s - rowSums(matrix(L[, i, seq_len(i - 1)], n) * y[, seq_len(i - 1), drop = FALSE])
    y[, i] <- s / L[, i, i]
  }
  x <- matrix(0, n, p)
  for (i in p:1) {
    s <- y[, i]
    if (i < p) s <- s - rowSums(matrix(L[, (i + 1):p, i], n) * x[, (i + 1):p, drop = FALSE])
    x[, i] <- s / L[, i, i]
  }
  x
}

# Internal: Tukey's biweight
biweight <- function(u, c) ifelse(abs(u) < c, (1 - (u / c)^2)^2, 0)

# Smallest residual scales, by variable (keeps a pixel with few, very consistent observations from
# getting a near-zero scale)
min_scale <- function(vars) {
  vapply(vars, function(v) switch(v, ndvi = 0.02, nirv = 0.01, ndmi = 0.02, cire = 0.1, psri = 0.02,
                                  mari = 0.2, rcc = 0.005, gcc = 0.005, ndsi = 0.02, 0.004), numeric(1))
}

#' Fit robust seasonal baselines for a block of pixels
#'
#' Fits every variable of every pixel with a smooth seasonal curve (cyclic P-spline over day of
#' year, pooled over years), with shared, robust observation weights. Used by [screen_cube()]; exported
#' for inspection.
#'
#' The smoothing penalty is scaled by the amount of data of each pixel (`lambda` times the summed
#' weights divided by the number of basis functions), so that pixels with many and few observations
#' get curves of similar smoothness. It combines second-order differences (smoothness) with
#' first-order differences (weight `kappa`), which make the curve bridge long gaps without
#' observations (e.g. snow-covered winters) nearly flat instead of overshooting.
#'
#' The baseline is only meaningful where the pixel has observations: the largest gap in its clear
#' observations over the year (the unobserved season) is returned as `gap_start`, `gap_end`.
#'
#' @param Y Named list of pixel x scene matrices (variables to fit; NA = missing).
#' @param w0 Pixel x scene matrix of prior weights (0 = not used).
#' @param doy Day of year of the scenes.
#' @param screen_vars Variables whose standardised residuals are combined for the robust weights.
#' @param k Number of basis functions.
#' @param lambda Smoothing parameter (relative, see Details).
#' @param kappa Weight of the first-order penalty (see Details).
#' @param niter Number of robust iterations.
#' @param c Biweight tuning constant for the combined standardised residual.
#' @return A list: `coef` (named list of pixel x k coefficient matrices), `scale` (pixel x variable
#'   matrix of robust residual scales), `w` (final robust weights, pixel x scene), `n` (number of
#'   observations with prior weight per pixel), `gap_start`, `gap_end` (day of year of the start and
#'   end of the largest gap in the clear observations; NA if no gap of at least 30 days), `k`.
#' @export
fit_baseline <- function(Y, w0, doy, screen_vars = names(Y), k = 36, lambda = 0.03, kappa = 3, niter = 4,
                         c = 4) {
  vars <- names(Y)
  npix <- nrow(w0)
  w0[is.na(w0)] <- 0
  for (v in vars) w0[is.na(Y[[v]])] <- 0
  X <- cyclic_basis(doy, k)
  S <- cyclic_penalty(k) + kappa * cyclic_penalty1(k)
  # cubic B-splines overlap only with their 3 neighbours on each side: X'WX is (cyclically) banded,
  # so only the products of overlapping basis functions are needed; X and these products are sparse
  pr <- expand.grid(i = seq_len(k), d = 0:3)
  pr$j <- ((pr$i - 1 + pr$d) %% k) + 1
  Zs <- Matrix::Matrix(X[, pr$i, drop = FALSE] * X[, pr$j, drop = FALSE], sparse = TRUE)
  Xs <- Matrix::Matrix(X, sparse = TRUE)
  tXs <- Matrix::t(Xs)
  idx_ij <- (pr$j - 1) * k + pr$i          # positions of (i, j) and (j, i) in a k x k matrix
  idx_ji <- (pr$i - 1) * k + pr$j
  Y0 <- lapply(Y, function(m) { m[is.na(m)] <- 0; m })
  smin <- min_scale(vars)
  w <- w0
  n_obs <- rowSums(w0 > 0)
  scale <- matrix(NA_real_, npix, length(vars), dimnames = list(NULL, vars))
  for (it in seq_len(niter)) {
    sw <- rowSums(w)
    Gb <- as.matrix(w %*% Zs)                          # the banded part of X'WX of every pixel
    G <- matrix(0, npix, k * k)
    G[, idx_ij] <- Gb
    G[, idx_ji] <- Gb
    G <- G + outer(lambda * pmax(sw, 1) / k, as.vector(S)) + outer(rep(1e-8, npix), as.vector(diag(k)))
    L <- chol_many(array(G, c(npix, k, k)))
    # the robust iterations need only the screening variables; the others are fitted at the end
    fv <- if (it < niter) screen_vars else vars
    coef <- lapply(fv, function(v) chol_solve_many(L, as.matrix((w * Y0[[v]]) %*% Xs)))
    names(coef) <- fv
    # robust weights from the combined standardised residual of the screening variables
    d2 <- 0
    for (v in fv) {
      r <- Y0[[v]] - as.matrix(coef[[v]] %*% tXs)
      s <- sqrt(rowSums(w * r^2) / pmax(sw, 1))
      s <- pmax(ifelse(is.finite(s), s, smin[[v]]), smin[[v]])
      scale[, v] <- s
      if (v %in% screen_vars) d2 <- d2 + (r / s)^2
    }
    d <- sqrt(d2 / length(screen_vars))
    if (it < niter) w <- w0 * biweight(d, c)
  }
  gap <- season_gap(w0 > 0, doy)
  list(coef = coef[vars], scale = scale, w = w, n = n_obs, gap_start = gap$start, gap_end = gap$end, k = k)
}

#' Evaluate fitted baselines
#'
#' @param coef A pixel x k coefficient matrix (one variable of [fit_baseline()]).
#' @param doy Days of year to evaluate.
#' @return A pixel x `length(doy)` matrix.
#' @export
predict_baseline <- function(coef, doy) {
  coef %*% t(cyclic_basis(doy, ncol(coef)))
}

# Internal: the largest gap in the observations of every pixel over the year (circular, in 5-day bins).
# obs: pixel x scene logical matrix. Returns the day of year of the gap's start and end (NA if the gap is
# shorter than min_gap days).
season_gap <- function(obs, doy, bin = 5, min_gap = 30) {
  nb <- ceiling(366 / bin)
  b <- pmin(nb, floor((doy - 1) / bin) + 1)
  B <- matrix(0, length(doy), nb)
  B[cbind(seq_along(doy), b)] <- 1
  has <- (obs * 1) %*% B > 0                      # pixel x bin: any observation in the bin
  npix <- nrow(has)
  run <- best <- best_end <- numeric(npix)
  # two passes over the bins, so that a gap over the turn of the year is counted whole
  for (i in c(seq_len(nb), seq_len(nb))) {
    run <- ifelse(has[, i], 0, pmin(run + 1, nb))
    better <- run > best
    best[better] <- run[better]
    best_end[better] <- i
  }
  ok <- best * bin >= min_gap & best < nb
  start <- ((best_end - best) %% nb) * bin + 1
  end <- best_end * bin
  list(start = ifelse(ok, start, NA_real_), end = ifelse(ok, end, NA_real_))
}

# Internal: is a day of year inside the gap [start, end] (circular)?
in_gap <- function(doy, start, end) {
  ifelse(is.na(start), FALSE, ifelse(start <= end, doy >= start & doy <= end, doy >= start | doy <= end))
}
