# ==========================================================================
# Relative change: how each pixel's position within its landscape has changed over the years
#
# Every scene is compared with itself: a pixel's observation minus what the scene shows for pixels of the
# same typical level at the same date (scene-wide terms), minus the pixel's own typical seasonal curve.
# Everything that is shared by a scene cancels (sensor offsets and gains that depend on the level only,
# haze and atmospheric correction, sun elevation, the year's general phenology), so the method needs no
# sensor harmonisation and works with indices whose absolute values cannot be harmonised (brightness,
# visible-band ratios). What it cannot see is landscape-wide change, and change that follows the typical
# level exactly (absorbed by the scene's level terms). Pixel-specific effects of acquisition geometry
# (terrain x overpass time) do not cancel: check the aspect diagnostics.
# ==========================================================================

# Internal: default index window within the season window (fractions of it): colour indices in the
# second half (autumn), everything else in the middle of the season (from a fifth to 85 %). At the edges a
# pixel's relative position depends on that year's timing at that pixel (snowmelt pattern, green-up),
# which made sparse years with edge scenes look like episodes (Kilpisjarvi TM years)
rc_default_window <- function(v) {
  if (v %in% c("psri", "mari", "ari", "rgr", "rcc")) c(0.5, 1) else c(0.2, 0.85)
}

#' Indices for relative change
#'
#' The indices that [relative_change()] uses by default for a cube: greenness, moisture and disturbance
#' (NDVI, NIRv, NDMI, NBR), surface brightness and water (BITM, SWM), and colour: PSRI, mARI and ARI
#' where the cube has red-edge bands (Sentinel-2), the red-green ratio RGR where it does not (Landsat).
#'
#' @param cube A `ruska_cube` or its directory.
#' @return Character vector of index names.
#' @export
relchange_indices <- function(cube) {
  cube <- open_cube(cube)
  ix <- c("ndvi", "nirv", "ndmi", "nbr", "bitm", "swm", "psri", "mari", "ari")
  have <- intersect(cube$meta$variables, s2_band_order)
  ok <- ix[vapply(ix, function(i) all(.ruska_indices[[i]]$bands %in% have), logical(1))]
  if (!all(c("psri", "mari") %in% ok) && all(c("B03", "B04") %in% have)) ok <- c(ok, "rgr")
  ok
}

# Internal: sensor class of every scene ("S2" for Sentinel-2 cubes)
rc_sensors <- function(cube) {
  if (is.null(cube$scenes$sensor)) return(rep("S2", nrow(cube$scenes)))
  # early TM is not split here: relative change identifies its sensor terms from shared years, and TM0 shares
  # none, so its level function would absorb real change of 1984-1998
  sensor_class(cube$scenes, split_tm = FALSE)
}

# Internal: cubic B-spline basis (nseg + 3 functions) on [0, 1] and its derivative (per unit of u)
rc_basis <- function(u, k) {
  nseg <- k - 3
  x <- pmin(pmax(u, 0), 1 - 1e-9) * nseg
  i0 <- floor(x)
  f <- x - i0
  B <- D <- matrix(0, length(u), k)
  BB <- bspline4(f)
  dB <- bspline4_deriv(f)
  for (o in 0:3) {
    B[cbind(seq_along(u), i0 + o + 1)] <- BB[[o + 1]]
    D[cbind(seq_along(u), i0 + o + 1)] <- dB[[o + 1]] * nseg
  }
  list(B = B, D = D)
}

# Internal: robust residual scale per row (NA ignored): from the mean absolute residual, winsorised at 3
# scales and iterated twice (as fast as means; row medians were a quarter of the run time)
rc_rowscale <- function(E) {
  A <- abs(E)
  ok <- is.finite(A)
  A[!ok] <- 0
  n <- pmax(rowSums(ok), 1)
  s <- 1.2533 * rowSums(A) / n
  for (it in 1:2) s <- 1.2533 * rowSums(pmin(A, 3 * s)) / n / 0.97
  s[rowSums(ok) == 0] <- NA
  s
}

# Internal: penalised least-squares fits of each pixel's typical curve over the window position u.
# Y, W: pixel x scene (W = 0 for unused observations); B: scene x k basis; returns coefficients (pixel x k)
rc_fit_curves <- function(Y, W, B, lambda) {
  k <- ncol(B)
  P <- crossprod(diff(diag(k), differences = 2))
  ij <- which(upper.tri(diag(k), diag = TRUE), arr.ind = TRUE)
  BB <- B[, ij[, 1], drop = FALSE] * B[, ij[, 2], drop = FALSE]
  WB <- W %*% BB
  R <- (W * Y) %*% B
  sw <- rowSums(W)
  cf <- matrix(NA_real_, nrow(Y), k)
  A <- matrix(0, k, k)
  for (p in which(sw > 0)) {
    A[ij] <- WB[p, ]
    A[ij[, 2:1]] <- WB[p, ]
    # penalty relative to the pixel's weight; a small ridge keeps sparse pixels at their mean level
    A2 <- A + (lambda * sw[p] / k) * P + diag(1e-6 * sw[p] / k, k)
    cf[p, ] <- tryCatch(solve(A2, R[p, ]), error = function(e) rep(NA_real_, k))
  }
  cf
}

# Internal: basis of the level terms: with knots (standardised level units) a linear term and hinges at
# the knots (piecewise linear, linear beyond the outermost knots); without, a quadratic
rc_level_basis <- function(lv, knots = NULL) {
  if (is.null(knots)) return(list(lv, lv^2))
  c(list(lv), lapply(knots, function(k) pmax(lv - k, 0)))
}

# Internal: scene-wide terms from a sample of pixels, per scene (robust regressions). Returns a matrix
# with columns: intercept, slope term, level coefficients (attribute "knots": the level basis)
rc_scene_terms <- function(Rz, W, F, Fd, terms, lv_centre, lv_scale, min_px, group = NULL, year = NULL) {
  if (terms == "sensor") return(rc_scene_terms_sensor(Rz, W, F, Fd, lv_centre, lv_scale, min_px, group, year))
  ns <- ncol(Rz)
  np <- switch(terms, none = 1, slope = 2, level = 4)
  cf <- matrix(NA_real_, ns, np)
  for (s in seq_len(ns)) {
    ok <- which(W[, s] > 0 & is.finite(Rz[, s]) & is.finite(F[, s]))
    if (length(ok) < min_px) next
    lv <- (F[ok, s] - lv_centre) / lv_scale
    X <- switch(terms, none = cbind(1), slope = cbind(1, Fd[ok, s]), level = cbind(1, Fd[ok, s], lv, lv^2))
    y <- Rz[ok, s]
    b0 <- c(stats::median(y), rep(0, np - 1))
    cf[s, ] <- rc_huber(X, y, W[ok, s], b0)
  }
  attr(cf, "knots") <- NULL
  cf
}

# Internal: robust (Huber) weighted regression; returns coefficients
rc_huber <- function(X, y, w0, b, iter = 6) {
  np <- ncol(X)
  for (it in seq_len(iter)) {
    r <- y - drop(X %*% b)
    sc <- 1.4826 * stats::median(abs(r - stats::median(r))) + 1e-9
    hw <- w0 * pmin(1, 1.5 * sc / pmax(abs(r), 1e-12))
    XtW <- t(X * hw)
    b <- tryCatch(drop(solve(XtW %*% X + diag(1e-6 * sum(hw), np), XtW %*% y)), error = function(e) b)
  }
  b
}

# Internal: scene-wide terms with the level dependence of each sensor (and third of the window) relative
# to a reference sensor, identified from the years both observed: per scene an intercept and a slope term;
# per sensor group a piecewise-linear function of the level (knots at level quantiles: a sensor's
# difference depends on the surface, and a quadratic missed the ends, e.g. barren ground); and, only to
# identify those, the same function per season-year and third, shared by all sensors (real change of the
# pixels at one level, which must not be absorbed). Per-scene level terms would absorb such change (a
# greening patch of heath pulls every heath pixel's relative position down), and so would per-sensor
# terms fitted without the year terms when the sensors follow each other in time.
rc_scene_terms_sensor <- function(Rz, W, F, Fd, lv_centre, lv_scale, min_px, group, year) {
  ns <- ncol(Rz)
  sens <- sub(" .*", "", group)
  third <- sub(".* ", "", group)
  ok_s <- vapply(seq_len(ns), function(s) sum(W[, s] > 0 & is.finite(Rz[, s]) & is.finite(F[, s])) >= min_px,
                 logical(1))
  ref <- names(which.max(table(sens[ok_s])))
  LV <- (F - lv_centre) / lv_scale
  M <- W > 0 & is.finite(Rz) & is.finite(F)
  M[, !ok_s] <- FALSE
  idx <- which(M)
  if (length(idx) > 3e5) idx <- sort(sample(idx, 3e5))
  sc_i <- (idx - 1) %/% nrow(W) + 1
  px_i <- (idx - 1) %% nrow(W) + 1
  ii <- cbind(px_i, sc_i)
  lv <- LV[ii]
  knots <- unname(stats::quantile(lv, c(0.1, 0.3, 0.6, 0.85)))
  knots <- unique(round(knots, 6))
  nb <- 1 + length(knots)
  Bl <- do.call(cbind, rc_level_basis(lv, knots))
  ytk <- paste(year, third)
  yt <- as.integer(factor(ytk[sc_i]))
  ytl <- levels(factor(ytk[sc_i]))
  gl <- sort(unique(group[sc_i]))
  glr <- gl[sub(" .*", "", gl) != ref]
  gi <- match(group[sc_i], glr)
  nyt <- length(ytl)
  ng <- length(glr)
  nobs <- length(idx)
  hasg <- which(!is.na(gi))
  ci <- rep(seq_len(nobs), nb)
  cj <- as.vector(outer(nb * (yt - 1), seq_len(nb), `+`))
  X <- Matrix::sparseMatrix(
    i = c(ci, rep(hasg, nb)),
    j = c(cj, as.vector(outer(nb * nyt + nb * (gi[hasg] - 1), seq_len(nb), `+`))),
    x = c(as.vector(Bl), as.vector(Bl[hasg, , drop = FALSE])), dims = c(nobs, nb * (nyt + ng)))
  b_all <- rep(0, ncol(X))
  cf <- matrix(NA_real_, ns, 2 + nb)
  syt <- match(ytk, ytl)
  sg <- match(group, glr)
  lev_coef <- function(s, with_year) {
    l <- rep(0, nb)
    if (with_year && !is.na(syt[s])) l <- l + b_all[nb * (syt[s] - 1) + seq_len(nb)]
    if (!is.na(sg[s])) l <- l + b_all[nb * nyt + nb * (sg[s] - 1) + seq_len(nb)]
    l
  }
  for (it in 1:4) {
    # per scene: intercept and slope, given the level terms (year and sensor parts)
    for (s in which(ok_s)) {
      ok <- which(M[, s])
      lb <- do.call(cbind, rc_level_basis(LV[ok, s], knots))
      y <- Rz[ok, s] - drop(lb %*% lev_coef(s, TRUE))
      b0 <- if (is.finite(cf[s, 1])) cf[s, 1:2] else c(stats::median(y), 0)
      cf[s, 1:2] <- rc_huber(cbind(1, Fd[ok, s]), y, W[ok, s], b0)
    }
    # pooled: year-third and sensor-group level terms (robust, a few reweightings)
    y <- Rz[ii] - cf[sc_i, 1] - cf[sc_i, 2] * Fd[ii]
    w0 <- W[ii]
    for (h in 1:3) {
      r <- y - as.vector(X %*% b_all)
      sc <- 1.4826 * stats::median(abs(r - stats::median(r))) + 1e-9
      hw <- w0 * pmin(1, 1.5 * sc / pmax(abs(r), 1e-12))
      A <- Matrix::crossprod(X, X * hw)
      A <- A + Matrix::Diagonal(ncol(X), 1e-6 * sum(hw) / ncol(X))
      b_all <- as.vector(Matrix::solve(A, Matrix::crossprod(X, y * hw)))
    }
  }
  # what is removed from the observations: intercept, slope and the sensor part of the level terms only
  for (s in which(ok_s)) cf[s, 2 + seq_len(nb)] <- lev_coef(s, FALSE)
  cf[!ok_s, ] <- NA
  attr(cf, "knots") <- knots
  cf
}

# Internal: scene-wide terms evaluated for a block (pixel x scene)
rc_scene_eval <- function(cf, F, Fd, terms, lv_centre, lv_scale) {
  byrow <- function(x) matrix(x, nrow(F), ncol(F), byrow = TRUE)
  M <- byrow(cf[, 1])
  if (ncol(cf) >= 2) M <- M + Fd * byrow(cf[, 2])
  if (ncol(cf) > 2) {
    lb <- rc_level_basis((F - lv_centre) / lv_scale, attr(cf, "knots"))
    for (j in seq_along(lb)) M <- M + lb[[j]] * byrow(cf[, 2 + j])
  }
  M
}

# Internal: read a block's index values and observation weights. Returns per variable Y (pixel x
# scene, NA where not used) and W, the scene columns used and their positions in the season window
rc_block_data <- function(cube, row, nrows, vars, axis, windows, uncertain_weight, screen_args) {
  rules <- model_rules(screen_args)
  sargs <- screen_args[setdiff(names(screen_args), model_rule_names)]
  codes <- do.call(read_screen, c(list(cube, row = row, nrows = nrows), sargs))
  w0 <- matrix(0, nrow(codes), ncol(codes))
  w0[codes == 1L] <- 1
  w0[codes == 2L] <- uncertain_weight
  rm(codes)
  pos <- (axis$s - axis$window[1]) / diff(axis$window)
  inany <- Reduce(`|`, lapply(windows, function(wn) pos >= wn[1] & pos <= wn[2]))
  cols <- which(inany & colSums(w0) > 0)
  out <- list(cols = cols, npix = nrow(w0), u = pos[cols], Y = list(), W = list())
  if (!length(cols)) return(out)
  w0 <- w0[, cols, drop = FALSE]
  rb <- union(index_bands(vars), rule_bands(rules, vars))
  refl <- read_cube(cube, row = row, nrows = nrows, bands = rb, qa = FALSE)$refl
  for (b in names(refl)) refl[[b]] <- refl[[b]][, cols, drop = FALSE]
  w0[rule_drop(refl, cube$scenes$sun_elevation[cols], rules, vars)] <- 0
  ind <- calc_indices(refl[intersect(names(refl), index_bands(vars))], vars)
  rm(refl)
  for (v in vars) {
    wn <- windows[[v]]
    inw <- matrix(out$u >= wn[1] & out$u <= wn[2], nrow(w0), length(cols), byrow = TRUE)
    W <- w0 * inw
    Y <- ind[[v]]
    W[!is.finite(Y)] <- 0
    Y[W == 0] <- NA
    out$Y[[v]] <- Y
    out$W[[v]] <- W
    ind[[v]] <- NULL
  }
  out
}

# Internal: a pixel's typical curve and the scene-wide terms, fitted in turn (two rounds); returns the
# residuals, curve values and the robust weights
rc_decompose <- function(Y, W, u, k, lambda, sc, terms, centre, scale) {
  bs <- rc_basis(u, k)
  Y0 <- Y
  Y0[W == 0] <- 0
  cf <- rc_fit_curves(Y0, W, bs$B, lambda)
  for (round in 1:2) {
    F <- cf %*% t(bs$B)
    Fd <- cf %*% t(bs$D)
    M <- if (is.null(sc)) 0 else rc_scene_eval(sc, F, Fd, terms, centre, scale)
    M[!is.finite(M)] <- NA
    Wr <- W
    Wr[is.na(M)] <- 0
    Z <- Y - M
    Z[Wr == 0] <- 0
    # robust weights from the previous residuals (biweight, c = 4 robust scales of the pixel)
    if (round == 2) {
      E <- Y - M - F
      E[Wr == 0] <- NA
      s <- rc_rowscale(E)
      bw <- (1 - pmin(1, abs(E) / (4 * s))^2)^2
      bw[!is.finite(bw)] <- 0
      Wr <- Wr * bw
    }
    cf <- rc_fit_curves(Z, Wr, bs$B, lambda)
  }
  F <- cf %*% t(bs$B)
  Fd <- cf %*% t(bs$D)
  M <- if (is.null(sc)) matrix(0, nrow(Y), ncol(Y)) else rc_scene_eval(sc, F, Fd, terms, centre, scale)
  E <- Y - M - F
  # the robust weights served the typical curve only: real departures of a whole year (disturbance)
  # must stay in the annual means, which have their own robust weights around the pixel-year's median
  W[is.na(M) | !is.finite(E)] <- 0
  E[W == 0] <- NA
  list(E = E, W = W, F = F, Fd = Fd, cf = cf)
}

# Internal: per pixel and season-year the weighted mean residual and its weight (effective observations),
# and the pixel's robust residual scale
rc_annual <- function(E, W, sy, years) {
  s <- rc_rowscale(E)
  E0 <- E
  E0[!is.finite(E0)] <- 0
  n <- m <- matrix(0, nrow(E), length(years))
  for (j in seq_along(years)) {
    c <- which(sy == years[j])
    if (!length(c)) next
    w <- W[, c, drop = FALSE]
    e <- E[, c, drop = FALSE]
    # robust (biweight, c = 4 scales) around the pixel-year's median: single outliers count less, a
    # whole year's departure stays
    # a robust centre of the pixel-year (a mean with the residuals clipped at 2 scales, twice)
    e0 <- e
    e0[!is.finite(e0) | w == 0] <- 0
    sw <- pmax(rowSums(w), 1e-12)
    med <- rowSums(w * e0) / sw
    for (h in 1:2) med <- med + rowSums(w * pmax(pmin(e0 - med, 2 * s), -2 * s)) / sw
    bw <- (1 - pmin(1, abs(e - med) / (4 * s))^2)^2
    bw[!is.finite(bw)] <- 0
    w <- w * bw
    n[, j] <- rowSums(w)
    m[, j] <- rowSums(w * E0[, c, drop = FALSE]) / pmax(n[, j], 1e-12)
  }
  m[n == 0] <- NA
  list(m = m, n = n, s = s)
}

# Internal: the two variance components of a pixel's annual relative positions by maximum likelihood
# (Student t, nu), from pairs of well-observed years 1-3 years apart: a random walk (tau, persistent
# change per year) and independent year-to-year anomalies (eta: weather, a drought that hits some types
# harder, local episodes), besides the observation noise s^2 / n:
# m_y - m_{y-k} ~ t(0, k tau^2 + 2 eta^2 + s^2 (1/n_y + 1/n_{y-k}))
rc_noise <- function(an, nu, min_n = 3, lags = 1:3) {
  m <- an$m
  n <- an$n
  ny <- ncol(m)
  D <- V <- K <- NULL
  for (k in lags[lags < ny]) {
    a <- seq_len(ny - k)
    d <- m[, a + k, drop = FALSE] - m[, a, drop = FALSE]
    v <- an$s^2 * (1 / n[, a + k, drop = FALSE] + 1 / n[, a, drop = FALSE])
    ok <- is.finite(d) & is.finite(v) & n[, a + k, drop = FALSE] >= min_n & n[, a, drop = FALSE] >= min_n
    D <- c(D, d[ok])
    V <- c(V, v[ok])
    K <- c(K, rep(k, sum(ok)))
  }
  if (length(D) < 30) return(c(tau = NA_real_, eta = NA_real_))
  if (length(D) > 2e5) {
    i <- sample.int(length(D), 2e5)
    D <- D[i]
    V <- V[i]
    K <- K[i]
  }
  nll <- function(p) {
    s2 <- K * exp(2 * p[1]) + 2 * exp(2 * p[2]) + V
    -sum(stats::dt(D / sqrt(s2), nu, log = TRUE) - 0.5 * log(s2))
  }
  sc <- log(stats::median(abs(D)) + 1e-9)
  o <- stats::optim(c(sc - 1, sc - 1), nll)
  # keep the components within sensible bounds (far below the noise they are zero)
  c(tau = exp(max(o$par[1], sc - 8)), eta = exp(max(o$par[2], sc - 8)))
}

# Internal: local-level (random walk) smoother over the season-years, vectorised over pixels, with
# Student-t increments by iterative reweighting. m, n: annual means and weights; s: residual scale;
# returns smoothed values, their variances and the increments with their standard deviations
rc_smooth <- function(m, n, s, tau, eta, nu, iter = 6) {
  np <- nrow(m)
  ny <- ncol(m)
  R0 <- s^2 / n + eta^2
  R0[!is.finite(R0) | n <= 0] <- Inf
  y <- m
  y[!is.finite(y)] <- 0
  om <- lam <- matrix(1, np, ny)
  P0 <- 1
  for (it in seq_len(iter)) {
    Q <- tau^2 / om
    R <- R0 / lam
    af <- Pf <- Pp <- matrix(0, np, ny)
    a <- rep(0, np)
    P <- rep(P0, np)
    for (t in seq_len(ny)) {
      if (t > 1) P <- P + Q[, t]
      Pp[, t] <- P
      K <- ifelse(is.finite(R[, t]), P / (P + R[, t]), 0)
      a <- a + K * (y[, t] - a)
      P <- (1 - K) * P
      af[, t] <- a
      Pf[, t] <- P
    }
    as <- af
    Ps <- Pf
    C <- matrix(0, np, ny)
    if (ny > 1) {
      for (t in (ny - 1):1) {
        J <- Pf[, t] / Pp[, t + 1]
        as[, t] <- af[, t] + J * (as[, t + 1] - af[, t])
        Ps[, t] <- Pf[, t] + J^2 * (Ps[, t + 1] - Pp[, t + 1])
        C[, t + 1] <- J * Ps[, t + 1]
      }
    }
    # Student-t reweighting of the increments (persistent steps survive) and of the years (an episode
    # of one or two years does not pull the path)
    r2 <- ((y - as)^2 + Ps) / R0
    lam <- (nu + 1) / (nu + r2)
    lam[!is.finite(R0)] <- 1
    if (ny > 1) {
      d <- as[, -1, drop = FALSE] - as[, -ny, drop = FALSE]
      vd <- pmax(Ps[, -1, drop = FALSE] + Ps[, -ny, drop = FALSE] - 2 * C[, -1, drop = FALSE], 1e-12)
      om[, -1] <- (nu + 1) / (nu + (d^2 + vd) / tau^2)
    }
  }
  if (ny > 1) {
    d <- as[, -1, drop = FALSE] - as[, -ny, drop = FALSE]
    vd <- pmax(Ps[, -1, drop = FALSE] + Ps[, -ny, drop = FALSE] - 2 * C[, -1, drop = FALSE], 1e-12)
  } else d <- vd <- matrix(NA_real_, np, 0)
  an <- m - as
  list(a = as, P = Ps, d = d, vd = vd, anom = an, anom_z = an / sqrt(R0 + Ps))
}

# Internal: the outputs of one block and variable (pixel x layer matrix)
rc_outputs <- function(sm, an, F, years, periods, min_n_episode = 3) {
  np <- nrow(sm$a)
  ny <- length(years)
  # relative positions centred on the pixel's mean over the years with data (its whole-period mean)
  has <- an$n > 0
  ctr <- rowSums(sm$a * has) / pmax(rowSums(has), 1)
  a <- sm$a - ctr
  se <- sqrt(sm$P)
  L <- list()
  for (j in seq_len(ny)) {
    L[[paste0(years[j], "_rel")]] <- a[, j]
    L[[paste0(years[j], "_se")]] <- se[, j]
    L[[paste0(years[j], "_n")]] <- an$n[, j]
    L[[paste0(years[j], "_anom")]] <- sm$anom[, j]
    # the year's departure from the pixel's own smooth path in standard errors (annual_drops())
    L[[paste0(years[j], "_anom_z")]] <- ifelse(an$n[, j] > 0, sm$anom_z[, j], NA_real_)
  }
  # periods: mean relative position, its standard error (conservative: the mean variance) and support
  pm <- pv <- matrix(NA_real_, np, length(periods$label))
  for (k in seq_along(periods$label)) {
    j <- which(years >= periods$from[k] & years <= periods$to[k])
    if (!length(j)) next
    pm[, k] <- rowMeans(a[, j, drop = FALSE])
    pv[, k] <- rowMeans(sm$P[, j, drop = FALSE])
    L[[paste0(periods$label[k], "_rel")]] <- pm[, k]
    L[[paste0(periods$label[k], "_se")]] <- sqrt(pv[, k])
    L[[paste0(periods$label[k], "_n")]] <- rowSums(an$n[, j, drop = FALSE])
  }
  nk <- length(periods$label)
  if (nk > 1) {
    for (k in 2:nk) {
      dd <- pm[, k] - pm[, k - 1]
      L[[paste0("change_", periods$label[k - 1], "_", periods$label[k])]] <- dd
      L[[paste0("change_", periods$label[k - 1], "_", periods$label[k], "_z")]] <- dd / sqrt(pv[, k] + pv[, k - 1])
    }
    dd <- pm[, nk] - pm[, 1]
    L[["change_total"]] <- dd
    L[["change_total_z"]] <- dd / sqrt(pv[, nk] + pv[, 1])
  }
  # the largest step between consecutive years (breakpoint candidate)
  if (ny > 1) {
    z <- sm$d / sqrt(sm$vd)
    z[!is.finite(z)] <- 0
    jm <- max.col(abs(z), ties.method = "first")
    L[["break_z"]] <- z[cbind(seq_len(np), jm)]
    L[["break_year"]] <- years[jm + 1]
    L[["break_step"]] <- sm$d[cbind(seq_len(np), jm)]
  }
  # the most unusual single year (episode candidate: departure from the smooth path)
  az <- sm$anom_z
  az[!is.finite(az) | an$n < min_n_episode] <- 0
  je <- max.col(abs(az), ties.method = "first")
  L[["episode_z"]] <- az[cbind(seq_len(np), je)]
  L[["episode_year"]] <- years[je]
  L[["episode_size"]] <- sm$anom[cbind(seq_len(np), je)]
  L[["typical_mean"]] <- rowMeans(F, na.rm = TRUE)
  L[["n_total"]] <- rowSums(an$n)
  list(L = do.call(cbind, L), z = if (ny > 1) sm$d / sqrt(sm$vd) else NULL, az = az)
}

#' Relative change: shifts of every pixel within its landscape
#'
#' For each index, follows every pixel's position relative to the rest of its landscape through the
#' season-years, and summarises how that position changed between periods and when it changed most.
#' Absolute values and landscape-wide change are deliberately left out: the method asks where and in
#' which indices parts of a landscape have diverged from the rest (local disturbance and recovery,
#' encroachment, drying or wetting, change of colour), with as few assumptions about the sensors as
#' possible.
#'
#' The model, per index, for pixel p in scene s:
#'
#' y_ps = f_p(u_s) + m_s(f_p(u_s), f_p'(u_s)) + delta_p(year) + e_ps
#'
#' * f_p: the pixel's typical seasonal curve over its position u in the season window (cubic P-spline
#'   with `k` basis functions, pooled over all years, robust);
#' * m_s: scene-wide terms, estimated from a sample of pixels (robust regression): an intercept (haze,
#'   atmospheric correction, sun angle, the year's general level) and a term in the slope of the pixel's
#'   curve (the year's general timing), and a quadratic in the pixel's typical level at that date. With
#'   `terms = "sensor"` (default) the level terms describe how each sensor (in each third of the window)
#'   differs from the most frequent sensor, estimated from the years both observed with a level quadratic
#'   per season-year beside them: they remove the sensors' level-dependent differences (gains, offsets,
#'   also when not linear) but not the change of pixels at one level over the years. A sensor with no
#'   shared years gets nothing removed (check the steps at sensor changes). `terms = "level"` fits them per scene, which
#'   also removes level-dependent haze, at the price of absorbing part of any change that a sizeable share
#'   of the pixels at one level have in common (on a synthetic site a greening patch of 9 % of the pixels
#'   made the other heath pixels look 0.008 NDVI browner);
#' * delta_p: the pixel's relative position in each season-year, as a random walk over the years with
#'   Student-t increments (`nu`), so that data-poor years borrow from their neighbours while abrupt steps
#'   survive. Its increment scale `tau` is estimated by maximum likelihood from consecutive well-observed
#'   years.
#'
#' No sensor harmonisation is applied: the method is meant for indices and periods where it cannot be
#' trusted (brightness, visible-band ratios, colour). It cannot see landscape-wide change, nor change that
#' follows the typical level exactly (e.g. "all green pixels greened more"), which the level terms absorb;
#' use `terms = "none"` within one sensor era to keep it. Pixel-specific effects of acquisition geometry
#' (terrain x overpass time) do not cancel: [relchange_diagnostics()] checks them against slope
#' orientation, and the share of steps per year shows whether breaks cluster at sensor changes.
#'
#' @param cube A `ruska_cube` or its directory (screened; [cluster_priors()] run for the season axis, or
#'   it is computed).
#' @param vars Indices (default [relchange_indices()]).
#' @param windows Named list of index windows as fractions of the season window (default: the second
#'   half for colour indices, 0.2-0.85 otherwise: the middle of the season, where a pixel's relative
#'   position does not depend on that year's timing at the pixel).
#' @param periods Period breaks (first years of the periods, plus the year after the last; default
#'   5-year periods from the first season-year).
#' @param years Season-years to use (default all).
#' @param terms Scene-wide terms: "sensor" (default: level terms per sensor and third of the window),
#'   "level" (per scene), "slope" (no level terms) or "none" (intercept only).
#' @param k,lambda Basis size and smoothness of the typical curves (default 8, 1).
#' @param nu Degrees of freedom of the increments (default 4; smaller: steps penalised less).
#' @param tau Optional named increment scales (index units per year) instead of the estimates.
#' @param tau_min Lower bound of the increment scale relative to the noise of a well-observed year's
#'   mean (default 0.5): the maximum-likelihood estimate is dominated by the many stable pixels and can be
#'   near zero, which would smooth away the few that change.
#' @param min_n_episode Fewest effective observations of a season-year for it to be an episode candidate
#'   (default 3).
#' @param sample_pixels Pixels (in evenly spaced rows) for the scene-wide terms and the variance
#'   components (default 5000).
#' @param min_scene_px Fewest sampled pixels for a scene's terms (default 100); scenes with fewer are
#'   left out.
#' @param uncertain_weight Weight of uncertain observations (default 0.5).
#' @param memmax Memory per process (GB) for the block size (default 2).
#' @param workers Parallel workers (default 1).
#' @param screen_args Arguments for [read_screen()] and the model-stage rules.
#' @param suffix Suffix of the output files (default "").
#' @return Invisibly, the settings and estimates (saved as `relchange<suffix>.rds`): `vars`, `years`,
#'   `periods`, `tau`, scene terms (`scene`), `windows`, and per variable the share of pixels with a large
#'   step per season-year (`steps`). Writes to the results folder ([ruska_dirs()]; with a `suffix` to
#'   `results/sensitivity/`) `relchange_<var><suffix>.tif` with per period `<first>_<last>_rel` (relative
#'   position, index units, centred on the pixel's mean over its observed years), `_se`, `_n`, changes
#'   between consecutive periods and in total with z values, `break_z` / `break_year` / `break_step` (the
#'   largest step between consecutive years), `episode_*`, `typical_mean` and `n_total`; and
#'   `relchange_<var><suffix>_years.tif` with the same per season-year (`<year>_rel`, `_se`, `_n`
#'   (effective observations), `_anom` (the year's departure from the pixel's smooth path) and `_anom_z`
#'   (that departure in standard errors; used by [annual_drops()])), about 90 % of the size.
#' @examples
#' \dontrun{
#' cluster_pixels(cube)                      # needs the screening and clusters only
#' relative_change(cube)
#' relchange_diagnostics(cube)
#' annual_drops(cube)
#' }
#' @export
relative_change <- function(cube, vars = NULL, windows = NULL, periods = NULL, years = NULL,
                            terms = c("sensor", "level", "slope", "none"), k = 8, lambda = 1, nu = 4, tau = NULL,
                            tau_min = 0.5,
                            min_n_episode = 3, sample_pixels = 5000, min_scene_px = 100, uncertain_weight = 0.5, memmax = 2,
                            workers = 1, screen_args = list(), suffix = "") {
  cube <- open_cube(cube)
  terms <- match.arg(terms)
  if (is.null(vars)) vars <- relchange_indices(cube)
  check_indices(vars)
  pf <- file.path(cube$dir, "priors.rds")
  axis <- if (file.exists(pf)) readRDS(pf)$axis else NULL
  if (is.null(axis) || is.null(axis$s)) axis <- season_axis(cube)
  win <- stats::setNames(lapply(vars, rc_default_window), vars)
  if (!is.null(windows)) win[names(windows)] <- windows
  sy <- axis$season_year
  if (is.null(years)) years <- sort(unique(sy))
  years <- sort(unique(years))
  if (is.null(periods)) periods <- seq(min(years), max(years) + 5, by = 5)
  periods <- sort(periods)
  pdef <- data.frame(from = utils::head(periods, -1), to = utils::tail(periods, -1) - 1)
  pdef <- pdef[pdef$from <= max(years), ]
  pdef$to <- pmin(pdef$to, max(years))
  pdef$label <- ifelse(pdef$from == pdef$to, pdef$from, paste0(pdef$from, "_", pdef$to))
  memmax <- check_memmax(memmax, workers)
  limit_gdal_cache()

  # --- pass 1: scene-wide terms and tau from a sample of rows ----------------------------------------
  rows <- pilot_rows(cube, sample_pixels)
  message("Relative change: scene terms from ", length(rows), " rows")
  samp <- lapply(rows, function(r) rc_block_data(cube, r, 1, vars, axis, win, uncertain_weight, screen_args))
  ns <- nrow(cube$scenes)
  scene <- tau <- tau_ml <- eta <- centre <- scl <- list()
  tau_fixed <- if (is.null(tau)) list() else as.list(tau)
  steps <- list()
  for (v in vars) {
    Y <- W <- NULL
    for (b in samp) {
      if (!length(b$cols)) next
      y <- matrix(NA_real_, b$npix, ns)
      w <- matrix(0, b$npix, ns)
      y[, b$cols] <- b$Y[[v]]
      w[, b$cols] <- b$W[[v]]
      Y <- rbind(Y, y)
      W <- rbind(W, w)
    }
    used <- which(colSums(W) > 0)
    pos <- (axis$s - axis$window[1]) / diff(axis$window)
    Yu <- Y[, used, drop = FALSE]
    Wu <- W[, used, drop = FALSE]
    d0 <- rc_decompose(Yu, Wu, pos[used], k, lambda, NULL, terms, 0, 1)
    centre[[v]] <- stats::median(d0$F[Wu > 0], na.rm = TRUE)
    scl[[v]] <- stats::mad(d0$F[Wu > 0], na.rm = TRUE) + 1e-6
    # groups for the shared level terms: sensor class x third of the index window
    pu <- (pos[used] - win[[v]][1]) / diff(win[[v]])
    grp <- paste(rc_sensors(cube)[used], pmin(3, 1 + floor(3 * pmax(0, pu))))
    for (it in 1:2) {
      Rz <- Yu - d0$F
      sc_u <- rc_scene_terms(Rz, Wu, d0$F, d0$Fd, terms, centre[[v]], scl[[v]], min_scene_px, grp, sy[used])
      d0 <- rc_decompose(Yu, Wu, pos[used], k, lambda, sc_u, terms, centre[[v]], scl[[v]])
    }
    sc <- matrix(NA_real_, ns, ncol(sc_u))
    sc[used, ] <- sc_u
    attr(sc, "knots") <- attr(sc_u, "knots")
    scene[[v]] <- sc
    an <- rc_annual(d0$E, d0$W, sy[used], years)
    # the noise of a well-observed year's mean: tau is kept at least tau_min times it, so that a few
    # changing pixels among many stable ones are not smoothed away (the likelihood is dominated by the
    # stable ones and its maximum can be at zero)
    nz <- rc_noise(an, nu)
    eta[[v]] <- if (is.finite(nz[["eta"]])) nz[["eta"]] else 0
    noise <- stats::median(sqrt(an$s^2 / an$n + eta[[v]]^2)[an$n >= stats::quantile(an$n[an$n > 0], 0.5)],
                           na.rm = TRUE)
    tau_ml[[v]] <- nz[["tau"]]
    tau[[v]] <- if (!is.null(tau_fixed[[v]])) tau_fixed[[v]] else max(tau_ml[[v]], tau_min * noise, na.rm = TRUE)
    message(sprintf("  %s: %d of %d scenes with terms, tau %.4g (ML %.4g), eta %.4g, annual noise %.4g", v,
                    sum(is.finite(sc_u[, 1])), length(used), tau[[v]], tau_ml[[v]], eta[[v]], noise))
  }
  rm(samp)

  # --- pass 2: all pixels, block by block ----------------------------------------------------------
  per_scene <- 8 * (6 * length(vars) + 4)
  bl <- pm_blocks(cube, memmax, per_scene = per_scene, screen_args = screen_args)
  message("Relative change: ", nrow(bl), " blocks")
  run_block <- function(i) {
    worker_setup()
    b <- rc_block_data(cube, bl$row[i], bl$nrows[i], vars, axis, win, uncertain_weight, screen_args)
    res <- list()
    for (v in vars) {
      if (!length(b$cols)) {
        res[[v]] <- NULL
        next
      }
      sc <- scene[[v]][b$cols, , drop = FALSE]
      attr(sc, "knots") <- attr(scene[[v]], "knots")
      W <- b$W[[v]]
      W[, !is.finite(sc[, 1])] <- 0
      d <- rc_decompose(b$Y[[v]], W, b$u, k, lambda, sc, terms, centre[[v]], scl[[v]])
      an <- rc_annual(d$E, d$W, sy[b$cols], years)
      sm <- rc_smooth(an$m, an$n, an$s, tau[[v]], eta[[v]], nu)
      o <- rc_outputs(sm, an, d$F, years, pdef, min_n_episode)
      res[[v]] <- list(L = o$L, big = if (!is.null(o$z)) colSums(abs(o$z) > 3 & an$n[, -1] > 0 &
                                                                     an$n[, -length(years)] > 0, na.rm = TRUE),
                       epi = colSums(abs(o$az) > 3 & an$n > 0, na.rm = TRUE))
    }
    res
  }
  if (workers > 1) {
    set_workers(workers)
    out <- future.apply::future_lapply(seq_len(nrow(bl)), run_block, future.seed = TRUE)
  } else {
    out <- lapply(seq_len(nrow(bl)), function(i) {
      message("  block ", i, " / ", nrow(bl))
      run_block(i)
    })
  }
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  ncell <- terra::ncell(tmpl)
  for (v in vars) {
    first <- NULL
    for (r in out) if (!is.null(r[[v]])) {
      first <- r[[v]]$L
      break
    }
    if (is.null(first)) next
    nm <- colnames(first)
    M <- matrix(NA_real_, ncell, length(nm), dimnames = list(NULL, nm))
    big <- epi <- 0
    for (i in seq_along(out)) {
      r <- out[[i]][[v]]
      cells <- seq.int(bl$first_cell[i], length.out = bl$ncells[i])
      if (is.null(r)) next
      M[cells, ] <- r$L
      big <- big + r$big
      epi <- epi + r$epi
    }
    # pixels without any observation (water, outside the data)
    M[!is.finite(M[, "n_total"]) | M[, "n_total"] == 0, ] <- NA
    # relative to the landscape's median pixel: the scene terms are robust but not immune to change of a
    # sizeable share of the pixels (a greening patch of 9 % of a synthetic site shifted them by 0.008), so
    # every relative position, anomaly and change is centred on its median over the pixels
    for (j in grep("_(rel|anom)$|^change_[^z]*[0-9l]$", nm)) {
      med <- stats::median(M[, j], na.rm = TRUE)
      if (!is.finite(med)) next
      zc <- paste0(nm[j], "_z")
      if (zc %in% nm) {
        se <- M[, j] / M[, zc]
        se[!is.finite(se) | se <= 0] <- NA
        M[, zc] <- (M[, j] - med) / se
      }
      M[, j] <- M[, j] - med
    }
    nvalid <- sum(is.finite(M[, "n_total"]))
    steps[[v]] <- data.frame(year = years[-1], share = big / max(1, nvalid),
                             episodes = epi[-1] / max(1, nvalid))
    write_relchange(cube, tmpl, M, v, suffix)
  }
  res <- list(vars = vars, years = years, periods = pdef, tau = unlist(tau), tau_ml = unlist(tau_ml), eta = unlist(eta), scene = scene, terms = terms,
              windows = win, centre = unlist(centre), scale = unlist(scl), steps = steps, k = k,
              lambda = lambda, nu = nu, sensors = tapply(rc_sensors(cube), sy, function(x)
                paste(sort(unique(x)), collapse = "+")))
  saveRDS(res, out_path(cube, paste0("relchange", suffix, ".rds"), result_where(suffix)))
  invisible(res)
}

# Internal: the layers of one index as two files: relchange_<v><suffix>.tif (periods, changes, breaks,
# episodes, typical level, counts) and relchange_<v><suffix>_years.tif (per season-year position, SE,
# effective observations and anomaly: ~90 % of the size, and what clean_ruska(what = "yearly") removes)
write_relchange <- function(cube, tmpl, M, v, suffix = "") {
  nm <- colnames(M)
  yr <- grepl(relchange_year_pattern(), nm)
  where <- result_where(suffix)
  for (part in c("main", "years")) {
    cols <- if (part == "main") which(!yr) else which(yr)
    name <- paste0("relchange_", v, suffix, if (part == "years") "_years", ".tif")
    if (!length(cols)) next
    rr <- terra::rast(tmpl, nlyrs = length(cols))
    terra::values(rr) <- M[, cols, drop = FALSE]
    names(rr) <- nm[cols]
    terra::writeRaster(rr, out_path(cube, name, where), overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  }
  invisible(NULL)
}

# Internal: names of the per season-year layers of relative change
relchange_year_pattern <- function() "^[0-9]{4}_(rel|se|n|anom|anom_z)$"

#' Diagnostics of relative change
#'
#' Summarises [relative_change()] per index: the share of pixels with a large step (|z| > 3) per
#' season-year, flagged where it peaks at a change of sensors (an artefact signature); the association of
#' the total change with the typical level and with slope orientation (pole-facing component, from
#' terrain.tif), which the scene-wide terms should leave near zero unless real; and the landscape share
#' of pixels whose total change is beyond 3 standard errors.
#'
#' @param cube A `ruska_cube` or its directory, after [relative_change()].
#' @param suffix Suffix of the relative-change outputs.
#' @return A list: `summary` (per index), `steps` (per index and season-year, with the sensors of the
#'   year and the change of sensors); without a suffix also written to `summary/diagnostics/`
#'   (`relchange_summary.csv`, `relchange_steps.csv`).
#' @examples
#' \dontrun{
#' relative_change(cube)
#' relchange_diagnostics(cube)
#' }
#' @export
relchange_diagnostics <- function(cube, suffix = "") {
  cube <- open_cube(cube)
  rc <- readRDS(ruska_file(cube, paste0("relchange", suffix, ".rds")))
  pole <- NULL
  tf <- file.path(cube$dir, "terrain.tif")
  if (!file.exists(tf)) try(terrain_layers(cube), silent = TRUE)
  if (file.exists(tf)) {
    te <- terra::values(terra::rast(tf))
    lat <- tryCatch(site_covariates(cube)[["lat"]], error = function(e) 60)
    asp <- te[, 2]
    if (lat < 0) asp <- asp + pi
    pole <- sin(te[, 1]) * cos(asp)
  }
  sens <- rc$sensors
  S <- list()
  St <- list()
  for (v in rc$vars) {
    f <- ruska_file(cube, paste0("relchange_", v, suffix, ".tif"))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    x <- terra::values(r[[c("change_total", "change_total_z", "typical_mean")]])
    ok <- is.finite(x[, 1])
    st <- rc$steps[[v]]
    st$sensors <- as.character(sens[as.character(st$year)])
    prev <- as.character(sens[as.character(st$year - 1)])
    st$sensor_change <- !is.na(prev) & !is.na(st$sensors) & prev != st$sensors
    st$var <- v
    base <- stats::median(st$share)
    st$flag <- st$share > max(3 * base, 0.02)
    St[[v]] <- st
    cl <- if (!is.null(pole)) stats::cor(x[ok, 1], pole[ok], use = "complete.obs") else NA
    sl <- if (!is.null(pole)) {
      okp <- ok & is.finite(pole)
      stats::coef(stats::lm(x[okp, 1] ~ pole[okp]))[2]
    } else NA
    S[[v]] <- data.frame(var = v, tau = rc$tau[[v]], sd_change = stats::sd(x[ok, 1]),
                         share_z3 = mean(abs(x[ok, 2]) > 3, na.rm = TRUE),
                         cor_level = stats::cor(x[ok, 1], x[ok, 3]), cor_pole = cl, slope_pole = unname(sl),
                         steps_median = base, steps_max = max(st$share),
                         steps_max_year = st$year[which.max(st$share)],
                         flag_sensor_steps = any(st$flag & st$sensor_change))
  }
  out <- list(summary = do.call(rbind, S), steps = do.call(rbind, St))
  if (!nzchar(suffix)) {
    write_summary_csv(cube, out$summary, "relchange_summary.csv", "diagnostics")
    write_summary_csv(cube, out$steps, "relchange_steps.csv", "diagnostics")
  }
  out
}
