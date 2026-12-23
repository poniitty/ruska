# Timing shifts: each season-year's curve as the pixel's typical curve shifted in time, separately in
# spring and in autumn. Linearised (Gauss-Newton) around the current shifts, so that all terms stay
# linear and the batched least-squares machinery of the pixel models can be used.

# Internal: the four non-zero uniform cubic B-splines at fractional positions f in [0, 1) between knots
# i0 and i0 + 1 (for the knots i0 - 1, i0, i0 + 1, i0 + 2), and their derivatives (per knot spacing)
bspline4 <- function(f) {
  g <- 1 - f
  f2 <- f * f
  g2 <- g * g
  f3 <- f2 * f
  g3 <- g2 * g
  list(g3 / 6, 2 / 3 - f2 + f3 / 2, 2 / 3 - g2 + g3 / 2, f3 / 6)
}
bspline4_deriv <- function(f) {
  g <- 1 - f
  f2 <- f * f
  g2 <- g * g
  list(-g2 / 2, -2 * f + 1.5 * f2, 2 * g - 1.5 * g2, f2 / 2)
}

# Internal: values and derivatives (per day) of periodic cubic B-spline curves (coefficients cf, pixel
# x k, as in cyclic_basis()) at days of year D (pixel x n matrix; each pixel at its own days)
cyclic_eval <- function(cf, D, period = 365.25, deriv = TRUE) {
  k <- ncol(cf)
  n <- nrow(cf)
  h <- period / k
  x <- D / h
  # wrap only the positions outside one period (%% on every element is slow)
  out <- which(x < 0 | x >= k)
  if (length(out)) x[out] <- x[out] %% k
  i0 <- as.vector(floor(x))
  f <- as.vector(x) - i0
  # linear indices into cf (column-major; the pixel index recycles over the columns of D)
  base <- seq_len(n) - n
  val <- der <- 0
  BB <- bspline4(f)
  dBB <- if (deriv) bspline4_deriv(f) else NULL
  for (o in -1:2) {
    m <- i0 + o
    if (o < 0) {
      w <- which(m < 0)
      m[w] <- m[w] + k
    } else if (o > 0) {
      w <- which(m >= k)
      m[w] <- m[w] - k
    }
    cm <- cf[base + n * (m + 1)]
    val <- val + cm * BB[[o + 2]]
    if (deriv) der <- der + cm * dBB[[o + 2]]
  }
  if (deriv) der <- der / h
  dim(val) <- dim(D)
  if (deriv) dim(der) <- dim(D)
  list(val = val, der = if (deriv) der else NULL)
}

# Internal: day of the season-year on which every pixel's typical curve (coefficients cf of the
# variable that defines the season, normally NDVI) peaks within the season window: the split between
# its spring and its autumn
pixel_peak <- function(cf, axis, step = 2) {
  sg <- seq(axis$window[1], axis$window[2], by = step)
  doy <- season_doy(sg, axis$start_doy)
  cv <- cf %*% t(cyclic_basis(doy, ncol(cf)))
  pk <- sg[max.col(cv, ties.method = "first")]
  pk[!is.finite(rowSums(cf))] <- mean(axis$window)
  pk
}

# Internal: days of the season-year on which every pixel's typical curve (coefficients cf, normally of
# NDVI) is half-way between its window-edge value and its peak, rising (green-up) and falling
# (senescence), and its peak day: the centres around which the rates stretch the season's limbs, and
# the split between them (pixel x 3)
pixel_limbs <- function(cf, axis, step = 2) {
  sg <- seq(axis$window[1], axis$window[2], by = step)
  m <- curve_metrics(cf %*% t(cyclic_basis(season_doy(sg, axis$start_doy), ncol(cf))), sg, axis$start_doy)
  toS <- function(d) ((d - axis$start_doy) %% 365) + 1
  out <- cbind(toS(m[, "up_doy"]), toS(m[, "down_doy"]), pixel_peak(cf, axis, step))
  out[!is.finite(out[, 1]), 1] <- axis$window[1] + diff(axis$window) / 4
  out[!is.finite(out[, 2]), 2] <- axis$window[2] - diff(axis$window) / 4
  out
}

# Internal: the days each unit of the spring and autumn rate adds at season days s (vector) for pixels
# with limb centres and peaks s0 (pixel_limbs()): (s - green-up centre) before the peak and (s -
# senescence centre) after it, with a sharp transition (3 days) at the peak, so that neither rate acts
# on the other limb (the summer plateau, where the transition lies, has no slope to act on)
rate_terms <- function(s0, s) {
  hr <- spring_weight(s0[, 3], s, 3)
  S <- matrix(s, nrow(s0), length(s), byrow = TRUE)
  list((S - s0[, 1]) * hr, (S - s0[, 2]) * (1 - hr))
}

# Internal: the cluster timing of every observation (pixel x scene matrix, days): spring shift before
# and autumn shift after the pixel's peak (weights hs), and with rates (4 timing parameters) the limbs
# stretched around the pixel's green-up and senescence centres (s0, see pixel_limbs()): a rate r adds
# r * (s - centre) days, so the limb lasts 1 / (1 - r) times as long (about 1 + r; 0.1: about 10 %
# slower). Dv: cluster x season-year x parameter array; cl1, y1: cluster row and season-year of every
# element (as vectors); s: season days of the columns (vector)
cluster_shift <- function(Dv, cl1, y1, hs, s, s0) {
  out <- Dv[cbind(cl1, y1, 1)] * hs + Dv[cbind(cl1, y1, 2)] * (1 - hs)
  if (dim(Dv)[3] >= 4) {
    rt <- rate_terms(s0, s)
    out <- out + Dv[cbind(cl1, y1, 3)] * rt[[1]] + Dv[cbind(cl1, y1, 4)] * rt[[2]]
  }
  dim(out) <- dim(hs)
  out
}

# Internal: weight of the spring phase (1 well before the pixel's peak, 0 well after) of observations on
# days s of the season-year (vector) for pixels peaking on days pk; autumn = 1 - spring
spring_weight <- function(pk, s, width = 10) {
  1 - 1 / (1 + exp(-outer(-pk, s, "+") / width))
}

# Internal: the day-of-year coefficients of the variable that defines the season (NDVI if fitted)
season_coef <- function(bv, ss) {
  v <- if ("ndvi" %in% ss$fit_vars) "ndvi" else ss$fit_vars[1]
  bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
}

# Internal: sums of x by pixel (rows), for all npix pixels
rowsum_px <- function(x, rows, npix) {
  out <- numeric(npix)
  r <- rowsum(x, rows, reorder = FALSE)
  out[as.integer(rownames(r))] <- r[, 1]
  out
}

# Internal: solve one small symmetric positive-definite system per pixel (rows of G: the k x k matrices;
# rows of rhs: right-hand sides). For k around 36 a loop over the compiled chol() is faster than the
# batched factorisation vectorised over pixels.
solve_spd_rows <- function(G, rhs, k) {
  out <- matrix(NA_real_, nrow(G), k)
  for (i in seq_len(nrow(G))) {
    R <- tryCatch(chol(matrix(G[i, ], k)), error = function(e) NULL)
    if (!is.null(R)) out[i, ] <- backsolve(R, forwardsolve(t(R), rhs[i, ]))
  }
  out
}

# Internal: refit every pixel's typical (day-of-year) curve on time-aligned observations: observation j
# of pixel i at day doy_j - shift_ij, so that the curve has the shape of one season instead of the
# blurred mean of shifted seasons. Periodic cubic P-spline (k, lambda relative to the summed weights,
# kappa first-order penalty) with the screening weights w. Y: list of pixel x scene matrices (values; NA
# where w = 0); A: list (per variable) of pixel x scene aligned days. Returns coefficients (pixel x k)
# per variable.
#
# For metrics the curve should be one smooth season, not follow the noise: `shape` (list: `unimodal`,
# the variables whose curves must rise to one peak in the season window and fall after it, e.g. NDVI;
# `start_doy` and `window` of the season axis; `weight`) adds a penalty on coefficient differences of the
# wrong sign (rising after the peak, falling before it), iterated (Bollaerts, Eilers & van Mechelen 2006);
# for cubic B-splines monotone coefficients give a monotone curve. `robust` (biweight constant, or NA)
# down-weights observations far from the curve, iterated. `free` (logical per pixel): pixels whose curves
# get no shape constraint (clusters in the general mode); `lambda` may differ per pixel.
refit_typical <- function(Y, w, A, k = 36, lambda = 0.03, kappa = 3, period = 365.25, chunk = 2000,
                          shape = NULL, robust = NA, iter = 4, robust_iter = 2, free = NULL) {
  npix <- nrow(w)
  if (length(lambda) == 1) lambda <- rep(lambda, npix)
  if (npix > chunk) {
    # in chunks of pixels: the dense k x k systems and the sparse products take ~70 kB per pixel
    out <- lapply(names(Y), function(v) matrix(NA_real_, npix, k))
    names(out) <- names(Y)
    for (i0 in seq(1, npix, by = chunk)) {
      ii <- i0:min(npix, i0 + chunk - 1)
      part <- refit_typical(lapply(Y, function(m) m[ii, , drop = FALSE]), w[ii, , drop = FALSE],
                            lapply(A, function(m) m[ii, , drop = FALSE]), k, lambda[ii], kappa, period, chunk,
                            shape, robust, iter, robust_iter, free = if (is.null(free)) NULL else free[ii])
      for (v in names(Y)) out[[v]][ii, ] <- part[[v]]
    }
    return(out)
  }
  S <- cyclic_penalty(k) + kappa * cyclic_penalty1(k)
  on <- which(w > 0)
  rows <- ((on - 1) %% npix) + 1
  h <- period / k
  # differences of neighbouring coefficients in season order (the one across the season start is free)
  if (!is.null(shape)) {
    s_knot <- ((((seq_len(k) - 1) * h) - (shape$start_doy - 1)) %% period) + 1
    ord <- order(s_knot)
    nd <- k - 1
    Dm <- matrix(0, nd, k)
    Dm[cbind(seq_len(nd), ord[-1])] <- 1
    Dm[cbind(seq_len(nd), ord[-k])] <- -1
    DD <- t(apply(Dm, 1, function(d) as.vector(tcrossprod(d))))     # rows: vec(d d')
    in_win <- which(s_knot[ord] >= shape$window[1] & s_knot[ord] <= shape$window[2])
    sw_shape <- if (is.null(shape$weight)) 1e3 else shape$weight
  }
  if (k < 4) stop("refit_typical() needs at least 4 basis functions", call. = FALSE)
  pq <- which(upper.tri(diag(4), diag = TRUE), arr.ind = TRUE)
  pq_col <- matrix(0L, 4, 4)
  pq_col[pq] <- seq_len(nrow(pq))
  pq_col[pq[, 2:1]] <- seq_len(nrow(pq))
  out <- lapply(names(Y), function(v) {
    x <- (A[[v]][on] / h) %% k
    i0 <- floor(x)
    f <- x - i0
    B <- bspline4(f)
    # groups of observations by pixel and knot interval (sorted, as rowsum() returns them)
    key <- rows + npix * i0
    uk <- sort(unique(key))
    kr <- ((uk - 1) %% npix) + 1
    ki <- (uk - kr) / npix
    M <- lapply(-1:2, function(o) ((i0 + o) %% k) + 1)
    yv <- Y[[v]][on]
    yv[is.na(yv)] <- 0
    w0 <- w[on]
    wv <- w0
    valley <- !is.null(shape) && v %in% shape$valley
    constrain <- !is.null(shape) && (v %in% shape$unimodal || valley)
    n_it <- if (constrain) max(iter, 6) else if (!is.na(robust)) robust_iter + 1 else 1
    V <- NULL
    w_changed <- TRUE
    for (it in seq_len(n_it)) {
      if (w_changed) {
        # the data part of the systems: rebuilt only when the robust weights change
        sw <- rowsum_px(wv, rows, npix)
        G0 <- outer(lambda * pmax(sw, 1) / k, as.vector(S)) + outer(rep(1e-8, npix), as.vector(diag(k)))
        # the 10 distinct products of the 4 non-zero basis functions (and the 4 right-hand sides) summed
        # per pixel and knot interval in one rowsum(), then added into the pixel's k x k system; for a
        # fixed pair of basis offsets, different intervals of a pixel go to different cells, so every
        # scatter below has distinct targets
        gs <- rowsum(cbind(do.call(cbind, lapply(seq_len(nrow(pq)), function(i) wv * B[[pq[i, 1]]] * B[[pq[i, 2]]])),
                           do.call(cbind, lapply(1:4, function(p) wv * B[[p]] * yv))), key)
        rhs <- matrix(0, npix, k)
        for (p in 1:4) {
          mp <- ((ki + p - 2) %% k)
          for (q in 1:4) {
            mq <- ((ki + q - 2) %% k)
            ix <- kr + npix * (mp * k + mq)
            G0[ix] <- G0[ix] + gs[, pq_col[p, q]]
          }
          ix <- kr + npix * mp
          rhs[ix] <- rhs[ix] + gs[, nrow(pq) + p]
        }
        rm(gs)
        w_changed <- FALSE
      }
      G <- if (is.null(V)) G0 else G0 + (sw_shape * pmax(sw, 1) / k) * (V %*% DD)
      cf <- solve_spd_rows(G, rhs, k)
      if (it == n_it) break
      done <- it >= iter
      if (constrain) {
        # peak: the largest coefficient within the season window; wrong-signed differences penalised
        # (once penalised, a difference stays penalised, so the pattern settles)
        dif <- cf %*% t(Dm)
        if (!valley) {
          pk <- in_win[max.col(cf[, ord[in_win], drop = FALSE], ties.method = "first")]
          rising <- outer(pk, seq_len(nd), ">")      # difference t lies before the peak knot (rank pk)
        } else {
          # autumn colour: falling to a summer minimum, rising to one autumn maximum (searched in the later
          # half of the season window), falling after it
          late <- in_win[s_knot[ord][in_win] >= mean(shape$window)]
          pk <- late[max.col(cf[, ord[late], drop = FALSE], ties.method = "first")]
          cfo <- cf[, ord, drop = FALSE]
          cfo[outer(pk, seq_len(k), "<")] <- Inf      # the summer minimum lies before the autumn peak
          mn <- max.col(-cfo, ties.method = "first")
          rising <- outer(mn, seq_len(nd), "<=") & outer(pk, seq_len(nd), ">")
        }
        Vn <- ((rising & dif < -1e-6) | (!rising & dif > 1e-6)) * 1
        if (!is.null(V)) Vn <- pmax(Vn, V * ((rising & dif <= 0) | (!rising & dif >= 0)))
        if (!is.null(free) && any(free)) Vn[free, ] <- 0       # general-mode pixels: any shape
        if (!is.null(V) && all(Vn == V) && done) break
        done <- FALSE
        V <- Vn
      }
      if (done && !constrain) break
      if (!is.na(robust) && it <= robust_iter) {
        fit <- 0
        for (p in 1:4) fit <- fit + cf[cbind(rows, M[[p]])] * B[[p]]
        r <- yv - fit
        sc <- sqrt(rowsum_px(w0 * r^2, rows, npix) / pmax(rowsum_px(w0, rows, npix), 1e-9))
        sc <- pmax(sc, 1e-4)
        wv <- w0 * biweight(r / sc[rows], robust)
        w_changed <- TRUE
      }
    }
    cf
  })
  names(out) <- names(Y)
  out
}

# Internal: pixel models with timing shifts for one block (see fit_pixels()). For every variable:
#   y = typ(doy - shift) + b * A_c(s) + scale * g_y(s) + e,
#   shift = tau * (cluster spring/autumn shift) + own spring shift * h + own autumn shift * (1 - h),
# with typ the pixel's typical curve refitted on aligned observations, h the spring weight of the
# observation (before or after the pixel's peak), tau shrunk to 1 (rho_tau), b to 1 (rho), own shifts to
# 0 (prior sd own_sd days) and g as in the additive model. Linearised around the current shifts
# (Gauss-Newton); g and the own shifts of a season-year are solved jointly (bordered banded system).
# Returns per variable: typ (pixel x k_b), tau, b, dsp and dau (pixel x year), g (list year -> pixel x
# k) and, with keep_pred, the predictions (pixel x scene, index units); and the final weights.
# With `post` (a function(v, p, U)), after the last round it is called for every variable with its
# parameters p and a function U(y) returning the posterior factors of season-year y (see
# posterior_year()); its results are returned in `post`. NDVI is fitted first, so that `post` can use
# NDVI's curves for the other variables.
pm_fit_timing <- function(d, priors, axis, ss, doy_all, Xy, jy, pen, rho, typ = NULL, rho_tau = 10, own_sd = 5, rounds = 2,
                          n_gn = 2, niter = 3, robust = TRUE, width = 10, keep_pred = FALSE, drops = NULL,
                          post = NULL, general_weight = 1, continuous = NULL, trend = NULL) {
  vars <- names(d$z)
  vars <- c(intersect("ndvi", vars), setdiff(vars, "ndvi"))
  post_out <- list()
  if (is.null(typ)) typ <- list(lambda = ss$lambda, kappa = ss$kappa, shape = NULL, robust = NA)
  npix <- d$npix
  cols <- d$cols
  nc <- length(cols)
  ny <- length(axis$years)
  doy <- matrix(doy_all[cols], npix, nc, byrow = TRUE)
  yi <- match(axis$season_year[cols], axis$years)
  hs <- spring_weight(pixel_peak(season_coef(d$bv, ss), axis), axis$s[cols], width)
  s0 <- if (dim(priors$timing[[vars[1]]])[3] >= 4) pixel_limbs(season_coef(d$bv, ss), axis) else NULL
  Xb <- cyclic_basis(doy_all[cols], ss$k)
  # continuous own curves (sites without a winter gap): one B-spline over the whole series instead of one
  # per season-year, fitted after the timing in the last round (continuous$dates: the scenes' dates)
  Xc <- if (!is.null(continuous) && is.null(trend)) series_basis(continuous$dates[cols], continuous$range, ncol(Xy[[1]])) else NULL
  # long-term trends (fit_trends()): decades from the reference year of every observation
  TT <- if (!is.null(trend)) matrix(trend$tau[cols], npix, nc, byrow = TRUE) else NULL
  # pixels of clusters in the general mode: no timing shifts (own shifts fixed at 0), no shape constraint
  # on the typical curve, additive level, and their data weighted up against the smoothness and shrinkage
  # of their season-year curves (general_weight), so that the observations lead
  gpx <- general_pixels(priors, d$cl, d$weak)
  nu <- ifelse(gpx, 1e4, 1 / own_sd^2)
  gw <- vapply(vars, function(v) general_weight_of(general_weight, v), numeric(1))
  if (!any(gpx)) gw[] <- 1
  W0 <- d$w
  W <- W0
  cl1 <- rep(d$cl + 1, nc)
  y1 <- rep(yi, each = npix)
  par <- lapply(vars, function(v) list(tau = rep(1, npix), b = rep(1, npix), dsp = matrix(0, npix, ny),
                                       dau = matrix(0, npix, ny), g = vector("list", ny),
                                       beta = if (!is.null(trend)) matrix(0, npix, 4, dimnames = list(NULL, c("sp", "au", "amp", "lev")))))
  names(par) <- vars
  # detrended priors (fit_trends()): the trend coefficients start at their prior means (the landscape
  # trend), so that the first typical curve is fitted on observations aligned by the trend; started at
  # zero, the curve is blurred by the trend's shifts and the shifts measured against it come out too small
  if (!is.null(trend) && !is.null(trend$mean0)) {
    for (v in vars) {
      tm <- trend$mean0[[v]]
      if (is.null(tm)) next
      if (!(v %in% priors$amplitude)) tm[["amp"]] <- 0
      par[[v]]$beta[] <- matrix(unlist(tm[c("sp", "au", "amp", "lev")]), npix, 4, byrow = TRUE)
      gp <- general_pixels(priors, d$cl)
      par[[v]]$beta[gp, c("sp", "au")] <- 0
    }
  }
  # shifts (days) of every observation from the parameters
  shift_of <- function(p, Tc) {
    s0 <- p$tau * Tc + p$dsp[, yi, drop = FALSE] * hs + p$dau[, yi, drop = FALSE] * (1 - hs)
    if (!is.null(p$beta)) s0 <- s0 + (p$beta[, "sp"] * hs + p$beta[, "au"] * (1 - hs)) * TT
    s0
  }
  # `pen`: one penalty matrix for all variables, or a list of them by variable; the factors of the
  # season-year systems are computed once per distinct penalty
  pg <- pen_groups(pen, vars)
  pens <- pg$pens
  upen <- pg$upen
  pgrp <- pg$group
  if (!robust) rounds <- 1
  pred <- NULL
  for (rd in seq_len(rounds)) {
    last <- rd == rounds
    # factors per distinct (penalty, general-mode data weight); a weight f on a pixel's data is the same
    # as its penalties divided by f
    keys <- vapply(vars, function(v) paste(pgrp[[v]], gw[[v]]), "")
    Lg <- lapply(stats::setNames(unique(keys), unique(keys)), function(key) {
      v1 <- vars[match(key, keys)]
      Wk <- if (gw[[v1]] != 1) W * ifelse(gpx, gw[[v1]], 1) else W
      # the data weight divides the smoothness penalty; the ridge (shrinkage towards the typical curve and
      # the priors, which takes over in data gaps) keeps its strength: extra ridge mu (gw - 1)
      pn <- upen[[pgrp[[v1]]]]
      rdg <- if (gw[[v1]] != 1) ifelse(gpx, mean(rowSums(pn)) * (gw[[v1]] - 1), 0) else NULL
      lapply(seq_len(ny), function(y) {
        if (!length(jy[[y]])) return(NULL)
        chol_band_many(band_system(Wk[, jy[[y]], drop = FALSE], Xy[[y]], pn, ridge = rdg))
      })
    })
    e2 <- if (!last) matrix(0, npix, nc) else NULL
    if (last && keep_pred) {
      pred <- lapply(vars, function(v) matrix(NA_real_, npix, nc))
      names(pred) <- vars
    }
    for (v in vars) {
      L <- Lg[[keys[[v]]]]
      W_base <- W
      if (gw[[v]] != 1) W <- W * ifelse(gpx, gw[[v]], 1)
      sc <- d$scale[, v]
      cf1 <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      yv <- d$z[[v]] * sc + cf1 %*% t(Xb)
      yv[W0 == 0] <- 0
      Tc <- cluster_shift(priors$timing[[v]], cl1, y1, hs, axis$s[cols], s0)
      Afr <- prior_obs(priors, v, cols)[d$cl + 1, , drop = FALSE]
      # fit_trends() with detrended priors: the cluster's linear level trend is removed from its year
      # anomalies, so that the pixel's trend comes from its own data (trend$lev_ct: per cluster, per decade)
      if (!is.null(trend) && !is.null(trend$lev_ct[[v]])) Afr <- Afr - trend$lev_ct[[v]][d$cl + 1] * TT
      amp <- v %in% priors$amplitude
      P <- Afr / sc
      P[!is.finite(P)] <- 0
      p <- par[[v]]
      sh <- shift_of(p, Tc)
      # with trends, the typical curve describes the reference year: the level trend is removed first
      yv_t <- yv
      if (!is.null(trend) && !is.null(p$typ)) {
        ev0 <- cyclic_eval(p$typ, doy - sh, deriv = FALSE)$val
        yv_t <- yv - trend_level(p$beta, if (amp) ev0 - curve_floor(p$typ) else 0, TT)
        rm(ev0)
      }
      typ_v <- refit_typical(stats::setNames(list(yv_t), v), W, stats::setNames(list(doy - sh), v), ss$k,
                             typical_lambda(typ, gpx), typ$kappa, shape = typ$shape, robust = typ$robust,
                             free = gpx)[[v]]
      fl <- if (amp) curve_floor(typ_v) else NULL
      for (gn in seq_len(n_gn)) {
        ev <- cyclic_eval(typ_v, doy - sh)
        if (amp) {
          # level anomaly as a relative change of the pixel's seasonal amplitude (additive in the
          # general mode)
          u <- ev$val - fl
          u[gpx, ] <- 1
          P <- Afr * u / sc
          rm(u)
          P[!is.finite(P)] <- 0
        }
        zw <- (yv - ev$val - sh * ev$der) / sc
        q <- -ev$der / sc
        rm(ev)
        zw[!is.finite(zw)] <- 0
        q[!is.finite(q)] <- 0
        Tq <- q * Tc
        if (!is.null(trend)) {
          # trend terms: theta = (tau, b, spring shift, autumn shift, amplitude, level trends)
          u_t <- if (amp) cyclic_eval(typ_v, doy - sh, deriv = FALSE)$val - fl else matrix(0, npix, nc)
          K <- list(Tq, P, q * hs * TT, q * (1 - hs) * TT, u_t * TT / sc, TT / sc)
          for (kk in seq_along(K)) K[[kk]][!is.finite(K[[kk]])] <- 0
          tp <- if (is.list(trend$prec)) trend$prec[[v]] else trend$prec
          # weak pixels of seasonal clusters do not follow their cluster's shifts (tau 0)
          wk_t <- if (is.null(d$weak)) rep(FALSE, npix) else d$weak
          prec <- cbind(ifelse(wk_t, 1e6, rho_tau), rho, ifelse(gpx, 1e6, tp[["sp"]]), ifelse(gpx, 1e6, tp[["au"]]),
                        if (amp) tp[["amp"]] else 1e6, tp[["lev"]])
          prec <- matrix(prec, npix, 6)
          # prior means of the trend coefficients: 0 (deviations from the cluster trend) or the landscape
          # trend (detrended priors: the pixel's total trend)
          tm <- if (!is.null(trend$mean0)) trend$mean0[[v]] else NULL
          if (is.null(tm)) tm <- c(sp = 0, au = 0, amp = 0, lev = 0)
          mean0 <- cbind(ifelse(wk_t, 0, 1), 1, ifelse(gpx, 0, tm[["sp"]]), ifelse(gpx, 0, tm[["au"]]),
                         if (amp) tm[["amp"]] else 0, tm[["lev"]])
          mean0 <- matrix(mean0, npix, 6)
          ts <- trend_gn_step(K, zw, W, q, hs, jy, Xy, L, nu, prec, mean0)
          p$tau <- ts$theta[, 1]
          p$b <- ts$theta[, 2]
          p$beta[] <- ts$theta[, 3:6]
          p$dsp <- ts$dsp
          p$dau <- ts$dau
          p$g <- ts$g
          p$Ainv <- ts$Ainv[, 3:6, 3:6, drop = FALSE]
          rm(K, ts, u_t)
          sh <- shift_of(p, Tc)
          next
        }
        # per season-year: everything that does not change within the backfitting iterations
        pre <- lapply(seq_len(ny), function(y) {
          j <- jy[[y]]
          if (!length(j)) return(NULL)
          Wj <- W[, j, drop = FALSE]
          Q1 <- q[, j, drop = FALSE] * hs[, j, drop = FALSE]
          Q2 <- q[, j, drop = FALSE] - Q1
          Pj <- P[, j, drop = FALSE]
          Tj <- Tq[, j, drop = FALSE]
          zj <- zw[, j, drop = FALSE]
          WQ1 <- Wj * Q1
          WQ2 <- Wj * Q2
          C1 <- WQ1 %*% Xy[[y]]
          C2 <- WQ2 %*% Xy[[y]]
          # u = Bg^-1 X'W(z - tau T - b P) = u0 - tau uT - b uP
          sol <- chol_band_solve(L[[y]], list((Wj * zj) %*% Xy[[y]], (Wj * Tj) %*% Xy[[y]],
                                             (Wj * Pj) %*% Xy[[y]], C1, C2))
          V1 <- sol[[4]]
          V2 <- sol[[5]]
          s11 <- rowSums(WQ1 * Q1) + nu - rowSums(C1 * V1)
          s12 <- rowSums(WQ1 * Q2) - rowSums(C1 * V2)
          s22 <- rowSums(WQ2 * Q2) + nu - rowSums(C2 * V2)
          list(j = j, Wj = Wj, Q1 = Q1, Q2 = Q2, Pj = Pj, Tj = Tj, zj = zj, C1 = C1, C2 = C2,
               u0 = sol[[1]], uT = sol[[2]], uP = sol[[3]], V1 = V1, V2 = V2, det = s11 * s22 - s12^2,
               s11 = s11, s12 = s12, s22 = s22,
               # t = Q'W r - C'u, linear in tau and b
               t1 = rowSums(WQ1 * zj) - rowSums(C1 * sol[[1]]), t1T = rowSums(WQ1 * Tj) - rowSums(C1 * sol[[2]]),
               t1P = rowSums(WQ1 * Pj) - rowSums(C1 * sol[[3]]),
               t2 = rowSums(WQ2 * zj) - rowSums(C2 * sol[[1]]), t2T = rowSums(WQ2 * Tj) - rowSums(C2 * sol[[2]]),
               t2P = rowSums(WQ2 * Pj) - rowSums(C2 * sol[[3]]),
               aTT = rowSums(Wj * Tj * Tj), aTP = rowSums(Wj * Tj * Pj), aPP = rowSums(Wj * Pj * Pj),
               rT = rowSums(Wj * Tj * zj), rP = rowSums(Wj * Pj * zj))
        })
        for (it in seq_len(niter)) {
          a11 <- a12 <- a22 <- r1 <- r2 <- 0
          for (y in seq_len(ny)) {
            e <- pre[[y]]
            if (is.null(e)) next
            t1 <- e$t1 - p$tau * e$t1T - p$b * e$t1P
            t2 <- e$t2 - p$tau * e$t2T - p$b * e$t2P
            d1 <- (e$s22 * t1 - e$s12 * t2) / e$det
            d2 <- (e$s11 * t2 - e$s12 * t1) / e$det
            p$dsp[, y] <- d1
            p$dau[, y] <- d2
            p$g[[y]] <- e$u0 - p$tau * e$uT - p$b * e$uP - e$V1 * d1 - e$V2 * d2
            # (tau, b) given the own parts: sums of W T (z - own) and W P (z - own)
            Fo <- p$g[[y]] %*% t(Xy[[y]]) + e$Q1 * d1 + e$Q2 * d2
            WF <- e$Wj * Fo
            a11 <- a11 + e$aTT
            a12 <- a12 + e$aTP
            a22 <- a22 + e$aPP
            r1 <- r1 + e$rT - rowSums(WF * e$Tj)
            r2 <- r2 + e$rP - rowSums(WF * e$Pj)
          }
          a11 <- a11 + rho_tau
          a22 <- a22 + rho
          r1 <- r1 + rho_tau
          r2 <- r2 + rho
          det <- a11 * a22 - a12^2
          p$tau <- (a22 * r1 - a12 * r2) / det
          p$b <- (a11 * r2 - a12 * r1) / det
        }
        rm(pre)
        sh <- shift_of(p, Tc)
      }
      if (last && !is.null(Xc)) {
        # continuous own curve across the season-year boundaries, at the final timing, tau and b: the
        # same smoothness and shrinkage per day as the season-year curves
        evc <- cyclic_eval(typ_v, doy - sh, deriv = FALSE)
        Pc <- Afr * level_factor(amp, evc$val, typ_v, gpx, fl) / sc
        Pc[!is.finite(Pc)] <- 0
        zr <- (yv - evc$val) / sc - p$b * Pc
        zr[!is.finite(zr)] <- 0
        pn <- if (is.list(pen)) pen[[v]] else pen
        mu_v <- mean(rowSums(pn))
        penc <- year_penalty(ncol(Xc), pn[1, 1] - mu_v, mu_v)
        rdg <- if (gw[[v]] != 1) ifelse(gpx, mu_v * (gw[[v]] - 1), 0) else NULL
        Lc <- chol_band_many(band_system(W, Xc, penc, ridge = rdg))
        p$gc <- chol_band_solve(Lc, list((W * zr) %*% Xc))[[1]]
        rm(evc, Pc, zr, Lc)
      }
      # residuals and predictions at the final shifts (not linearised); in the last round also the
      # pixel's robust residual scale (index units), for the plausibility rules of the metrics
      {
        ev <- cyclic_eval(typ_v, doy - sh, deriv = FALSE)
        own <- own_curve(p, Xc, Xy, jy, npix, nc)
        pv <- ev$val + sc * (p$b * P + own)
        if (!is.null(trend)) pv <- pv + trend_level(p$beta, if (amp) ev$val - fl else 0, TT)
        if (last) p$rsd <- sc * row_mad((yv - pv) / sc, W > 0)
        if (last && !is.null(trend)) p$s2 <- posterior_sigma2((yv - pv) / sc, W)
        if (!last) {
          e <- (yv - pv) / sc
          e[!is.finite(e)] <- 0
          e2 <- e2 + e^2
          if (!is.null(drops) && v == drops$var && rd == 1) {
            e_drop <- e
            val_drop <- yv
            # observations where the pixel's (shifted) typical curve is in the upper half of its seasonal
            # amplitude: a drop must start from normal greenness reached that season
            pk_v <- apply(typ_v %*% t(cyclic_basis(seq(1, 365, 2), ncol(typ_v))), 1, max)
            fl_v <- curve_floor(typ_v)
            high_drop <- cyclic_eval(typ_v, doy - sh, deriv = FALSE)$val >= fl_v + 0.5 * (pk_v - fl_v)
            high_drop[gpx, ] <- TRUE        # general mode: a drop may start at any level (fires, harvests)
          }
        }
        if (!is.null(pred)) pred[[v]] <- pv
        rm(ev, own, pv)
      }
      p$typ <- typ_v
      if (last && !is.null(post)) {
        # posterior of the season-year parameters (own level curve and own shifts) at the final shifts
        ev <- cyclic_eval(typ_v, doy - sh)
        if (amp) {
          P <- Afr * level_factor(TRUE, ev$val, typ_v, gpx, fl) / sc
          P[!is.finite(P)] <- 0
        }
        own <- own_curve(p, Xc, Xy, jy, npix, nc)
        e <- (yv - ev$val - sc * (p$b * P + own)) / sc
        e[!is.finite(e)] <- 0
        qd <- -ev$der / sc
        qd[!is.finite(qd)] <- 0
        rm(ev, own)
        s2 <- posterior_sigma2(e, W)
        rdg_v <- if (gw[[v]] != 1) ifelse(gpx, mean(rowSums(pens[[v]])) * (gw[[v]] - 1), 0) else NULL
        U <- function(y) {
          u <- posterior_year(W[, jy[[y]], drop = FALSE], qd[, jy[[y]], drop = FALSE],
                              hs[, jy[[y]], drop = FALSE], Xy[[y]], pens[[v]], nu, ridge = rdg_v)
          if (!is.null(u)) u$s2 <- s2
          u
        }
        post_out[[v]] <- post(v, p, U)
        rm(e, qd, U)
      }
      par[[v]] <- p
      W <- W_base
      rm(yv, Tc, P, Afr, zw, q, Tq)
    }
    if (!last && !is.null(drops) && exists("e_drop", inherits = FALSE)) {
      # abrupt drops found after the first round
      dd <- detect_drops(e_drop, W0 > 0, d$scale[, drops$var], axis, cols, jy, k = drops$k,
                         min_n = drops$min_n, pre = drops$pre, high = high_drop, val = val_drop,
                         recover = if (is.null(drops$recover)) 20 else drops$recover)
      # by default a drop is real dynamics: its observations stay in the season-year curves at full
      # weight (exempt from the robust down-weighting, which would treat them as outliers); with
      # `exclude` the curves describe the undamaged phenology instead
      drop_exclude <- isTRUE(drops$exclude)
      if (drop_exclude) W0[dd$flag] <- 0
      drop_flag <- dd$flag
      drop_out <- dd[c("doy", "size", "n")]
      rm(e_drop, high_drop, val_drop)
    }
    if (!last) {
      W <- W0 * biweight(sqrt(e2 / length(vars)), 4)
      if (exists("drop_flag", inherits = FALSE) && !isTRUE(drops$exclude)) {
        W[drop_flag] <- W0[drop_flag]
        # a drop is abrupt: in its pixel-year the data get `boost` times the weight against the smoothness
        # and shrinkage priors, so that the curve can follow the drop instead of smearing it over weeks
        boost <- if (is.null(drops$boost)) 1 else drops$boost
        if (boost != 1) {
          for (y in seq_len(ny)) {
            j <- jy[[y]]
            if (!length(j)) next
            rows <- which(rowSums(drop_flag[, j, drop = FALSE]) > 0)
            if (length(rows)) W[rows, j] <- W[rows, j] * boost
          }
        }
      }
    }
  }
  list(par = par, w = W, pred = pred, drops = if (exists("drop_out", inherits = FALSE)) drop_out else NULL,
       post = post_out)
}

# Internal: residual variance of every pixel's fit (standardised units): weighted mean square of the
# residuals over its kept observations (an observation of weight w has variance sigma^2 / w), floored
# at 0.05^2 so that a near-perfect fit does not give vanishing uncertainty; 1 (the stage-1 scale) for
# pixels with fewer than 3 observations
posterior_sigma2 <- function(e, W) {
  n <- rowSums(W > 0)
  s2 <- rowSums(W * e^2) / pmax(n, 1)
  s2[n < 3 | !is.finite(s2)] <- 1
  pmax(s2, 0.05^2)
}

# Internal: posterior factors of the parameters of one season-year of every pixel: the own level curve
# g (k coefficients) and the own spring and autumn shifts, from the same penalised system as the fit
# (data with weights W, priors with precisions `pen` for g and nu = 1 / own_sd^2 for the shifts). As in
# penalised regression generally (e.g. mgcv), the posterior covariance is sigma^2 times the inverse of
# this system, sigma^2 the residual variance of the pixel's fit: the posterior whose mean is the fitted
# estimate. Returns the banded Cholesky factor L of g's block, V = B^-1 C' (pixel x k, one per shift; C
# the cross-products of g and the shifts) and the Schur complement of the shifts (s11, s12, s22):
# Cov(shifts) = sigma^2 S^-1, and g given the shifts has covariance sigma^2 B^-1 and mean -V (shifts).
posterior_year <- function(W, q, hs, X, pen, nu, ridge = NULL) {
  if (!ncol(W)) return(NULL)
  Wj <- W
  L <- chol_band_many(band_system(Wj, X, pen, ridge = ridge))
  Q1 <- q * hs
  Q2 <- q - Q1
  WQ1 <- Wj * Q1
  WQ2 <- Wj * Q2
  C1 <- WQ1 %*% X
  C2 <- WQ2 %*% X
  V <- chol_band_solve(L, list(C1, C2))
  list(L = L, V1 = V[[1]], V2 = V[[2]],
       s11 = rowSums(WQ1 * Q1) + nu - rowSums(C1 * V[[1]]),
       s12 = rowSums(WQ1 * Q2) - rowSums(C1 * V[[2]]),
       s22 = rowSums(WQ2 * Q2) + nu - rowSums(C2 * V[[2]]))
}

# Internal: solves L' x = z for banded lower factors L (band storage as in band_system()); with z
# standard normal, x has covariance (L L')^-1
chol_band_back <- function(L, z) {
  d <- dim(L)
  k <- d[2]
  bw <- d[3] - 1
  x <- matrix(0, d[1], k)
  for (i in k:1) {
    s <- z[, i]
    for (m in seq_len(min(bw, k - i))) s <- s - L[, i + m, m + 1] * x[, i + m]
    x[, i] <- s / L[, i, 1]
  }
  x
}

# Internal: cyclic curves (coefficients, pixel x k) tabulated on days 1-367 of the year
curve_table <- function(cf, period = 365.25) {
  cf %*% t(cyclic_basis(1:367, ncol(cf), period))
}

# Internal: tabulated curves (curve_table()) at fractional days of year D (pixel x points), by linear
# interpolation between days
table_eval <- function(tab, D, period = 365.25) {
  n <- nrow(tab)
  D <- D - 1
  out <- which(D < 0 | D >= period)
  if (length(out)) D[out] <- D[out] %% period
  i0 <- as.vector(floor(D))
  f <- as.vector(D) - i0
  # linear index of day i0 + 1 (pixel index recycled over the columns of D)
  li <- seq_len(n) + n * i0
  v <- tab[li]
  v <- v + (tab[li + n] - v) * f
  dim(v) <- dim(D)
  v
}

# Internal: standard deviation over the third dimension (draws) of an array, NA where fewer than half of
# the draws are defined
sd_draws <- function(a) {
  dm <- dim(a)
  m <- matrix(a, dm[1] * dm[2], dm[3])
  n <- rowSums(!is.na(m))
  mu <- rowSums(m, na.rm = TRUE) / pmax(n, 1)
  v <- rowSums((m - mu)^2, na.rm = TRUE) / pmax(n - 1, 1)
  out <- sqrt(v)
  out[n < dm[3] / 2] <- NA
  matrix(out, dm[1], dm[2])
}

# Internal: 1.4826 x median absolute value of every row's kept entries (NA with fewer than 3)
row_mad <- function(e, keep) {
  vapply(seq_len(nrow(e)), function(i) {
    x <- e[i, keep[i, ] & is.finite(e[i, ])]
    if (length(x) < 3) NA_real_ else 1.4826 * stats::median(abs(x))
  }, numeric(1))
}

# Internal: robust noise scale of every row's kept entries (columns in time order), from the differences
# of consecutive entries (1.4826 x median |difference| / sqrt(2)): a step (a drop that lasts) affects only
# one difference, while it would inflate the median absolute residual; at least half the median scale
robust_row_scale <- function(e, keep) {
  m <- vapply(seq_len(nrow(e)), function(i) {
    x <- e[i, keep[i, ]]
    if (length(x) < 3) return(NA_real_)
    1.4826 * stats::median(abs(diff(x))) / sqrt(2)
  }, numeric(1))
  m[!is.finite(m)] <- stats::median(m, na.rm = TRUE)
  m[!is.finite(m)] <- 1
  pmax(m, 0.5 * stats::median(m, na.rm = TRUE), 1e-6)
}

# Internal: abrupt drops (e.g. defoliation, frost damage): in every pixel-year, the longest run of at
# least min_n kept observations (in time order, within the season window) whose residuals, relative to
# the pixel's own robust residual scale, are below -k, after at least `pre` normal observations (e > -1) in the same season-year, so that a
# late green-up at the start of the season is not a drop. Observations between -k and -1 neither extend
# nor break a run; a normal one ends it. Returns the observations of the runs (flag, pixel x scene of
# the block) and per pixel-year the day of year the run starts, its mean residual in index units and
# its number of low observations (NA / 0 where none). With `high` (pixel x scene: the typical curve in
# the upper half of the pixel's seasonal amplitude), only normal observations there count towards `pre`:
# a drop starts from normal greenness reached that season, while a drought keeps the pixel low from the
# start and is left to the level anomalies. With `val` (the index values, pixel x scene), a run after
# which the index recovers within `recover` days (at least two kept observations back above the run's
# mean plus half its depth below the two normal observations before it) is not a drop: defoliation or
# frost damage lasts, whereas a run of hazy or cloud-edge scenes that slipped through the screening
# does not (seen at Varangerbotn, 13-17 Aug 2020).
detect_drops <- function(e, keep, sc, axis, cols, jy, k = 3, min_n = 3, pre = 2, high = NULL, val = NULL,
                         recover = 20) {
  npix <- nrow(e)
  ny <- length(jy)
  # residuals relative to each pixel's own robust scale of the fit (the stage-1 scales are inflated by
  # the blurred multi-year baselines); the residuals in index units for the sizes
  ei <- e * sc
  rs <- robust_row_scale(e, keep)
  e <- e / rs
  flag <- matrix(FALSE, npix, ncol(e))
  out_doy <- out_size <- matrix(NA_real_, npix, ny)
  out_n <- matrix(0, npix, ny)
  s_all <- axis$s[cols]
  for (y in seq_len(ny)) {
    j <- jy[[y]]
    j <- j[s_all[j] >= axis$window[1] & s_all[j] <= axis$window[2]]
    if (length(j) < min_n + pre) next
    j <- j[order(s_all[j])]
    n_norm <- run_len <- run_sum <- best_len <- best_sum <- numeric(npix)
    run_start <- best_start <- best_end <- last_low <- integer(npix)
    # index values: the last two normal ones (pre-drop level) and the run's sum
    last1 <- last2 <- run_pre <- best_pre <- run_vsum <- best_vsum <- rep(NA_real_, npix)
    close_run <- function(idx) {
      better <- idx & run_len >= min_n & run_len > best_len
      best_len[better] <<- run_len[better]
      best_sum[better] <<- run_sum[better]
      best_start[better] <<- run_start[better]
      best_end[better] <<- last_low[better]
      best_pre[better] <<- run_pre[better]
      best_vsum[better] <<- run_vsum[better]
      run_len[idx] <<- 0
      run_sum[idx] <<- 0
      run_vsum[idx] <<- 0
    }
    for (t in seq_along(j)) {
      c0 <- j[t]
      kp <- keep[, c0]
      ev <- e[, c0]
      low <- kp & ev < -k & n_norm >= pre
      normal <- kp & ev > -1
      # normal observations that count as "normal greenness reached": in the upper half of the amplitude
      norm_high <- if (is.null(high)) normal else normal & high[, c0]
      start <- low & run_len == 0
      run_start[start] <- t
      if (!is.null(val)) {
        run_pre[start] <- (last1[start] + last2[start]) / 2
        run_vsum[start] <- 0
        run_vsum[low] <- run_vsum[low] + val[low, c0]
      }
      run_len[low] <- run_len[low] + 1
      run_sum[low] <- run_sum[low] + ei[low, c0]
      last_low[low] <- t
      close_run(normal & run_len > 0)
      n_norm[norm_high] <- n_norm[norm_high] + 1
      if (!is.null(val)) {
        last2[norm_high] <- last1[norm_high]
        last1[norm_high] <- val[norm_high, c0]
      }
    }
    close_run(run_len > 0)
    if (!is.null(val) && recover > 0) {
      # runs the index recovers from within `recover` days are transient contamination, not drops
      cand <- which(best_len > 0 & is.finite(best_pre))
      if (length(cand)) {
        thr <- best_vsum[cand] / best_len[cand]
        thr <- thr + 0.5 * (best_pre[cand] - thr)
        n_rec <- numeric(length(cand))
        s_end <- s_all[j[best_end[cand]]]
        for (t in seq_along(j)) {
          c0 <- j[t]
          after <- t > best_end[cand] & s_all[c0] <= s_end + recover
          rec <- after & keep[cand, c0] & val[cand, c0] >= thr
          n_rec[rec] <- n_rec[rec] + 1
        }
        best_len[cand[n_rec >= 2]] <- 0
      }
    }
    found <- which(best_len > 0)
    if (!length(found)) next
    out_doy[found, y] <- season_doy(s_all[j[best_start[found]]], axis$start_doy)
    out_size[found, y] <- best_sum[found] / best_len[found]
    out_n[found, y] <- best_len[found]
    # flag the run's kept observations that are not normal
    for (t in seq_along(j)) {
      inr <- found[best_start[found] <= t & best_end[found] >= t]
      if (!length(inr)) next
      c0 <- j[t]
      f <- inr[keep[inr, c0] & e[inr, c0] <= -1]
      flag[f, c0] <- TRUE
    }
  }
  list(flag = flag, doy = out_doy, size = out_size, n = out_n)
}

# Internal: autumn colour indices (group "autumn" in the index table), which get colour metrics
is_colour_index <- function(v) {
  ix <- .ruska_indices[[v]]
  !is.null(ix) && identical(ix$group, "autumn")
}

# Internal: day of the season-year of each curve's peak (middle of the days within 10 % of the amplitude
# from the maximum, as in curve_metrics())
curve_peak_s <- function(cv, sg) {
  ng <- ncol(cv)
  out <- rep(NA_real_, nrow(cv))
  ok <- stats::complete.cases(cv)
  if (!any(ok)) return(out)
  x <- cv[ok, , drop = FALSE]
  pk <- max.col(x, ties.method = "first")
  peak <- x[cbind(seq_len(nrow(x)), pk)]
  amp <- peak - pmin(x[, 1], x[, ng])
  near <- x >= peak - 0.1 * amp
  out[ok] <- sg[round(rowSums(near * matrix(seq_len(ng), nrow(x), ng, byrow = TRUE)) / pmax(rowSums(near), 1))]
  out
}

# Internal: names of the curve-based autumn colour metrics
colour_metric_names <- function() {
  c("summer", "peak", "peak_doy", "amp", "amp_rel", "amp_norm", "up_doy", "down_doy", "days")
}

# Internal: autumn colour metrics of curves (pixel x day on the season days sg) of an index such as PSRI
# (yellowing) or mARI (reddening), relative to each curve's mid-summer: `ref` is the season day of the
# pixel's NDVI peak in that season-year. summer: the index at the NDVI peak; peak, peak_doy: its maximum
# after the NDVI peak (within `canopy`, a logical pixel x day matrix of days with the canopy still
# present, if given: for PSRI, whose post-leaf-fall litter and ground stay "yellow"); amp: peak - summer
# (colour intensity); amp_rel: amp / summer (relative to the pixel's own summer level, comparable across
# canopy densities for mARI, whose NIR factor follows them; NA unless `rel`: PSRI's small, background-
# dependent summer level makes the ratio unstable); amp_norm: amp / `ndvi_amp`, the pixel's typical
# seasonal NDVI amplitude (intensity per unit of deciduous greenness that can turn colour: comparable
# between mixed, sparse and dense canopies); up_doy, down_doy: first and last day after the NDVI peak on
# which the curve is above half the intensity (NA for down_doy and days when the colour has not faded
# below it by the end of the window); days: down_doy - up_doy. The timing metrics are NA where amp <=
# min_amp (no clear colour peak).
colour_metrics <- function(cv, sg, start_doy, ref, min_amp = 0, canopy = NULL, rel = TRUE, ndvi_amp = NULL) {
  n <- nrow(cv)
  ng <- ncol(cv)
  nm <- colour_metric_names()
  min_amp <- rep_len(min_amp, n)
  out <- matrix(NA_real_, n, length(nm), dimnames = list(NULL, nm))
  ok <- stats::complete.cases(cv) & is.finite(ref)
  if (!any(ok)) return(out)
  x <- cv[ok, , drop = FALSE]
  m <- nrow(x)
  idx <- matrix(seq_len(ng), m, ng, byrow = TRUE)
  r <- pmin(pmax(findInterval(ref[ok], sg), 1), ng)
  summer <- x[cbind(seq_len(m), r)]
  aut <- idx >= r
  if (!is.null(canopy)) {
    cn <- canopy[ok, , drop = FALSE]
    cn[is.na(cn)] <- TRUE
    # keep at least the reference day, so that every curve has a search range
    cn[cbind(seq_len(m), r)] <- TRUE
    aut <- aut & cn
  }
  xa <- x
  xa[!aut] <- -Inf
  pk <- max.col(xa, ties.method = "first")
  peak <- x[cbind(seq_len(m), pk)]
  amp <- peak - summer
  thr <- summer + 0.5 * amp
  above <- x >= thr
  up <- max.col(above & idx >= r & idx <= pk, ties.method = "first")
  # last day above the threshold in the run that contains the peak
  below_after <- !above & idx > pk
  first_below <- ifelse(rowSums(below_after) > 0, max.col(below_after, ties.method = "first"), NA)
  dn <- first_below - 1
  # colour timing only where there is colour: intensity above min_amp (e.g. a share of the index's noise
  # scale); the intensity itself is kept everywhere ("almost no red" is informative)
  good <- amp > pmax(min_amp[ok], 0)
  out[ok, "summer"] <- summer
  out[ok, "peak"] <- peak
  out[ok, "peak_doy"] <- ifelse(good, season_doy(sg[pk], start_doy), NA)
  out[ok, "amp"] <- amp
  out[ok, "amp_rel"] <- if (rel) ifelse(summer > 0, amp / summer, NA) else NA
  if (!is.null(ndvi_amp)) {
    na <- ndvi_amp[ok]
    out[ok, "amp_norm"] <- ifelse(is.finite(na) & na > 0.05, amp / na, NA)
  }
  out[ok, "up_doy"] <- ifelse(good, season_doy(sg[up], start_doy), NA)
  out[ok, "down_doy"] <- ifelse(good & !is.na(dn), season_doy(sg[pmax(dn, 1)], start_doy), NA)
  out[ok, "days"] <- ifelse(good & !is.na(dn), sg[pmax(dn, 1)] - sg[up], NA)
  out
}

# Internal: days on which the canopy is still present after the NDVI peak: the NDVI year curve (pixel x
# day) at least `frac` of the way from its post-peak minimum to its peak (before the peak: TRUE)
canopy_days <- function(ncv, frac = 0.25) {
  ng <- ncol(ncv)
  idx <- matrix(seq_len(ng), nrow(ncv), ng, byrow = TRUE)
  pk <- max.col(ncv, ties.method = "first")
  after <- idx >= pk
  xa <- ncv
  xa[!after] <- Inf
  lo <- apply(xa, 1, min)
  hi <- ncv[cbind(seq_len(nrow(ncv)), pk)]
  !after | ncv >= lo + frac * (hi - lo)
}

# Internal: autumn data support of a colour peak: days from the modelled colour peak to the nearest kept
# observation of the season-year (peak_gap) and the kept observations after the NDVI peak (aut_n)
colour_support <- function(w, s_obs, jy_y, peak_s, ref_s) {
  npix <- nrow(w)
  gap <- rep(NA_real_, npix)
  na <- rep(0, npix)
  if (!length(jy_y)) return(cbind(peak_gap = gap, aut_n = na))
  wy <- w[, jy_y, drop = FALSE] > 0
  sy <- s_obs[jy_y]
  dmat <- abs(outer(peak_s, sy, "-"))
  dmat[!wy] <- Inf
  gap <- apply(dmat, 1, min)
  gap[!is.finite(gap)] <- NA
  na <- rowSums(wy & outer(ref_s, sy, "<="))
  cbind(peak_gap = gap, aut_n = na)
}

# Internal: pixel models with timing shifts of one block, with metrics, coefficients and support
fit_block_timing <- function(cube, row, nrows, vars, ss, priors, settings, pen, sg) {
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  t_read <- system.time(
    d <- pm_block_data(cube, row, nrows, vars, ss, settings$uncertain_weight, settings$screen_args)
  )[["elapsed"]]
  npix <- d$npix
  gpx_b <- general_pixels(priors, d$cl)
  doy_g <- season_doy(sg, axis$start_doy)
  Xg <- year_basis(sg, k)
  support <- matrix(0, npix, ny)
  fit <- NULL
  hs_g <- spring_weight(pixel_peak(season_coef(d$bv, ss), axis), sg, settings$width)
  Dg <- matrix(doy_g, npix, length(sg), byrow = TRUE)
  s0_g <- if (dim(priors$timing[[vars[1]]])[3] >= 4) pixel_limbs(season_coef(d$bv, ss), axis) else NULL
  # cluster timing of every pixel on the season days of the metrics grid in season-year y
  shift_grid <- function(v, y) {
    cluster_shift(priors$timing[[v]], rep(d$cl + 1, length(sg)), rep(y, npix * length(sg)), hs_g, sg, s0_g)
  }
  # metric uncertainty (posterior draws), computed inside the fit while each variable's posterior factors
  # are at hand; NDVI comes first and gives the colour indices their mid-summer reference
  n_draws <- if (is.null(settings$n_draws)) 0 else settings$n_draws
  unc_ref <- NULL
  post_fun <- if (n_draws > 0) {
    pk_fb <- pixel_peak(season_coef(d$bv, ss), axis)
    function(v, p, U) {
      r <- metric_uncertainty(v, p, U, d, priors, settings, sg, Xg, Dg, hs_g, if (is.list(pen)) pen[[v]] else pen,
                              shift_grid,
                              if (is.null(unc_ref)) rep(list(pk_fb), ny) else unc_ref)
      if (v == "ndvi") unc_ref <<- r$ref
      r$out
    }
  }
  cont <- if (isTRUE(settings$continuous)) list(dates = as.numeric(cube$scenes$date), range = series_range(axis))
  if (length(d$cols)) {
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    dset <- if (!is.null(settings$drop_var) && settings$drop_var %in% vars) {
      list(var = settings$drop_var, k = settings$drop_k, min_n = settings$drop_min, pre = settings$drop_pre,
           recover = settings$drop_recover, exclude = isTRUE(settings$drop_exclude),
           boost = if (is.null(settings$drop_boost)) 1 else settings$drop_boost)
    }
    fit <- pm_fit_timing(d, priors, axis, ss, cube$scenes$doy, Xy, jy, pen, settings$rho, typ = priors$settings$typ,
                         rho_tau = settings$rho_tau, own_sd = settings$own_sd, robust = settings$robust,
                         width = settings$width, drops = dset, post = post_fun,
                         general_weight = if (is.null(settings$general_weight)) 1 else settings$general_weight,
                         continuous = cont)
    inwin <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
    for (y in seq_len(ny)) support[, y] <- rowSums(d$w[, jy[[y]][inwin[jy[[y]]]], drop = FALSE] > 0)
  }
  metrics <- coef <- list()
  # reference for the colour metrics: the day of each curve's NDVI peak (mid-summer); NDVI is computed
  # first, the stage-1 NDVI peak is the fallback
  ref_var <- if ("ndvi" %in% vars) "ndvi" else ""
  pk0 <- pixel_peak(season_coef(d$bv, ss), axis)
  ref_s <- list(typical = pk0, years = rep(list(pk0), ny))
  rel <- ndvi_rel_amp(d$bv, ss, axis, sg)
  # for the colour metrics: the pixel's typical NDVI amplitude and, per season-year, the days with the
  # canopy still present (from the NDVI year curves)
  ndvi_amp <- NULL
  canopy_y <- vector("list", ny)
  for (v in c(intersect(ref_var, vars), setdiff(vars, ref_var))) {
    sc <- d$bv[, paste0(v, "_scale")]
    p <- if (!is.null(fit)) fit$par[[v]] else NULL
    typ <- if (!is.null(p)) p$typ else d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
    colour <- is_colour_index(v)
    use_canopy <- colour && v %in% settings$colour_canopy_vars
    met <- function(cv, ref, y = NULL) {
      if (colour) colour_metrics(cv, sg, axis$start_doy, ref, min_amp = settings$colour_min * sc,
                                 canopy = if (use_canopy && !is.null(y)) canopy_y[[y]],
                                 rel = v %in% settings$colour_rel_vars, ndvi_amp = ndvi_amp)
      else cbind(curve_metrics(cv, sg, axis$start_doy), peak_metrics(cv, sg, axis$start_doy, spl))
    }
    tv <- cyclic_eval(typ, Dg, deriv = FALSE)$val
    spl <- if (colour) NULL else season_split(tv)
    mv <- met(tv, ref_s$typical)
    if (!colour) mv <- cbind(mv, ndvi_rel_amp = rel)
    if (v == ref_var) {
      ref_s$typical <- curve_peak_s(tv, sg)
      ndvi_amp <- apply(tv, 1, max) - apply(tv, 1, min)
    }
    cf_out <- matrix(NA_real_, npix, 2 + ss$k + ny * (k + 2))
    cf_out[, 2 + seq_len(ss$k)] <- typ
    if (!is.null(p)) {
      cf_out[, 1] <- p$b
      cf_out[, 2] <- p$tau
    }
    for (y in seq_len(ny)) {
      Dc <- priors$timing[[v]][d$cl + 1, y, , drop = FALSE]
      dsp <- if (!is.null(p)) p$dsp[, y] else 0
      dau <- if (!is.null(p)) p$dau[, y] else 0
      tau <- if (!is.null(p)) p$tau else 1
      b <- if (!is.null(p)) p$b else 1
      shift_sp <- tau * Dc[, 1, 1] + dsp
      shift_au <- tau * Dc[, 1, 2] + dau
      sh <- tau * shift_grid(v, y) + dsp * hs_g + dau * (1 - hs_g)
      Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
      sv <- cyclic_eval(typ, Dg - sh, deriv = FALSE)$val
      cv <- sv + b * Ag * level_factor(v %in% priors$amplitude, sv, typ, gpx_b)
      if (!is.null(p) && !is.null(p$gc)) {
        # continuous own curve: evaluated on the season-year's days; its coefficients are stored in the
        # g slots of the season-years in order (pixel_fit() rebuilds it with series_basis())
        cv <- cv + sc * (p$gc %*% t(series_basis(season_dates(axis, years[y], sg), cont$range, k)))
        off <- 2 + ss$k + (y - 1) * (k + 2)
        cf_out[, off + 1] <- dsp
        cf_out[, off + 2] <- dau
        idx <- (y - 1) * k + seq_len(k)
        idx <- idx[idx <= ncol(p$gc)]
        if (length(idx)) cf_out[, off + 2 + seq_along(idx)] <- p$gc[, idx]
      } else if (!is.null(p) && !is.null(p$g[[y]])) {
        cv <- cv + sc * (p$g[[y]] %*% t(Xg))
        off <- 2 + ss$k + (y - 1) * (k + 2)
        cf_out[, off + 1] <- dsp
        cf_out[, off + 2] <- dau
        cf_out[, off + 2 + seq_len(k)] <- p$g[[y]]
      }
      if (colour) {
        cm <- met(cv, ref_s$years[[y]], y)
        pk_s <- sg[1] + (((cm[, "peak_doy"] - season_doy(sg[1], axis$start_doy)) %% 365))
        cs <- if (length(d$cols)) colour_support(d$w, axis$s[d$cols], jy[[y]], pk_s, ref_s$years[[y]]) else
          cbind(peak_gap = rep(NA_real_, npix), aut_n = rep(0, npix))
        mv <- cbind(mv, cm, shift_sp, shift_au, cs)
      } else {
        mv <- cbind(mv, met(cv, ref_s$years[[y]]), shift_sp, shift_au)
      }
      if (v == ref_var) {
        ref_s$years[[y]] <- curve_peak_s(cv, sg)
        canopy_y[[y]] <- canopy_days(cv, settings$colour_canopy)
      }
    }
    metrics[[v]] <- if (colour) mv else mask_low_season(mv, rel, settings$min_rel_amp)
    coef[[v]] <- cf_out
  }
  drops <- matrix(NA_real_, npix, 3 * ny)
  if (!is.null(fit) && !is.null(fit$drops)) {
    for (y in seq_len(ny)) {
      drops[, 3 * (y - 1) + 1] <- fit$drops$doy[, y]
      drops[, 3 * (y - 1) + 2] <- fit$drops$size[, y]
      drops[, 3 * (y - 1) + 3] <- fit$drops$n[, y]
    }
  }
  unc <- NULL
  if (n_draws > 0) {
    unc <- lapply(vars, function(v) {
      if (!is.null(fit) && !is.null(fit$post[[v]])) return(fit$post[[v]])
      matrix(NA_real_, npix, ny * length(uncertainty_names(v)))
    })
    names(unc) <- vars
  }
  if (!is.null(unc) && !is.null(ndvi_amp)) for (v in vars[vapply(vars, is_colour_index, TRUE)]) {
    un <- rep(uncertainty_names(v), ny)
    ia <- which(un == "amp_se")
    inr <- which(un == "amp_norm_se")
    for (j in seq_along(ia)) unc[[v]][, inr[j]] <- ifelse(ndvi_amp > 0.05, unc[[v]][, ia[j]] / ndvi_amp, NA)
    if (!(v %in% settings$colour_rel_vars)) unc[[v]][, which(un == "amp_rel_se")] <- NA
  }
  if (!is.null(unc)) for (v in setdiff(vars, vars[vapply(vars, is_colour_index, TRUE)])) {
    unc[[v]] <- mask_low_season(unc[[v]], rel, settings$min_rel_amp, rep(uncertainty_names(v), ny))
  }
  # plausibility rules (timing metrics without enough signal or data set NA) and the static pixels
  n_half <- half_season_counts(d, axis, jy_all = if (length(d$cols)) jy else NULL, ref_s$years, npix, ny)
  # no growing season: at sites with a dormant (unobserved) winter, a sparse pixel (typical NDVI peak
  # < 0.3) whose typical NDVI peak falls in the last third of the season window has an autumn artefact
  # (wet ground, low sun, shadow at the edge of bare ground), not a season: South Alps, NDVI peak
  # 0.12-0.19 in October, "green-up" in September; its timing is left out (all indices)
  no_season <- rep(FALSE, npix)
  if ("ndvi" %in% vars && identical(axis$rule, "gap")) {
    mn <- metrics[["ndvi"]]
    nmn <- metric_layer_names("ndvi", years, TRUE)
    if (ncol(mn) == length(nmn)) {
      pd <- mn[, match("typical_peak_doy", nmn)]
      ps <- ((pd - axis$start_doy) %% 365) + 1
      no_season <- !is.na(ps) & ps > axis$window[1] + 2 / 3 * diff(axis$window) &
        !is.na(mn[, match("typical_peak", nmn)]) & mn[, match("typical_peak", nmn)] < 0.3
    }
  }
  for (v in vars) {
    p <- if (!is.null(fit)) fit$par[[v]] else NULL
    tv <- if (!is.null(p)) cyclic_eval(p$typ, Dg, deriv = FALSE)$val else NULL
    amp_typ <- if (!is.null(tv)) apply(tv, 1, max) - apply(tv, 1, min) else rep(NA_real_, npix)
    rsd <- if (!is.null(p) && !is.null(p$rsd)) p$rsd else rep(NA_real_, npix)
    q <- qc_timing(metrics[[v]], if (!is.null(unc)) unc[[v]], v, years, amp_typ, rsd, n_half, settings,
                   no_season = no_season, start_doy = axis$start_doy)
    metrics[[v]] <- q$m
    if (!is.null(unc)) unc[[v]] <- q$u
  }
  if (any(d$static)) {
    st <- static_metrics(d, ss, axis, sg, vars, years, if (length(d$cols)) jy else NULL)
    for (v in vars) {
      metrics[[v]][d$static, ] <- st$metrics[[v]]
      coef[[v]][d$static, ] <- NA
      if (!is.null(unc)) unc[[v]][d$static, ] <- st$unc[[v]]
    }
    support[d$static, ] <- st$support
    drops[d$static, ] <- NA
  }
  list(metrics = metrics, coef = coef, support = support, drops = drops, uncertainty = unc, read_s = t_read)
}

# Internal: kept observations in the season window per pixel-year before and after the season-year's
# NDVI peak (ref_years: season day of the peak per pixel, per year): list(spring, autumn), pixel x year
half_season_counts <- function(d, axis, jy_all, ref_years, npix, ny) {
  sp <- au <- matrix(0, npix, ny)
  if (is.null(jy_all)) return(list(spring = sp, autumn = au))
  s_obs <- axis$s[d$cols]
  for (y in seq_len(ny)) {
    j <- jy_all[[y]]
    j <- j[s_obs[j] >= axis$window[1] & s_obs[j] <= axis$window[2]]
    if (!length(j)) next
    kept <- d$w[, j, drop = FALSE] > 0
    before <- outer(ref_years[[y]], s_obs[j], ">=")
    sp[, y] <- rowSums(kept & before)
    au[, y] <- rowSums(kept & !before)
  }
  list(spring = sp, autumn = au)
}

# Internal: plausibility rules for the timing metrics of one variable (metrics m, uncertainties u, in the
# layer order of metrics_<v>.tif and uncertainty_<v>.tif). Timing metrics (days and shifts) are set NA
# (1) everywhere where the typical seasonal amplitude is below settings$min_snr x the pixel's robust
# residual scale (no season to time); (2) per season-year where their standard error exceeds
# settings$max_se days (with posterior draws); (3) per season-year where the half of the season they
# describe has fewer than settings$min_obs kept observations (green-up and spring shift: before the
# NDVI peak; end of season and autumn shift: after it; colour timing: after it; others: in all); also
# everywhere for the pixels marked `no_season`. Level metrics (mean, peak, amplitudes) are kept.
qc_timing <- function(m, u, v, years, amp_typ, rsd, n_half, settings, no_season = NULL, start_doy = NULL) {
  min_snr <- if (is.null(settings$min_snr)) 3 else settings$min_snr
  max_se <- if (is.null(settings$max_se)) 10 else settings$max_se
  min_obs <- if (is.null(settings$min_obs)) 0 else settings$min_obs
  nm <- metric_layer_names(v, years, TRUE)
  if (ncol(m) != length(nm)) return(list(m = m, u = u))
  colour <- is_colour_index(v)
  is_time <- grepl("_doy$|_shift$|_days$", nm)
  weak <- is.finite(amp_typ) & is.finite(rsd) & amp_typ < min_snr * rsd
  if (!is.null(no_season)) weak <- weak | no_season
  if (any(weak)) m[weak, is_time] <- NA
  un <- if (!is.null(u)) uncertainty_names(v)
  for (y in seq_along(years)) {
    pre <- paste0(years[y], "_")
    yc <- startsWith(nm, pre) & is_time
    if (!any(yc)) next
    nsp <- n_half$spring[, y]
    nau <- n_half$autumn[, y]
    for (i in which(yc)) {
      b <- sub(pre, "", nm[i], fixed = TRUE)
      need <- if (colour) nau else if (b %in% c("up_doy", "spring_shift")) nsp else
        if (b %in% c("down_doy", "autumn_shift")) nau else nsp + nau
      bad <- need < min_obs
      if (!is.null(u) && max_se > 0) {
        se_col <- which(paste0(pre, un) == paste0(nm[i], "_se"))
        if (length(se_col)) bad <- bad | (!is.na(u[, se_col]) & u[, se_col] > max_se)
      }
      m[bad, i] <- NA
    }
  }
  if (!is.null(u)) {
    # an uncertainty without its metric is dropped too
    unm <- as.vector(t(outer(years, un, paste, sep = "_")))
    for (i in seq_along(unm)) {
      j <- match(sub("_se$", "", unm[i]), nm)
      if (!is.na(j) && grepl("_se$", unm[i])) u[is.na(m[, j]), i] <- NA
    }
  }
  # (4) timing that does not repeat between years: no single season to time (see fit_pixels(max_timing_sd))
  max_sd <- if (is.null(settings$max_timing_sd)) 30 else settings$max_timing_sd
  if (!colour && max_sd > 0 && length(years) >= 5 && !is.null(start_doy)) {
    groups <- list(up_doy = c("up_doy", "spring_shift"), down_doy = c("down_doy", "autumn_shift"), peak_doy = "peak_doy",
                   s1_up_doy = "s1_up_doy", s1_down_doy = "s1_down_doy", s1_peak_doy = "s1_peak_doy",
                   s2_up_doy = "s2_up_doy", s2_down_doy = "s2_down_doy", s2_peak_doy = "s2_peak_doy")
    for (b in names(groups)) {
      cols <- match(paste0(years, "_", b), nm)
      if (anyNA(cols)) next
      x <- (m[, cols, drop = FALSE] - start_doy) %% 365          # days of the season: no jump at new year
      rsd <- row_robust_sd(x, 5)
      bad <- !is.na(rsd) & rsd > max_sd
      if (!any(bad)) next
      for (g in groups[[b]]) {
        gc <- which(nm %in% c(paste0(years, "_", g), paste0("typical_", g)))
        m[bad, gc] <- NA
      }
    }
  }
  if (!is.null(u)) {
    unm <- as.vector(t(outer(years, un, paste, sep = "_")))
    for (i in seq_along(unm)) {
      j <- match(sub("_se$", "", unm[i]), nm)
      if (!is.na(j) && grepl("_se$", unm[i])) u[is.na(m[, j]), i] <- NA
    }
  }
  list(m = m, u = u)
}

# Internal: robust SD (1.4826 x MAD) of each row's finite values; NA with fewer than `min_n`
row_robust_sd <- function(x, min_n = 5) {
  vapply(seq_len(nrow(x)), function(i) {
    v <- x[i, ]
    v <- v[is.finite(v)]
    if (length(v) < min_n) NA_real_ else 1.4826 * stats::median(abs(v - stats::median(v)))
  }, numeric(1))
}

# Internal: metrics of the static pixels of a block (class 1, bare ground): per variable the typical
# (stage-1) curve's mean and peak in the season window, and per season-year these plus the year's median
# departure of the kept observations in the window (no departure without observations); standard errors
# 1.25 x 1.4826 MAD / sqrt(n). Other metrics NA (colour indices all NA).
static_metrics <- function(d, ss, axis, sg, vars, years, jy_all, timing = TRUE) {
  st <- d$static
  ns <- sum(st)
  ny <- length(years)
  doy_g <- season_doy(sg, axis$start_doy)
  so <- d$static_obs
  s_obs <- if (length(d$cols)) axis$s[d$cols] else numeric(0)
  support <- matrix(0, ns, ny)
  jw <- lapply(seq_len(ny), function(y) {
    if (is.null(jy_all)) return(integer(0))
    j <- jy_all[[y]]
    j[s_obs[j] >= axis$window[1] & s_obs[j] <= axis$window[2]]
  })
  if (!is.null(so)) for (y in seq_len(ny)) if (length(jw[[y]])) support[, y] <- rowSums(so$w[, jw[[y]], drop = FALSE] > 0)
  metrics <- unc <- list()
  for (v in vars) {
    nm <- metric_layer_names(v, years, timing)
    m <- matrix(NA_real_, ns, length(nm))
    un <- as.vector(t(outer(years, uncertainty_names(v), paste, sep = "_")))
    u <- matrix(NA_real_, ns, length(un))
    if (!(timing && is_colour_index(v))) {
      cf <- d$bv[st, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      tv <- predict_baseline(cf, doy_g)
      t_mean <- rowMeans(tv)
      t_peak <- apply(tv, 1, max)
      m[, match("typical_mean", nm)] <- t_mean
      m[, match("typical_peak", nm)] <- t_peak
      sc <- d$bv[st, paste0(v, "_scale")]
      for (y in seq_len(ny)) {
        off <- rep(0, ns)
        se <- rep(NA_real_, ns)
        if (!is.null(so) && length(jw[[y]])) {
          zz <- so$z[[v]][, jw[[y]], drop = FALSE] * sc
          ww <- so$w[, jw[[y]], drop = FALSE] > 0
          for (i in which(rowSums(ww) > 0)) {
            x <- zz[i, ww[i, ]]
            off[i] <- stats::median(x)
            if (length(x) >= 3) se[i] <- 1.25 * 1.4826 * stats::median(abs(x - off[i])) / sqrt(length(x))
          }
        }
        m[, match(paste0(years[y], "_mean"), nm)] <- t_mean + off
        m[, match(paste0(years[y], "_peak"), nm)] <- t_peak + off
        iu <- match(paste0(years[y], c("_mean_se", "_peak_se")), un)
        for (j in iu[!is.na(iu)]) u[, j] <- se
      }
    }
    metrics[[v]] <- m
    unc[[v]] <- u
  }
  list(metrics = metrics, unc = unc, support = support)
}

# Internal: per season-year layer names of the uncertainty output of a variable (with timing)
uncertainty_names <- function(v) {
  mets <- if (is_colour_index(v)) {
    colour_metric_names()
  } else {
    c("mean", "peak", "peak_doy", "up_doy", "down_doy")
  }
  c(paste0(mets, "_se"), "spring_shift_se", "autumn_shift_se", "spring_share", "autumn_share", "level_share")
}

# Internal: uncertainty of the season-year metrics of one variable in a block. For every season-year,
# draws of the pixel's own parameters (own shifts and own level curve) from their posterior given the
# typical curve, the sensitivities and the cluster priors (U(y), see posterior_year()) give draws of the
# year curve and its metrics; their standard deviation is the metric's standard error. Days of year are
# taken on the season-day scale (no jump at the turn of the year). Also the shifts' standard errors and
# the data shares: 1 - posterior variance / prior variance of the own spring shift, own autumn shift and
# the season mean of the own level curve (0: the year rests on the cluster prior, 1: on the pixel's own
# data). Returns `out` (pixel x (season-year x uncertainty_names(v))) and, for NDVI, `ref` (the season
# day of every year curve's peak, the colour indices' mid-summer).
metric_uncertainty <- function(v, p, U, d, priors, settings, sg, Xg, Dg, hs_g, pen, shift_grid, ref = NULL) {
  axis <- priors$axis
  years <- axis$years
  ny <- length(years)
  npix <- d$npix
  k <- ncol(Xg)
  nd <- settings$n_draws
  gpx <- general_pixels(priors, d$cl)
  nu <- ifelse(gpx, 1e4, 1 / settings$own_sd^2)
  sc <- d$bv[, paste0(v, "_scale")]
  colour <- is_colour_index(v)
  amp <- v %in% priors$amplitude
  fl <- if (amp) curve_floor(p$typ) else NULL
  nm <- uncertainty_names(v)
  nmet <- length(nm) - 5
  out <- matrix(NA_real_, npix, ny * length(nm))
  ref_out <- if (v == "ndvi") vector("list", ny) else NULL
  met <- function(cv, r) {
    if (colour) colour_metrics(cv, sg, axis$start_doy, r, min_amp = settings$colour_min * sc)
    else curve_metrics(cv, sg, axis$start_doy)
  }
  doy_col <- grepl("doy", nm[seq_len(nmet)])
  # the typical curve tabulated on every day of the year once, then interpolated at the shifted days of
  # every draw (much cheaper than evaluating the spline basis at npix x days positions per draw)
  tab <- curve_table(p$typ)
  a <- colMeans(Xg)
  prior_level <- drop(crossprod(a, solve(pen, a)))
  for (y in seq_len(ny)) {
    u <- U(y)
    if (is.null(u) || is.null(p$g[[y]])) next
    Tg <- p$tau * shift_grid(v, y)
    Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
    curve <- function(g, dsp, dau) {
      sh <- Tg + dsp * hs_g + dau * (1 - hs_g)
      sv <- table_eval(tab, Dg - sh)
      sv + p$b * Ag * level_factor(amp, sv, p$typ, gpx, fl) + sc * (g %*% t(Xg))
    }
    r_y <- if (colour && !is.null(ref)) ref[[y]] else rep(NA_real_, npix)
    if (v == "ndvi") ref_out[[y]] <- curve_peak_s(curve(p$g[[y]], p$dsp[, y], p$dau[, y]), sg)
    sig <- sqrt(u$s2)
    det <- u$s11 * u$s22 - u$s12^2
    det[!(det > 0)] <- NA
    # relative variances (in units of sigma^2; the prior's relative variance of a shift is 1 / nu)
    var_sp <- u$s22 / det
    var_au <- u$s11 / det
    # season mean of the own level curve: a'g, Var / sigma^2 = a'B^-1 a + (V'a)' S^-1 (V'a)
    Ba <- chol_band_solve(u$L, matrix(a, npix, k, byrow = TRUE))
    va1 <- drop(u$V1 %*% a)
    va2 <- drop(u$V2 %*% a)
    var_lev <- drop(Ba %*% a) + (va1^2 * u$s22 - 2 * va1 * va2 * u$s12 + va2^2 * u$s11) / det
    R11 <- sqrt(pmax(u$s11, 1e-12))
    R12 <- u$s12 / R11
    R22 <- sqrt(pmax(u$s22 - R12^2, 1e-12))
    draws <- array(NA_real_, c(npix, nmet, nd))
    for (r in seq_len(nd)) {
      x2b <- stats::rnorm(npix) / R22
      x2a <- (stats::rnorm(npix) - R12 * x2b) / R11
      x1 <- (chol_band_back(u$L, matrix(stats::rnorm(npix * k), npix, k)) - u$V1 * x2a - u$V2 * x2b) * sig
      x2a <- x2a * sig
      x2b <- x2b * sig
      m <- met(curve(p$g[[y]] + x1, p$dsp[, y] + x2a, p$dau[, y] + x2b), r_y)
      # days of year on the season-day scale
      m[, doy_col] <- (m[, doy_col] - axis$start_doy) %% 365
      draws[, , r] <- m
    }
    off <- (y - 1) * length(nm)
    out[, off + seq_len(nmet)] <- sd_draws(draws)
    out[, off + nmet + 1:5] <- cbind(sig * sqrt(var_sp), sig * sqrt(var_au), pmin(pmax(1 - var_sp * nu, 0), 1),
                                     pmin(pmax(1 - var_au * nu, 0), 1),
                                     pmin(pmax(1 - var_lev / prior_level, 0), 1))
  }
  list(out = out, ref = ref_out)
}

# Internal: which pixels (by cluster, 0 = unclustered) are in clusters fitted in the general mode
general_pixels <- function(priors, cl, weak = NULL) {
  g <- priors$general
  out <- if (is.null(g) || !any(g)) rep(FALSE, length(cl)) else c(FALSE, g)[cl + 1]
  # weakly seasonal pixels (fit_trends(weak_mode = TRUE)) are fitted like general-mode ones
  if (!is.null(weak) && length(weak) == length(out)) out <- out | weak
  out
}

# Internal: lambda of the typical curves per pixel (general-mode pixels: typ$lambda_general)
typical_lambda <- function(typ, gpx) {
  lg <- if (is.null(typ$lambda_general)) typ$lambda else typ$lambda_general
  ifelse(gpx, lg, typ$lambda)
}

# Internal: the factor multiplying a level anomaly: the curve above its winter level for amplitude
# variables (natural mode), 1 otherwise and for general-mode pixels
level_factor <- function(amp, sv, typ, gpx, fl = NULL) {
  if (!amp) return(1)
  if (is.null(fl)) fl <- curve_floor(typ)
  u <- sv - fl
  if (any(gpx)) u[gpx, ] <- 1
  u
}

# Internal: the general-mode data weight of a variable: a single number, or a named vector (unnamed
# element = default; 1 if none)
general_weight_of <- function(gw, v) {
  if (is.null(gw) || !length(gw)) return(1)
  if (is.null(names(gw))) return(gw[[1]])
  if (v %in% names(gw)) return(gw[[v]])
  dflt <- gw[names(gw) == ""]
  if (length(dflt)) dflt[[1]] else 1
}

# Internal: the own curve of every pixel at its observations: the continuous one (p$gc, basis Xc) where it
# was fitted, else the season-year curves
own_curve <- function(p, Xc, Xy, jy, npix, nc) {
  if (!is.null(p$gc) && !is.null(Xc)) return(p$gc %*% t(Xc))
  own <- matrix(0, npix, nc)
  for (y in seq_along(jy)) {
    j <- jy[[y]]
    if (length(j) && !is.null(p$g[[y]])) own[, j] <- p$g[[y]] %*% t(Xy[[y]])
  }
  own
}

# Internal: B-spline basis over the whole series (dates t, numeric days) with the knot spacing of the
# season-year basis with k functions (367 / (k - 3) days), from range[1] - 3 spacings to range[2] + 3
series_basis <- function(t, range, k = 48) {
  h <- 367 / (k - 3)
  n <- ceiling((range[2] - range[1]) / h)
  knots <- range[1] + h * seq(-3, n + 3)
  splines::splineDesign(knots, t, ord = 4, outer.ok = TRUE)
}

# Internal: dates (numeric days) of the days s of season-year y
season_dates <- function(axis, y, s) {
  as.numeric(as.Date(sprintf("%d-01-01", y))) + axis$start_doy - 2 + s
}

# Internal: the date range covered by the season-years of an axis (for series_basis())
series_range <- function(axis) {
  c(season_dates(axis, min(axis$years), 1), season_dates(axis, max(axis$years), 366))
}

# Internal: one Gauss-Newton step of the pixel model with long-term trend terms (see fit_trends()). The
# per-pixel parameters theta = (tau, b, trend coefficients) are solved directly from the profiled system:
# for every season-year the own level curve g and the own spring / autumn shifts are eliminated (bordered
# banded system, as in pm_fit_timing()), so that the year anomalies shrink towards the pixel's trend
# line. K: list of the theta columns (pixel x obs, standardised units), zw: working response, prec / mean0:
# prior precisions and means of theta (pixel x m). Returns the parameters and the inverse of the
# penalised theta system (pixel x m x m; the posterior covariance is sigma^2 times it).
trend_gn_step <- function(K, zw, W, q, hs, jy, Xy, L, nu, prec, mean0) {
  npix <- nrow(zw)
  m <- length(K)
  ny <- length(jy)
  A <- array(0, c(npix, m, m))
  r <- matrix(0, npix, m)
  gfun <- function(e, a1, a2, b1, b2) (e$s22 * a1 * b1 - e$s12 * (a1 * b2 + a2 * b1) + e$s11 * a2 * b2) / e$det
  keep <- vector("list", ny)
  for (y in seq_len(ny)) {
    j <- jy[[y]]
    if (!length(j)) next
    Wj <- W[, j, drop = FALSE]
    zj <- zw[, j, drop = FALSE]
    Q1 <- q[, j, drop = FALSE] * hs[, j, drop = FALSE]
    Q2 <- q[, j, drop = FALSE] - Q1
    WQ1 <- Wj * Q1
    WQ2 <- Wj * Q2
    C1 <- WQ1 %*% Xy[[y]]
    C2 <- WQ2 %*% Xy[[y]]
    Kj <- lapply(K, function(M) M[, j, drop = FALSE])
    XWK <- lapply(Kj, function(M) (Wj * M) %*% Xy[[y]])
    sol <- chol_band_solve(L[[y]], c(list((Wj * zj) %*% Xy[[y]], C1, C2), XWK))
    u0 <- sol[[1]]
    V1 <- sol[[2]]
    V2 <- sol[[3]]
    uK <- sol[-(1:3)]
    e <- list(s11 = rs_(WQ1 * Q1) + nu - rs_(C1 * V1), s12 = rs_(WQ1 * Q2) - rs_(C1 * V2),
              s22 = rs_(WQ2 * Q2) + nu - rs_(C2 * V2))
    e$det <- e$s11 * e$s22 - e$s12^2
    t1 <- rs_(WQ1 * zj) - rs_(C1 * u0)
    t2 <- rs_(WQ2 * zj) - rs_(C2 * u0)
    t1K <- sapply(seq_len(m), function(k) rs_(WQ1 * Kj[[k]]) - rs_(C1 * uK[[k]]))
    t2K <- sapply(seq_len(m), function(k) rs_(WQ2 * Kj[[k]]) - rs_(C2 * uK[[k]]))
    if (!is.matrix(t1K)) {
      t1K <- matrix(t1K, npix)
      t2K <- matrix(t2K, npix)
    }
    WK <- lapply(Kj, function(M) Wj * M)
    for (k in seq_len(m)) {
      r[, k] <- r[, k] + rs_(WK[[k]] * zj) - rs_(XWK[[k]] * u0) - gfun(e, t1K[, k], t2K[, k], t1, t2)
      for (l in k:m) {
        a <- rs_(WK[[k]] * Kj[[l]]) - rs_(XWK[[k]] * uK[[l]]) -
          gfun(e, t1K[, k], t2K[, k], t1K[, l], t2K[, l])
        A[, k, l] <- A[, k, l] + a
        if (l != k) A[, l, k] <- A[, l, k] + a
      }
    }
    keep[[y]] <- list(u0 = u0, uK = uK, V1 = V1, V2 = V2, e = e, t1 = t1, t2 = t2, t1K = t1K, t2K = t2K)
  }
  theta <- matrix(NA_real_, npix, m)
  Ainv <- array(NA_real_, c(npix, m, m))
  for (i in seq_len(npix)) {
    Ai <- A[i, , ] + diag(prec[i, ], m)
    ch <- tryCatch(chol(Ai), error = function(err) NULL)
    if (is.null(ch)) {
      theta[i, ] <- mean0[i, ]
      next
    }
    Ii <- chol2inv(ch)
    theta[i, ] <- Ii %*% (r[i, ] + prec[i, ] * mean0[i, ])
    Ainv[i, , ] <- Ii
  }
  dsp <- dau <- matrix(0, npix, ny)
  g <- vector("list", ny)
  for (y in seq_len(ny)) {
    kp <- keep[[y]]
    if (is.null(kp)) next
    t1 <- kp$t1 - rs_(theta * kp$t1K)
    t2 <- kp$t2 - rs_(theta * kp$t2K)
    d1 <- (kp$e$s22 * t1 - kp$e$s12 * t2) / kp$e$det
    d2 <- (kp$e$s11 * t2 - kp$e$s12 * t1) / kp$e$det
    gy <- kp$u0 - kp$V1 * d1 - kp$V2 * d2
    for (k in seq_len(m)) gy <- gy - theta[, k] * kp$uK[[k]]
    dsp[, y] <- d1
    dau[, y] <- d2
    g[[y]] <- gy
  }
  list(theta = theta, Ainv = Ainv, dsp = dsp, dau = dau, g = g)
}

# Internal: the level part of the trend terms (index units, pixel x obs): (beta_amp x u + beta_lev) x tau,
# with u the seasonal part of the shifted typical curve (amplitude form) and tau in decades
trend_level <- function(beta, u, TT) {
  (beta[, "amp"] * u + beta[, "lev"]) * TT
}

# Internal: row sums without the argument checks of rowSums() (which cost more than the sums for the many
# small matrices of the trend fit)
rs_ <- function(x) .rowSums(x, nrow(x), ncol(x))

# Internal: row medians and minima of a numeric matrix without apply() (same values; NA rows fall back)
row_median <- function(x) {
  if (anyNA(x)) return(apply(x, 1, stats::median))
  n <- nrow(x)
  m <- ncol(x)
  if (m == 1) return(x[, 1])
  s <- matrix(x[order(row(x), x)], n, m, byrow = TRUE)
  if (m %% 2) s[, (m + 1) / 2] else (s[, m / 2] + s[, m / 2 + 1]) / 2
}
row_min <- function(x) {
  if (anyNA(x)) return(apply(x, 1, min))
  x[cbind(seq_len(nrow(x)), max.col(-x, "first"))]
}
