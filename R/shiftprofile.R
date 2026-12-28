# ==========================================================================
# Stage 3: the landscape's shifts from the objective itself
#
# cluster_priors() finds the shifts in linearised passes around the current values. Where the observations
# of a season-year fix a shift, the passes reach the same value from any start. Where they do not, the
# objective is broad or has two minima (a low NDVI in September can be an early autumn or a less green year),
# and the passes stay near where they began. At Kilpisjarvi (Landsat, 1984-2026) the landscape's autumn shift
# came out at -17 or +4 days in 2019 and at +10 or -12 days in 2011, depending on the pixels used or on the
# starting values, whereas every spring shift agreed within 0.6 days. So once the passes have settled, the
# objective is evaluated over a grid of shifts, with the level curve of the season-year solved at each
# value: its best value replaces the landscape's shift, and a shift that it does not fix well enough
# (shift_limit()) counts as undetermined.
# ==========================================================================

# Internal: tabulated curves (curve_table()) of pixels px at fractional days of year d (vectors)
table_at <- function(tab, px, d, period = 365.25) {
  n <- nrow(tab)
  d <- (d - 1) %% period
  i0 <- floor(d)
  li <- px + n * i0
  v <- tab[li]
  v + (tab[li + n] - v) * (d - i0)
}

# Internal: profile of the landscape's shifts, on a sample of about `pixels` pixels. For every season-year
# and phase (autumn first, then spring; the other phase's shift held) the pixels' typical curves are moved by
# each value of a grid, the season-year's level curve is fitted (robust, penalised as in prior_solve()), and
# the robust loss is summed over scenes, every scene counting about once however many pixels it has,
# because the pixels of a scene share its errors. The information of a scene is the inverse variance of the
# scenes' mean residuals (pooled over all season-years). With the weak prior N(centre, prior_sd) this gives a
# distribution over the grid. Returns season-year x phase matrices: `best` (its mode), `se` (its standard
# deviation), `modes` (its separate maxima within 2 log units of the highest), `n` (scenes), and `scene_sd`.
# D: cluster x season-year x 2 array of the current shifts (they align the typical curves).
shift_profile <- function(cube, v, ss, axis, D, typ, amp, k_level, lambda, mu, gen = NULL, uncertain_weight = 0.5,
                          screen_args = list(), exclude = NULL, width = 10, centre = NULL, pixels = 3000,
                          range = 45, by = 3, prior_sd = 20, robust_c = 4, min_n = 20, niter = 4) {
  yrs <- axis$years
  ny <- length(yrs)
  grid <- seq(-range, range, by = by)
  if (is.null(centre)) centre <- matrix(0, ny, 2)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  # rows spread over the landscape (at least 12), their columns thinned to the number of pixels asked for
  k <- min(nr, max(12, ceiling(pixels / nc)))
  rows <- unique(round(seq(1, nr, length.out = k + 2)[-c(1, k + 2)]))
  thin <- max(1, floor(length(rows) * nc / pixels))
  parts <- lapply(seq_along(rows), function(i) {
    d <- pm_block_data(cube, rows[i], 1, v, ss, uncertain_weight, screen_args)
    if (!length(d$cols)) return(NULL)
    cols <- d$cols
    if (length(exclude)) d$w[, cols %in% exclude] <- 0
    gpx <- if (is.null(gen) || !any(gen)) rep(FALSE, d$npix) else c(FALSE, gen)[d$cl + 1]
    px <- which(rowSums(d$w > 0) > 0 & !gpx & (seq_len(d$npix) + i) %% thin == 0)
    if (!length(px)) return(NULL)
    s <- axis$s[cols]
    doy <- cube$scenes$doy[cols]
    yi <- match(axis$season_year[cols], yrs)
    bv <- d$bv[px, , drop = FALSE]
    w <- d$w[px, , drop = FALSE]
    sc <- d$scale[px, v]
    hs <- spring_weight(pixel_peak(season_coef(bv, ss), axis), s, width)
    D0 <- cluster_shift(D, rep(d$cl[px] + 1, length(cols)), rep(yi, each = length(px)), hs, s, NULL)
    yv <- d$z[[v]][px, , drop = FALSE] * sc +
      bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE] %*% t(cyclic_basis(doy, ss$k))
    yv[w == 0] <- NA
    Ad <- matrix(doy, length(px), length(cols), byrow = TRUE) - D0
    cf <- refit_typical(stats::setNames(list(yv), v), w, stats::setNames(list(Ad), v), ss$k,
                        typical_lambda(typ, rep(FALSE, length(px))), typ$kappa, shape = typ$shape,
                        robust = typ$robust, free = rep(FALSE, length(px)))[[v]]
    w[, s < axis$window[1] | s > axis$window[2]] <- 0
    ok <- which(w > 0 & is.finite(yv))
    if (!length(ok)) return(NULL)
    j <- (ok - 1) %/% length(px) + 1
    list(tab = curve_table(cf), fl = curve_floor(cf), sc = sc,
         o = data.frame(px = (ok - 1) %% length(px) + 1, scene = cols[j], y = yv[ok], w = w[ok], hs = hs[ok],
                        doy = doy[j], yi = yi[j]))
  })
  parts <- parts[!vapply(parts, is.null, logical(1))]
  na <- matrix(NA_real_, ny, 2, dimnames = list(NULL, c("spring", "autumn")))
  out <- list(best = na, se = na, modes = na, n = na, scene_sd = NA_real_)
  if (!length(parts)) return(out)
  off <- cumsum(c(0, vapply(parts, function(p) nrow(p$tab), numeric(1))))
  tab <- do.call(rbind, lapply(parts, `[[`, "tab"))
  fl <- unlist(lapply(parts, `[[`, "fl"))
  sc <- unlist(lapply(parts, `[[`, "sc"))
  o <- do.call(rbind, lapply(seq_along(parts), function(i) {
    p <- parts[[i]]$o
    p$px <- p$px + off[i]
    p
  }))
  rm(parts)
  min_n <- min(min_n, max(5, 0.02 * length(sc)))         # smaller for sites of a few hundred pixels
  pen <- year_penalty(k_level, lambda, mu)
  rho <- function(r) robust_c^2 / 6 * (1 - (1 - pmin((r / robust_c)^2, 1))^3)
  loss <- array(NA_real_, c(ny, 2, length(grid)))
  resid <- list()
  land <- matrix(D[1, , 1:2], ny, 2)
  for (y in which(tabulate(o$yi, ny) > 0)) {
    a <- o[o$yi == y, ]
    n <- table(a$scene)
    keep <- as.integer(names(n)[n >= min_n])
    if (length(keep) < 3) next
    a <- a[a$scene %in% keep, ]
    f <- match(a$scene, keep)
    n <- as.numeric(n[match(keep, names(n))])
    # weights: 1 per scene, less for scenes that show only a small part of the landscape
    w0 <- a$w / rowsum(a$w, f)[f, 1] * (n / (n + 0.05 * length(sc)))[f]
    X <- year_basis(axis$s[keep], k_level)
    for (h in 2:1) {
      best <- NULL
      for (g in seq_along(grid)) {
        sh <- if (h == 1) grid[g] * a$hs + land[y, 2] * (1 - a$hs) else land[y, 1] * a$hs + grid[g] * (1 - a$hs)
        val <- table_at(tab, a$px, a$doy - sh)
        e <- (a$y - val) / sc[a$px]
        u <- if (amp) (val - fl[a$px]) / sc[a$px] else 1 / sc[a$px]
        W <- w0
        for (it in seq_len(niter)) {
          st <- rowsum(cbind(W * u * u, W * u * e), f)
          H0 <- crossprod(X * st[, 1], X)
          H <- H0 + sum(st[, 1]) / k_level * pen
          b <- solve(H, crossprod(X, st[, 2]))
          r <- e - u * drop(X %*% b)[f]
          W <- w0 * biweight(r, robust_c)
        }
        l <- sum(w0 * rho(r)) + 0.5 * sum(st[, 1]) / k_level * sum(b * (pen %*% b))
        loss[y, h, g] <- l
        if (is.null(best) || l < best$l) {
          best <- list(l = l, g = grid[g], m = rowsum(W * r, f)[, 1] / pmax(rowsum(W, f)[, 1], 1e-9),
                       df = sum(diag(solve(H, H0))) + 1)
        }
      }
      out$n[y, h] <- length(keep)
      if (h == 2) land[y, 2] <- best$g
      if (length(keep) > best$df + 1) {
        resid[[length(resid) + 1]] <- best$m * sqrt(length(keep) / (length(keep) - best$df))
      }
    }
  }
  if (!length(resid)) return(out)
  out$scene_sd <- max(stats::mad(unlist(resid), center = 0), 0.2)
  for (h in 1:2) for (y in which(!is.na(loss[, h, 1]))) {
    lp <- -(loss[y, h, ] - min(loss[y, h, ])) / out$scene_sd^2 - (grid - centre[y, h])^2 / (2 * prior_sd^2)
    p <- exp(lp - max(lp))
    p <- p / sum(p)
    g <- which.max(lp)
    x <- grid[g]
    if (g > 1 && g < length(grid)) {
      den <- lp[g - 1] - 2 * lp[g] + lp[g + 1]
      if (den < 0) x <- x + by * (lp[g - 1] - lp[g + 1]) / (2 * den)
    }
    out$best[y, h] <- x
    out$se[y, h] <- sqrt(max(0, sum(p * grid^2) - sum(p * grid)^2) + by^2 / 12)
    up <- diff(c(-Inf, lp)) > 0
    down <- diff(c(lp, -Inf)) < 0
    out$modes[y, h] <- sum(up & down & lp > max(lp) - 2)
  }
  out
}

# Internal: a straight line through the yearly shifts y (days) of the determined season-years ok, its slope
# with the weak prior N(0, trend_sd) per decade. A least-squares line through a few recent years would be
# extended over the whole record: at Svalbard, where the springs of 2019 and 2022-2026 are known, it gave
# those of the 1980s a shift of -20 days, which the greenness levels of these years then had to make up for
# (synthetic sites on Svalbard's calendar: error of the season-mean NDVI trend 0.017 per decade without the
# prior, 0.011 with it).
# The variance of the years around the line is at least min_sd^2, since few years can lie close to a line by
# chance. Returns the line's value in every season-year (0 with fewer than 4 determined years).
timing_line <- function(y, ok, years, trend_sd, min_sd = 4) {
  if (sum(ok) < 4) return(rep(0, length(y)))
  x <- years / 10
  xb <- mean(x[ok])
  yb <- mean(y[ok])
  sxx <- sum((x[ok] - xb)^2)
  b <- sum((x[ok] - xb) * (y[ok] - yb)) / sxx
  s2 <- max(sum((y[ok] - yb - b * (x[ok] - xb))^2) / (sum(ok) - 2), min_sd^2)
  yb + b * trend_prior_share(sqrt(s2 / sxx), trend_sd) * (x - xb)
}

# Internal: the data's share of a timing trend known to `se` (days per decade) under the prior N(0, trend_sd)
trend_prior_share <- function(se, trend_sd) if (is.finite(trend_sd)) trend_sd^2 / (trend_sd^2 + se^2) else rep(1, length(se))

# Internal: the largest standard error per phase with which a landscape shift counts as determined:
# `max_se` days, or the real spread of the shifts between season-years where that is larger (at a site whose
# springs differ by +-9 days, a shift known to +-8 days still tells an early from a late spring). The
# spread is the robust variance of the shifts around their line minus their typical error variance, from
# the season-years known to within 2 x max_se.
shift_limit <- function(best, se, max_se, line_fit = NULL) {
  vapply(1:2, function(h) {
    ok <- is.finite(best[, h]) & is.finite(se[, h]) & se[, h] <= 2 * max_se
    if (sum(ok) < 8) return(max_se)
    r <- best[ok, h] - (if (is.null(line_fit)) mean(best[ok, h]) else line_fit(best[, h], ok)[ok])
    max(max_se, sqrt(max(0, stats::mad(r)^2 - stats::median(se[ok, h]^2))))
  }, numeric(1))
}

# Internal: the landscape's shifts set to the profile's values (`best`, season-year x phase) where `det`,
# elsewhere to the line through them (`line_fit`: function(y, ok); NULL: no shift), centred over the
# determined season-years; the clusters keep their distance to the landscape, or its value where it is not
# determined. Returns the shifts D and the line (season-year x phase).
apply_profile <- function(D, best, det, line_fit = NULL) {
  line <- matrix(0, dim(D)[2], 2)
  for (h in 1:2) {
    ok <- det[, h]
    if (!is.null(line_fit)) line[, h] <- line_fit(best[, h], ok)
    new <- ifelse(ok, best[, h], line[, h])
    if (any(ok)) {
      mc <- mean(new[ok])
      if (is.null(line_fit)) new[ok] <- new[ok] - mc else {
        new <- new - mc
        line[, h] <- line[, h] - mc
      }
    }
    add <- D[, , h] - rep(D[1, , h], each = dim(D)[1])
    add[, !ok] <- 0
    D[, , h] <- rep(new, each = dim(D)[1]) + add
  }
  list(D = D, line = line)
}
