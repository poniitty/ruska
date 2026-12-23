# Sensor offsets from near-simultaneous scene pairs (used by sensor_offsets(pairs = "auto"))
#
# Scenes of two sensor classes taken within a few days of each other see nearly the same surface (at high
# latitude adjacent WRS paths overlap; Landsat 7 and 8 also flew in tandem in 2013). The pixel differences
# of such a pair, after the change of each pixel's stage-1 baseline between the two dates, are a direct
# measure of the difference of the two sensors' offset functions at the pixel's level and season position:
#
#   d = f_A(level, u, ci) - f_B(level, u, ci) + h (db - db0_AB) + k (ci_A - ci_B),
#   f_s = a + b lv + c lv^2 + e1 u + e2 (u^2 - 1/3) [+ drift (t - 2021.5), late ETM+]
#         [+ cillum (ci_s - 0.6) + cdark max(0, 0.3 - ci_s), ci_s of the sensor's own scene],
#   f_reference = 0, ci = cos of the sun's incidence on the slope (mean of the two scenes; terrain.tif),
#
# with db the blue reflectance difference of the two scenes at the pixel and db0_AB the two sensors' blue
# difference in clean air (blue0 of sensor_priors(): ETM+ 0.006 and TM 0.010 above OLI). Pair pixels are
# screened, but thin haze that one scene has and the other not still lowers its NDVI by about 2 per unit of
# blue excess (808 areas, the same slope in the L8-L9 placebo); the offsets are those of clean air (h with
# the global prior).
# with lv = level - 0.5 (clamped to 0..0.9 as in sensor_correction()) and u the season position. All
# pairs are fitted jointly (TM-ETM pairs tie TM to OLI through ETM), each pair with equal total weight,
# robust (biweight), with standard errors clustered by pair (pairs, not pixels, are the units: scene-wide
# atmosphere and phenology of the day are shared by a pair's pixels), and combined with the priors.
#
# Why: the window estimator of step 1 (sensors compared within the same pixel, season-year and 20 days)
# over-corrected at Kilpisjarvi: its quadratic season shape put large offsets at both ends of the season,
# while pairs showed early-season differences as in mid-season (ETM-OLI -0.028 early and mid, -0.047 late;
# the model predicted -0.041 / -0.032 / -0.054), and its offsets were larger than those of year-fixed-effect
# comparisons of cluster medians and of the pairs (ETM -0.046 vs -0.027 / -0.030). Window comparisons span
# up to 20 days of rapid change at melt-out and senescence; pairs span 1-3 days.

# Internal: pixel table of scene pairs of different sensor classes within max_days in the season window:
# pair, sensors (older first), level (stage-1 NDVI baseline, mean of the two dates), season position of the
# pair (u), and per index the difference after the baseline change. At most max_pixels pixels per pair.
sensor_pair_data <- function(cube, vars = "ndvi", max_days = 3, min_pixels = NULL, max_pixels = 3000, max_pairs = 60,
                             seed = 1, max_pairs_evening = 300) {
  cube <- open_cube(cube)
  # at least 300 pixels kept in both scenes (fewer on small sites: 30 % of the pixels)
  if (is.null(min_pixels)) min_pixels <- min(300, ceiling(0.3 * cube$meta$nrow * cube$meta$ncol))
  ss <- read_screening(cube)
  vars <- intersect(vars, ss$fit_vars)
  sc <- cube$scenes
  sens <- sensor_class(sc)
  ax <- season_axis(cube)
  inwin <- ax$s >= ax$window[1] & ax$s <= ax$window[2]
  dt <- as.numeric(as.Date(sc$date))
  idx <- which(inwin & sc$valid_fraction > 0)
  rank <- c(TM0 = 0, TM = 1, ETM = 2, ETMd = 3, OLIe = 3.5, OLI = 4)
  pr <- list()
  for (a in idx) for (b in idx) {
    if (b <= a || sens[a] == sens[b] || abs(dt[a] - dt[b]) > max_days) next
    pr[[length(pr) + 1]] <- if (rank[sens[a]] <= rank[sens[b]]) c(a, b) else c(b, a)
  }
  if (!length(pr)) return(NULL)
  pr <- do.call(rbind, pr)
  # at most max_pairs per sensor combination, spread evenly over time (multi-path sites have hundreds;
  # each pair reads its bands from disk)
  combo <- paste(sens[pr[, 1]], sens[pr[, 2]])
  # (evening - midday Landsat 8 / 9 pairs: many more, as their offset is a plain mean over pairs,
  # evening_offsets())
  keep_pr <- unlist(lapply(split(seq_len(nrow(pr)), combo), function(ix) {
    mp <- if (grepl("OLIe", combo[ix[1]])) max_pairs_evening else max_pairs
    if (length(ix) <= mp) return(ix)
    ix <- ix[order(dt[pr[ix, 1]])]
    ix[unique(round(seq(1, length(ix), length.out = mp)))]
  }))
  pr <- pr[sort(keep_pr), , drop = FALSE]
  bands <- union(index_bands(vars), c("B08", "B02"))
  bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")))
  coef_of <- function(v) bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
  # the cached screening codes (reading the whole cube's screening for every pair took > 30 min at Toolik)
  sa_def <- list(local = TRUE, radius = 300, max_share = 0.5, min_eval = 30, local_blue = 1, scene_share = 0.8,
                 scene_blue = 2)
  if (is.null(screen_cache_valid(cube, sa_def))) cache_screen(cube)
  cf <- file.path(cube$dir, "codes.tif")
  wm <- read_water_mask(cube, 1, cube$meta$nrow)
  u_sc <- season_position(ax$s, ax$window)
  has_terrain <- file.exists(file.path(cube$dir, "terrain.tif"))
  set.seed(seed)
  out <- list()
  for (k in seq_len(nrow(pr))) {
    cols <- pr[k, ]
    code <- if (file.exists(cf)) terra::values(terra::rast(cf, lyrs = cols), mat = TRUE) else
      read_screen(cube, 1, cube$meta$nrow)[, cols]
    ok <- code[, 1] %in% 1:2 & code[, 2] %in% 1:2
    if (!is.null(wm)) ok <- ok & !wm
    if (sum(ok) < min_pixels) next
    cells <- which(ok)
    if (length(cells) > max_pixels) cells <- sort(sample(cells, max_pixels))
    refl <- lapply(stats::setNames(bands, bands), function(b) {
      m <- terra::values(terra::rast(file.path(cube$dir, paste0(b, ".tif")), lyrs = cols), mat = TRUE)[cells, , drop = FALSE]
      pmax(sweep(m, 2, sc$offset[cols], "-"), 1) / 10000
    })
    ix <- calc_indices(refl, vars)
    lev <- predict_baseline(coef_of("ndvi")[cells, , drop = FALSE], sc$doy[cols])
    il <- if (has_terrain) illum_covariates(cube, 1, cube$meta$nrow, cols) else NULL
    df <- data.frame(pair = k, sensor_a = sens[cols[1]], sensor_b = sens[cols[2]], date_a = sc$date[cols[1]],
                     t = mean(scene_time(sc$date[cols])) - 2021.5,
                     days = abs(dt[cols[1]] - dt[cols[2]]), cell = cells, level = rowMeans(lev),
                     u = mean(u_sc[cols]), db = refl$B02[, 1] - refl$B02[, 2],
                     nir_a = refl$B08[, 1], nir_b = refl$B08[, 2],
                     dsun = sc$sun_elevation[cols[1]] - sc$sun_elevation[cols[2]],
                     sun_a = sc$sun_elevation[cols[1]], sun_b = sc$sun_elevation[cols[2]])
    if (!is.null(il$ci)) {
      df$ci <- (il$ci[cells, 1] + il$ci[cells, 2]) / 2
      df$dci <- il$ci[cells, 1] - il$ci[cells, 2]
      df$ci0_a <- il$ci0[cells, 1]; df$ci0_b <- il$ci0[cells, 2]
    }
    n0 <- baseline_nir(bv[cells, , drop = FALSE], sc$doy[cols], ss$k)
    if (!is.null(n0)) { df$nir0_a <- n0[, 1]; df$nir0_b <- n0[, 2] }
    good <- is.finite(df$level) & is.finite(df$db)
    for (v in vars) {
      base <- predict_baseline(coef_of(v)[cells, , drop = FALSE], sc$doy[cols])
      df[[v]] <- (ix[[v]][, 1] - ix[[v]][, 2]) - (base[, 1] - base[, 2])
      good <- good & is.finite(df[[v]]) & abs(df[[v]]) < 0.3
    }
    if (sum(good) >= min_pixels) out[[length(out) + 1]] <- df[good, , drop = FALSE]
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Internal: offsets from the pair table (see the head of this file). so: the window estimate (sensor
# offsets of the sensors that pairs do not tie to the reference are taken from it). Returns the coef rows
# to replace (offset, slope, curv, shape1, shape2 and their sds, n_pairs) per index and sensor.
pair_offsets <- function(pd, so, vars, reference = "OLI", priors = sensor_priors(), shape_z = 3, min_pairs = 8,
                         haze_abs = 0.05, pair_sd_factor = 1.9, local_terms = sensor_local_terms()) {
  basis <- function(lev, u) {
    lv <- pmin(pmax(lev, 0), 0.9) - 0.5
    cbind(offset = 1, slope = lv, curv = lv^2, shape1 = u, shape2 = u^2 - 1 / 3)
  }
  terms <- c("offset", "slope", "curv", "shape1", "shape2")
  edges <- unique(pd[, c("pair", "sensor_a", "sensor_b")])
  ecount <- table(paste(edges$sensor_a, edges$sensor_b))
  # sensors tied to the reference through edges with enough pairs
  tied <- reference
  repeat {
    add <- character(0)
    for (e in names(ecount)[ecount >= min_pairs]) {
      ab <- strsplit(e, " ")[[1]]
      if (ab[1] %in% tied && !(ab[2] %in% tied)) add <- c(add, ab[2])
      if (ab[2] %in% tied && !(ab[1] %in% tied)) add <- c(add, ab[1])
    }
    if (!length(add)) break
    tied <- union(tied, add)
  }
  est <- setdiff(tied, reference)
  if (!length(est)) return(NULL)
  pr <- function(v, s, term) {
    p <- priors[priors$var == v & priors$sensor == s, , drop = FALSE]
    if (!nrow(p)) p <- priors[priors$var == "default" & priors$sensor == "default", , drop = FALSE]
    m <- p[[term]]
    s_ <- p[[paste0(term, "_sd")]]
    if (term %in% c("drift", "cillum", "cdark") && is.null(m)) return(c(0, 0))
    c(if (is.null(m)) 0 else m[1], if (is.null(s_)) (if (term == "curv") 0.3 else 0.05) else s_[1])
  }
  # pairs used: both sensors tied, or one tied and the other's offset function known from the window fit
  use <- (pd$sensor_a %in% tied | pd$sensor_a %in% so$coef$sensor) & (pd$sensor_b %in% tied | pd$sensor_b %in% so$coef$sensor)
  use <- use & (pd$sensor_a %in% tied | pd$sensor_b %in% tied)
  pd <- pd[use, , drop = FALSE]
  # haze: the blue difference of the two scenes beyond the sensors' clean-air blue difference (ETM+ is bluer
  # than OLI by 0.006 even when both scenes have low aerosol, TM by 0.010); the offsets are evaluated in clean
  # air (haze 0). Pixels with a blue excess beyond haze_abs are left out.
  has_haze <- !is.null(pd$db)
  if (has_haze) {
    b0 <- landsat_blue0
    if (!is.null(priors$blue0)) {
      pb <- priors[is.finite(priors$blue0), c("sensor", "blue0")]
      pb <- pb[!duplicated(pb$sensor), ]
      b0[pb$sensor] <- pb$blue0
    }
    b0f <- function(s) ifelse(s %in% names(b0), b0[s], 0)
    pd$dbx <- pd$db - (b0f(pd$sensor_a) - b0f(pd$sensor_b))
    pd <- pd[abs(pd$dbx) <= haze_abs, , drop = FALSE]
  }
  haze_prior <- function(v) {
    if (is.null(priors$haze)) return(c(0, 5))
    p <- priors[priors$var == v & is.finite(priors$haze), , drop = FALSE]
    if (!nrow(p)) return(c(0, 5))
    p <- p[if ("ETM" %in% p$sensor) which(p$sensor == "ETM")[1] else 1, ]
    c(p$haze, p$haze_sd)
  }
  Z <- basis(pd$level, pd$u)
  out <- list()
  for (v in vars) {
    if (is.null(pd[[v]])) next
    y <- pd[[v]]
    # known offset functions (window fit) of untied sensors are subtracted
    cc <- so$coef[so$coef$var == v, , drop = FALSE]
    known <- function(s) {
      r <- cc[cc$sensor == s, ][1, ]
      cv <- if (is.null(r$curv) || !is.finite(r$curv)) 0 else r$curv
      as.vector(Z %*% c(r$offset, r$slope, cv, r$shape1, r$shape2))
    }
    for (s in setdiff(unique(c(pd$sensor_a, pd$sensor_b)), tied)) {
      y <- y - ifelse(pd$sensor_a == s, known(s), 0) + ifelse(pd$sensor_b == s, known(s), 0)
    }
    keep_shape <- stats::setNames(rep(TRUE, length(est)), est)
    fit_once <- function(keep_shape) {
      cols <- list()
      for (s in est) {
        sgn <- (pd$sensor_a == s) - (pd$sensor_b == s)
        tt <- if (keep_shape[[s]]) terms else terms[1:3]
        m <- Z[, tt, drop = FALSE] * sgn
        colnames(m) <- paste(s, tt, sep = "_")
        cols[[s]] <- m
      }
      # drift (late ETM+): where the prior has one and the pairs span >= 2 years
      for (s in est) {
        if (pr(v, s, "drift")[2] <= 0 || is.null(pd$t)) next
        sgn <- (pd$sensor_a == s) - (pd$sensor_b == s)
        if (diff(range(pd$t[sgn != 0])) < 2) next
        m <- matrix(sgn * pd$t, ncol = 1, dimnames = list(NULL, paste(s, "drift", sep = "_")))
        cols[[paste0(s, "_d")]] <- m
      }
      # terrain: each sensor's offset changes with the sun's incidence on the slope in its own scene (cos i):
      # linear part and deep shade, max(0, 0.3 - cos i)
      # (only the terms the correction applies: so$terrain_terms "linear" cillum, "all" cillum + cdark, "none"
      # neither; older calls without the setting estimate both, as before)
      tt <- if (is.null(so$terrain_terms)) "all" else so$terrain_terms
      if (!is.null(pd$ci) && tt != "none") {
        ci_a <- pd$ci + pd$dci / 2; ci_b <- pd$ci - pd$dci / 2
        for (s in est) {
          ia <- as.numeric(pd$sensor_a == s); ib <- as.numeric(pd$sensor_b == s)
          cols[[paste0(s, "_ci")]] <- matrix(ia * (ci_a - 0.6) - ib * (ci_b - 0.6), ncol = 1,
                                             dimnames = list(NULL, paste(s, "cillum", sep = "_")))
          if (tt == "all")
            cols[[paste0(s, "_cd")]] <- matrix(ia * pmax(0, 0.3 - ci_a) - ib * pmax(0, 0.3 - ci_b), ncol = 1,
                                               dimnames = list(NULL, paste(s, "cdark", sep = "_")))
        }
      }
      X <- do.call(cbind, cols)
      if (has_haze) X <- cbind(X, haze = pd$dbx)
      if (!is.null(pd$dci)) X <- cbind(X, dci = pd$dci)
      # the deep-shade difference between the two scenes, shared by all sensors (illumination physics);
      # without it a sensor flying at another time of day takes part of the physics into its own cdark
      if (!is.null(pd$ci) && !is.null(pd$dci))
        X <- cbind(X, ddark = pmax(0, 0.3 - (pd$ci + pd$dci / 2)) - pmax(0, 0.3 - (pd$ci - pd$dci / 2)))
      npair <- table(pd$pair)
      w0 <- 1 / as.vector(npair[as.character(pd$pair)])
      w <- w0
      for (it in 1:4) {
        XtW <- t(X * w)
        A <- XtW %*% X
        beta <- solve(A + diag(1e-10, ncol(X)), XtW %*% y)
        e <- as.vector(y - X %*% beta)
        if (it == 4) break
        s_e <- 1.4826 * stats::median(abs(e))
        uu <- e / (4 * s_e)
        w <- w0 * ifelse(abs(uu) < 1, (1 - uu^2)^2, 0)
      }
      Ainv <- solve(A + diag(1e-10, ncol(X)))
      # pair-clustered sandwich
      sc_ <- rowsum(X * (w * e), pd$pair)
      V <- Ainv %*% crossprod(sc_) %*% Ainv
      ng <- nrow(sc_)
      V <- V * ng / max(ng - 1, 1)
      list(beta = as.vector(beta), V = V, names = colnames(X))
    }
    f1 <- fit_once(keep_shape)
    for (s in est) {
      j <- match(paste(s, c("shape1", "shape2"), sep = "_"), f1$names)
      z <- abs(f1$beta[j] / sqrt(diag(f1$V)[j]))
      keep_shape[[s]] <- any(z > shape_z, na.rm = TRUE) || pr(v, s, "shape2")[2] < 0.025   # global season prior
    }
    f <- if (all(keep_shape)) f1 else fit_once(keep_shape)
    # How far a site's own pairs may move each term (2026-12-15, split_terms.R on the 994 areas: the pairs of an
    # area split in halves; between-area variance of a term = covariance of the halves' estimates, noise per pair
    # from their difference; the Landsat 8 - 9 placebo gives tau ~0 for every term, i.e. the estimator is sound).
    # The pair-clustered sandwich alone made the local terms 2-4x too confident (the halves disagreed far more than
    # it allowed), so the local greenness slope and curvature at Kilpisjarvi moved 2.4 / 2.2 prior SDs from 18-42
    # pairs. Now: (1) every pair adds its own noise, s_k^2 / n_pairs per term k (centred on the site's mean
    # greenness and season position, transformed to the offset-at-0.5 parameters), on top of the sandwich; (2)
    # the priors of the greenness slope, curvature and season shape are the between-area SDs tau_k (prior mean the
    # global value). Predicting the other half's pairs, this beat the global model, offset-only updating and the
    # raw local fit in every index and sensor combination (NDVI ETM+ - OLI 0.0129 global, 0.0112 offset only,
    # 0.0109 raw, 0.0107 this) and matched the global model in the placebo. (3) Terms of physics shared by all
    # sensors (haze, the scenes' illumination differences) and the sensors' terrain terms stay at the global
    # values: the local pairs inform them hardly at all and they are not expected to vary with the site.
    tau_over <- list()
    for (s in est) {
      sel <- pd$sensor_a == s | pd$sensor_b == s
      np_s <- length(unique(pd$pair[sel]))
      lt <- if (is.null(local_terms)) NULL else local_terms[local_terms$var == v & local_terms$sensor == s, , drop = FALSE]
      jo <- match(paste(s, "offset", sep = "_"), f$names)
      if (!is.null(lt) && nrow(lt)) {
        lc <- stats::median(pmin(pmax(pd$level[sel], 0), 0.9)); uc <- mean(pd$u[sel]^2 - 1 / 3)
        dl <- 0.5 - lc
        # theta(0.5) = T theta(centred): offset, slope, curv, shape2
        Tm <- rbind(c(1, dl, dl^2, -uc), c(0, 1, 2 * dl, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
        S <- diag(c(lt$s_offset, lt$s_slope, lt$s_curv, lt$s_shape2)^2) / max(np_s, 1)
        Vadd <- Tm %*% S %*% t(Tm)
        idx <- match(paste(s, c("offset", "slope", "curv", "shape2"), sep = "_"), f$names)
        ok <- !is.na(idx)
        f$V[idx[ok], idx[ok]] <- f$V[idx[ok], idx[ok]] + Vadd[ok, ok, drop = FALSE]
        tau_over[[paste(s, "slope", sep = "_")]] <- sqrt(lt$tau_slope^2 + 4 * dl^2 * lt$tau_curv^2)
        tau_over[[paste(s, "curv", sep = "_")]] <- lt$tau_curv
        tau_over[[paste(s, "shape2", sep = "_")]] <- lt$tau_shape2
      } else {
        # no calibration for this index / sensor: the older offset-only penalty
        tau_s <- if (!is.null(priors$tau)) priors$tau[priors$var == v & priors$sensor == s] else numeric(0)
        tau_s <- if (length(tau_s) && is.finite(tau_s[1])) tau_s[1] else 0.0156
        f$V[jo, jo] <- f$V[jo, jo] + (pair_sd_factor * tau_s)^2 / max(np_s, 1)
      }
      # the deep-shade term: leaving each of the 781 areas out, its deep-shade term deviated from the others'
      # prior by robust z SD 1.0-1.8 but SD 3-6 (pair-clustered SEs too small in the tails)
      jd <- match(paste(s, "cdark", sep = "_"), f$names)
      if (!is.na(jd)) {
        sd_d <- pr(v, s, "cdark")[2]
        if (!is.finite(sd_d) || sd_d <= 0) sd_d <- 0.05
        f$V[jd, jd] <- f$V[jd, jd] + (pair_sd_factor * sd_d)^2 / max(np_s, 1)
      }
    }
    if (!is.null(local_terms) && !is.null(priors$haze) && any(is.finite(priors$haze))) {
      # (only with the global prior, which has these terms; with literature priors the pairs estimate them)
      fixed <- c("haze", "dci", "ddark", paste(est, "cillum", sep = "_"))
      jf <- stats::na.omit(match(fixed, f$names))
      if (length(jf)) diag(f$V)[jf] <- diag(f$V)[jf] + 100
    }
    # combine with the priors (full covariance of the data estimate, independent priors)
    dci_prior <- function(v) {
      p <- priors[priors$var == v & !is.null(priors$dci), , drop = FALSE]
      if (is.null(priors$dci) || !nrow(p) || !is.finite(p$dci[1])) return(c(0, 0.2))
      c(p$dci[1], p$dci_sd[1])
    }
    ddark_prior <- function(v) {
      if (is.null(priors$ddark)) return(c(0, 0.2))
      p <- priors[priors$var == v & is.finite(priors$ddark), , drop = FALSE]
      if (!nrow(p)) return(c(0, 0.2))
      c(p$ddark[1], p$ddark_sd[1])
    }
    prn <- function(nm) {
      if (nm == "haze") return(haze_prior(v))
      if (nm == "ddark") return(ddark_prior(v))
      if (nm == "dci") return(dci_prior(v))
      p <- strsplit(nm, "_")[[1]]
      out <- pr(v, p[1], p[2])
      if (p[2] == "cillum" && (!is.finite(out[2]) || out[2] <= 0)) out <- c(0, 0.05)
      if (p[2] == "cdark" && (!is.finite(out[2]) || out[2] <= 0)) out <- c(0, 0.1)
      out
    }
    pm <- vapply(f$names, function(nm) prn(nm)[1], numeric(1))
    ps <- vapply(f$names, function(nm) prn(nm)[2], numeric(1))
    for (nm in intersect(names(tau_over), f$names)) if (is.finite(tau_over[[nm]]) && tau_over[[nm]] > 0) ps[[nm]] <- tau_over[[nm]]
    Vi <- tryCatch(solve(f$V + diag(1e-12, length(f$beta))), error = function(e) NULL)
    if (is.null(Vi)) next
    P <- diag(1 / ps^2, length(ps))
    Post <- solve(Vi + P)
    mu <- as.vector(Post %*% (Vi %*% f$beta + P %*% pm))
    names(mu) <- f$names
    sdv <- sqrt(diag(Post))
    names(sdv) <- f$names
    for (s in est) {
      g <- function(tm, what) { nm <- paste(s, tm, sep = "_"); if (nm %in% names(what)) what[[nm]] else 0 }
      np <- length(unique(pd$pair[pd$sensor_a == s | pd$sensor_b == s]))
      # how far the pairs alone put the offset from the prior, in combined standard deviations
      po <- g("offset", stats::setNames(f$beta, f$names))
      po_se <- g("offset", stats::setNames(sqrt(diag(f$V)), f$names))
      pz <- (po - pr(v, s, "offset")[1]) / sqrt(po_se^2 + pr(v, s, "offset")[2]^2)
      out[[length(out) + 1]] <- data.frame(var = v, sensor = s,
        offset = g("offset", mu), slope = g("slope", mu), curv = g("curv", mu), shape1 = g("shape1", mu), shape2 = g("shape2", mu),
        offset_sd = g("offset", sdv), slope_sd = g("slope", sdv), curv_sd = g("curv", sdv), shape1_sd = g("shape1", sdv),
        shape2_sd = g("shape2", sdv),
        cillum = if (paste(s, "cillum", sep = "_") %in% names(mu)) g("cillum", mu) else pr(v, s, "cillum")[1],
        cillum_sd = if (paste(s, "cillum", sep = "_") %in% names(sdv)) g("cillum", sdv) else pr(v, s, "cillum")[2],
        cdark = if (paste(s, "cdark", sep = "_") %in% names(mu)) g("cdark", mu) else pr(v, s, "cdark")[1],
        cdark_sd = if (paste(s, "cdark", sep = "_") %in% names(sdv)) g("cdark", sdv) else pr(v, s, "cdark")[2],
        drift = if (paste(s, "drift", sep = "_") %in% names(mu)) g("drift", mu) else pr(v, s, "drift")[1],
        drift_sd = if (paste(s, "drift", sep = "_") %in% names(sdv)) g("drift", sdv) else pr(v, s, "drift")[2],
        pair_offset = po,
        pair_offset_se = po_se, prior_z = pz,
        haze = if ("haze" %in% names(mu)) mu[["haze"]] else NA_real_,
        haze_se = if ("haze" %in% names(sdv)) sdv[["haze"]] else NA_real_, n_pairs = np,
        shape_kept = keep_shape[[s]], row.names = NULL)
    }
  }
  if (length(out)) do.call(rbind, out) else NULL
}


#' Between-area spread and per-pair noise of the local sensor-correction terms
#'
#' Read from inst/extdata/sensor_local_terms.csv (split-half analysis of the 994-area pair set,
#' inst/scripts/pairs/split_terms.R): per index and sensor the between-area SD (`tau_*`) and the noise of one
#' pair (`s_*`) of the offset, greenness slope and curvature and season shape, centred on an area's mean
#' greenness. [pair_offsets()] uses them to decide how far a site's own pairs move each term.
#'
#' @return A data frame, or NULL if the file is missing.
#' @export
sensor_local_terms <- function() {
  f <- system.file("extdata", "sensor_local_terms.csv", package = "ruska")
  if (!nzchar(f) || !file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
}


# Internal: the local offset of the evening Landsat 8 / 9 class (OLIe) from its pairs with midday OLI scenes.
# Evening and midday scenes share every year, so pairs within a few days are plentiful (Svalbard_sub: > 150), and
# the offset is estimated as a robust mean over pairs instead of the full pair model of pair_offsets() (level,
# season, terrain and haze terms from few pairs made the Svalbard estimate +0.054 where the pairs themselves
# averaged +0.017 net of the timing term). Per pixel the difference OLIe - OLI (timing, low-sun and period
# terms already removed by apply_pair_offsets()) minus the prior's level shape (slope, curvature at the pixel's
# level) and haze term (blue difference beyond the prior's blue0) is the evidence for the offset at NDVI level
# 0.5; per pair its median (pairs with >= min_px such pixels); over pairs a biweight location with the biweight
# midvariance as its variance (pairs are the units); combined with the global prior (precision weights). Level
# shape and haze stay at the prior's values; no season or terrain terms.
evening_offsets <- function(pd, vars, priors, min_pairs = 8, min_px = 100, haze_abs = 0.05) {
  z <- pd[pd$sensor_a == "OLIe" & pd$sensor_b == "OLI", , drop = FALSE]
  if (!nrow(z)) return(NULL)
  out <- list()
  for (v in intersect(vars, names(z))) {
    pr <- priors[priors$var == v & priors$sensor == "OLIe", , drop = FALSE]
    if (!nrow(pr)) next
    g <- function(k, d = 0) { x <- pr[[k]][1]; if (is.null(x) || !is.finite(x)) d else x }
    lv <- pmin(pmax(z$level, 0), 0.9) - 0.5
    dbx <- if (is.null(z$db)) 0 else z$db - g("blue0")
    y <- z[[v]] - g("slope") * lv - g("curv") * lv^2 - g("haze") * dbx
    ok <- is.finite(y) & abs(dbx) <= haze_abs
    pm <- tapply(y[ok], z$pair[ok], stats::median)
    pn <- tapply(y[ok], z$pair[ok], length)
    pm <- pm[pn >= min_px]
    n <- length(pm)
    if (n < min_pairs) next
    # biweight location and midvariance (c 6 / 9 as usual)
    m <- stats::median(pm); s <- stats::mad(pm)
    if (!is.finite(s) || s <= 0) s <- stats::sd(pm)
    for (it in 1:10) {
      u <- (pm - m) / (6 * s); w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
      m <- sum(w * pm) / sum(w)
    }
    u <- (pm - stats::median(pm)) / (9 * stats::mad(pm)); a <- abs(u) < 1
    bv <- n * sum(((pm - stats::median(pm))^2 * (1 - u^2)^4)[a]) / sum(((1 - u^2) * (1 - 5 * u^2))[a])^2
    se <- sqrt(bv / n)
    m0 <- g("offset"); s0 <- g("offset_sd", 0.03)
    wd <- 1 / se^2; w0 <- 1 / s0^2
    out[[v]] <- data.frame(var = v, sensor = "OLIe", offset = (m * wd + m0 * w0) / (wd + w0), slope = g("slope"),
                           curv = g("curv"), shape1 = 0, shape2 = 0, offset_sd = sqrt(1 / (wd + w0)),
                           slope_sd = g("slope_sd"), curv_sd = g("curv_sd"), shape1_sd = 0, shape2_sd = 0,
                           cillum = 0, cillum_sd = 0, cdark = 0, cdark_sd = 0, drift = 0, drift_sd = 0,
                           pair_offset = m, pair_offset_se = se, prior_z = (m - m0) / sqrt(se^2 + s0^2),
                           haze = g("haze"), haze_se = g("haze_sd"), n_pairs = n, shape_kept = FALSE,
                           stringsAsFactors = FALSE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}
