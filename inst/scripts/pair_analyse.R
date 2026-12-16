# pair_analyse.R: sensor offsets per study area from the pair files of pair_extract.R, and how they vary
# between areas (base R; future.apply optional for parallel reading).
#
# Usage (RStudio, Roihu or Puhti):
#   source("pair_analyse.R")
#   res <- analyse_pairs("pairs", workers = 4)      # per area x sensor combination x index; ~seconds per area
#   glob <- between_areas(res)                      # meta-regressions, printed summary, PDF of figures
# Writes into the pairs folder: pair_area_results.csv, pair_cells.rds (pair x NDVI-level medians, for
# further analysis), pair_between.csv, pair_between.txt, pair_figures.pdf. Send me those (small).
#
# Conventions. A combination "X-Y" (classes in alphabetical order, as in pair_extract.R) gives
# d = index(X) - index(Y), so ETM-OLI8 / ETMd-OLI8 / ETMd-OLI9 are the ETM+ offsets relative to OLI (as in
# ruska), ETM-TM is ETM+ minus TM (the TM offset relative to ETM+ is -d), OLI8-OLI9 is a placebo (expected ~0).
# Per area and combination the model is fitted on medians of d in cells of pair x NDVI-level bin (level =
# mean NDVI of the two scenes) x blue-difference bin, every pair weighted equally, SEs clustered by pair:
#   d = a0 + a1 (lv - 0.5) + a2 (lv - 0.5)^2 + c dt + h db   (dt = date X - date Y in days,
#                                                           db = blue X - blue Y, reflectance)
# a0 is the offset at NDVI 0.5 at the clean-air blue difference db0 (db enters as db - db0, see
# db0_default). QA_PIXEL "clear" pixels are often hazy in one
# scene; haze raises blue and lowers NDVI by about 2.2 x the blue excess (pilot of 42 areas, same slope in
# the L8-L9 placebo), so db enters as a covariate; pixels with |db| > haze_abs (0.05) are dropped. Alternatives compared by leave-one-pair-out prediction of the pair-bin
# medians: constant offset (a0 + c dt) and band gains (one multiplicative gain per band, red / NIR / SWIR1,
# from the median log ratios; the index differences they imply at each pixel). A split-half check (random
# halves of the pairs) compares the empirical spread of a0 with its SE.

idx_vars <- c("ndvi", "nirv", "ndmi", "savi", "evi2")

# Systematic clean-air blue difference per combination (first minus second sensor, reflectance), from the
# 2026-12 global set: pairs whose scenes both had low aerosol (ETM+ atmos_opacity <= 0.05, OLI aerosol level
# 1) still differ in blue: ETM+ - OLI +0.006, ETM+ - TM -0.004, L8 - L9 0. The haze covariate is the blue
# difference minus this value, so the offset a0 is the one at the clean-air state, not at zero blue
# difference (which corresponds to the OLI scene being the hazier one). Offsets at db0 agree with the
# time-series overlap estimates (Toolik -0.061 vs -0.060, Bylot -0.056 vs -0.052); at db = 0 they did not.
db0_default <- c("ETM-OLI8" = 0.006, "ETM-OLI9" = 0.006, "ETMd-OLI8" = 0.006, "ETMd-OLI9" = 0.006,
                 "ETM-TM" = -0.004, "ETMd-TM" = -0.004, "OLI8-OLI9" = 0)

# Workers single-threaded and spread over the job's CPUs (Roihu sets OMP_NUM_THREADS / OMP_PROC_BIND, so
# plain multisession workers each start 8 OpenMP threads pinned to the same cores): ruska's set_workers()
# and worker_setup() where ruska is installed, else thread variables set to 1 for the workers.
script_plan <- function(workers) {
  if (requireNamespace("ruska", quietly = TRUE)) return(ruska:::set_workers(workers))
  envs <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
            OMP_PROC_BIND = "false", KMP_AFFINITY = "disabled")
  future::plan(future::multisession, workers = workers, rscript_envs = envs)
  function() future::plan(future::sequential)
}
worker_init <- function() {
  if (requireNamespace("ruska", quietly = TRUE)) try(ruska:::worker_setup(), silent = TRUE)
  invisible(NULL)
}


refl <- function(px, side) {
  g <- function(b) px[[paste0(side, "_", b)]] * 2.75e-5 - 0.2
  out <- list(blue = g("blue"), green = g("green"), red = g("red"), nir = g("nir"),
              swir1 = g("swir1"), swir2 = g("swir2"))
  out$ndvi <- (out$nir - out$red) / (out$nir + out$red)
  out$nirv <- out$ndvi * out$nir
  out$ndmi <- (out$nir - out$swir1) / (out$nir + out$swir1)
  out$savi <- 1.5 * (out$nir - out$red) / (out$nir + out$red + 0.5)
  out$evi2 <- 2.5 * (out$nir - out$red) / (out$nir + 2.4 * out$red + 1)
  out
}

index_from <- function(red, nir, swir1) {
  ndvi <- (nir - red) / (nir + red)
  list(ndvi = ndvi, nirv = ndvi * nir, ndmi = (nir - swir1) / (nir + swir1),
       savi = 1.5 * (nir - red) / (nir + red + 0.5), evi2 = 2.5 * (nir - red) / (nir + 2.4 * red + 1))
}

# weighted least squares, SEs clustered by group (pairs)
wls_cluster <- function(y, X, w, g) {
  A <- crossprod(X * w, X)
  A <- A + diag(1e-10 * max(diag(A), 1e-12), ncol(A))
  co <- solve(A, crossprod(X * w, y))[, 1]
  e <- y - X %*% co
  Ai <- solve(A)
  U <- rowsum(X * (w * e[, 1]), g)
  G <- nrow(U)
  V <- Ai %*% crossprod(U) %*% Ai * G / max(G - 1, 1)
  list(coef = co, V = V, resid = e[, 1])
}

# Haze / thin-cloud screen: QA_PIXEL "clear" misses haze and thin cloud, which raise the visible bands of
# one scene (pilot pairs: ETM+ blue up to 37 x OLI while NIR and SWIR agreed). Blue enters none of the
# indices, so a pixel is kept only where blue agrees between the two scenes within haze_max (|log ratio|);
# pairs where fewer than min_pass of the pixels pass are dropped whole.
haze_screen <- function(px, A, B, haze_max = 0.25, min_pass = 0.5, haze_abs = NA) {
  if (is.finite(haze_abs)) {
    db <- A$blue - B$blue                      # absolute blue difference (haze adds path radiance)
    ok <- is.finite(db) & abs(db) <= haze_abs
  } else {
    lr <- log(pmax(A$blue, 0.005) / pmax(B$blue, 0.005))
    ok <- is.finite(lr) & abs(lr) <= haze_max
  }
  share <- ave(as.numeric(ok), px$pair, FUN = mean)
  ok & share >= min_pass
}

# Atmospheric QA of the two scenes per pixel (pair_sample.R files; NULL entries where absent):
# opac = LEDAPS atmos_opacity (TM / ETM+, x 0.001); aer = LaSRC aerosol level (OLI qa_aerosol bits 6-7:
# 0 climatology, 1 low, 2 medium, 3 high); interp = aerosol interpolated, not retrieved (bit 5);
# ddv = LEDAPS dark dense vegetation (cloud_qa bit 0, the pixels its aerosol retrieval uses);
# adj = adjacent to cloud (cloud_qa bit 3); atran = atmospheric transmittance (x 1e-4).
atm_qa <- function(px) {
  g <- function(col, f) if (col %in% names(px)) { v <- px[[col]]; out <- f(v); out[is.na(v)] <- NA; out } else NULL
  bit <- function(b) function(v) as.numeric(bitwAnd(ifelse(is.na(v), 0L, as.integer(v)), b) > 0)
  list(opac_a = g("a_opac", function(v) v * 0.001), opac_b = g("b_opac", function(v) v * 0.001),
       aer_a = g("a_qaer", function(v) bitwAnd(bitwShiftR(ifelse(is.na(v), 0L, as.integer(v)), 6L), 3L)),
       aer_b = g("b_qaer", function(v) bitwAnd(bitwShiftR(ifelse(is.na(v), 0L, as.integer(v)), 6L), 3L)),
       interp_a = g("a_qaer", bit(32L)), interp_b = g("b_qaer", bit(32L)),
       ddv_a = g("a_cqa", bit(1L)), ddv_b = g("b_cqa", bit(1L)),
       adj_a = g("a_cqa", bit(8L)), adj_b = g("b_cqa", bit(8L)),
       atran_a = g("a_atran", function(v) v * 1e-4), atran_b = g("b_atran", function(v) v * 1e-4))
}

# pair x level-bin medians of the index differences (robust: pixels > 4 MAD from their pair's median dropped)
pair_cells <- function(px, A, B, pairs, bins, min_cell, clear = rep(TRUE, nrow(px)),
                       db_bins = c(-Inf, seq(-0.04, 0.04, by = 0.01), Inf)) {
  lv <- (A$ndvi + B$ndvi) / 2
  dbl <- A$blue - B$blue                         # haze covariate (blue enters none of the indices)
  bb <- cut(dbl, db_bins)
  atm <- atm_qa(px)
  out <- list()
  for (v in idx_vars) {
    d <- A[[v]] - B[[v]]
    d[!clear] <- NA
    med <- ave(d, px$pair, FUN = function(z) if (all(is.na(z))) NA else median(z, na.rm = TRUE))
    mad <- ave(d, px$pair, FUN = function(z) if (all(is.na(z))) NA else max(mad(z, na.rm = TRUE), 0.005))
    ok <- is.finite(d) & is.finite(lv) & abs(d - med) <= 4 * mad
    ok[is.na(ok)] <- FALSE
    if (!any(ok)) next
    b <- cut(lv, bins, include.lowest = TRUE)
    key <- interaction(px$pair, b, bb, drop = TRUE)
    k <- droplevels(key[ok])
    n <- tapply(d[ok], k, length)
    cl <- data.frame(var = v,
                     pair = as.integer(tapply(px$pair[ok], k, `[`, 1)),
                     lv = tapply(lv[ok], k, median),
                     d = tapply(d[ok], k, median),
                     db = tapply(dbl[ok], k, median),
                     n = as.integer(n))
    # atmospheric QA per cell (files from pair_sample.R only; NA for pair_extract.R files)
    for (nm in names(atm)) cl[[nm]] <- if (is.null(atm[[nm]])) NA_real_ else
      as.numeric(tapply(atm[[nm]][ok], k, function(z) if (all(is.na(z))) NA else mean(z, na.rm = TRUE)))
    # band log ratios per cell (for the gain model)
    for (bd in c("red", "nir", "swir1")) {
      lr <- log(pmax(A[[bd]], 0.005) / pmax(B[[bd]], 0.005))
      cl[[paste0("lr_", bd)]] <- tapply(lr[ok], k, median)
      cl[[paste0("b_", bd)]] <- tapply(B[[bd]][ok], k, median)
    }
    out[[v]] <- cl[cl$n >= min_cell, ]
  }
  if (!length(out)) return(NULL)
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out$dt <- pairs$dt[match(out$pair, pairs$pair)]
  out
}

fit_quadratic <- function(cl) {
  w <- cl$n / ave(cl$n, cl$pair, FUN = sum)                # every pair weighs 1
  X <- cbind(a0 = 1, a1 = cl$lv - 0.5, a2 = (cl$lv - 0.5)^2, c_dt = cl$dt, h_db = cl$db)
  if (length(unique(cl$lv > 0.5)) < 2 || diff(range(cl$lv)) < 0.2) X <- X[, c("a0", "a1", "c_dt", "h_db"), drop = FALSE]
  f <- wls_cluster(cl$d, X, w, cl$pair)
  f$X <- X; f$w <- w
  f
}

pred_quadratic <- function(f, lv, dt = 0, db = 0) {
  X <- cbind(a0 = 1, a1 = lv - 0.5, a2 = (lv - 0.5)^2, c_dt = dt, h_db = db)[, names(f$coef), drop = FALSE]
  drop(X %*% f$coef)
}

# gains from the pairs' median log ratios (equal weight per pair), implied index difference at the cells
gain_model <- function(cl_all, train_pairs) {
  t <- cl_all[cl_all$var == "ndvi" & cl_all$pair %in% train_pairs, ]
  sapply(c("red", "nir", "swir1"), function(bd) mean(tapply(t[[paste0("lr_", bd)]], t$pair, median)))
}

pred_gain <- function(cl, gains, v) {
  b <- index_from(cl$b_red, cl$b_nir, cl$b_swir1)
  a <- index_from(cl$b_red * exp(gains[["red"]]), cl$b_nir * exp(gains[["nir"]]),
                  cl$b_swir1 * exp(gains[["swir1"]]))
  a[[v]] - b[[v]]
}

loo_compare <- function(cl, cl_all, v) {
  ps <- unique(cl$pair)
  if (length(ps) < 4) return(c(rmse_const = NA, rmse_quad = NA, rmse_gain = NA))
  err <- matrix(NA, nrow(cl), 3)
  for (p in ps) {
    tr <- cl$pair != p; te <- !tr
    w <- cl$n[tr] / ave(cl$n[tr], cl$pair[tr], FUN = sum)
    fc <- wls_cluster(cl$d[tr], cbind(1, cl$dt[tr], cl$db[tr]), w, cl$pair[tr])
    err[te, 1] <- cl$d[te] - (fc$coef[1] + fc$coef[2] * cl$dt[te] + fc$coef[3] * cl$db[te])
    fq <- fit_quadratic(cl[tr, ])
    err[te, 2] <- cl$d[te] - pred_quadratic(fq, cl$lv[te], cl$dt[te], cl$db[te])
    gn <- gain_model(cl_all, setdiff(ps, p))
    err[te, 3] <- cl$d[te] - pred_gain(cl[te, ], gn, v) - fc$coef[2] * cl$dt[te] - fc$coef[3] * cl$db[te]
  }
  w <- cl$n / ave(cl$n, cl$pair, FUN = sum)
  r <- sqrt(colSums(w * err^2, na.rm = TRUE) / sum(w))
  setNames(r, c("rmse_const", "rmse_quad", "rmse_gain"))
}

split_half <- function(cl, n_split = 20) {
  ps <- unique(cl$pair)
  if (length(ps) < 6) return(NA)
  dd <- replicate(n_split, {
    h <- sample(ps, floor(length(ps) / 2))
    a <- tryCatch(fit_quadratic(cl[cl$pair %in% h, ])$coef[["a0"]], error = function(e) NA)
    b <- tryCatch(fit_quadratic(cl[!cl$pair %in% h, ])$coef[["a0"]], error = function(e) NA)
    a - b
  })
  # SE of the full estimate ~ sd(half difference) / 2
  sd(dd, na.rm = TRUE) / 2
}

# Keep only pairs whose two scenes are both Landsat Collection 2 Tier 1 (`tiers`); Tier 2 scenes can be
# misplaced or scrambled (Kilpisjarvi: 205 of 208 tested Tier 2 scenes), which pulls pair differences towards
# the landscape mean and fakes a level dependence. Scenes without a tier are kept.
keep_tier_pairs <- function(x, tiers = "T1") {
  if (is.null(tiers) || is.null(x$scenes$tier) || is.null(x$pairs)) return(x)
  tr <- x$scenes$tier[match(c(x$pairs$file_a, x$pairs$file_b), x$scenes$file)]
  ok <- matrix(is.na(tr) | tr %in% tiers, ncol = 2)
  keep <- ok[, 1] & ok[, 2]
  if (all(keep)) return(x)
  x$pairs <- x$pairs[keep, , drop = FALSE]
  if (!is.null(x$pix)) x$pix <- x$pix[x$pix$pair %in% x$pairs$pair, , drop = FALSE]
  x$tier_pairs_removed <- sum(!keep)
  x
}

analyse_area <- function(f, bins = seq(-0.2, 1, by = 0.1), min_cell = 20, min_pairs = 3, n_split = 20,
                         haze_max = Inf, min_pass = 0.5, haze_abs = 0.05, db0 = db0_default, tiers = "T1") {
  x <- keep_tier_pairs(readRDS(f), tiers)
  if (is.null(x$pix) || !nrow(x$pix)) return(NULL)
  p <- x$pairs[x$pairs$n_sampled > 0, ]
  sc <- x$scenes
  p$dt <- as.numeric(as.Date(p$date_a) - as.Date(p$date_b))
  p$sun <- (sc$sun_elev[match(p$file_a, sc$file)] + sc$sun_elev[match(p$file_b, sc$file)]) / 2
  p$doy <- as.integer(format(as.Date(p$date_a), "%j"))
  p$year <- as.integer(format(as.Date(p$date_a), "%Y"))
  p$dsun <- sc$sun_elev[match(p$file_a, sc$file)] - sc$sun_elev[match(p$file_b, sc$file)]
  p$dpath <- sc$path[match(p$file_a, sc$file)] - sc$path[match(p$file_b, sc$file)]
  src <- if (!is.null(x$settings$source)) x$settings$source else "allas"
  size <- if (!is.null(x$settings$size)) x$settings$size else NA
  px <- x$pix
  A <- refl(px, "a"); B <- refl(px, "b")
  clear <- if (is.finite(haze_max) || is.finite(haze_abs)) haze_screen(px, A, B, haze_max, min_pass, haze_abs) else rep(TRUE, nrow(px))
  p$clear_share <- as.numeric(tapply(clear, factor(px$pair, levels = p$pair), mean))
  cl_all <- pair_cells(px, A, B, p, bins, min_cell, clear)
  if (is.null(cl_all)) return(NULL)
  cl_all$combo <- p$combo[match(cl_all$pair, p$pair)]
  cl_all$area <- x$area
  cl_all$db_raw <- cl_all$db
  cl_all$db <- cl_all$db - ifelse(cl_all$combo %in% names(db0), db0[cl_all$combo], 0)   # haze = excess over clean air
  mp <- match(cl_all$pair, p$pair)
  for (nm in c("year", "doy", "sun", "dsun", "dpath")) cl_all[[nm]] <- p[[nm]][mp]
  cl_all$source <- src
  rows <- list()
  for (cb in unique(p$combo)) {
    pc <- p[p$combo == cb, ]
    cc <- cl_all[cl_all$combo == cb, ]
    if (length(unique(cc$pair)) < min_pairs) next
    for (v in idx_vars) {
      cl <- cc[cc$var == v, ]
      if (length(unique(cl$pair)) < min_pairs) next
      fq <- tryCatch(fit_quadratic(cl), error = function(e) NULL)
      if (is.null(fq)) next
      se <- sqrt(diag(fq$V))
      lev <- c(0.2, 0.5, 0.8)
      Xl <- cbind(a0 = 1, a1 = lev - 0.5, a2 = (lev - 0.5)^2, c_dt = 0, h_db = 0)[, names(fq$coef), drop = FALSE]
      pl <- drop(Xl %*% fq$coef); spl <- sqrt(rowSums((Xl %*% fq$V) * Xl))
      gn <- gain_model(cc, unique(cc$pair))
      gse <- sapply(c("red", "nir", "swir1"), function(bd) {
        z <- tapply(cc[cc$var == "ndvi", paste0("lr_", bd)], cc$pair[cc$var == "ndvi"], median)
        sd(z) / sqrt(length(z))
      })
      cv <- loo_compare(cl, cc, v)
      rows[[length(rows) + 1]] <- data.frame(
        area = x$area, source = src, size = size, lon = x$lonlat[1], lat = x$lonlat[2], combo = cb, var = v,
        n_pairs = length(unique(cl$pair)), n_pix = sum(cl$n), n_pairs_raw = nrow(pc),
        clear_share = mean(pc$clear_share, na.rm = TRUE), n_years = length(unique(format(as.Date(pc$date_a), "%Y"))),
        a0 = fq$coef[["a0"]], a0_se = se[["a0"]],
        a1 = if ("a1" %in% names(fq$coef)) fq$coef[["a1"]] else NA, a1_se = if ("a1" %in% names(se)) se[["a1"]] else NA,
        a2 = if ("a2" %in% names(fq$coef)) fq$coef[["a2"]] else NA, a2_se = if ("a2" %in% names(se)) se[["a2"]] else NA,
        c_dt = fq$coef[["c_dt"]], c_dt_se = se[["c_dt"]], h_db = fq$coef[["h_db"]], h_db_se = se[["h_db"]],
        off_02 = pl[1], off_02_se = spl[1], off_05 = pl[2], off_08 = pl[3], off_08_se = spl[3],
        gain_red = gn[["red"]], gain_red_se = gse[["red"]], gain_nir = gn[["nir"]], gain_nir_se = gse[["nir"]],
        gain_swir1 = gn[["swir1"]], gain_swir1_se = gse[["swir1"]],
        rmse_const = cv[["rmse_const"]], rmse_quad = cv[["rmse_quad"]], rmse_gain = cv[["rmse_gain"]],
        a0_se_split = if (n_split > 0) split_half(cl, n_split) else NA,
        sun = median(pc$sun), doy = median(pc$doy), lv_med = weighted.mean(cl$lv, cl$n),
        lv_share_high = sum(cl$n[cl$lv > 0.5]) / sum(cl$n),
        elev = median(px$elev[px$pair %in% pc$pair], na.rm = TRUE),
        slope = median(px$slope[px$pair %in% pc$pair], na.rm = TRUE),
        n_paths = length(unique(sc$path)), dt_abs = mean(abs(pc$dt)),
        year_first = min(as.integer(format(as.Date(pc$date_a), "%Y"))),
        year_last = max(as.integer(format(as.Date(pc$date_a), "%Y"))))
    }
  }
  list(res = do.call(rbind, rows), cells = cl_all)
}

analyse_pairs <- function(dir = "pairs", workers = 1, seed = 1, ...) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  files <- files[!grepl("^pair_", basename(files))]
  one <- function(f) tryCatch(analyse_area(f, ...), error = function(e) {
    message(basename(f), ": ", conditionMessage(e)); NULL })
  set.seed(seed)
  if (workers > 1 && requireNamespace("future.apply", quietly = TRUE)) {
    restore <- script_plan(workers)
    on.exit(restore(), add = TRUE)
    out <- future.apply::future_lapply(files, function(f, ...) { worker_init(); one(f) }, future.seed = TRUE)
  } else {
    out <- lapply(seq_along(files), function(i) {
      if (i %% 25 == 0) message(i, " / ", length(files))
      one(files[i])
    })
  }
  res <- do.call(rbind, lapply(out, `[[`, "res"))
  cells <- do.call(rbind, lapply(out, `[[`, "cells"))
  rownames(res) <- NULL
  write.csv(res, file.path(dir, "pair_area_results.csv"), row.names = FALSE)
  saveRDS(cells, file.path(dir, "pair_cells.rds"))
  message(length(unique(res$area)), " areas with results (of ", length(files), " files)")
  res
}

# random-effects meta-regression, method of moments (DerSimonian-Laird generalised)
meta_reg <- function(y, se, X) {
  ok <- is.finite(y) & is.finite(se) & se > 0 & rowSums(!is.finite(X)) == 0
  y <- y[ok]; se <- se[ok]; X <- X[ok, , drop = FALSE]
  n <- length(y); k <- ncol(X)
  if (n <= k + 2) return(NULL)
  w <- 1 / se^2
  A <- crossprod(X * w, X)
  b <- solve(A, crossprod(X * w, y))
  Q <- sum(w * (y - X %*% b)^2)
  trP <- sum(w) - sum(diag(solve(A, crossprod(X * w^2, X))))
  tau2 <- max(0, (Q - (n - k)) / trP)
  w2 <- 1 / (se^2 + tau2)
  A2 <- crossprod(X * w2, X)
  b2 <- solve(A2, crossprod(X * w2, y))[, 1]
  list(coef = b2, se = sqrt(diag(solve(A2))), tau = sqrt(tau2), n = n, Q = Q,
       med_se = median(se))
}

between_areas <- function(res, dir = "pairs", min_pairs = 5,
                          covars = c("airmass", "abs_lat", "elev_km", "lv_med", "slope_10")) {
  res <- res[res$n_pairs >= min_pairs, ]
  res$airmass <- 1 / sin(res$sun * pi / 180)
  res$abs_lat <- abs(res$lat) / 10          # per 10 degrees
  res$elev_km <- res$elev / 1000
  res$slope_10 <- res$slope / 10
  out <- list(); txt <- character()
  say <- function(...) txt <<- c(txt, sprintf(...))
  combos <- intersect(c("ETM-OLI8", "ETMd-OLI8", "ETMd-OLI9", "ETM-TM", "OLI8-OLI9"), unique(res$combo))
  for (cb in combos) for (v in idx_vars) for (par in c("a0", "a1", "a2")) {
    r <- res[res$combo == cb & res$var == v, ]
    y <- r[[par]]; se <- r[[paste0(par, "_se")]]
    m0 <- meta_reg(y, se, cbind(int = rep(1, nrow(r))))
    if (is.null(m0)) next
    Xc <- as.matrix(cbind(int = 1, scale(r[, covars], scale = FALSE)))
    m1 <- meta_reg(y, se, Xc)
    r2 <- if (!is.null(m1) && m0$tau > 0) max(0, 1 - m1$tau^2 / m0$tau^2) else NA
    row <- data.frame(combo = cb, var = v, par = par, n_areas = m0$n, mean = m0$coef[[1]], mean_se = m0$se[[1]],
                      tau = m0$tau, median_se = m0$med_se, tau_over_se = m0$tau / m0$med_se, r2_covars = r2)
    for (cv in covars) {
      row[[paste0("b_", cv)]] <- if (is.null(m1)) NA else m1$coef[[cv]]
      row[[paste0("z_", cv)]] <- if (is.null(m1)) NA else m1$coef[[cv]] / m1$se[[cv]]
    }
    out[[length(out) + 1]] <- row
  }
  tab <- do.call(rbind, out)
  write.csv(tab, file.path(dir, "pair_between.csv"), row.names = FALSE)

  say("Sensor offsets across areas (areas with >= %d pairs)", min_pairs)
  say("tau = between-area SD of the parameter beyond its SEs; tau/SE > 1: areas differ more than their noise")
  say("r2_covars = share of tau^2 explained by: %s (centred; z = coefficient / SE)", paste(covars, collapse = ", "))
  for (i in seq_len(nrow(tab))) {
    t <- tab[i, ]
    zz <- paste(sprintf("%s %+.1f", covars, unlist(t[paste0("z_", covars)])), collapse = ", ")
    say("%-9s %-4s %s: n %3d, mean %+.4f (%.4f), tau %.4f, median SE %.4f, tau/SE %.1f, R2 %.2f | z: %s",
        t$combo, t$var, t$par, t$n_areas, t$mean, t$mean_se, t$tau, t$median_se, t$tau_over_se,
        t$r2_covars, zz)
  }
  # model comparison and SE calibration
  for (cb in combos) for (v in idx_vars) {
    r <- res[res$combo == cb & res$var == v & is.finite(res$rmse_quad), ]
    if (!nrow(r)) next
    say("%-9s %-4s held-out pair RMSE (median over %d areas): const %.4f, quadratic %.4f, band gains %.4f; gains better in %.0f %% of areas",
        cb, v, nrow(r), median(r$rmse_const), median(r$rmse_quad), median(r$rmse_gain, na.rm = TRUE),
        100 * mean(r$rmse_gain < r$rmse_quad, na.rm = TRUE))
    s <- r$a0_se_split / r$a0_se
    say("%-9s %-4s split-half SE / clustered SE: median %.2f (p10 %.2f, p90 %.2f)",
        cb, v, median(s, na.rm = TRUE), quantile(s, 0.1, na.rm = TRUE), quantile(s, 0.9, na.rm = TRUE))
  }
  writeLines(txt, file.path(dir, "pair_between.txt"))
  cat(txt, sep = "\n")

  # figures
  pdf(file.path(dir, "pair_figures.pdf"), width = 11, height = 8.5)
  on.exit(dev.off(), add = TRUE)
  for (cb in combos) {
    r <- res[res$combo == cb & res$var == "ndvi", ]
    if (nrow(r) < 3) next
    op <- par(mfrow = c(2, 3), mar = c(4.2, 4.2, 2.5, 1), oma = c(0, 0, 2, 0))
    col <- hcl.colors(100, "Blue-Red 3")[cut(pmax(pmin(r$a0, 0.08), -0.08), seq(-0.08, 0.08, length.out = 101),
                                             include.lowest = TRUE)]
    plot(r$lon, r$lat, pch = 19, col = col, cex = 0.4 + 2 * pmin(r$n_pairs, 40) / 40,
         xlab = "Longitude", ylab = "Latitude", main = "NDVI offset at level 0.5 (blue < 0 < red)",
         xlim = c(-180, 180), ylim = c(-90, 90))
    abline(h = 0, col = "grey80")
    yl <- range(r$a0 + 2 * r$a0_se, r$a0 - 2 * r$a0_se, na.rm = TRUE)
    for (cv in c("sun", "lat", "elev", "lv_med")) {
      xv <- r[[cv]]
      plot(xv, r$a0, pch = 19, cex = 0.6, ylim = yl, xlab = cv, ylab = "offset at 0.5",
           main = paste("offset vs", cv))
      segments(xv, r$a0 - 2 * r$a0_se, xv, r$a0 + 2 * r$a0_se, col = "grey70")
      points(xv, r$a0, pch = 19, cex = 0.6)
      abline(h = 0, lty = 2)
      ok <- is.finite(xv) & is.finite(r$a0)
      if (sum(ok) > 5) lines(lowess(xv[ok], r$a0[ok]), col = "red", lwd = 2)
    }
    lv <- seq(0.1, 0.9, by = 0.02)
    plot(NA, xlim = c(0.1, 0.9), ylim = c(-0.12, 0.08), xlab = "NDVI level", ylab = "offset",
         main = "level shapes (each area)")
    for (i in seq_len(nrow(r))) {
      a2 <- ifelse(is.na(r$a2[i]), 0, r$a2[i]); a1 <- ifelse(is.na(r$a1[i]), 0, r$a1[i])
      lines(lv, r$a0[i] + a1 * (lv - 0.5) + a2 * (lv - 0.5)^2, col = adjustcolor(col[i], 0.5))
    }
    abline(h = 0, lty = 2)
    mtext(paste(cb, " (NDVI; d = first minus second)"), outer = TRUE, cex = 1.2)
    par(op)
  }
  op <- par(mfrow = c(2, 2))
  r <- res[res$var == "ndvi" & is.finite(res$rmse_quad), ]
  if (nrow(r)) {
    boxplot(log2(rmse_gain / rmse_quad) ~ combo, r, ylab = "log2(RMSE gains / RMSE quadratic)",
            main = "held-out pairs: band gains vs quadratic (< 0: gains better)")
    abline(h = 0, lty = 2)
    boxplot(log2(rmse_quad / rmse_const) ~ combo, r, ylab = "log2(RMSE quadratic / RMSE constant)",
            main = "quadratic vs constant offset")
    abline(h = 0, lty = 2)
    boxplot(log2(a0_se_split / a0_se) ~ combo, r, ylab = "log2(split-half SE / clustered SE)",
            main = "SE calibration (0 = calibrated)")
    abline(h = 0, lty = 2)
    plot(r$gain_red, r$gain_nir, col = as.integer(factor(r$combo)), pch = 19, cex = 0.6,
         xlab = "log gain red (first / second)", ylab = "log gain NIR", main = "band gains")
    abline(h = 0, v = 0, lty = 2)
    legend("topright", levels(factor(r$combo)), col = seq_along(levels(factor(r$combo))), pch = 19, bty = "n")
  }
  par(op)
  invisible(list(table = tab, data = res))
}
