# One joint, evidence-weighted model of the Landsat sensor differences over all pair areas (2026-12-13/14).
#
# Why: fit_global_prior.R fitted every term per area and averaged the areas (DerSimonian-Laird). Where areas
# differ, that average weights the areas almost equally, and the imprecise areas' estimates leaned one way:
# the season shape, haze slope, level slope and deep-shade term came out 2-15x larger than the precise areas'
# (testdata/pairs808: precision-dependence check). Here every term except the offset is estimated once from
# all pairs together, within areas (area intercepts absorbed), with every pair weighted equally, robustly,
# with standard errors clustered by area. Only the offset is an area-level quantity: area intercepts are
# pooled by a random-effects meta-regression on landscape greenness and |latitude| (their spread tau is the
# prior's width), and checked for precision dependence.
#
# Model per sensor combination (A - B) and index, cells = pair x level bin x blue-difference bin:
#   d = a_area + a1 (lv - 0.5) + a2 (lv - 0.5)^2 + h (db - db0) + c dt + e1 u + e2 (u^2 - 1/3) + s (sec - sec0)
#       + k1 max(0, 0.2 - N) + k2 max(0, 0.1 - N) [+ drift (t - 2021.5), late ETM+]
# N = the cell's NIR reflectance (median of the second scene): the darkness terms. The binned pixel-level
# pair differences (pair_bins.R, 781 areas) showed that the deep-shade differences follow the pixel's
# darkness more than its illumination geometry (ETM+ - OLI NDVI relative to sunlit pixels of the same pair:
# NIR < 0.05 -0.02..-0.19, 0.05-0.1 -0.005..-0.06, > 0.2 ~0; placebo flat), and grow at low sun, which also
# darkens. sec = 1 / sin(sun elevation) (air mass), sec0 that of 40 deg. TM - OLI = (ETM - OLI) - (ETM - TM),
# term by term (area intercepts per area, then pooled).
#
# Validation: leave-area-out (10 folds of areas): coefficients fitted without the fold, the held-out cells
# predicted with the pooled offset only (no local information), weighted RMSE per pair; compared with the
# previous prior table (sensor_prior_global.csv) and the joint model without darkness terms. The darkness terms
# are also checked against the pair_bins tables (relative to sunlit pixels: the model's darkness prediction vs
# the observed NIR-bin pattern), if pair_bins.rds is given.
#
# Output: the prior table (same columns as fit_global_prior.R, plus k1, k2 and their sds, s, method =
# "joint"), validation tables next to it.
#
# Usage: Rscript inst/scripts/pairs/fit_global_model.R <pair_cells.rds> <pair_area_results.csv> [out.csv]
#        [old_prior.csv] [pair_bins.rds]

args <- commandArgs(trailingOnly = TRUE)
cells_file <- if (length(args) >= 1) args[1] else "pair_cells.rds"
areas_file <- if (length(args) >= 2) args[2] else "pair_area_results.csv"
out_file <- if (length(args) >= 3) args[3] else "inst/extdata/sensor_prior_global.csv"
old_file <- if (length(args) >= 4) args[4] else NA
bins_file <- if (length(args) >= 5) args[5] else NA
out_dir <- dirname(cells_file)

db0 <- c("ETM-OLI" = 0.006, "ETMd-OLI" = 0.006, "ETM-TM" = -0.004, "OLI8-OLI9" = 0)
haze_abs <- 0.05
source_sd <- 0.004
sec0 <- 1 / sin(40 * pi / 180)
min_pairs <- 5

cl <- readRDS(cells_file)
cl$combo[cl$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
cl$combo[cl$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
cl <- cl[cl$combo %in% names(db0), ]
cl$dbx <- cl$db - db0[cl$combo]
cl <- cl[abs(cl$dbx) <= haze_abs & is.finite(cl$d) & is.finite(cl$lv) & is.finite(cl$b_nir), ]
cl$key <- paste(cl$area, cl$source)
cl$pid <- paste(cl$key, cl$pair, sep = "|")

ar <- utils::read.csv(areas_file)
ar$key <- paste(ar$area, ar$source)
ar <- ar[!duplicated(ar$key), c("key", "area", "source", "lon", "lat")]
lvm <- with(cl[cl$var == "ndvi", ], tapply(lv * n, key, sum) / tapply(n, key, sum))
ar$lv_med <- as.vector(lvm[ar$key])
lat_of <- stats::setNames(ar$lat, ar$key)
dd <- (cl$doy + ifelse(is.finite(lat_of[cl$key]) & lat_of[cl$key] < 0, 182, 0) - 1) %% 365
q <- do.call(rbind, tapply(dd, cl$key, function(z) stats::quantile(z, c(0.02, 0.98))))
cl$u <- pmin(pmax(2 * (dd - q[cl$key, 1]) / pmax(q[cl$key, 2] - q[cl$key, 1], 30) - 1, -1.2), 1.2)
cl$t <- cl$year + cl$doy / 365.25 - 2021.5
cl$sec <- 1 / sin(pmax(cl$sun, 5) * pi / 180) - sec0
cl$k1 <- pmax(0, 0.2 - cl$b_nir)
cl$k2 <- pmax(0, 0.1 - cl$b_nir)
# low sun: a sensor difference that grows below 30 degrees of (the pair's mean) sun elevation (timing_form2.R,
# 994 areas: ETM+ - OLI NDVI pairs below 25 degrees were -0.020 off with every timing form, also where both
# scenes had the same sun; the placebo L8 - L9 has none, -0.0002 per 10 deg)
cl$ls <- pmax(0, 30 - cl$sun) / 10

design <- function(z, terms) {
  X <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3,
             s = z$sec, k1 = z$k1, k2 = z$k2, drift = z$t, ls = z$ls)
  X[, intersect(terms, colnames(X)), drop = FALSE]
}

# pooled within-area fit: area intercepts absorbed (weighted demeaning), pairs weighted equally (cells by
# pixels within a pair), biweight, standard errors clustered by area
fit_joint <- function(z, terms) {
  X <- design(z, terms)
  w0 <- z$n / stats::ave(z$n, z$pid, FUN = sum)
  g <- z$key
  w <- w0
  dm <- function(v, w) { m <- rowsum(v * w, g) / as.vector(rowsum(w, g)); v - m[g, , drop = FALSE] }
  for (it in 1:3) {
    Xd <- dm(X, w); yd <- dm(matrix(z$d), w)[, 1]
    A <- crossprod(Xd * w, Xd) + diag(1e-10, ncol(X))
    b <- solve(A, crossprod(Xd * w, yd))[, 1]
    e <- yd - drop(Xd %*% b)
    if (it == 3) break
    s <- 1.4826 * stats::median(abs(e[w0 > 0]))
    u <- e / (4 * s)
    w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A)
  sc <- rowsum(Xd * (w * e), g)
  V <- Ai %*% crossprod(sc) %*% Ai * nrow(sc) / max(nrow(sc) - 1, 1)
  names(b) <- colnames(X)
  # area intercepts with the pooled slopes: weighted mean of d - X b; SE from the pair means' scatter
  r <- z$d - drop(X %*% b)
  pm <- tapply(r * w, z$pid, sum) / tapply(w, z$pid, sum)
  pk <- sub("\\|[^|]*$", "", names(pm))
  ai <- tapply(pm, pk, mean); ni <- tapply(pm, pk, length)
  si <- tapply(pm, pk, stats::sd) / sqrt(ni)
  list(b = b, V = V, se = sqrt(diag(V)), area = data.frame(key = names(ai), a = as.vector(ai), se = as.vector(si),
       n_pairs = as.vector(ni)), w = w)
}

# random-effects meta-regression (DerSimonian-Laird) of the area intercepts on greenness and latitude
meta_reg <- function(y, se, X) {
  ok <- is.finite(y) & is.finite(se) & se > 0 & stats::complete.cases(X)
  y <- y[ok]; se <- pmax(se[ok], 1e-4); X <- X[ok, , drop = FALSE]
  w <- 1 / se^2
  b0 <- solve(crossprod(X * w, X), crossprod(X * w, y))
  Q <- sum(w * (y - X %*% b0)^2)
  P <- diag(w) - (X * w) %*% solve(crossprod(X * w, X)) %*% t(X * w)
  t2 <- max(0, (Q - (length(y) - ncol(X))) / sum(diag(P)))
  ws <- 1 / (se^2 + t2)
  V <- solve(crossprod(X * ws, X))
  b <- V %*% crossprod(X * ws, y)
  list(coef = as.vector(b), V = V, tau = sqrt(t2), k = length(y), egger = {
    eg <- summary(stats::lm(I(y / se) ~ I(1 / se)))$coefficients; eg[1, 3] })
}

area_X <- function(keys) {
  a <- ar[match(keys, ar$key), ]
  # hlat: a hinge above 68 degrees. The offsets grow steeply in the high Arctic (ETM+ - OLI NDVI per area
  # -0.044 below 55, -0.055 at 68-74, -0.089 above 74 degrees; 994 areas); with a linear latitude term the
  # held-out areas above 70 degrees were biased by -0.009 (NDVI) / -0.005 (NIRv) / -0.006..-0.008 (NDMI), with the
  # hinge +-0.002..+0.005 at no cost elsewhere (leave-area-out of per-area fits)
  cbind(int = 1, green = a$lv_med - 0.5, lat = (abs(a$lat) - 60) / 10, hlat = pmax(0, abs(a$lat) - 68) / 10)
}

# The high-Arctic hinge, where the data support it (2026-12-14 night, leave-region-out on per-area fits: areas
# above 72 / 74 degrees held out and predicted from the rest): NDVI ETM+ - OLI bias -0.023 linear -> -0.006 /
# +0.001 with the hinge; for NIRv and NDMI the hinge overshot (+0.009..+0.017 vs linear -0.005..-0.007), and for
# ETM+ - TM it was worse than linear. Late ETM+ has no pairs above 72 degrees, so its own hinge (-0.049 per 10 deg,
# from 68-72 degrees only) would be an extrapolation. Hence: free hinge only for NDVI ETM+ - OLI; late ETM+ and
# TM (= ETM - OLI minus ETM - TM, the latter without a hinge) take ETM+'s; NIRv / NDMI and the rest none.
hinge_ndvi <- NULL
meta_hinge <- function(a, se, keys, v, cb, store = TRUE) {
  X <- area_X(keys)
  if (v == "ndvi" && cb == "ETM-OLI") {
    m <- meta_reg(a, se, X)
    if (store) hinge_ndvi <<- list(b = m$coef[4], v = m$V[4, 4])
    return(m)
  }
  hb <- if (v == "ndvi" && cb %in% c("ETMd-OLI", "TM") && !is.null(hinge_ndvi)) hinge_ndvi else list(b = 0, v = 0)
  m <- meta_reg(a - hb$b * X[, 4], se, X[, 1:3, drop = FALSE])
  V <- matrix(0, 4, 4); V[1:3, 1:3] <- m$V; V[4, 4] <- hb$v
  m$coef <- c(m$coef, hb$b); m$V <- V
  m
}

terms_for <- function(cb, dark = FALSE, v = "ndvi") {
  # no air-mass term: in the time series the season shape carries the sun's seasonal course (sensor_offsets);
  # no late-ETM+ drift: the acquisition-time term below explains its change (timing_test.R)
  # low-sun term for NDVI only (NDMI: -0.003 per 10 deg, no held-out gain)
  tt <- c("a1", "a2", "h", "c", "e1", "e2", if (dark) c("k1", "k2"), if (v %in% c("ndvi", "savi", "evi2")) "ls")
  tt
}

# Acquisition timing (2026-12-14; inst/scripts/pairs/timing_test.R): the index difference of a pair changes
# with the sun elevation difference of its scenes (dsun = A - B, degrees / 10): g1 dsun + g2 dsun (lv - 0.5),
# the same for every sensor combination (physics of the surface and atmosphere, not of the sensor; identified
# mostly by the late ETM+ pairs, whose overpass moved up to an hour earlier, and checked by the placebo). On
# the 808 areas it replaced the late-ETM+ drift with better leave-area-out predictions (NDVI ETMd pair RMSE
# 0.0391 -> 0.0384, NDMI 0.0395 -> 0.0377, other combinations unchanged). Estimated jointly over all
# combinations (sensor-specific level, haze, date, season terms; area x combination intercepts absorbed),
# then removed from d before the per-combination fits.
timing_fit <- function(z) {
  base <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3)
  sens <- setdiff(unique(z$combo), "OLI8-OLI9")
  X <- do.call(cbind, lapply(sens, function(cb) { m <- base * (z$combo == cb); colnames(m) <- paste(cb, colnames(base)); m }))
  s1 <- z$dsun / 10
  X <- cbind(X, g1 = s1, g2 = s1 * (z$lv - 0.5))
  gk <- paste(z$key, z$combo); w0 <- z$n / stats::ave(z$n, z$pid, FUN = sum); w <- w0
  dm <- function(M, w) { m <- rowsum(M * w, gk) / as.vector(rowsum(w, gk)); M - m[gk, , drop = FALSE] }
  for (it in 1:3) {
    Xd <- dm(X, w); yd <- dm(matrix(z$d), w)[, 1]
    A <- crossprod(Xd * w, Xd) + diag(1e-8, ncol(X)); b <- solve(A, crossprod(Xd * w, yd))[, 1]
    e <- yd - drop(Xd %*% b); if (it == 3) break
    sc <- 1.4826 * stats::median(abs(e)); u <- e / (4 * sc); w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A); S <- rowsum(Xd * (w * e), z$key); V <- Ai %*% crossprod(S) %*% Ai
  k <- c(ncol(X) - 1, ncol(X))
  list(g = b[k], se = sqrt(diag(V))[k])
}
timing <- list()
cl <- cl[is.finite(cl$dsun), ]
# indices in the pair cells (SAVI and EVI2 from cells made after 2026-12-15)
gm_vars <- intersect(c("ndvi", "nirv", "ndmi", "savi", "evi2"), unique(cl$var))
for (v in gm_vars) {
  j <- cl$var == v
  tf <- timing_fit(cl[j, ])
  timing[[v]] <- tf
  s1 <- cl$dsun[j] / 10
  cl$d[j] <- cl$d[j] - tf$g[1] * s1 - tf$g[2] * s1 * (cl$lv[j] - 0.5)
  message(sprintf("%s timing: %.4f (%.4f) per 10 deg, level %.4f (%.4f)", v, tf$g[1], tf$se[1], tf$g[2], tf$se[2]))
}

fits <- list()
for (v in gm_vars) for (cb in names(db0)) {
  z <- cl[cl$var == v & cl$combo == cb, ]
  if (length(unique(z$pid)) < 50) next
  np <- tapply(z$pid, z$key, function(p) length(unique(p)))
  z <- z[z$key %in% names(np)[np >= min_pairs], ]
  f <- fit_joint(z, terms_for(cb, v = v))
  m <- meta_hinge(f$area$a, f$area$se, f$area$key, v, cb)
  fits[[paste(v, cb)]] <- list(var = v, combo = cb, fit = f, meta = m)
  message(sprintf("%s %s: %d areas, %d pairs, offset %.4f (tau %.4f, Egger z %.1f)", v, cb, m$k,
                  length(unique(z$pid)), m$coef[1], m$tau, m$egger))
}

# ---- leave-area-out validation ---------------------------------------------------------------------------
old <- if (!is.na(old_file) && file.exists(old_file)) utils::read.csv(old_file) else NULL
pred_old <- function(z, v, sensor) {
  p <- old[old$var == v & old$sensor == sensor, ][1, ]
  if (!nrow(p) || is.na(p$offset)) return(rep(NA_real_, nrow(z)))
  a <- ar[match(z$key, ar$key), ]
  off <- p$offset + (if (!is.null(p$offset_lv)) p$offset_lv * (a$lv_med - 0.5) else 0) +
    (if (!is.null(p$offset_lat)) p$offset_lat * (abs(a$lat) - 60) / 10 else 0) +
    (if (!is.null(p$offset_hlat)) p$offset_hlat * pmax(0, abs(a$lat) - 68) / 10 else 0)
  off[!is.finite(off)] <- p$offset
  g <- function(k) if (is.null(p[[k]]) || !is.finite(p[[k]])) 0 else p[[k]]
  off + g("slope") * (z$lv - 0.5) + g("curv") * (z$lv - 0.5)^2 + g("haze") * z$dbx + g("shape1") * z$u +
    g("shape2") * (z$u^2 - 1 / 3) + g("drift") * z$t
}
cv_rows <- list()
set.seed(1)
if (!identical(Sys.getenv("RUSKA_SKIP_CV"), "1")) for (nm in names(fits)) {
  v <- fits[[nm]]$var; cb <- fits[[nm]]$combo
  z <- cl[cl$var == v & cl$combo == cb & cl$key %in% fits[[nm]]$fit$area$key, ]
  keys <- unique(z$key); fold <- stats::setNames(sample(rep(1:10, length.out = length(keys))), keys)
  pr <- matrix(NA_real_, nrow(z), 2, dimnames = list(NULL, c("joint", "joint_nodark")))
  for (k in 1:10) {
    tr <- fold[z$key] != k; te <- !tr
    for (j in 1:2) {
      f <- fit_joint(z[tr, ], terms_for(cb, dark = j == 1, v = v))   # j = 1: with darkness terms
      m <- meta_hinge(f$area$a, f$area$se, f$area$key, v, cb, store = FALSE)
      X <- design(z[te, ], names(f$b))
      pr[te, j] <- drop(area_X(z$key[te]) %*% m$coef) + drop(X %*% f$b)
    }
  }
  sensor <- c("ETM-OLI" = "ETM", "ETMd-OLI" = "ETMd")[cb]
  po <- if (!is.null(old) && !is.na(sensor)) pred_old(z, v, sensor) else rep(NA_real_, nrow(z))
  w <- z$n / stats::ave(z$n, z$pid, FUN = sum)
  # per pair weighted mean error (pairs are the replicates), then RMSE over pairs; also the dark cells alone
  score <- function(p, sel = TRUE) {
    e <- (z$d - p)[sel]; ww <- w[sel]; id <- z$pid[sel]
    pe <- tapply(e * ww, id, sum) / tapply(ww, id, sum)
    c(rmse = sqrt(mean(pe^2, na.rm = TRUE)), bias = mean(pe, na.rm = TRUE))
  }
  dark <- z$b_nir < 0.1
  cv_rows[[nm]] <- data.frame(var = v, combo = cb, pairs = length(unique(z$pid)),
    rmse_old = score(po)[1], rmse_joint_nodark = score(pr[, 2])[1], rmse_joint = score(pr[, 1])[1],
    dark_bias_old = score(po, dark)[2], dark_bias_nodark = score(pr[, 2], dark)[2], dark_bias_joint = score(pr[, 1], dark)[2],
    dark_share = mean(dark))
}
cv <- do.call(rbind, cv_rows); rownames(cv) <- NULL
if (!is.null(cv)) utils::write.csv(cv, file.path(out_dir, "global_model_cv.csv"), row.names = FALSE)
if (!is.null(cv)) print(cv, digits = 3)

# ---- prior table ---------------------------------------------------------------------------------------------
rows <- list()
f_area <- function(sn, v) {
  if (sn == "TM") {
    fe <- fits[[paste(v, "ETM-OLI")]]; ft <- fits[[paste(v, "ETM-TM")]]
    if (is.null(fe) || is.null(ft)) return(NULL)
    mm <- merge(fe$fit$area, ft$fit$area, by = "key")
    return(data.frame(a = mm$a.x - mm$a.y, se = sqrt(mm$se.x^2 + mm$se.y^2)))
  }
  f <- fits[[paste(v, paste0(sn, "-OLI"))]]
  if (is.null(f)) NULL else f$fit$area[f$fit$area$se > 0, ]
}
get <- function(f, k) if (k %in% names(f$fit$b)) c(f$fit$b[[k]], f$fit$se[[k]]) else c(0, 0)
for (v in gm_vars) {
  for (sn in c("ETM", "ETMd", "TM")) {
    if (sn == "TM") {
      fe <- fits[[paste(v, "ETM-OLI")]]; ft <- fits[[paste(v, "ETM-TM")]]
      if (is.null(fe) || is.null(ft)) next
      # area intercepts: areas with both combinations
      ae <- fe$fit$area; at <- ft$fit$area
      mm <- merge(ae, at, by = "key")
      a_tm <- mm$a.x - mm$a.y; se_tm <- sqrt(mm$se.x^2 + mm$se.y^2)
      m <- meta_hinge(a_tm, se_tm, mm$key, v, "TM")
      coef <- function(k) { x <- get(fe, k); y <- get(ft, k); c(x[1] - y[1], sqrt(x[2]^2 + y[2]^2)) }
    } else {
      f <- fits[[paste(v, paste0(sn, "-OLI"))]]
      if (is.null(f)) next
      m <- f$meta
      coef <- function(k) get(f, k)
    }
    pv <- diag(m$V)
    rows[[length(rows) + 1]] <- data.frame(var = v, sensor = sn,
      offset = m$coef[1], offset_lv = m$coef[2], offset_lat = m$coef[3], offset_hlat = m$coef[4],
      v_int = m$V[1, 1], v_lv = m$V[2, 2], v_lat = m$V[3, 3], c_int_lv = m$V[1, 2], c_int_lat = m$V[1, 3],
      c_lv_lat = m$V[2, 3], v_hlat = m$V[4, 4], c_int_hlat = m$V[1, 4], c_lv_hlat = m$V[2, 4], c_lat_hlat = m$V[3, 4], tau = max(m$tau, 0.005), source_sd = source_sd,
      offset_sd_total = sqrt(pv[1] + max(m$tau, 0.005)^2 + source_sd^2),
      slope = coef("a1")[1], slope_sd = coef("a1")[2], curv = coef("a2")[1], curv_sd = coef("a2")[2],
      haze = coef("h")[1], haze_sd = coef("h")[2], shape1 = coef("e1")[1], shape1_sd = coef("e1")[2],
      shape2 = coef("e2")[1], shape2_sd = coef("e2")[2], n_shape = m$k,
      k1 = coef("k1")[1], k1_sd = coef("k1")[2], k2 = coef("k2")[1], k2_sd = coef("k2")[2],
      drift = 0, drift_sd = 0, lowsun = coef("ls")[1], lowsun_sd = coef("ls")[2],
      dsun = timing[[v]]$g[1], dsun_sd = max(timing[[v]]$se[1], 0.002),
      dsun_lev = timing[[v]]$g[2], dsun_lev_sd = max(timing[[v]]$se[2], 0.005),
      blue0 = c(ETM = 0.006, ETMd = 0.006, TM = 0.010)[sn], n_areas = m$k, egger_z = m$egger,
      offset_fe = { a <- f_area(sn, v); if (is.null(a)) NA else sum(a$a / a$se^2, na.rm = TRUE) / sum(1 / a$se^2, na.rm = TRUE) },
      method = "joint", version = Sys.getenv("RUSKA_PRIOR_VERSION", "pairs808-joint-timing-2026-12-14"))
  }
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
# the pooled standard errors describe the global function; a site may still deviate: floors on the prior sds
# of the shape terms, so that strong local evidence (many pairs) can move them, weak evidence cannot
tab$slope_sd <- pmax(tab$slope_sd, 0.02); tab$curv_sd <- pmax(tab$curv_sd, 0.1)
tab$shape1_sd <- pmax(tab$shape1_sd, 0.01); tab$shape2_sd <- pmax(tab$shape2_sd, 0.01)
tab$haze_sd <- pmax(tab$haze_sd, 0.3)
# keep the terrain columns of the previous table (dci, ddark: shared illumination physics, used in step 1)
if (!is.null(old)) for (k in c("dci", "dci_sd", "ddark", "ddark_sd")) if (!is.null(old[[k]]))
  tab[[k]] <- old[[k]][match(paste(tab$var, tab$sensor), paste(old$var, old$sensor))]
tab$cillum <- 0; tab$cillum_sd <- 0; tab$cdark <- 0; tab$cdark_sd <- 0
utils::write.csv(tab, out_file, row.names = FALSE)
print(tab[, c("var", "sensor", "offset", "offset_fe", "tau", "slope", "curv", "haze", "shape2", "k1", "k2", "dsun", "dsun_lev", "egger_z")], digits = 3)

# ---- darkness terms vs the binned pixel-level pattern (relative to sunlit pixels of the same pair) ---------
if (!is.na(bins_file) && file.exists(bins_file)) {
  pb <- readRDS(bins_file)
  b <- pb$bins[pb$bins$table == "ci_x_nir", ]
  mid <- c("(-1,0.05]" = 0.035, "(0.05,0.1]" = 0.075, "(0.1,0.15]" = 0.125, "(0.15,0.2]" = 0.175, "(0.2,0.3]" = 0.25, "(0.3,2]" = 0.38)
  out <- list()
  for (cb in c("ETM-OLI8", "ETMd-OLI8", "ETM-TM", "OLI8-OLI9")) {
    f <- fits[[paste("ndvi", sub("OLI8$", "OLI", cb))]]
    if (cb == "OLI8-OLI9") f <- fits[["ndvi OLI8-OLI9"]]
    z <- b[b$combo == cb, ]
    for (ci in unique(z$ci_bin)) for (nb in names(mid)) {
      q <- z[z$ci_bin == ci & z$x_bin == nb & is.finite(z$e_ndvi), ]
      if (!nrow(q)) next
      N <- mid[[nb]]
      pred <- if (is.null(f)) NA else (get(f, "k1")[1] * (max(0, 0.2 - N) - max(0, 0.2 - 0.25)) +
                                        get(f, "k2")[1] * (max(0, 0.1 - N) - 0))
      out[[length(out) + 1]] <- data.frame(combo = cb, ci_bin = ci, nir_bin = nb,
        observed = sum(q$n_pairs * q$e_ndvi) / sum(q$n_pairs), predicted = pred, pairs = sum(q$n_pairs))
    }
  }
  chk <- do.call(rbind, out)
  utils::write.csv(chk, file.path(out_dir, "global_model_bins_check.csv"), row.names = FALSE)
  print(chk[chk$combo == "ETM-OLI8", ], digits = 3)
}

# ---- shade-darkness surface from the binned within-pair differences -----------------------------------------
# NDVI difference of a pixel relative to the sunlit pixels of the same pair (base model: level, haze, date
# terms removed per area), pooled over all areas with every pair weighted equally, per cos i x NIR cell; zero
# at sunlit bright pixels (cos i > 0.7, NIR 0.2-0.3). ETM+ from the ETM+ - OLI pairs (late ETM+ uses the same:
# one instrument; its overpass-time physics is not a sensor term), TM = (ETM+ - OLI) - (ETM+ - TM). Standard
# errors clustered by area. Written as inst/extdata/sensor_shade_surface.csv; ruska interpolates it bilinearly
# over the cell centres (cos i 0.05, 0.15, 0.25, 0.4, 0.6, 0.85; NIR 0.035, 0.075, 0.125, 0.175, 0.25, 0.38).
if (!is.na(bins_file) && file.exists(bins_file)) {
  pb <- readRDS(bins_file)
  b0 <- pb$bins[pb$bins$table == "ci_x_nir", ]
  ci_mid <- c("(-1,0.1]" = 0.05, "(0.1,0.2]" = 0.15, "(0.2,0.3]" = 0.25, "(0.3,0.5]" = 0.4, "(0.5,0.7]" = 0.6, "(0.7,1.01]" = 0.85)
  nir_mid <- c("(-1,0.05]" = 0.035, "(0.05,0.1]" = 0.075, "(0.1,0.15]" = 0.125, "(0.15,0.2]" = 0.175, "(0.2,0.3]" = 0.25, "(0.3,2]" = 0.38)
  # NDVI: residual of the pair's base model (e_ndvi); NIRv and NDMI: raw differences (d_nirv, d_ndmi; NDMI
  # from bins made after 2026-12-14), all relative to the pair's sunlit pixels
  col <- "e_ndvi"
  cell_mean <- function(z) {
    w <- z$n_pairs; m <- sum(w * z[[col]]) / sum(w)
    a <- tapply(w * (z[[col]] - m), z$area, sum); c(m, sqrt(sum(a^2)) / sum(w))
  }
  surf <- function(cb) {
    z <- b0[b0$combo == cb & is.finite(b0[[col]]), ]
    g <- expand.grid(ci_bin = names(ci_mid), nir_bin = names(nir_mid), stringsAsFactors = FALSE)
    v <- t(vapply(seq_len(nrow(g)), function(i) {
      q <- z[z$ci_bin == g$ci_bin[i] & z$x_bin == g$nir_bin[i], ]
      if (nrow(q) < 20) c(NA, NA) else cell_mean(q) }, numeric(2)))
    g$value <- v[, 1]; g$se <- v[, 2]
    ref <- g$value[g$ci_bin == "(0.7,1.01]" & g$nir_bin == "(0.2,0.3]"]
    g$value <- g$value - ref
    g
  }
  sfs <- list()
  for (vv in c(ndvi = "e_ndvi", nirv = "d_nirv", ndmi = "d_ndmi", savi = "d_savi", evi2 = "d_evi2")) {
    if (!vv %in% names(b0)) next
    col <- vv
    e <- surf("ETM-OLI8"); t <- surf("ETM-TM"); pl <- surf("OLI8-OLI9")
    s1 <- rbind(data.frame(sensor = "ETM", e), data.frame(sensor = "ETMd", e),
                data.frame(sensor = "TM", e[, 1:2], value = e$value - t$value, se = sqrt(e$se^2 + t$se^2)),
                data.frame(sensor = "placebo", pl))
    s1$var <- names(which(c(ndvi = "e_ndvi", nirv = "d_nirv", ndmi = "d_ndmi", savi = "d_savi", evi2 = "d_evi2") == vv))
    sfs[[vv]] <- s1
  }
  sf <- do.call(rbind, sfs)
  sf$ci <- ci_mid[sf$ci_bin]; sf$nir <- nir_mid[sf$nir_bin]
  sf$se[!is.finite(sf$se)] <- NA
  # cells without enough data: 0 (no correction) rather than extrapolated
  sf$value[!is.finite(sf$value)] <- 0
  sf$version <- Sys.getenv("RUSKA_SHADE_VERSION", "pairs781-bins-2026-12-14")
  utils::write.csv(sf, sub("sensor_prior_global[^/]*\\.csv$", "sensor_shade_surface.csv", out_file), row.names = FALSE)
  for (vv in unique(sf$var)) print(reshape(sf[sf$var == vv & sf$sensor %in% c("ETM", "TM", "placebo"),
    c("sensor", "ci_bin", "nir_bin", "value")], idvar = c("sensor", "ci_bin"), timevar = "nir_bin", direction = "wide"), digits = 2)
}
