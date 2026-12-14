# Band-level consistency of the sensor differences (2026-12-14), and the form of the timing term.
#
# (1) Bands: per sensor combination, the per-cell median log ratio A/B of red, NIR and SWIR1 reflectance
#     (pair cells of pair_analyse.R) gets the same pooled within-area model as NDVI in fit_global_model.R
#     (level, level^2, haze, date, season shape, timing; area intercepts absorbed; pairs equal weight; area-
#     clustered SEs); the area intercepts (the offset at NDVI 0.5, clean air, OLI's timing) are pooled by a
#     random-effects model: mean, tau (between-area SD beyond their SEs), Egger z. A log ratio of 0.01 is a 1 %
#     gain. Also brightness: log of the mean of red, NIR, SWIR1 reflectance, from the cell medians.
# (2) Timing form: is the NDVI response to the sun elevation difference the same at high and low sun? Variants
#     (NDVI and NDMI): linear dsun; + dsun x (mean sun - 40) / 10; air-mass difference (1/sin sun_a - 1/sin
#     sun_b) instead of dsun; leave-area-out pair RMSE (10 folds) by combination and by pair sun class.
# Usage: Rscript band_consistency.R <pair_cells.rds> <pair_area_results.csv> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
cl0 <- readRDS(args[1]); ar <- utils::read.csv(args[2]); out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
db0 <- c("ETM-OLI" = 0.006, "ETMd-OLI" = 0.006, "ETM-TM" = -0.004, "OLI8-OLI9" = 0)
cl0$combo[cl0$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
cl0$combo[cl0$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
cl0 <- cl0[cl0$combo %in% names(db0) & is.finite(cl0$dsun) & is.finite(cl0$lv), ]
cl0$dbx <- cl0$db - db0[cl0$combo]
cl0 <- cl0[abs(cl0$dbx) <= 0.05, ]
cl0$key <- paste(cl0$area, cl0$source); cl0$gk <- paste(cl0$key, cl0$combo); cl0$pid <- paste(cl0$gk, cl0$pair)
ar$key <- paste(ar$area, ar$source); lat_of <- stats::setNames(ar$lat, ar$key)
dd <- (cl0$doy + ifelse(is.finite(lat_of[cl0$key]) & lat_of[cl0$key] < 0, 182, 0) - 1) %% 365
q <- do.call(rbind, tapply(dd, cl0$key, function(z) stats::quantile(z, c(0.02, 0.98))))
cl0$u <- pmin(pmax(2 * (dd - q[cl0$key, 1]) / pmax(q[cl0$key, 2] - q[cl0$key, 1], 30) - 1, -1.2), 1.2)
cl0$s1 <- cl0$dsun / 10
sa <- pmax(cl0$sun + cl0$dsun / 2, 3); sb <- pmax(cl0$sun - cl0$dsun / 2, 3)
cl0$dam <- 1 / sin(sa * pi / 180) - 1 / sin(sb * pi / 180)
cl0$sunc <- (cl0$sun - 40) / 10

within_fit <- function(z, X, y, g = z$gk) {
  w0 <- z$n / stats::ave(z$n, z$pid, FUN = sum); w <- w0
  dm <- function(M, w) { m <- rowsum(M * w, g) / as.vector(rowsum(w, g)); M - m[g, , drop = FALSE] }
  for (it in 1:3) {
    Xd <- dm(X, w); yd <- dm(matrix(y), w)[, 1]
    A <- crossprod(Xd * w, Xd) + diag(1e-8, ncol(X)); b <- solve(A, crossprod(Xd * w, yd))[, 1]
    e <- yd - drop(Xd %*% b); if (it == 3) break
    s <- 1.4826 * stats::median(abs(e)); u <- e / (4 * s); w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A); S <- rowsum(Xd * (w * e), z$key); V <- Ai %*% crossprod(S) %*% Ai
  names(b) <- colnames(X)
  r <- y - drop(X %*% b)
  pm <- tapply(r * w, z$pid, sum) / tapply(w, z$pid, sum)
  pk <- sub(" [^ ]*$", "", names(pm))
  list(b = b, se = sqrt(diag(V)), a = tapply(pm, pk, mean), a_se = tapply(pm, pk, stats::sd) / sqrt(tapply(pm, pk, length)),
       np = tapply(pm, pk, length))
}
re_pool <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- pmax(se[ok], 1e-4); w <- 1 / se^2
  m0 <- sum(w * y) / sum(w); Q <- sum(w * (y - m0)^2); t2 <- max(0, (Q - (length(y) - 1)) / (sum(w) - sum(w^2) / sum(w)))
  ws <- 1 / (se^2 + t2); c(mean = sum(ws * y) / sum(ws), mean_se = sqrt(1 / sum(ws)), tau = sqrt(t2), k = length(y),
    med_se = stats::median(se), egger = summary(stats::lm(I(y / se) ~ I(1 / se)))$coefficients[1, 3])
}

# ---- (1) bands -------------------------------------------------------------------------------------------
if (!identical(Sys.getenv("RUSKA_TIMING_ONLY"), "1")) {   # bands (skip: RUSKA_TIMING_ONLY=1)
b <- cl0[cl0$var == "ndvi", ]
b$lr_bright <- log((exp(b$lr_red) * b$b_red + exp(b$lr_nir) * b$b_nir + exp(b$lr_swir1) * b$b_swir1) /
                   (b$b_red + b$b_nir + b$b_swir1))
ys <- list(ndvi = "d", red = "lr_red", nir = "lr_nir", swir1 = "lr_swir1", brightness = "lr_bright")
res <- list()
for (cb in names(db0)) for (nm in names(ys)) {
  z <- if (nm == "ndvi") cl0[cl0$var == "ndvi" & cl0$combo == cb, ] else b[b$combo == cb, ]
  y <- z[[ys[[nm]]]]; ok <- is.finite(y); z <- z[ok, ]; y <- y[ok]
  np <- tapply(z$pid, z$key, function(p) length(unique(p))); keep <- z$key %in% names(np)[np >= 5]
  z <- z[keep, ]; y <- y[keep]
  X <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3,
             g1 = z$s1, g2 = z$s1 * (z$lv - 0.5))
  f <- within_fit(z, X, y)
  p <- re_pool(f$a, f$a_se)
  res[[length(res) + 1]] <- data.frame(combo = cb, quantity = nm, t(p), level_slope = f$b[["a1"]],
    haze = f$b[["h"]], timing = f$b[["g1"]], timing_se = f$se[["g1"]], resid_sd = NA)
}
bands <- do.call(rbind, res)
utils::write.csv(bands, file.path(out_dir, "band_consistency.csv"), row.names = FALSE)
print(bands, digits = 3, row.names = FALSE)
rm(b)
}

# keep only what the timing form needs (the merged 1081-area cells ran out of memory in 6 GB otherwise)
cl0 <- cl0[cl0$var %in% c("ndvi", "ndmi"), c("var", "combo", "d", "n", "lv", "dbx", "dt", "u", "s1", "sunc", "sun",
                                              "dam", "key", "gk", "pid")]
invisible(gc())
# ---- (2) timing form --------------------------------------------------------------------------------------
cv <- list(); co <- list()
for (v in c("ndvi", "ndmi")) {
  z <- cl0[cl0$var == v, ]
  base <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3)
  sens <- setdiff(unique(z$combo), "OLI8-OLI9")
  Xb <- do.call(cbind, lapply(sens, function(cb) { m <- base * (z$combo == cb); colnames(m) <- paste(cb, colnames(base)); m }))
  Xv <- list(linear = cbind(g1 = z$s1, g2 = z$s1 * (z$lv - 0.5)),
             sun_interaction = cbind(g1 = z$s1, g2 = z$s1 * (z$lv - 0.5), g4 = z$s1 * z$sunc),
             airmass = cbind(m1 = z$dam, m2 = z$dam * (z$lv - 0.5)))
  for (k in names(Xv)) {
    f <- within_fit(z, cbind(Xb, Xv[[k]]), z$d)
    kk <- colnames(Xv[[k]])
    co[[length(co) + 1]] <- data.frame(var = v, variant = k, term = kk, est = f$b[kk], se = f$se[kk])
  }
  set.seed(1); keys <- unique(z$key); fold <- stats::setNames(sample(rep(1:10, length.out = length(keys))), keys)
  pr <- matrix(NA_real_, nrow(z), length(Xv), dimnames = list(NULL, names(Xv)))
  for (fo in 1:10) {
    tr <- fold[z$key] != fo; te <- !tr
    for (k in names(Xv)) {
      X <- cbind(Xb, Xv[[k]])
      f <- within_fit(z[tr, ], X[tr, , drop = FALSE], z$d[tr])
      m <- tapply(f$a, sub("^.* ", "", names(f$a)), mean, na.rm = TRUE)
      pr[te, k] <- m[z$combo[te]] + drop(X[te, names(f$b), drop = FALSE] %*% f$b)
    }
  }
  w <- z$n / stats::ave(z$n, z$pid, FUN = sum)
  scls <- cut(z$sun, c(0, 25, 35, 45, 55, 90))
  for (cb in unique(z$combo)) for (sc in c("all", levels(scls))) {
    sel <- z$combo == cb & (sc == "all" | scls == sc)
    if (length(unique(z$pid[sel])) < 50) next
    r <- vapply(colnames(pr), function(k) { e <- (z$d - pr[, k])[sel]
      pe <- tapply(e * w[sel], z$pid[sel], sum) / tapply(w[sel], z$pid[sel], sum); c(sqrt(mean(pe^2)), mean(pe)) }, numeric(2))
    cv[[length(cv) + 1]] <- data.frame(var = v, combo = cb, sun = sc, pairs = length(unique(z$pid[sel])),
      rmse_linear = r[1, 1], rmse_sun = r[1, 2], rmse_airmass = r[1, 3],
      bias_linear = r[2, 1], bias_sun = r[2, 2], bias_airmass = r[2, 3])
  }
}
cv <- do.call(rbind, cv); co <- do.call(rbind, co)
utils::write.csv(cv, file.path(out_dir, "timing_form_cv.csv"), row.names = FALSE)
utils::write.csv(co, file.path(out_dir, "timing_form_coef.csv"), row.names = FALSE)
print(co, digits = 3, row.names = FALSE); print(cv, digits = 3, row.names = FALSE)
