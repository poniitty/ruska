# Does the acquisition time (through the sun elevation difference between the two scenes of a pair) explain
# the late ETM+ offset change, so that one sensor-independent timing term can replace the per-sensor drift?
# (2026-12-14). Pair cells as in fit_global_model.R; within-area fits (area x combination intercepts absorbed),
# pairs equal weight, biweight, SEs clustered by area. Variants per index:
#   base    : level, level^2, haze, date difference, season shape (+ late-ETM+ drift t)
#   timing  : base without drift + g1 dsun + g2 dsun (lv - 0.5) [+ g3 dsun^2], dsun = sun elevation of scene A
#             minus scene B (degrees / 10), the same coefficients for every combination incl. the placebo
#   both    : base with drift + timing terms
# Leave-area-out (10 folds): held-out cells predicted with the area intercept of the pooled offset model
# (meta-regression on greenness and latitude, as fit_global_model.R), per-pair mean errors, RMSE and bias by
# combination and, for late ETM+, by year.
# Usage: Rscript timing_test.R <pair_cells.rds> <pair_area_results.csv> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
cells_file <- args[1]; areas_file <- args[2]; out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
db0 <- c("ETM-OLI" = 0.006, "ETMd-OLI" = 0.006, "ETM-TM" = -0.004, "OLI8-OLI9" = 0)

cl <- readRDS(cells_file)
cl$combo[cl$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
cl$combo[cl$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
cl <- cl[cl$combo %in% names(db0), ]
cl$dbx <- cl$db - db0[cl$combo]
cl <- cl[abs(cl$dbx) <= 0.05 & is.finite(cl$d) & is.finite(cl$lv) & is.finite(cl$dsun), ]
cl$key <- paste(cl$area, cl$source)
cl$gk <- paste(cl$key, cl$combo)
cl$pid <- paste(cl$gk, cl$pair, sep = "|")
ar <- utils::read.csv(areas_file); ar$key <- paste(ar$area, ar$source); ar <- ar[!duplicated(ar$key), ]
lat_of <- stats::setNames(ar$lat, ar$key)
dd <- (cl$doy + ifelse(is.finite(lat_of[cl$key]) & lat_of[cl$key] < 0, 182, 0) - 1) %% 365
q <- do.call(rbind, tapply(dd, cl$key, function(z) stats::quantile(z, c(0.02, 0.98))))
cl$u <- pmin(pmax(2 * (dd - q[cl$key, 1]) / pmax(q[cl$key, 2] - q[cl$key, 1], 30) - 1, -1.2), 1.2)
cl$t <- ifelse(cl$combo == "ETMd-OLI", cl$year + cl$doy / 365.25 - 2021.5, 0)
cl$s1 <- cl$dsun / 10

design <- function(z, v) {
  X <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3)
  # sensor-specific terms get one column per combination (the placebo has none)
  sens <- setdiff(unique(z$combo), "OLI8-OLI9")
  X <- do.call(cbind, lapply(sens, function(cb) { m <- X * (z$combo == cb); colnames(m) <- paste(cb, colnames(X)); m }))
  if (v %in% c("base", "both")) X <- cbind(X, drift = z$t)
  if (v %in% c("timing", "both", "timing2")) X <- cbind(X, g1 = z$s1, g2 = z$s1 * (z$lv - 0.5))
  if (v == "timing2") X <- cbind(X, g3 = z$s1^2)
  X[, colSums(X != 0) > 0, drop = FALSE]
}

fit <- function(z, v) {
  X <- design(z, v); w0 <- z$n / stats::ave(z$n, z$pid, FUN = sum); g <- z$gk; w <- w0
  dm <- function(M, w) { m <- rowsum(M * w, g) / as.vector(rowsum(w, g)); M - m[g, , drop = FALSE] }
  for (it in 1:3) {
    Xd <- dm(X, w); yd <- dm(matrix(z$d), w)[, 1]
    A <- crossprod(Xd * w, Xd) + diag(1e-8, ncol(X)); b <- solve(A, crossprod(Xd * w, yd))[, 1]
    e <- yd - drop(Xd %*% b); if (it == 3) break
    s <- 1.4826 * stats::median(abs(e)); u <- e / (4 * s); w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A); sc <- rowsum(Xd * (w * e), z$key)
  V <- Ai %*% crossprod(sc) %*% Ai; names(b) <- colnames(X)
  r <- z$d - drop(X %*% b)
  ai <- tapply(r * w, z$gk, sum) / tapply(w, z$gk, sum)
  list(b = b, se = sqrt(diag(V)), ai = ai)
}

pred_offset <- function(f, z_tr, z_te) {
  # pooled offset per combination: mean of the training areas' intercepts (areas equal weight)
  cb <- vapply(strsplit(names(f$ai), " "), function(s) tail(s, 1), "")
  m <- tapply(f$ai, cb, mean)
  m[z_te$combo]
}

out <- list(); coefs <- list()
for (v in c("ndvi", "nirv", "ndmi")) {
  z <- cl[cl$var == v, ]
  for (vv in c("base", "timing", "both", "timing2")) {
    f <- fit(z, vv)
    keep <- grepl("^g|drift", names(f$b))
    coefs[[paste(v, vv)]] <- data.frame(var = v, variant = vv, term = names(f$b)[keep], est = f$b[keep], se = f$se[keep])
  }
  set.seed(1)
  keys <- unique(z$key); fold <- stats::setNames(sample(rep(1:10, length.out = length(keys))), keys)
  pr <- matrix(NA_real_, nrow(z), 4, dimnames = list(NULL, c("base", "timing", "both", "timing2")))
  for (k in 1:10) {
    tr <- fold[z$key] != k; te <- !tr
    for (vv in colnames(pr)) {
      f <- fit(z[tr, ], vv)
      X <- design(z[te, ], vv); X <- X[, intersect(colnames(X), names(f$b)), drop = FALSE]
      pr[te, vv] <- pred_offset(f, z[tr, ], z[te, ]) + drop(X %*% f$b[colnames(X)])
    }
  }
  w <- z$n / stats::ave(z$n, z$pid, FUN = sum)
  grp <- ifelse(z$combo == "ETMd-OLI", paste0("ETMd-OLI ", z$year), z$combo)
  for (gname in c(unique(z$combo), sort(unique(grp[z$combo == "ETMd-OLI"])))) {
    sel <- if (gname %in% z$combo) z$combo == gname else grp == gname
    r <- vapply(colnames(pr), function(vv) {
      e <- (z$d - pr[, vv])[sel]; pe <- tapply(e * w[sel], z$pid[sel], sum) / tapply(w[sel], z$pid[sel], sum)
      c(sqrt(mean(pe^2)), mean(pe))
    }, numeric(2))
    out[[length(out) + 1]] <- data.frame(var = v, group = gname, pairs = length(unique(z$pid[sel])),
      rmse_base = r[1, 1], rmse_timing = r[1, 2], rmse_both = r[1, 3], rmse_timing2 = r[1, 4],
      bias_base = r[2, 1], bias_timing = r[2, 2], bias_both = r[2, 3], bias_timing2 = r[2, 4])
  }
}
cv <- do.call(rbind, out); co <- do.call(rbind, coefs)
utils::write.csv(cv, file.path(out_dir, "timing_cv.csv"), row.names = FALSE)
utils::write.csv(co, file.path(out_dir, "timing_coef.csv"), row.names = FALSE)
print(co, digits = 3, row.names = FALSE); print(cv, digits = 3, row.names = FALSE)
