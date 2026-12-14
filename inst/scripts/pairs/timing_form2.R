# Timing-form variants (2026-12-14 night): does low sun need a stronger sun-elevation correction?
# Usage: Rscript timing_form2.R <pair_cells.rds> <pair_area_results.csv> <out_dir>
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
cl0 <- cl0[cl0$var %in% c("ndvi", "ndmi"), c("var", "combo", "d", "n", "lv", "dbx", "dt", "u", "s1", "sunc", "sun",
                                              "key", "gk", "pid")]
invisible(gc())
cv <- list(); co <- list()
for (v in c("ndvi", "ndmi")) {
  z <- cl0[cl0$var == v, ]
  base <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3)
  sens <- setdiff(unique(z$combo), "OLI8-OLI9")
  Xb <- do.call(cbind, lapply(sens, function(cb) { m <- base * (z$combo == cb); colnames(m) <- paste(cb, colnames(base)); m }))
  # a sensor difference that grows at low sun (scene pair's mean sun), per combination incl. the placebo
  ls <- pmax(0, 30 - z$sun) / 10
  Xl <- do.call(cbind, lapply(unique(z$combo), function(cb) { m <- cbind(ls * (z$combo == cb)); colnames(m) <- paste(cb, "lowsun"); m }))
  lin <- cbind(g1 = z$s1, g2 = z$s1 * (z$lv - 0.5))
  Xv <- list(linear = lin,
             low_sun = cbind(lin, g5 = z$s1 * pmax(0, 30 - z$sun) / 10),
             capped_sun = cbind(lin, g4 = z$s1 * (pmin(pmax(z$sun, 20), 50) - 40) / 10),
             season = cbind(lin, g6 = z$s1 * z$u),
             sensor_lowsun = cbind(lin, Xl))
  for (k in names(Xv)) {
    f <- within_fit(z, cbind(Xb, Xv[[k]]), z$d)
    kk <- colnames(Xv[[k]])
    if (k == "sensor_lowsun") kk <- c(kk)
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
    cat(v, "fold", fo, "\n")
  }
  w <- z$n / stats::ave(z$n, z$pid, FUN = sum)
  scls <- cut(z$sun, c(0, 25, 35, 45, 55, 90))
  for (cb in unique(z$combo)) for (sc in c("all", levels(scls))) {
    sel <- z$combo == cb & (sc == "all" | scls == sc)
    if (length(unique(z$pid[sel])) < 50) next
    r <- vapply(colnames(pr), function(k) { e <- (z$d - pr[, k])[sel]
      pe <- tapply(e * w[sel], z$pid[sel], sum) / tapply(w[sel], z$pid[sel], sum); c(sqrt(mean(pe^2)), mean(pe)) }, numeric(2))
    cv[[length(cv) + 1]] <- data.frame(var = v, combo = cb, sun = sc, pairs = length(unique(z$pid[sel])),
      rmse = t(r[1, ]), bias = t(r[2, ]))
  }
}
cv <- do.call(rbind, cv); co <- do.call(rbind, co)
utils::write.csv(cv, file.path(out_dir, "timing_form2_cv.csv"), row.names = FALSE)
utils::write.csv(co, file.path(out_dir, "timing_form2_coef.csv"), row.names = FALSE)
print(co, digits = 3, row.names = FALSE); print(cv, digits = 3, row.names = FALSE)
