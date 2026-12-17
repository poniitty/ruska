# Landsat 5 TM calibration by period, from near-simultaneous ETM+ - TM pairs (1999-2011).
#
# The ETM+ / TM band ratios of the 994-area pair set change with time in all bands (2026-12-17; vs 1999-2001: red
# -1.1 / -4.9 / -3.5 %, NIR -1.4 / -4.1 / -2.2 %, SWIR1 -2.2 / -5.9 / -4.5 % in 2002-04 / 2005-08 / 2009-11), a hump
# rather than a linear drift, with the overpass-time difference (dsun) held: most likely what USGS's Landsat 5
# lifetime gain model leaves (Chander et al. 2007; Helder et al. 2008). NDMI moves most (SWIR1 more than NIR).
#
# Per index: pair means of the clean-air cells (|db - 0.004| <= 0.05), pairs equal weight, d = ETM+ - TM regressed on
# area fixed effects, level (lv - 0.5, its square), the blue difference db and dsun, and period dummies; SEs
# clustered by area. The TM correction by period is delta_k = -(p_k - pbar), with p_k the period effects (1999-2001 =
# 0) and pbar their pair-weighted mean, so that the mean over the pairs is 0 and the site's TM offset (estimated from
# all its TM-ETM pairs and shared years) stays the centre. Early TM (TM0, before 1999; no pairs) takes the 1999-2001
# value and an extra standard deviation equal to the range of the period effects: the calibration can have wandered
# at least as much before 1999 as after it (the 2007 revision changed 1984-1991 gains by up to 15 %).
#
# Usage: Rscript fit_tm_periods.R <pair_cells.rds> <out.csv> [version]
# Rebuild pair_cells.rds from Tier 1 pairs (keep_tier_pairs()) first; the 2026-12-17 table still has the ~4 % Tier 2
# pairs of the 994-area set.
args <- commandArgs(TRUE)
cells_file <- if (length(args) >= 1) args[1] else "pair_cells.rds"
out_file <- if (length(args) >= 2) args[2] else "sensor_period_global.csv"
version <- if (length(args) >= 3) args[3] else paste0("tm-periods-", format(Sys.Date()))

x <- readRDS(cells_file)
keep <- c("var", "pair", "area", "year", "lv", "d", "db", "n", "dsun", "combo", if ("tier_a" %in% names(x)) c("tier_a", "tier_b"))
x <- x[x$combo == "ETM-TM" & x$var %in% c("ndvi", "nirv", "ndmi"), keep]
invisible(gc())
if (!is.null(x$tier_a)) x <- x[x$tier_a %in% "T1" & x$tier_b %in% "T1", ]
x <- x[abs(x$db - 0.004) <= 0.05, ]
key <- paste(x$var, x$area, x$pair)
S <- rowsum(cbind(x$n, x$n * x$d, x$n * x$lv, x$n * x$db), key)
meta <- x[!duplicated(key), c("var", "area", "pair", "year", "dsun")]
meta <- meta[match(rownames(S), key[!duplicated(key)]), ]
p <- data.frame(meta, d = S[, 2] / S[, 1], lv = S[, 3] / S[, 1], db = S[, 4] / S[, 1])
rm(x); invisible(gc())

breaks <- c(1998, 2001, 2004, 2008, 2012)
labs <- c("1999-2001", "2002-04", "2005-08", "2009-11")
p$per <- cut(p$year, breaks, labs)
fe_fit <- function(q) {
  q$lvc <- q$lv - 0.5
  X <- model.matrix(~ lvc + I(lvc^2) + db + dsun + per, q)[, -1, drop = FALSE]
  Xw <- X - apply(X, 2, function(v) ave(v, q$area))
  yw <- q$d - ave(q$d, q$area)
  B <- solve(crossprod(Xw))
  b <- B %*% crossprod(Xw, yw)
  e <- yw - Xw %*% b
  meat <- Reduce(`+`, lapply(split(seq_along(e), q$area), function(i) { s <- crossprod(Xw[i, , drop = FALSE], e[i]); s %*% t(s) }))
  V <- B %*% meat %*% B
  k <- grep("^per", colnames(Xw))
  list(est = c(0, b[k, 1]), V = rbind(0, cbind(0, V[k, k, drop = FALSE])))
}
rows <- list()
for (v in c("ndvi", "nirv", "ndmi")) {
  q <- p[p$var == v & is.finite(p$d) & is.finite(p$lv) & !is.na(p$per), ]
  f <- fe_fit(q)
  n <- as.vector(table(q$per)[labs])
  w <- n / sum(n)
  pbar <- sum(w * f$est)
  delta <- -(f$est - pbar)
  # SE of delta_k = -(p_k - sum w p): contrast vector c_k = -(e_k - w)
  se <- vapply(seq_along(labs), function(k) { cvec <- -((seq_along(labs) == k) - w); sqrt(drop(t(cvec) %*% f$V %*% cvec)) }, numeric(1))
  yr <- cbind(c(1999, 2002, 2005, 2009), c(2001, 2004, 2008, 2012))
  rows[[length(rows) + 1]] <- data.frame(var = v, sensor = "TM", from_year = yr[, 1], to_year = yr[, 2], delta = delta,
                                         delta_sd = se, extra_sd = 0, n_pairs = n, version = version)
  rows[[length(rows) + 1]] <- data.frame(var = v, sensor = "TM0", from_year = 1982, to_year = 1998, delta = delta[1],
                                         delta_sd = se[1], extra_sd = diff(range(f$est)), n_pairs = 0, version = version)
}
out <- do.call(rbind, rows)
out$delta <- round(out$delta, 5); out$delta_sd <- round(out$delta_sd, 5); out$extra_sd <- round(out$extra_sd, 5)
print(out, row.names = FALSE)
utils::write.csv(out, out_file, row.names = FALSE)
