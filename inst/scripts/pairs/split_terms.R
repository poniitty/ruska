# Which terms of the sensor correction differ between areas, and how much a site's own pairs may move them.
#
# For every area x sensor combination with enough pairs, the pairs are split at random into two halves; in each
# half the area's departures from the global model (pooled within-area terms) are fitted as an area-specific
# offset, greenness slope, curvature and season shape. Across areas, the covariance of the two halves'
# estimates is the true between-area variance of a term (the halves' noise is independent); the variance of
# their difference gives the noise per pair. From these, a term's empirical-Bayes weight for an area with n
# pairs is tau^2 / (tau^2 + s^2 / n). The strategies are then compared by predicting the other half's pairs.
#
# Usage: Rscript inst/scripts/pairs/split_terms.R <pair_cells.rds> <pair_area_results.csv> <global prior csv> <out dir>

args <- commandArgs(trailingOnly = TRUE)
cl <- readRDS(args[1]); ar <- utils::read.csv(args[2]); gp <- utils::read.csv(args[3]); out <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

cl$combo[cl$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
cl$combo[cl$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
db0 <- c("ETM-OLI" = 0.006, "ETMd-OLI" = 0.006, "ETM-TM" = -0.004, "OLI8-OLI9" = 0)
cl <- cl[cl$combo %in% names(db0) & is.finite(cl$d) & is.finite(cl$db) & is.finite(cl$dsun), ]
cl$dbx <- cl$db - db0[cl$combo]
cl <- cl[abs(cl$dbx) <= 0.05, ]
cl$key <- paste(cl$area, cl$source)
cl$pid <- paste(cl$key, cl$pair, sep = "|")
ar$key <- paste(ar$area, ar$source)
ar <- ar[!duplicated(ar$key), ]
lat_of <- stats::setNames(ar$lat, ar$key)
dd <- (cl$doy + ifelse(is.finite(lat_of[cl$key]) & lat_of[cl$key] < 0, 182, 0) - 1) %% 365
q <- do.call(rbind, tapply(dd, cl$key, function(z) stats::quantile(z, c(0.02, 0.98))))
cl$u <- pmin(pmax(2 * (dd - q[cl$key, 1]) / pmax(q[cl$key, 2] - q[cl$key, 1], 30) - 1, -1.2), 1.2)
cl$ls <- pmax(0, 30 - cl$sun) / 10

# pooled within-area terms (as fit_global_model.R): area intercepts absorbed, pairs weighted equally
pooled <- function(z, terms) {
  X <- cbind(a1 = z$lv - 0.5, a2 = (z$lv - 0.5)^2, h = z$dbx, c = z$dt, e1 = z$u, e2 = z$u^2 - 1 / 3, ls = z$ls)[, terms, drop = FALSE]
  w <- z$n / stats::ave(z$n, z$pid, FUN = sum); g <- z$key
  dm <- function(v) { m <- rowsum(v * w, g) / as.vector(rowsum(w, g)); v - m[g, , drop = FALSE] }
  Xd <- dm(X); yd <- dm(matrix(z$d))[, 1]
  b <- solve(crossprod(Xd * w, Xd) + diag(1e-10, ncol(X)), crossprod(Xd * w, yd))[, 1]
  list(b = b, r = z$d - drop(X %*% b))
}

# an area's own terms in one set of pairs: offset, slope, curvature, season shape (robust, pairs equal)
area_fit <- function(z, r, lc, uc) {
  X <- cbind(off = 1, a1 = z$lv - lc, a2 = (z$lv - lc)^2, e2 = z$u^2 - 1 / 3 - uc)
  w0 <- z$n / stats::ave(z$n, z$pid, FUN = sum); w <- w0
  for (it in 1:3) {
    A <- crossprod(X * w, X) + diag(c(0, 1e-6, 1e-6, 1e-6))
    b <- solve(A, crossprod(X * w, r))[, 1]
    e <- r - drop(X %*% b); if (it == 3) break
    s <- 1.4826 * stats::median(abs(e)); u <- e / (4 * s); w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  b
}

res <- list(); terms_out <- list(); pred_out <- list()
for (v in intersect(c("ndvi", "nirv", "ndmi", "savi", "evi2"), unique(cl$var))) {
  g <- gp[gp$var == v, ][1, ]
  for (cb in c("ETM-OLI", "ETMd-OLI", "ETM-TM", "OLI8-OLI9")) {
    z <- cl[cl$var == v & cl$combo == cb, ]
    if (!nrow(z)) next
    z$d <- z$d - (g$dsun * z$dsun / 10 + g$dsun_lev * z$dsun / 10 * (z$lv - 0.5))   # global timing term
    tt <- c("a1", "a2", "h", "c", "e1", "e2", if (v %in% c("ndvi", "savi", "evi2")) "ls")
    p <- pooled(z, tt)
    z$r <- p$r
    np <- tapply(z$pid, z$key, function(x) length(unique(x)))
    keys <- names(np)[np >= 10]
    rows <- list()
    for (k in keys) {
      zk <- z[z$key == k, ]
      pids <- unique(zk$pid)
      lc <- stats::weighted.mean(zk$lv, zk$n); uc <- stats::weighted.mean(zk$u^2 - 1 / 3, zk$n)
      for (rep in 1:3) {
        h <- sample(rep(1:2, length.out = length(pids))); names(h) <- pids
        hA <- h[zk$pid] == 1
        bA <- tryCatch(area_fit(zk[hA, ], zk$r[hA], lc, uc), error = function(e) rep(NA, 4))
        bB <- tryCatch(area_fit(zk[!hA, ], zk$r[!hA], lc, uc), error = function(e) rep(NA, 4))
        # pair means of half B (prediction target) and their mean level / season position
        pmB <- tapply(zk$r[!hA] * zk$n[!hA], zk$pid[!hA], sum) / tapply(zk$n[!hA], zk$pid[!hA], sum)
        lvB <- tapply(zk$lv[!hA] * zk$n[!hA], zk$pid[!hA], sum) / tapply(zk$n[!hA], zk$pid[!hA], sum)
        uB <- tapply((zk$u[!hA]^2 - 1 / 3 - uc) * zk$n[!hA], zk$pid[!hA], sum) / tapply(zk$n[!hA], zk$pid[!hA], sum)
        rows[[length(rows) + 1]] <- data.frame(key = k, rep = rep, n_half = sum(h == 1), n_halfB = sum(h == 2),
          offA = bA[1], a1A = bA[2], a2A = bA[3], e2A = bA[4], offB = bB[1], a1B = bB[2], a2B = bB[3], e2B = bB[4],
          lv_sd = stats::sd(zk$lv[hA]), lc = lc)
        pred_out[[length(pred_out) + 1]] <- data.frame(var = v, combo = cb, key = k, rep = rep, n_half = sum(h == 1),
          y = as.vector(pmB), lv = as.vector(lvB) - lc, u2 = as.vector(uB), lc = lc, offA = bA[1], a1A = bA[2], a2A = bA[3], e2A = bA[4])
      }
    }
    if (!length(rows)) next
    r <- do.call(rbind, rows)
    r <- r[stats::complete.cases(r), ]
    # between-area variance = covariance of the halves; noise per pair from the halves' difference
    tm <- c("off", "a1", "a2", "e2")
    tab <- do.call(rbind, lapply(tm, function(t) {
      a <- r[[paste0(t, "A")]]; b <- r[[paste0(t, "B")]]
      ok <- is.finite(a) & is.finite(b)
      # robust: tau^2 = (var(a + b) - var(a - b)) / 4 with MAD-based variances (single areas with a few odd
      # pairs otherwise dominate the covariance); the placebo combination checks the estimator (true tau 0)
      cv <- (stats::mad(a[ok] + b[ok])^2 - stats::mad(a[ok] - b[ok])^2) / 4
      s2 <- stats::median(((a - b)^2 / 2 * r$n_half)[ok]) / 0.4549   # median of chi2_1 = 0.455: noise var x pairs
      data.frame(var = v, combo = cb, term = t, areas = length(unique(r$key[ok])), tau = sqrt(max(cv, 0)),
                 cov = cv, s_pair = sqrt(s2), w_20 = max(cv, 0) / (max(cv, 0) + s2 / 20), w_40 = max(cv, 0) / (max(cv, 0) + s2 / 40),
                 global = if (t == "off") NA else unname(p$b[c(a1 = "a1", a2 = "a2", e2 = "e2")[t]]))
    }))
    terms_out[[paste(v, cb)]] <- tab
    message(v, " ", cb); print(tab, digits = 3)
  }
}
terms <- do.call(rbind, terms_out)
utils::write.csv(terms, file.path(out, "split_terms.csv"), row.names = FALSE)

# prediction of the other half's pair means by strategy: global (area offset 0 = the pooled global prediction
# without its area intercept is not available here, so the baseline is the mean offset over areas), offset only
# (shrunk), all four terms shrunk with their own weights, all four unshrunk
pr <- do.call(rbind, pred_out)
saveRDS(list(pr = pr, terms = terms), file.path(out, "split_pred_data.rds"))
pr <- pr[stats::complete.cases(pr), ]
ev <- list()
for (k in unique(paste(pr$var, pr$combo))) {
  x <- pr[paste(pr$var, pr$combo) == k, ]
  tb <- terms[paste(terms$var, terms$combo) == k, ]
  ts <- stats::setNames(tb$tau, tb$term); ss <- stats::setNames(tb$s_pair, tb$term)
  wt <- function(t) ts[t]^2 / (ts[t]^2 + ss[t]^2 / x$n_half)
  fm <- stats::lm(offA ~ lc + I(lc^2), data = x[!duplicated(paste(x$key, x$rep)), ])
  m0 <- stats::predict(fm, newdata = x)
  X <- cbind(1, x$lv, x$lv^2, x$u2)
  B <- cbind(x$offA, x$a1A, x$a2A, x$e2A)
  p_glob <- m0
  p_off <- m0 + wt("off") * (x$offA - m0)
  p_offraw <- x$offA                     # offset unshrunk, others global
  shr <- cbind(m0 + wt("off") * (x$offA - m0), wt("a1") * x$a1A, wt("a2") * x$a2A, wt("e2") * x$e2A)
  p_all_shr <- rowSums(X * shr)
  p_all_raw <- rowSums(X * B)
  rm <- function(p) sqrt(stats::median((x$y - p)^2))
  ev[[k]] <- data.frame(var = x$var[1], combo = x$combo[1], areas = length(unique(x$key)),
    global = rm(p_glob), offset_shrunk = rm(p_off), offset_raw = rm(p_offraw), all_shrunk = rm(p_all_shr), all_raw = rm(p_all_raw))
}
ev <- do.call(rbind, ev)
utils::write.csv(ev, file.path(out, "split_predict.csv"), row.names = FALSE)
print(ev, digits = 4)
