# Global prior of the Landsat sensor offsets from the pair cells of many areas
#
# Input: pair_cells.rds written by pair_analyse.R (cells = pair x NDVI-level bin x blue-difference bin, with
# the mean index difference d = sensor A - sensor B, the blue difference db, n pixels, dt, combo, area, year,
# source) and pair_area_results.csv (area coordinates and terrain). Output: a versioned table of prior means
# and standard deviations per index and sensor class relative to OLI (ETM, ETMd, TM), read by
# ruska::sensor_priors(cube) through inst/extdata/sensor_prior_global.csv.
#
# Model, per area x sensor combination x index (pairs with equal weight, robust, standard errors clustered by
# pair):
#   d = a0 + a1 (lv - 0.5) + a2 (lv - 0.5)^2 + c dt + h (db - db0) [+ e1 u + e2 (u^2 - 1/3)] [+ drift (t - 2021.5)]
# u: season position of the pair (-1 .. 1 over the area's 2-98 % pair dates, as ruska's window); the season terms
# where the pairs span the season (10-90 % range of u > 0.8, >= 10 pairs); drift (per year) for late ETM+ only.
# a0 is the offset at NDVI 0.5 in clean air (db0: the blue difference of the two sensors when both scenes
# have low aerosol; ETM+ is bluer than OLI by 0.006 even then). Between areas, per combination and index, a
# DerSimonian-Laird meta-regression of a0 on landscape greenness (lv_med - 0.5) and |latitude| ((|lat| - 60)
# / 10) gives the prior mean for a site and tau (the between-area SD beyond sampling error), which is the
# prior's width together with the SE of the predicted mean and a source term (Allas vs Planetary Computer
# extracts differ by ~0.004 after covariates). a1, a2 and h: random-effects means and tau.
#
# Usage (Rscript, from the ruska source directory):
#   Rscript inst/scripts/pairs/fit_global_prior.R <pair_cells.rds> <pair_area_results.csv> [out.csv] [pair_terrain_coef.csv]

args <- commandArgs(trailingOnly = TRUE)
cells_file <- if (length(args) >= 1) args[1] else "pair_cells.rds"
areas_file <- if (length(args) >= 2) args[2] else "pair_area_results.csv"
out_file <- if (length(args) >= 3) args[3] else "inst/extdata/sensor_prior_global.csv"
terrain_file <- if (length(args) >= 4) args[4] else NA      # pair_terrain_coef.csv of pair_terrain.R

db0 <- c("ETM-OLI8" = 0.006, "ETM-OLI9" = 0.006, "ETMd-OLI8" = 0.006, "ETMd-OLI9" = 0.006,
         "ETM-TM" = -0.004, "ETMd-TM" = -0.004, "OLI8-OLI9" = 0)
haze_abs <- 0.05      # cells whose blue excess over clean air is larger are left out
min_pairs <- 5
source_sd <- 0.004    # Allas vs Planetary Computer, after covariates

cl <- readRDS(cells_file)
cl$combo[cl$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"   # one class in ruska
cl$combo[cl$combo == "ETM-OLI9"] <- "ETM-OLI"
cl$combo[cl$combo == "ETM-OLI8"] <- "ETM-OLI"
db0["ETM-OLI"] <- 0.006
db0["ETMd-OLI"] <- 0.006
cl$dbx <- cl$db - ifelse(cl$combo %in% names(db0), db0[cl$combo], 0)
cl <- cl[abs(cl$dbx) <= haze_abs & is.finite(cl$d), ]
cl$pid <- paste(cl$area, cl$source, cl$pair, sep = "|")

ar <- utils::read.csv(areas_file)
ar <- ar[!duplicated(paste(ar$area, ar$source)), c("area", "source", "lon", "lat", "elev", "slope")]
bad <- is.finite(ar$elev) & (ar$elev > 9000 | (is.finite(ar$slope) & ar$slope > 60))   # dem10 in cm
ar$elev[bad] <- ar$elev[bad] / 100
lvm <- with(cl[cl$var == "ndvi", ], tapply(lv * n, paste(area, source), sum) / tapply(n, paste(area, source), sum))
# season position u per area, as in ruska (-1 .. 1 over the window holding 2-98 % of the observations): from the
# pair dates of the area (southern-hemisphere areas shifted by half a year so that the season does not wrap)
lat_of <- stats::setNames(ar$lat, paste(ar$area, ar$source))
key_as <- paste(cl$area, cl$source)
dd <- (cl$doy + ifelse(is.finite(lat_of[key_as]) & lat_of[key_as] < 0, 182, 0) - 1) %% 365
q <- do.call(rbind, tapply(dd, key_as, function(z) stats::quantile(z, c(0.02, 0.98))))
cl$u <- pmin(pmax(2 * (dd - q[key_as, 1]) / pmax(q[key_as, 2] - q[key_as, 1], 30) - 1, -1.2), 1.2)
cl$t <- cl$year + cl$doy / 365.25 - 2021.5
ar$lv_med <- as.vector(lvm[paste(ar$area, ar$source)])

fit_area <- function(x) {
  np <- length(unique(x$pid))
  if (np < min_pairs) return(NULL)
  wide <- diff(range(x$lv)) >= 0.2 && length(unique(x$lv > 0.5)) == 2
  X <- cbind(a0 = 1, a1 = x$lv - 0.5, a2 = (x$lv - 0.5)^2, c = x$dt, h = x$dbx, s1 = x$u, s2 = x$u^2 - 1 / 3,
             drift = x$t)
  keep <- c("a0", if (wide) c("a1", "a2") else "a1", "c", "h")
  if (diff(stats::quantile(x$u, c(0.1, 0.9))) > 0.8 && length(unique(x$pid)) >= 10) keep <- c(keep, "s1", "s2")
  if (x$combo[1] == "ETMd-OLI" && length(unique(x$year)) >= 3) keep <- c(keep, "drift")
  X <- X[, keep, drop = FALSE]
  w0 <- x$n / as.vector(tapply(x$n, x$pid, sum)[x$pid])
  w <- w0
  for (it in 1:3) {
    A <- crossprod(X * w, X)
    b <- tryCatch(solve(A + diag(1e-9, ncol(X)), crossprod(X * w, x$d)), error = function(e) NULL)
    if (is.null(b)) return(NULL)
    e <- as.vector(x$d - X %*% b)
    if (it == 3) break
    s <- 1.4826 * stats::median(abs(e))
    u <- e / (4 * max(s, 1e-4))
    w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A + diag(1e-9, ncol(X)))
  sc <- rowsum(X * (w * e), x$pid)
  V <- Ai %*% crossprod(sc) %*% Ai * np / max(np - 1, 1)
  co <- stats::setNames(rep(NA_real_, 8), c("a0", "a1", "a2", "c", "h", "s1", "s2", "drift"))
  se <- co
  co[colnames(X)] <- b
  se[colnames(X)] <- sqrt(diag(V))
  data.frame(n_pairs = np, a0 = co[["a0"]], a0_se = se[["a0"]], a1 = co[["a1"]], a1_se = se[["a1"]],
             a2 = co[["a2"]], a2_se = se[["a2"]], h = co[["h"]], h_se = se[["h"]],
             s1 = co[["s1"]], s1_se = se[["s1"]], s2 = co[["s2"]], s2_se = se[["s2"]], drift = co[["drift"]],
             drift_se = se[["drift"]],
             year = stats::median(x$year))
}

keys <- split(seq_len(nrow(cl)), paste(cl$area, cl$source, cl$combo, cl$var, sep = "#"))
res <- lapply(names(keys), function(k) {
  f <- fit_area(cl[keys[[k]], ])
  if (is.null(f)) return(NULL)
  p <- strsplit(k, "#")[[1]]
  cbind(area = p[1], source = p[2], combo = p[3], var = p[4], f)
})
res <- do.call(rbind, res)
res <- merge(res, ar, by = c("area", "source"), all.x = TRUE)

# TM - OLI per area: (ETM - OLI) - (ETM - TM), sampling errors added (different pairs)
mk_tm <- function(v) {
  e <- res[res$combo == "ETM-OLI" & res$var == v, ]
  t <- res[res$combo == "ETM-TM" & res$var == v, ]
  m <- merge(e, t, by = c("area", "source"), suffixes = c("", ".t"))
  if (!nrow(m)) return(NULL)
  out <- m[, names(e)]
  out$combo <- "TM-OLI"
  for (p in c("a0", "a1", "a2", "s1", "s2")) {
    out[[p]] <- m[[p]] - m[[paste0(p, ".t")]]
    out[[paste0(p, "_se")]] <- sqrt(m[[paste0(p, "_se")]]^2 + m[[paste0(p, "_se.t")]]^2)
  }
  out$h <- NA
  out$n_pairs <- pmin(m$n_pairs, m$n_pairs.t)
  out
}
res <- rbind(res, do.call(rbind, lapply(unique(res$var), mk_tm)))

# DerSimonian-Laird meta-regression
meta_reg <- function(y, se, X) {
  ok <- is.finite(y) & is.finite(se) & se > 0 & stats::complete.cases(X)
  y <- y[ok]; se <- se[ok]; X <- X[ok, , drop = FALSE]
  w <- 1 / se^2
  b <- solve(crossprod(X * w, X), crossprod(X * w, y))
  Q <- sum(w * (y - X %*% b)^2)
  P <- diag(w) - (X * w) %*% solve(crossprod(X * w, X), t(X * w))
  tau2 <- max(0, (Q - (length(y) - ncol(X))) / sum(diag(P)))
  w2 <- 1 / (se^2 + tau2)
  V <- solve(crossprod(X * w2, X))
  b2 <- V %*% crossprod(X * w2, y)
  list(coef = as.vector(b2), V = V, tau = sqrt(tau2), k = length(y), names = colnames(X))
}

sens_of <- c("ETM-OLI" = "ETM", "ETMd-OLI" = "ETMd", "TM-OLI" = "TM")
out <- list()
for (v in unique(res$var)) for (cb in names(sens_of)) {
  r <- res[res$var == v & res$combo == cb & res$n_pairs >= min_pairs, ]
  if (nrow(r) < 10) next
  Xo <- cbind(int = 1, lv = r$lv_med - 0.5, lat = (abs(r$lat) - 60) / 10)
  mo <- meta_reg(r$a0, r$a0_se, Xo)
  m1 <- meta_reg(r$a1, r$a1_se, cbind(int = rep(1, nrow(r))))
  m2 <- meta_reg(r$a2, r$a2_se, cbind(int = rep(1, nrow(r))))
  mh <- if (all(is.na(r$h))) NULL else meta_reg(r$h, r$h_se, cbind(int = rep(1, nrow(r))))
  m_s1 <- meta_reg(r$s1, r$s1_se, cbind(int = rep(1, nrow(r))))
  m_s2 <- meta_reg(r$s2, r$s2_se, cbind(int = rep(1, nrow(r))))
  m_dr <- if (sum(is.finite(r$drift)) >= 10) meta_reg(r$drift, r$drift_se, cbind(int = rep(1, nrow(r)))) else NULL
  out[[length(out) + 1]] <- data.frame(
    var = v, sensor = sens_of[[cb]],
    offset = mo$coef[1], offset_lv = mo$coef[2], offset_lat = mo$coef[3],
    v_int = mo$V[1, 1], v_lv = mo$V[2, 2], v_lat = mo$V[3, 3], c_int_lv = mo$V[1, 2], c_int_lat = mo$V[1, 3],
    c_lv_lat = mo$V[2, 3], tau = mo$tau, source_sd = source_sd,
    slope = m1$coef[1], slope_sd = sqrt(m1$V[1, 1] + m1$tau^2),
    curv = m2$coef[1], curv_sd = sqrt(m2$V[1, 1] + m2$tau^2),
    haze = if (is.null(mh)) NA else mh$coef[1], haze_sd = if (is.null(mh)) NA else sqrt(mh$V[1, 1] + mh$tau^2),
    shape1 = m_s1$coef[1], shape1_sd = sqrt(m_s1$V[1, 1] + m_s1$tau^2),
    shape2 = m_s2$coef[1], shape2_sd = sqrt(m_s2$V[1, 1] + m_s2$tau^2), n_shape = m_s1$k,
    drift = if (is.null(m_dr)) 0 else m_dr$coef[1], drift_sd = if (is.null(m_dr)) 0 else sqrt(m_dr$V[1, 1] + m_dr$tau^2),
    blue0 = c(ETM = 0.006, ETMd = 0.006, TM = 0.010)[[sens_of[[cb]]]], n_areas = mo$k, row.names = NULL)
}
out <- do.call(rbind, out)
# blue0: clean-air blue excess over OLI (TM: 0.006 + 0.004, from ETM-TM -0.004), so that a pair of any two
# sensors gets its clean-air blue difference blue0_A - blue0_B. haze of TM: the slope of TM-ETM pairs
for (v in unique(res$var)) {
  r <- res[res$var == v & res$combo == "ETM-TM" & res$n_pairs >= min_pairs, ]
  mh <- meta_reg(r$h, r$h_se, cbind(int = rep(1, nrow(r))))
  out$haze[out$var == v & out$sensor == "TM"] <- mh$coef[1]
  out$haze_sd[out$var == v & out$sensor == "TM"] <- sqrt(mh$V[1, 1] + mh$tau^2)
}
# terrain terms (pair_terrain.R, illumination model): cillum = change of the sensor's offset per unit cos(i)
# (sun incidence on the slope, minus 0.6), from within-scene variation with pair fixed effects; TM via
# (ETM - OLI) - (ETM - TM) per area. Random-effects means, sd = sqrt(SE^2 + tau^2). dci: the index change per
# unit difference of the two scenes' cos(i) (illumination itself, sensor-independent: a nuisance of the pair fit)
out$cillum <- 0; out$cillum_sd <- 0; out$cdark <- 0; out$cdark_sd <- 0; out$dci <- NA; out$dci_sd <- NA
out$ddark <- NA; out$ddark_sd <- NA
out$terrain_areas <- 0L
tver <- ""
if (!is.na(terrain_file) && file.exists(terrain_file)) {
  tc <- utils::read.csv(terrain_file, stringsAsFactors = FALSE)
  tc$combo[tc$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
  tc$combo[tc$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
  tc <- tc[tc$n_pairs >= 8, ]
  bf <- sub("pair_terrain_coef", "pair_terrain_bins", terrain_file)
  bins <- if (bf != terrain_file && file.exists(bf)) utils::read.csv(bf, stringsAsFactors = FALSE) else NULL
  if (!is.null(bins)) {
    bins$combo[bins$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
    bins$combo[bins$combo %in% c("ETMd-OLI8", "ETMd-OLI9")] <- "ETMd-OLI"
    bins <- bins[is.finite(bins$mean) & is.finite(bins$se) & bins$n_pairs >= 3, ]
    # OLI8 and OLI9 bins of one area: separate rows, used as replicates
  }
  agg <- function(r, nm) {        # one value per area (inverse-variance mean over OLI8 / OLI9)
    w <- 1 / r[[paste0(nm, "_se")]]^2
    k <- split(seq_len(nrow(r)), r$area)
    data.frame(area = names(k), y = vapply(k, function(i) sum(w[i] * r[[nm]][i]) / sum(w[i]), 1),
               se = vapply(k, function(i) sqrt(1 / sum(w[i])), 1))
  }
  for (v in unique(out$var)) {
    e <- tc[tc$combo == "ETM-OLI" & tc$var == v & is.finite(tc$ci_se) & tc$ci_se > 0, ]
    t <- tc[tc$combo == "ETM-TM" & tc$var == v & is.finite(tc$ci_se) & tc$ci_se > 0, ]
    d <- tc[tc$combo == "ETMd-OLI" & tc$var == v & is.finite(tc$ci_se) & tc$ci_se > 0, ]
    ea <- if (nrow(e)) agg(e, "ci") else NULL
    ta <- if (nrow(t)) agg(t, "ci") else NULL
    sets <- list(ETM = ea, ETMd = if (nrow(d)) agg(d, "ci") else NULL,
                 TM = if (!is.null(ea) && !is.null(ta)) {
                   m <- merge(ea, ta, by = "area"); data.frame(area = m$area, y = m$y.x - m$y.y, se = sqrt(m$se.x^2 + m$se.y^2))
                 })
    for (sn in names(sets)) {
      a <- sets[[sn]]
      if (is.null(a) || nrow(a) < 5) next
      m <- meta_reg(a$y, a$se, cbind(int = rep(1, nrow(a))))
      i <- out$var == v & out$sensor == sn
      out$cillum[i] <- m$coef[1]; out$cillum_sd[i] <- sqrt(m$V[1, 1] + m$tau^2); out$terrain_areas[i] <- m$k
    }
    # shape: the differences are concentrated in deep shade / low sun (binned partial residuals of the
    # pairs without terrain terms, by cos(i) class: ETM+ - OLI -0.014 / +0.001 / +0.004 / +0.005 at < 0.3 /
    # 0.3-0.5 / 0.5-0.7 / > 0.7). Per area: bin means ~ a + cillum (ci - 0.6) + cdark max(0, 0.3 - ci), class
    # mid-points 0.2 / 0.4 / 0.6 / 0.85 (bins of the sectors as replicates, weights 1 / se^2); TM via
    # (ETM - OLI) - (ETM - TM); random-effects means. Replaces the linear-only cillum where the bins exist.
    # preferred: the within-pair dark term of pair_terrain.R (pair fixed effects, the scenes' illumination
    # difference held: M_shape), per area; the bins (residuals without the dci term) only as a fallback
    # M_shape2 (dark2 / ddark2 / dci2: with the shared deep-shade difference term) preferred over M_shape
    if (!is.null(tc$dark2) && any(is.finite(tc$dark2[tc$var == v]))) {
      tc$dark[tc$var == v] <- tc$dark2[tc$var == v]; tc$dark_se[tc$var == v] <- tc$dark2_se[tc$var == v]
      tc$dci[tc$var == v] <- tc$dci2[tc$var == v]; tc$dci_se[tc$var == v] <- tc$dci2_se[tc$var == v]
      sh <- tc[tc$var == v & is.finite(tc$ddark2) & is.finite(tc$ddark2_se) & tc$ddark2_se > 0, ]
      if (nrow(sh) >= 5) {
        m <- meta_reg(sh$ddark2, sh$ddark2_se, cbind(int = rep(1, nrow(sh))))
        out$ddark[out$var == v] <- m$coef[1]; out$ddark_sd[out$var == v] <- sqrt(m$V[1, 1] + m$tau^2)
      }
    }
    has_dark <- !is.null(tc$dark) && any(is.finite(tc$dark[tc$var == v]))
    if (has_dark) {
      gd <- function(cb) {
        z <- tc[tc$var == v & tc$combo == cb & is.finite(tc$dark) & is.finite(tc$dark_se) & tc$dark_se > 0, ]
        if (!nrow(z)) return(NULL)
        stats::aggregate(cbind(dark = z$dark / z$dark_se^2, w = 1 / z$dark_se^2) ~ area, data = data.frame(area = z$area, dark = z$dark, dark_se = z$dark_se), FUN = sum) -> a
        data.frame(area = a$area, dark = a$dark / a$w, se = sqrt(1 / a$w))
      }
      e <- gd("ETM-OLI"); t <- gd("ETM-TM"); dd <- gd("ETMd-OLI")
      tm <- if (!is.null(e) && !is.null(t)) {
        m <- merge(e, t, by = "area")
        data.frame(area = m$area, dark = m$dark.x - m$dark.y, se = sqrt(m$se.x^2 + m$se.y^2))
      }
      for (sn in c("ETM", "ETMd", "TM")) {
        a <- switch(sn, ETM = e, ETMd = dd, TM = tm)
        if (is.null(a) || nrow(a) < 5) next
        i <- out$var == v & out$sensor == sn
        m2 <- meta_reg(a$dark, a$se, cbind(int = rep(1, nrow(a))))
        out$cdark[i] <- m2$coef[1]; out$cdark_sd[i] <- sqrt(m2$V[1, 1] + m2$tau^2)
      }
    }
    if (!has_dark && !is.null(bins)) {
      bv <- bins[bins$var == v, ]
      fit_shape <- function(cb) {
        r <- bv[bv$combo == cb, ]
        do.call(rbind, lapply(split(r, r$area), function(z) {
          x <- c("<0.3" = 0.2, "0.3-0.5" = 0.4, "0.5-0.7" = 0.6, ">0.7" = 0.85)[z$ciclass]
          if (length(unique(x)) < 3 || !any(x < 0.3)) return(NULL)
          X <- cbind(1, x - 0.6, pmax(0, 0.3 - x))
          w <- 1 / pmax(z$se, 0.002)^2
          A <- crossprod(X * w, X)
          b <- tryCatch(solve(A, crossprod(X * w, z$mean)), error = function(e) NULL)
          if (is.null(b)) return(NULL)
          df <- nrow(X) - 3
          s2 <- if (df > 0) max(1, sum(w * (z$mean - X %*% b)^2) / df) else 1
          V <- solve(A) * s2
          data.frame(area = z$area[1], lin = b[2], lin_se = sqrt(V[2, 2]), dark = b[3], dark_se = sqrt(V[3, 3]))
        }))
      }
      e <- fit_shape("ETM-OLI"); t <- fit_shape("ETM-TM"); dd <- fit_shape("ETMd-OLI")
      tm <- if (!is.null(e) && !is.null(t)) {
        m <- merge(e, t, by = "area")
        data.frame(area = m$area, lin = m$lin.x - m$lin.y, lin_se = sqrt(m$lin_se.x^2 + m$lin_se.y^2),
                   dark = m$dark.x - m$dark.y, dark_se = sqrt(m$dark_se.x^2 + m$dark_se.y^2))
      }
      for (sn in c("ETM", "ETMd", "TM")) {
        a <- switch(sn, ETM = e, ETMd = dd, TM = tm)
        if (is.null(a) || nrow(a) < 5) next
        i <- out$var == v & out$sensor == sn
        m1 <- meta_reg(a$lin, a$lin_se, cbind(int = rep(1, nrow(a))))
        m2 <- meta_reg(a$dark, a$dark_se, cbind(int = rep(1, nrow(a))))
        out$cillum[i] <- m1$coef[1]; out$cillum_sd[i] <- sqrt(m1$V[1, 1] + m1$tau^2)
        out$cdark[i] <- m2$coef[1]; out$cdark_sd[i] <- sqrt(m2$V[1, 1] + m2$tau^2)
        out$terrain_areas[i] <- m1$k
      }
    }
    all <- tc[tc$var == v & tc$combo %in% c("ETM-OLI", "ETMd-OLI", "ETM-TM", "OLI8-OLI9") & is.finite(tc$dci_se) & tc$dci_se > 0, ]
    if (nrow(all) >= 5) {
      m <- meta_reg(all$dci, all$dci_se, cbind(int = rep(1, nrow(all))))
      out$dci[out$var == v] <- m$coef[1]; out$dci_sd[out$var == v] <- sqrt(m$V[1, 1] + m$tau^2)
    }
  }
  tver <- paste0("+terrain", length(unique(tc$area)))
}
out$version <- paste0("pairs808-2026-12-13c", tver)
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, out_file, row.names = FALSE)
utils::write.csv(res, file.path(dirname(cells_file), "prior_area_fits.csv"), row.names = FALSE)
print(out[, c("var", "sensor", "offset", "offset_lv", "offset_lat", "tau", "slope", "slope_sd", "curv", "curv_sd",
              "haze", "haze_sd", "shape1", "shape1_sd", "shape2", "shape2_sd", "drift", "drift_sd", "n_areas")], digits = 3)

# late ETM+ by year (documentation; ruska has one ETMd class)
e <- res[res$combo == "ETMd-OLI" & res$var == "ndvi", ]
print(sapply(split(e, e$year), function(r) c(mean = stats::weighted.mean(r$a0, 1 / r$a0_se^2), n = nrow(r))), digits = 3)
