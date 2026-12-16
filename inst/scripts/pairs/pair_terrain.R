# pair_terrain.R: does the Landsat sensor difference depend on terrain, illumination or view direction?
#
# Reads the same pair files as pair_analyse.R (pair_extract.R from Allas, pair_sample.R from the Planetary
# Computer: both hold per pixel elevation, slope, aspect and the band values of the two scenes, and per scene
# the sun elevation, sun azimuth and WRS path) and fits, per area x sensor combination x index, the pixel
# differences d = index(first) - index(second) with pair fixed effects (everything a pair shares: its
# atmosphere, date, phenology of the day, the scene-wide offset), so that only within-scene variation of the
# terrain and illumination identifies the terrain terms:
#
#   M_aspect: d = pair + a1 lv + a2 lv^2 + h db + b_pole pole + b_east east + b_steep steep
#                 + dt x (pole, east)
#   M_illum:  d = pair + a1 lv + a2 lv^2 + h db + g_ci (ci - 0.6) + k_dci (ci_A - ci_B) + q_dcv (cv_A - cv_B)
#                 + s_shade shade + dt x (pole, east)
#   M_shape:  as M_illum without view and shade, with dark = mean over the scenes of max(0, 0.3 - ci): the
#             sensor differences are concentrated in deep shade / low sun (808 areas, binned residuals)
#   M_shape2: + ddark = max(0, 0.3 - ci_a) - max(0, 0.3 - ci_b) (shared physics); columns dark2, ddark2, dci2
#
#   lv     NDVI level (mean of the two scenes)          db     blue difference minus the clean-air value
#   pole   sin(slope) cos(aspect from the pole)          east   sin(slope) sin(aspect)
#          (north-facing in the north, south-facing in the south; +1 = vertical pole-facing wall)
#   steep  sin(slope)
#   ci_X   cos of the sun's incidence angle on the slope in scene X; ci = mean of the two
#   cv_X   cos of the view angle on the slope in scene X: the sensor looks from the west for the scene on the
#          western (higher-numbered) path of an adjacent-path pair and from the east for the other, 6 degrees
#          off nadir (nominal: the true cross-track angle is not in the files), perpendicular to the ground
#          track (heading 180 + asin(cos 98.2 deg / cos lat))
#   shade  both scenes with ci < 0.2 (mostly diffuse light)
#   dt     days between the scenes (phenology of the days differs between slopes)
#
# b_pole is the quantity that matters for north-south trend contrasts: how much the sensor difference differs
# between a pole-facing and an equator-facing slope at the same greenness. A difference delta between slopes
# becomes an artificial difference of their trends of about delta x the change of the sensor's share per
# decade (about 0.3-0.5 for TM / ETM+ -> OLI over 1984-2026). g_ci and s_shade ask whether the offset depends on
# illumination itself (diffuse light, dark-target atmospheric correction, the 8-bit TM in shade), k_dci and
# q_dcv whether the two scenes' different sun and view on the slope matter.
#
# Also per area x combination x index: binned partial residuals (d minus the fitted level / haze / pair terms)
# by aspect sector (pole, east, equator, west on slopes > 15 deg; flat) x illumination class, with their
# robust spread (noisier differences in shade point to the 8-bit TM / low signal).
#
# Usage (RStudio on Roihu; the pair files in one folder):
#   source("pair_terrain.R")
#   tr <- terrain_pairs("pairs", workers = 8)     # ~seconds per area
#   tb <- terrain_between(tr)                       # random-effects means and meta-regressions over areas
# Writes into the folder: pair_terrain_coef.csv, pair_terrain_bins.csv, pair_terrain_between.csv,
# pair_terrain_between.txt. Send me those (small).

pt_db0 <- c("ETM-OLI8" = 0.006, "ETM-OLI9" = 0.006, "ETMd-OLI8" = 0.006, "ETMd-OLI9" = 0.006,
            "ETM-TM" = -0.004, "ETMd-TM" = -0.004, "OLI8-OLI9" = 0)
pt_vars <- c("ndvi", "nirv", "ndmi", "savi", "evi2")

pt_plan <- function(workers) {
  if (requireNamespace("ruska", quietly = TRUE)) return(ruska:::set_workers(workers))
  envs <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
            OMP_PROC_BIND = "false", KMP_AFFINITY = "disabled")
  future::plan(future::multisession, workers = workers, rscript_envs = envs)
  function() future::plan(future::sequential)
}
pt_worker_init <- function() {
  if (requireNamespace("ruska", quietly = TRUE)) try(ruska:::worker_setup(), silent = TRUE)
  invisible(NULL)
}

pt_refl <- function(px, side, scale) {
  g <- function(b) px[[paste0(side, "_", b)]] * scale[["mult"]] + scale[["add"]]
  out <- list(blue = g("blue"), red = g("red"), nir = g("nir"), swir1 = g("swir1"))
  out$ndvi <- (out$nir - out$red) / (out$nir + out$red)
  out$nirv <- out$ndvi * out$nir
  out$ndmi <- (out$nir - out$swir1) / (out$nir + out$swir1)
  out$savi <- 1.5 * (out$nir - out$red) / (out$nir + out$red + 0.5)
  out$evi2 <- 2.5 * (out$nir - out$red) / (out$nir + 2.4 * out$red + 1)
  out
}

# cos of the incidence angle of a direction (zenith z, azimuth az; degrees) on a slope (degrees)
pt_cosi <- function(z, az, slope, aspect) {
  r <- pi / 180
  cos(z * r) * cos(slope * r) + sin(z * r) * sin(slope * r) * cos((az - aspect) * r)
}

# weighted least squares with pair fixed effects (within transformation), biweight, SEs clustered by pair
pt_fit <- function(y, X, w0, g) {
  keep <- stats::complete.cases(X) & is.finite(y)
  y <- y[keep]; X <- X[keep, , drop = FALSE]; w0 <- w0[keep]; g <- g[keep]
  if (length(unique(g)) < 5) return(NULL)
  dm <- function(v, w) v - (rowsum(v * w, g)[as.character(g), , drop = FALSE] / rowsum(w, g)[as.character(g), 1])
  sdx <- apply(X, 2, stats::sd)
  X <- X[, sdx > 1e-9, drop = FALSE]
  w <- w0
  for (it in 1:3) {
    Xd <- dm(X, w); yd <- dm(matrix(y), w)[, 1]
    A <- crossprod(Xd * w, Xd)
    b <- tryCatch(solve(A + diag(1e-9, ncol(Xd)), crossprod(Xd * w, yd))[, 1], error = function(e) NULL)
    if (is.null(b)) return(NULL)
    e <- yd - drop(Xd %*% b)
    if (it == 3) break
    s <- max(1.4826 * stats::median(abs(e)), 1e-4)
    u <- e / (4 * s)
    w <- w0 * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  Ai <- solve(A + diag(1e-9, ncol(Xd)))
  sc <- rowsum(Xd * (w * e), g)
  ng <- nrow(sc)
  V <- Ai %*% crossprod(sc) %*% Ai * ng / max(ng - 1, 1)
  list(coef = b, se = sqrt(diag(V)), names = colnames(Xd), n_pairs = ng, n_pix = length(y), resid = e,
       keep = keep, w = w)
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

terrain_area <- function(f, haze_abs = 0.05, min_pairs = 5, min_pix = 2000, vza = 6, tiers = "T1") {
  x <- keep_tier_pairs(readRDS(f), tiers)
  if (is.null(x$pix) || !nrow(x$pix) || is.null(x$pix$slope)) return(NULL)
  scale <- if (!is.null(x$dn_scale)) x$dn_scale else c(mult = 2.75e-5, add = -0.2)
  lat <- unname(x$lonlat[2])
  p <- x$pairs[x$pairs$n_sampled > 0 & !is.na(x$pairs$n_sampled), ]
  if (!nrow(p)) return(NULL)
  sc <- x$scenes
  px <- x$pix[x$pix$pair %in% p$pair & is.finite(x$pix$slope) & is.finite(x$pix$aspect), ]
  if (nrow(px) < min_pix) return(NULL)
  mp <- match(px$pair, p$pair)
  ia <- match(p$file_a[mp], sc$file); ib <- match(p$file_b[mp], sc$file)
  za <- 90 - sc$sun_elev[ia]; zb <- 90 - sc$sun_elev[ib]
  ci_a <- pt_cosi(za, sc$sun_az[ia], px$slope, px$aspect)
  ci_b <- pt_cosi(zb, sc$sun_az[ib], px$slope, px$aspect)
  # view direction: adjacent paths (path numbers grow westwards; 233 and 1 are neighbours)
  dpath <- ((sc$path[ia] - sc$path[ib] + 116) %% 233) - 116
  head <- 180 + asin(pmax(-1, pmin(1, -cos(98.2 * pi / 180) / cos(lat * pi / 180)))) * 180 / pi
  az_w <- (head + 90) %% 360; az_e <- (head - 90) %% 360          # pixel -> sensor on the western / eastern track
  vaz_a <- ifelse(dpath > 0, az_w, ifelse(dpath < 0, az_e, NA))
  vaz_b <- ifelse(dpath > 0, az_e, ifelse(dpath < 0, az_w, NA))
  cv_a <- ifelse(is.na(vaz_a), cos(vza * pi / 180), pt_cosi(vza, vaz_a, px$slope, px$aspect))
  cv_b <- ifelse(is.na(vaz_b), cos(vza * pi / 180), pt_cosi(vza, vaz_b, px$slope, px$aspect))
  r <- pi / 180
  asp_pole <- if (lat >= 0) px$aspect else (px$aspect + 180) %% 360
  pole <- sin(px$slope * r) * cos(asp_pole * r)
  east <- sin(px$slope * r) * sin(px$aspect * r)
  steep <- sin(px$slope * r)
  A <- pt_refl(px, "a", scale); B <- pt_refl(px, "b", scale)
  combo <- p$combo[mp]
  db <- A$blue - B$blue - ifelse(combo %in% names(pt_db0), pt_db0[combo], 0)
  dt <- as.numeric(as.Date(p$date_a[mp]) - as.Date(p$date_b[mp]))
  lv <- (A$ndvi + B$ndvi) / 2
  ci <- (ci_a + ci_b) / 2
  shade <- as.numeric(ci_a < 0.2 & ci_b < 0.2)
  ok <- is.finite(db) & abs(db) <= haze_abs & is.finite(lv) & lv > -0.1 & lv < 1
  sector <- ifelse(px$slope < 15, "flat", c("pole", "east", "equator", "west")[
    1 + floor(((asp_pole + 45) %% 360) / 90)])
  # east / west follow the true aspect also in the south
  sector[sector %in% c("east", "west") & lat < 0] <- ifelse(sector[sector %in% c("east", "west") & lat < 0] == "east", "west", "east")
  ciclass <- cut(ci, c(-1, 0.3, 0.5, 0.7, 1.01), labels = c("<0.3", "0.3-0.5", "0.5-0.7", ">0.7"))
  coefs <- list(); bins <- list()
  for (cb in unique(combo)) {
    j <- which(combo == cb & ok)
    if (length(unique(px$pair[j])) < min_pairs || length(j) < min_pix) next
    g <- px$pair[j]
    w0 <- 1 / as.vector(table(g)[as.character(g)])
    for (v in pt_vars) {
      y <- A[[v]][j] - B[[v]][j]
      base <- cbind(lv = lv[j] - 0.5, lv2 = (lv[j] - 0.5)^2, haze = db[j],
                    dt_pole = dt[j] * pole[j], dt_east = dt[j] * east[j])
      m0 <- pt_fit(y, base, w0, g)
      ma <- pt_fit(y, cbind(base, pole = pole[j], east = east[j], steep = steep[j]), w0, g)
      # sensor terms of each scene's own illumination: linear and deep shade (max(0, 0.3 - ci)), first minus second
      mi <- pt_fit(y, cbind(base, ci = ci[j] - 0.6, dci = ci_a[j] - ci_b[j], dcv = cv_a[j] - cv_b[j],
                            shade = shade[j]), w0, g)
      ha <- pmax(0, 0.3 - ci_a[j]); hb <- pmax(0, 0.3 - ci_b[j])
      ms <- pt_fit(y, cbind(base, ci = ci[j] - 0.6, dci = ci_a[j] - ci_b[j], dark = (ha + hb) / 2), w0, g)
      # M_shape2: + the deep-shade difference between the two scenes (ddark, the non-linear counterpart of
      # dci: illumination physics shared by all sensors, identified by the placebo too); without it a sensor
      # that flies at another time of day gets part of the physics in its own dark term
      ms2 <- pt_fit(y, cbind(base, ci = ci[j] - 0.6, dci = ci_a[j] - ci_b[j], dark = (ha + hb) / 2,
                             ddark = ha - hb), w0, g)
      if (is.null(m0) || is.null(ma) || is.null(mi)) next
      get <- function(m, nm) if (nm %in% m$names) c(m$coef[[nm]], m$se[[match(nm, m$names)]]) else c(NA, NA)
      row <- data.frame(area = x$area, source = if (is.null(x$settings$source)) "allas" else x$settings$source,
                        lon = x$lonlat[1], lat = lat, combo = cb, var = v, n_pairs = ma$n_pairs, n_pix = ma$n_pix,
                        slope_med = stats::median(px$slope[j]), steep_share = mean(px$slope[j] > 20),
                        relief = diff(stats::quantile(px$elev[j], c(0.05, 0.95), na.rm = TRUE)),
                        sun_med = stats::median(90 - c(za[j], zb[j])), shade_share = mean(shade[j]),
                        adjacent_share = mean(dpath[j] != 0), row.names = NULL)
      for (nm in c("pole", "east", "steep")) { z <- get(ma, nm); row[[nm]] <- z[1]; row[[paste0(nm, "_se")]] <- z[2] }
      for (nm in c("ci", "dci", "dcv", "shade")) { z <- get(mi, nm); row[[nm]] <- z[1]; row[[paste0(nm, "_se")]] <- z[2] }
      z <- if (is.null(ms)) c(NA, NA) else get(ms, "dark"); row$dark <- z[1]; row$dark_se <- z[2]
      for (nm in c("dark", "ddark", "dci")) {
        z <- if (is.null(ms2)) c(NA, NA) else get(ms2, nm)
        row[[paste0(nm, "2")]] <- z[1]; row[[paste0(nm, "2_se")]] <- z[2]
      }
      coefs[[length(coefs) + 1]] <- row
      # partial residuals of the base model by aspect sector x illumination class
      e <- m0$resid
      kk <- j[m0$keep]
      bb <- data.frame(sector = sector[kk], ciclass = ciclass[kk], e = e, w = w0[m0$keep], pair = g[m0$keep])
      bb <- bb[!is.na(bb$ciclass), ]
      for (s in unique(bb$sector)) for (cc in levels(bb$ciclass)) {
        z <- bb[bb$sector == s & bb$ciclass == cc, ]
        if (nrow(z) < 30 || length(unique(z$pair)) < 3) next
        pm <- tapply(z$e * z$w, z$pair, sum) / tapply(z$w, z$pair, sum)       # per pair, then over pairs
        bins[[length(bins) + 1]] <- data.frame(area = x$area, combo = cb, var = v, sector = s, ciclass = cc,
          mean = mean(pm), se = stats::sd(pm) / sqrt(length(pm)), n_pairs = length(pm), n_pix = nrow(z),
          spread = 1.4826 * stats::median(abs(z$e - stats::median(z$e))))
      }
    }
  }
  list(coef = if (length(coefs)) do.call(rbind, coefs), bins = if (length(bins)) do.call(rbind, bins))
}

terrain_pairs <- function(dir = "pairs", workers = 1, ...) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  files <- files[!grepl("^pair_", basename(files))]
  message(length(files), " pair files")
  t0 <- Sys.time()
  one <- function(f, ...) tryCatch(terrain_area(f, ...), error = function(e) { message(basename(f), ": ", conditionMessage(e)); NULL })
  if (workers > 1) {
    restore <- pt_plan(workers)
    on.exit(restore(), add = TRUE)
    out <- future.apply::future_lapply(files, function(f, ...) { pt_worker_init(); one(f, ...) }, ...,
                                       future.seed = TRUE, future.chunk.size = 1)
  } else out <- lapply(files, one, ...)
  coef <- do.call(rbind, lapply(out, `[[`, "coef"))
  bins <- do.call(rbind, lapply(out, `[[`, "bins"))
  utils::write.csv(coef, file.path(dir, "pair_terrain_coef.csv"), row.names = FALSE)
  utils::write.csv(bins, file.path(dir, "pair_terrain_bins.csv"), row.names = FALSE)
  message(sprintf("%d areas with results, %.1f min", length(unique(coef$area)),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(list(coef = coef, bins = bins, dir = dir))
}

# DerSimonian-Laird random-effects mean (and meta-regression on |lat| and relief)
pt_meta <- function(y, se, X = NULL) {
  ok <- is.finite(y) & is.finite(se) & se > 0
  if (!is.null(X)) ok <- ok & stats::complete.cases(X)
  if (sum(ok) < 5) return(NULL)
  y <- y[ok]; se <- se[ok]
  X <- if (is.null(X)) matrix(1, length(y), 1, dimnames = list(NULL, "int")) else cbind(int = 1, X[ok, , drop = FALSE])
  w <- 1 / se^2
  b <- solve(crossprod(X * w, X), crossprod(X * w, y))
  Q <- sum(w * (y - X %*% b)^2)
  P <- diag(w) - (X * w) %*% solve(crossprod(X * w, X), t(X * w))
  tau2 <- max(0, (Q - (length(y) - ncol(X))) / sum(diag(P)))
  w2 <- 1 / (se^2 + tau2)
  V <- solve(crossprod(X * w2, X))
  list(coef = drop(V %*% crossprod(X * w2, y)), se = sqrt(diag(V)), tau = sqrt(tau2), k = length(y))
}

terrain_between <- function(tr, min_pairs = 8) {
  co <- tr$coef
  co <- co[co$n_pairs >= min_pairs, ]
  rows <- list()
  for (cb in unique(co$combo)) for (v in unique(co$var)) {
    r <- co[co$combo == cb & co$var == v, ]
    for (nm in c("pole", "east", "steep", "ci", "dci", "dcv", "shade", "dark", "dark2", "ddark2", "dci2")) {
      if (is.null(r[[nm]])) next
      m <- pt_meta(r[[nm]], r[[paste0(nm, "_se")]])
      if (is.null(m)) next
      mr <- pt_meta(r[[nm]], r[[paste0(nm, "_se")]], cbind(lat10 = (abs(r$lat) - 50) / 10, relief_km = r$relief / 1000))
      rows[[length(rows) + 1]] <- data.frame(combo = cb, var = v, term = nm, mean = m$coef[1], se = m$se[1],
        z = m$coef[1] / m$se[1], tau = m$tau, k = m$k,
        per_10deg_lat = if (is.null(mr)) NA else mr$coef[2], per_10deg_lat_se = if (is.null(mr)) NA else mr$se[2],
        per_km_relief = if (is.null(mr)) NA else mr$coef[3], per_km_relief_se = if (is.null(mr)) NA else mr$se[3])
    }
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(tr$dir, "pair_terrain_between.csv"), row.names = FALSE)
  # what a pole-facing slope difference would mean for trends: delta between a 30-degree pole- and
  # equator-facing slope (2 x sin 30 x b_pole) x a sensor-share change of 0.4 per decade
  txt <- c("Terrain dependence of the Landsat sensor differences (d = first - second sensor)",
           "pole: per unit sin(slope) cos(aspect from the pole); 30-deg pole vs equator slope = 2 x 0.5 x coefficient",
           "")
  for (i in seq_len(nrow(out))) {
    o <- out[i, ]
    extra <- if (o$term == "pole") sprintf("   -> 30-deg pole - equator difference %.4f, trend artefact ~%.4f / decade at share change 0.4",
                                            o$mean, 0.4 * o$mean) else ""
    txt <- c(txt, sprintf("%-10s %-5s %-6s mean %8.4f (SE %.4f, z %5.1f) tau %.4f  k %d%s", o$combo, o$var, o$term,
                          o$mean, o$se, o$z, o$tau, o$k, extra))
  }
  writeLines(txt, file.path(tr$dir, "pair_terrain_between.txt"))
  cat(txt, sep = "\n")
  invisible(out)
}


# ---------------------------------------------------------------------------------------------------------
# Transfer tests (2026-12-13): does a deep-shade sensor term estimated from one set of pairs predict the
# deep-shade contrast in other pairs, above all in pairs whose two scenes are lit differently (late ETM+ ~1 h
# earlier, 2-3 day pairs)? That is the situation of the time series, where the two sensors observe on
# different dates. Per area x combination x index, `n_split` random halves of the pairs: M_shape2 and a model
# without the deep-shade terms (base + ci + dci) are fitted on one half; on the other half the within-pair
# residual contrast deep shade (cos i < 0.3) minus sunlit (cos i > 0.5) is computed per pair. A model that
# transfers leaves contrasts ~0; the model without deep-shade terms leaves the sensor's deep-shade difference.
# Pairs are classed by lighting difference: |mean (cos i_a - cos i_b)| of their deep-shade pixels < 0.05
# ("same") or >= 0.05 ("different").
#   source("pair_terrain.R"); tt <- transfer_pairs("pairs", workers = 8); transfer_summary(tt)
# Writes pair_transfer.csv (per area x combo x var x split x lighting class) and pair_transfer_summary.csv.

pt_prep <- function(f, haze_abs = 0.05, min_pix = 2000, vza = 6, tiers = "T1") {
  x <- keep_tier_pairs(readRDS(f), tiers)
  if (is.null(x$pix) || !nrow(x$pix) || is.null(x$pix$slope)) return(NULL)
  scale <- if (!is.null(x$dn_scale)) x$dn_scale else c(mult = 2.75e-5, add = -0.2)
  lat <- unname(x$lonlat[2])
  p <- x$pairs[x$pairs$n_sampled > 0 & !is.na(x$pairs$n_sampled), ]
  if (!nrow(p)) return(NULL)
  sc <- x$scenes
  px <- x$pix[x$pix$pair %in% p$pair & is.finite(x$pix$slope) & is.finite(x$pix$aspect), ]
  if (nrow(px) < min_pix) return(NULL)
  mp <- match(px$pair, p$pair)
  ia <- match(p$file_a[mp], sc$file); ib <- match(p$file_b[mp], sc$file)
  za <- 90 - sc$sun_elev[ia]; zb <- 90 - sc$sun_elev[ib]
  ci_a <- pt_cosi(za, sc$sun_az[ia], px$slope, px$aspect)
  ci_b <- pt_cosi(zb, sc$sun_az[ib], px$slope, px$aspect)
  # view direction: adjacent paths (path numbers grow westwards; 233 and 1 are neighbours)
  dpath <- ((sc$path[ia] - sc$path[ib] + 116) %% 233) - 116
  head <- 180 + asin(pmax(-1, pmin(1, -cos(98.2 * pi / 180) / cos(lat * pi / 180)))) * 180 / pi
  az_w <- (head + 90) %% 360; az_e <- (head - 90) %% 360          # pixel -> sensor on the western / eastern track
  vaz_a <- ifelse(dpath > 0, az_w, ifelse(dpath < 0, az_e, NA))
  vaz_b <- ifelse(dpath > 0, az_e, ifelse(dpath < 0, az_w, NA))
  cv_a <- ifelse(is.na(vaz_a), cos(vza * pi / 180), pt_cosi(vza, vaz_a, px$slope, px$aspect))
  cv_b <- ifelse(is.na(vaz_b), cos(vza * pi / 180), pt_cosi(vza, vaz_b, px$slope, px$aspect))
  r <- pi / 180
  asp_pole <- if (lat >= 0) px$aspect else (px$aspect + 180) %% 360
  pole <- sin(px$slope * r) * cos(asp_pole * r)
  east <- sin(px$slope * r) * sin(px$aspect * r)
  steep <- sin(px$slope * r)
  A <- pt_refl(px, "a", scale); B <- pt_refl(px, "b", scale)
  combo <- p$combo[mp]
  db <- A$blue - B$blue - ifelse(combo %in% names(pt_db0), pt_db0[combo], 0)
  dt <- as.numeric(as.Date(p$date_a[mp]) - as.Date(p$date_b[mp]))
  lv <- (A$ndvi + B$ndvi) / 2
  ci <- (ci_a + ci_b) / 2
  shade <- as.numeric(ci_a < 0.2 & ci_b < 0.2)
  ok <- is.finite(db) & abs(db) <= haze_abs & is.finite(lv) & lv > -0.1 & lv < 1
  sector <- ifelse(px$slope < 15, "flat", c("pole", "east", "equator", "west")[
    1 + floor(((asp_pole + 45) %% 360) / 90)])
  # east / west follow the true aspect also in the south
  sector[sector %in% c("east", "west") & lat < 0] <- ifelse(sector[sector %in% c("east", "west") & lat < 0] == "east", "west", "east")
  ciclass <- cut(ci, c(-1, 0.3, 0.5, 0.7, 1.01), labels = c("<0.3", "0.3-0.5", "0.5-0.7", ">0.7"))
  list(x = x, px = px, combo = combo, ok = ok, A = A, B = B, lv = lv, db = db, dt = dt, pole = pole, east = east,
       ci = ci, ci_a = ci_a, ci_b = ci_b, sun = 90 - (za + zb) / 2, lat = lat)
}

transfer_area <- function(f, n_split = 5, min_pairs = 10, haze_abs = 0.05, seed = 1) {
  pp <- pt_prep(f, haze_abs = haze_abs)
  if (is.null(pp)) return(NULL)
  with(pp, {
    out <- list()
    for (cb in unique(combo)) {
      j <- which(combo == cb & ok)
      prs <- unique(px$pair[j])
      if (length(prs) < min_pairs) next
      g <- px$pair[j]
      w0 <- 1 / as.vector(table(g)[as.character(g)])
      ha <- pmax(0, 0.3 - ci_a[j]); hb <- pmax(0, 0.3 - ci_b[j])
      # lighting difference of each pair in its deep shade
      sh <- (ci_a[j] + ci_b[j]) / 2 < 0.3
      ld <- tapply(abs(ci_a[j] - ci_b[j])[sh], g[sh], mean)
      for (v in pt_vars) {
        y <- A[[v]][j] - B[[v]][j]
        base <- cbind(lv = lv[j] - 0.5, lv2 = (lv[j] - 0.5)^2, haze = db[j], dt_pole = dt[j] * pole[j],
                      dt_east = dt[j] * east[j], ci = ci[j] - 0.6, dci = ci_a[j] - ci_b[j])
        full <- cbind(base, dark = (ha + hb) / 2, ddark = ha - hb)
        set.seed(seed)
        for (k in seq_len(n_split)) {
          trn <- sample(prs, floor(length(prs) / 2))
          it <- g %in% trn
          f0 <- pt_fit(y[it], base[it, , drop = FALSE], w0[it], g[it])
          f1 <- pt_fit(y[it], full[it, , drop = FALSE], w0[it], g[it])
          if (is.null(f0) || is.null(f1)) next
          pred <- function(fm, X) drop(X[, fm$names, drop = FALSE] %*% fm$coef)
          te <- !it & stats::complete.cases(full) & is.finite(y)
          for (mod in c("no_dark", "dark")) {
            fm <- if (mod == "dark") f1 else f0
            X <- if (mod == "dark") full else base
            e <- y[te] - pred(fm, X[te, , drop = FALSE])
            gg <- g[te]; cc <- (ci_a[j][te] + ci_b[j][te]) / 2
            e <- e - stats::ave(e, gg)                                     # pair fixed effect
            ds <- tapply(e[cc < 0.3], gg[cc < 0.3], mean); sl <- tapply(e[cc > 0.5], gg[cc > 0.5], mean)
            nd <- tapply(cc < 0.3, gg, sum)
            k2 <- intersect(names(ds), names(sl))
            k2 <- k2[nd[k2] >= 20]
            if (length(k2) < 3) next
            con <- ds[k2] - sl[k2]
            cls <- ifelse(is.finite(ld[k2]) & ld[k2] >= 0.05, "different", "same")
            for (cl in unique(cls)) {
              z <- con[cls == cl]
              out[[length(out) + 1]] <- data.frame(area = x$area, lat = x$lonlat[2], combo = cb, var = v,
                split = k, model = mod, lighting = cl, n_pairs = length(z), contrast = mean(z),
                se = if (length(z) > 1) stats::sd(z) / sqrt(length(z)) else NA_real_,
                dark_fit = if (mod == "dark") f1$coef[match("dark", f1$names)] else NA_real_)
            }
          }
        }
      }
    }
    if (length(out)) do.call(rbind, out)
  })
}

transfer_pairs <- function(dir = "pairs", workers = 1, ...) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  files <- files[!grepl("^pair_", basename(files))]
  t0 <- Sys.time()
  one <- function(f, ...) tryCatch(transfer_area(f, ...), error = function(e) { message(basename(f), ": ", conditionMessage(e)); NULL })
  if (workers > 1) {
    restore <- pt_plan(workers)
    on.exit(restore(), add = TRUE)
    out <- future.apply::future_lapply(files, function(f, ...) { pt_worker_init(); one(f, ...) }, ...,
                                       future.seed = TRUE, future.chunk.size = 1)
  } else out <- lapply(files, one, ...)
  tt <- do.call(rbind, out)
  utils::write.csv(tt, file.path(dir, "pair_transfer.csv"), row.names = FALSE)
  message(sprintf("%d areas, %.1f min", length(unique(tt$area)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(tt)
}

# Over areas: mean held-out deep-shade contrast per combination x index x model x lighting class (areas
# weighted equally, SE over areas), and the share of areas whose mean contrast is within 2 SE of 0
transfer_summary <- function(tt, dir = NULL) {
  tt$combo[tt$combo %in% c("ETM-OLI8", "ETM-OLI9")] <- "ETM-OLI"
  a <- stats::aggregate(cbind(contrast, n_pairs) ~ area + combo + var + model + lighting, tt, mean)
  key <- interaction(a$combo, a$var, a$model, a$lighting, drop = TRUE)
  s <- do.call(rbind, lapply(split(a, key), function(z) data.frame(combo = z$combo[1], var = z$var[1],
    model = z$model[1], lighting = z$lighting[1], areas = nrow(z), mean_contrast = mean(z$contrast),
    se = stats::sd(z$contrast) / sqrt(nrow(z)), median_contrast = stats::median(z$contrast),
    rms_contrast = sqrt(mean(z$contrast^2)))))
  s <- s[order(s$var, s$combo, s$lighting, s$model), ]
  rownames(s) <- NULL
  if (!is.null(dir)) utils::write.csv(s, file.path(dir, "pair_transfer_summary.csv"), row.names = FALSE)
  print(s, digits = 3)
  invisible(s)
}
