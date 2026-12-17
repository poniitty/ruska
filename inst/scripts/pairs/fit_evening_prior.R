# Global prior for the evening Landsat 8 / 9 class (OLIe) from evening - midday pairs (pair_sample.R, evening = TRUE).
#
# Usage: Rscript fit_evening_prior.R <pairs_evening folder> <sensor_prior_global.csv> [out folder] [version]
# Appends (or replaces) the OLIe rows of the global prior table, written to <out>/sensor_prior_global.csv, and writes
# evening_areas_fit.csv (per-area offsets) and evening_summary.csv (pooled terms; placebo Landsat 8 - 9 alongside).
#
# Pixels: both scenes NDSI < 0.2, NIR > 0.03, NDVI > 0.02, blue < 0.15. Pairs: >= 200 such pixels and within-pair
# NDVI correlation >= 0.5 (pairs with snow or cloud left in "clear" pixels fail it; about a third of the evening
# pairs pass). Cells pair x 0.1 NDVI-level bin (>= 20 px), medians; the global timing term (dsun, dsun_lev of the table,
# applied by ruska to every observation) is removed first, so the OLIe offset is what remains on top of it.
# Joint fit over areas (area intercepts, pooled level slope / curvature and haze slope; biweight, pairs equal
# weight, SEs clustered by area); haze covariate centred on the median evening - midday blue difference (blue0 of
# OLIe), so the offset holds for a typical evening scene. Area intercepts (at NDVI level 0.5) pooled by a
# DerSimonian-Laird meta-regression on the area's median NDVI level and latitude (as the table's offset_lv and
# offset_hlat; OLIe exists only above ~74 N).
args <- commandArgs(TRUE)
dir_ev <- args[1]; table_file <- args[2]
out_dir <- if (length(args) >= 3) args[3] else "."
version <- if (length(args) >= 4) args[4] else paste0("evening-pairs-", format(Sys.Date()))
G <- read.csv(table_file, stringsAsFactors = FALSE)
G <- G[G$sensor != "OLIe", ]
gt <- function(v, k) G[G$var == v & G$sensor == "ETM", k][1]

fs <- list.files(dir_ev, pattern = "rds$", full.names = TRUE)
pp <- list(); px <- list()
for (f in fs) {
  x <- suppressWarnings(readRDS(f)); if (is.null(x$pix) || !nrow(x$pix)) next
  sc <- x$scenes; p <- x$pairs[x$pairs$n_sampled > 0, ]
  r <- function(v) v * x$dn_scale[1] + x$dn_scale[2]
  ev_is_a <- p$class_a == "OLIe"
  p$e <- ifelse(ev_is_a, p$acq_a, p$acq_b); p$m <- ifelse(ev_is_a, p$acq_b, p$acq_a)
  pl <- p$combo == "OLI8-OLI9"; p$e[pl] <- p$acq_a[pl]; p$m[pl] <- p$acq_b[pl]
  p$type <- ifelse(pl, "placebo", "evening")
  g <- function(acq, col) sc[[col]][match(acq, sc$acq)]
  p$sun_e <- g(p$e, "sun_elev"); p$sun_m <- g(p$m, "sun_elev")
  q <- x$pix[x$pix$pair %in% p$pair, ]
  k <- match(q$pair, p$pair); sw <- p$e[k] == p$acq_a[k]
  pick <- function(b) { A <- r(q[[paste0("a_", b)]]); B <- r(q[[paste0("b_", b)]]); list(e = ifelse(sw, A, B), m = ifelse(sw, B, A)) }
  bl <- pick("blue"); gr <- pick("green"); rd <- pick("red"); ni <- pick("nir"); s1 <- pick("swir1")
  px[[x$area]] <- data.frame(area = x$area, lat = x$lonlat[2], pair = q$pair, type = p$type[k],
                             blue_e = bl$e, blue_m = bl$m, green_e = gr$e, green_m = gr$m, red_e = rd$e, red_m = rd$m,
                             nir_e = ni$e, nir_m = ni$m, swir_e = s1$e, swir_m = s1$m)
  pp[[x$area]] <- data.frame(area = x$area, lat = x$lonlat[2], p[, c("pair", "type", "sun_e", "sun_m")])
}
pix <- do.call(rbind, px); pairs <- do.call(rbind, pp); rm(px, pp)
nd <- function(a, b) (a - b) / (a + b)
pix$ndvi_e <- nd(pix$nir_e, pix$red_e); pix$ndvi_m <- nd(pix$nir_m, pix$red_m)
pix$ndmi_e <- nd(pix$nir_e, pix$swir_e); pix$ndmi_m <- nd(pix$nir_m, pix$swir_m)
pix$nirv_e <- pix$ndvi_e * pix$nir_e; pix$nirv_m <- pix$ndvi_m * pix$nir_m
ok <- with(pix, nd(green_e, swir_e) < 0.2 & nd(green_m, swir_m) < 0.2 & nir_e > 0.03 & nir_m > 0.03 & ndvi_e > 0.02 &
             ndvi_m > 0.02 & blue_e < 0.15 & blue_m < 0.15 & is.finite(ndvi_e + ndvi_m + ndmi_e + ndmi_m))
P <- pix[ok, ]; rm(pix)
P$key <- paste(P$area, P$pair); P$db <- P$blue_e - P$blue_m; P$lv <- (P$ndvi_e + P$ndvi_m) / 2
st <- do.call(rbind, lapply(split(seq_len(nrow(P)), P$key), function(i) {
  z <- P[i, ]
  data.frame(key = z$key[1], area = z$area[1], type = z$type[1], n = length(i),
             r = if (length(i) > 20) suppressWarnings(cor(z$ndvi_e, z$ndvi_m)) else NA,
             db = median(z$db), sdlv = sd(z$lv))
}))
pairs$key <- paste(pairs$area, pairs$pair)
st <- merge(st, pairs[, c("key", "sun_e", "sun_m", "lat")], by = "key")
keep <- st$key[st$n >= 200 & st$r >= 0.5]
db0 <- median(st$db[st$key %in% keep & st$type == "evening"])
Q <- P[P$key %in% keep, ]

cells_for <- function(v) {
  y <- switch(v, ndvi = Q$ndvi_e - Q$ndvi_m, nirv = Q$nirv_e - Q$nirv_m, ndmi = Q$ndmi_e - Q$ndmi_m)
  k <- paste(Q$key, cut(Q$lv, seq(-0.05, 1, 0.1)))
  agg <- function(x) tapply(x, k, median)
  cc <- data.frame(k = names(agg(y)), d = as.numeric(agg(y)), db = as.numeric(agg(Q$db)), lv = as.numeric(agg(Q$lv)),
                   n = as.numeric(tapply(y, k, length)))
  cc$key <- Q$key[match(cc$k, k)]
  cc <- merge(cc[cc$n >= 20, ], st[, c("key", "area", "type", "sun_e", "sun_m", "lat")], by = "key")
  dsun <- cc$sun_e - cc$sun_m
  cc$d0 <- cc$d - (gt(v, "dsun") * dsun / 10 + gt(v, "dsun_lev") * dsun / 10 * (cc$lv - 0.5))
  cc$w <- 1 / ave(cc$d, cc$key, FUN = length)
  cc
}
joint_fit <- function(cc, ty, db0) {
  z <- cc[cc$type == ty, ]
  npa <- tapply(z$key, z$area, function(k) length(unique(k))); z <- z[z$area %in% names(npa)[npa >= 5], ]
  z$lvc <- z$lv - 0.5
  X <- cbind(model.matrix(~ 0 + factor(area), z), lvc = z$lvc, lvc2 = z$lvc^2, hz = z$db - db0)
  y <- z$d0; w <- z$w
  for (it in 1:10) {
    b <- solve(crossprod(X * w, X), crossprod(X * w, y)); e <- drop(y - X %*% b)
    u <- e / (4.685 * 1.4826 * median(abs(e))); w <- z$w * ifelse(abs(u) < 1, (1 - u^2)^2, 0)
  }
  B <- solve(crossprod(X * w, X))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(z)), z$area), function(i) { s <- crossprod(X[i, , drop = FALSE], w[i] * e[i]); s %*% t(s) }))
  V <- B %*% meat %*% B
  na <- sum(grepl("^factor", colnames(X)))
  ar <- data.frame(area = sub("factor\\(area\\)", "", colnames(X)[1:na]), a0 = b[1:na], se = sqrt(diag(V))[1:na])
  ar$lat <- z$lat[match(ar$area, z$area)]; ar$lv_med <- as.numeric(tapply(z$lv, z$area, median)[ar$area])
  ar$n_pairs <- as.numeric(npa[ar$area])
  list(ar = ar, b = b[(na + 1):(na + 3)], se = sqrt(diag(V))[(na + 1):(na + 3)])
}
dl <- function(y, s, X = matrix(1, length(y), 1)) {
  w <- 1 / s^2; b <- solve(crossprod(X * w, X), crossprod(X * w, y)); Qs <- sum(w * (y - X %*% b)^2)
  P <- diag(w) - (w * X) %*% solve(crossprod(X * w, X)) %*% t(w * X)
  tau2 <- max(0, (Qs - (length(y) - ncol(X))) / sum(diag(P)))
  ws <- 1 / (s^2 + tau2); V <- solve(crossprod(X * ws, X))
  list(b = drop(V %*% crossprod(X * ws, y)), V = V, tau = sqrt(tau2))
}

rows <- list(); summ <- list(); areas <- list()
for (v in c("ndvi", "nirv", "ndmi")) {
  cc <- cells_for(v)
  for (ty in c("evening", "placebo")) {
    jf <- joint_fit(cc, ty, if (ty == "evening") db0 else 0); ar <- jf$ar
    m <- dl(ar$a0, ar$se, cbind(1, ar$lv_med - 0.25, (ar$lat - 78) / 5))
    m0 <- dl(ar$a0, ar$se)
    summ[[paste(v, ty)]] <- data.frame(var = v, type = ty, areas = nrow(ar), pairs = sum(ar$n_pairs),
      offset05_mean = m0$b, tau_mean = m0$tau, b0 = m$b[1], green = m$b[2], lat5 = m$b[3],
      b0_se = sqrt(m$V[1, 1]), green_se = sqrt(m$V[2, 2]), lat5_se = sqrt(m$V[3, 3]), tau = m$tau,
      slope = jf$b[1], slope_se = jf$se[1], curv = jf$b[2], curv_se = jf$se[2], haze = jf$b[3], haze_se = jf$se[3],
      db0 = if (ty == "evening") db0 else 0)
    areas[[paste(v, ty)]] <- cbind(var = v, type = ty, ar)
    if (ty != "evening") next
    # table form: offset + offset_lv (greenness - 0.5) + offset_hlat max(0, |lat| - 68) / 10
    A <- rbind(c(1, 0.25, -2), c(0, 1, 0), c(0, 0, 2)); bt <- drop(A %*% m$b); Vt <- A %*% m$V %*% t(A)
    r0 <- G[G$var == v & G$sensor == "ETM", , drop = FALSE]
    r0$sensor <- "OLIe"; r0$offset <- bt[1]; r0$offset_lv <- bt[2]; r0$offset_lat <- 0; r0$offset_hlat <- bt[3]
    r0$v_int <- Vt[1, 1]; r0$v_lv <- Vt[2, 2]; r0$v_lat <- 0; r0$c_int_lv <- Vt[1, 2]; r0$c_int_lat <- 0; r0$c_lv_lat <- 0
    r0$v_hlat <- Vt[3, 3]; r0$c_int_hlat <- Vt[1, 3]; r0$c_lv_hlat <- Vt[2, 3]; r0$c_lat_hlat <- 0
    r0$tau <- m$tau; r0$source_sd <- 0.004; r0$offset_sd_total <- sqrt(m$V[1, 1] + m$tau^2 + 0.004^2)
    r0$slope <- jf$b[1]; r0$slope_sd <- max(jf$se[1], 0.02); r0$curv <- jf$b[2]; r0$curv_sd <- max(jf$se[2], 0.1)
    r0$haze <- jf$b[3]; r0$haze_sd <- max(jf$se[3], 0.3)
    r0$shape1 <- 0; r0$shape1_sd <- 0.01; r0$shape2 <- 0; r0$shape2_sd <- 0.01; r0$n_shape <- 0
    r0$k1 <- 0; r0$k1_sd <- 0; r0$k2 <- 0; r0$k2_sd <- 0; r0$drift <- 0; r0$drift_sd <- 0
    r0$lowsun <- 0; r0$lowsun_sd <- 0; r0$blue0 <- db0; r0$n_areas <- nrow(ar); r0$egger_z <- NA
    r0$offset_fe <- sum(ar$a0 / ar$se^2) / sum(1 / ar$se^2); r0$method <- "evening-pairs"; r0$version <- version
    r0$cillum <- 0; r0$cillum_sd <- 0; r0$cdark <- 0; r0$cdark_sd <- 0
    rows[[v]] <- r0
  }
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- rbind(G, do.call(rbind, rows)[, names(G)])
write.csv(out, file.path(out_dir, "sensor_prior_global.csv"), row.names = FALSE)
write.csv(do.call(rbind, summ), file.path(out_dir, "evening_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, areas), file.path(out_dir, "evening_areas_fit.csv"), row.names = FALSE)
print(do.call(rbind, summ), digits = 3)
