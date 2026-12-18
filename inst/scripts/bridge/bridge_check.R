# Residual sensor offsets and trend of harmonised Landsat - MODIS on the bridge tables (bt_<site>.rds from run_bridge.R).
# Run from the folder holding the bt files; site -> cube paths below. 2026-12-18.
suppressMessages(library(ruska, lib.loc = "/home/claude/rlib_dev"))
source("/home/claude/ruska/inst/scripts/bridge/modis_bridge.R")
sites <- c(Svalbard_sub = "cube_g3", Bylot_sub = "cube_geom", kilpisjarvi_10km_sub = "cube_g3", Toolik_sub = "cube_geom")
# harmonisation (offset function + low-sun + timing term vs OLI's typical sun) at the bridge's cells, per sensor
out <- list(); allps <- list()
for (s in names(sites)[1:3]) {
  cube <- open_cube(file.path("/home/claude/testdata/ls", s, "ruska", sites[[s]]))
  so <- ruska:::sensor_table(cube)
  bt <- readRDS(paste0("bt_", s, ".rds")); bt <- bt[bt$wpos >= .15 & bt$wpos <= .85, ]
  bt <- bt[!is.na(bt$sensor), ]; sun_oli <- median(bt$sun[bt$sensor == "OLI"], na.rm = TRUE)
  for (v in c("ndvi", "nirv", "ndmi")) {
    cc <- so$coef[so$coef$var == v, ]
    ia <- so$illum[so$illum$var == v, ]
    dl <- bridge_index(bt$l_red, bt$l_nir, bt$l_swir1, v) - bridge_index(bt$m_red, bt$m_nir, bt$m_swir1, v)
    lv <- pmin(pmax(bridge_index(bt$m_red, bt$m_nir), 0), 0.9) - 0.5
    g <- function(x) if (is.null(x) || length(x) == 0 || !is.finite(x)) 0 else x
    pred <- rep(0, nrow(bt))
    for (sn in setdiff(unique(bt$sensor), "OLI")) {
      j <- which(bt$sensor == sn & is.finite(bt$sun)); r <- cc[cc$sensor == sn, ][1, ]
      if (!nrow(cc[cc$sensor == sn, ])) next
      pred[j] <- g(r$offset) + g(r$slope) * lv[j] + g(r$curv) * lv[j]^2 + g(r$lowsun) * pmax(0, 30 - bt$sun[j]) / 10
    }
    # timing term (sensor-independent, vs OLI's sun): dsun / 10 x (g1 + g2 lv)
    g1 <- g(ia$dsun[1]); g2 <- g(ia$dsun_lev[1])
    pred <- pred + (bt$sun - sun_oli) / 10 * (g1 + g2 * lv)
    bt2 <- data.frame(scene = bt$scene, sensor = bt$sensor, year = bt$year, wpos = bt$wpos, d = dl, p = pred)
    ps <- aggregate(cbind(d, p) ~ scene + sensor + year, bt2, median)
    ps$var <- v; ps$site <- s; allps[[paste(s, v)]] <- ps
  }
}
P <- do.call(rbind, allps)
saveRDS(P, "per_scene.rds")
# model per index: d - p = a_site,sensor + delta (year - 2013)/10 + e, scenes as units, robust (biweight IRLS)
fitd <- function(z, drift = TRUE) {
  z$y <- z$d - z$p; z$t <- (z$year - 2013) / 10; z$g <- factor(paste(z$site, z$sensor))
  w <- rep(1, nrow(z))
  for (i in 1:10) { f <- if (drift) lm(y ~ 0 + g + t, z, weights = w) else lm(y ~ 0 + g, z, weights = w)
    r <- resid(f); s <- mad(r); u <- r / (6 * s); w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0) }
  f
}
for (v in c("ndvi", "nirv", "ndmi")) {
  z <- P[P$var == v, ]
  f <- fitd(z); co <- summary(f)$coef
  cat("\n==", v, ": common Landsat - MODIS drift per decade", round(co["t", 1], 4), "+-", round(co["t", 2], 4), "\n")
  for (dr in c(FALSE, TRUE)) {
    f <- fitd(z, dr); co <- summary(f)$coef; V <- vcov(f)
    for (s in unique(z$site)) for (sn in setdiff(unique(z$sensor[z$site == s]), "OLI")) {
      a <- paste0("g", s, " ", sn); b <- paste0("g", s, " OLI")
      if (!all(c(a, b) %in% rownames(co))) next
      est <- co[a, 1] - co[b, 1]; se <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
      cat(sprintf("  %s drift %-5s %-22s %-5s residual offset (bridge - harmonisation) %+.4f +- %.4f  z %+.1f  (n %d)\n",
                  v, dr, s, sn, est, se, est / se, sum(z$site == s & z$sensor == sn)))
    }
  }
}

# --- trend of (Landsat - MODIS) raw / harmonised / within sensors / OLI only, per site
P <- readRDS("per_scene.rds")
bw <- function(f, z) { z$w <- 1; for (i in 1:10) { m <- lm(f, z, weights = w); r <- resid(m); u <- r / (6 * mad(r)); z$w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0) }; m }
for (v in c("ndvi","nirv","ndmi")) for (s in unique(P$site)) {
  z <- P[P$var == v & P$site == s, ]; z$y <- z$d - z$p; z$t <- (z$year - 2013) / 10
  a <- summary(bw(y ~ t, z))$coef["t", ]                         # harmonised Landsat - MODIS, all sensors
  b <- summary(bw(y ~ t + sensor, z))$coef["t", ]                # within sensors
  o <- summary(bw(y ~ t, z[z$sensor == "OLI", ]))$coef["t", ]     # OLI only
  r <- summary(bw(d ~ t, z))$coef["t", ]                         # raw Landsat - MODIS
  cat(sprintf("%-5s %-21s raw %+.4f | harmonised %+.4f +- %.4f | within sensors %+.4f +- %.4f | OLI only %+.4f +- %.4f\n",
      v, s, r[1], a[1], a[2], b[1], b[2], o[1], o[2]))
}
