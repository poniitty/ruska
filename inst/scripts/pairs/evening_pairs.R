fs <- list.files(commandArgs(TRUE)[1], pattern = "rds$", full.names = TRUE)
rows <- list(); scn <- list()
for (f in fs) {
  x <- suppressWarnings(readRDS(f)); sc <- x$scenes
  t <- as.POSIXct(sc$time_utc, tz = "UTC")
  sh <- (as.numeric(format(t, "%H")) + as.numeric(format(t, "%M")) / 60 + x$lonlat[1] / 15) %% 24
  oli <- sc$class %in% c("OLI8", "OLI9", "OLI")
  m <- median(sh[oli & sh > 6 & sh < 18])
  ev <- abs(((sh - m + 12) %% 24) - 12) > 3
  scn[[x$area]] <- data.frame(area = x$area, lat = x$lonlat[2], class = sc$class, tier = sc$tier, ev = ev, sh = sh)
  ia <- match(x$pairs$file_a, sc$file); ib <- match(x$pairs$file_b, sc$file)
  g <- function(b, s) x$pix[[paste0(s, "_", b)]] * x$dn_scale[1] + x$dn_scale[2]
  ndvi <- function(s) (g("nir", s) - g("red", s)) / (g("nir", s) + g("red", s))
  d <- ndvi("a") - ndvi("b"); lv <- (ndvi("a") + ndvi("b")) / 2
  db <- g("blue", "a") - g("blue", "b")
  for (i in seq_len(nrow(x$pairs))) {
    j <- x$pix$pair == x$pairs$pair[i] & is.finite(d)
    if (sum(j) < 200) next
    rows[[length(rows) + 1]] <- data.frame(area = x$area, lat = x$lonlat[2], combo = x$pairs$combo[i],
      tier = paste0(sc$tier[ia[i]], "-", sc$tier[ib[i]]), ev_a = ev[ia[i]], ev_b = ev[ib[i]],
      sun_a = sc$sun_elev[ia[i]], sun_b = sc$sun_elev[ib[i]], n = sum(j), d = median(d[j]), db = median(db[j]),
      lv = median(lv[j]), r = suppressWarnings(cor(ndvi("a")[j], ndvi("b")[j])))
  }
}
p <- do.call(rbind, rows); s <- do.call(rbind, scn)
cat("Scenes: share of OLI scenes off-nominal (>3 h solar) per area\n")
print(aggregate(cbind(off = ev) ~ area + lat, s[s$class %in% c("OLI8","OLI9"), ], function(v) round(mean(v), 2)))
p$evening <- ifelse(p$ev_a & p$ev_b, "both", ifelse(p$ev_a, "A evening", ifelse(p$ev_b, "B evening", "none")))
p$T1 <- p$tier == "T1-T1"
cat("\nPairs by combo x evening (all tiers / Tier 1 only)\n")
print(table(p$combo, p$evening)); print(table(p$combo[p$T1], p$evening[p$T1]))
q <- p[p$T1, ]
q$dsun <- q$sun_a - q$sun_b
cat("\nTier 1 pairs: median NDVI difference A - B (median of per-pair medians), haze (blue diff), sun diff\n")
print(do.call(rbind, lapply(split(q, list(q$combo, q$evening), drop = TRUE), function(z)
  data.frame(combo = z$combo[1], evening = z$evening[1], pairs = nrow(z), areas = length(unique(z$area)),
             d = round(median(z$d), 4), d_mean = round(mean(z$d), 4), se = round(sd(z$d) / sqrt(nrow(z)), 4),
             db = round(median(z$db), 4), dsun = round(median(z$dsun), 1), r = round(median(z$r), 2)))), row.names = FALSE)
# within area: placebo OLI8-OLI9 evening minus none
cat("\nPlacebo OLI8-OLI9, per area: mean d where one scene is evening (signed as evening minus midday) vs both midday\n")
pl <- q[q$combo == "OLI8-OLI9", ]
pl$d_em <- ifelse(pl$evening == "A evening", pl$d, ifelse(pl$evening == "B evening", -pl$d, NA))
print(do.call(rbind, lapply(split(pl, pl$area), function(z) data.frame(area = z$area[1],
  n_mid = sum(z$evening == "none"), mid = round(mean(z$d[z$evening == "none"]), 4),
  n_ev = sum(!is.na(z$d_em)), ev_minus_mid = round(mean(z$d_em, na.rm = TRUE), 4)))), row.names = FALSE)
# Tier 2 pairs still in these raw files
cat("\nTier 2 pairs in raw files: within-pair r median", round(median(p$r[!p$T1], na.rm = TRUE), 2), "vs T1", round(median(p$r[p$T1], na.rm = TRUE), 2), "; n", sum(!p$T1), "\n")
invisible(p)
