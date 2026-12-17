fs <- list.files(commandArgs(TRUE)[1], pattern = "rds$", full.names = TRUE)
out <- list()
for (f in fs) {
  x <- suppressWarnings(readRDS(f)); sc <- x$scenes
  t <- as.POSIXct(sc$time_utc, tz = "UTC")
  sh <- (as.numeric(format(t, "%H")) + as.numeric(format(t, "%M")) / 60 + x$lonlat[1] / 15) %% 24
  oli <- sc$class %in% c("OLI8", "OLI9"); m <- median(sh[oli & sh > 6 & sh < 18])
  ev <- abs(((sh - m + 12) %% 24) - 12) > 3
  ia <- match(x$pairs$file_a, sc$file); ib <- match(x$pairs$file_b, sc$file)
  g <- function(b, s) x$pix[[paste0(s, "_", b)]] * x$dn_scale[1] + x$dn_scale[2]
  nd <- function(s) (g("nir", s) - g("red", s)) / (g("nir", s) + g("red", s))
  na <- nd("a"); nb <- nd("b")
  ci <- function(k) { z <- sc$sun_elev[k] * pi / 180; az <- sc$sun_az[k] * pi / 180
    s <- x$pix$slope * pi / 180; a <- x$pix$aspect * pi / 180
    cos(s) * sin(z) + sin(s) * cos(z) * cos(az - a) }
  for (i in seq_len(nrow(x$pairs))) {
    if (x$pairs$combo[i] != "OLI8-OLI9") next
    if (sc$tier[ia[i]] != "T1" || sc$tier[ib[i]] != "T1") next
    if (ev[ia[i]] == ev[ib[i]]) next
    j <- which(x$pix$pair == x$pairs$pair[i] & is.finite(na) & is.finite(nb))
    if (length(j) < 200) next
    e <- if (ev[ia[i]]) ia[i] else ib[i]; mm <- if (ev[ia[i]]) ib[i] else ia[i]
    ne <- if (ev[ia[i]]) na[j] else nb[j]; nm <- if (ev[ia[i]]) nb[j] else na[j]
    cie <- ci(e)[j]; cim <- ci(mm)[j]
    d <- ne - nm
    steep <- x$pix$slope[j] > 15
    out[[length(out) + 1]] <- data.frame(area = x$area, sun_e = sc$sun_elev[e], az_e = sc$sun_az[e], sun_m = sc$sun_elev[mm],
      az_m = sc$sun_az[mm], n = length(j), d_all = median(d), d_flat = median(d[!steep]),
      d_lit_better = median(d[steep & cie > cim + 0.2]), d_lit_worse = median(d[steep & cie < cim - 0.2]),
      n_better = sum(steep & cie > cim + 0.2), n_worse = sum(steep & cie < cim - 0.2),
      r_flat = suppressWarnings(cor(ne[!steep], nm[!steep])), r_steep = suppressWarnings(cor(ne[steep], nm[steep])),
      sd_nm = sd(nm))
  }
}
o <- do.call(rbind, out)
print(o[, c("area","sun_e","az_e","sun_m","az_m","n","d_all","d_flat","d_lit_better","d_lit_worse","n_better","n_worse","r_flat","r_steep","sd_nm")], digits = 2, row.names = FALSE)
cat("\nmedians over pairs: d_all", round(median(o$d_all), 4), " d_flat", round(median(o$d_flat, na.rm=TRUE), 4),
    " steep, evening better lit", round(median(o$d_lit_better, na.rm = TRUE), 4), " steep, evening worse lit", round(median(o$d_lit_worse, na.rm = TRUE), 4), "\n")
cat("pairs", nrow(o), "areas", length(unique(o$area)), "\n")
