# Look at Landsat Tier 2 scenes next to an OLI reference image (ruska cube).
# For every Tier 2 scene: reference NDVI (median of clear OLI Tier 1 mid-summer scenes), the scene's NDVI and
# true-colour image with no masking, and the best-matching shift found by cross-correlation over the whole image
# and in its four quarters (a uniform shift = the scene is just misplaced; different shifts per quarter =
# rotated / distorted; no clear match anywhere = scrambled or wrong area).
library(terra)

cube_dir <- "PATH/TO/site/ruska/cube"        # <- your cube
out_pdf  <- file.path(cube_dir, "tier2_check.pdf")
doy_win  <- c(190, 240)                       # season window for the reference and the scenes shown first

sc  <- read.csv(file.path(cube_dir, "scenes.csv"), stringsAsFactors = FALSE)
geo <- if (file.exists(file.path(cube_dir, "geometry.csv"))) read.csv(file.path(cube_dir, "geometry.csv")) else NULL
sc$tier <- ifelse(grepl("_T2_", sc$file), "T2", "T1")
B2 <- rast(file.path(cube_dir, "B02.tif")); B3 <- rast(file.path(cube_dir, "B03.tif"))
B4 <- rast(file.path(cube_dir, "B04.tif")); B8 <- rast(file.path(cube_dir, "B08.tif"))
SCL <- rast(file.path(cube_dir, "SCL.tif"))
refl <- function(r, i) { x <- as.matrix(r[[i]], wide = TRUE); x[!is.na(x) & x == 0] <- NA; (x - sc$offset[i]) / 10000 }  # DN -> reflectance (0 = no data)
ndvi <- function(i) { red <- refl(B4, i); nir <- refl(B8, i); (nir - red) / (nir + red) }

# reference: median NDVI of up to 15 clear OLI Tier 1 scenes in the window (clear = SCL 4 / 5)
ref_i <- which(sc$sensor == "OLI" & sc$tier == "T1" & sc$doy >= doy_win[1] & sc$doy <= doy_win[2] &
               sc$cloud_fraction < 0.2 & sc$snow_fraction < 0.05)
ref_i <- ref_i[round(seq(1, length(ref_i), length.out = min(15, length(ref_i))))]
stk <- sapply(ref_i, function(i) { x <- ndvi(i); x[!(as.matrix(SCL[[i]], wide = TRUE) %in% 4:5)] <- NA; as.vector(x) })
REF <- matrix(apply(stk, 1, median, na.rm = TRUE), nrow = nrow(B4))          # as.matrix(wide) is row-major in rows
rm(stk)

# normalised cross-correlation by FFT (zero padding, NA -> 0 after centring); best shift within max_shift pixels
xcorr <- function(a, b, max_shift) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 200) return(c(dx = NA, dy = NA, r = NA))
  a <- ifelse(ok, a - mean(a[ok]), 0); b <- ifelse(ok, b - mean(b[ok]), 0)
  a[!is.finite(a)] <- 0; b[!is.finite(b)] <- 0
  nr <- nrow(a); nc <- ncol(a); P <- matrix(0, 2 * nr, 2 * nc)
  A <- P; A[1:nr, 1:nc] <- a; Bm <- P; Bm[1:nr, 1:nc] <- b
  cc <- Re(fft(fft(A) * Conj(fft(Bm)), inverse = TRUE)) / length(P)
  cc <- cc / sqrt(sum(a^2) * sum(b^2))
  dy <- c(0:(nr - 1), -(nr:1)); dx <- c(0:(nc - 1), -(nc:1))
  keep <- outer(abs(dy) <= max_shift, abs(dx) <= max_shift, "&")
  cc[!keep] <- -Inf
  k <- which(cc == max(cc), arr.ind = TRUE)[1, ]
  c(dx = dx[k[2]], dy = dy[k[1]], r = cc[k[1], k[2]])
}
r0 <- function(a, b) { ok <- is.finite(a) & is.finite(b); if (sum(ok) < 200) NA else cor(a[ok], b[ok]) }

t2 <- which(sc$tier == "T2" & sc$valid_fraction > 0.05)   # scenes that cover the site
t2 <- t2[order(!(sc$doy[t2] >= doy_win[1] & sc$doy[t2] <= doy_win[2]), sc$date[t2])]   # mid-summer first
res_m <- xres(rast(file.path(cube_dir, "B04.tif")))
rgb_img <- function(i) {
  x <- array(c(refl(B4, i), refl(B3, i), refl(B2, i)), c(nrow(B4), ncol(B4), 3))
  x[!is.finite(x)] <- 0
  q <- quantile(x, c(0.02, 0.98), na.rm = TRUE)
  pmin(pmax((x - q[1]) / diff(q), 0), 1)
}
img <- function(m, main, zl = c(-0.1, 0.9)) {
  image(t(m[nrow(m):1, ]), col = hcl.colors(50, "YlGn", rev = TRUE), zlim = zl, axes = FALSE, main = main,
        asp = nrow(m) / ncol(m), cex.main = 0.8)
}

pdf(out_pdf, width = 12, height = 4.5)
summ <- NULL
for (i in t2) {
  N <- ndvi(i)                                  # unmasked
  ms <- floor(min(dim(N)) / 3)
  g <- xcorr(N, REF, ms)
  h <- nrow(N) %/% 2; w <- ncol(N) %/% 2
  quads <- list(NW = list(1:h, 1:w), NE = list(1:h, (w + 1):ncol(N)), SW = list((h + 1):nrow(N), 1:w),
                SE = list((h + 1):nrow(N), (w + 1):ncol(N)))
  qs <- t(sapply(quads, function(q) xcorr(N[q[[1]], q[[2]]], REF[q[[1]], q[[2]]], floor(min(h, w) / 3))))
  rz <- r0(N, REF)
  gr <- if (!is.null(geo)) geo[geo$layer == sc$layer[i], c("r", "peak", "ok")] else NULL
  summ <- rbind(summ, data.frame(date = sc$date[i], sensor = sc$sensor[i], tile = sc$tile[i],
                                 cloud = round(sc$cloud_fraction[i], 2), r_zero = round(rz, 2),
                                 shift_x_m = g["dx"] * res_m, shift_y_m = -g["dy"] * res_m, r_best = round(g["r"], 2),
                                 quarter_shifts_m = paste(sprintf("%s %d/%d", rownames(qs), qs[, "dx"] * res_m,
                                                                  -qs[, "dy"] * res_m), collapse = "; "),
                                 geom_ok = if (length(gr)) gr$ok else NA))
  par(mfrow = c(1, 3), mar = c(1, 1, 3, 1))
  img(REF, "OLI Tier 1 median NDVI (reference)")
  img(N, sprintf("%s %s %s Tier 2, unmasked NDVI\nr at zero shift %.2f | best shift %d m E, %d m N (r %.2f)",
                 sc$date[i], sc$satid[i], sc$tile[i], rz, g["dx"] * res_m, -g["dy"] * res_m, g["r"]))
  plotRGB(rast(rgb_img(i) * 255), r = 1, g = 2, b = 3, scale = 255, axes = FALSE, mar = c(1, 1, 3, 1),
          main = paste("true colour; quarter shifts (m E/N):",
                       paste(sprintf("%s %d/%d", rownames(qs), qs[, "dx"] * res_m, -qs[, "dy"] * res_m), collapse = " ")))
}
dev.off()
write.csv(summ, file.path(cube_dir, "tier2_check.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
cat("Plots:", out_pdf, "\n")
