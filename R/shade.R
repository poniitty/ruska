# Shade and darkness part of the Landsat sensor harmonisation (2026-12-14).
#
# Over the 781 pair areas, NDVI differences between ETM+ (or TM) and OLI scenes taken within three days grow
# as a pixel darkens: relative to the sunlit bright pixels of the same pair, ETM+ - OLI is about -0.06 at
# near-infrared reflectance 0.05-0.1 and -0.19 below 0.05 on shaded slopes, -0.01 and -0.02 on sunlit ones,
# ~0 above 0.2; TM - OLI about 1.5 times that; the placebo (Landsat 8 vs 9) is flat (pair_bins.R,
# fit_global_model.R). Darkness (low near-infrared reflectance) dominates; terrain shade (sun incidence cos i)
# adds to it. Additive band differences of a few thousandths of reflectance (ETM+ red higher than OLI's) act
# on NDVI roughly as 1 / brightness, which this pattern resembles. The surface below is the pooled pattern,
# tabulated over cos i x NIR cells and interpolated bilinearly (clamped at the outer cell centres); it is
# added to the sensor's level/season offset function. NDVI from the base-model residuals, NIRv from the raw
# differences (ETM+ - OLI NIRv +0.014..+0.019 at NIR < 0.05 relative to bright pixels, -0.003 above 0.3: a gain,
# ETM+ NIR a few % lower); NDMI from the raw differences (1081 areas, 2026-12-14: ETM+ - OLI +0.04..+0.08 at
# NIR < 0.1 relative to bright pixels, +0.02 at 0.1-0.15, -0.008 above 0.3, little dependence on cos i; TM
# alike; placebo flat apart from two noisy darkest cells).

#' The global shade-darkness surface of the Landsat sensor harmonisation
#'
#' @param file The table (default the package's `extdata/sensor_shade_surface.csv`).
#' @return A data frame with sensor, ci, nir (cell centres), value (NDVI offset of the sensor relative to
#'   OLI beyond its level/season function), se; attribute `version`.
#' @export
shade_surface <- function(file = NULL) {
  if (is.null(file)) file <- system.file("extdata", "sensor_shade_surface.csv", package = "ruska")
  if (!nzchar(file) || !file.exists(file)) return(NULL)
  s <- utils::read.csv(file, stringsAsFactors = FALSE)
  s <- s[s$sensor %in% c("TM", "ETM", "ETMd"), c("sensor", "var", "ci", "nir", "value", "se", "version")]
  # early TM (TM0) is the same instrument as TM; evening OLI (OLIe) has no surface (OLI is the reference)
  if (any(s$sensor == "TM")) s <- rbind(s, transform(s[s$sensor == "TM", ], sensor = "TM0"))
  attr(s, "version") <- s$version[1]
  s
}

# Internal: the surface value for one sensor at cos i and NIR reflectance (vectors or matrices of equal
# size; ci NA or NULL = sunlit flat ground, 0.85). Bilinear between cell centres, clamped outside.
shade_lookup <- function(sf, sensor, ci, nir) {
  if (length(unique(sf$var)) > 1) sf <- sf[sf$var == "ndvi", , drop = FALSE]   # one index's surface at a time
  z <- sf[sf$sensor == sensor, , drop = FALSE]
  if (!nrow(z) && sensor == "TM0") z <- sf[sf$sensor == "TM", , drop = FALSE]   # surfaces made before TM0
  if (!nrow(z)) return(array(0, dim(as.matrix(nir))))
  cg <- sort(unique(z$ci))
  ng <- sort(unique(z$nir))
  M <- matrix(0, length(cg), length(ng))
  M[cbind(match(z$ci, cg), match(z$nir, ng))] <- z$value
  dims <- dim(nir)
  nir <- as.vector(nir)
  if (is.null(ci)) ci <- 0.85
  ci <- rep_len(as.vector(ci), length(nir))
  ci[!is.finite(ci)] <- 0.85
  pos <- function(x, g) {
    x <- pmin(pmax(x, g[1]), g[length(g)])
    i <- findInterval(x, g, rightmost.closed = TRUE)
    i <- pmin(i, length(g) - 1)
    list(i = i, f = (x - g[i]) / (g[i + 1] - g[i]))
  }
  a <- pos(ci, cg)
  b <- pos(nir, ng)
  out <- (1 - a$f) * (1 - b$f) * M[cbind(a$i, b$i)] + a$f * (1 - b$f) * M[cbind(a$i + 1, b$i)] +
    (1 - a$f) * b$f * M[cbind(a$i, b$i + 1)] + a$f * b$f * M[cbind(a$i + 1, b$i + 1)]
  out[!is.finite(nir)] <- 0
  if (!is.null(dims)) dim(out) <- dims
  out
}

# Internal: which cos i and NIR the surface is looked up by. "intrinsic" (sensors.rds from 2026-12-23): the
# pixel's own brightness and shading, i.e. its stage-1 NIR baseline on the day and cos i under the typical
# (OLI) sun, so that darkness caused by the acquisition (an earlier overpass, a lower sun: late Landsat 7 at
# Kilimanjaro saw the sun 20-35 degrees lower than OLI) is left to the shared illumination terms instead of
# being read as the sensors' dark-pixel difference. "observed": the observation's own values (older runs).
shade_key <- function(so) if (is.null(so) || is.null(so[["key_shade"]])) "observed" else so[["key_shade"]]
shade_keys <- function(key, ci, nir, ci0, nir0) {
  if (identical(key, "intrinsic") && !is.null(nir0)) list(ci = if (is.null(ci0)) ci else ci0, nir = nir0)
  else list(ci = ci, nir = nir)
}

# Internal: the surface for observations of several sensors (vectors), 0 for the reference sensor
shade_obs <- function(sf, sensor, ci, nir) {
  out <- numeric(length(sensor))
  if (is.null(nir)) return(out)
  for (s in intersect(unique(sensor), unique(sf$sensor))) {
    j <- which(sensor == s)
    out[j] <- shade_lookup(sf, s, if (is.null(ci)) NULL else ci[j], nir[j])
  }
  out
}

# Internal: the pixels' stage-1 NIR (B08) baseline on the given days of year (pixels x days); NULL when the
# baseline has no B08 (older cubes). `bv` = baseline.tif values of the pixels, `k` = its number of knots.
baseline_nir <- function(bv, doy, k) {
  nm <- paste0("B08", sprintf("_c%02d", seq_len(k)))
  if (!all(nm %in% colnames(bv))) return(NULL)
  pmax(predict_baseline(bv[, nm, drop = FALSE], doy), 0.001)
}
