# ==========================================================================
# Spectral indices
#
# Every index is defined once in .ruska_indices: the bands it needs and a
# function of the reflectances (0-1). The functions work elementwise, so the
# same definition serves vectors (one pixel) and pixel x date matrices (blocks
# of the data cube).
# ==========================================================================

# Internal: elementwise guard: NA where the denominator is too close to zero
safe_div <- function(num, den, eps = 1e-4) {
  out <- num / den
  out[!is.finite(out) | abs(den) < eps] <- NA
  out
}

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

.ruska_indices <- list(
  ndvi = list(
    bands = c("B04", "B08"),
    group = "greenness",
    description = "Normalised difference vegetation index (B08 - B04) / (B08 + B04)",
    fun = function(b) clamp(safe_div(b$B08 - b$B04, b$B08 + b$B04), -1, 1)
  ),
  nirv = list(
    bands = c("B04", "B08"),
    group = "greenness",
    description = "Near-infrared reflectance of vegetation, NDVI x B08 (Badgley et al. 2017)",
    fun = function(b) clamp(safe_div(b$B08 - b$B04, b$B08 + b$B04), -1, 1) * b$B08
  ),
  savi = list(
    bands = c("B04", "B08"),
    group = "greenness",
    description = paste("Soil-adjusted vegetation index 1.5 (B08 - B04) / (B08 + B04 + 0.5) (Huete 1988, L = 0.5);",
                        "less sensitive to bright soil and rock under sparse vegetation"),
    fun = function(b) safe_div(1.5 * (b$B08 - b$B04), b$B08 + b$B04 + 0.5)
  ),
  evi2 = list(
    bands = c("B04", "B08"),
    group = "greenness",
    description = paste("Two-band enhanced vegetation index 2.5 (B08 - B04) / (B08 + 2.4 B04 + 1) (Jiang et al. 2008);",
                        "EVI without the blue band, which is the band most affected by haze and by the TM / ETM+ /",
                        "OLI atmospheric-correction differences"),
    fun = function(b) safe_div(2.5 * (b$B08 - b$B04), b$B08 + 2.4 * b$B04 + 1)
  ),
  ndmi = list(
    bands = c("B08", "B11"),
    group = "moisture",
    description = "Normalised difference moisture index (B08 - B11) / (B08 + B11)",
    fun = function(b) clamp(safe_div(b$B08 - b$B11, b$B08 + b$B11), -1, 1)
  ),
  cire = list(
    bands = c("B05", "B07"),
    group = "greenness",
    description = "Red-edge chlorophyll index B07 / B05 - 1 (Gitelson et al. 2003)",
    fun = function(b) safe_div(b$B07, b$B05, eps = 0.01) - 1
  ),
  psri = list(
    bands = c("B02", "B04", "B06"),
    group = "autumn",
    description = paste("Plant senescence reflectance index (B04 - B02) / B06 (Merzlyak et al. 1999);",
                        "carotenoid / chlorophyll ratio, yellowing"),
    fun = function(b) safe_div(b$B04 - b$B02, b$B06, eps = 0.01)
  ),
  ari = list(
    bands = c("B03", "B05"),
    group = "autumn",
    description = paste("Anthocyanin reflectance index 1/B03 - 1/B05 (Gitelson et al. 2001); reddening without",
                        "mARI's NIR factor, which makes mARI follow canopy density. NA for dark pixels"),
    fun = function(b) {
      out <- 1 / b$B03 - 1 / b$B05
      out[!is.finite(out) | b$B03 < 0.01 | b$B05 < 0.01] <- NA
      out
    }
  ),
  mari = list(
    bands = c("B03", "B05", "B07"),
    group = "autumn",
    description = paste("Modified anthocyanin reflectance index (1/B03 - 1/B05) x B07 (Gitelson et al. 2006);",
                        "reddening. NA for dark pixels (B03 or B05 < 0.01), where the reciprocals explode"),
    fun = function(b) {
      out <- (1 / b$B03 - 1 / b$B05) * b$B07
      out[!is.finite(out) | b$B03 < 0.01 | b$B05 < 0.01] <- NA
      out
    }
  ),
  rcc = list(
    bands = c("B02", "B03", "B04"),
    group = "autumn",
    description = "Red chromatic coordinate B04 / (B02 + B03 + B04), as in PhenoCam",
    fun = function(b) safe_div(b$B04, b$B02 + b$B03 + b$B04, eps = 0.003)
  ),
  gcc = list(
    bands = c("B02", "B03", "B04"),
    group = "autumn",
    description = "Green chromatic coordinate B03 / (B02 + B03 + B04), as in PhenoCam",
    fun = function(b) safe_div(b$B03, b$B02 + b$B03 + b$B04, eps = 0.003)
  ),
  nbr = list(
    bands = c("B08", "B12"),
    group = "moisture",
    description = "Normalised burn ratio (B08 - B12) / (B08 + B12): fire scars, disturbance (Landsat)",
    fun = function(b) clamp(safe_div(b$B08 - b$B12, b$B08 + b$B12), -1, 1)
  ),
  bitm = list(
    bands = c("B02", "B03", "B04"),
    group = "diagnostic",
    description = paste("Visible brightness sqrt((B02^2 + B03^2 + B04^2) / 3) (Mathieu et al. 1998): lichen,",
                        "bare ground and rock bright, moss, shrubs and wet ground dark; absolute values need",
                        "harmonisation, so used for relative change"),
    fun = function(b) sqrt((b$B02^2 + b$B03^2 + b$B04^2) / 3)
  ),
  swm = list(
    bands = c("B02", "B03", "B08", "B11"),
    group = "diagnostic",
    description = "Water index (B02 + B03) / (B08 + B11) (Milczarek et al. 2017): water, wet and bare surfaces",
    fun = function(b) safe_div(b$B02 + b$B03, b$B08 + b$B11, eps = 0.005)
  ),
  rgr = list(
    bands = c("B03", "B04"),
    group = "diagnostic",
    description = paste("Red-green ratio log(B04 / B03): reddening and yellowing in autumn where there are no",
                        "red-edge bands (Landsat); NA for dark pixels"),
    fun = function(b) {
      out <- log(b$B04 / b$B03)
      out[!is.finite(out) | b$B03 < 0.005 | b$B04 < 0.005] <- NA
      out
    }
  ),
  ndsi = list(
    bands = c("B03", "B11"),
    group = "screening",
    description = "Normalised difference snow index (B03 - B11) / (B03 + B11), used in screening",
    fun = function(b) clamp(safe_div(b$B03 - b$B11, b$B03 + b$B11), -1, 1)
  )
)

#' Spectral indices available in ruska
#'
#' Lists the indices that [calc_indices()] computes, with the Sentinel-2 bands each needs.
#'
#' The default set for phenology modelling is NDVI, NIRv and NDMI (greenness and moisture) plus
#' PSRI and mARI (autumn yellowing and reddening). RCC and GCC are the chromatic coordinates used by
#' PhenoCam networks, for comparison with ground cameras. CIre is a red-edge chlorophyll index that
#' saturates less than NDVI in dense canopies. NDSI is used in screening, not modelled.
#'
#' Bands B05, B06 and B07 are 20 m bands resampled to 10 m, so the effective resolution of CIre, PSRI
#' and mARI is 20 m.
#'
#' @return A data frame with columns `index`, `group`, `bands` and `description`.
#' @export
#' @examples
#' ruska_indices()
ruska_indices <- function() {
  data.frame(
    index = names(.ruska_indices),
    group = vapply(.ruska_indices, `[[`, character(1), "group"),
    bands = vapply(.ruska_indices, function(x) paste(x$bands, collapse = ", "), character(1)),
    description = vapply(.ruska_indices, `[[`, character(1), "description"),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' Default indices for phenology modelling
#'
#' @param cube Optional `ruska_cube`: only the indices whose bands it holds (a Landsat cube has no
#'   red-edge bands, so NDVI, NIRv and NDMI).
#' @return Character vector of index names: NDVI, NIRv, NDMI, PSRI and mARI.
#' @export
default_indices <- function(cube = NULL) {
  ix <- c("ndvi", "nirv", "ndmi", "psri", "mari")
  if (is.null(cube)) return(ix)
  if (is.character(cube)) cube <- open_cube(cube)
  # only the indices whose bands the cube holds (Landsat has no red-edge bands: no PSRI, mARI)
  have <- intersect(cube$meta$variables, s2_band_order)
  ix[vapply(ix, function(i) all(.ruska_indices[[i]]$bands %in% have), logical(1))]
}

#' Bands needed for a set of indices
#'
#' @param indices Index names (see [ruska_indices()]).
#' @return Character vector of band names, sorted in Sentinel-2 band order.
#' @export
#' @examples
#' index_bands(default_indices())
index_bands <- function(indices) {
  check_indices(indices)
  b <- unique(unlist(lapply(.ruska_indices[indices], `[[`, "bands")))
  b[order(match(b, s2_band_order))]
}

#' Calculate spectral indices
#'
#' Computes indices from surface reflectances on the 0-1 scale (as returned by [read_cube()]).
#' Works elementwise, so the reflectances can be vectors (one pixel's time series) or pixel x date
#' matrices.
#'
#' @param refl A named list (or data frame) of reflectances, one element per band (e.g. `B04`, `B08`).
#' @param indices Index names (see [ruska_indices()]). Default: [default_indices()].
#' @return A named list with one element per index, of the same shape as the reflectances.
#' @export
#' @examples
#' refl <- list(B02 = 0.04, B03 = 0.08, B04 = 0.04, B05 = 0.12, B06 = 0.35, B07 = 0.45,
#'              B08 = 0.48, B11 = 0.24)
#' calc_indices(refl, c("ndvi", "psri", "mari"))
calc_indices <- function(refl, indices = default_indices()) {
  check_indices(indices)
  need <- index_bands(indices)
  miss <- setdiff(need, names(refl))
  if (length(miss)) stop("Bands missing for the indices: ", paste(miss, collapse = ", "), call. = FALSE)
  out <- lapply(.ruska_indices[indices], function(ix) ix$fun(refl))
  names(out) <- indices
  out
}

check_indices <- function(indices) {
  bad <- setdiff(indices, names(.ruska_indices))
  if (length(bad)) {
    stop("Unknown index: ", paste(bad, collapse = ", "), ". Available: ",
         paste(names(.ruska_indices), collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}
