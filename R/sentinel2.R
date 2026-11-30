# ==========================================================================
# Conventions of the Sentinel-2 files written by snowman
#
# ruska reads the files of snowman::extract_sentinel2() and
# snowman::classify_sentinel2() directly, so that it does not depend on
# snowman's heavier dependencies (classifiers, STAC). The conventions below
# mirror snowman's and are tested against snowman::read_sentinel2() when
# snowman is installed (tests/testthat/test-snowman-compat.R).
#
#   <base_dir>/<site>/imagery/<file>.tif          reflectance bands + SCL, INT2U, 0 = no data
#   <base_dir>/<site>/imagery/s2s_final.csv       scene table
#   <base_dir>/<site>/classifications/<file>.tif  class, land, water, snow, cloud, artif (%), INT1U
# ==========================================================================

# Layer order of the images (images of early snowman versions have all 13 layers without names)
s2_band_order <- c("B01", "B02", "B03", "B04", "B05", "B06", "B07", "B08", "B8A", "B09", "B11", "B12", "SCL")
s2_refl_bands <- s2_band_order[1:12]

# Reflectance bands stored in the cube by default: all but the atmospheric bands B01 (aerosol) and
# B09 (water vapour), which describe the atmosphere rather than the surface
s2_cube_bands <- c("B02", "B03", "B04", "B05", "B06", "B07", "B08", "B8A", "B11", "B12")

# Processing baseline 04.00 (from 25 Jan 2022) adds 1000 to the reflectance values
s2_offset_date <- as.Date("2022-01-25")

# Layers of the snowman classifications
s2_class_layers <- c("class", "land", "water", "snow", "cloud", "artif")

# Internal: layer names of a snowman image (unnamed 13-layer images get the default names).
# `r` is an open SpatRaster or a file name.
s2_layer_names <- function(r, file = if (is.character(r)) r else "") {
  if (is.character(r)) r <- terra::rast(r)
  nm <- names(r)
  if (!all(c("B04", "SCL") %in% nm)) {
    if (terra::nlyr(r) != length(s2_band_order)) stop("Unexpected layers in ", file, call. = FALSE)
    nm <- s2_band_order
  }
  nm
}

# Internal: the +1000 reflectance offset of a scene (processing baseline 04.00 and later). The
# baseline from the scene table when known, otherwise the acquisition date.
s2_offset <- function(baseline, date) {
  b <- suppressWarnings(as.numeric(as.character(baseline)))
  ifelse(!is.na(b), ifelse(b >= 4, 1000L, 0L), ifelse(as.Date(date) >= s2_offset_date, 1000L, 0L))
}

# Internal: parts of snowman image file names <sat>_MSIL2A_<tile>_<date>_<procdate>_<time>GMT.tif
s2_parse_files <- function(files) {
  p <- strsplit(basename(files), "_")
  data.frame(
    file = files,
    satid = vapply(p, `[`, character(1), 1),
    tile = vapply(p, `[`, character(1), 3),
    date = as.Date(vapply(p, `[`, character(1), 4), format = "%Y%m%d"),
    time = sub("GMT\\.tif$", "", vapply(p, function(z) z[length(z)], character(1))),
    stringsAsFactors = FALSE
  )
}

#' Read the scene table of a snowman Sentinel-2 site
#'
#' Reads `imagery/s2s_final.csv` written by `snowman::extract_sentinel2()` and adds what ruska needs:
#' acquisition date and time from the file name, the reflectance offset of each scene and whether the
#' image and its classification are on disk.
#'
#' @param site_name Name of the site (the subfolder of `base_dir`).
#' @param base_dir The base Sentinel-2 directory given to snowman (`base_sentinel2_dir`).
#' @return A data frame with one row per scene, sorted by acquisition time.
#' @export
read_scene_table <- function(site_name, base_dir) {
  site_dir <- file.path(base_dir, site_name)
  f <- file.path(site_dir, "imagery", "s2s_final.csv")
  if (!file.exists(f)) stop("Scene table not found: ", f, ". Run snowman::extract_sentinel2() first.", call. = FALSE)
  st <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (!"file" %in% names(st)) stop(f, " has no column 'file'", call. = FALSE)
  parsed <- s2_parse_files(st$file)
  st$satid <- parsed$satid
  st$tile <- parsed$tile
  st$date <- parsed$date
  st$time <- parsed$time
  for (nm in c("PROCESSING_BASELINE", "SUN_ELEVATION", "SUN_AZIMUTH", "RELATIVE_ORBIT", "CLOUD_COVER")) {
    if (!nm %in% names(st)) st[[nm]] <- NA
  }
  st$offset <- s2_offset(st$PROCESSING_BASELINE, st$date)
  st$has_image <- file.exists(file.path(site_dir, "imagery", st$file))
  st$has_class <- file.exists(file.path(site_dir, "classifications", st$file))
  st <- st[order(st$date, st$time), , drop = FALSE]
  rownames(st) <- NULL
  st
}
