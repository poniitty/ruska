# ==========================================================================
# Conventions of the Landsat files written by snowman
#
#   <base_dir>/<site>/imagery/<file>.tif          SR_B*, ST_B*, QA_PIXEL, QA_RADSAT (Collection 2
#                                                 Level-2 digital numbers, INT2U, 0 = no data)
#   <base_dir>/<site>/imagery/lss_final.csv       scene table
#   <base_dir>/<site>/classifications/<file>.tif  class, land, water, snow, cloud, artif (%), INT1U
#   <base_dir>/<site>/predictors/ALOSDEM.tif ...  DEM, slope and land cover of the classifier
#
# File names: <sat>_L2SP_<path><row>_<date>_<procdate>_02_<tier>_<hhmmss>GMT.tif, sat LT04, LT05, LE07,
# LC08, LC09. snowman reprojects every image onto one 30 m grid.
#
# In the ruska cube the Landsat bands are stored under the names of the nearest Sentinel-2 bands
# (blue B02, green B03, red B04, NIR B08, SWIR1 B11, SWIR2 B12) and on the Sentinel-2 scale
# (reflectance x 10000 + 1000, offset 1000 in the scene table), so that the indices, the screening and
# the models work unchanged; the names are a convenience, not a claim of spectral equivalence (the
# sensor differences are dealt with by the models). QA_PIXEL and QA_RADSAT are translated into
# Sen2Cor-like scene classes (SCL), so that the same masks and screening apply.
# ==========================================================================

# Landsat band of each cube band, by sensor family
landsat_band_map <- list(
  TM = c(B02 = "SR_B1", B03 = "SR_B2", B04 = "SR_B3", B08 = "SR_B4", B11 = "SR_B5", B12 = "SR_B7"),
  OLI = c(B02 = "SR_B2", B03 = "SR_B3", B04 = "SR_B4", B08 = "SR_B5", B11 = "SR_B6", B12 = "SR_B7")
)
landsat_cube_bands <- c("B02", "B03", "B04", "B08", "B11", "B12")
# Version of the QA_PIXEL / QA_RADSAT translation; Landsat cubes of other versions are rebuilt
landsat_qa_version <- 2L

# Collection 2 Level-2 surface reflectance scaling
landsat_sr_scale <- 2.75e-05
landsat_sr_offset <- -0.2

# Internal: sensor family of Landsat satellite ids (TM for Landsat 4-5 TM and Landsat 7 ETM+, whose
# bands are numbered alike; OLI for Landsat 8-9)
landsat_family <- function(satid) ifelse(satid %in% c("LC08", "LC09"), "OLI", "TM")

# Internal: instrument of Landsat satellite ids
landsat_instrument <- function(satid) {
  ifelse(satid %in% c("LC08", "LC09"), "OLI", ifelse(satid == "LE07", "ETM", "TM"))
}

# Internal: parts of snowman Landsat file names
landsat_parse_files <- function(files) {
  p <- strsplit(basename(files), "_")
  g <- function(i) vapply(p, function(z) if (length(z) >= i) z[i] else NA_character_, character(1))
  pr <- g(3)
  data.frame(
    file = files, satid = g(1),
    path = as.integer(substr(pr, 1, 3)), row = as.integer(substr(pr, 4, 6)),
    date = as.Date(g(4), format = "%Y%m%d"),
    time = sub("GMT\\.tif$", "", vapply(p, function(z) z[length(z)], character(1))),
    stringsAsFactors = FALSE
  )
}

# Internal: which satellite family a snowman site holds ("sentinel2" or "landsat")
site_platform <- function(site_name, base_dir) {
  img <- file.path(base_dir, site_name, "imagery")
  if (file.exists(file.path(img, "s2s_final.csv"))) return("sentinel2")
  if (file.exists(file.path(img, "lss_final.csv"))) return("landsat")
  stop("No snowman scene table (s2s_final.csv or lss_final.csv) in ", img, call. = FALSE)
}

#' Read the scene table of a snowman Landsat site
#'
#' Reads `imagery/lss_final.csv` written by `snowman::extract_landsat()` and adds what ruska needs:
#' satellite, sensor, WRS path and row, acquisition date and time from the file name, and whether the
#' image and its classification are on disk.
#'
#' @param site_name Name of the site (the subfolder of `base_dir`).
#' @param base_dir The base Landsat directory given to snowman (`base_landsat_dir`).
#' @return A data frame with one row per scene, sorted by acquisition time.
#' @export
read_landsat_scene_table <- function(site_name, base_dir) {
  site_dir <- file.path(base_dir, site_name)
  f <- file.path(site_dir, "imagery", "lss_final.csv")
  if (!file.exists(f)) stop("Scene table not found: ", f, ". Run snowman::extract_landsat() first.", call. = FALSE)
  st <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (!"file" %in% names(st)) stop(f, " has no column 'file'", call. = FALSE)
  parsed <- landsat_parse_files(st$file)
  for (nm in c("satid", "path", "row", "date", "time")) st[[nm]] <- parsed[[nm]]
  for (nm in c("SUN_ELEVATION", "SUN_AZIMUTH", "CLOUD_COVER")) if (!nm %in% names(st)) st[[nm]] <- NA
  st$tile <- sprintf("%03d%03d", st$path, st$row)
  st$RELATIVE_ORBIT <- st$path
  st$PROCESSING_BASELINE <- NA
  st$offset <- 1000L
  st$has_image <- file.exists(file.path(site_dir, "imagery", st$file))
  st$has_class <- file.exists(file.path(site_dir, "classifications", st$file))
  st <- st[order(st$date, st$time), , drop = FALSE]
  rownames(st) <- NULL
  st
}

# Internal: Sen2Cor-like scene classes from Landsat Collection 2 QA_PIXEL (and QA_RADSAT): 0 fill
# (also dropped / terrain-occluded pixels), 1 saturated (clear pixels only), 9 / 8 cloud (high / lower confidence), 3 cloud shadow, 10 cirrus, 11 snow, 6 water,
# 2 dilated cloud (the buffer around clouds: uncertain, judged by the screening, as Sentinel-2
# observations near clouds), 4 clear, 7 none of these. Precedence in that order.
landsat_scl <- function(qa, radsat = NULL) {
  bit <- function(b) !is.na(qa) & bitwAnd(as.integer(qa), bitwShiftL(1L, b)) > 0
  conf <- function(b) ifelse(is.na(qa), 0L, bitwAnd(bitwShiftR(as.integer(qa), b), 3L))
  scl <- rep(7L, length(qa))
  scl[bit(6)] <- 4L
  scl[bit(1)] <- 2L
  scl[bit(7)] <- 6L
  scl[bit(5)] <- 11L
  scl[bit(2)] <- 10L
  scl[bit(4)] <- 3L
  cl <- bit(3)
  scl[cl] <- ifelse(conf(8)[cl] == 3L, 9L, 8L)
  fill <- is.na(qa) | bit(0)
  if (!is.null(radsat)) {
    rs <- ifelse(is.na(radsat), 0L, as.integer(radsat))
    # bits 0-6: band saturation (marks only otherwise clear pixels: bright snow and cloud saturate
    # the TM / ETM+ visible bands often and keep their class); 9: dropped pixel (ETM+); 11: terrain
    # occlusion (OLI): no data
    sat <- bitwAnd(rs, 127L) > 0
    scl[sat & scl %in% c(2L, 4L, 6L, 7L)] <- 1L
    fill <- fill | bitwAnd(rs, bitwShiftL(1L, 9)) > 0 | bitwAnd(rs, bitwShiftL(1L, 11)) > 0
  }
  scl[fill] <- 0L
  scl
}

# Internal: values of a block of rows of a snowman Landsat image as a matrix with Sentinel-2-like
# columns (cube bands on the Sentinel-2 scale with offset 1000, and SCL). img: open SpatRaster with
# layers `lnames`; satid: the image's satellite.
landsat_block <- function(img, lnames, satid, row = 1, nrows = NULL, bands = landsat_cube_bands) {
  map <- landsat_band_map[[landsat_family(satid)]]
  src <- unname(map[bands])
  if (anyNA(src)) stop("No Landsat band for ", paste(bands[is.na(src)], collapse = ", "), call. = FALSE)
  qa_l <- c("QA_PIXEL", if ("QA_RADSAT" %in% lnames) "QA_RADSAT")
  miss <- setdiff(c(src, "QA_PIXEL"), lnames)
  if (length(miss)) stop("Image lacks ", paste(miss, collapse = ", "), call. = FALSE)
  idx <- match(c(src, qa_l), lnames)
  v <- if (is.null(nrows)) terra::values(img[[idx]], mat = TRUE) else
    terra::values(img[[idx]], row = row, nrows = nrows, mat = TRUE)
  refl <- v[, seq_along(src), drop = FALSE] * landsat_sr_scale + landsat_sr_offset
  dn <- round(refl * 10000) + 1000
  dn <- pmin(pmax(dn, 1), 65535)
  out <- cbind(dn, landsat_scl(v[, length(src) + 1], if (length(qa_l) == 2) v[, length(src) + 2]))
  colnames(out) <- c(bands, "SCL")
  storage.mode(out) <- "integer"
  out[out[, "SCL"] == 0L, ] <- NA
  out
}

# Internal: layer names of a snowman Landsat image: its own names where they hold the QA_PIXEL layer,
# otherwise snowman's asset order (surface reflectance, surface temperature, QA)
landsat_layer_names <- function(img, satid) {
  nm <- names(img)
  if ("QA_PIXEL" %in% nm) return(nm)
  def <- if (landsat_family(satid) == "OLI") {
    c(paste0("SR_B", 1:7), "ST_B10", "QA_PIXEL", "QA_RADSAT")
  } else {
    c(paste0("SR_B", c(1:5, 7)), "ST_B6", "QA_PIXEL", "QA_RADSAT")
  }
  if (terra::nlyr(img) == length(def)) return(def)
  if (terra::nlyr(img) == length(def) - 1) return(def[-length(def)])
  stop("Cannot identify the layers of a Landsat image with ", terra::nlyr(img), " unnamed layers",
       call. = FALSE)
}

# Internal: values of a block of rows of an image (whole image when nrows is NULL) as a matrix with
# columns `need` (cube band names and/or "SCL") on the Sentinel-2 scale, for either platform.
image_values <- function(img, lnames, need, platform = "sentinel2", satid = NA, row = 1, nrows = NULL) {
  if (identical(platform, "landsat")) {
    b <- intersect(need, landsat_cube_bands)
    m <- landsat_block(img, lnames, satid, row, nrows, bands = if (length(b)) b else "B04")
    return(m[, need, drop = FALSE])
  }
  idx <- match(need, lnames)
  v <- if (is.null(nrows)) terra::values(img[[idx]], mat = TRUE) else
    terra::values(img[[idx]], row = row, nrows = nrows, mat = TRUE)
  colnames(v) <- need
  v
}

# Internal: bands an image can provide under cube names
image_bands <- function(lnames, platform, satid) {
  if (!identical(platform, "landsat")) return(lnames)
  map <- landsat_band_map[[landsat_family(satid)]]
  c(names(map)[map %in% lnames], if ("QA_PIXEL" %in% lnames) "SCL")
}

# Internal: Landsat Collection 2 QA_PIXEL values from Sen2Cor-like scene classes (the inverse of
# landsat_scl(), for synthetic sites)
landsat_qa_from_scl <- function(scl) {
  b <- function(i) bitwShiftL(1L, i)
  qa <- rep(b(6), length(scl))                                  # clear
  qa[scl %in% 6L] <- b(6) + b(7)                                 # water
  qa[scl %in% 2L] <- b(1)                                        # dilated cloud (uncertain)
  qa[scl %in% 3L] <- b(4)                                        # cloud shadow
  qa[scl %in% 10L] <- b(2)                                       # cirrus
  qa[scl %in% 11L] <- b(5)                                       # snow
  qa[scl %in% 8L] <- b(3) + bitwShiftL(2L, 8)                    # cloud, medium confidence
  qa[scl %in% 9L] <- b(3) + bitwShiftL(3L, 8)                    # cloud, high confidence
  qa[is.na(scl) | scl %in% 0L] <- b(0)                           # fill
  qa
}

#' Simulate a synthetic Landsat site with known truth
#'
#' Runs [simulate_s2_site()] and rewrites its images in the format of snowman's Landsat downloads
#' (Collection 2 Level-2 surface reflectance digital numbers, QA_PIXEL, QA_RADSAT, file names and the
#' scene table `imagery/lss_final.csv`), so that the Landsat route of [build_cube()] can be tested
#' against the same truth. Scenes are assigned to satellites in turn (`sats`), and optional
#' multiplicative sensor biases (`sensor_gain`, per satellite and cube band) let the sensor
#' harmonisation be tested. The grid stays that of the Sentinel-2 site.
#'
#' @param base_dir Directory in which the site folder is written.
#' @param site_name Name of the site (default "synthetic_ls").
#' @param sats Satellites to which the scenes are assigned in turn (default LE07, LC08), or "auto": by
#'   date as in the archive (TM to 1998, TM and ETM+ 1999-2011, ETM+ and OLI 2012-2021, OLI after), or a
#'   data frame with columns `date` and `satid` (e.g. a real site's scenes, with `dates` in `...`).
#' @param sensor_gain Optional named list (by satellite) of named numeric vectors (by cube band, e.g.
#'   `c(B04 = 1.05, B08 = 0.97)`): reflectance multipliers applied to that satellite's scenes.
#' @param keep Optional function(year) giving the probability that a scene of that year is kept, to mimic
#'   the sparse early Landsat record (default NULL: all scenes).
#' @param ... Passed to [simulate_s2_site()] (nrow, ncol, years, revisit, drought_year, trends, seed, ...).
#' @return The truth (as [simulate_s2_site()], with the Landsat scene table), invisibly.
#' @export
simulate_landsat_site <- function(base_dir, site_name = "synthetic_ls", sats = c("LE07", "LC08"),
                                  sensor_gain = NULL, keep = NULL, ...) {
  tmp <- tempfile("s2sim")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  truth <- suppressMessages(simulate_s2_site(tmp, site_name = "s2", ...))
  s2_dir <- file.path(tmp, "s2")
  st <- truth$scenes
  if (!is.null(keep)) {
    yr <- as.integer(format(as.Date(st$date), "%Y"))
    kp <- stats::runif(nrow(st)) < keep(yr)
    st <- st[kp, , drop = FALSE]
    truth$contamination <- truth$contamination[, kp, drop = FALSE]
  }
  site_dir <- file.path(base_dir, site_name)
  img_dir <- file.path(site_dir, "imagery")
  cls_dir <- file.path(site_dir, "classifications")
  dir.create(img_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cls_dir, recursive = TRUE, showWarnings = FALSE)
  ns <- nrow(st)
  satid <- if (is.data.frame(sats)) {
    sats$satid[match(format(as.Date(st$date)), format(as.Date(sats$date)))]
  } else if (identical(sats, "auto")) landsat_era_sats(as.Date(st$date)) else rep_len(sats, ns)
  path <- ifelse(seq_len(ns) %% 2 == 0, 196L, 197L)
  time <- "095500"
  date <- as.Date(st$date)
  files <- sprintf("%s_L2SP_%03d%03d_%s_%s_02_T1_%sGMT.tif", satid, path, 11L, format(date, "%Y%m%d"),
                   format(date + 10, "%Y%m%d"), time)
  for (j in seq_len(ns)) {
    img <- terra::rast(file.path(s2_dir, "imagery", st$file[j]))
    names(img) <- s2_band_order
    v <- terra::values(img, mat = TRUE)
    off <- s2_offset(st$PROCESSING_BASELINE[j], date[j])
    fam <- landsat_family(satid[j])
    map <- landsat_band_map[[fam]]
    lyr <- if (fam == "OLI") c(paste0("SR_B", 1:7), "ST_B10", "QA_PIXEL", "QA_RADSAT") else
      c(paste0("SR_B", c(1:5, 7)), "ST_B6", "QA_PIXEL", "QA_RADSAT")
    out <- matrix(NA_real_, nrow(v), length(lyr), dimnames = list(NULL, lyr))
    for (b in names(map)) {
      refl <- (v[, b] - off) / 10000
      g <- sensor_gain[[satid[j]]]
      if (!is.null(g) && b %in% names(g)) refl <- refl * g[[b]]
      out[, map[[b]]] <- round((refl - landsat_sr_offset) / landsat_sr_scale)
    }
    if (fam == "OLI") out[, "SR_B1"] <- out[, "SR_B2"]          # coastal: a copy of blue
    st_lyr <- if (fam == "OLI") "ST_B10" else "ST_B6"
    out[, st_lyr] <- round((275 - 149) / 0.00341802)             # 275 K, not used
    out[, "QA_PIXEL"] <- landsat_qa_from_scl(v[, "SCL"])
    out[, "QA_RADSAT"] <- 0
    fill <- is.na(v[, "SCL"]) | v[, "SCL"] == 0
    out[fill, setdiff(lyr, "QA_PIXEL")] <- NA
    out[, setdiff(lyr, c("QA_PIXEL", "QA_RADSAT"))] <- pmin(pmax(out[, setdiff(lyr, c("QA_PIXEL", "QA_RADSAT"))], 1), 65535)
    r <- terra::rast(img[[1]], nlyrs = length(lyr))
    terra::values(r) <- out
    names(r) <- lyr
    terra::writeRaster(r, file.path(img_dir, files[j]), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
    file.copy(file.path(s2_dir, "classifications", st$file[j]), file.path(cls_dir, files[j]), overwrite = TRUE)
  }
  lss <- data.frame(
    file = files, id = sub("\\.tif$", "", files), DATE_ACQUIRED = format(date), CLOUD_COVER = st$CLOUD_COVER,
    SUN_ELEVATION = st$SUN_ELEVATION, area = 1, collection = "landsat-c2-l2", tier = "T1", satid = satid,
    path = path, row = 11L, date = format(date), time = time, stringsAsFactors = FALSE
  )
  utils::write.csv(lss, file.path(img_dir, "lss_final.csv"), row.names = FALSE)
  truth$scenes <- cbind(lss, PROCESSING_BASELINE_S2 = st$PROCESSING_BASELINE)
  saveRDS(truth, file.path(site_dir, "truth.rds"))
  message("Synthetic Landsat site written: ", site_dir, " (", ns, " scenes)")
  invisible(truth)
}

# Internal: satellites by date, alternating where two were in orbit (for synthetic sites)
landsat_era_sats <- function(dates) {
  y <- as.integer(format(dates, "%Y"))
  alt <- seq_along(dates) %% 2 == 0
  ifelse(y < 1999, "LT05", ifelse(y <= 2011, ifelse(alt, "LT05", "LE07"),
         ifelse(y <= 2021, ifelse(alt | y == 2012, "LE07", "LC08"), ifelse(alt, "LC08", "LC09"))))
}
