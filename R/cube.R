# ==========================================================================
# Stage 0: the data cube
#
# One multi-layer GeoTIFF per variable, with one layer per scene (in time
# order), plus a scene table. The pixel-wise stages read blocks of rows from
# these files as pixel x scene matrices (read_cube()).
#
#   <cube dir>/B02.tif ... B12.tif   raw digital numbers (INT2U, 0 = no data); the per-scene
#                                    reflectance offset is in scenes.csv and is removed by read_cube()
#   <cube dir>/SCL.tif               Sen2Cor scene classification (INT1U)
#   <cube dir>/p_cloud.tif, p_snow.tif, p_water.tif
#                                    snowman classifier probabilities (%, INT1U)
#   <cube dir>/dist_cloud.tif, dist_snow.tif
#                                    distance (pixels, chessboard metric) to the nearest cloud or
#                                    cloud-shadow pixel / snow pixel, capped at max_buffer; 255 =
#                                    farther (INT1U)
#   <cube dir>/scenes.csv            one row per layer
#   <cube dir>/cube.rds              settings and grid
#
# The reflectances are stored raw and the masks as probabilities and
# distances, so that the masking thresholds can be changed in qa_weights()
# without rebuilding the cube.
# ==========================================================================

# SCL classes counted as cloud or cloud shadow, and as snow, for the distance layers
scl_cloud_classes <- c(3L, 8L, 9L, 10L)
scl_snow_classes <- 11L

#' Build the data cube of a site from snowman's Sentinel-2 outputs
#'
#' Stacks the images downloaded by `snowman::extract_sentinel2()` and the classifications of
#' `snowman::classify_sentinel2()` into one multi-layer file per variable (one layer per scene), and
#' derives the distance of each pixel to the nearest cloud and snow pixel. This is the input of all
#' later stages.
#'
#' The reflectance bands are stored as raw digital numbers; [read_cube()] removes the +1000 offset of
#' processing baseline 04.00 and later and returns reflectances on the 0-1 scale. The masks are stored
#' as the snowman probabilities, the SCL classes and the distances, so that masking thresholds are set
#' later in [qa_weights()] without rebuilding the cube.
#'
#' A pixel counts as cloud for `dist_cloud` when its SCL class is cloud shadow, cloud (medium or high
#' probability) or thin cirrus (3, 8, 9, 10), or when the snowman cloud probability is at least
#' `cloud_prob`. It counts as snow for `dist_snow` when its SCL class is snow (11), the snowman snow
#' probability is at least `snow_prob`, or its NDSI exceeds `ndsi_snow` with NIR reflectance above
#' 0.11 (the classic spectral snow test, which separates snow from water).
#'
#' The snowman classification is optional. Without it (`classification = "none"`, or for scenes not
#' classified with `"auto"`), the masks rest on SCL and the spectral snow test only. That is faster to
#' set up, but SCL detects snow, cloud over snow and thin cloud less reliably in snowy landscapes, so
#' more contaminated observations reach the later stages and the screening has more to do.
#'
#' @param site_name Name of the site (the subfolder of `base_dir`).
#' @param base_dir The base Sentinel-2 directory given to snowman (`base_sentinel2_dir`).
#' @param bands Reflectance bands to store. Default: all but the atmospheric bands B01 and B09.
#' @param cloud_prob,snow_prob Snowman probabilities (%) from which a pixel counts as cloud or snow
#'   in the distance layers (defaults 50 and 10).
#' @param max_buffer Largest distance (pixels) recorded in the distance layers (default 10, i.e.
#'   100 m); farther pixels get 255.
#' @param classification Use of the snowman classifications: `"auto"` (default) uses them for the
#'   scenes that have one, `"require"` leaves out scenes without one, `"none"` ignores them and masks
#'   with SCL and the spectral snow test only.
#' @param ndsi_snow NDSI above which a pixel (with NIR > 0.11) counts as snow in `dist_snow`
#'   (default 0.4); NA disables the spectral test.
#' @param out_dir Directory of the cube. Default `<base_dir>/<site_name>/ruska/cube`.
#' @param workers Number of parallel workers for the distance layers (default 1).
#' @param force Rebuild even if a cube with the same scenes exists.
#' @return The cube (a `ruska_cube` object, see [open_cube()]), invisibly.
#' @export
build_cube <- function(site_name, base_dir, bands = s2_cube_bands, cloud_prob = 50, snow_prob = 10,
                       max_buffer = 10, classification = c("auto", "require", "none"), ndsi_snow = 0.4,
                       out_dir = file.path(base_dir, site_name, "ruska", "cube"),
                       workers = 1, force = FALSE) {
  if (max_buffer < 1 || max_buffer > 254) stop("max_buffer must be between 1 and 254", call. = FALSE)
  classification <- match.arg(classification)
  img_dir <- file.path(base_dir, site_name, "imagery")
  cls_dir <- file.path(base_dir, site_name, "classifications")

  st <- read_scene_table(site_name, base_dir)
  st <- st[st$has_image, , drop = FALSE]
  n_nocls <- sum(!st$has_class)
  if (classification == "require" && n_nocls > 0) {
    message(n_nocls, " scene(s) without a classification left out (run snowman::classify_sentinel2())")
    st <- st[st$has_class, , drop = FALSE]
  } else if (classification == "auto" && n_nocls > 0) {
    message(n_nocls, " of ", nrow(st), " scene(s) have no snowman classification: they are masked with ",
            "SCL and the spectral snow test only")
  }
  if (classification == "none") st$has_class <- FALSE
  if (nrow(st) == 0) stop("No scenes to stack in ", img_dir, call. = FALSE)

  # bands of each image; scenes lacking requested bands are left out
  bad_b <- setdiff(bands, s2_refl_bands)
  if (length(bad_b)) stop("Unknown bands: ", paste(bad_b, collapse = ", "), call. = FALSE)
  # each image is opened once; its layers are then subset without reopening the file
  imgs <- lapply(file.path(img_dir, st$file), terra::rast)
  lnames <- lapply(seq_along(imgs), function(k) s2_layer_names(imgs[[k]], st$file[k]))
  need <- unique(c(bands, "SCL", if (!is.na(ndsi_snow)) c("B03", "B08", "B11")))
  lacks <- vapply(lnames, function(nm) !all(need %in% nm), logical(1))
  if (any(lacks)) {
    message(sum(lacks), " scene(s) left out: their images lack some of the bands ",
            paste(need, collapse = ", "), " (download them with bands = \"all\")")
    st <- st[!lacks, , drop = FALSE]
    lnames <- lnames[!lacks]
    imgs <- imgs[!lacks]
  }
  if (nrow(st) == 0) stop("No scenes have all the bands requested", call. = FALSE)

  # all images must share the grid (snowman writes them on one grid)
  tmpl <- imgs[[1]][[1]]
  same <- vapply(imgs, function(r) {
    isTRUE(terra::compareGeom(tmpl, r, stopOnError = FALSE, messages = FALSE))
  }, logical(1))
  if (!all(same)) stop(sum(!same), " image(s) are not on the grid of the first image, e.g. ",
                       st$file[!same][1], call. = FALSE)

  st$key <- paste(st$date, st$time, st$satid, sep = "_")
  if (anyDuplicated(st$key)) stop("Duplicated acquisitions in the scene table", call. = FALSE)

  # an existing cube with the same scenes and settings is reused
  settings <- list(bands = bands, cloud_prob = cloud_prob, snow_prob = snow_prob, max_buffer = max_buffer,
                   classification = classification, ndsi_snow = ndsi_snow)
  if (!force && file.exists(file.path(out_dir, "cube.rds"))) {
    old <- open_cube(out_dir)
    if (identical(old$scenes$key, st$key) && identical(old$scenes$has_class, st$has_class) &&
        identical(old$meta$settings, settings)) {
      message("Cube is up to date: ", out_dir)
      return(invisible(old))
    }
    message("Scenes or settings changed: the cube is rebuilt")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  img_files <- file.path(img_dir, st$file)
  cls_files <- file.path(cls_dir, st$file)
  wopt <- c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER")

  # 1. reflectance bands and SCL: a restack of the image layers (no arithmetic, so terra streams it)
  for (b in c(bands, "SCL")) {
    lyrs <- lapply(seq_along(imgs), function(k) imgs[[k]][[match(b, lnames[[k]])]])
    r <- terra::rast(lyrs)
    names(r) <- st$key
    if (b == "SCL") {
      terra::writeRaster(r, file.path(out_dir, "SCL.tif"), datatype = "INT1U", NAflag = 255,
                         overwrite = TRUE, gdal = wopt)
    } else {
      terra::writeRaster(r, file.path(out_dir, paste0(b, ".tif")), datatype = "INT2U", NAflag = 0,
                         overwrite = TRUE, gdal = wopt)
    }
    rm(r, lyrs)
  }
  message("Reflectance bands and SCL stacked: ", nrow(st), " scenes")

  # 2. snowman probabilities
  has_cls <- st$has_class
  clss <- lapply(seq_along(cls_files), function(k) if (has_cls[k]) terra::rast(cls_files[k]) else NULL)
  empty <- terra::rast(tmpl, vals = NA)
  for (p in c("cloud", "snow", "water")) {
    lyrs <- lapply(seq_along(cls_files), function(k) if (has_cls[k]) clss[[k]][[p]] else empty)
    r <- terra::rast(lyrs)
    names(r) <- st$key
    terra::writeRaster(r, file.path(out_dir, paste0("p_", p, ".tif")), datatype = "INT1U", NAflag = 255,
                       overwrite = TRUE, gdal = wopt)
    rm(r, lyrs)
  }

  # 3. distances to cloud and snow, scene by scene (in parallel), then stacked
  tmp_dir <- file.path(out_dir, "tmp_dist")
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  stats <- future.apply::future_lapply(seq_len(nrow(st)), function(k) {
    scene_masks(img_file = img_files[k], lnames = lnames[[k]], offset = st$offset[k],
                cls_file = if (has_cls[k]) cls_files[k] else NA_character_, ndsi_snow = ndsi_snow,
                out_cloud = file.path(tmp_dir, sprintf("cloud_%05d.tif", k)),
                out_snow = file.path(tmp_dir, sprintf("snow_%05d.tif", k)),
                cloud_prob = cloud_prob, snow_prob = snow_prob, max_buffer = max_buffer)
  }, future.seed = TRUE)
  stats <- do.call(rbind, stats)
  for (v in c("cloud", "snow")) {
    r <- terra::rast(file.path(tmp_dir, sprintf("%s_%05d.tif", v, seq_len(nrow(st)))))
    names(r) <- st$key
    terra::writeRaster(r, file.path(out_dir, paste0("dist_", v, ".tif")), datatype = "INT1U", NAflag = 255,
                       overwrite = TRUE, gdal = wopt)
    rm(r)
  }

  # 4. scene table and settings
  n_cells <- terra::ncell(tmpl)
  scenes <- data.frame(
    layer = seq_len(nrow(st)), key = st$key, file = st$file, date = st$date, time = st$time,
    year = as.integer(format(st$date, "%Y")), doy = as.integer(format(st$date, "%j")),
    sensor = "S2", satid = st$satid, tile = st$tile, relative_orbit = st$RELATIVE_ORBIT,
    sun_elevation = st$SUN_ELEVATION, sun_azimuth = st$SUN_AZIMUTH,
    baseline = st$PROCESSING_BASELINE, offset = st$offset, has_class = st$has_class,
    valid_fraction = stats$n_valid / n_cells,
    cloud_fraction = stats$n_cloud / pmax(stats$n_valid, 1),
    snow_fraction = stats$n_snow / pmax(stats$n_valid, 1),
    stringsAsFactors = FALSE
  )
  utils::write.csv(scenes, file.path(out_dir, "scenes.csv"), row.names = FALSE)
  meta <- list(
    ruska_version = as.character(utils::packageVersion("ruska")), created = Sys.time(),
    site_name = site_name, base_dir = normalizePath(base_dir), settings = settings,
    variables = c(bands, "SCL", "p_cloud", "p_snow", "p_water", "dist_cloud", "dist_snow"),
    nrow = terra::nrow(tmpl), ncol = terra::ncol(tmpl), crs = terra::crs(tmpl),
    extent = as.vector(terra::ext(tmpl)), res = terra::res(tmpl)
  )
  saveRDS(meta, file.path(out_dir, "cube.rds"))
  message("Cube written: ", out_dir, " (", nrow(scenes), " scenes, ", meta$nrow, " x ", meta$ncol, " pixels)")
  invisible(open_cube(out_dir))
}

# Internal: cloud and snow distance layers of one scene, written to out_cloud / out_snow.
# Returns the numbers of valid, cloud and snow pixels.
scene_masks <- function(img_file, lnames, offset, cls_file, out_cloud, out_snow, cloud_prob, snow_prob,
                        max_buffer, ndsi_snow = NA) {
  img <- terra::rast(img_file)
  scl_r <- img[[match("SCL", lnames)]]
  scl <- terra::as.matrix(scl_r, wide = TRUE)
  valid <- !is.na(scl) & scl != 0
  cloud <- valid & scl %in% scl_cloud_classes
  snow <- valid & scl %in% scl_snow_classes
  if (!is.na(ndsi_snow)) {
    refl <- function(b) pmax(terra::as.matrix(img[[match(b, lnames)]], wide = TRUE) - offset, 1) / 10000
    g <- refl("B03")
    nir <- refl("B08")
    swir <- refl("B11")
    ndsi <- (g - swir) / (g + swir)
    snow <- snow | (valid & !is.na(ndsi) & ndsi > ndsi_snow & nir > 0.11)
  }
  if (!is.na(cls_file)) {
    pc <- terra::as.matrix(terra::rast(cls_file, lyrs = "cloud"), wide = TRUE)
    ps <- terra::as.matrix(terra::rast(cls_file, lyrs = "snow"), wide = TRUE)
    cloud <- cloud | (valid & !is.na(pc) & pc >= cloud_prob)
    snow <- snow | (valid & !is.na(ps) & ps >= snow_prob)
  }
  for (v in c("cloud", "snow")) {
    d <- capped_distance(if (v == "cloud") cloud else snow, max_buffer)
    out <- terra::rast(scl_r)
    terra::values(out) <- as.vector(t(d))
    terra::writeRaster(out, if (v == "cloud") out_cloud else out_snow, datatype = "INT1U",
                       NAflag = 255, overwrite = TRUE)
  }
  data.frame(n_valid = sum(valid), n_cloud = sum(cloud), n_snow = sum(snow))
}

# Internal: 3 x 3 dilation of a logical matrix (separable: rows, then columns)
dilate3 <- function(m) {
  nr <- nrow(m)
  nc <- ncol(m)
  r <- m
  if (nc > 1) {
    r[, -1] <- r[, -1] | m[, -nc]
    r[, -nc] <- r[, -nc] | m[, -1]
  }
  out <- r
  if (nr > 1) {
    out[-1, ] <- out[-1, ] | r[-nr, ]
    out[-nr, ] <- out[-nr, ] | r[-1, ]
  }
  out
}

# Internal: chessboard distance (pixels) to the nearest TRUE cell, capped at max_buffer
# (cells farther away get 255)
capped_distance <- function(m, max_buffer) {
  m[is.na(m)] <- FALSE
  d <- matrix(255L, nrow(m), ncol(m))
  d[m] <- 0L
  if (!any(m)) return(d)
  cur <- m
  for (k in seq_len(max_buffer)) {
    nxt <- dilate3(cur)
    d[nxt & !cur] <- k
    cur <- nxt
    if (all(cur)) break
  }
  d
}

# Internal: sets a multisession plan for `workers` > 1 unless a parallel plan is already active;
# returns a function restoring the previous plan
set_workers <- function(workers) {
  if (workers > 1 && future::nbrOfWorkers() <= 1) {
    old <- future::plan(future::multisession, workers = workers)
    return(function() future::plan(old))
  }
  function() invisible(NULL)
}

#' Open an existing data cube
#'
#' @param dir Directory of the cube (see [build_cube()]), or a `ruska_cube` object (returned as is).
#' @return A `ruska_cube` object: a list with `dir`, `scenes` (the scene table, one row per layer)
#'   and `meta` (settings and grid).
#' @export
open_cube <- function(dir) {
  if (inherits(dir, "ruska_cube")) return(dir)
  f <- file.path(dir, "cube.rds")
  if (!file.exists(f)) stop("No cube in ", dir, " (cube.rds missing). Run build_cube() first.", call. = FALSE)
  meta <- readRDS(f)
  scenes <- utils::read.csv(file.path(dir, "scenes.csv"), stringsAsFactors = FALSE)
  scenes$date <- as.Date(scenes$date)
  structure(list(dir = normalizePath(dir), scenes = scenes, meta = meta), class = "ruska_cube")
}

#' @export
print.ruska_cube <- function(x, ...) {
  s <- x$scenes
  cat("ruska data cube:", x$meta$site_name, "\n")
  cat("  ", x$dir, "\n", sep = "")
  cat("  ", x$meta$nrow, " x ", x$meta$ncol, " pixels at ", paste(x$meta$res, collapse = " x "), " m\n", sep = "")
  cat("  ", nrow(s), " scenes, ", format(min(s$date)), " to ", format(max(s$date)), " (",
      length(unique(s$year)), " years)\n", sep = "")
  cat("  bands: ", paste(x$meta$settings$bands, collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' Split a cube into blocks of rows
#'
#' The pixel-wise stages process the cube block by block (one block per parallel task). A block is a
#' set of whole raster rows.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param max_cells Approximate maximum number of pixels per block (default 50000).
#' @return A data frame with one row per block: `block`, `row` (first row), `nrows`, `first_cell`
#'   and `ncells`.
#' @export
cube_blocks <- function(cube, max_cells = 50000) {
  cube <- open_cube(cube)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  rows_per <- max(1, floor(max_cells / nc))
  start <- seq(1, nr, by = rows_per)
  nrows <- pmin(rows_per, nr - start + 1)
  data.frame(block = seq_along(start), row = start, nrows = nrows,
             first_cell = (start - 1) * nc + 1, ncells = nrows * nc)
}

#' Read a block of the data cube
#'
#' Reads whole rows of the cube as pixel x scene matrices: one matrix per variable, with one row per
#' pixel (in cell order) and one column per scene (in time order, as in `cube$scenes`).
#'
#' Reflectances are returned on the 0-1 scale, harmonised over processing baselines (the +1000 offset
#' of baseline 04.00 and later is removed, with a minimum of 1 digital number, as in snowman).
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param row First row to read (default 1).
#' @param nrows Number of rows (default: to the last row).
#' @param bands Reflectance bands to read (default: all bands of the cube).
#' @param qa Read the quality layers (SCL, snowman probabilities, distances)? Default TRUE.
#' @return A list with `cells` (cell numbers), `row`, `nrows`, `scenes` (the scene table), `refl` (a
#'   named list of reflectance matrices) and, if `qa = TRUE`, `qa` (a named list of matrices `SCL`,
#'   `p_cloud`, `p_snow`, `p_water`, `dist_cloud`, `dist_snow`).
#' @export
read_cube <- function(cube, row = 1, nrows = NULL, bands = NULL, qa = TRUE) {
  cube <- open_cube(cube)
  if (is.null(nrows)) nrows <- cube$meta$nrow - row + 1
  if (row < 1 || row + nrows - 1 > cube$meta$nrow) stop("Rows outside the cube", call. = FALSE)
  if (is.null(bands)) bands <- cube$meta$settings$bands
  miss <- setdiff(bands, cube$meta$settings$bands)
  if (length(miss)) stop("Bands not in the cube: ", paste(miss, collapse = ", "), call. = FALSE)
  rd <- function(v) {
    r <- terra::rast(file.path(cube$dir, paste0(v, ".tif")))
    m <- terra::values(r, row = row, nrows = nrows, mat = TRUE)
    dimnames(m) <- NULL
    m
  }
  off <- cube$scenes$offset
  refl <- lapply(bands, function(b) {
    m <- rd(b)
    m <- pmax(sweep(m, 2, off, "-"), 1) / 10000
    m
  })
  names(refl) <- bands
  first <- (row - 1) * cube$meta$ncol + 1
  out <- list(cells = seq.int(first, length.out = nrows * cube$meta$ncol), row = row, nrows = nrows,
              scenes = cube$scenes, refl = refl)
  if (qa) {
    qv <- c("SCL", "p_cloud", "p_snow", "p_water", "dist_cloud", "dist_snow")
    out$qa <- stats::setNames(lapply(qv, rd), qv)
    # far from any cloud or snow pixel (255) is stored as NA in INT1U with NAflag 255
    for (v in c("dist_cloud", "dist_snow")) out$qa[[v]][is.na(out$qa[[v]])] <- 255L
  }
  out
}

#' Observation weights from the quality layers
#'
#' Turns the quality layers of a cube block into weights in 0-1 (currently 0 or 1): an observation is
#' kept when its SCL class is accepted, the snowman cloud, snow and water probabilities are low enough,
#' it is far enough from cloud and snow pixels, the sun is high enough and all reflectances are present.
#'
#' Defaults: SCL classes 4 (vegetation), 5 (not vegetated) and 7 (unclassified) are accepted; 2 (dark
#' area pixels, often topographic or cloud shadow) is not. SCL is needed besides the snowman
#' probabilities because the snowman classifier deliberately classifies hazy pixels as land, while
#' haze changes index values strongly. A pixel within `min_dist_snow` pixels of snow is dropped, so that
#' sub-pixel snow at the edges of snow patches does not lower the indices.
#'
#' The probability thresholds apply only to scenes with a snowman classification (`has_class` in the
#' scene table); scenes without one are masked with SCL, the distances and the NDSI test only.
#'
#' @param block A block read with [read_cube()] (`qa = TRUE`).
#' @param scl_ok Accepted SCL classes.
#' @param max_p_cloud,max_p_snow,max_p_water Largest accepted snowman probabilities (%).
#' @param min_dist_cloud,min_dist_snow Smallest accepted distances (pixels) to cloud and snow pixels
#'   (as defined when the cube was built). 0 disables the buffer.
#' @param max_ndsi Largest accepted NDSI (default 0). Green vegetation and bare ground have clearly
#'   negative NDSI; a pixel with even 15-20 % snow cover, or bright cloud, comes near zero or above.
#'   NA disables the test.
#' @param min_sun Smallest accepted sun elevation (degrees); scenes with lower sun get weight 0. NA
#'   sun elevations are accepted.
#' @return A pixel x scene matrix of weights (0 or 1).
#' @export
qa_weights <- function(block, scl_ok = c(4L, 5L, 7L), max_p_cloud = 30, max_p_snow = 5, max_p_water = 50,
                       min_dist_cloud = 3, min_dist_snow = 1, max_ndsi = 0, min_sun = 5) {
  q <- block$qa
  if (is.null(q)) stop("The block has no quality layers: read it with qa = TRUE", call. = FALSE)
  ok <- !is.na(q$SCL) & q$SCL %in% scl_ok &
    q$dist_cloud >= min_dist_cloud & q$dist_snow >= min_dist_snow
  # snowman probabilities: only for the scenes that have a classification
  has_class <- block$scenes$has_class
  if (is.null(has_class)) has_class <- rep(TRUE, ncol(ok))
  has_class <- as.logical(has_class)
  if (any(has_class)) {
    pc <- has_class
    ok[, pc] <- ok[, pc] &
      !is.na(q$p_cloud[, pc]) & q$p_cloud[, pc] <= max_p_cloud &
      !is.na(q$p_snow[, pc]) & q$p_snow[, pc] <= max_p_snow &
      !is.na(q$p_water[, pc]) & q$p_water[, pc] <= max_p_water
  }
  # spectral guard against sub-pixel snow and bright cloud: vegetation and bare ground have negative NDSI
  if (!is.na(max_ndsi)) {
    if (!all(c("B03", "B11") %in% names(block$refl))) {
      stop("max_ndsi needs bands B03 and B11 in the block (read them, or set max_ndsi = NA)", call. = FALSE)
    }
    g <- block$refl$B03
    sw <- block$refl$B11
    ndsi <- (g - sw) / (g + sw)
    ok <- ok & !is.na(ndsi) & ndsi <= max_ndsi
  }
  for (b in block$refl) ok <- ok & !is.na(b)
  sun <- block$scenes$sun_elevation
  low_sun <- !is.na(sun) & sun < min_sun
  if (any(low_sun)) ok[, low_sun] <- FALSE
  w <- matrix(as.numeric(ok), nrow(ok), ncol(ok))
  w
}

#' Time series of one pixel
#'
#' Extracts the reflectances, indices, quality layers and weights of one pixel, for inspection and
#' plotting.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param x,y Coordinates of the pixel in the cube's coordinate system, or `cell` instead.
#' @param cell Cell number of the pixel (alternative to `x`, `y`).
#' @param indices Indices to compute (default [default_indices()]).
#' @param ... Arguments passed to [qa_weights()].
#' @return A data frame with one row per scene.
#' @export
pixel_series <- function(cube, x = NULL, y = NULL, cell = NULL, indices = default_indices(), ...) {
  cube <- open_cube(cube)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  if (is.null(cell)) {
    if (is.null(x) || is.null(y)) stop("Give x and y, or cell", call. = FALSE)
    cell <- terra::cellFromXY(tmpl, cbind(x, y))
  }
  if (length(cell) != 1 || is.na(cell)) stop("One pixel inside the cube is needed", call. = FALSE)
  rc <- terra::rowColFromCell(tmpl, cell)
  blk <- read_cube(cube, row = rc[1], nrows = 1)
  j <- rc[2]
  sub <- function(m) m[j, , drop = FALSE]
  blk$refl <- lapply(blk$refl, sub)
  blk$qa <- lapply(blk$qa, sub)
  w <- qa_weights(blk, ...)
  bands <- intersect(index_bands(indices), names(blk$refl))
  ind <- calc_indices(blk$refl, indices)
  out <- cube$scenes[, c("date", "doy", "year", "satid", "relative_orbit", "sun_elevation")]
  for (b in names(blk$refl)) out[[b]] <- as.vector(blk$refl[[b]])
  for (i in names(ind)) out[[i]] <- as.vector(ind[[i]])
  for (v in names(blk$qa)) out[[v]] <- as.vector(blk$qa[[v]])
  out$weight <- as.vector(w)
  out$cell <- cell
  out
}
