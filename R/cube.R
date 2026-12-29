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
#                                    distance (pixels, chessboard metric) to the nearest cloud pixel
#                                    / snow pixel, capped at max_buffer; 255 = farther (INT1U)
#   <cube dir>/scenes.csv            one row per layer
#   <cube dir>/cube.rds              settings and grid
#
# The reflectances are stored raw and the masks as probabilities and
# distances, so that the masking thresholds can be changed in qa_classes()
# without rebuilding the cube.
# ==========================================================================

# SCL classes counted as cloud, and as snow, for the distance layers. Cloud shadow (3) and thin cirrus
# (10) are not: Sen2Cor flags them often where there is neither (e.g. dark dense vegetation, steep
# terrain), so they are left to the screening (qa_classes() marks them uncertain)
scl_cloud_classes <- c(8L, 9L)
# Version of the cube layout; cubes of other versions are rebuilt
cube_format <- 2L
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
#' A pixel counts as cloud for `dist_cloud` when its SCL class is cloud (medium or high probability,
#' 8 or 9) or when the snowman cloud probability is at least `cloud_prob`. Cloud shadow and thin
#' cirrus (SCL 3, 10) are not counted, because Sen2Cor flags them often where there is neither; they are
#' judged in the screening ([screen_cube()]). It counts as snow for `dist_snow` when its SCL class is snow (11), the snowman snow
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
#' @param memmax Approximate memory (GB) used for the blocks of rows written at a time (default 2).
#' @param force Rebuild even if a cube with the same scenes exists.
#' @param geometry Run [geometry_check()] on the cube (default TRUE; also on an existing up-to-date cube that
#'   has not been checked, or whose snowman geolocation status has changed). Where `snowman::locate_landsat()`
#'   (version 0.3.0 or later) has checked the site, this only takes its result over. The cube keeps snowman's
#'   geolocation columns (`geo_status`, `geo_dx`, `geo_dy`, `geo_x`, `geo_y`, ...) and the
#'   file times of the images and classifications it was built from; a cube whose files changed (a scene
#'   relocated and downloaded again, a classification redone) is rebuilt, and so is one with whole-pixel shifts of
#'   ruska's own check once snowman has checked the site. Scenes that fail it are rejected in [qa_classes()].
#' @param geometry_args Arguments passed to [geometry_check()].
#' @return The cube (a `ruska_cube` object, see [open_cube()]), invisibly.
#' @examples
#' \dontrun{
#' # snowman's files in <base_dir>/<site>/imagery and classifications/
#' cube <- build_cube("kilpisjarvi", "/scratch/project/sites", workers = 8)
#' # Landsat: the geometry check runs by default (geometry = TRUE)
#' cube <- open_cube("/scratch/project/sites/kilpisjarvi/ruska/cube")   # later sessions
#' }
#' @export
build_cube <- function(site_name, base_dir, bands = NULL, cloud_prob = 50, snow_prob = 10,
                       max_buffer = 10, classification = c("auto", "require", "none"), ndsi_snow = 0.4,
                       out_dir = file.path(base_dir, site_name, "ruska", "cube"),
                       workers = 1, memmax = 2, force = FALSE, geometry = TRUE, geometry_args = list()) {
  if (max_buffer < 1 || max_buffer > 254) stop("max_buffer must be between 1 and 254", call. = FALSE)
  classification <- match.arg(classification)
  img_dir <- file.path(base_dir, site_name, "imagery")
  cls_dir <- file.path(base_dir, site_name, "classifications")

  platform <- site_platform(site_name, base_dir)
  if (is.null(bands)) bands <- if (platform == "landsat") landsat_cube_bands else s2_cube_bands
  st <- if (platform == "landsat") read_landsat_scene_table(site_name, base_dir) else
    read_scene_table(site_name, base_dir)
  st <- st[st$has_image, , drop = FALSE]
  n_nocls <- sum(!st$has_class)
  if (classification == "require" && n_nocls > 0) {
    message(n_nocls, " scene(s) without a classification left out (run snowman's classifier)")
    st <- st[st$has_class, , drop = FALSE]
  } else if (classification == "auto" && n_nocls > 0) {
    message(n_nocls, " of ", nrow(st), " scene(s) have no snowman classification: they are masked with ",
            "SCL and the spectral snow test only")
  }
  if (classification == "none") st$has_class <- FALSE
  if (nrow(st) == 0) stop("No scenes to stack in ", img_dir, call. = FALSE)

  # bands of each image; scenes lacking requested bands are left out
  bad_b <- setdiff(bands, if (platform == "landsat") landsat_cube_bands else s2_refl_bands)
  if (length(bad_b)) stop("Unknown bands: ", paste(bad_b, collapse = ", "), call. = FALSE)
  # each image is opened once; its layers are then subset without reopening the file
  imgs <- lapply(file.path(img_dir, st$file), terra::rast)
  lnames <- lapply(seq_along(imgs), function(k) {
    if (platform == "landsat") landsat_layer_names(imgs[[k]], st$satid[k]) else
      s2_layer_names(imgs[[k]], st$file[k])
  })
  need <- unique(c(bands, "SCL", if (!is.na(ndsi_snow)) c("B03", "B08", "B11")))
  lacks <- vapply(seq_along(lnames), function(k) {
    !all(need %in% image_bands(lnames[[k]], platform, st$satid[k]))
  }, logical(1))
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
  settings <- list(format = cube_format, bands = bands, cloud_prob = cloud_prob, snow_prob = snow_prob,
                   max_buffer = max_buffer, classification = classification, ndsi_snow = ndsi_snow)
  if (platform == "landsat") settings[c("platform", "landsat_qa")] <- list(platform, landsat_qa_version)
  if (!force && file.exists(file.path(out_dir, "cube.rds"))) {
    old <- open_cube(out_dir)
    changed <- cube_files_changed(old, file.path(img_dir, st$file),
                                  ifelse(st$has_class, file.path(cls_dir, st$file), NA_character_))
    # scenes that ruska's own geometry check had moved in the cube files are in place in snowman's images now
    own_shifts <- snowman_checked(st) && any(c(old$scenes$shift_x, old$scenes$shift_y) != 0, na.rm = TRUE)
    if (identical(old$scenes$key, st$key) && identical(old$scenes$has_class, st$has_class) &&
        identical(old$meta$settings, settings) && !any(changed) && !own_shifts) {
      message("Cube is up to date: ", out_dir)
      restripe_cube(old)
      # snowman's geolocation status (locate_landsat()) may have been added or changed without new images
      geo_new <- update_geo_columns(old, st)
      if (geometry && (is.null(old$scenes$geom_ok) || geo_new)) {
        do.call(geometry_check, c(list(cube = open_cube(out_dir)), geometry_args))
      }
      return(invisible(open_cube(out_dir)))
    }
    if (identical(old$scenes$key, st$key) && any(changed)) {
      message(sum(changed), " image(s) or classification(s) changed since the cube was built (e.g. scenes ",
              "relocated by snowman::locate_landsat() and classified again): the cube is rebuilt")
    } else if (own_shifts) {
      message("The cube holds whole-pixel shifts of ruska's own geometry check, and snowman has checked the images ",
              "since: the cube is rebuilt")
    } else {
      message("Scenes or settings changed: the cube is rebuilt")
    }
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  img_files <- file.path(img_dir, st$file)
  cls_files <- file.path(cls_dir, st$file)
  wopt <- cube_gdal_options()

  # 1. distances to cloud and snow, scene by scene (in parallel), to temporary files
  tmp_dir <- file.path(out_dir, "tmp_dist")
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  has_cls <- st$has_class
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  dist_files <- cbind(cloud = file.path(tmp_dir, sprintf("cloud_%05d.tif", seq_len(nrow(st)))),
                      snow = file.path(tmp_dir, sprintf("snow_%05d.tif", seq_len(nrow(st)))))
  par_w <- future::nbrOfWorkers() > 1
  stats <- future.apply::future_lapply(seq_len(nrow(st)), function(k) {
    if (par_w) worker_setup()
    scene_masks(img_file = img_files[k], lnames = lnames[[k]], offset = st$offset[k],
                platform = platform, satid = st$satid[k],
                cls_file = if (has_cls[k]) cls_files[k] else NA_character_, ndsi_snow = ndsi_snow,
                out_cloud = dist_files[k, "cloud"], out_snow = dist_files[k, "snow"],
                cloud_prob = cloud_prob, snow_prob = snow_prob, max_buffer = max_buffer)
  }, future.seed = TRUE)
  stats <- do.call(rbind, stats)
  message("Cloud and snow distances computed: ", nrow(st), " scenes")

  # 2. all variables in one pass over blocks of rows: every image is read once per block (all its
  # layers at once) and the block is written to all the output files. Restacking variable by variable
  # would read every image once per variable.
  stack_cube(imgs = imgs, lnames = lnames, platform = platform, satid = st$satid,
             cls_files = cls_files, has_cls = has_cls,
             dist_files = dist_files, keys = st$key, bands = bands, tmpl = tmpl, out_dir = out_dir,
             memmax = memmax, wopt = wopt)
  message("Cube variables written: ", nrow(st), " scenes")

  # 3. sun geometry: computed from the acquisition time where the scene table has none (older
  # catalogue items lack view:sun_elevation)
  e <- as.vector(terra::ext(tmpl))
  ll <- terra::project(cbind(mean(e[1:2]), mean(e[3:4])), from = terra::crs(tmpl), to = "EPSG:4326")
  sp <- solar_position(s2_acquisition_time(st$date, st$time), lon = ll[1, 1], lat = ll[1, 2])
  miss_el <- is.na(suppressWarnings(as.numeric(st$SUN_ELEVATION)))
  st$SUN_ELEVATION <- ifelse(miss_el, round(sp$elevation, 2), as.numeric(st$SUN_ELEVATION))
  miss_az <- is.na(suppressWarnings(as.numeric(st$SUN_AZIMUTH)))
  st$SUN_AZIMUTH <- ifelse(miss_az, round(sp$azimuth, 2), as.numeric(st$SUN_AZIMUTH))

  # 4. scene table and settings
  n_cells <- terra::ncell(tmpl)
  scenes <- data.frame(
    layer = seq_len(nrow(st)), key = st$key, file = st$file, date = st$date, time = st$time,
    year = as.integer(format(st$date, "%Y")), doy = as.integer(format(st$date, "%j")),
    sensor = if (platform == "landsat") landsat_instrument(st$satid) else "S2", satid = st$satid,
    tile = st$tile, relative_orbit = st$RELATIVE_ORBIT,
    sun_elevation = st$SUN_ELEVATION, sun_azimuth = st$SUN_AZIMUTH,
    baseline = st$PROCESSING_BASELINE, offset = st$offset, has_class = st$has_class,
    valid_fraction = stats$n_valid / n_cells,
    cloud_fraction = stats$n_cloud / pmax(stats$n_valid, 1),
    snow_fraction = stats$n_snow / pmax(stats$n_valid, 1),
    stringsAsFactors = FALSE
  )
  # snowman's geolocation of the scene (locate_landsat(); NA where not checked) and the times of the files
  # the cube was built from (a relocated scene is downloaded again under the same name)
  scenes <- cbind(scenes, geo_columns(st))
  scenes$img_mtime <- as.numeric(file.mtime(img_files))
  scenes$cls_mtime <- ifelse(has_cls, as.numeric(file.mtime(cls_files)), NA_real_)
  utils::write.csv(scenes, file.path(out_dir, "scenes.csv"), row.names = FALSE)
  meta <- list(
    ruska_version = as.character(utils::packageVersion("ruska")), created = Sys.time(), platform = platform,
    site_name = site_name, base_dir = normalizePath(base_dir), settings = settings,
    variables = c(bands, "SCL", "p_cloud", "p_snow", "p_water", "dist_cloud", "dist_snow"),
    nrow = terra::nrow(tmpl), ncol = terra::ncol(tmpl), crs = terra::crs(tmpl),
    extent = as.vector(terra::ext(tmpl)), res = terra::res(tmpl)
  )
  saveRDS(meta, file.path(out_dir, "cube.rds"))
  message("Cube written: ", out_dir, " (", nrow(scenes), " scenes, ", meta$nrow, " x ", meta$ncol, " pixels)")
  if (geometry) do.call(geometry_check, c(list(cube = out_dir), geometry_args))
  invisible(open_cube(out_dir))
}

# Internal: GeoTIFF creation options of the cube files: ZSTD (fast) where GDAL supports it, otherwise
# DEFLATE. Checked once per session by writing a tiny file.
cube_gdal_options <- function() {
  opt <- getOption("ruska.gdal_options")
  if (!is.null(opt)) return(opt)
  # row strips, not tiles: the per-scene stacks are pixel-interleaved, so reading a block of rows from a
  # tiled file decompresses whole 256 x 256 tiles of every scene (a 9-row read of the Kilpisjarvi Landsat
  # subset 0.53 s tiled, 0.04 s striped; same file size)
  base <- c("PREDICTOR=2", "TILED=NO", "BLOCKYSIZE=1", "BIGTIFF=IF_SAFER")
  zstd <- c("COMPRESS=ZSTD", "ZSTD_LEVEL=1", base)
  f <- tempfile(fileext = ".tif")
  ok <- tryCatch({
    r <- terra::rast(nrows = 2, ncols = 2, vals = 1:4)
    suppressWarnings(terra::writeRaster(r, f, datatype = "INT2U", gdal = zstd, overwrite = TRUE))
    isTRUE(all(terra::values(terra::rast(f), mat = FALSE) == 1:4))
  }, error = function(e) FALSE)
  unlink(f)
  opt <- if (ok) zstd else c("COMPRESS=DEFLATE", base)
  options(ruska.gdal_options = opt)
  opt
}

# Internal: writes all cube variables in one pass over blocks of rows
stack_cube <- function(imgs, lnames, platform = "sentinel2", satid = NA, cls_files, has_cls, dist_files, keys, bands, tmpl, out_dir, memmax, wopt) {
  ns <- length(imgs)
  nc <- terra::ncol(tmpl)
  nr <- terra::nrow(tmpl)
  prob_vars <- c(p_cloud = "cloud", p_snow = "snow", p_water = "water")
  vars <- c(bands, "SCL", names(prob_vars), "dist_cloud", "dist_snow")
  outs <- lapply(vars, function(v) {
    r <- terra::rast(tmpl, nlyrs = ns)
    names(r) <- keys
    int2 <- v %in% bands
    terra::writeStart(r, file.path(out_dir, paste0(v, ".tif")), overwrite = TRUE,
                      datatype = if (int2) "INT2U" else "INT1U", NAflag = if (int2) 0 else 255, gdal = wopt)
    r
  })
  names(outs) <- vars
  on.exit(for (r in outs) try(terra::writeStop(r), silent = TRUE), add = TRUE)

  # block size: integer matrices of all variables for all scenes (4 bytes per value)
  rows_per <- max(1, min(nr, floor(memmax * 1e9 / (length(vars) * 4 * ns * nc))))
  cls <- lapply(seq_len(ns), function(k) if (has_cls[k]) terra::rast(cls_files[k])[[unname(prob_vars)]] else NULL)
  dst <- lapply(seq_len(ns), function(k) terra::rast(dist_files[k, ]))
  for (r0 in seq(1, nr, by = rows_per)) {
    nrw <- min(rows_per, nr - r0 + 1)
    ncell <- nrw * nc
    mats <- lapply(vars, function(v) matrix(NA_integer_, ncell, ns))
    names(mats) <- vars
    for (k in seq_len(ns)) {
      v <- image_values(imgs[[k]], lnames[[k]], c(bands, "SCL"), platform, satid[k], r0, nrw)
      for (b in c(bands, "SCL")) mats[[b]][, k] <- as.integer(v[, b])
      if (has_cls[k]) {
        cv <- terra::values(cls[[k]], row = r0, nrows = nrw, mat = TRUE)
        for (j in seq_along(prob_vars)) mats[[names(prob_vars)[j]]][, k] <- as.integer(cv[, j])
      }
      dv <- terra::values(dst[[k]], row = r0, nrows = nrw, mat = TRUE)
      mats$dist_cloud[, k] <- as.integer(dv[, 1])
      mats$dist_snow[, k] <- as.integer(dv[, 2])
    }
    for (v in vars) terra::writeValues(outs[[v]], mats[[v]], r0, nrw)
    rm(mats)
  }
  for (v in vars) terra::writeStop(outs[[v]])
  invisible(TRUE)
}

# Internal: cloud and snow distance layers of one scene, written to out_cloud / out_snow.
# Returns the numbers of valid, cloud and snow pixels.
scene_masks <- function(img_file, lnames, offset, platform = "sentinel2", satid = NA, cls_file, out_cloud, out_snow, cloud_prob, snow_prob,
                        max_buffer, ndsi_snow = NA) {
  img <- terra::rast(img_file)
  spectral <- !is.na(ndsi_snow)
  lyr <- c("SCL", if (spectral) c("B03", "B08", "B11"))
  v <- image_values(img, lnames, lyr, platform, satid)   # one read for all layers needed
  scl <- v[, 1]
  valid <- !is.na(scl) & scl != 0
  cloud <- valid & scl %in% scl_cloud_classes
  snow <- valid & scl %in% scl_snow_classes
  if (spectral) {
    g <- v[, 2] - offset
    nir <- (v[, 3] - offset) / 10000
    swir <- v[, 4] - offset
    ndsi <- (g - swir) / (g + swir)
    snow <- snow | (valid & !is.na(ndsi) & !is.na(nir) & ndsi > ndsi_snow & nir > 0.11)
  }
  if (!is.na(cls_file)) {
    p <- terra::values(terra::rast(cls_file)[[c("cloud", "snow")]], mat = TRUE)
    cloud <- cloud | (valid & !is.na(p[, 1]) & p[, 1] >= cloud_prob)
    snow <- snow | (valid & !is.na(p[, 2]) & p[, 2] >= snow_prob)
  }
  nr <- terra::nrow(img)
  nc <- terra::ncol(img)
  out <- terra::rast(img[[1]])
  for (k in 1:2) {
    m <- matrix(if (k == 1) cloud else snow, nr, nc, byrow = TRUE)   # cells are in row order
    d <- capped_distance(m, max_buffer)
    terra::values(out) <- as.vector(t(d))
    terra::writeRaster(out, if (k == 1) out_cloud else out_snow, datatype = "INT1U", NAflag = 255,
                       overwrite = TRUE)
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
# returns a function restoring the previous plan.
# - The workers start single-threaded (OpenMP, MKL, OpenBLAS, BLIS, Accelerate): the parallelism is one
#   block per worker, and a threaded BLAS in every worker oversubscribes the cores (Roihu: 8 workers x 8
#   OpenMP threads on 8 cores, about 4x slower). The thread counts are fixed when a library loads, so they
#   must be set in the worker's environment at start-up; the parent session's setting is left as it was.
# - `workers` is capped at the cores this job may use (parallelly::availableCores(): Slurm, cgroups,
#   mc.cores), so asking for more than the allocation does not oversubscribe either.
# - A plan the user set beforehand is kept; its workers are checked once and a message suggests the fix
#   if they run threaded.
# OMP_PROC_BIND = false and KMP_AFFINITY = disabled: with binding switched on in the environment (common
# on HPC systems), a single-threaded OpenMP library binds each process to the first core of its list, so
# all workers end up on the same core.
thread_vars <- c(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                 BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", OMP_DISPLAY_AFFINITY = "FALSE",
                 OMP_PROC_BIND = "false", KMP_AFFINITY = "disabled")

# Internal: the CPUs (0-based) this job may use: the cgroup's cpuset (Slurm), else this process's
# allowed list; NULL where unknown (not Linux)
job_cpus <- function() {
  parse <- function(x) {
    x <- trimws(x[1])
    if (is.na(x) || !nzchar(x)) return(NULL)
    v <- unlist(lapply(strsplit(x, ",")[[1]], function(r) {
      ab <- as.integer(strsplit(r, "-")[[1]])
      if (length(ab) == 2) seq(ab[1], ab[2]) else ab
    }))
    v[is.finite(v)]
  }
  rd <- function(f) tryCatch(suppressWarnings(readLines(f, n = 1)), error = function(e) NA_character_)
  cg <- tryCatch(sub("^[^:]*:[^:]*:", "", suppressWarnings(readLines("/proc/self/cgroup"))),
                 error = function(e) character(0))
  for (path in unique(c(file.path("/sys/fs/cgroup", cg, "cpuset.cpus.effective"),
                        "/sys/fs/cgroup/cpuset.cpus.effective", file.path("/sys/fs/cgroup/cpuset", cg, "cpuset.cpus")))) {
    v <- parse(rd(path))
    if (length(v)) return(v)
  }
  st <- tryCatch(suppressWarnings(readLines("/proc/self/status")), error = function(e) character(0))
  parse(sub("^Cpus_allowed_list:\\s*", "", grep("^Cpus_allowed_list:", st, value = TRUE)))
}

# Internal: memory (GB) of this job: Slurm's allocation (SLURM_MEM_PER_NODE, or SLURM_MEM_PER_CPU x
# CPUs), else the cgroup limit (v2 memory.max, v1 memory.limit_in_bytes); NA where unknown
job_memory_gb <- function() {
  num <- function(x) suppressWarnings(as.numeric(x))
  mpn <- num(Sys.getenv("SLURM_MEM_PER_NODE"))
  if (is.finite(mpn) && mpn > 0) return(mpn / 1024)
  mpc <- num(Sys.getenv("SLURM_MEM_PER_CPU"))
  ncpu <- num(Sys.getenv("SLURM_CPUS_ON_NODE"))
  if (!is.finite(ncpu)) ncpu <- num(Sys.getenv("SLURM_CPUS_PER_TASK"))
  if (is.finite(mpc) && mpc > 0 && is.finite(ncpu)) return(mpc * ncpu / 1024)
  cg <- tryCatch(sub("^[^:]*:[^:]*:", "", suppressWarnings(readLines("/proc/self/cgroup"))),
                 error = function(e) character(0))
  files <- unique(c(file.path("/sys/fs/cgroup", cg, "memory.max"), "/sys/fs/cgroup/memory.max",
                    file.path("/sys/fs/cgroup/memory", cg, "memory.limit_in_bytes"),
                    "/sys/fs/cgroup/memory/memory.limit_in_bytes"))
  for (f in files) {
    v <- num(tryCatch(suppressWarnings(readLines(f, n = 1)), error = function(e) NA))
    if (is.finite(v) && v > 0 && v < 2^60) return(v / 1e9)
  }
  NA_real_
}

# Internal: memmax (GB per worker) such that the workers and the main R session together stay within
# the job's memory: (workers + 1) x memmax <= 80 % of it. The main session holds the results of a batch
# of blocks and RStudio's own memory, so it counts as one more worker. Lowers memmax with a message.
check_memmax <- function(memmax, workers) {
  mem <- job_memory_gb()
  if (!is.finite(mem)) return(memmax)
  workers <- max(1, workers)
  cores <- length(job_cpus())
  if (cores > 0) workers <- min(workers, max(cores, 1))
  fit <- 0.8 * mem / (workers + 1)
  if (memmax > fit) {
    message(sprintf("  memmax %.1f GB x (%d workers + the main session) exceeds the job's %.0f GB: using memmax %.1f GB",
                    memmax, workers, mem, fit))
    memmax <- fit
  }
  memmax
}

# Internal: run at the start of every worker task: GDAL cache cap, and the process's CPU affinity
# widened to the job's CPUs (RUSKA_CPUS, set by set_workers()). Worker processes inherit the affinity of
# the R session that starts them; where the session has been pinned to one core (OpenMP binding, see
# thread_vars), all workers would otherwise share that core (Roihu: 9 processes at 12 % CPU each).
worker_setup <- function() {
  limit_gdal_cache()
  if (isTRUE(getOption("ruska.affinity_set"))) return(invisible(NULL))
  options(ruska.affinity_set = TRUE)
  cpus <- suppressWarnings(as.integer(strsplit(Sys.getenv("RUSKA_CPUS"), ",")[[1]]))
  cpus <- cpus[is.finite(cpus)]
  if (length(cpus) > 1 && .Platform$OS.type == "unix") {
    cur <- tryCatch(parallel::mcaffinity(), error = function(e) NULL)
    if (!is.null(cur) && length(cur) < length(cpus))
      tryCatch(parallel::mcaffinity(cpus + 1L), error = function(e) NULL)
  }
  invisible(NULL)
}

set_workers <- function(workers) {
  if (workers <= 1) return(function() invisible(NULL))
  if (future::nbrOfWorkers() > 1) {
    check_worker_threads()
    return(function() invisible(NULL))
  }
  cpus <- job_cpus()
  # availableCores() follows this session's affinity among others, which may be narrower than the job
  cores <- tryCatch(as.integer(parallelly::availableCores()), error = function(e) NA_integer_)
  if (length(cpus) && (is.na(cores) || length(cpus) > cores)) cores <- length(cpus)
  if (!is.na(cores) && workers > cores) {
    message(sprintf("  %d workers requested but %d cores available: using %d", workers, cores, cores))
    workers <- cores
  }
  if (workers <= 1) return(function() invisible(NULL))
  envs <- c(thread_vars, RUSKA_CPUS = paste(cpus, collapse = ","))
  cur <- tryCatch(length(parallel::mcaffinity()), error = function(e) NA_integer_)
  if (is.finite(cur) && length(cpus) > cur)
    message(sprintf("  this R session is bound to %d of the job's %d CPUs; the workers are widened to all", cur, length(cpus)))
  vars <- names(envs)
  prev <- Sys.getenv(vars, unset = NA)
  do.call(Sys.setenv, as.list(envs))
  old <- tryCatch(future::plan(future::multisession, workers = workers, rscript_envs = envs),
                  finally = {
                    for (v in vars) if (is.na(prev[[v]])) Sys.unsetenv(v) else
                      do.call(Sys.setenv, stats::setNames(list(prev[[v]]), v))
                  })
  function() future::plan(old)
}

# Internal: once per session, whether the workers of a user-set plan run threaded maths libraries
check_worker_threads <- function() {
  if (isTRUE(getOption("ruska.threads_checked"))) return(invisible(NULL))
  options(ruska.threads_checked = TRUE)
  env <- tryCatch(future::value(future::future(Sys.getenv("OMP_NUM_THREADS"), seed = NULL)),
                  error = function(e) "1")
  if (!identical(env, "1"))
    message("  note: the workers of your future plan may run multithreaded maths libraries, which slows ",
            "ruska's block-parallel steps; leave the plan to ruska (workers = ...), or set ",
            "OMP_NUM_THREADS=1 (also MKL_ / OPENBLAS_NUM_THREADS) before starting the workers")
  invisible(NULL)
}

#' Open an existing data cube
#'
#' @param dir Directory of the cube (see [build_cube()]), or a `ruska_cube` object (returned as is).
#' @return A `ruska_cube` object: a list with `dir`, `scenes` (the scene table, one row per layer)
#'   and `meta` (settings and grid).
#' @examples
#' \dontrun{
#' cube <- open_cube("/scratch/project/sites/kilpisjarvi/ruska/cube")
#' }
#' @export
open_cube <- function(dir) {
  if (inherits(dir, "ruska_cube")) return(dir)
  f <- file.path(dir, "cube.rds")
  if (!file.exists(f)) stop("No cube in ", dir, " (cube.rds missing). Run build_cube() first.", call. = FALSE)
  meta <- readRDS(f)
  if (!identical(meta$settings$format, cube_format)) {
    warning("The cube in ", dir, " was built with an older version of ruska; rebuild it with build_cube()",
            call. = FALSE)
  }
  scenes <- utils::read.csv(file.path(dir, "scenes.csv"), stringsAsFactors = FALSE)
  scenes$date <- as.Date(scenes$date)
  # local mean solar time of each acquisition (hours), for the sensor classes (sensor_class(): off-nominal
  # evening acquisitions at high latitude)
  if (is.null(scenes$solar_hour) && !is.null(scenes$time)) scenes$solar_hour <- scene_solar_hour(scenes$time, meta)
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

#' Classes of observations from the quality layers
#'
#' Sorts every observation of a cube block into `0` rejected, `1` clear or `2` uncertain. Uncertain
#' observations are those that Sen2Cor flags as cloud shadow, thin cirrus or dark area (SCL 3, 10, 2),
#' or that lie in the buffer around clouds, but that pass all other tests. Sen2Cor flags these classes
#' often where there is no cloud or shadow (e.g. over dark dense vegetation), so the screening
#' ([screen_cube()]) keeps an uncertain observation when its reflectances agree with the pixel's
#' baseline and drops it when they are darkened or brightened.
#'
#' An observation is rejected when its SCL class is neither accepted nor uncertain (no data, saturated,
#' water, cloud, snow), when the snowman cloud, snow or water probability is too high (scenes with a
#' classification only), when it is within `min_dist_snow` pixels of snow, when its NDSI is above
#' `max_ndsi` (sub-pixel snow, bright cloud), when the sun is lower than `min_sun` or when a reflectance
#' is missing. SCL is used besides the snowman probabilities because the snowman classifier
#' deliberately classifies hazy pixels as land.
#'
#' @param block A block read with [read_cube()] (`qa = TRUE`).
#' @param scl_ok SCL classes accepted as clear: 4 (vegetation), 5 (not vegetated), 7 (unclassified).
#' @param scl_uncertain SCL classes marked uncertain: 2 (dark area), 3 (cloud shadow), 10 (thin cirrus).
#'   `integer(0)` rejects them instead.
#' @param max_p_cloud,max_p_snow,max_p_water Largest accepted snowman probabilities (%).
#' @param min_dist_cloud Distance (pixels) to cloud below which an observation is uncertain (it is
#'   rejected if `buffer_uncertain = FALSE`). 0 disables the buffer.
#' @param buffer_uncertain Mark observations in the cloud buffer uncertain (default) rather than
#'   rejected.
#' @param min_dist_snow Smallest accepted distance (pixels) to snow.
#' @param max_ndsi Largest accepted NDSI (default 0). Green vegetation and bare ground have clearly
#'   negative NDSI; a pixel with even 15-20 % snow cover, or bright cloud, comes near zero or above.
#'   NA disables the test.
#' @param min_sun Smallest accepted sun elevation (degrees, default 10). With low sun, shadows and
#'   dark bands make indices unreliable (e.g. mARI explodes).
#' @param geometry Reject all pixels of scenes that failed [geometry_check()] (`geom_ok` FALSE in the scene
#'   table; default TRUE).
#' @return A pixel x scene integer matrix: 0 rejected, 1 clear, 2 uncertain.
#' @export
qa_classes <- function(block, scl_ok = c(4L, 5L, 7L), scl_uncertain = c(2L, 3L, 10L), max_p_cloud = 30,
                       max_p_snow = 5, max_p_water = 50, min_dist_cloud = 3, buffer_uncertain = TRUE,
                       min_dist_snow = 1, max_ndsi = 0, min_sun = 10, geometry = TRUE) {
  q <- block$qa
  if (is.null(q)) stop("The block has no quality layers: read it with qa = TRUE", call. = FALSE)
  scl <- q$SCL
  ok <- !is.na(scl) & (scl %in% scl_ok | scl %in% scl_uncertain) & q$dist_snow >= min_dist_snow
  # snowman probabilities: only for the scenes that have a classification
  has_class <- block$scenes$has_class
  if (is.null(has_class)) has_class <- rep(TRUE, ncol(ok))
  pc <- as.logical(has_class)
  if (any(pc)) {
    # pixels that a classified scene leaves without a classification (seen as straight bands of NA in
    # snowman's Landsat classifications at Kilpisjarvi: 8 % of the pixels in more than half of the scenes)
    # are judged like unclassified scenes, on SCL and the spectral tests, instead of being rejected
    nc_px <- is.na(q$p_cloud[, pc]) & is.na(q$p_snow[, pc]) & is.na(q$p_water[, pc])
    ok[, pc] <- ok[, pc] & (nc_px | (
      !is.na(q$p_cloud[, pc]) & q$p_cloud[, pc] <= max_p_cloud &
      !is.na(q$p_snow[, pc]) & q$p_snow[, pc] <= max_p_snow &
      !is.na(q$p_water[, pc]) & q$p_water[, pc] <= max_p_water))
  }
  if (!is.na(max_ndsi)) {
    if (!all(c("B03", "B11") %in% names(block$refl))) {
      stop("max_ndsi needs bands B03 and B11 in the block (read them, or set max_ndsi = NA)", call. = FALSE)
    }
    ndsi <- (block$refl$B03 - block$refl$B11) / (block$refl$B03 + block$refl$B11)
    ok <- ok & !is.na(ndsi) & ndsi <= max_ndsi
  }
  for (b in block$refl) ok <- ok & !is.na(b)
  sun <- block$scenes$sun_elevation
  low_sun <- !is.na(sun) & sun < min_sun
  if (any(low_sun)) ok[, low_sun] <- FALSE
  # scenes that failed the geometry check (geometry_check(): misregistered, e.g. Landsat Tier 2)
  gok <- block$scenes$geom_ok
  if (geometry && !is.null(gok)) {
    bad_g <- !is.na(gok) & !as.logical(gok)
    if (any(bad_g)) ok[, bad_g] <- FALSE
  }

  near_cloud <- q$dist_cloud < min_dist_cloud
  if (!buffer_uncertain) ok <- ok & !near_cloud
  uncertain <- scl %in% scl_uncertain | near_cloud
  cls <- matrix(0L, nrow(ok), ncol(ok))
  cls[ok] <- 1L
  cls[ok & uncertain] <- 2L
  cls
}

#' Observation weights from the quality layers
#'
#' Weights 0 or 1 from [qa_classes()]: clear observations get 1; uncertain ones get 1 only with
#' `uncertain = TRUE`. For the screened weights, use [read_screen()].
#'
#' @param block A block read with [read_cube()] (`qa = TRUE`).
#' @param uncertain Give uncertain observations weight 1 (default FALSE).
#' @param ... Arguments passed to [qa_classes()].
#' @return A pixel x scene matrix of weights (0 or 1).
#' @export
qa_weights <- function(block, uncertain = FALSE, ...) {
  cls <- qa_classes(block, ...)
  w <- matrix(as.numeric(cls == 1L | (uncertain & cls == 2L)), nrow(cls), ncol(cls))
  w
}

#' Time series of one pixel
#'
#' Extracts the reflectances, indices, quality layers, observation classes and weights of one pixel,
#' for inspection and plotting. If the cube has been screened ([screen_cube()]), the screening code
#' and the baseline of every fitted variable (`<variable>_base`, NA where the pixel has no kept
#' observation within 15 days, over all years) are added.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param x,y Coordinates of the pixel in the cube's coordinate system, or `cell` instead.
#' @param cell Cell number of the pixel (alternative to `x`, `y`).
#' @param indices Indices to compute (default [default_indices()]).
#' @param ... Arguments passed to [qa_classes()].
#' @return A data frame with one row per scene. `qa_class` is 0 rejected, 1 clear, 2 uncertain;
#'   `weight` is 1 for clear observations (before screening) and, after screening, 1 for the kept ones
#'   (`screen` 1 or 2).
#' @export
pixel_series <- function(cube, x = NULL, y = NULL, cell = NULL, indices = default_indices(cube), ...) {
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
  cls <- qa_classes(blk, ...)
  ind <- calc_indices(blk$refl, indices)
  out <- cube$scenes[, c("date", "doy", "year", "satid", "relative_orbit", "sun_elevation")]
  for (b in names(blk$refl)) out[[b]] <- as.vector(blk$refl[[b]])
  for (i in names(ind)) out[[i]] <- as.vector(ind[[i]])
  for (v in names(blk$qa)) out[[v]] <- as.vector(blk$qa[[v]])
  out$qa_class <- as.vector(cls)
  out$weight <- as.numeric(out$qa_class == 1L)
  if (file.exists(file.path(cube$dir, "screen.rds"))) {
    out$screen <- read_screen(cube, row = rc[1], nrows = 1)[j, ]
    out$weight <- as.numeric(out$screen %in% c(1L, 2L))
    ss <- readRDS(file.path(cube$dir, "screen.rds"))
    bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")), row = rc[1], nrows = 1,
                        mat = TRUE)[j, , drop = FALSE]
    # the baseline only where the pixel has kept observations within +-15 days (over all years)
    kd <- out$doy[out$weight > 0]
    gap <- vapply(out$doy, function(d) {
      !length(kd) || min(pmin(abs(kd - d), 365 - abs(kd - d))) > 15
    }, logical(1))
    for (v in ss$fit_vars) {
      cf <- bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      b <- as.vector(predict_baseline(cf, out$doy))
      b[gap] <- NA
      out[[paste0(v, "_base")]] <- b
    }
  }
  out$cell <- cell
  out
}

#' Rewrite the files of an existing cube in row strips
#'
#' Cubes written before 2026-12-17 are tiled (256 x 256). Their per-scene stacks are pixel-interleaved, so a
#' read of a few rows decompresses whole tiles of every scene; in strips of one row it decompresses only
#' those rows (18 times faster for a 9-row block of the Kilpisjarvi Landsat subset, more on wider sites).
#' The values and file times are unchanged (so cached screening codes stay valid). Run once per cube (also run by [build_cube()] on an up-to-date cube); files
#' already in strips are skipped.
#'
#' @param cube A cube or its directory.
#' @param memmax Memory (GB) for the rewrite.
#' @return The rewritten file names (invisibly).
#' @export
restripe_cube <- function(cube, memmax = 1) {
  cube <- open_cube(cube)
  nc <- cube$meta$ncol
  nr <- cube$meta$nrow
  files <- list.files(cube$dir, "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_shift_tmp\\.tif$|_restripe_tmp\\.tif$", files)]
  done <- character(0)
  for (f in files) {
    r <- terra::rast(f)
    if (terra::ncol(r) != nc || terra::nrow(r) != nr) next
    bs <- file_block_size(f)
    if (is.null(bs) || (bs[1] == nc && bs[2] <= 16)) next
    mt <- file.mtime(f)
    dt <- terra::datatype(r)[1]
    na <- if (dt %in% c("INT1U", "INT2U", "INT2S", "INT4U", "INT4S")) {
      g <- file_nodata(f)
      if (is.na(g)) NULL else g
    } else NULL
    wopt <- cube_gdal_options()
    if (dt %in% c("FLT4S", "FLT8S")) wopt <- sub("PREDICTOR=2", "PREDICTOR=1", wopt)
    tmp <- sub("\\.tif$", "_restripe_tmp.tif", f)
    out <- terra::rast(r)
    args <- list(out, tmp, overwrite = TRUE, datatype = dt, gdal = wopt)
    if (!is.null(na)) args$NAflag <- na
    do.call(terra::writeStart, args)
    rows_per <- max(1, min(nr, floor(memmax * 1e9 / (8 * terra::nlyr(r) * nc))))
    terra::readStart(r)
    for (r0 in seq(1, nr, by = rows_per)) {
      n <- min(rows_per, nr - r0 + 1)
      terra::writeValues(out, terra::readValues(r, row = r0, nrows = n, mat = TRUE), r0, n)
    }
    terra::readStop(r)
    terra::writeStop(out)
    nm <- names(r)
    rm(r, out)
    if (!file.rename(tmp, f)) stop("Could not replace ", f, call. = FALSE)
    Sys.setFileTime(f, mt)        # same values: keep the time, so caches made from the file stay valid
    done <- c(done, basename(f))
  }
  if (length(done)) message("Rewritten in row strips: ", paste(done, collapse = ", "))
  invisible(done)
}

# Internal: block width and height of a GeoTIFF (first band), from GDAL's description
file_block_size <- function(f) {
  d <- tryCatch(terra::describe(f), error = function(e) character(0))
  b <- grep("Block=", d, value = TRUE)[1]
  if (is.na(b)) return(NULL)
  as.integer(strsplit(sub(".*Block=([0-9]+x[0-9]+).*", "\\1", b), "x")[[1]])
}

# Internal: the NoData value of a GeoTIFF's first band, from GDAL's description
file_nodata <- function(f) {
  d <- tryCatch(terra::describe(f), error = function(e) character(0))
  v <- grep("NoData Value=", d, value = TRUE)[1]
  if (is.na(v)) NA_real_ else as.numeric(sub(".*NoData Value=", "", v))
}

# Internal: local mean solar time (hours) of acquisitions with UTC times hhmmss (numbers or strings), at the
# longitude of the cube's centre; NA when the time or the cube's position is unknown
scene_solar_hour <- function(time, meta) {
  tt <- suppressWarnings(as.numeric(time))
  if (!length(tt) || all(!is.finite(tt)) || is.null(meta$extent) || is.null(meta$crs)) return(rep(NA_real_, length(tt)))
  lon <- tryCatch({
    e <- meta$extent
    v <- terra::vect(cbind(mean(e[1:2]), mean(e[3:4])), crs = meta$crs)
    terra::geom(terra::project(v, "EPSG:4326"))[1, "x"]
  }, error = function(e) NA_real_)
  if (!is.finite(lon)) return(rep(NA_real_, length(tt)))
  h <- (tt %/% 10000) + ((tt %/% 100) %% 100) / 60 + (tt %% 100) / 3600
  (h + lon / 15) %% 24
}

# Internal: snowman's geolocation columns of a scene table (lss_final.csv of snowman's locate_landsat():
# geo_status "in place", "relocated", "unverified", "not checked" (up to 0.2.1 also "no match, Tier 1 kept"); geo_dx /
# geo_dy: pixels east / south of its place that the content was found and has been moved back; geo_z: height of the
# match; from 0.3.0 on (geo_version 2) geo_x / geo_y: the offset left in the image, in parts of a pixel, and
# geo_terrain: a missing terrain correction was added). NA where absent.
geo_columns <- function(st) {
  g <- function(v, f) if (v %in% names(st)) f(st[[v]]) else f(rep(NA, nrow(st)))
  yes <- function(x) ifelse(is.na(x) | x == "", NA, toupper(as.character(x)) == "TRUE")
  out <- data.frame(geo_status = g("geo_status", as.character), geo_dx = g("geo_dx", as.numeric),
                    geo_dy = g("geo_dy", as.numeric), geo_z = g("geo_z", as.numeric), stringsAsFactors = FALSE)
  if (snowman_checked(st)) {
    out$geo_x <- g("geo_x", as.numeric); out$geo_y <- g("geo_y", as.numeric)
    out$geo_terrain <- g("geo_terrain", yes); out$geo_version <- g("geo_version", as.numeric)
  }
  out
}

# Internal: does a scene table hold the geolocation check of snowman 0.3.0 or later, which replaces ruska's own?
snowman_checked <- function(st) {
  v <- suppressWarnings(as.numeric(st$geo_version))
  any(!is.na(v) & v >= 2)
}

# Internal: refresh the geolocation columns of an up-to-date cube's scenes.csv from snowman's scene table; TRUE
# when they changed (the geometry check then runs again, as its rules depend on them)
update_geo_columns <- function(cube, st) {
  gn <- geo_columns(st)
  s <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  m <- match(s$key, st$key)
  if (anyNA(m)) return(FALSE)
  gn <- gn[m, , drop = FALSE]
  same <- function(a, b) length(a) == length(b) && all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
  if (all(names(gn) %in% names(s)) && all(vapply(names(gn), function(v) same(s[[v]], gn[[v]]), logical(1))))
    return(FALSE)
  if (all(is.na(gn$geo_status)) && is.null(s$geo_status)) return(FALSE)
  for (v in names(gn)) s[[v]] <- gn[[v]]
  utils::write.csv(s, file.path(cube$dir, "scenes.csv"), row.names = FALSE)
  message("snowman's geolocation status (locate_landsat()) updated in the cube's scene table: ",
          paste(sprintf("%s %d", names(table(gn$geo_status)), as.integer(table(gn$geo_status))), collapse = ", "))
  TRUE
}

# Internal: which images or classifications differ from those a cube was built from: by the file times kept in
# scenes.csv, or, for cubes built before they were kept, files newer than the cube (snowman's locate_landsat()
# downloads a relocated scene again under the same name and deletes its classification, which is redone)
cube_files_changed <- function(cube, img_files, cls_files) {
  s <- cube$scenes
  if (length(img_files) != nrow(s)) return(rep(TRUE, length(img_files)))
  it <- as.numeric(file.mtime(img_files))
  ct <- ifelse(is.na(cls_files), NA_real_, as.numeric(file.mtime(cls_files)))
  if (!is.null(s$img_mtime)) {
    d <- function(a, b) (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) > 1)
    return(d(it, s$img_mtime) | d(ct, s$cls_mtime))
  }
  built <- as.numeric(cube$meta$created)
  if (!length(built) || is.na(built)) return(rep(FALSE, length(img_files)))
  (!is.na(it) & it > built) | (!is.na(ct) & ct > built)
}
