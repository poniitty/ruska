#' Cut a test subset out of a snowman site
#'
#' Crops a square of `size` x `size` pixels around the centre (or a given point) of a snowman site
#' (Sentinel-2 or Landsat) into a new site folder with the same layout: the images, classifications
#' and predictors cropped, the scene tables copied. Optionally packs it into one uncompressed tar file
#' (the GeoTIFFs are already compressed) for sharing, e.g. as a GitHub release asset (limit 2 GB).
#'
#' @param site_name Name of the site (the subfolder of `base_dir`).
#' @param base_dir The base directory given to snowman.
#' @param size Side of the square in pixels (default 150: 4.5 km for Landsat, 1.5 km for Sentinel-2).
#' @param centre Optional centre as c(x, y) in the images' coordinate system; default the middle.
#' @param out_name Name of the new site (default `<site_name>_sub`).
#' @param tar Write `<base_dir>/<out_name>.tar` (default TRUE).
#' @param workers Parallel workers for the cropping (default 1).
#' @return The path of the tar file (or of the new site folder), invisibly.
#' @export
subset_site <- function(site_name, base_dir, size = 150, centre = NULL, out_name = paste0(site_name, "_sub"),
                        tar = TRUE, workers = 1) {
  src <- file.path(base_dir, site_name)
  dst <- file.path(base_dir, out_name)
  imgs <- list.files(file.path(src, "imagery"), "\\.tif$")
  if (!length(imgs)) stop("No images in ", file.path(src, "imagery"), call. = FALSE)
  tmpl <- terra::rast(file.path(src, "imagery", imgs[1]))
  if (is.null(centre)) {
    r0 <- floor(terra::nrow(tmpl) / 2) - floor(size / 2) + 1
    c0 <- floor(terra::ncol(tmpl) / 2) - floor(size / 2) + 1
  } else {
    r0 <- terra::rowFromY(tmpl, centre[2]) - floor(size / 2)
    c0 <- terra::colFromX(tmpl, centre[1]) - floor(size / 2)
  }
  r0 <- max(1, min(r0, terra::nrow(tmpl) - size + 1))
  c0 <- max(1, min(c0, terra::ncol(tmpl) - size + 1))
  h <- terra::res(tmpl) / 2
  # plain numbers: a SpatExtent (a pointer) cannot be sent to worker processes
  e <- c(terra::xFromCol(tmpl, c0) - h[1], terra::xFromCol(tmpl, c0 + size - 1) + h[1],
         terra::yFromRow(tmpl, r0 + size - 1) - h[2], terra::yFromRow(tmpl, r0) + h[2])
  for (d in c("imagery", "classifications", "predictors")) {
    dir.create(file.path(dst, d), recursive = TRUE, showWarnings = FALSE)
  }
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  par_w <- future::nbrOfWorkers() > 1
  invisible(future.apply::future_lapply(imgs, function(f) {
    if (par_w) worker_setup()
    crop_file(file.path(src, "imagery", f), file.path(dst, "imagery", f), e, naflag = 0)
    cf <- file.path(src, "classifications", f)
    if (file.exists(cf)) crop_file(cf, file.path(dst, "classifications", f), e)
    NULL
  }, future.seed = TRUE))
  for (f in list.files(file.path(src, "predictors"), "\\.tif$")) {
    crop_file(file.path(src, "predictors", f), file.path(dst, "predictors", f), e)
  }
  file.copy(list.files(file.path(src, "imagery"), "\\.csv$", full.names = TRUE),
            file.path(dst, "imagery"), overwrite = TRUE)
  message("Subset written: ", dst, " (", length(imgs), " scenes, ", size, " x ", size, " px)")
  if (!tar) return(invisible(dst))
  tf <- file.path(base_dir, paste0(out_name, ".tar"))
  old <- setwd(base_dir)
  on.exit(setwd(old), add = TRUE)
  utils::tar(basename(tf), files = out_name)
  message("Packed: ", tf, " (", round(file.size(tf) / 1e9, 2), " GB)")
  invisible(tf)
}

# Internal: crop one GeoTIFF to the extent e (numeric xmin, xmax, ymin, ymax), keeping data type,
# layer names and (optionally) the NA flag
crop_file <- function(f_in, f_out, e, naflag = NULL) {
  r <- terra::rast(f_in)
  args <- list(x = r, y = terra::ext(e), filename = f_out, overwrite = TRUE,
               datatype = terra::datatype(r)[1], gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))
  if (!is.null(naflag)) args$NAflag <- naflag
  do.call(terra::crop, args)
  invisible(f_out)
}
