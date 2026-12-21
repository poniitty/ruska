# Crop an existing ruska cube (its results folder and the snowman predictors) to the polygons of a GeoPackage, one small cube
# per polygon, with every per-scene stack and every product (baseline, screening codes, clusters, priors,
# sensors, metrics, trends, snow dates, relative change ...). The crops are complete ruska cubes:
# open_cube(), read_screen(), pixel_fit(), extract_points() etc. work on them, and the model inputs of
# a pixel are identical to those in the full cube (file times are kept, so the screening cache stays valid).
#
# Run in a fresh R session on Roihu (no fitting in the same session). Takes a few minutes.

library(terra)
library(ruska)

# ---- settings --------------------------------------------------------------------------------------------
cube_dir <- "/scratch/project_2018604/ruska/kilpisjarvi/ruska/cube"
poly_file <- "/scratch/project_2018604/ruska/kilpisjarvi_checked_locations.gpkg"   # where you put it
poly_field <- "type"                      # attribute that names the polygons (snowbed, roadside, riverbed)
out_root <- "/scratch/project_2018604/ruska/kilpisjarvi_checks"
buffer <- 450                             # metres around each polygon (context, both sides of the road,
                                          # the 300 m screening neighbourhood, gradients for the geometry term)
tar_file <- file.path(out_root, "kilpisjarvi_checks.tar")
# ------------------------------------------------------------------------------------------------------------

crop_cube <- function(cube_dir, poly, out_dir, buffer = 450) {
  meta <- readRDS(file.path(cube_dir, "cube.rds"))
  tmpl <- rast(file.path(cube_dir, "SCL.tif"), lyrs = 1)
  poly <- project(poly, crs(tmpl))
  e <- intersect(align(ext(poly) + buffer, tmpl, snap = "out"), ext(tmpl))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  stacks <- paste0(meta$variables, ".tif")
  tifs <- list.files(cube_dir, pattern = "\\.tif$")
  t0 <- Sys.time()
  for (f in tifs) {
    src <- file.path(cube_dir, f)
    r <- rast(src)
    rc <- crop(r, e, snap = "out")
    dt <- datatype(r)[1]
    if (is.na(dt) || !nzchar(dt)) dt <- "FLT4S"
    na <- ruska:::file_nodata(src)
    gd <- if (f %in% stacks) ruska:::cube_gdal_options() else c("COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER")
    args <- list(rc, file.path(out_dir, f), datatype = dt, gdal = gd, overwrite = TRUE)
    if (is.finite(na)) args$NAflag <- na
    do.call(writeRaster, args)
  }
  # the other files of the cube (tables, settings, priors, sensors, trends ...); the MODIS bridge table
  # refers to cells of the full cube, so it is left out (modis_check() would rebuild it)
  other <- setdiff(list.files(cube_dir, all.files = FALSE, no.. = TRUE), tifs)
  other <- other[!dir.exists(file.path(cube_dir, other)) & other != "modis_bridge.rds" &
                 !grepl("\\.aux\\.xml$", other)]
  file.copy(file.path(cube_dir, other), out_dir, overwrite = TRUE, copy.date = TRUE)
  # keep the source files' times: the screening cache (codes.tif) is valid only while newer than
  # screen.tif / water.tif / screen_scenes.csv
  for (f in tifs) Sys.setFileTime(file.path(out_dir, f), file.mtime(file.path(cube_dir, f)))
  # the results folder (ruska 2026-12-21 and later: water, clusters, classes, metrics, trends ... beside the
  # cube), cropped alike into <out_dir>/results; side runs (results/sensitivity) are left out
  rs <- ruska_dirs(cube_dir)$results
  if (dir.exists(rs)) {
    rd <- ruska_dirs(out_dir)$results
    dir.create(rd, recursive = TRUE, showWarnings = FALSE)
    for (f in list.files(rs, pattern = "\\.tif$")) {
      r <- rast(file.path(rs, f))
      dt <- datatype(r)[1]
      if (is.na(dt) || !nzchar(dt)) dt <- "FLT4S"
      na <- ruska:::file_nodata(file.path(rs, f))
      args <- list(crop(r, e, snap = "out"), file.path(rd, f), datatype = dt, gdal = c("COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER"),
                   overwrite = TRUE)
      if (is.finite(na)) args$NAflag <- na
      do.call(writeRaster, args)
      Sys.setFileTime(file.path(rd, f), file.mtime(file.path(rs, f)))
    }
    ro <- list.files(rs, pattern = "\\.(rds|txt)$")
    file.copy(file.path(rs, ro), rd, overwrite = TRUE, copy.date = TRUE)
  }
  # the cube's description for its new extent
  meta$nrow <- nrow(rc); meta$ncol <- ncol(rc)
  meta$extent <- c(xmin = xmin(rc), xmax = xmax(rc), ymin = ymin(rc), ymax = ymax(rc))
  meta$crop <- list(source = normalizePath(cube_dir), row0 = rowFromY(tmpl, ymax(rc) - res(rc)[2] / 2) - 1,
                    col0 = colFromX(tmpl, xmin(rc) + res(rc)[1] / 2) - 1, buffer = buffer, created = Sys.time())
  saveRDS(meta, file.path(out_dir, "cube.rds"))
  Sys.setFileTime(file.path(out_dir, "cube.rds"), file.mtime(file.path(cube_dir, "cube.rds")))
  # the polygon: as a raster (1 inside) and as a terra object
  zt <- rast(file.path(out_dir, "SCL.tif"), lyrs = 1)
  z <- rasterize(poly, zt, background = 0)
  names(z) <- "inside"
  writeRaster(z, file.path(out_dir, "zone.tif"), datatype = "INT1U", overwrite = TRUE)
  saveRDS(wrap(poly), file.path(out_dir, "polygon.rds"))
  # the snowman predictors (DEM, slope ...) of the site, cropped alike
  pdir <- file.path(meta$base_dir, meta$site_name, "predictors")
  if (dir.exists(pdir)) {
    dir.create(file.path(out_dir, "predictors"), showWarnings = FALSE)
    for (f in list.files(pdir, pattern = "\\.tif$")) {
      r <- try(rast(file.path(pdir, f)), silent = TRUE)
      if (inherits(r, "try-error")) next
      ep <- try(project(as.polygons(e, crs = crs(tmpl)), crs(r)), silent = TRUE)
      if (inherits(ep, "try-error")) next
      rp <- try(crop(r, ext(ep) + 100, snap = "out"), silent = TRUE)
      if (inherits(rp, "try-error")) next
      writeRaster(rp, file.path(out_dir, "predictors", f), gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
    }
  }
  message(sprintf("%s: %d x %d px, %d files, %.1f min", basename(out_dir), nrow(rc), ncol(rc),
                  length(tifs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(out_dir)
}

# check: the cropped cube gives the same model inputs (screening codes, harmonised standardised
# departures, weights) as the full cube for the same pixels, away from the crop's edge
check_crop <- function(cube_dir, out_dir, rows = 3) {
  full <- open_cube(cube_dir)
  sub <- open_cube(out_dir)
  ss <- ruska:::read_screening(sub)
  pf <- file.path(sub$dir, "pixelfit.rds")
  sa <- if (file.exists(pf)) readRDS(pf)$screen_args else NULL
  if (is.null(sa)) sa <- list()
  vars <- intersect(c("ndvi", "nirv", "ndmi"), ss$fit_vars)
  r0 <- sub$meta$crop$row0; c0 <- sub$meta$crop$col0
  rr <- round(sub$meta$nrow / 2) + 0:(rows - 1)
  a <- ruska:::pm_block_data(sub, rr[1], rows, vars, ss, 0.5, sa)
  b <- ruska:::pm_block_data(full, r0 + rr[1], rows, vars, ss, 0.5, sa)
  nc <- sub$meta$ncol
  idx_sub <- unlist(lapply(seq_len(rows), function(i) (i - 1) * nc + 3:(nc - 2)))
  idx_full <- unlist(lapply(seq_len(rows), function(i) (i - 1) * full$meta$ncol + c0 + 3:(nc - 2)))
  wa <- matrix(0, length(a$cl), nrow(sub$scenes)); wa[, a$cols] <- a$w
  wb <- matrix(0, length(b$cl), nrow(full$scenes)); wb[, b$cols] <- b$w
  dw <- max(abs(wa[idx_sub, ] - wb[idx_full, ]))
  dz <- sapply(vars, function(v) {
    za <- matrix(0, length(a$cl), nrow(sub$scenes)); za[, a$cols] <- a$z[[v]]
    zb <- matrix(0, length(b$cl), nrow(full$scenes)); zb[, b$cols] <- b$z[[v]]
    max(abs(za[idx_sub, ] - zb[idx_full, ]))
  })
  message(sprintf("%s check: max |weight diff| %.2g, max |z diff| %s (should be 0)", basename(out_dir), dw,
                  paste(sprintf("%s %.2g", vars, dz), collapse = ", ")))
  invisible(c(w = dw, dz))
}

polys <- vect(poly_file)
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
outs <- character(0)
for (i in seq_len(nrow(polys))) {
  nm <- gsub("[^A-Za-z0-9_-]", "_", as.character(polys[[poly_field]][i, 1]))
  od <- file.path(out_root, nm)
  crop_cube(cube_dir, polys[i], od, buffer = buffer)
  try(check_crop(cube_dir, od))
  outs <- c(outs, od)
}

# one tar of the crops (files already compressed, so no compression); send this file
old <- setwd(out_root)
utils::tar(basename(tar_file), files = basename(outs), compression = "none")
setwd(old)
message(sprintf("Written %s (%.0f MB)", tar_file, file.size(tar_file) / 1e6))
