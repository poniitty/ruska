# the points file is written before any fitting: in this terra (1.7.65) writing a GeoPackage later in
# the same session crashed (GDAL), reading one works
pt_scl <- terra::rast(file.path(test_cube$dir, "SCL.tif"), lyrs = 1)
pt_cells <- which(test_truth$pixels$type != "lake")[c(10, 40, 120, 200)]
pt_xy <- terra::xyFromCell(pt_scl, pt_cells)
pt_e <- as.vector(terra::ext(pt_scl))
pt_file <- file.path(tempdir(), "ruska_points.gpkg")
terra::writeVector(terra::project(terra::vect(data.frame(x = c(pt_xy[, 1], pt_e[1] - 500), y = c(pt_xy[, 2], pt_e[3] - 500),
                                                         plot = c(letters[1:4], "out")),
                                              geom = c("x", "y"), crs = terra::crs(pt_scl)), "EPSG:4326"),
                   pt_file, overwrite = TRUE)
if (!file.exists(file.path(test_cube$dir, "screen.rds"))) suppressMessages(screen_cube(test_cube, max_cells = 100))
if (!file.exists(file.path(test_cube$dir, "clusters.rds"))) suppressMessages(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))
if (!file.exists(file.path(test_cube$dir, "pixelfit.rds"))) {
  suppressMessages(cluster_priors(test_cube, max_cells = 100))
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
}

test_that("extract_points() returns the curves of pixel_fit() and the kept observations", {
  w <- terra::values(terra::rast(file.path(test_cube$dir, "water.tif")))[, "water_mask"]
  fitted <- pt_cells[w[pt_cells] == 0]
  skip_if(length(fitted) < 2, "test points on water")
  cells <- pt_cells
  f <- pt_file
  expect_warning(ex <- extract_points(test_cube, f, id = "plot", vars = c("ndvi", "psri"), step = 2), "outside")
  expect_equal(ex$points$cell[1:4], cells)
  expect_true(is.na(ex$points$cell[5]))
  pl <- ex$points$plot[match(fitted, ex$points$cell)]
  expect_setequal(unique(ex$curves$plot), pl)
  pf <- pixel_fit(test_cube, cell = fitted[2], var = "psri", step = 2)
  cb <- ex$curves[ex$curves$plot == pl[2] & ex$curves$var == "psri", ]
  expect_equal(cb$value, pf$curves$fitted)
  expect_true(all(cb$se > 0 & cb$se <= cb$resid_sd + 1e-12))
  expect_true(all(cb$n_eff[!is.na(cb$days_to_obs) & cb$days_to_obs == 0] >= 1))
  o <- pf$obs
  ob <- ex$obs[ex$obs$plot == pl[2] & ex$obs$var == "psri", ]
  expect_true(all(ob$screen %in% 1:2))
  expect_true(nrow(ob) <= sum(o$screen %in% 1:2 & is.finite(o$psri)))
  expect_equal(o$psri[match(ob$date, o$date)], ob$value)
  m <- ex$metrics
  expect_true(all(c("peak", "up_doy") %in% m$metric[m$var == "ndvi"]))
  expect_true(any(is.finite(m$se)))
})

test_that("scene_check() summarises scenes against the fitted curves", {
  sc <- scene_check(test_cube, n_pixels = 100, min_obs = 10)
  expect_true(all(c("date", "season_year", "n", "z", "flag") %in% names(sc$scenes)))
  expect_true(all(is.finite(sc$scenes$z)))
  # the clean synthetic scenes sit on the curves
  expect_lt(abs(stats::median(sc$scenes$z)), 0.5)
  expect_true(all(c("start", "end", "scenes", "obs_share") %in% names(sc$episodes)))
})
