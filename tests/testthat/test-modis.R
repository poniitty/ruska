test_that("modis_check() finds a wrong offset and apply_modis_offsets() moves it towards MODIS", {
  b <- file.path(tempdir(), "ruska_test_modis")
  suppressMessages(simulate_landsat_site(b, nrow = 20, ncol = 20, years = 2017:2018, revisit = 2, seed = 3,
                                         sats = c("LE07", "LC08", "LT05"),
                                         sensor_gain = list(LE07 = c(B08 = 0.94))))
  cb <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cb, workers = 1))
  suppressMessages(cluster_pixels(cb, n_clusters = 3, min_kept = 5))
  suppressMessages(sensor_offsets(cb, vars = "ndvi", priors = sensor_priors(source = "literature"), shade = "none"))
  # a "MODIS" record made from the cube: kept reflectance averaged over 5 x 5 px cells, with the simulated
  # ETM+ NIR gain undone (MODIS sees the true surface)
  sc <- cb$scenes
  refl <- read_cube(cb, bands = c("B02", "B03", "B04", "B08", "B11"), qa = FALSE)$refl
  codes <- read_screen(cb)
  le7 <- which(sc$satid == "LE07")
  refl$B08[, le7] <- refl$B08[, le7] / 0.94
  r0 <- terra::rast(file.path(cb$dir, "B04.tif"), lyrs = 1)
  g <- terra::aggregate(r0, 5)
  cell <- terra::cellFromXY(g, terra::xyFromCell(r0, seq_len(terra::ncell(r0))))
  keys <- unique(format(as.Date(sc$date)))
  lay <- c("nbar_red", "nbar_nir", "nbar_blue", "nbar_green", "nbar_swir1", "q_red", "q_nir")
  vals <- array(32767L, c(length(keys), terra::ncell(g), length(lay)), dimnames = list(NULL, NULL, lay))
  bands <- c(nbar_red = "B04", nbar_nir = "B08", nbar_blue = "B02", nbar_green = "B03", nbar_swir1 = "B11")
  for (j in seq_len(nrow(sc))) {
    k <- which(codes[, j] == 1L)
    if (length(k) < 10) next
    ki <- match(format(as.Date(sc$date[j])), keys)
    for (l in names(bands)) {
      m <- tapply(refl[[bands[[l]]]][k, j], factor(cell[k], levels = seq_len(terra::ncell(g))), mean)
      vals[ki, is.finite(m), l] <- as.integer(round(m[is.finite(m)] * 10000))
    }
    vals[ki, , c("q_red", "q_nir")] <- 0L
  }
  modis <- list(grid = list(ext = as.vector(terra::ext(g)), nrow = terra::nrow(g), ncol = terra::ncol(g),
                            crs = terra::crs(g)),
                nbar = list(keys = keys, values = vals))
  chk <- suppressMessages(modis_check(cb, modis, vars = "ndvi", min_cover = 0.5, min_cells = 2))
  expect_s3_class(chk, "ruska_modis_check")
  etm <- chk$offsets[chk$offsets$sensor == "ETM", ]
  expect_lt(etm$bridge, -0.01)                    # the gain, seen through MODIS
  expect_lt(abs(etm$residual), 0.012)             # and the harmonisation already removes it
  expect_true(all(c("raw", "harmonised", "within") %in% names(chk$trends)))
  expect_true(file.exists(file.path(cb$dir, "modis_check.rds")))
  # a wrong ETM offset: the check sees it, and applying the MODIS evidence moves it back
  sf <- file.path(cb$dir, "sensors.rds")
  so <- readRDS(sf)
  i <- which(so$coef$var == "ndvi" & so$coef$sensor == "ETM")
  right <- so$coef$offset[i]
  so$coef$offset[i] <- right + 0.03
  sd0 <- so$coef$offset_sd[i]
  saveRDS(so, sf)
  chk2 <- suppressMessages(modis_check(cb, modis, vars = "ndvi", min_cover = 0.5, min_cells = 2))
  r2 <- chk2$offsets$residual[chk2$offsets$sensor == "ETM"]
  expect_lt(r2, -0.015)
  suppressMessages(apply_modis_offsets(cb, chk2, max_z = 10))
  so2 <- readRDS(sf)
  j <- which(so2$coef$var == "ndvi" & so2$coef$sensor == "ETM")
  expect_lt(abs(so2$coef$offset[j] - right), 0.03)
  expect_lt(so2$coef$offset_sd[j], sd0)
  expect_true(isTRUE(so2$modis$applied))
  expect_true(file.exists(file.path(cb$dir, "sensors_premodis.rds")))
  expect_error(apply_modis_offsets(cb, chk2), "already")
})
