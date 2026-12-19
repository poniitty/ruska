test_that("the terrain simulator darkens shaded slopes, leaves flat ground alone and writes the DEM", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_terrain")
  unlink(b, recursive = TRUE)
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 12, ncol = 12, years = 2010:2014, revisit = 6, seed = 4,
    sats = "auto", terrain = list(dem = "ridges", period = 12, lonlat = c(10, 62),
                                  add = list(LT05 = c(B04 = 0.004)), quant = list(LT05 = 0.003))))
  te <- tr$terrain
  pole <- sin(te$slope) * cos(te$aspect)
  expect_lt(stats::median(te$ci[pole > 0.3, ]), stats::median(te$ci[pole < -0.3, ]))
  expect_gt(mean(te$shadow[pole > 0.3, ]), mean(te$shadow[pole < -0.3, ]))
  expect_true(file.exists(file.path(b, "synthetic_ls", "predictors", "COPDEM.tif")))
  lss <- utils::read.csv(file.path(b, "synthetic_ls", "imagery", "lss_final.csv"))
  expect_true(all(is.finite(lss$SUN_AZIMUTH)))
  # the factor is 1 on flat ground
  f <- ruska:::sim_terrain_factor(list(el = 40, shadow = matrix(FALSE, 1, 1), ci = matrix(sin(40 * pi / 180), 1, 1),
                                       diffuse = c(B04 = 0.15, B08 = 0.08), svf = 1), 1)
  expect_equal(unname(unlist(f)), c(1, 1))
  # the pipeline and the aspect diagnostics run on it
  cb <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cb, workers = 1))
  suppressMessages(cluster_pixels(cb, n_clusters = 2, min_kept = 5))
  suppressMessages(sensor_offsets(cb, vars = "ndvi", priors = sensor_priors(source = "literature")))
  expect_true(file.exists(file.path(cb$dir, "terrain.tif")))
  # site_dem(): COPDEM.tif first, ALOSDEM.tif of older snowman versions as the fallback; a newer DEM file
  # makes terrain_layers() recompute terrain.tif
  pd <- file.path(b, "synthetic_ls", "predictors")
  expect_equal(basename(site_dem(cb)), "COPDEM.tif")
  file.rename(file.path(pd, "COPDEM.tif"), file.path(pd, "ALOSDEM.tif"))
  expect_equal(basename(site_dem(cb)), "ALOSDEM.tif")
  file.copy(file.path(pd, "ALOSDEM.tif"), file.path(pd, "COPDEM.tif"))
  Sys.setFileTime(file.path(pd, "COPDEM.tif"), Sys.time() + 60)
  expect_message(terrain_layers(cb), "older than COPDEM.tif")
  ad <- suppressMessages(aspect_diagnostics(cb, n_rows = 12, min_slope = 15))
  expect_s3_class(ad, "ruska_aspect_diagnostics")
  expect_true(all(c("contrast", "sensor", "part", "mean") %in% names(ad$eras)))
  expect_true(all(c("mean_ci", "shaded") %in% names(ad$illumination)))
})

test_that("the sensor correction follows the illumination on the slope", {
  so <- list(coef = data.frame(var = "ndvi", sensor = "TM", offset = -0.07, slope = 0, curv = 0, shape1 = 0,
                               shape2 = 0, cillum = 0.035),
             illum = data.frame(var = "ndvi", dsun = 0, dsun_lev = 0, dcosi = 0, dcosi_lev = 0), shape = "none")
  il <- list(dsun = rep(0, 2), sec = rep(0, 2), ci = matrix(c(0.1, 0.9), 1))
  off <- ruska:::sensor_correction(so, "ndvi", rep("TM", 2), matrix(0.5, 1, 2), il)
  expect_equal(off[1, 2] - off[1, 1], 0.035 * 0.8)          # sunlit slope: smaller TM offset than shaded
  so$coef$cdark <- -0.1                                      # deep shade: an extra step below cos i 0.3
  off2 <- ruska:::sensor_correction(so, "ndvi", rep("TM", 2), matrix(0.5, 1, 2), il)
  expect_equal(off2[1, 1] - off[1, 1], -0.1 * 0.2)
  expect_equal(off2[1, 2], off[1, 2])
  g <- sensor_priors()
  expect_true(is.finite(g$dci[g$var == "ndvi"][1]))
  expect_lt(g$offset[g$var == "ndvi" & g$sensor == "TM"], g$offset[g$var == "ndvi" & g$sensor == "ETM"])
})

test_that("the shade-darkness surface darkens ETM+ / TM NDVI of dark pixels, more in shade", {
  sf <- shade_surface()
  expect_true(all(c("ETM", "ETMd", "TM") %in% sf$sensor))
  v <- ruska:::shade_lookup(sf, "ETM", c(0.05, 0.85, 0.85), c(0.04, 0.04, 0.3))
  expect_lt(v[1], v[2])                    # shaded darker than sunlit at the same NIR
  expect_lt(v[2], v[3])                    # dark below bright
  expect_lt(abs(v[3]), 0.005)              # bright sunlit pixels: no extra offset
  so <- list(coef = data.frame(var = "ndvi", sensor = "TM", offset = -0.07, slope = 0, curv = 0, shape1 = 0,
                               shape2 = 0), illum = data.frame(var = "ndvi", dsun = 0, dsun_lev = 0, dcosi = 0,
                               dcosi_lev = 0), shape = "none", shade = sf)
  il <- list(dsun = rep(0, 2), sec = rep(0, 2), nir = matrix(c(0.04, 0.3), 1))
  off <- ruska:::sensor_correction(so, "ndvi", rep("TM", 2), matrix(0.5, 1, 2), il)
  expect_lt(off[1, 1], off[1, 2] - 0.02)
  expect_equal(ruska:::sensor_correction(so, "nirv", rep("TM", 2), matrix(0.5, 1, 2), il), NULL)
})
