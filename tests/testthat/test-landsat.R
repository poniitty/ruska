ls_base <- file.path(tempdir(), "ruska_test_ls")
ls_truth <- suppressMessages(simulate_landsat_site(ls_base, nrow = 12, ncol = 14, years = 2021:2022,
                                                   revisit = 3, seed = 7, sats = c("LE07", "LC08", "LT05")))
ls_cube <- suppressMessages(build_cube("synthetic_ls", ls_base))

test_that("QA_PIXEL is translated into scene classes and back", {
  scl <- c(0L, 2L, 3L, 4L, 6L, 8L, 9L, 10L, 11L)
  expect_equal(landsat_scl(landsat_qa_from_scl(scl)), scl)
  # real Collection 2 values: 21824 clear land, 21952 clear water, 22280 high-confidence cloud,
  # 23888 cloud shadow, 30048 snow, 1 fill
  expect_equal(landsat_scl(c(21824, 21952, 22280, 23888, 30048, 1)), c(4L, 6L, 9L, 3L, 11L, 0L))
  expect_equal(landsat_scl(21824, radsat = 2), 1L)
  expect_equal(landsat_scl(30048, radsat = 2), 11L)        # saturated snow stays snow
  expect_equal(landsat_scl(21824, radsat = 512), 0L)       # dropped pixel
})

test_that("Landsat file names are parsed", {
  p <- landsat_parse_files("LC08_L2SP_196011_20230715_20230725_02_T1_100212GMT.tif")
  expect_equal(p$satid, "LC08")
  expect_equal(c(p$path, p$row), c(196L, 11L))
  expect_equal(p$date, as.Date("2023-07-15"))
  expect_equal(p$time, "100212")
})

test_that("a Landsat cube has the Sentinel-2-like bands and recovers the reflectances", {
  expect_equal(ls_cube$meta$platform, "landsat")
  expect_true(all(c("B02", "B03", "B04", "B08", "B11", "B12", "SCL") %in% ls_cube$meta$variables))
  s <- ls_cube$scenes
  expect_equal(nrow(s), nrow(ls_truth$scenes))
  expect_setequal(unique(s$sensor), c("ETM", "OLI", "TM"))
  expect_true(all(!is.na(s$sun_azimuth)))
  b <- read_cube(ls_cube)
  truth <- synthetic_truth(ls_truth, s$date, indices = NULL, snow = TRUE)
  clean <- ls_truth$contamination == 0
  d <- (b$refl$B08 - truth$B08)[clean]
  expect_lt(abs(mean(d, na.rm = TRUE)), 0.005)
  expect_equal(default_indices(ls_cube), c("ndvi", "nirv", "ndmi"))
})

test_that("screening and clustering run on a Landsat cube", {
  ss <- suppressMessages(screen_cube(ls_cube, workers = 1))
  expect_setequal(read_screening(ls_cube)$fit_vars,
                  c("B02", "B08", "B11", "ndvi", "nirv", "ndmi"))
  scr <- read_screen(ls_cube)
  clean <- ls_truth$contamination == 0
  expect_gt(mean(scr[clean] %in% 1:2), 0.8)
  cl <- suppressMessages(cluster_pixels(ls_cube, n_clusters = 3, min_kept = 5))
  expect_true(file.exists(file.path(ls_cube$dir, "cluster.tif")))
})

test_that("subset_site() crops a site into the same layout", {
  tf <- suppressMessages(subset_site("synthetic_ls", ls_base, size = 6, workers = 1))
  expect_true(file.exists(tf))
  sub <- file.path(ls_base, "synthetic_ls_sub")
  f <- list.files(file.path(sub, "imagery"), "\\.tif$", full.names = TRUE)
  expect_equal(length(f), nrow(ls_truth$scenes))
  r <- terra::rast(f[1])
  expect_equal(dim(r)[1:2], c(6, 6))
  expect_true("QA_PIXEL" %in% names(r))
  expect_true(file.exists(file.path(sub, "imagery", "lss_final.csv")))
  cb <- suppressMessages(build_cube("synthetic_ls_sub", ls_base))
  expect_equal(c(cb$meta$nrow, cb$meta$ncol), c(6, 6))
})

test_that("sensor_offsets() recovers a simulated sensor bias and none where there is none", {
  b2 <- file.path(tempdir(), "ruska_test_ls_gain")
  suppressMessages(simulate_landsat_site(b2, nrow = 20, ncol = 20, years = 2017:2018, revisit = 2, seed = 3,
                                         sats = c("LE07", "LC08", "LT05"),
                                         sensor_gain = list(LE07 = c(B08 = 0.94))))
  cb <- suppressMessages(build_cube("synthetic_ls", b2))
  suppressMessages(screen_cube(cb, workers = 1))
  suppressMessages(cluster_pixels(cb, n_clusters = 3, min_kept = 5))
  so <- suppressMessages(sensor_offsets(cb, vars = "ndvi"))
  expect_s3_class(so, "ruska_sensors")
  etm <- so$coef[so$coef$sensor == "ETM", ]
  tm <- so$coef[so$coef$sensor == "TM", ]
  # NIR x 0.94 lowers NDVI by about 0.06 x NIR x red / (NIR + red)^2 x 2, ~0.02-0.03 at NDVI 0.5-0.7
  expect_lt(etm$offset, -0.012)
  expect_gt(etm$offset, -0.045)
  expect_lt(abs(tm$offset), 0.012)
  expect_true(all(so$coef$offset_sd > 0 & so$coef$offset_sd <= so$coef$prior_sd))
  expect_true(file.exists(file.path(cb$dir, "sensors.rds")))
  # the harmonisation is applied in the pixel models' data
  ss <- ruska:::read_screening(cb)
  d <- ruska:::pm_block_data(cb, 1, 2, "ndvi", ss, 0.5, ss$screen_args)
  expect_true(is.matrix(d$z$ndvi))
  rb <- suppressMessages(sensor_robustness(cb, tests = c("split", "season"), n_split = 2))
  expect_s3_class(rb, "ruska_sensor_check")
  expect_true(all(c("empirical_sd", "ratio") %in% names(rb$split)))
  expect_true(all(c("early", "middle", "late") %in% rb$season$third))
})

test_that("Landsat 7 scenes from 2020 form their own sensor class", {
  sc <- data.frame(sensor = c("ETM", "ETM", "OLI", "TM"), satid = c("LE07", "LE07", "LC08", "LT05"),
                   date = as.Date(c("2019-07-01", "2020-07-01", "2020-07-01", "2005-07-01")))
  expect_equal(ruska:::sensor_class(sc), c("ETM", "ETMd", "OLI", "TM"))
})
