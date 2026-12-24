ls_base <- file.path(tempdir(), "ruska_test_ls")
ls_truth <- suppressMessages(simulate_landsat_site(ls_base, nrow = 12, ncol = 14, years = 2021:2022,
                                                   revisit = 3, seed = 7, sats = c("LE07", "LC08", "LT05")))
ls_cube <- suppressMessages(build_cube("synthetic_ls", ls_base))

test_that("QA_PIXEL is translated into scene classes and back", {
  scl <- c(0L, 2L, 3L, 4L, 6L, 9L, 10L, 11L)
  expect_equal(landsat_scl(landsat_qa_from_scl(scl)), scl)
  expect_equal(landsat_scl(landsat_qa_from_scl(8L)), 9L)   # Collection 2 flags high-confidence cloud only
  expect_false(any(landsat_qa_invalid(landsat_qa_from_scl(scl))))
  # real Collection 2 values: 21824 clear land, 21952 clear water, 22280 high-confidence cloud,
  # 23888 cloud shadow, 30048 snow, 1 fill
  expect_equal(landsat_scl(c(21824, 21952, 22280, 23888, 30048, 1)), c(4L, 6L, 9L, 3L, 11L, 0L))
  expect_equal(landsat_scl(21824, radsat = 2), 1L)
  expect_equal(landsat_scl(30048, radsat = 2), 11L)        # saturated snow stays snow
  expect_equal(landsat_scl(21824, radsat = 512), 0L)       # dropped pixel
  expect_equal(landsat_scl(c(22080, 5696)), c(2L, 2L))     # medium cloud confidence: uncertain
})

test_that("averaged QA_PIXEL values are recognised and left to the screening", {
  # real values of Landsat 8 / 9 and of Landsat 4-7: clear, water, snow, shadow, cloud, dilated cloud, cirrus, fill
  real <- c(1, 21824, 21826, 21952, 22080, 22280, 23888, 24088, 24344, 30048, 54596, 55052,
            5440, 5442, 5504, 5696, 5896, 7440, 7568, 7696, 7960, 13600, 13664)
  expect_false(any(landsat_qa_invalid(c(real, NA))))
  # one WRS row with data and one without (fill 1), averaged and rounded down or up
  for (q in setdiff(real, 1)) expect_true(all(landsat_qa_invalid(c(floor((q + 1) / 2), ceiling((q + 1) / 2)))))
  # the two rows' masks differ: clear with cloud, shadow or snow
  expect_true(all(landsat_qa_invalid((21824 + c(22280, 23888, 30048)) / 2)))
  expect_true(all(landsat_qa_invalid((5440 + c(5896, 7440, 13600)) / 2)))
  expect_equal(landsat_scl(c((21824 + 1) %/% 2, (21824 + 22280) / 2)), c(2L, 2L))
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
  expect_true(file.exists(ruska_file(ls_cube, "cluster.tif")))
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
  # the synthetic sensors have no real-world differences: the wide literature prior, so the test is of the
  # estimator (the global pair prior would pull TM towards -0.07)
  # (and no shade-darkness surface, which describes real sensors too)
  so <- suppressMessages(sensor_offsets(cb, vars = "ndvi", priors = sensor_priors(source = "literature"),
                                        shade = "none"))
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

test_that("a sensor's level and season terms need three shared years, as its offset does", {
  set.seed(1)
  site <- function(etm_years, slope) {
    sc <- rbind(expand.grid(sensor = "OLI", year = 2013:2018, s = c(150, 170, 190, 210), stringsAsFactors = FALSE),
                expand.grid(sensor = "ETM", year = etm_years, s = c(152, 172, 192, 212), stringsAsFactors = FALSE))
    sc$scene <- seq_len(nrow(sc))
    sc$err <- stats::rnorm(nrow(sc), 0, 0.01)
    level <- stats::runif(80, 0.2, 0.8)
    d <- merge(sc, data.frame(cell = 1:80, level = level, cluster = 1 + (level > 0.5)))
    d$lev <- d$level - 0.5
    d$ndvi <- d$err + (d$sensor == "ETM") * (-0.03 + slope * d$lev) + stats::rnorm(nrow(d), 0, 0.02)
    d[c("sec", "dsun", "dcosi", "ddark")] <- 0
    list(d = d, vars = "ndvi", x_site = 0, terrain = FALSE, illumination = FALSE, window = c(140, 220), s_scene = sc$s)
  }
  p <- sensor_priors(source = "literature")
  one <- ruska:::sensor_estimate(site(2018, -0.3), priors = p)$coef
  expect_equal(one$shared_years, 1)
  expect_equal(c(one$slope, one$curv, one$shape1, one$shape2), rep(0, 4))
  expect_equal(one$slope_sd, 0.1)
  many <- ruska:::sensor_estimate(site(2013:2018, -0.3), priors = p)$coef
  expect_equal(many$shared_years, 6)
  expect_lt(many$slope, -0.2)
  # a narrow prior of the season shape (the global one) is used also without local evidence
  p$shape2 <- -0.011
  p$shape2_sd <- 0.01
  expect_equal(ruska:::sensor_estimate(site(2018, 0), priors = p)$coef$shape2, -0.011)
})

test_that("the global sensor prior gives site-specific means and widths", {
  g <- sensor_priors()
  etm <- g[g$var == "ndvi" & g$sensor == "ETM", ]
  tm <- g[g$var == "ndvi" & g$sensor == "TM", ]
  expect_lt(etm$offset, -0.03)
  expect_lt(tm$offset, etm$offset)
  expect_gt(etm$offset_sd, etm$tau)                       # tau + prediction + source uncertainty
  expect_lt(etm$offset_sd, 0.03)
  expect_true(all(c("haze", "blue0") %in% names(g)))
  expect_true("default" %in% g$sensor)
  lit <- sensor_priors(source = "literature")
  expect_equal(lit$offset_sd[1], 0.05)
})

test_that("the pair fit removes haze and evaluates the offset in clean air", {
  set.seed(1)
  np <- 30
  pd <- do.call(rbind, lapply(seq_len(np), function(k) {
    n <- 400
    lev <- runif(n, 0.1, 0.8)
    haze <- rnorm(1, 0, 0.012) + rnorm(n, 0, 0.004)        # scene-wide haze of one scene + local variation
    db <- 0.006 + haze                                     # ETM+ bluer than OLI in clean air, plus haze
    d <- -0.045 + 0.1 * (lev - 0.5)^2 - 2 * haze + rnorm(1, 0, 0.004) + rnorm(n, 0, 0.02)
    data.frame(pair = k, sensor_a = "ETM", sensor_b = "OLI", level = lev, u = runif(1, -1, 1), db = db, ndvi = d)
  }))
  so <- list(coef = data.frame(var = "ndvi", sensor = "ETM", offset = 0, slope = 0, curv = 0, shape1 = 0, shape2 = 0))
  po <- ruska:::pair_offsets(pd, so, "ndvi", priors = sensor_priors(source = "literature"))
  expect_lt(abs(po$offset - (-0.045)), 0.006)
  expect_lt(abs(po$haze - (-2)), 0.4)
  expect_true(is.finite(po$prior_z))
  # without the blue difference the scene haze stays in the offset's noise but the clean-air reference is lost
  pd0 <- pd
  pd0$db <- NULL
  po0 <- ruska:::pair_offsets(pd0, so, "ndvi", priors = sensor_priors(source = "literature"))
  expect_gt(po0$pair_offset_se, po$pair_offset_se)
})

test_that("few pairs move the offset less from the prior", {
  set.seed(2)
  mk <- function(np) do.call(rbind, lapply(seq_len(np), function(k) {
    n <- 300
    lev <- runif(n, 0.1, 0.8)
    data.frame(pair = k, sensor_a = "ETM", sensor_b = "OLI", level = lev, u = runif(1, -1, 1), db = 0.006,
               ndvi = -0.010 + rnorm(1, 0, 0.03) + rnorm(n, 0, 0.02))      # true offset far from the prior
  }))
  so <- list(coef = data.frame(var = "ndvi", sensor = "ETM", offset = 0, slope = 0, curv = 0, shape1 = 0, shape2 = 0))
  pri <- sensor_priors()                                                     # global: ETM about -0.047
  few <- ruska:::pair_offsets(mk(8), so, "ndvi", priors = pri)
  many <- ruska:::pair_offsets(mk(80), so, "ndvi", priors = pri)
  expect_gt(few$offset_sd, many$offset_sd)
  pm <- pri$offset[pri$var == "ndvi" & pri$sensor == "ETM"]
  # the share of the way from the prior to the pairs' own estimate
  share <- function(po) (po$offset - pm) / (po$pair_offset - pm)
  expect_lt(share(few), share(many))
  expect_gt(share(many), 0.6)
})

test_that("the late ETM+ drift and the season shape enter the per-observation correction", {
  so <- list(coef = data.frame(var = "ndvi", sensor = "ETMd", offset = -0.04, slope = 0, curv = 0, shape1 = 0,
                               shape2 = -0.012, drift = 0.004),
             illum = data.frame(var = "ndvi", dsun = 0, dsun_lev = 0, dcosi = 0, dcosi_lev = 0),
             shape = "season", season_u = c(-1, 0, 1, 0),
             scene_time = c(2021.5, 2021.5, 2021.5, 2023.5))
  il <- list(dsun = rep(0, 4), sec = rep(0, 4))
  off <- ruska:::sensor_correction(so, "ndvi", rep("ETMd", 4), matrix(0.5, 1, 4), il)
  expect_equal(off[1, 2], -0.04 + 0.012 / 3)                 # mid-season: smallest offset
  expect_lt(off[1, 1], off[1, 2])                            # early and late larger
  expect_equal(off[1, 4] - off[1, 2], 0.008)                 # two years of drift
  g <- sensor_priors()
  expect_lt(g$shape2[g$var == "ndvi" & g$sensor == "ETM"], 0)
  # the late-ETM+ drift is carried by the acquisition-timing term (lower sun, higher NDVI) since 2026-12-14
  expect_lt(g$dsun[g$var == "ndvi" & g$sensor == "ETMd"], 0)
  # and ETM+ reads lower than OLI at low sun (global table, 994 areas)
  expect_lt(g$lowsun[g$var == "ndvi" & g$sensor == "ETM"], 0)
  so$scene_sun <- c(40, 40, 15, 40)
  so$coef$lowsun <- -0.01
  off2 <- ruska:::sensor_correction(so, "ndvi", rep("ETMd", 4), matrix(0.5, 1, 4), il)
  expect_equal(off2[1, 3] - off[1, 3], -0.015)
})

test_that("Landsat 7 scenes from 2020 form their own sensor class", {
  sc <- data.frame(sensor = c("ETM", "ETM", "OLI", "TM"), satid = c("LE07", "LE07", "LC08", "LT05"),
                   date = as.Date(c("2019-07-01", "2020-07-01", "2020-07-01", "2005-07-01")))
  expect_equal(ruska:::sensor_class(sc), c("ETM", "ETMd", "OLI", "TM"))
})
