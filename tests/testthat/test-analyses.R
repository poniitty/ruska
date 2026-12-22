test_that("land-cover mask, treeline, predictors, treeline greening and drivers recover planted patterns", {
  skip_if_not_installed("mgcv")
  b <- file.path(tempdir(), "ruska_test_analyses")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 60, ncol = 60, years = 2021, revisit = 16, seed = 3,
                                         sats = c("LC08")))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry = FALSE))
  tmpl <- terra::rast(file.path(cb$dir, "SCL.tif"), lyrs = 1)
  set.seed(4)
  nr <- terra::nrow(tmpl); nc <- terra::ncol(tmpl)
  rr <- row(matrix(0, nr, nc)); cc <- col(matrix(0, nr, nc))
  # elevation ramp 300-900 m from south to north with gentle bumps; treeline at 600 m
  z <- 900 - (rr - 1) * 10 + 15 * sin(cc / 4) + 10 * cos(rr / 3)
  zv <- as.vector(t(z))
  pdir <- file.path(b, "synthetic_ls", "predictors")
  dir.create(pdir, showWarnings = FALSE)
  terra::writeRaster(terra::rast(tmpl, vals = zv), file.path(pdir, "COPDEM.tif"), overwrite = TRUE)
  p_tree <- 0.8 * stats::plogis(-(zv - 600) / 15)
  lc <- ifelse(stats::runif(length(zv)) < p_tree, 10, 100)
  built <- (rr == 30 & cc %in% 5:9)                       # a short road
  lc[as.vector(t(built))] <- 50
  terra::writeRaster(terra::rast(tmpl, vals = lc), file.path(pdir, "ESALC.tif"), overwrite = TRUE, datatype = "INT1U")
  # mask: the road and a 1-px ring
  w <- suppressMessages(water_mask(cb))
  bm <- terra::values(w$built_mask, mat = FALSE)
  expect_equal(sum(bm), 3 * 7)
  expect_true(all(terra::values(w$water_mask, mat = FALSE)[bm == 1] == 1))
  wm2 <- suppressMessages(water_mask(cb, mask_built = FALSE))
  expect_equal(sum(terra::values(wm2$built_mask, mat = FALSE)), 0)
  suppressMessages(water_mask(cb))
  # treeline
  tl <- suppressMessages(find_treeline(cb))
  expect_true(tl$detected)
  expect_lt(abs(tl$params$z_mean - 600), 25)
  expect_false(tl$params$spatial)
  # planted trends: peak trend 0.02 per decade in a band 0..+100 m above the line, 0 elsewhere; mean
  # trend from the wetness index; typical values from elevation
  dz <- terra::values(tl$dz$dz_treeline, mat = FALSE)
  pr <- suppressMessages(site_predictors(cb))
  expect_true(all(c("elevation", "twi", "solar", "tree_share", "dz_treeline", "treeline_belt", "landcover") %in%
                  names(pr)))
  # treeline belt: within 50 m vertically of the line, and present on both sides of it
  belt <- terra::values(pr$treeline_belt, mat = FALSE)
  expect_true(all(abs(dz[which(belt == 1)]) <= 50))
  expect_true(any(belt == 1 & dz > 0, na.rm = TRUE) && any(belt == 1 & dz < 0, na.rm = TRUE))
  expect_true(all(belt[which(abs(dz) > 50)] == 0))
  twi <- terra::values(pr$twi, mat = FALSE)
  hump <- ifelse(dz > 0 & dz < 100, 0.02, 0)
  mean_tr <- 0.01 * as.vector(scale(twi)) + stats::rnorm(length(twi), 0, 0.002)
  vals <- cbind(peak_trend = hump + stats::rnorm(length(dz), 0, 0.004), peak_trend_se = 0.004,
                mean_trend = mean_tr, mean_trend_se = 0.002 + 0.002 * stats::runif(length(dz)),
                typical_peak = 0.7 - 0.0005 * (zv - 300), typical_mean = 0.4)
  r <- terra::rast(tmpl, nlyrs = ncol(vals))
  names(r) <- colnames(vals)
  terra::values(r) <- vals
  dir.create(ruska_dirs(cb)$results, showWarnings = FALSE)
  terra::writeRaster(r, file.path(ruska_dirs(cb)$results, "trend_ndvi.tif"), overwrite = TRUE)
  tg <- suppressMessages(treeline_greening(cb, metrics = c("peak", "mean"), block_m = 300, n_boot = 199,
                                           range_m = c(-250, 280), plot = FALSE))
  tt <- tg$tests
  pk <- tt[tt$response == "ndvi_peak", ]
  expect_gt(pk$estimate[pk$test == "peak_dz_m"], 0)
  expect_lt(pk$estimate[pk$test == "peak_dz_m"], 110)
  expect_gt(pk$lo[pk$test == "near_above_minus_near_below"], 0.005)
  mn <- tt[tt$response == "ndvi_mean", ]
  expect_true(file.exists(file.path(ruska_dirs(cb)$summary, "treeline_tests_trend.csv")))
  # drivers: the mean trend is a function of the wetness index
  gd <- suppressMessages(greening_drivers(cb, metrics = "mean", n = 3000, folds = 3, block_m = 300, plot = FALSE))
  im <- gd$importance[gd$importance$response == "ndvi_mean", ]
  expect_equal(im$term[which.max(im$unique_dev)], "twi")
  expect_equal(im$shape[im$term == "twi"], "rising")
  expect_gt(gd$fit$cv_r2, 0.5)
  # the belt enters as a factor beside elevation, with its own concurvity
  expect_true("treeline_belt" %in% im$term)
  expect_false(is.na(im$concurvity[im$term == "treeline_belt"]))
  expect_true(file.exists(file.path(ruska_dirs(cb)$summary, "drivers", "drivers_trend_importance.csv")))
  # raw (marginal) pattern beside the partial effects: the planted TWI effect rises in both
  mg <- gd$shapes[gd$shapes$kind == "marginal" & gd$shapes$term == "twi", ]
  expect_gt(nrow(mg), 3)
  expect_gt(stats::cor(mg$x, mg$effect), 0.8)
  # a later call for another metric keeps the earlier rows in the tables
  suppressMessages(greening_drivers(cb, metrics = "peak", n = 2000, folds = 3, block_m = 300, importance = FALSE,
                                    plot = FALSE))
  ft <- utils::read.csv(file.path(ruska_dirs(cb)$summary, "drivers", "drivers_trend_fit.csv"))
  expect_true(all(c("ndvi_mean", "ndvi_peak") %in% ft$response))
  # typical values as the response: no `typical` predictor of itself
  gt <- suppressMessages(greening_drivers(cb, response = "typical", metrics = "peak", n = 2000, folds = 3,
                                          block_m = 300, importance = FALSE, plot = FALSE))
  expect_false("typical" %in% gt$importance$term)
  s <- collect_summaries(ruska_dirs(cb)$summary)
  expect_true(all(c("drivers/drivers_trend_fit", "treeline", "treeline_tests_trend") %in% names(s)))
  # snow-cover change from kinos' yearly maps over the trend's years: planted slopes, forest left out by kinos
  md <- file.path(b, "synthetic_ls", "kinos", "results", "maps")
  dir.create(md, recursive = TRUE, showWarnings = FALSE)
  yrs <- 2000:2022
  sl_true <- 8 * sin(as.vector(t(cc)) / 5)                         # days per decade
  scd <- sapply(yrs, function(y) 200 - 0.05 * (zv - 600) + sl_true * (y - 2011) / 10 + stats::rnorm(length(zv), 0, 3))
  scd[lc == 10, ] <- NA
  rs <- terra::rast(tmpl, nlyrs = length(yrs)); names(rs) <- yrs
  terra::values(rs) <- scd
  terra::writeRaster(rs, file.path(md, "scd_annual.tif"), overwrite = TRUE)
  sc <- suppressMessages(snow_scd_change(cb, c(2005, 2020)))
  expect_equal(attr(sc, "years"), c(2005L, 2020L))
  scv <- terra::values(sc$snow_scd_change, mat = FALSE)
  imp <- terra::values(sc$snow_change_imputed, mat = FALSE)
  open <- which(lc != 10 & imp == 0)
  expect_gt(stats::cor(scv[open], sl_true[open]), 0.95)
  expect_true(all(is.finite(scv[lc == 10 & !is.na(imp)])))        # forest filled
  expect_true(all(imp[lc == 10 & !is.na(imp)] == 1))
  expect_null(suppressMessages(snow_scd_change(cb, c(1980, 2020))))  # kinos maps cover too little of it
  # in the drivers model, for the trend's own years
  saveRDS(list(period = c(2005L, 2020L)), file.path(ruska_dirs(cb)$results, "trends.rds"))
  gd3 <- suppressMessages(greening_drivers(cb, metrics = "mean", n = 2000, folds = 3, block_m = 300,
                                           importance = FALSE, plot = FALSE))
  f3 <- gd3$fit[gd3$fit$response == "ndvi_mean", ]
  expect_true(grepl("snow_scd_change", f3$predictors))
  expect_false(grepl("tree_share", f3$predictors))
  expect_equal(c(f3$snow_change_start, f3$snow_change_end), c(2005, 2020))
  # a line across a corner of the site (almost all of it below): no belt, and no belt term
  tlf <- ruska_file(cb, "treeline.tif")
  tr <- terra::rast(tlf)
  tr2 <- tr[["dz_treeline"]] - 280
  names(tr2) <- "dz_treeline"
  terra::writeRaster(tr2, tlf, overwrite = TRUE)
  expect_message(pr2 <- site_predictors(cb, force = TRUE), "no belt")
  expect_true(all(terra::values(pr2$treeline_belt, mat = FALSE) %in% c(0, NA)))
  gd2 <- suppressMessages(greening_drivers(cb, metrics = "mean", n = 2000, folds = 3, block_m = 300,
                                           importance = FALSE, plot = FALSE))
  expect_false(grepl("treeline_belt", gd2$fit$predictors[gd2$fit$response == "ndvi_mean"]))
})

test_that("find_treeline() reports a missing treeline without failing", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_notreeline")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 12, ncol = 12, years = 2010:2012, revisit = 8, seed = 1))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry = FALSE))
  # no land cover: no treeline, and so on a site without DEM or too few land pixels
  tl <- suppressMessages(find_treeline(cb))
  expect_false(tl$detected)
  f <- file.path(ruska_dirs(cb)$summary, "treeline.csv")
  expect_true(file.exists(f))
  expect_false(as.logical(utils::read.csv(f)$detected[1]))
  expect_null(suppressMessages(treeline_greening(cb)))
})

test_that("treeline zones stay in order for wide transitions", {
  for (W in c(0, 100, 300, 350, 400, 600)) {
    zr <- ruska:::treeline_range(W, c(-300, 400), 150)
    edges <- c(zr[1], -W / 2 - 150, -W / 2, W / 2, W / 2 + 150, zr[2])
    expect_false(is.unsorted(edges))
    expect_gte(edges[2] - edges[1], 100)
    expect_gte(edges[6] - edges[5], 100)
  }
  expect_equal(ruska:::treeline_range(100, c(-300, 400), 150), c(-300, 400))
})
