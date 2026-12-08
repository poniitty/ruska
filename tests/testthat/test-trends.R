test_that("fit_trends() recovers simulated timing and greenness trends on a sparse multi-sensor record", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_trend")
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 20, ncol = 20, years = 2005:2020, revisit = 6, seed = 5,
    sats = "auto", sensor_gain = list(LE07 = c(B08 = 0.96)),
    keep = function(y) ifelse(y < 2011, 0.4, 1),
    trends = list(gmax = c(0.06, 0.02), spring = c(-5, 1), autumn = c(3, 1)), drought_year = 2012))
  cube <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cube))
  suppressMessages(cluster_pixels(cube, n_clusters = 3, min_kept = 5))
  suppressMessages(cluster_priors(cube))
  expect_true(file.exists(file.path(cube$dir, "sensors.rds")))
  suppressMessages(fit_trends(cube, vars = "ndvi", n_draws = 10))
  v <- terra::values(terra::rast(file.path(cube$dir, "trend_ndvi.tif")))
  expect_equal(colnames(v), ruska:::trend_layer_names())
  px <- tr$pixels
  tt <- (tr$years$year - mean(range(tr$years$year))) / 10
  slope <- function(M) apply(M, 1, function(y) stats::coef(stats::lm(y ~ tt))[2])
  real_sp <- slope(tr$timing$spring)
  real_au <- slope(tr$timing$autumn)
  ok <- px$type %in% c("heath", "meadow", "birch_forest") & !is.na(v[, "spring_shift_trend"])
  expect_gt(sum(ok), 100)
  # the trend model itself is biased by ~1.9 d / decade here (no sensor differences, no correction: +1.9);
  # see CLAUDE.md
  expect_lt(abs(mean(v[ok, "spring_shift_trend"]) - mean(real_sp[ok])), 2.5)
  expect_lt(abs(mean(v[ok, "autumn_shift_trend"]) - mean(real_au[ok])), 2)
  expect_gt(mean(v[ok, "amplitude_rel_trend"]), 0.02)
  expect_gt(mean(v[ok, "peak_trend"]), 0)
  expect_gt(mean(v[ok, "season_length_trend"]), 0)
  expect_true(all(v[ok, "spring_shift_trend_se"] > 0))
  # a shorter trend period: finite estimates, wider standard errors
  suppressMessages(fit_trends(cube, vars = "ndvi", n_draws = 6, year_range = c(2011, 2020)))
  v2 <- terra::values(terra::rast(file.path(cube$dir, "trend_ndvi.tif")))
  expect_gt(mean(is.finite(v2[ok, "peak_trend"])), 0.9)
  expect_gt(stats::median(v2[ok, "peak_trend_se"], na.rm = TRUE), stats::median(v[ok, "peak_trend_se"]))
})

test_that("non-timing indices take the timing variable's information for their cluster trends", {
  pri <- list(settings = list(timing_vars = "ndvi"),
              info = list(ndvi = array(1, c(2, 3, 2)), nirv = array(0, c(2, 3, 2))))
  expect_equal(ruska:::timing_info_var(pri, "nirv"), "ndvi")
  expect_equal(ruska:::timing_info_var(pri, "ndvi"), "ndvi")
})
