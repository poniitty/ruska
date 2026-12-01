# screening, clusters and priors of the shared test site (created here if test-screen has not run yet)
if (!file.exists(file.path(test_cube$dir, "screen.rds"))) suppressMessages(screen_cube(test_cube, max_cells = 100))
if (!file.exists(file.path(test_cube$dir, "clusters.rds"))) suppressMessages(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))
if (!file.exists(file.path(test_cube$dir, "pixelfit.rds"))) {
  suppressMessages(cluster_priors(test_cube, max_cells = 100))
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
}

test_that("season-years start in the unobserved winter and the window covers the summer", {
  ax <- season_axis(test_cube)
  expect_true(ax$start_doy < 120 || ax$start_doy > 300)
  wd <- ruska:::season_doy(ax$window, ax$start_doy)
  expect_true(wd[1] > 100 && wd[2] < 320)
  expect_equal(ax$years, 2021:2022)
  expect_equal(length(ax$season_year), nrow(test_cube$scenes))
})

test_that("the season-year basis is a partition of unity and the banded solver is exact", {
  X <- year_basis(seq(1, 366, by = 5), 20)
  expect_equal(rowSums(X), rep(1, nrow(X)))
  set.seed(1)
  s <- sort(runif(30, 1, 366)); X <- year_basis(s, 16)
  W <- matrix(runif(4 * 30), 4); pen <- ruska:::year_penalty(16, 1, 3); b <- matrix(rnorm(4 * 16), 4)
  x <- ruska:::chol_band_solve(ruska:::chol_band_many(ruska:::band_system(W, X, pen)), b)
  for (i in 1:4) expect_equal(x[i, ], solve(crossprod(X * W[i, ], X) + pen, b[i, ]), tolerance = 1e-10)
})

test_that("pixel models write metrics, coefficients and support", {
  m <- terra::rast(file.path(test_cube$dir, "metrics_ndvi.tif"))
  expect_true(all(c("typical_mean", "typical_peak_doy", "2021_peak", "2022_up_doy") %in% names(m)))
  f <- terra::rast(file.path(test_cube$dir, "fit_mari.tif"))
  expect_equal(names(f)[1], "b")
  sup <- terra::values(terra::rast(file.path(test_cube$dir, "support.tif")))
  expect_equal(colnames(sup), c("2021_n", "2022_n"))
  expect_true(all(sup >= 0))
  v <- terra::values(m)
  veg <- test_truth$pixels$type %in% c("heath", "meadow", "birch_forest")
  expect_true(all(v[veg, "typical_peak"] > v[veg, "typical_mean"] - 1e-6, na.rm = TRUE))
})

test_that("the drought year shows as a negative anomaly in sensitive vegetation", {
  v <- terra::values(terra::rast(file.path(test_cube$dir, "metrics_ndvi.tif")))
  sens <- test_truth$pixels$type %in% c("heath", "meadow")
  skip_if(sum(sens) < 10, "too few heath and meadow pixels")
  dy <- test_truth$years$year[test_truth$years$drought]
  oy <- setdiff(2021:2022, dy)
  a_d <- mean(v[sens, paste0(dy, "_mean")] - v[sens, "typical_mean"], na.rm = TRUE)
  a_o <- mean(v[sens, paste0(oy, "_mean")] - v[sens, "typical_mean"], na.rm = TRUE)
  expect_lt(a_d, a_o)
  expect_lt(a_d, 0)
})

test_that("pixel_fit reconstructs the curves and calibration returns a ranking", {
  pf <- pixel_fit(test_cube, cell = 60, var = "ndvi", step = 5)
  expect_true(all(c("season_year", "date", "fitted", "typical", "prior") %in% names(pf$curves)))
  expect_true(all(c("season_year", "ndvi", "weight") %in% names(pf$obs)))
  cv <- calibrate_pixel_model(test_cube, lambda = c(1, 10), mu = c(1, 10), n_rows = 4)
  expect_equal(nrow(cv), 4)
  expect_false(is.unsorted(cv$rel))
})
