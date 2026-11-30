if (!file.exists(file.path(test_cube$dir, "screen.rds"))) {
  suppressMessages(screen_cube(test_cube, max_cells = 100))
}

test_that("screening keeps clean observations and rejects missed contamination", {
  codes <- read_screen(test_cube)
  expect_equal(dim(codes), c(16 * 18, nrow(test_cube$scenes)))
  expect_true(all(codes %in% c(0L, 1L, 2L, 11L, 12L, 13L, 14L, 15L)))
  con <- test_truth$contamination
  kept <- tapply(as.vector(codes %in% c(1L, 2L)), as.vector(con), mean)
  expect_gt(unname(kept["0"]), 0.85)               # clean
  expect_equal(unname(kept["1"]), 0)               # opaque cloud
  for (code in c("2", "3", "4", "8")) {            # thin cloud, shadow, haze, over-correction
    if (!is.na(kept[code])) expect_lt(unname(kept[code]), 0.1)
  }
  # more clean observations than the quality layers alone
  cls <- qa_classes(read_cube(test_cube))
  expect_gt(mean((codes %in% c(1L, 2L))[con == 0]), mean((cls == 1L)[con == 0]))
})

test_that("false SCL shadows over vegetation are recovered", {
  b <- read_cube(test_cube)
  codes <- read_screen(test_cube)
  fs <- test_truth$contamination == 0 & b$qa$SCL == 3
  skip_if(sum(fs) < 20, "too few false shadows in the small test site")
  expect_gt(mean(codes[fs] %in% c(1L, 2L)), 0.8)
})

test_that("screening outputs, scene flags and pixel series are consistent", {
  expect_message(screen_cube(test_cube), "exists")
  bas <- terra::rast(file.path(test_cube$dir, "baseline.tif"))
  expect_true(all(c("ndvi_c01", "ndvi_scale", "mari_scale", "n_clear", "n_kept") %in% names(bas)))
  sc <- read.csv(file.path(test_cube$dir, "screen_scenes.csv"))
  expect_equal(nrow(sc), nrow(test_cube$scenes))
  codes <- read_screen(test_cube)
  if (any(sc$scene_flag)) expect_false(any(codes[, sc$scene_flag] %in% c(1L, 2L)))
  ps <- pixel_series(test_cube, cell = 50)
  expect_true(all(c("screen", "qa_class", "ndvi_base", "B02_base") %in% names(ps)))
  expect_true(all(c("gap_start", "gap_end") %in% names(bas)))
  expect_true(all(is.na(ps$ndvi_base[ps$doy < 60])))      # no baseline in the snow season
  expect_equal(ps$weight, as.numeric(ps$screen %in% c(1L, 2L)))
})

test_that("clusters are assigned to pixels with enough observations", {
  cl <- cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000)
  v <- terra::values(cl)[, 1]
  expect_true(all(v[!is.na(v)] %in% 1:3))
  expect_gt(mean(!is.na(v)), 0.5)
  expect_true(all(is.na(v[test_truth$pixels$type == "lake"])))
})

test_that("atmospheric over-correction is rejected even when it repeats on consecutive dates", {
  b <- read_cube(test_cube)
  codes <- read_screen(test_cube)
  floor <- b$refl$B02 < 0.005 & qa_classes(b) > 0
  skip_if(sum(floor) < 5, "no over-corrected observations in the small test site")
  expect_true(all(codes[floor] %in% c(14L, 15L)))
})

test_that("baselines in pixel series are blank away from kept observations", {
  ps <- pixel_series(test_cube, cell = 50)
  kd <- ps$doy[ps$weight > 0]
  far <- vapply(ps$doy, function(d) min(pmin(abs(kd - d), 365 - abs(kd - d))) > 15, logical(1))
  expect_true(all(is.na(ps$ndvi_base[far])))
  expect_false(anyNA(ps$ndvi_base[ps$weight > 0]))
})
