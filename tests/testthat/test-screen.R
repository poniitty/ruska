if (!file.exists(file.path(test_cube$dir, "screen.rds"))) {
  suppressMessages(screen_cube(test_cube, max_cells = 100))
}

test_that("screening keeps clean observations and rejects missed contamination", {
  codes <- read_screen(test_cube)
  expect_equal(dim(codes), c(16 * 18, nrow(test_cube$scenes)))
  expect_true(all(codes %in% c(0L, 1L, 2L, 11L, 12L, 13L, 14L, 15L, 16L, 20L)))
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
  whole <- (sc$flag_share > 0.8 | sc$mean_tblue > 1) & sc$n_eval >= 50
  whole[is.na(whole)] <- FALSE
  if (any(whole)) expect_false(any(codes[, whole] %in% c(1L, 2L)))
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

test_that("shape clusters group pixels by their seasonal course rather than by greenness", {
  cl_s <- terra::values(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000, features = "shape"))[, 1]
  expect_equal(readRDS(file.path(test_cube$dir, "clusters.rds"))$features, "shape")
  expect_true(all(cl_s[!is.na(cl_s)] %in% 1:3))
  expect_true(all(is.na(cl_s[test_truth$pixels$type == "lake"])))
  # restore the default clusters for the other tests
  cl <- terra::values(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))[, 1]
  expect_equal(is.na(cl), is.na(cl_s))
})

test_that("atmospheric over-correction is rejected even when it repeats on consecutive dates", {
  b <- read_cube(test_cube)
  codes <- read_screen(test_cube)
  floor <- b$refl$B02 < 0.005 & qa_classes(b) > 0
  skip_if(sum(floor) < 5, "no over-corrected observations in the small test site")
  expect_true(all(codes[floor] %in% c(14L, 15L, 20L)))
})

test_that("baselines in pixel series are blank away from kept observations", {
  ps <- pixel_series(test_cube, cell = 50)
  kd <- ps$doy[ps$weight > 0]
  far <- vapply(ps$doy, function(d) min(pmin(abs(kd - d), 365 - abs(kd - d))) > 15, logical(1))
  expect_true(all(is.na(ps$ndvi_base[far])))
  expect_false(anyNA(ps$ndvi_base[ps$weight > 0]))
})

test_that("local flags remove observations only in contaminated neighbourhoods", {
  loc <- read_screen(test_cube, scene_share = NA, scene_blue = NA)
  raw <- read_screen(test_cube, local = FALSE, scene_share = NA, scene_blue = NA)
  expect_true(all(loc[raw %in% c(1L, 2L) & !(loc %in% c(1L, 2L))] == 14L))
  expect_true(all(raw[loc %in% c(1L, 2L)] %in% c(1L, 2L)))
  expect_gt(mean((loc %in% c(1L, 2L))[test_truth$contamination == 0]), 0.85)
  # blocks give the same result as the whole cube (rows around a block are read too)
  b <- rbind(read_screen(test_cube, row = 1, nrows = 7), read_screen(test_cube, row = 8, nrows = 9))
  expect_identical(b, read_screen(test_cube))
})

test_that("moving-window sums are correct, also for single rows and columns", {
  brute <- function(a, r) {
    d <- dim(a); o <- array(0, d)
    for (k in seq_len(d[3])) for (i in seq_len(d[1])) for (j in seq_len(d[2]))
      o[i, j, k] <- sum(a[max(1, i - r):min(d[1], i + r), max(1, j - r):min(d[2], j + r), k])
    o
  }
  set.seed(5)
  for (d in list(c(7, 5, 2), c(4, 1, 3), c(1, 6, 2))) {
    a <- array(rbinom(prod(d), 1, 0.5), d)
    expect_equal(ruska:::box_sum3(a, 2), brute(a, 2))
  }
})

test_that("the local blue flag uses the stored transient blue residuals", {
  expect_true(file.exists(file.path(test_cube$dir, "tblue.tif")))
  t <- c(-7, -1.23, 0, 0.5, 6.4, NA)
  expect_equal(ruska:::decode_tblue(as.integer(ruska:::encode_tblue(t))), c(-6.35, -1.25, 0, 0.5, 6.35, NA))
  with_blue <- read_screen(test_cube, scene_blue = NA)
  without <- read_screen(test_cube, local_blue = NA, scene_blue = NA)
  expect_true(all(without[with_blue %in% c(1L, 2L)] %in% c(1L, 2L)))   # only removes, never adds
  expect_gt(mean((with_blue %in% c(1L, 2L))[test_truth$contamination == 0]), 0.85)
})

test_that("detailed area-flag codes and the screening summary add up", {
  plain <- read_screen(test_cube)
  det <- read_screen(test_cube, detail = TRUE)
  expect_true(all(det[plain == 14L] %in% c(17L, 18L, 19L)))
  expect_identical(det[plain != 14L], plain[plain != 14L])
  ss <- screen_summary(test_cube, max_cells = 100)
  expect_equal(sum(ss$overall), length(plain))
  expect_equal(unname(ss$overall["kept"]), sum(plain %in% c(1L, 2L)))
  expect_equal(unname(sum(ss$overall[c("local_share", "local_blue", "whole_scene")])), sum(plain == 14L))
  expect_equal(dim(ss$by_month), c(12L, length(ss$overall)))
})

test_that("shadows are coded dark, not over-corrected", {
  codes <- read_screen(test_cube, local = FALSE, scene_share = NA, scene_blue = NA)
  sh <- codes[test_truth$contamination == 3 & codes > 2L]
  skip_if(length(sh) < 10, "too few screened shadow observations in the small test site")
  expect_gt(mean(sh == 12L), 0.8)
})

test_that("water_mask() lets snowman's classification decide which observations are water", {
  skip_on_cran()
  d <- file.path(tempdir(), "ruska_water_check")
  unlink(d, recursive = TRUE)
  dir.create(d)
  file.copy(file.path(test_base, "synthetic", "ruska"), d, recursive = TRUE)
  cb <- open_cube(file.path(d, "ruska", "cube"))
  cb$meta$base_dir <- test_base
  w0 <- terra::values(suppressMessages(water_mask(cb)))
  # a dark land patch that the Sen2Cor / QA water class calls water in every clear observation, while
  # snowman's water probability stays low (the Landsat QA water bit on lava at Kilimanjaro)
  land <- which(w0[, "water_share"] < 0.05)[1:6]
  scl <- terra::rast(file.path(cb$dir, "SCL.tif"))
  v <- terra::values(scl)
  sub <- v[land, ]
  sub[sub %in% c(4, 5)] <- 6
  v[land, ] <- sub
  f2 <- file.path(cb$dir, "SCL2.tif")
  terra::writeRaster(terra::setValues(scl, v), f2, datatype = "INT1U", overwrite = TRUE)
  rm(scl)
  file.rename(f2, file.path(cb$dir, "SCL.tif"))
  w1 <- terra::values(suppressMessages(water_mask(cb)))
  expect_true(all(w1[land, "water_share"] < 0.05))
  expect_equal(w1[, "water_mask"], w0[, "water_mask"])
  w2 <- terra::values(suppressMessages(water_mask(cb, water_check = FALSE)))
  expect_true(all(w2[land, "water_mask"] == 1))
})
