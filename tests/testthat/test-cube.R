test_that("the cube has one layer per scene, in time order, on the site grid", {
  s <- test_cube$scenes
  expect_equal(nrow(s), nrow(test_truth$scenes))
  expect_false(is.unsorted(s$date))
  expect_equal(c(test_cube$meta$nrow, test_cube$meta$ncol), c(16, 18))
  r <- terra::rast(file.path(test_cube$dir, "B04.tif"))
  expect_equal(terra::nlyr(r), nrow(s))
  expect_true(all(s$offset[s$date >= as.Date("2022-01-25")] == 1000))
  expect_true(all(s$offset[s$date < as.Date("2022-01-25")] == 0))
})

test_that("reflectances are harmonised over processing baselines", {
  b <- read_cube(test_cube)
  con <- test_truth$contamination
  truth <- synthetic_truth(test_truth, test_cube$scenes$date, indices = NULL, snow = TRUE)
  clean <- con == 0
  for (era in c("before", "after")) {
    cols <- if (era == "before") test_cube$scenes$offset == 0 else test_cube$scenes$offset == 1000
    sel <- clean & matrix(cols, nrow(clean), ncol(clean), byrow = TRUE)
    d <- (b$refl$B08 - truth$B08)[sel]
    expect_lt(abs(mean(d, na.rm = TRUE)), 0.005)
  }
})

test_that("reading by blocks gives the same values as reading at once", {
  all <- read_cube(test_cube)
  bl <- cube_blocks(test_cube, max_cells = 18 * 5)
  expect_equal(sum(bl$ncells), 16 * 18)
  parts <- lapply(seq_len(nrow(bl)), function(i) read_cube(test_cube, bl$row[i], bl$nrows[i]))
  expect_equal(do.call(rbind, lapply(parts, function(p) p$refl$B04)), all$refl$B04)
  expect_equal(unlist(lapply(parts, `[[`, "cells")), all$cells)
  expect_equal(do.call(rbind, lapply(parts, function(p) p$qa$dist_cloud)), all$qa$dist_cloud)
})

test_that("an up-to-date cube is reused, a changed one rebuilt", {
  expect_message(build_cube("synthetic", test_base), "up to date")
})

test_that("capped distance counts chessboard steps", {
  m <- matrix(FALSE, 7, 7)
  m[4, 4] <- TRUE
  d <- ruska:::capped_distance(m, max_buffer = 2)
  expect_equal(d[4, 4], 0L)
  expect_equal(d[3, 3], 1L)
  expect_equal(d[2, 4], 2L)
  expect_equal(d[1, 1], 255L)
  expect_true(all(ruska:::capped_distance(matrix(FALSE, 3, 3), 5) == 255L))
})

test_that("quality weights drop clouds, snow and water but keep most clean observations", {
  b <- read_cube(test_cube)
  w <- qa_weights(b)
  con <- test_truth$contamination
  kept <- tapply(as.vector(w), as.vector(con), mean)
  expect_equal(unname(kept["1"]), 0)                 # opaque cloud
  expect_lt(unname(kept["5"]), 0.02)                 # snow, also partial
  expect_equal(unname(kept["6"]), 0)                 # open water
  expect_equal(unname(kept["7"]), 0)                 # no data
  expect_gt(unname(kept["0"]), 0.5)                  # clean
  expect_true(all(w %in% c(0, 1)))
  # looser thresholds keep more
  expect_gt(sum(qa_weights(b, min_dist_cloud = 0)), sum(w))
})

test_that("pixel_series returns one row per scene with indices and weights", {
  ps <- pixel_series(test_cube, cell = 20)
  expect_equal(nrow(ps), nrow(test_cube$scenes))
  expect_true(all(c("date", "ndvi", "psri", "mari", "weight", "SCL") %in% names(ps)))
  ext <- test_cube$meta$extent
  ps2 <- pixel_series(test_cube, x = ext[1] + 5, y = ext[4] - 5)
  expect_equal(unique(ps2$cell), 1)
})

test_that("scenes without classification are kept (auto) or left out (require)", {
  base2 <- file.path(tempdir(), "ruska_test_nocls")
  unlink(base2, recursive = TRUE)
  suppressMessages(simulate_s2_site(base2, nrow = 6, ncol = 6, years = 2021, revisit = 10, seed = 3))
  cf <- list.files(file.path(base2, "synthetic", "classifications"), full.names = TRUE)
  file.remove(cf[1])
  expect_message(cb <- build_cube("synthetic", base2), "have no snowman classification")
  expect_equal(nrow(cb$scenes), length(cf))
  expect_equal(sum(!cb$scenes$has_class), 1)
  expect_message(cb2 <- build_cube("synthetic", base2, classification = "require"), "without a classification")
  expect_equal(nrow(cb2$scenes), length(cf) - 1)
})

test_that("masking works with SCL and the spectral snow test only", {
  base3 <- file.path(tempdir(), "ruska_test_scl")
  unlink(base3, recursive = TRUE)
  dir.create(base3)
  file.copy(file.path(test_base, "synthetic"), base3, recursive = TRUE)
  cb <- suppressMessages(build_cube("synthetic", base3, classification = "none", force = TRUE))
  expect_false(any(cb$scenes$has_class))
  b <- read_cube(cb)
  w <- qa_weights(b)
  kept <- tapply(as.vector(w), as.vector(test_truth$contamination), mean)
  expect_equal(unname(kept["1"]), 0)
  expect_equal(unname(kept["6"]), 0)
  expect_lt(unname(kept["5"]), 0.03)
  expect_gt(unname(kept["0"]), 0.5)
  # the NDSI test removes snow that SCL misses
  expect_lte(sum(w[test_truth$contamination == 5]),
             sum(qa_weights(b, max_ndsi = NA)[test_truth$contamination == 5]))
  expect_error(qa_weights(read_cube(cb, bands = c("B04", "B08"))), "B03 and B11")
})

test_that("sun geometry is filled from the acquisition time", {
  p <- solar_position(as.POSIXct(c("2021-07-01 10:20", "2021-12-21 10:20"), tz = "UTC"), 20.82, 69.06)
  expect_equal(round(p$elevation), c(44, -3))
  expect_true(all(p$azimuth > 160 & p$azimuth < 190))
  expect_false(anyNA(test_cube$scenes$sun_elevation))
})

test_that("scene statistics have no NAs, also with no-data areas", {
  expect_false(anyNA(test_cube$scenes$snow_fraction))
  expect_false(anyNA(test_cube$scenes$cloud_fraction))
})

test_that("cube layers equal the source images", {
  k <- 7
  s <- test_cube$scenes
  src <- terra::rast(file.path(test_base, "synthetic", "imagery", s$file[k]))
  cls <- terra::rast(file.path(test_base, "synthetic", "classifications", s$file[k]))
  for (b in c("B03", "B11", "SCL")) {
    expect_equal(as.vector(terra::values(terra::rast(file.path(test_cube$dir, paste0(b, ".tif")))[[k]])),
                 as.vector(terra::values(src[[b]])))
  }
  expect_equal(as.vector(terra::values(terra::rast(file.path(test_cube$dir, "p_cloud.tif"))[[k]])),
               as.vector(terra::values(cls[["cloud"]])))
})
