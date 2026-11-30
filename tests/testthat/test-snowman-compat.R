test_that("reflectances agree with snowman::read_sentinel2()", {
  skip_if_not_installed("snowman")
  img_dir <- file.path(test_base, "synthetic", "imagery")
  s <- test_cube$scenes
  for (k in c(1, nrow(s))) {   # one scene before and one after the 2022 offset
    r <- snowman::read_sentinel2(s$file[k], img_dir, baseline = s$baseline[k])
    ref <- terra::values(r[["B08"]], mat = FALSE) / 10000
    b <- read_cube(test_cube, qa = FALSE)
    expect_equal(b$refl$B08[, k], ref)
  }
})
