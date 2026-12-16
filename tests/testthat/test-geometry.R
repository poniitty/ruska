test_that("geometry_check() fails a misplaced scene and passes well-placed ones", {
  base <- file.path(tempdir(), "geom_site")
  unlink(base, recursive = TRUE)
  suppressMessages(simulate_landsat_site(base, nrow = 40, ncol = 40, years = 2021:2022, revisit = 2, seed = 11,
                                         sats = c("LE07", "LC08")))
  img <- file.path(base, "synthetic_ls", "imagery")
  cube0 <- suppressMessages(build_cube("synthetic_ls", base, geometry = FALSE))
  g0 <- suppressMessages(geometry_check(cube0))
  expect_true(all(g0$ok))
  # the clearest Landsat 7 scene in summer is moved
  cand <- which(cube0$scenes$sensor == "ETM" & !is.na(g0$peak))
  k <- cand[which.max(g0$n[cand])]
  f <- file.path(img, cube0$scenes$file[k])
  r <- terra::rast(f)
  v <- terra::as.array(r)
  v2 <- v[c(13:40, 1:12), c(9:40, 1:8), , drop = FALSE]      # scene moved by 12 rows and 8 columns
  r2 <- terra::rast(v2, extent = terra::ext(r), crs = terra::crs(r))
  names(r2) <- names(r)
  tmp <- paste0(f, ".tmp.tif")
  terra::writeRaster(r2, tmp, datatype = "INT2U", NAflag = 0, overwrite = TRUE)
  file.rename(tmp, f)
  cube <- suppressMessages(build_cube("synthetic_ls", base, force = TRUE))
  g <- utils::read.csv(file.path(cube$dir, "geometry.csv"))
  expect_true("geom_ok" %in% names(cube$scenes))
  expect_false(g$ok[k])
  tested <- !is.na(g$peak)
  expect_gt(sum(tested), 20)
  expect_equal(sum(!g$ok[tested]), 1)
  # the failed scene's pixels are rejected
  b <- read_cube(cube, row = 1, nrows = 2, bands = c("B03", "B04", "B08", "B11"))
  expect_true(all(qa_classes(b)[, k] == 0L))
  expect_true(any(qa_classes(b, geometry = FALSE)[, k] > 0L))
})
