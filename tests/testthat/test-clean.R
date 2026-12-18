test_that("clean_ruska() lists by part, guards the only copy, and removes only what is named", {
  b <- file.path(tempdir(), "ruska_test_clean")
  suppressMessages(simulate_landsat_site(b, nrow = 8, ncol = 8, years = 2021, revisit = 8, seed = 2,
                                         sats = c("LC08", "LE07")))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry = FALSE))
  d <- cb$dir
  # stand-ins for later steps' files
  for (f in c("codes.tif", "pixelfit.rds", "fit_ndvi.tif", "trends.rds", "trend_ndvi.tif",
              "trends_y99.rds", "trend_ndvi_y99.tif", "metrics_ndvi.tif", "screen.tif"))
    writeLines("x", file.path(d, f))
  x <- suppressMessages(clean_ruska(cb, c("intermediate", "models", "sensitivity")))
  expect_setequal(basename(x$path), c("codes.tif", "pixelfit.rds", "fit_ndvi.tif", "trends_y99.rds",
                                      "trend_ndvi_y99.tif"))
  expect_true(all(file.exists(x$path)))                       # dry run removes nothing
  expect_error(clean_ruska(cb, "nonsense"), "Unknown")
  expect_error(clean_ruska(cb, c("cube", "imagery")), "only copy")
  cu <- suppressMessages(clean_ruska(cb, "cube"))
  expect_true(all(c("B04.tif", "SCL.tif", "screen.tif") %in% basename(cu$path)))
  expect_true(all(cu$mb >= 0))
  suppressMessages(clean_ruska(cb, c("intermediate", "models", "sensitivity"), dry_run = FALSE))
  expect_false(any(file.exists(x$path)))
  for (f in c("trends.rds", "trend_ndvi.tif", "metrics_ndvi.tif", "scenes.csv", "cube.rds", "B04.tif"))
    expect_true(file.exists(file.path(d, f)))
  im <- suppressMessages(clean_ruska(cb, "imagery"))
  expect_gt(nrow(im), 0)
  expect_true(all(grepl("/imagery/", im$path)))
})
