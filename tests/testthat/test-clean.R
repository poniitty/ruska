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

test_that("results / summary layout: old runs readable, organise_outputs(), yearly, archive, collect_summaries()", {
  b <- file.path(tempdir(), "ruska_test_layout")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 8, ncol = 8, years = 2021, revisit = 8, seed = 2,
                                         sats = c("LC08", "LE07")))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry = FALSE))
  dd <- ruska_dirs(cb)
  expect_equal(dirname(dd$results), dirname(cb$dir))
  expect_equal(basename(dd$summary), "summary")
  expect_equal(basename(ruska_dirs(file.path(b, "x", "cube_g3"))$summary), "summary_g3")
  # outputs of an earlier version, all in the cube folder
  tmpl <- terra::rast(file.path(cb$dir, "SCL.tif"), lyrs = 1)
  rc <- terra::rast(tmpl, nlyrs = 4)
  names(rc) <- c("2020_rel", "2021_rel", "change_total", "n_total")
  terra::values(rc) <- 1
  terra::writeRaster(rc, file.path(cb$dir, "relchange_ndvi.tif"))
  terra::writeRaster(tmpl * 1, file.path(cb$dir, "trend_ndvi.tif"))
  terra::writeRaster(tmpl * 1, file.path(cb$dir, "trend_ndvi_y99.tif"))
  writeLines("x", file.path(cb$dir, "trends_y99.rds"))
  dir.create(file.path(cb$dir, "diagnostics"))
  writeLines("a,b\n1,2", file.path(cb$dir, "diagnostics", "trend_eras_ndvi.csv"))
  expect_equal(ruska_file(cb, "trend_ndvi.tif"), file.path(cb$dir, "trend_ndvi.tif"))   # still readable
  mv <- suppressMessages(organise_outputs(cb))
  expect_equal(nrow(mv), 5)
  expect_true(file.exists(file.path(cb$dir, "trend_ndvi.tif")))                       # dry run
  expect_error(suppressMessages(clean_ruska(cb, "workspace")), "organise_outputs")
  suppressMessages(organise_outputs(cb, dry_run = FALSE))
  expect_true(file.exists(file.path(dd$results, "trend_ndvi.tif")))
  expect_true(file.exists(file.path(dd$sensitivity, "trend_ndvi_y99.tif")))
  expect_equal(names(terra::rast(file.path(dd$results, "relchange_ndvi.tif"))), c("change_total", "n_total"))
  expect_equal(names(terra::rast(file.path(dd$results, "relchange_ndvi_years.tif"))), c("2020_rel", "2021_rel"))
  expect_true(file.exists(file.path(dd$diagnostics, "trend_eras_ndvi.csv")))
  expect_false(dir.exists(file.path(cb$dir, "diagnostics")))
  expect_equal(ruska_file(cb, "trend_ndvi.tif"), file.path(dd$results, "trend_ndvi.tif"))
  # a new write removes a copy that an earlier version left in the cube folder
  writeLines("x", file.path(cb$dir, "support.tif"))
  expect_equal(ruska:::out_path(cb, "support.tif"), file.path(dd$results, "support.tif"))
  expect_false(file.exists(file.path(cb$dir, "support.tif")))
  y <- suppressMessages(clean_ruska(cb, "yearly"))
  expect_equal(basename(y$path), "relchange_ndvi_years.tif")
  expect_error(suppressMessages(clean_ruska(cb, "archive")), "site_report")
  # summary tables, bound over sites
  ruska:::write_summary_csv(cb, data.frame(var = "ndvi", metric = "mean", trend = 0.01), "landscape_trends.csv")
  ruska:::write_summary_csv(cb, data.frame(platform = "landsat"), "site.csv")
  s <- collect_summaries(c(dd$summary, file.path(b, "synthetic_ls", "ruska")))
  expect_equal(nrow(s$landscape_trends), 2)
  expect_equal(s$landscape_trends$site[1], "synthetic_ls")
  expect_true("diagnostics/trend_eras_ndvi" %in% names(s))
  expect_equal(s[["diagnostics/trend_eras_ndvi"]]$site[1], "synthetic_ls")
  a <- suppressMessages(clean_ruska(cb, "archive"))
  expect_setequal(a$part, c("workspace", "sensitivity"))
  expect_equal(sum(a$part == "workspace"), 1)                                      # counted once
  suppressMessages(clean_ruska(cb, "archive", dry_run = FALSE))
  expect_false(dir.exists(cb$dir))
  expect_false(dir.exists(dd$sensitivity))
  expect_true(file.exists(file.path(dd$results, "relchange_ndvi.tif")))
  expect_true(file.exists(file.path(dd$provenance, "scenes.csv")))
})
