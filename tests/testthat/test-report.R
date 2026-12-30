# screening, clusters, priors and pixel models of the shared test site (created here if not run yet)
if (!file.exists(file.path(test_cube$dir, "screen.rds"))) suppressMessages(screen_cube(test_cube, max_cells = 100))
if (!file.exists(file.path(test_cube$dir, "clusters.rds"))) suppressMessages(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))
if (!file.exists(file.path(test_cube$dir, "pixelfit.rds"))) {
  suppressMessages(cluster_priors(test_cube, max_cells = 100))
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
}

test_that("the site report summarises the season-years and writes its plots", {
  od <- file.path(tempdir(), "ruska_report_test")
  r <- site_report(test_cube, dir = od, screening = TRUE, sample = 500)
  expect_s3_class(r, "ruska_report")
  expect_equal(r$years$season_year, 2021:2022)
  expect_true(all(c("scenes_in_window", "support_median", "spring_shift", "autumn_shift", "peak_anomaly",
                    "drop_share") %in% names(r$years)))
  expect_equal(r$years$kinos_year, r$years$season_year)       # northern site, no kinos: years from September
  expect_true(sum(r$clusters$share) > 0.9 && sum(r$clusters$share) <= 1.001)
  expect_true(all(file.exists(r$plots)))
  expect_true(r$screening[["pass_masks"]] > 0 && r$screening[["pass_masks"]] < 1)
  expect_output(print(r), "season-years start on day")
  expect_type(r$warnings, "character")
  expect_equal(ruska:::report_gap(c(10, 100, 200), c(1, 1, 1)) > 60, TRUE)
})
