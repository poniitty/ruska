test_that("report_results() plans the report from the files that exist", {
  d <- file.path(tempdir(), "rr_site")
  unlink(d, recursive = TRUE)
  dir.create(file.path(d, "ruska", "summary"), recursive = TRUE)
  dir.create(file.path(d, "kinos", "summary"), recursive = TRUE)
  utils::write.csv(data.frame(section = "site", metric = c("n_scenes", "area", "analysed_area", "skill_oof"),
                              value = c(100, 10, 9, 0.5), unit = "", series = "", first = NA, last = NA,
                              description = ""), file.path(d, "kinos", "summary", "key_numbers.csv"), row.names = FALSE)
  # only kinos: ruska sections are left out and listed, nothing stops
  out <- file.path(tempdir(), "rr_out")
  res <- report_results(d, out_dir = out, quiet = TRUE)
  txt <- readLines(res)
  expect_true(file.exists(res))
  expect_true(any(grepl("Daily snow model skill", txt)))
  expect_true(any(grepl("Not available", txt)))
  fl <- attr(res, "flags")
  expect_true(all(fl$area == "Snow (kinos)"))
  # the snow drivers of kinos: tables of snow_drivers(), and of change_controls() where only an older kinos has run
  dir.create(file.path(d, "kinos", "results", "drivers"), recursive = TRUE)
  utils::write.csv(data.frame(first = 1984, last = 2026, n_pixels = 100, r2 = 0.7, temperature_share = 0.6, precipitation_share = 0.4,
                              winter_share = 0.3, contrib_acc_snowfall = 1, contrib_acc_temperature = -1,
                              contrib_melt_warmth = -2, contrib_melt_radiation = 0),
                   file.path(d, "kinos", "results", "climate_controls_summary.csv"), row.names = FALSE)
  utils::write.csv(data.frame(response = "sdd_trend", predictor = "old_relation", coef_per_sd = 1, p = 0.01, partial_r2 = 0.2, r2 = 0.4),
                   file.path(d, "kinos", "results", "change_relations.csv"), row.names = FALSE)
  expect_true(any(grepl("old_relation", readLines(report_results(d, out_dir = out, quiet = TRUE)))))
  utils::write.csv(data.frame(response = c("sdd", "scd"), period_start = 1984, period_end = 2026, cv_r2 = c(0.35, NA)),
                   file.path(d, "kinos", "results", "drivers", "snow_drivers_trend_fit.csv"), row.names = FALSE)
  utils::write.csv(data.frame(response = rep(c("sdd", "scd"), c(4, 1)), term = c("elevation", "tpi_small", "radiation", "weakest", "typical"),
                              unique_dev = c(0.1, 0.05, 0.2, 0.001, 0.3), shape = "rising", effect_range = 1:5),
                   file.path(d, "kinos", "results", "drivers", "snow_drivers_trend_importance.csv"), row.names = FALSE)
  txt <- readLines(report_results(d, out_dir = out, quiet = TRUE))
  expect_true(any(grepl("strongest factors of the pixel trends, 1984-2026 .*melt-out 0.35, snow cover", txt)))
  tab <- grep("^\\| (Melt-out|Snow cover) ", txt, value = TRUE)
  expect_match(tab[1], "radiation"); expect_match(tab[4], "typical"); expect_length(tab, 4)
  expect_false(any(grepl("old_relation|weakest", txt)))
  # a ruska site table adds the greenness flags
  utils::write.csv(data.frame(scenes = 10, sensors = "LC08:10", pass_masks = 0.3, kept_of_passed = 0.6,
                              whole_scene_flag_share = 0.05, masked_share = 0, static_share = 0, weak_share = 0,
                              priors_converged = TRUE, priors_passes = 5, first_date = "2020-01-01", last_date = "2021-01-01"),
                   file.path(d, "ruska", "summary", "site.csv"), row.names = FALSE)
  res2 <- report_results(d, out_dir = out, quiet = TRUE)
  expect_true(any(attr(res2, "flags")$area == "Greenness (ruska)"))
  # the flags as a table, which collect_summaries() binds over sites
  res3 <- report_results(d, figures = FALSE, html = FALSE, quiet = TRUE)
  cs <- collect_summaries(file.path(d, "ruska", "summary"), "quality_flags")
  expect_equal(nrow(cs$quality_flags), nrow(attr(res3, "flags")))
  expect_true(all(cs$quality_flags$site == "rr_site"))
  expect_error(report_results(file.path(tempdir(), "nothing_here")), "Neither")
})

test_that("report_results() writes a self-contained html file", {
  d <- file.path(tempdir(), "rr_site2")
  unlink(d, recursive = TRUE)
  dir.create(file.path(d, "kinos", "summary"), recursive = TRUE)
  utils::write.csv(data.frame(section = "site", metric = c("n_scenes", "skill_oof"), value = c(10, 0.5), unit = "",
                              series = "", first = NA, last = NA, description = ""),
                   file.path(d, "kinos", "summary", "key_numbers.csv"), row.names = FALSE)
  res <- report_results(d, out_dir = file.path(tempdir(), "rr_out2"), quiet = TRUE)
  h <- attr(res, "html")
  expect_true(file.exists(h))
  x <- paste(readLines(h), collapse = "\n")
  expect_match(x, "<table>")
  expect_false(grepl("src='figures/", x, fixed = TRUE))
  f <- tempfile(fileext = ".png"); grDevices::png(f, 200, 200); graphics::plot(1); grDevices::dev.off()
  ref <- gsub("\n", "", system2("base64", f, stdout = TRUE))
  if (nzchar(Sys.which("base64"))) expect_identical(ruska:::rr_b64(f), paste(ref, collapse = ""))
})

test_that("report_results() works where kinos leaves out melt-out and onset", {
  d <- file.path(tempdir(), "rr_site3"); unlink(d, recursive = TRUE)
  k <- file.path(d, "kinos")
  for (x in c("summary", "results/diagnostics", "results/maps", "results/drivers")) dir.create(file.path(k, x), recursive = TRUE)
  csv <- function(x, ...) utils::write.csv(x, file.path(k, ...), row.names = FALSE)
  csv(data.frame(section = "site", metric = c("n_scenes", "skill_oof"), value = c(500, 0.3), unit = "", series = "", first = NA,
                 last = NA, description = ""), "summary", "key_numbers.csv")
  csv(data.frame(series = "recon", metric = c("snow_days", "melt50"), first = 1984, last = 2026, mean = c(149, NA),
                 trend_per_decade = c(-6.8, NA), se = c(2.7, NA), sen_per_decade = c(-7, NA), mk_z = c(-2.3, NA), unit = "days"),
      "results", "landscape_trends.csv")
  csv(data.frame(series = "recon", hyear = 1984:2026, snow_days = 150 + sin(1:43), melt50 = NA), "results", "landscape_annual.csv")
  csv(data.frame(metric = c("sdd", "scd"), model_ok = c(FALSE, TRUE), season_ok = c(FALSE, TRUE),
                 reason = c("snow comes and goes", "model reliable")), "results", "diagnostics", "reliability.csv")
  csv(data.frame(r_anomaly = 0.4, mae_sdd = 74), "results", "diagnostics", "skill_melt_timing.csv")
  csv(data.frame(metric = c("sdd", "scd"), method = "per_year", rmse_trend = c(9, 0.5), sd_trend_observed = 1), "results", "maps", "validation.csv")
  csv(data.frame(mean_free_days = 216, trend_free_days = -2, trend_gdd_free = 22, gdd_free_snow = 5, gdd_free_climate = 17),
      "results", "exposure_summary_recon.csv")
  res <- report_results(d, out_dir = file.path(tempdir(), "rr_out3"), quiet = TRUE)
  txt <- readLines(res)
  expect_true(any(grepl("Snow:.*149 days a year on average, 6.8 days per decade less", txt)))
  expect_false(any(grepl("half of the snow is gone", txt)))
  expect_true(any(grepl("melt-out is left out \\(snow comes and goes\\)", txt)))
  expect_false(any(grepl("^\\| Melt-out of half", txt)))
  expect_true(any(grepl("2 days per decade shorter", txt)))
  expect_true(file.exists(file.path(tempdir(), "rr_out3", "figures", "snow_landscape.png")))
  fl <- attr(res, "flags"); st <- stats::setNames(fl$status, fl$check)
  expect_equal(unname(st[c("Snow measures reported", "Melt-out timing", "Annual maps vs the pixel trends")]), c("info", "info", "ok"))
  expect_false(any(grepl("could not be built|error:", txt)))
})
