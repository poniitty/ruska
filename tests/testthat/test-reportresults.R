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
