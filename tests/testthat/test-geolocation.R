test_that("the cube carries snowman's geolocation status, rebuilds after relocations and uses the status", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_geoloc")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 10, ncol = 10, years = 2010:2012, revisit = 8, seed = 2,
                                         sats = "auto"))
  img <- file.path(b, "synthetic_ls", "imagery")
  lss <- utils::read.csv(file.path(img, "lss_final.csv"), stringsAsFactors = FALSE)
  # two scenes made Tier 2 (file names carry the tier)
  t2 <- 1:4
  new <- sub("_T1_", "_T2_", lss$file[t2])
  file.rename(file.path(img, lss$file[t2]), file.path(img, new))
  lss$file[t2] <- new
  lss$geo_status <- NA_character_
  lss$geo_status[1:4] <- c("in place", "unverified", "relocated", "no match")
  lss$geo_status[5] <- "no match, Tier 1 kept"
  lss$geo_dx <- 0L; lss$geo_dy <- 0L; lss$geo_dx[3] <- 12L
  utils::write.csv(lss, file.path(img, "lss_final.csv"), row.names = FALSE)
  # every scene untested here (min_px larger than the image), so the rules for untested scenes decide
  ga <- list(min_px = 1e6)
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry_args = ga))
  s <- cb$scenes
  expect_true(all(c("geo_status", "geo_dx", "img_mtime") %in% names(s)))
  m <- match(lss$file[1:5], s$file)
  expect_equal(s$geo_status[m], lss$geo_status[1:5])
  expect_equal(s$geom_ok[m], c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_true(all(s$geom_ok[-m]))
  # unchanged: up to date
  expect_message(build_cube("synthetic_ls", b, geometry_args = ga), "up to date")
  # a status change without new files: scene table refreshed, check repeated
  lss$geo_status[2] <- "in place"
  utils::write.csv(lss, file.path(img, "lss_final.csv"), row.names = FALSE)
  expect_message(cb <- build_cube("synthetic_ls", b, geometry_args = ga), "geolocation status")
  expect_true(cb$scenes$geom_ok[match(lss$file[2], cb$scenes$file)])
  # a relocated scene downloaded again under the same name: the cube is rebuilt
  Sys.setFileTime(file.path(img, lss$file[3]), Sys.time() + 120)
  expect_message(build_cube("synthetic_ls", b, geometry_args = ga), "changed since the cube was built")
})
