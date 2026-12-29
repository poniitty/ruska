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

# snowman's scene table after locate_landsat() 0.3.0: offsets that differ between the sensors
snowman_table <- function(b, change = identity) {
  f <- file.path(b, "synthetic_ls", "imagery", "lss_final.csv")
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  set.seed(4)
  sat <- substr(x$file, 1, 4)
  off <- c(LT05 = -0.10, LE07 = 0.20, LC08 = 0.03, LC09 = 0.03)[sat]
  x$geo_status <- "in place"; x$geo_dx <- x$geo_dy <- 0L
  x$geo_x <- round(off + stats::rnorm(nrow(x), 0, 0.02), 3); x$geo_y <- round(stats::rnorm(nrow(x), 0, 0.02), 3)
  x$geo_z <- 25; x$geo_terrain <- NA; x$geo_parts <- NA; x$geo_version <- 2
  x <- change(x)
  utils::write.csv(x, f, row.names = FALSE)
  x
}

test_that("snowman's check replaces ruska's own, and the offsets of the sensors come from it", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_geoloc3")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 10, ncol = 10, years = 2009:2016, revisit = 8, seed = 3, sats = "auto"))
  x <- snowman_table(b, function(x) {
    x$geo_status[2:4] <- c("relocated", "unverified", "not checked")
    x$geo_dx[2] <- 40L; x$geo_x[3:4] <- x$geo_y[3:4] <- x$geo_z[3:4] <- NA
    poor <- seq(6, nrow(x), by = 5)                            # a poor match: its offset does not count
    x$geo_x[poor] <- 2; x$geo_z[poor] <- 6
    x
  })
  expect_message(cb <- build_cube("synthetic_ls", b), "checked by snowman \\(1 were displaced and are in place now, 1 not verified\\)")
  s <- cb$scenes
  expect_true(all(s$geom_ok)); expect_true(all(s$shift_x == 0))
  expect_equal(s$geo_x[match(x$file, s$file)], x$geo_x); expect_true(all(s$geo_version == 2))
  g <- utils::read.csv(file.path(cb$dir, "geometry.csv"))
  expect_true(all(g$source == "snowman")); expect_true(all(is.na(g$n)))
  v <- geometry_vectors(cb)
  expect_setequal(v$sensor, unique(sensor_class(s)))
  at <- function(cl) v$dx[v$sensor == cl]
  expect_equal(at("OLI"), 0)
  expect_equal(at("ETM"), 0.17, tolerance = 0.1); expect_equal(at("TM"), -0.13, tolerance = 0.1)
  expect_equal(sensor_positions(v, c(30, 30))$east_m, round(30 * v$dx, 2))
  # nothing has changed: up to date, and scenes.csv keeps its time
  f <- file.path(cb$dir, "scenes.csv"); t0 <- file.mtime(f)
  expect_message(build_cube("synthetic_ls", b), "up to date"); expect_equal(file.mtime(f), t0)
  # under snow the pattern follows the shading of the terrain, which moves with the sun: snowy scenes do not count
  snowy <- s$file[s$snow_fraction > 0.5]
  snowman_table(b, function(x) { x$geo_x[x$file %in% snowy] <- 0.7; x })
  suppressMessages(build_cube("synthetic_ls", b))
  expect_equal(geometry_vectors(cb)$dx, v$dx, tolerance = 0.1)
  expect_gt(max(abs(geometry_vectors(cb, max_snow = 1)$dx - v$dx)), 0.2)
  # Tier 2 can still be left out, a new scene is reported
  expect_false(any(suppressMessages(geometry_check(cb, tier2 = "drop"))$ok[g$tier == "T2"]))
  x <- snowman_table(b, function(x) { x$geo_version[1] <- NA; x$geo_status[1] <- NA; x })
  expect_warning(suppressMessages(build_cube("synthetic_ls", b)), "1 scene\\(s\\) have been added")
})

test_that("a cube of ruska's own check is brought up to date once snowman has checked the site", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_geoloc4")
  unlink(b, recursive = TRUE)
  suppressMessages(simulate_landsat_site(b, nrow = 10, ncol = 10, years = 2013:2014, revisit = 8, seed = 3, sats = "auto"))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry_args = list(min_px = 1e6)))
  expect_null(cb$scenes$geo_version)
  # an old cube without snowman's check: its scene table is not touched
  f <- file.path(cb$dir, "scenes.csv"); t0 <- file.mtime(f)
  suppressMessages(build_cube("synthetic_ls", b, geometry_args = list(min_px = 1e6))); expect_equal(file.mtime(f), t0)
  # one scene had failed: it is used now, without rebuilding the cube
  s <- cb$scenes; s$geom_ok[3] <- FALSE; utils::write.csv(s, f, row.names = FALSE)
  snowman_table(b)
  built <- file.mtime(file.path(cb$dir, "B04.tif"))
  expect_message(cb <- build_cube("synthetic_ls", b), "up to date")
  expect_true(all(cb$scenes$geom_ok)); expect_equal(file.mtime(file.path(cb$dir, "B04.tif")), built)
  # a scene had been moved in the cube files: the cube is made again from snowman's images
  s <- cb$scenes; s$shift_x[4] <- 1; utils::write.csv(s, f, row.names = FALSE)
  expect_error(geometry_check(cb), "build_cube")
  Sys.sleep(1.1)
  expect_message(cb <- build_cube("synthetic_ls", b), "whole-pixel shifts of ruska's own")
  expect_true(all(cb$scenes$shift_x == 0)); expect_gt(file.mtime(file.path(cb$dir, "B04.tif")), built)
  # the images' own check on request
  expect_message(geometry_check(cb, source = "images", min_px = 1e6), "0 tested")
})
