test_that("depression filling drains every cell to the edge", {
  set.seed(1)
  z <- outer(1:40, 1:40, function(i, j) 100 + 0.5 * i + 0.3 * j) + matrix(stats::rnorm(1600, 0, 0.3), 40)
  z[20:22, 20:22] <- z[20:22, 20:22] - 5                       # a pit
  dem <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 1200, ymin = 0, ymax = 1200, vals = as.vector(t(z)))
  f <- ruska:::fill_depressions(dem)
  zf <- matrix(terra::values(f, mat = FALSE), 40, byrow = TRUE)
  expect_true(all(zf >= z - 1e-9))
  sinks <- 0
  for (i in 2:39) for (j in 2:39) if (min(zf[(i - 1):(i + 1), (j - 1):(j + 1)][-5]) >= zf[i, j]) sinks <- sinks + 1
  expect_equal(sinks, 0)
  # unfilled: the pit holds water; filled: accumulation passes through it
  a0 <- matrix(terra::values(ruska:::d8_accumulation(dem), mat = FALSE), 40, byrow = TRUE)
  a1 <- matrix(terra::values(ruska:::d8_accumulation(f), mat = FALSE), 40, byrow = TRUE)
  expect_gt(max(a1), max(a0))
})

test_that("snow gaps are filled from terrain and the yearly anomalies of the open ground", {
  set.seed(2)
  nr <- 60; nc <- 60
  elev <- outer(1:nr, 1:nc, function(i, j) 400 + 5 * i + 2 * j)
  ev <- as.vector(t(elev))
  dem <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = nc * 30, ymin = 0, ymax = nr * 30, vals = ev)
  topo <- ruska:::topo_covariates(dem)
  ny <- 12
  ya <- stats::rnorm(ny, 0, 8)
  truth <- outer(120 + 0.1 * (ev - 600), rep(1, ny)) + matrix(ya, length(ev), ny, byrow = TRUE) +
    matrix(stats::rnorm(length(ev) * ny, 0, 2), length(ev), ny)
  S <- truth
  rr <- (seq_along(ev) - 1) %/% nc + 1; cc <- (seq_along(ev) - 1) %% nc + 1
  gap <- rr %in% 25:35 & cc %in% 10:50                         # a forest belt
  S[gap, ] <- NA
  f <- ruska:::fill_snow_gaps(S, topo, nr, nc, rep(TRUE, length(ev)))
  expect_true(all(f$imputed == gap))
  err <- f$values[gap, ] - truth[gap, ]
  expect_lt(sqrt(mean(err^2)), 4)                               # noise sd 2
  expect_lt(abs(mean(err)), 1.5)
  expect_gt(stats::cor(colMeans(f$values[gap, ]), ya), 0.95)    # yearly anomalies carried into the gap
})

test_that("predictor screening leaves out what earlier predictors describe", {
  set.seed(3)
  n <- 3000
  elev <- stats::runif(n, 300, 900)
  D <- data.frame(elevation = elev,
                  treeline_dist = log10(abs(elev - 600) + 1) + stats::rnorm(n, 0, 0.02),   # V-shaped in elevation
                  solar = stats::rnorm(n), twi = stats::rnorm(n))
  D$northness <- -D$solar + stats::rnorm(n, 0, 0.05)
  D$mix <- 0.0058 * elev + D$twi + stats::rnorm(n, 0, 0.1)                                 # jointly described
  s <- screen_predictors(D, c("elevation", "treeline_dist", "solar", "northness", "twi", "mix"))
  expect_equal(s$term[s$kept], c("elevation", "solar", "twi"))
  expect_equal(s$reason[s$term == "treeline_dist"], "described by elevation")
  expect_match(s$reason[s$term == "mix"], "together")
  expect_true(all(screen_predictors(D, names(D), enabled = FALSE)$kept))
})

test_that("ground whose snow survives every summer is no gap of kinos' maps", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_lasting_snow"); unlink(b, recursive = TRUE)
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 40, ncol = 40, years = 2019:2021, revisit = 30, seed = 3,
                                               sats = "LC08", year_effects = data.frame(year = 2019:2021, level = 0)))
  cb <- suppressMessages(build_cube("synthetic_ls", b, geometry = FALSE))
  tmpl <- terra::rast(file.path(cb$dir, "SCL.tif"), lyrs = 1)
  site <- file.path(b, "synthetic_ls")
  rr <- rep(1:40, each = 40); cc <- rep(1:40, 40)
  dir.create(file.path(site, "predictors"), showWarnings = FALSE)
  terra::writeRaster(terra::rast(tmpl, vals = 900 - 8 * rr + 20 * sin(cc / 5)), file.path(site, "predictors", "COPDEM.tif"),
                     overwrite = TRUE)
  sim_kinos(site, tr, tmpl)
  # kinos leaves a forest out; a glacier keeps its snow in every year, its margin in one
  f <- file.path(site, "kinos", "results", "maps", "sdd_annual.tif")
  s <- terra::rast(f); v <- terra::values(s)
  forest <- which(rr > 30 & cc <= 10); ice <- which(rr <= 6 & cc > 30); margin <- which(rr == 7 & cc > 30)
  v[forest, ] <- NA; v[ice, ] <- 367; v[margin, 2] <- 366
  s2 <- terra::rast(s, vals = v); names(s2) <- names(s); tmp <- tempfile(fileext = ".tif")
  terra::writeRaster(s2, tmp); file.copy(tmp, f, overwrite = TRUE)
  k <- suppressMessages(read_kinos(cb))
  expect_true(all(k$snow_imputed[forest]) && all(is.finite(k$snow$sdd[forest, ])))
  expect_false(any(k$snow_imputed[-forest]))
  expect_true(all(is.na(k$snow$sdd[ice, ])))
  expect_true(all(is.na(k$snow$sdd[margin, 2])) && all(is.finite(k$snow$sdd[margin, c(1, 3)])))
})

test_that("kinos' years are matched with the season-years by date", {
  site <- tempfile("site"); dir.create(file.path(site, "kinos"), recursive = TRUE); dir.create(file.path(site, "cube"))
  cube <- list(dir = file.path(site, "cube"))
  put <- function(start_doy, window, month) {
    saveRDS(list(axis = list(start_doy = start_doy, window = window)), file.path(cube$dir, "priors.rds"))
    saveRDS(list(detected = list(season = list(hydro_start_month = month))), file.path(site, "kinos", "kinos.rds"))
    kinos_year_shift(cube, site)
  }
  expect_equal(kinos_year_shift(cube, site), 0L)               # nothing known yet
  expect_equal(kinos_start_month(file.path(NULL, "site")), 9L)  # a cube that does not know its site folder
  expect_equal(put(26, c(126, 250), 9), 0L)                     # Kilpisjarvi: growing season from late May, year from September
  expect_equal(put(200, c(80, 290), 3), 1L)                     # southern mountains: season-year from July, spring in October
  expect_equal(put(330, c(5, 360), 1), 0L)                      # calendar years
  expect_equal(put(300, c(10, 350), 9), 1L)                     # no winter gap: season-year from late October
})
