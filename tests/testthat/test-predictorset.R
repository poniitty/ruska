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
