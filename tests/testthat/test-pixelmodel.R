# screening, clusters and priors of the shared test site (created here if test-screen has not run yet)
if (!file.exists(file.path(test_cube$dir, "screen.rds"))) suppressMessages(screen_cube(test_cube, max_cells = 100))
if (!file.exists(file.path(test_cube$dir, "clusters.rds"))) suppressMessages(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))
if (!file.exists(file.path(test_cube$dir, "pixelfit.rds"))) {
  suppressMessages(cluster_priors(test_cube, max_cells = 100))
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
}

test_that("season-years start in the unobserved winter and the window covers the summer", {
  ax <- season_axis(test_cube)
  expect_true(ax$start_doy < 120 || ax$start_doy > 300)
  wd <- ruska:::season_doy(ax$window, ax$start_doy)
  expect_true(wd[1] > 100 && wd[2] < 320)
  expect_equal(ax$years, 2021:2022)
  expect_equal(length(ax$season_year), nrow(test_cube$scenes))
})

test_that("without a winter gap season-years start at the landscape's lowest greenness", {
  ax <- season_axis(test_cube)
  expect_equal(ax$rule, "gap")
  # forcing the greenness rule (as at sites observed all year): the start is the minimum of the median
  # NDVI baseline, a winter day on the synthetic site, and a valid day of year
  axg <- season_axis(test_cube, min_gap = 1000)
  expect_equal(axg$rule, "greenness")
  expect_equal(axg$start_doy, ruska:::greenness_minimum(test_cube))
  expect_true(axg$start_doy >= 1 && axg$start_doy <= 365)
  expect_true(axg$start_doy < 140 || axg$start_doy > 280)
})

test_that("diagnose_site suggests the seasonal mode for the synthetic tundra site", {
  x <- diagnose_site(test_cube, n_rows = 5, save = FALSE)
  expect_equal(x$mode, "seasonal")
  expect_true(all(c("cluster", "pixels", "snr", "multi", "steps", "mode") %in% names(x$clusters)))
})

test_that("the season-year basis is a partition of unity and the banded solver is exact", {
  X <- year_basis(seq(1, 366, by = 5), 20)
  expect_equal(rowSums(X), rep(1, nrow(X)))
  set.seed(1)
  s <- sort(runif(30, 1, 366)); X <- year_basis(s, 16)
  W <- matrix(runif(4 * 30), 4); pen <- ruska:::year_penalty(16, 1, 3); b <- matrix(rnorm(4 * 16), 4)
  x <- ruska:::chol_band_solve(ruska:::chol_band_many(ruska:::band_system(W, X, pen)), b)
  for (i in 1:4) expect_equal(x[i, ], solve(crossprod(X * W[i, ], X) + pen, b[i, ]), tolerance = 1e-10)
})

test_that("pixel models write metrics, coefficients and support", {
  m <- terra::rast(ruska_file(test_cube, "metrics_ndvi.tif"))
  expect_true(all(c("typical_mean", "typical_peak_doy", "2021_peak", "2022_up_doy", "2021_spring_shift",
                    "2022_autumn_shift") %in% names(m)))
  f <- terra::rast(file.path(test_cube$dir, "fit_mari.tif"))
  expect_equal(names(f)[1:3], c("b", "tau", "t01"))
  sup <- terra::values(terra::rast(ruska_file(test_cube, "support.tif")))
  expect_equal(colnames(sup), c("2021_n", "2022_n"))
  expect_true(all(sup >= 0))
  v <- terra::values(m)
  veg <- test_truth$pixels$type %in% c("heath", "meadow", "birch_forest")
  expect_true(all(v[veg, "typical_peak"] > v[veg, "typical_mean"] - 1e-6, na.rm = TRUE))
})

test_that("the drought year shows as a negative anomaly in sensitive vegetation", {
  v <- terra::values(terra::rast(ruska_file(test_cube, "metrics_ndvi.tif")))
  sens <- test_truth$pixels$type %in% c("heath", "meadow")
  skip_if(sum(sens) < 10, "too few heath and meadow pixels")
  dy <- test_truth$years$year[test_truth$years$drought]
  oy <- setdiff(2021:2022, dy)
  a_d <- mean(v[sens, paste0(dy, "_mean")] - v[sens, "typical_mean"], na.rm = TRUE)
  a_o <- mean(v[sens, paste0(oy, "_mean")] - v[sens, "typical_mean"], na.rm = TRUE)
  expect_lt(a_d, a_o)
  expect_lt(a_d, 0)
})

test_that("pixel_fit reconstructs the curves and calibration returns a ranking", {
  pf <- pixel_fit(test_cube, cell = 60, var = "ndvi", step = 5)
  expect_true(all(c("season_year", "date", "fitted", "typical", "shifted", "prior", "spring_shift")
                  %in% names(pf$curves)))
  expect_true(all(c("season_year", "ndvi", "weight") %in% names(pf$obs)))
  cv <- calibrate_pixel_model(test_cube, lambda = c(1, 10), mu = c(1, 10), n_rows = 4)
  expect_equal(nrow(cv), 4)
  expect_false(is.unsorted(cv$rel))
})

test_that("curves evaluate exactly at pixel-specific days, and the aligned refit matches stage 1", {
  set.seed(3)
  k <- 36
  cf <- matrix(rnorm(2 * k), 2)
  D <- matrix(runif(60, -100, 500), 2)
  e <- ruska:::cyclic_eval(cf, D)
  ref <- t(sapply(1:2, function(i) ruska:::cyclic_basis(D[i, ], k) %*% cf[i, ]))
  num <- t(sapply(1:2, function(i) (ruska:::cyclic_basis(D[i, ] + 1e-4, k) -
                                     ruska:::cyclic_basis(D[i, ] - 1e-4, k)) %*% cf[i, ] / 2e-4))
  expect_equal(e$val, ref, tolerance = 1e-10)
  expect_equal(e$der, num, tolerance = 1e-6)
  doy <- sort(runif(120, 1, 365))
  w <- matrix(rbinom(5 * 120, 1, 0.5), 5) * 1
  Y <- matrix(sin(2 * pi * rep(doy, each = 5) / 365) + rnorm(600, 0, 0.1), 5)
  Y[w == 0] <- NA
  a <- ruska:::refit_typical(list(y = Y), w, list(y = matrix(doy, 5, 120, byrow = TRUE)), chunk = 2)$y
  b <- ruska:::fit_baseline(list(y = Y), w, doy, niter = 1)$coef$y
  expect_equal(a, b, tolerance = 1e-10)
})

test_that("cluster shifts follow the simulated early and late springs", {
  pr <- readRDS(file.path(test_cube$dir, "priors.rds"))
  expect_equal(dim(pr$timing$ndvi), c(pr$n_clusters + 1, 2, 2))
  sp <- test_truth$years$spring
  # two season-years, shifts centred: the later spring must have the larger landscape shift
  expect_equal(sign(diff(pr$timing$ndvi[1, , 1])), sign(diff(sp)))
})

test_that("the additive model warns when given timing priors", {
  expect_warning(fit_pixels(test_cube, timing = FALSE, max_cells = 100), "timing")
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
})

test_that("the shape-constrained robust typical curve has one peak and resists outliers", {
  set.seed(5)
  n <- 150
  doy <- sort(runif(n, 150, 290))
  truth <- function(d) 0.1 + 0.6 / (1 + exp(-(d - 175) / 6)) - 0.6 / (1 + exp(-(d - 255) / 8))
  w <- matrix(rbinom(4 * n, 1, 0.5), 4) * 1
  Y <- matrix(truth(rep(doy, each = 4)) + rnorm(4 * n, 0, 0.04), 4)
  Y[sample(length(Y), 20)] <- 0.05
  Y[w == 0] <- NA
  A <- list(ndvi = matrix(doy, 4, n, byrow = TRUE))
  sh <- list(unimodal = "ndvi", start_doy = 31, window = c(100, 280))
  g <- 150:290
  Xg <- ruska:::cyclic_basis(g, 36)
  tp <- function(cf) apply(cf %*% t(Xg), 1, function(v) {
    d <- diff(v)
    sum(diff(sign(d[abs(d) > 1e-5])) != 0)
  })
  err <- function(cf) sqrt(mean((cf %*% t(Xg) - matrix(truth(g), 4, length(g), byrow = TRUE))^2))
  plain <- ruska:::refit_typical(list(ndvi = Y), w, A)$ndvi
  good <- ruska:::refit_typical(list(ndvi = Y), w, A, shape = sh, robust = 4)$ndvi
  expect_true(all(tp(good) == 1))
  expect_lt(err(good), err(plain))
  expect_equal(ruska:::rowsum_px(c(1, 2, 3), c(3, 1, 3), 4), c(2, 0, 4, 0))
})

test_that("level anomalies scale the amplitude of greenness curves", {
  pr <- readRDS(file.path(test_cube$dir, "priors.rds"))
  expect_true("ndvi" %in% pr$amplitude)
  expect_false("mari" %in% pr$amplitude)
  expect_equal(dim(pr$coef$ndvi)[3], pr$k_level)
  A <- ruska:::prior_at(pr, "ndvi", rep(pr$axis$years[1], 3), c(150, 200, 250))
  expect_equal(dim(A), c(pr$n_clusters + 1, 3))
  cf <- matrix(c(rep(0.1, 18), rep(0.5, 18)), 1)
  expect_equal(ruska:::curve_floor(cf), min(cf %*% t(ruska:::cyclic_basis(seq(1, 365, 3), 36))))
})

test_that("drops are runs of low residuals after normal greenness, not droughts", {
  axis <- list(s = 1:40 * 5, window = c(1, 366), start_doy = 1)
  cols <- 1:40
  jy <- list(1:40)
  set.seed(2)
  e <- matrix(rnorm(3 * 40, 0, 0.5), 3)
  e[1, 21:40] <- e[1, 21:40] - 6               # pixel 1: drops from observation 21 on
  e[2, 11:40] <- e[2, 11:40] - 6               # pixel 2: low from the start of the high part (drought-like)
  keep <- matrix(TRUE, 3, 40)
  high <- matrix(rep(1:40 >= 11, each = 3), 3)  # the upper half of the amplitude from observation 11 on
  dd <- ruska:::detect_drops(e, keep, rep(0.05, 3), axis, cols, jy, k = 3.5, high = high)
  expect_equal(dd$n[, 1] > 0, c(TRUE, FALSE, FALSE))
  expect_equal(dd$doy[1, 1], 105)
  expect_lt(dd$size[1, 1], -0.2)
  expect_true(all(dd$flag[1, 21:40]))
  expect_false(any(dd$flag[2:3, ]))
})

test_that("pixel models write the drops layer", {
  f <- ruska_file(test_cube, "drops.tif")
  expect_true(file.exists(f))
  expect_equal(names(terra::rast(f))[1:3], c("2021_drop_doy", "2021_drop_size", "2021_drop_n"))
})

test_that("colour metrics measure the autumn colour relative to the pixel's mid-summer", {
  sg <- seq(100, 280, by = 1)
  bump <- function(c0, h, w) h * exp(-((sg - c0) / w)^2)
  cv <- rbind(0.05 + bump(240, 0.2, 10),          # clear colour peak
              0.05 + bump(240, 0.002, 10),        # almost none
              0.05 + 0.2 / (1 + exp(-(sg - 240) / 5)))   # colour that does not fade within the window
  m <- ruska:::colour_metrics(cv, sg, start_doy = 1, ref = rep(180, 3), min_amp = 0.01)
  expect_equal(unname(m[1, "peak_doy"]), 240)
  expect_equal(unname(m[1, "amp"]), 0.2, tolerance = 1e-3)
  expect_equal(unname(m[1, c("up_doy", "down_doy")]), c(232, 248), tolerance = 1)
  expect_true(is.na(m[2, "peak_doy"]))
  expect_lt(m[2, "amp"], 0.01)
  expect_true(is.na(m[3, "down_doy"]) && !is.na(m[3, "up_doy"]))
})

test_that("autumn colour curves get one summer minimum and one autumn maximum", {
  set.seed(5)
  n <- 200
  doy <- sort(runif(n, 150, 290))
  truth <- function(d) 0.05 + 0.12 / (1 + exp(-(d - 245) / 6)) * (1 - 1 / (1 + exp(-(d - 275) / 4)))
  w <- matrix(rbinom(4 * n, 1, 0.5), 4) * 1
  Y <- matrix(truth(rep(doy, each = 4)) + rnorm(4 * n, 0, 0.02), 4)
  Y[w == 0] <- NA
  sh <- list(unimodal = character(0), valley = "psri", start_doy = 31, window = c(120, 260))
  cf <- ruska:::refit_typical(list(psri = Y), w, list(psri = matrix(doy, 4, n, byrow = TRUE)), shape = sh,
                              robust = 4)$psri
  Xg <- ruska:::cyclic_basis(150:290, 36)
  tp <- apply(cf %*% t(Xg), 1, function(v) {
    d <- diff(v)
    sum(diff(sign(d[abs(d) > 1e-5])) != 0)
  })
  expect_true(all(tp <= 2))
  m <- terra::rast(ruska_file(test_cube, "metrics_psri.tif"))
  expect_true(all(c("typical_summer", "typical_amp", "2021_amp", "2022_up_doy", "2022_days") %in% names(m)))
})

test_that("posterior factors give the exact covariance of the shifts and draws of g", {
  set.seed(3)
  k <- 12; n <- 25
  s <- sort(runif(n, 100, 300)); X <- year_basis(s, k)
  W <- matrix(runif(n), 1); q <- matrix(rnorm(n), 1); hs <- matrix(as.numeric(s < 200), 1)
  pen <- ruska:::year_penalty(k, 3, 1); nu <- 1 / 25; s2 <- 0.4
  u <- ruska:::posterior_year(W, q, hs, X, pen, nu)
  Q <- cbind(q[1, ] * hs[1, ], q[1, ] * (1 - hs[1, ]))
  Wd <- W[1, ]
  H <- rbind(cbind(crossprod(X * Wd, X) + pen, crossprod(X * Wd, Q)),
             cbind(crossprod(Q * Wd, X), crossprod(Q * Wd, Q) + diag(nu, 2)))
  Hi <- solve(H)
  S <- matrix(c(u$s11, u$s12, u$s12, u$s22), 2)
  expect_equal(solve(S), Hi[k + 1:2, k + 1:2], tolerance = 1e-8)
  # back-substitution with the banded factor: x = L'^-1 z, so Cov(x) = B^-1
  z <- matrix(rnorm(k), 1)
  B <- crossprod(X * Wd, X) + pen
  expect_equal(drop(ruska:::chol_band_back(u$L, z)), backsolve(chol(B), z[1, ]), tolerance = 1e-8)
  # without data a shift has its prior variance
  u0 <- ruska:::posterior_year(W * 0, q, hs, X, pen, nu)
  expect_equal(u0$s22 / (u0$s11 * u0$s22 - u0$s12^2), 1 / nu)
})

test_that("pixel models write standard errors and data shares", {
  ur <- terra::rast(ruska_file(test_cube, "uncertainty_ndvi.tif"))
  expect_true(all(c("2021_peak_se", "2021_up_doy_se", "2022_spring_shift_se", "2022_spring_share",
                    "2021_level_share") %in% names(ur)))
  u <- terra::values(ur)
  expect_true(all(u[, grep("_share$", colnames(u))] >= 0 & u[, grep("_share$", colnames(u))] <= 1, na.rm = TRUE))
  expect_true(median(u[, "2021_peak_se"], na.rm = TRUE) > 0 && median(u[, "2021_peak_se"], na.rm = TRUE) < 0.1)
  expect_true(all(u[, "2021_spring_shift_se"] <= 5 + 1e-6, na.rm = TRUE))
  expect_true(all(abs(ruska:::table_eval(ruska:::curve_table(matrix(sin(1:36 / 6), 1)), matrix(c(-5, 100.5, 370), 1)) -
                        ruska:::cyclic_eval(matrix(sin(1:36 / 6), 1), matrix(c(-5, 100.5, 370), 1), deriv = FALSE)$val) < 1e-3))
  um <- terra::rast(ruska_file(test_cube, "uncertainty_mari.tif"))
  expect_true("2021_amp_se" %in% names(um))
})

test_that("rates stretch each limb around its half-way day and leave the other limb alone", {
  s0 <- matrix(c(170, 250, 210), 1)
  s <- c(150, 170, 190, 230, 250, 270)
  Dv <- array(0, c(1, 1, 4))
  Dv[1, 1, 3] <- 0.2
  hs <- ruska:::spring_weight(s0[, 3], s, 10)
  sh <- ruska:::cluster_shift(Dv, rep(1, 6), rep(1, 6), hs, s, s0)
  # spring rate 0.2: -4 d 20 days before the green-up centre, +4 d 20 days after it, ~0 on the autumn limb
  expect_equal(as.vector(sh)[1:3], c(-4, 0, 4), tolerance = 1e-3)
  expect_true(all(abs(sh[4:6]) < 0.1))
  Dv[1, 1, 3] <- 0; Dv[1, 1, 4] <- -0.1
  sh <- ruska:::cluster_shift(Dv, rep(1, 6), rep(1, 6), hs, s, s0)
  expect_equal(as.vector(sh)[5:6], c(0, -2), tolerance = 1e-3)
  expect_true(all(abs(sh[1:3]) < 0.1))
  # without rates only the shifts
  D2 <- array(c(5, -3), c(1, 1, 2))
  expect_equal(as.vector(ruska:::cluster_shift(D2, rep(1, 6), rep(1, 6), hs, s, s0)), as.vector(5 * hs - 3 * (1 - hs)))
})

test_that("experimental rates and scene offsets run through the priors and the pixel models", {
  d <- file.path(tempdir(), "ruska_rate_cube")
  dir.create(d, showWarnings = FALSE)
  file.copy(list.files(test_cube$dir, full.names = TRUE, pattern = "\\.(tif|rds|csv)$"), d, overwrite = TRUE)
  cb <- open_cube(d)
  pr <- suppressMessages(cluster_priors(cb, rates = TRUE, scene_offsets = TRUE, passes = 3, max_cells = 100))
  expect_equal(dim(pr$timing$ndvi), c(pr$n_clusters + 1, 2, 4))
  expect_equal(dim(pr$offset$ndvi), c(pr$n_clusters + 1, nrow(cb$scenes)))
  expect_true(all(abs(pr$timing$ndvi[, , 3:4]) < 1))
  suppressMessages(fit_pixels(cb, max_cells = 100, n_draws = 5))
  m <- terra::rast(ruska_file(d, "metrics_ndvi.tif"))
  # with enough data the green-up date is defined (the plausibility rules may leave out a few pixels)
  up <- terra::values(m[["2021_up_doy"]])[terra::values(terra::rast(ruska_file(d, "support.tif"))[["2021_n"]]) > 3]
  expect_gt(mean(is.finite(up)), 0.8)
  pf <- pixel_fit(cb, cell = 50)
  expect_true(all(is.finite(pf$curves$fitted)))
  r <- site_report(cb, dir = NULL, screening = FALSE, sample = 200)
  expect_true("spring_rate" %in% names(r$years))
})

test_that("water pixels and their shores are left out", {
  w <- terra::values(terra::rast(ruska_file(test_cube, "water.tif")))
  lake <- test_truth$pixels$type == "lake"
  skip_if(!any(lake), "no lake on the test site")
  expect_true(all(w[lake, "water_mask"] == 1))
  expect_true(median(w[lake, "water_share"]) > 0.8)
  expect_true(mean(w[!lake, "water_mask"]) < 0.3)
  cl <- terra::values(terra::rast(ruska_file(test_cube, "cluster.tif")))[, 1]
  expect_true(all(is.na(cl[w[, "water_mask"] == 1])))
  m <- terra::values(terra::rast(ruska_file(test_cube, "metrics_ndvi.tif")))
  expect_true(all(is.na(m[w[, "water_mask"] == 1, "2021_peak"])))
  scr <- read_screen(test_cube)
  expect_true(all(scr[w[, "water_mask"] == 1, ] == 20L))
})

test_that("penalties can differ by variable, and a shared one gives the same fit as before", {
  pen1 <- ruska:::year_penalties(16, c(30, psri = 3), 0.1, c("ndvi", "psri", "mari"))
  expect_true(is.list(pen1))
  expect_equal(pen1$mari, ruska:::year_penalty(16, 30, 0.1))
  expect_equal(pen1$psri, ruska:::year_penalty(16, 3, 0.1))
  expect_true(is.matrix(ruska:::year_penalties(16, 100, 0.1, c("ndvi", "psri"))))
  expect_error(ruska:::year_penalties(16, c(psri = 3), 0.1, c("ndvi", "psri")), "default")

  priors <- readRDS(file.path(test_cube$dir, "priors.rds"))
  ss <- read_screening(test_cube)
  ax <- priors$axis
  vars <- c("ndvi", "psri")
  d <- ruska:::pm_block_data(test_cube, 5, 4, vars, ss, 0.5, priors$settings$screen_args)
  sy <- ax$season_year[d$cols]
  jy <- lapply(ax$years, function(y) which(sy == y))
  Xy <- lapply(jy, function(j) year_basis(ax$s[d$cols][j], priors$k))
  # without robust reweighting (which pools the residuals of all variables) the variables are independent
  fit <- function(pen) ruska:::pm_fit_timing(d, priors, ax, ss, test_cube$scenes$doy, Xy, jy, pen, 10,
                                             typ = priors$settings$typ, keep_pred = TRUE, robust = FALSE)
  p100 <- ruska:::year_penalty(priors$k, 100, 0.1)
  a <- fit(p100)
  b <- fit(list(ndvi = p100, psri = p100))
  expect_equal(a$pred$psri, b$pred$psri)
  c3 <- fit(list(ndvi = p100, psri = ruska:::year_penalty(priors$k, 3, 0.1)))
  expect_equal(c3$pred$ndvi, a$pred$ndvi, tolerance = 1e-6)
  # a lighter penalty fits PSRI's own observations more closely
  sc <- d$scale[, "psri"]
  y <- d$z$psri * sc + d$bv[, paste0("psri", sprintf("_c%02d", seq_len(ss$k)))] %*%
    t(ruska:::cyclic_basis(test_cube$scenes$doy[d$cols], ss$k))
  rss <- function(f) sum(((y - f$pred$psri)^2)[d$w > 0])
  expect_lt(rss(c3), rss(a))
})

test_that("observations with a low sun and blue above red are dropped from the pixel models", {
  priors <- readRDS(file.path(test_cube$dir, "priors.rds"))
  ss <- read_screening(test_cube)
  sa <- priors$settings$screen_args
  d0 <- ruska:::pm_block_data(test_cube, 1, 3, c("ndvi", "psri"), ss, 0.5, c(sa, list(low_sun_blue = 0)))
  d1 <- ruska:::pm_block_data(test_cube, 1, 3, c("ndvi", "psri"), ss, 0.5, c(sa, list(low_sun_blue = 90)))
  refl <- read_cube(test_cube, row = 1, nrows = 3, bands = c("B02", "B04"), qa = FALSE)$refl
  bad <- refl$B02[, d0$cols] > refl$B04[, d0$cols]
  sun <- test_cube$scenes$sun_elevation[d0$cols]
  low <- matrix(!is.na(sun) & sun < 90, nrow(bad), ncol(bad), byrow = TRUE)
  expect_true(all(d1$w[which(bad & low & !is.na(bad))] == 0))
  expect_equal(d1$w[!(bad & low) | is.na(bad)], d0$w[!(bad & low) | is.na(bad)])
  expect_named(d1$z, c("ndvi", "psri"))
})

test_that("tune_smoothing() chooses a smoothness per variable from held-out scenes", {
  tn <- suppressMessages(tune_smoothing(test_cube, vars = c("ndvi", "psri"), lambda = c(3, 100), n_pixels = 200,
                                        fixed = NULL, tol = 0.01, save = FALSE, honest = FALSE))
  expect_named(tn$lambda, c("ndvi", "psri"))
  expect_true(all(tn$lambda %in% c(3, 100)))
  expect_equal(dim(tn$rmse), c(2L, 2L))
  expect_true(all(is.finite(tn$rmse)) && all(tn$rmse > 0))
  expect_true(all(tn$n > 0))
  expect_false(tn$honest)
  # the stiffest candidate within the tolerance of the best
  for (v in c("ndvi", "psri")) {
    ok <- tn$rmse[, v] <= min(tn$rmse[, v]) * 1.01
    expect_equal(unname(tn$lambda[v]), max(c(3, 100)[ok]))
  }
  # NDVI kept at its fixed value by default; honest by default: priors refitted without the held-out
  # scenes, in their own file (the production priors stay as they are)
  pf <- file.path(test_cube$dir, "priors.rds")
  t0 <- file.mtime(pf)
  tf <- suppressMessages(tune_smoothing(test_cube, vars = c("ndvi", "psri"), lambda = c(3, 100), n_pixels = 200,
                                        save = FALSE, compare_modes = FALSE))
  expect_equal(unname(tf$lambda["ndvi"]), 100)
  expect_true(tf$honest)
  expect_equal(file.mtime(pf), t0)
  hp <- readRDS(file.path(test_cube$dir, "priors_holdout.rds"))
  expect_setequal(hp$settings$exclude_scenes, tf$scenes)
  expect_equal(dim(hp$timing$ndvi), dim(readRDS(pf)$timing$ndvi))
})

test_that("clusters in the general mode get no timing and still get curves", {
  d2 <- file.path(tempdir(), "ruska_general_test")
  dir.create(d2, showWarnings = FALSE)
  for (f in list.files(test_cube$dir)) {
    if (!grepl("^(priors|pixelfit|smoothing)\\.rds$|^(metrics|fit|uncertainty)_|^drops|^events|^support", f)) {
      file.copy(file.path(test_cube$dir, f), d2, overwrite = TRUE)
    }
  }
  # water, clusters and classes are in the results folder
  dir.create(ruska_dirs(d2)$results, showWarnings = FALSE)
  file.copy(list.files(ruska_dirs(test_cube)$results, "^(water|cluster|class)\\.tif$", full.names = TRUE),
            ruska_dirs(d2)$results, overwrite = TRUE)
  pr <- suppressMessages(cluster_priors(d2, max_cells = 100, general = 1))
  expect_equal(pr$general, c(TRUE, FALSE, FALSE))
  expect_true(all(pr$timing$ndvi[2, , ] == 0))
  expect_false(all(pr$timing$ndvi[3, , 1] == 0))
  suppressMessages(fit_pixels(d2, max_cells = 100, n_draws = 0, general_weight = 3))
  m <- terra::values(terra::rast(ruska_file(d2, "metrics_ndvi.tif")))
  cl <- terra::values(terra::rast(ruska_file(d2, "cluster.tif")))[, 1]
  expect_true(all(abs(m[cl %in% 1, "2021_spring_shift"]) < 0.1, na.rm = TRUE))
  expect_true(mean(is.finite(m[cl %in% 1, "2021_peak"])) > 0.9)
  expect_true(all(c("2021_n_peaks", "2022_trough_doy") %in% colnames(m)))
})

test_that("the cached screening codes equal the computed ones and go stale with the screening", {
  cache_screen(test_cube)
  a <- read_screen(test_cube, 5, 4, cache = FALSE)
  b <- read_screen(test_cube, 5, 4)
  expect_identical(a, b)
  expect_null(ruska:::screen_cache_valid(test_cube, list(local = TRUE, radius = 600, max_share = 0.5, min_eval = 30,
                                                         local_blue = 1, scene_share = 0.8, scene_blue = 2)))
})

test_that("continuous own curves join the season-years and keep the metrics close", {
  d3 <- file.path(tempdir(), "ruska_continuous_test")
  dir.create(d3, showWarnings = FALSE)
  for (f in list.files(test_cube$dir)) {
    if (!grepl("^(pixelfit)\\.rds$|^(metrics|fit|uncertainty)_|^drops|^events|^support", f)) {
      file.copy(file.path(test_cube$dir, f), d3, overwrite = TRUE)
    }
  }
  # water, clusters and classes are in the results folder
  dir.create(ruska_dirs(d3)$results, showWarnings = FALSE)
  file.copy(list.files(ruska_dirs(test_cube)$results, "^(water|cluster|class)\\.tif$", full.names = TRUE),
            ruska_dirs(d3)$results, overwrite = TRUE)
  suppressMessages(fit_pixels(d3, max_cells = 100, n_draws = 0, continuous = TRUE, events = FALSE))
  expect_true(isTRUE(readRDS(file.path(d3, "pixelfit.rds"))$continuous))
  m3 <- terra::values(terra::rast(ruska_file(d3, "metrics_ndvi.tif")))
  m0 <- terra::values(terra::rast(ruska_file(test_cube, "metrics_ndvi.tif")))
  ok <- is.finite(m3[, "2021_peak"]) & is.finite(m0[, "2021_peak"])
  expect_gt(mean(ok), 0.9)
  expect_lt(median(abs(m3[ok, "2021_peak"] - m0[ok, "2021_peak"])), 0.02)
  pf <- pixel_fit(d3, cell = which(ok)[1])
  expect_true(all(is.finite(pf$curves$fitted)))
})

test_that("peak day and end of season are left out where the season is weak (evergreen)", {
  m <- matrix(1:12, 3, 4, dimnames = list(NULL, c("peak", "peak_doy", "s1_down_doy", "up_doy")))
  r <- ruska:::mask_low_season(m, c(0.1, 0.3, NA), 0.2)
  expect_true(all(is.na(r[1, c("peak_doy", "s1_down_doy")])))
  expect_equal(r[1, c("peak", "up_doy")], m[1, c("peak", "up_doy")])
  expect_equal(r[2:3, ], m[2:3, ])
  expect_equal(ruska:::mask_low_season(m, c(0.1, 0.3, NA), 0), m)
  mr <- terra::rast(ruska_file(test_cube, "metrics_ndvi.tif"))
  expect_true("typical_ndvi_rel_amp" %in% names(mr))
  ra <- terra::values(mr[["typical_ndvi_rel_amp"]])
  expect_true(all(ra[is.finite(ra)] > 0 & ra[is.finite(ra)] < 1))
})

test_that("bare ground is static: level metrics only, no timing, no part in the priors", {
  cls0 <- terra::values(terra::rast(ruska_file(test_cube, "class.tif"), lyrs = 1))[, 1]
  p <- test_truth$pixels
  # vegetation is never static (the synthetic "barren" type is sparse vegetation, NDVI peak ~0.26)
  expect_lt(mean(cls0[p$type %in% c("birch_forest", "heath", "meadow")] == 1, na.rm = TRUE), 0.02)
  expect_true(all(cls0[p$type == "lake"] == 0))
  # with a higher threshold the barren pixels become static
  d <- file.path(tempdir(), "ruska_static_cube")
  dir.create(d, showWarnings = FALSE)
  file.copy(list.files(test_cube$dir, full.names = TRUE, pattern = "\\.(tif|rds|csv)$"), d, overwrite = TRUE)
  cb <- open_cube(d)
  suppressMessages(cluster_pixels(cb, n_clusters = 3, n_sample = 1000, static_peak = 0.3))
  cls <- terra::values(terra::rast(ruska_file(d, "class.tif"), lyrs = 1))[, 1]
  expect_gt(mean(cls[p$type == "barren"] == 1, na.rm = TRUE), 0.8)
  cl <- terra::values(terra::rast(ruska_file(d, "cluster.tif")))[, 1]
  st <- !is.na(cls) & cls == 1
  expect_true(all(is.na(cl[st])))
  suppressMessages(cluster_priors(cb, max_cells = 100, passes = 3))
  suppressMessages(fit_pixels(cb, max_cells = 100, n_draws = 5))
  m <- terra::values(terra::rast(ruska_file(d, "metrics_ndvi.tif")))
  expect_true(all(is.finite(m[st, "2022_mean"])))
  expect_true(all(is.finite(m[st, "2022_peak"])))
  expect_true(all(is.na(m[st, "2022_up_doy"])))
  expect_true(all(is.na(m[st, "2022_spring_shift"])))
  # the level follows the observations: the year's peak near the observed values
  expect_lt(max(abs(m[st, "2022_peak"] - m[st, "typical_peak"])), 0.1)
  mc <- terra::values(terra::rast(ruska_file(d, "metrics_psri.tif")))
  expect_true(all(is.na(mc[st, "2022_amp"])))
  u <- terra::values(terra::rast(ruska_file(d, "uncertainty_ndvi.tif")))
  expect_gt(mean(is.finite(u[st, "2022_mean_se"])), 0.8)
  # the vegetation keeps its timing
  expect_gt(mean(is.finite(m[!st & p$type != "lake", "2022_up_doy"])), 0.8)
})

test_that("plausibility rules leave out timing without a season or data", {
  years <- 2021:2022
  nm <- ruska:::metric_layer_names("ndvi", years)
  m <- matrix(150, 3, length(nm), dimnames = list(NULL, nm))
  m[, grepl("_mean$|_peak$", nm)] <- 0.5
  nh <- list(spring = matrix(c(5, 1, 5), 3, 2), autumn = matrix(c(5, 5, 1), 3, 2))
  q <- ruska:::qc_timing(m, NULL, "ndvi", years, amp_typ = c(0.3, 0.3, 0.3), rsd = c(0.02, 0.02, 0.2),
                         n_half = nh, settings = list(min_obs = 3))
  q0 <- ruska:::qc_timing(m, NULL, "ndvi", years, amp_typ = c(0.3, 0.3, 0.3), rsd = c(0.02, 0.02, 0.2),
                          n_half = nh, settings = list())
  expect_equal(unname(q0$m[2, "2022_up_doy"]), 150)  # the observation rule is off by default
  expect_equal(unname(q$m[1, "2022_up_doy"]), 150)
  expect_true(is.na(q$m[2, "2022_up_doy"]))        # too few spring observations
  expect_equal(unname(q$m[2, "2022_down_doy"]), 150)
  expect_true(all(is.na(q$m[3, grepl("_doy$|_shift$", nm)])))   # amplitude below 3 residual scales
  expect_equal(unname(q$m[3, "2022_mean"]), 0.5)
  q2 <- ruska:::qc_timing(m, NULL, "ndvi", years, amp_typ = rep(0.3, 3), rsd = rep(0.02, 3), n_half = nh,
                          settings = list(), no_season = c(TRUE, FALSE, FALSE))
  expect_true(all(is.na(q2$m[1, grepl("_doy$|_shift$", nm)])))
  expect_equal(unname(q2$m[1, "2021_peak"]), 0.5)
})
