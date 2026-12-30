test_that("pixel_climate_fit() recovers sensitivities, lags and the trend split", {
  set.seed(3)
  n <- 2000; years <- 1984:2026; ny <- length(years); t10 <- (years - mean(years)) / 10
  Ts <- 0.4 * t10 + stats::rnorm(ny, 0, 1.1); Ml <- -3 * t10 + stats::rnorm(ny, 0, 9)
  X <- array(NA, c(n, ny, 3), dimnames = list(NULL, years, c("t_summer", "melt", "t_summer_prev")))
  X[, , 1] <- matrix(Ts, n, ny, byrow = TRUE)
  X[, , 2] <- matrix(Ml, n, ny, byrow = TRUE) + matrix(stats::rnorm(n * ny, 0, 4), n)
  X[, , 3] <- cbind(NA, X[, -ny, 1])
  cl <- rep(1:4, each = n / 4)
  bT <- c(0.010, 0.020, 0.005, 0.015)[cl] + stats::rnorm(n, 0, 0.003)
  bM <- c(-0.001, -0.002, 0, -0.001)[cl]
  bL <- c(0, 0.008, 0, 0)[cl]
  cpat <- ifelse(seq_len(n) %% 10 == 0, 0.02, 0)                  # non-climatic trend
  se <- matrix(stats::runif(n * ny, 0.005, 0.02), n)
  Y <- bT * X[, , 1] + bM * X[, , 2] + bL * ifelse(is.na(X[, , 3]), 0, X[, , 3]) +
    cpat * matrix(t10, n, ny, byrow = TRUE) + matrix(stats::rnorm(n * ny, 0, 0.01), n) + matrix(stats::rnorm(n * ny), n) * se
  Y[matrix(stats::runif(n * ny) < 0.25, n)] <- NA
  f <- pixel_climate_fit(Y, se, X, t10, 8)
  expect_gt(stats::cor(f$beta[, 1], bT, use = "c"), 0.8)
  expect_gt(mean(abs(f$beta[, 1] - bT) < 1.96 * f$se[, 1], na.rm = TRUE), 0.9)
  sh <- eb_shrink(cbind(f$beta, trend_unexplained = f$c), cbind(f$se, trend_unexplained = f$c_se), cl)
  expect_lt(mean((sh$post[, 1] - bT)^2, na.rm = TRUE), mean((f$beta[, 1] - bT)^2, na.rm = TRUE))
  lag <- tapply(sh$post[, 3], cl, stats::median, na.rm = TRUE)
  expect_equal(unname(which.max(lag)), 2L)
  expect_gt(mean(abs(f$c / f$c_se)[cpat > 0] > 2, na.rm = TRUE), 0.8)
  expect_lt(mean(abs(f$c / f$c_se)[cpat == 0] > 2, na.rm = TRUE), 0.08)
  expect_equal(median(f$resid_sd, na.rm = TRUE), 0.01, tolerance = 0.2)
  # landscape selection finds the lag, and nothing is found without a climate signal
  Xl <- apply(X, c(2, 3), mean, na.rm = TRUE); keep <- stats::complete.cases(Xl)
  cands <- candidate_sets(list(base = c("t_summer", "melt"), lag = "t_summer_prev"))
  yl <- colMeans(Y - rowMeans(Y, na.rm = TRUE), na.rm = TRUE)
  ls <- landscape_select(yl[keep], Xl[keep, , drop = FALSE], t10[keep], years[keep], cands, 3)
  expect_equal(ls$table$model[ls$table$selected], "base+lag")
  Y0 <- matrix(stats::rnorm(n * ny, 0, 0.01), n)
  yl0 <- colMeans(Y0, na.rm = TRUE)
  ls0 <- landscape_select(yl0[keep], Xl[keep, , drop = FALSE], t10[keep], years[keep], cands, 3)
  pp0 <- perm_skill(yl0[keep], Xl[keep, , drop = FALSE], t10[keep], years[keep], cands, 3, 39, 1)
  expect_gt((1 + sum(pp0 >= max(ls0$skill))) / 40, 0.1)
  f0 <- pixel_climate_fit(Y0, se, X, t10, 8)
  expect_lt(mean(abs(f0$beta[, 1] / f0$se[, 1]) > 2, na.rm = TRUE), 0.08)
})

test_that("climate_response() and recovery() run on a synthetic site with kinos inputs", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_climate")
  unlink(b, recursive = TRUE)
  years <- 2001:2022
  set.seed(11)
  ye <- data.frame(year = years, level = round(stats::rnorm(length(years), 0, 0.15), 3))
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 20, ncol = 20, years = years, revisit = 4, seed = 5,
    sats = "auto", year_effects = ye, trends = list(gmax = c(0, 0.08)),
    defoliation = list(year = 2008, doy = 150, share = 0.5, severity = 0.5, recovery = 3, completeness = 0.7)))
  cube <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cube))
  suppressMessages(cluster_pixels(cube, n_clusters = 3, min_kept = 5))
  suppressMessages(sensor_offsets(cube, priors = sensor_priors(source = "literature")))
  suppressMessages(cluster_priors(cube))
  suppressMessages(fit_pixels(cube, n_draws = 5))
  expect_error(read_kinos(cube), "kinos weather not found")
  sim_kinos(file.path(b, "synthetic_ls"), tr, terra::rast(ruska_file(cube, "water.tif"))[[1]])
  kn <- read_kinos(cube)
  expect_s3_class(kn, "ruska_kinos")
  cf <- climate_features(cube, kn, cells = 1:50)
  expect_equal(dim(cf$X), c(50, length(years), 11))
  expect_true(all(is.finite(cf$X[, , "t_summer"])))
  # weather without humidity, as from daily rasters: everything else works without it
  wf <- file.path(b, "synthetic_ls", "kinos", "weather", "daily.csv.gz")
  save_w <- function(w) { con <- gzfile(wf, "w"); on.exit(close(con)); utils::write.csv(w, con, row.names = FALSE) }
  w <- utils::read.csv(gzfile(wf)); dry <- w; dry$Td <- NA; dry$VPD <- NA
  save_w(dry)
  expect_message(kd <- read_kinos(cube), "no complete series of Td, VPD")
  X <- climate_features(cube, kd, cells = 1:50)$X
  expect_true(all(is.na(X[, , "vpd_summer"]))); expect_equal(X[, , "t_summer"], cf$X[, , "t_summer"])
  save_w(w)
  cr <- suppressMessages(climate_response(cube, kinos = kn, responses = c("spring_shift", "mean"), n_perm = 19,
                                          min_years = 6))
  L <- cr$landscape
  # green-up follows melt-out, greenness follows summer warmth
  sel <- L[L$response == "spring_shift" & L$selected, ]
  expect_lt(sel$perm_p, 0.15)
  expect_match(sel$coefs, "^melt (0\\.[89]|1\\.[01])")
  mt <- L[L$response == "mean" & L$selected, ]
  expect_lt(mt$perm_p, 0.15)
  expect_true(grepl("t_summer [0-9]", mt$coefs))
  r <- terra::rast(ruska_file(cube, "climate_ndvi.tif"))
  expect_true(all(c("mean_t_summer", "mean_trend_unexplained", "mean_climate_share", "spring_shift_melt") %in% names(r)))
  ev <- tr$timing$events$cell
  v <- terra::values(r)
  other <- setdiff(which(is.finite(v[, "mean_t_summer"])), ev)
  # the planted non-climatic greening is in the unexplained trend
  expect_gt(stats::cor(v[other, "mean_trend_unexplained"], tr$pixels$tr_gmax[other], use = "c"), 0.4)
  expect_gt(stats::median(v[other, "mean_t_summer"], na.rm = TRUE), 0)
  # within a vegetation type, pixels differ in sensitivity as planted
  heath <- other[tr$pixels$type[other] == "heath"]
  expect_gt(stats::cor(v[heath, "mean_t_summer"], tr$pixels$level_sens[heath], use = "c"), 0.6)
  # recovery after the planted defoliation (30 % of the loss stays; the rest returns over ~3 years)
  suppressMessages(relative_change(cube, vars = "ndvi"))
  suppressMessages(annual_drops(cube, plot = FALSE))
  rec <- suppressMessages(recovery(cube))
  e <- rec[rec$cell %in% ev & rec$event_start == 2008, ]
  expect_gt(nrow(e), 10)
  md <- function(x) stats::median(x, na.rm = TRUE)
  expect_lt(md(e$rec_1_2), md(e$rec_9_11))
  expect_gt(md(e$rec_9_11), 0.4)
  expect_lt(md(e$completeness), 1)
  expect_true(all(e$rec_noise >= 0 & e$rec_noise <= 1))
  expect_lt(md(e$rec_noise), 0.3)
  expect_true(file.exists(ruska_file(cube, "recovery_ndvi.tif")))
  # drops judged with neighbours only (scan-line gaps) have no own position in the drop year: no error, and the
  # low point is a later year of the event (or the event is skipped)
  yf <- ruska_file(cube, "relchange_ndvi_years.tif")
  ry <- terra::rast(yf); vals <- terra::values(ry)
  vals[ev[1:5], c("2008_rel", "2008_anom")] <- NA
  tmp <- tempfile(fileext = ".tif")
  terra::writeRaster(terra::rast(ry, vals = vals), tmp)
  file.copy(tmp, yf, overwrite = TRUE)
  rec2 <- suppressMessages(recovery(cube))
  gap <- rec2[rec2$cell %in% ev[1:5] & rec2$event_start == 2008, ]
  expect_true(all(gap$trough_year > 2008 & gap$resistance > 0))
  expect_gt(nrow(rec2), 10)
})

test_that("climate years are permuted in blocks of consecutive years", {
  set.seed(4)
  runs <- function(i) mean(abs(diff(i)) == 1 | abs(diff(i)) == length(i) - 1)   # neighbours that stay neighbours
  i4 <- perm_rows(37, 4); i1 <- perm_rows(37, 1)
  expect_setequal(i4, 1:37); expect_setequal(i1, 1:37)
  expect_gt(runs(i4), 0.6); expect_lt(runs(i1), 0.3)
  expect_false(identical(i4, 1:37))
  expect_setequal(perm_rows(9, 4), 1:9)                      # too short for blocks: single years
  expect_equal(perm_rows(1, 4), 1L)
  # the blocks do not always start in the same years
  starts <- unique(vapply(1:20, function(k) { i <- perm_rows(40, 4); min(which(abs(diff(i)) > 1 & abs(diff(i)) < 39)) }, 0))
  expect_gt(length(starts), 1)
})

test_that("the unexplained trend's error allows for runs of good and bad years", {
  F <- list(ac1 = c(0.35, 0.25, NA), c_se = c(0.01, 0.02, NA), n = c(35, 35, 0))
  rho <- 0.3 + (2 + 4 * 0.3) / 35                              # small-sample bias undone
  G <- widen_trend_se(F)
  expect_equal(G$rho, rho)
  expect_equal(G$c_se, F$c_se * sqrt((1 + rho) / (1 - rho)))
  F$ac1 <- c(-0.3, -0.2, NA)                                   # never narrower than for independent years
  expect_equal(widen_trend_se(F)$c_se, F$c_se)
  # simulated: 95 % intervals of a trend that is 0, years with autocorrelation 0.5
  set.seed(6)
  ny <- 38; t10 <- (seq_len(ny) - mean(seq_len(ny))) / 10
  hit <- t(vapply(1:60, function(k) {
    X <- array(rep(stats::rnorm(ny), each = 25), c(25, ny, 1), dimnames = list(NULL, NULL, "t_summer"))
    Y <- 0.5 * X[, , 1] + t(replicate(25, as.numeric(stats::arima.sim(list(ar = 0.5), ny))))
    f <- pixel_climate_fit(Y, matrix(0.1, 25, ny), X, t10, 8); g <- widen_trend_se(f)
    c(mean(abs(f$c) < 1.96 * f$c_se), mean(abs(g$c) < 1.96 * g$c_se))
  }, numeric(2)))
  expect_lt(mean(hit[, 1]), 0.85)
  expect_gt(mean(hit[, 2]), 0.89)
})
