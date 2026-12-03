test_that("detect_steps finds persistent drops and ignores single dark scenes and slow declines", {
  dates <- as.numeric(as.Date("2021-01-01") + seq(0, 360, by = 5))
  ns <- length(dates)
  axis <- list(years = 2021L, season_year = rep(2021L, ns))
  set.seed(1)
  base <- matrix(0.3 + rnorm(4 * ns, 0, 0.01), 4)
  nir <- matrix(0.3, 4, ns)
  # pixel 1: a fire scar on day 200 (index and NIR drop, partial recovery); pixel 2: one dark scene;
  # pixel 3: a slow seasonal decline; pixel 4: index drop without NIR (drying)
  k <- which(dates >= as.numeric(as.Date("2021-07-19")))[1]
  base[1, k:ns] <- base[1, k:ns] - 0.2 * exp(-(seq_len(ns - k + 1) - 1) / 20)
  nir[1, k:ns] <- 0.18
  base[2, 30] <- base[2, 30] - 0.3
  nir[2, 30] <- 0.15
  base[3, ] <- base[3, ] - seq(0, 0.3, length.out = ns)
  base[4, k:ns] <- base[4, k:ns] - 0.2
  st <- ruska:::detect_steps(base, matrix(TRUE, 4, ns), dates, axis, seq_len(ns), nir = nir)
  expect_equal(st$n[, 1], c(1, 0, 0, 0))
  expect_equal(st$doy[1, 1], as.integer(format(as.Date(dates[k], origin = "1970-01-01"), "%j")))
  expect_gt(st$size[1, 1], 0.15)
})

test_that("peak_metrics counts peaks and finds the trough between them", {
  sg <- seq(1, 361, by = 2)
  one <- 0.2 + 0.5 * exp(-((sg - 180) / 40)^2)
  two <- 0.2 + 0.5 * exp(-((sg - 100) / 25)^2) + 0.35 * exp(-((sg - 260) / 25)^2)
  m <- ruska:::peak_metrics(rbind(one, two), sg, start_doy = 1)
  expect_equal(unname(m[, "n_peaks"]), c(1, 2))
  expect_true(is.na(m[1, "peak2"]))
  expect_equal(unname(m[2, "peak2_doy"]), 260, tolerance = 0.01)
  expect_true(m[2, "trough_doy"] > 120 && m[2, "trough_doy"] < 240)
})
