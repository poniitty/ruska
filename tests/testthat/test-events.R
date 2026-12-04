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

test_that("peak_metrics counts peaks and gives two seasons split at the typical trough", {
  sg <- seq(1, 361, by = 2)
  one <- 0.2 + 0.5 * exp(-((sg - 180) / 40)^2)
  two <- 0.2 + 0.5 * exp(-((sg - 100) / 25)^2) + 0.35 * exp(-((sg - 260) / 25)^2)
  merged <- 0.2 + 0.5 * exp(-((sg - 150) / 25)^2) + 0.45 * exp(-((sg - 210) / 25)^2)
  spl <- ruska:::season_split(rbind(one, two))
  expect_true(is.na(spl[1]))
  expect_true(sg[spl[2]] > 140 && sg[spl[2]] < 230)
  m <- ruska:::peak_metrics(rbind(one, two, merged), sg, start_doy = 1, split = c(spl, spl[2]))
  expect_equal(unname(m[1:2, "n_peaks"]), c(1, 2))
  expect_true(is.na(m[1, "s2_peak"]))
  expect_equal(unname(m[1, c("s1_up_doy", "s1_peak_doy", "s1_down_doy")]),
               c(180 - 40 * sqrt(log(2)), 180, 180 + 40 * sqrt(log(2))), tolerance = 0.02)
  expect_equal(unname(m[2, c("s1_peak_doy", "s2_peak_doy")]), c(100, 260), tolerance = 0.01)
  expect_equal(unname(m[2, "s1_up_doy"]), 100 - 25 * sqrt(log(2)), tolerance = 0.03)
  expect_equal(unname(m[2, "s2_down_doy"]), 260 + 25 * sqrt(log(2)), tolerance = 0.03)
  expect_true(m[2, "s1_down_doy"] < m[2, "trough_doy"] && m[2, "trough_doy"] < m[2, "s2_up_doy"])
  # a year whose seasons merge still gets both parts, split where the pixel's seasons usually part
  expect_true(all(is.finite(m[3, c("s1_peak", "s2_peak", "s1_mean", "s2_mean")])))
  expect_true(m[3, "s1_peak_doy"] <= sg[spl[2]] && m[3, "s2_peak_doy"] >= sg[spl[2]])
})
