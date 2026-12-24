test_that("sen_rows gives the Theil-Sen slope per decade and resists outlying years", {
  yrs <- 2001:2020
  y <- rbind(0.3 + 0.002 * (yrs - 2001), 0.3 + 0.002 * (yrs - 2001), rep(0.5, 20))
  y[2, 10:11] <- 0.1                       # two event years
  y[3, 5] <- NA
  s <- ruska:::sen_rows(y, yrs, min_years = 10)
  expect_equal(s[1, 1], 0.02, tolerance = 1e-8)
  expect_equal(s[2, 1], 0.02, tolerance = 1e-8)
  expect_equal(s[3, 1], 0)
  expect_true(s[1, 4] > 5)
  expect_equal(s[3, 5], 19)
  expect_true(s[1, 2] <= s[1, 1] && s[1, 3] >= s[1, 1])
})

test_that("runs of good and bad years widen the trend errors", {
  set.seed(4)
  yrs <- 1985:2024
  ar <- function(rho) {
    e <- matrix(stats::rnorm(150 * length(yrs)), 150)
    for (j in 2:ncol(e)) e[, j] <- rho * e[, j - 1] + sqrt(1 - rho^2) * e[, j]
    e
  }
  y <- 0.5 + 0.02 * ar(0.4) + outer(rep(1, 150), 0.001 * (yrs - 1985))
  y[sample(length(y), 600)] <- NA                                    # years without enough observations
  r <- ruska:::pooled_ac1(ruska:::detrended_years(y, yrs))
  expect_true(r > 0.3 && r < 0.5)
  expect_lt(ruska:::pooled_ac1(ruska:::detrended_years(0.5 + 0.02 * ar(0), yrs)), 0.08)
  expect_equal(ruska:::pooled_ac1(matrix(1:2, 1)), 0)                # too short to tell
  expect_equal(ruska:::ac_inflation(0), 1)
  a <- ruska:::sen_rows(y, yrs, 10)
  b <- ruska:::sen_rows(y, yrs, 10, ac = r)
  expect_equal(a[, 1], b[, 1])
  expect_true(all(b[, 3] - b[, 2] >= a[, 3] - a[, 2]))
  expect_equal(b[, 4], a[, 4] / ruska:::ac_inflation(r))
})
