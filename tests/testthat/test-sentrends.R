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
