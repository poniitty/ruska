test_that("the cyclic basis is a periodic partition of unity", {
  X <- cyclic_basis(c(0, 100.5, 200, 365.25), k = 12)
  expect_equal(rowSums(X), rep(1, 4))
  expect_equal(X[1, ], X[4, ])                       # day 0 and day 365.25 are the same point
  expect_true(all(rowSums(cyclic_basis(1:365, 36) > 0) <= 4))   # local support
})

test_that("the batched Cholesky solver agrees with solve()", {
  set.seed(1)
  n <- 50; p <- 5
  A <- array(0, c(n, p, p))
  for (i in 1:n) A[i, , ] <- crossprod(matrix(rnorm(2 * p * p), 2 * p))
  b <- matrix(rnorm(n * p), n)
  x <- ruska:::chol_solve_many(ruska:::chol_many(A), b)
  for (i in c(1, 25, 50)) expect_equal(x[i, ], solve(A[i, , ], b[i, ]), tolerance = 1e-8)
})

test_that("robust baselines follow the seasonal curve and ignore outliers", {
  set.seed(2)
  doy <- sort(sample(150:280, 150, TRUE))
  f <- 0.2 + 0.5 * plogis((doy - 170) / 5) * (1 - plogis((doy - 250) / 5))
  Y <- rbind(f + rnorm(150, 0, 0.02), f + rnorm(150, 0, 0.02))
  bad <- c(10, 40, 80, 120)
  Y[2, bad] <- Y[2, bad] - 0.35                         # second pixel: contaminated
  fit <- fit_baseline(list(ndvi = Y), matrix(1, 2, 150), doy)
  pr <- predict_baseline(fit$coef$ndvi, doy)
  expect_lt(sqrt(mean((pr[1, ] - f)^2)), 0.015)
  expect_lt(sqrt(mean((pr[2, ] - f)^2)), 0.015)
  expect_true(all(fit$w[2, bad] < 0.1))
  expect_gt(mean(fit$w[2, -bad]), 0.85)
  expect_equal(unname(fit$scale[, "ndvi"]), c(0.02, 0.02), tolerance = 0.3)
})

test_that("baselines bridge long gaps without overshooting", {
  set.seed(4)
  doy <- NULL; y <- NULL
  for (yr in 1:8) {
    d <- sort(sample(160:270, 15))
    doy <- c(doy, d)
    y <- c(y, 0.15 + 0.6 * plogis((d - 172) / 3) * (1 - plogis((d - 250) / 4)) + rnorm(15, 0, 0.02))
  }
  fit <- fit_baseline(list(ndvi = matrix(y, 1)), matrix(1, 1, length(y)), doy)
  pr <- predict_baseline(fit$coef$ndvi, c(1:140, 300:365))
  expect_true(all(pr > -0.1 & pr < 0.8))
  expect_false(is.na(fit$gap_start))
  expect_true(ruska:::in_gap(30, fit$gap_start, fit$gap_end))
  expect_false(ruska:::in_gap(200, fit$gap_start, fit$gap_end))
})

test_that("the unobserved season is found, also over the turn of the year", {
  g <- ruska:::season_gap(rbind(rep(TRUE, 3), rep(TRUE, 3)), c(160, 200, 240))
  expect_equal(g$start[1], 241)
  expect_equal(g$end[1], 155)
  g2 <- ruska:::season_gap(matrix(TRUE, 1, 6), c(280, 320, 360, 15, 60, 110))
  expect_true(ruska:::in_gap(200, g2$start, g2$end))
  expect_false(ruska:::in_gap(10, g2$start, g2$end))
})
