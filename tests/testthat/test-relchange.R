test_that("the relative-change smoother separates persistent steps from one-year episodes", {
  set.seed(3)
  np <- 300
  ny <- 20
  n <- matrix(rpois(np * ny, 10) + 1, np, ny)
  s <- rep(0.03, np)
  m <- matrix(rnorm(np * ny, 0, s / sqrt(n)), np, ny)
  step <- 1:60
  epi <- 61:120
  m[step, 11:ny] <- m[step, 11:ny] + 0.05
  m[epi, 8] <- m[epi, 8] - 0.05
  an <- list(m = m, n = n, s = s)
  nz <- ruska:::rc_noise(an, 4)
  expect_true(all(is.finite(nz)))
  sm <- ruska:::rc_smooth(m, n, s, tau = 0.005, eta = 0.002, nu = 4)
  o <- ruska:::rc_outputs(sm, an, matrix(0.5, np, 2), 2001:2020,
                          data.frame(from = c(2001, 2011), to = c(2010, 2020), label = c("a", "b")))
  L <- o$L
  # steps: found at their year and as a period change; episodes: found at their year, no period change
  expect_gt(mean(L[step, "break_year"] == 2011), 0.8)
  expect_gt(mean(abs(L[step, "break_z"]) > 3), 0.8)
  expect_gt(mean(L[epi, "episode_year"] == 2008), 0.9)
  expect_gt(mean(abs(L[epi, "episode_z"]) > 3), 0.8)
  expect_lt(mean(abs(L[epi, "break_z"]) > 3), 0.1)
  expect_gt(mean(L[step, "change_total"]), 0.04)
  expect_lt(abs(mean(L[epi, "change_total"])), 0.01)
  stable <- 121:np
  expect_lt(mean(abs(L[stable, "break_z"]) > 3), 0.05)
  expect_lt(mean(abs(L[stable, "change_total_z"]) > 2), 0.1)
})
