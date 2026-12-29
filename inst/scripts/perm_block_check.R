# False-positive rate of the permutation p of climate_response() when greenness and weather come in
# runs of years (review of 2026-12-30). No climate signal: y and six weather series are independent
# AR(1) series around a common trend; the package's own candidate models, blocked cross-validation
# and selection are used. Result of the review's run of this design (150 series per case, 49 permutations,
# share with p <= 0.06; the shares vary by about 0.02 between runs):
#   single-year permutations: 0.073 (no autocorrelation), 0.087 (0.35 / 0.3), 0.153 (0.5 / 0.5)
#   blocks of four years:     0.060 (0.5 / 0.5)
# About 4 minutes on one core.
library(ruska)
ar1 <- function(n, rho) as.numeric(stats::filter(rnorm(n + 30), rho, method = "recursive"))[31:(n + 30)] * sqrt(1 - rho^2)
one <- function(n = 37, rho_y = 0.35, rho_x = 0.3, n_perm = 49, perm_block = 1) {
  years <- 1990:(1989 + n); t <- (years - mean(years)) / 10
  y <- ar1(n, rho_y) + 0.3 * t
  X <- sapply(1:6, function(k) ar1(n, rho_x) + 0.3 * t)
  colnames(X) <- c("melt", "t_summer", "t_summer_prev", "winter_thaw", "winter_rain", "vpd")
  cands <- ruska:::candidate_sets(list(base = c("melt", "t_summer"), lag = "t_summer_prev",
                                       winter = c("winter_thaw", "winter_rain"), moisture = "vpd"))
  res <- ruska:::landscape_select(y, X, t, years, cands, 3, 10)
  perm <- ruska:::perm_skill(y, X, t, years, cands, 3, n_perm, sample.int(1e6, 1), perm_block)
  (1 + sum(perm >= max(res$skill))) / (1 + n_perm)
}
rate <- function(nsim, rho_y, rho_x, perm_block = 1) {
  p <- vapply(seq_len(nsim), function(i) one(rho_y = rho_y, rho_x = rho_x, perm_block = perm_block), 0)
  c(n = nsim, p_le_0.06 = mean(p <= 0.06), p_le_0.10 = mean(p <= 0.10))
}
set.seed(21)
print(round(rbind(none = rate(150, 0, 0), ac_035_03 = rate(150, 0.35, 0.3), ac_05_05 = rate(150, 0.5, 0.5),
                  ac_05_05_blocks = rate(150, 0.5, 0.5, 4)), 3))
