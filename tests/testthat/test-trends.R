test_that("fit_trends() recovers simulated timing and greenness trends on a sparse multi-sensor record", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_trend")
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 20, ncol = 20, years = 2005:2020, revisit = 6, seed = 5,
    sats = "auto", sensor_gain = list(LE07 = c(B08 = 0.96)),
    keep = function(y) ifelse(y < 2011, 0.4, 1),
    trends = list(gmax = c(0.06, 0.02), spring = c(-5, 1), autumn = c(3, 1)), drought_year = 2012))
  cube <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cube))
  suppressMessages(cluster_pixels(cube, n_clusters = 3, min_kept = 5))
  # simulated sensors have no real-world differences: the wide literature prior
  suppressMessages(sensor_offsets(cube, priors = sensor_priors(source = "literature")))
  suppressMessages(cluster_priors(cube))
  expect_true(file.exists(file.path(cube$dir, "sensors.rds")))
  # the landscape's shifts come from the profile of the objective: a standard error for every shift, those
  # above max_shift_se undetermined, and the determined ones close to the simulated shifts
  pr <- readRDS(file.path(cube$dir, "priors.rds"))
  yrs <- pr$axis$years
  expect_equal(dim(pr$shift_se), c(length(yrs), 2L))
  det <- pr$determined$ndvi[1, , ]
  expect_true(all(pr$shift_se[det] <= rep(pr$shift_limit, each = length(yrs))[det]))
  expect_true(all(pr$shift_limit >= pr$settings$max_shift_se))
  expect_gt(sum(det[, 1]), 8)
  # springs known in the last years only: the prior of the slope holds the timing trend and its error
  few <- pr
  few$determined$ndvi[, yrs < max(yrs) - 4, ] <- FALSE
  sg <- seq(pr$axis$window[1], pr$axis$window[2], by = 5)
  ct <- ruska:::cluster_trends(few, "ndvi", mean(range(yrs)), sg)
  expect_true(all(ct[, c("sp_se", "au_se")] <= pr$settings$trend_sd))
  few$settings$trend_sd <- Inf
  ct0 <- ruska:::cluster_trends(few, "ndvi", mean(range(yrs)), sg)
  expect_gt(ct0[1, "sp_se"], ct[1, "sp_se"])
  expect_equal(ct0[, "amp"], ct[, "amp"])
  true_sp <- colMeans(tr$timing$spring)[match(yrs, tr$years$year)]
  err <- (pr$timing$ndvi[1, , 1] - true_sp)[det[, 1]]
  expect_lt(sqrt(mean((err - mean(err))^2)), 4)
  suppressMessages(fit_trends(cube, vars = "ndvi", n_draws = 10))
  v <- terra::values(terra::rast(ruska_file(cube, "trend_ndvi.tif")))
  expect_equal(colnames(v), ruska:::trend_layer_names())
  px <- tr$pixels
  tt <- (tr$years$year - mean(range(tr$years$year))) / 10
  slope <- function(M) apply(M, 1, function(y) stats::coef(stats::lm(y ~ tt))[2])
  real_sp <- slope(tr$timing$spring)
  real_au <- slope(tr$timing$autumn)
  ok <- px$type %in% c("heath", "meadow", "birch_forest") & !is.na(v[, "spring_shift_trend"])
  expect_gt(sum(ok), 100)
  # the trend model itself is biased by ~1.9 d / decade here (no sensor differences, no correction: +1.9);
  # see dev/history.md
  expect_lt(abs(mean(v[ok, "spring_shift_trend"]) - mean(real_sp[ok])), 2.5)
  expect_lt(abs(mean(v[ok, "autumn_shift_trend"]) - mean(real_au[ok])), 2)
  expect_gt(mean(v[ok, "amplitude_rel_trend"]), 0.02)
  expect_gt(mean(v[ok, "peak_trend"]), 0)
  expect_gt(mean(v[ok, "season_length_trend"]), 0)
  expect_true(all(v[ok, "spring_shift_trend_se"] > 0))
  tr_rds <- readRDS(ruska_file(cube, "trends.rds"))
  expect_false(tr_rds$cluster_trend)
  expect_true(all(unlist(tr_rds$prior_sd$ndvi) > 0))
  # landscape trends: the mean of the pixel trends, an SE with the shared errors (at least as large as the
  # pixel SEs' typical size divided by sqrt(n) and no larger than the typical pixel SE)
  lt <- tr_rds$landscape
  expect_true(all(c("var", "metric", "trend", "se", "se_sensor", "z", "n") %in% names(lt)))
  pk <- lt[lt$metric == "peak", ]
  expect_equal(pk$trend, mean(v[is.finite(v[, "peak_trend"]), "peak_trend"]), tolerance = 1e-6)
  expect_gt(pk$se, stats::median(v[, "peak_trend_se"], na.rm = TRUE) / sqrt(pk$n))
  expect_lt(pk$se, 1.5 * stats::median(v[, "peak_trend_se"], na.rm = TRUE))
  expect_true(all(lt$se_sensor <= lt$se * 1.5 + 1e-9))
  expect_true(all(c("early_years", "reliable") %in% names(lt)))
  expect_true(all(lt$reliable[lt$metric %in% c("mean", "integral")]))
  expect_true(all(c("early", "late", "period") %in% names(tr_rds$timing_support)))
  # diagnostics against the single-sensor record
  dg <- suppressMessages(trend_diagnostics(cube, min_obs = 5))
  expect_s3_class(dg, "ruska_trend_diagnostics")
  expect_true("harmonised" %in% dg$ndvi$eras$series)
  expect_true(all(c("offset", "se", "z") %in% names(dg$ndvi$residual)))
  expect_true(file.exists(ruska_file(cube, "trend_diagnostics.json")))
  expect_true(nzchar(paste(readLines(ruska_file(cube, "trend_diagnostics.json")), collapse = "")))
  # a shorter trend period: finite estimates, wider standard errors. One of the pilot rows has no observation at all, like
  # a row of sea or the edge of the images
  local({
    block_data <- ruska:::pm_block_data
    testthat::local_mocked_bindings(pm_block_data = function(cube, row, nrows, ...) {
      d <- block_data(cube, row, nrows, ...)
      if (nrows == 1 && row == 10) list(cols = integer(0), npix = d$npix, cl = d$cl, bv = d$bv, static = d$static) else d
    }, .package = "ruska")
    suppressMessages(fit_trends(cube, vars = "ndvi", n_draws = 6, year_range = c(2011, 2020)))
  })
  v2 <- terra::values(terra::rast(ruska_file(cube, "trend_ndvi.tif")))
  expect_gt(mean(is.finite(v2[ok, "peak_trend"])), 0.9)
  expect_gt(stats::median(v2[ok, "peak_trend_se"], na.rm = TRUE), stats::median(v[ok, "peak_trend_se"]))
  # within-era trends: one sensor's observations, its own years
  suppressMessages(fit_era_trends(cube, eras = list(ETM = c("ETM", "ETMd"), OLI = "OLI"), min_years = 5,
                                  vars = "ndvi", n_draws = 6))
  eo <- readRDS(ruska_file(cube, "trends_era_OLI.rds"))
  expect_equal(eo$sensors_used, "OLI")
  expect_gte(eo$year_range[1], 2013)
  ve <- terra::values(terra::rast(ruska_file(cube, "trend_ndvi_era_OLI.tif")))
  expect_gt(mean(is.finite(ve[ok, "peak_trend"])), 0.9)
  expect_gt(mean(ve[ok, "peak_trend"]), 0)
  # main era maps: key metrics per era with their years, and the landscape table with periods
  em <- terra::rast(ruska_file(cube, "trend_ndvi_eras.tif"))
  expect_true(all(c("OLI_mean_trend", "OLI_integral_trend", "OLI_peak_trend_se", "ETM_peak_trend",
                    "OLI_first_year", "ETM_last_year") %in% names(em)))
  expect_true(grepl("results", terra::sources(em)))
  et <- read.csv(file.path(ruska_dirs(cube)$summary, "era_trends.csv"))
  expect_true(all(c("ETM", "OLI") %in% et$era))
  expect_true(all(is.finite(et$period_start)))
  expect_gte(min(et$period_start[et$era == "OLI"]), 2013)
  # sensitivity to the harmonisation on a pixel subset: nothing of the main run overwritten
  m0 <- file.info(ruska_file(cube, "trend_ndvi.tif"))$mtime
  sens <- suppressMessages(trend_sensitivity(cube, pixels = 100, prior_pixels = 400))
  expect_true(all(c("main", "variant", "diff", "r") %in% names(sens)))
  expect_equal(file.info(ruska_file(cube, "trend_ndvi.tif"))$mtime, m0)
  vs <- terra::values(terra::rast(ruska_file(cube, "trend_ndvi_global.tif")))
  expect_gt(mean(is.na(vs[, "peak_trend"])), 0.5)                     # only the sampled rows
  expect_gt(sum(is.finite(vs[, "peak_trend"])), 40)
  # the trend period from the amount of data, and the deliberate failure when it is too short
  tp <- suppressMessages(trend_period(cube))
  expect_true(tp$ok)
  expect_true(all(c("season_year", "views", "observed", "in_period") %in% names(tp$years)))
  expect_true(file.exists(file.path(ruska_dirs(cube)$summary, "trend_period.csv")))
  nt <- suppressMessages(fit_trends(cube, vars = "ndvi", period = list(min_years = 30)))
  expect_s3_class(nt, "ruska_no_trends")
  expect_match(nt$reason, "no trends")
  expect_false(file.exists(ruska_file(cube, "trend_ndvi.tif")))
  lt0 <- read.csv(file.path(ruska_dirs(cube)$summary, "landscape_trends.csv"))
  expect_match(lt0$note[1], "too short")
  expect_length(suppressMessages(fit_era_trends(cube, period = list(min_years = 30))), 0)
})

test_that("non-timing indices take the timing variable's information for their cluster trends", {
  pri <- list(settings = list(timing_vars = "ndvi"),
              info = list(ndvi = array(1, c(2, 3, 2)), nirv = array(0, c(2, 3, 2))))
  expect_equal(ruska:::timing_info_var(pri, "nirv"), "ndvi")
  expect_equal(ruska:::timing_info_var(pri, "ndvi"), "ndvi")
})

test_that("offsets that rest on another sensor's offset share its error", {
  cc <- data.frame(sensor = c("ETM", "ETMd", "TM", "TM0"), offset_parent = c(NA, NA, NA, "TM"),
                   offset_extra_sd = c(NA, NA, NA, 0.004))
  h <- rbind(c(-0.2, 0.1, -0.15, -0.05), c(-0.1, 0.05, -0.2, 0))
  sd <- c(0.008, 0.02, 0.010, 0.0108)
  p <- ruska:::independent_offset_errors(h, sd, cc)
  # the same variance as with the errors' joint covariance: TM = ETM+ and a part of its own, early TM = TM and its own
  L <- rbind(ETM = c(0.008, 0, 0, 0), ETMd = c(0, 0.02, 0, 0), TM = c(0.008, 0, 0.006, 0), TM0 = c(0.008, 0, 0.006, 0.004))
  expect_equal(as.numeric(p$h^2 %*% p$sd^2), diag(h %*% L %*% t(L) %*% t(h)))
  expect_gt(as.numeric(p$h[1, ]^2 %*% p$sd^2), as.numeric(h[1, ]^2 %*% sd^2))
  # without ETM+ (or with a single sensor) nothing is shared
  one <- ruska:::independent_offset_errors(h[, 3, drop = FALSE], sd[3], cc[3, ])
  expect_equal(one, list(h = h[, 3, drop = FALSE], sd = sd[3]))
})

test_that("detrended priors remove each cluster's linear timing trend", {
  yrs <- 2001:2010
  D <- array(0, c(2, length(yrs), 2))
  tt <- (yrs - 2005.5) / 10
  D[1, , 1] <- 2 + -3 * tt
  D[2, , 1] <- -4 * tt + c(1, -1)
  D[, , 2] <- 1.5 * rep(tt, each = 2)
  pri <- list(axis = list(years = yrs), timing = list(ndvi = D))
  ct <- cbind(sp = c(-3, -4), sp_se = 0, au = c(1.5, 1.5), au_se = 0, amp = 0, amp_se = 0)
  out <- ruska:::detrend_priors(pri, list(ndvi = ct), 2005.5)$timing$ndvi
  expect_equal(out[1, , 1], rep(2, length(yrs)))
  # what is left is the alternating part's own slope
  expect_equal(unname(stats::coef(stats::lm(out[2, , 1] ~ tt))[2]),
               unname(stats::coef(stats::lm(rep(c(1, -1), 5) ~ tt))[2]))
  expect_equal(out[, , 2], matrix(0, 2, length(yrs)))
  m0 <- ruska:::landscape_mean0(ct, amp = TRUE)
  expect_equal(unname(m0[c("sp", "au")]), c(-3, 1.5))
})

test_that("the EM step of the trend prior widths recovers the between-pixel spread", {
  set.seed(1)
  n <- 4000
  true <- stats::rnorm(n, -2, 3)
  v <- rep(1, n)
  b_hat <- true + stats::rnorm(n, 0, 1)
  # posterior under a flat prior: the estimates themselves, variance 1
  pm <- cbind(b_sp = b_hat, b_au = 0, b_amp = 0, b_lev = 0, v_sp = v, v_au = 1, v_amp = 1e-4, v_lev = 1e-6,
              s2 = 1, ok_t = 1, ok_l = 1)
  up <- ruska:::trend_em_update(pm, sd_now = c(sp = 30, au = 30, amp = 1, lev = 0.02), amp = TRUE)
  expect_equal(up$mean[["sp"]], -2, tolerance = 0.15)
  # one EM step from a flat prior: sqrt(var(b_hat) + v) = sqrt(9 + 1 + 1); further steps shrink it towards 3
  expect_gt(up$sd_eff[["sp"]], 3)
  expect_lt(up$sd_eff[["sp"]], 3.5)
})

test_that("to_json writes nested lists and data frames", {
  j <- ruska:::to_json(list(a = 1.5, b = "x\"y", c = data.frame(u = 1:2, w = c(NA, TRUE)), d = c(p = 0.1)))
  expect_match(j, "\"a\": 1.5")
  expect_match(j, "\"b\": \"x\\\\\"y\"")
  expect_match(j, "\\{\"u\": 1, \"w\": null\\}")
  expect_match(j, "\"d\": \\{\"p\": 0.1\\}")
})

test_that("timing that jumps between years is left out, and landscape timing needs most pixels", {
  years <- 2001:2010
  nm <- ruska:::metric_layer_names("ndvi", years, TRUE)
  m <- matrix(1, 2, length(nm))
  colnames(m) <- nm
  m[, paste0(years, "_up_doy")] <- rbind(150 + c(-5, 3, 0, 4, -2, 6, -3, 1, 2, -4),       # repeats
                                         c(40, 200, 120, 300, 90, 250, 60, 180, 330, 20))  # jumps
  m[, "typical_up_doy"] <- 150
  nh <- list(spring = matrix(10, 2, 10), autumn = matrix(10, 2, 10))
  q <- ruska:::qc_timing(m, NULL, "ndvi", years, amp_typ = c(1, 1), rsd = c(0.01, 0.01), n_half = nh,
                         settings = list(), start_doy = 1)
  expect_true(all(is.finite(q$m[1, paste0(years, "_up_doy")])))
  expect_true(all(is.na(q$m[2, c(paste0(years, "_up_doy"), paste0(years, "_spring_shift"), "typical_up_doy")])))
  expect_true(all(is.finite(q$m[2, paste0(years, "_mean")])))
  # across the new year (season days): 360 and 5 are 10 days apart, not 355
  m2 <- m[1, , drop = FALSE]
  m2[, paste0(years, "_up_doy")] <- c(360, 5, 358, 2, 362, 8, 355, 1, 364, 3)
  q2 <- ruska:::qc_timing(m2, NULL, "ndvi", years, 1, 0.01, list(spring = matrix(10, 1, 10), autumn = matrix(10, 1, 10)),
                          list(), start_doy = 200)
  expect_true(all(is.finite(q2$m[1, paste0(years, "_up_doy")])))
  tab <- data.frame(var = "ndvi", metric = c("mean", "up_doy", "spring_shift"), trend = 1, se = 1, z = 1,
                    n = c(100, 60, 60), reliable = TRUE)
  ta <- ruska:::timing_applicability(tab)
  expect_true(all(is.na(ta$trend[2:3])))
  expect_match(ta$note[2], "not applicable")
  expect_equal(ta$trend[1], 1)
})

test_that("a line through a few recent years is not extended over the whole record", {
  yrs <- 1985:2026
  y <- rep(0, length(yrs))
  known <- yrs >= 2021
  y[known] <- c(-5, -3, 0, 1, 4, 5)                       # by chance 2 days later every year
  expect_lt(ruska:::timing_line(y, known, yrs, trend_sd = Inf)[1], -50)
  expect_gt(ruska:::timing_line(y, known, yrs, trend_sd = 5)[1], -20)
  # many known years: close to the least-squares line
  set.seed(1)
  y2 <- -4 * (yrs - 2005) / 10 + stats::rnorm(length(yrs), 0, 5)
  b <- unname(stats::coef(stats::lm(y2 ~ yrs))[2])
  l2 <- ruska:::timing_line(y2, rep(TRUE, length(yrs)), yrs, trend_sd = 5)
  expect_equal(diff(l2)[1] / b, 1, tolerance = 0.1)
  expect_equal(mean(l2), mean(y2))
  # fewer than four known years: no line
  expect_equal(ruska:::timing_line(y, yrs > 2023, yrs, trend_sd = 5), rep(0, length(yrs)))
})

test_that("shift_limit() follows the real spread of the shifts between years", {
  set.seed(1)
  se <- matrix(rep(c(3, 6), each = 40), 40)
  # springs that differ by 12 days, autumns that differ by their errors only
  best <- cbind(rnorm(40, 0, 12) + rnorm(40, 0, 3), rnorm(40, 0, 6))
  lim <- ruska:::shift_limit(best, se, 7)
  expect_true(lim[1] > 9 && lim[1] < 16)
  expect_equal(lim[2], 7)
  # too few years: the given limit
  expect_equal(ruska:::shift_limit(best[1:5, ], se[1:5, ], 7), c(7, 7))
})

test_that("apply_profile() centres the landscape's shifts and moves the clusters with them", {
  D <- array(0, c(3, 6, 2))
  D[1, , 1] <- c(1, 2, 3, 4, 5, 6)
  D[2, , 1] <- D[1, , 1] + 2
  D[3, , 1] <- D[1, , 1] - 1
  best <- cbind(c(4, 8, NA, 0, -4, 2), rep(NA_real_, 6))
  det <- cbind(c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE), rep(FALSE, 6))
  line <- function(y, ok) rep(if (any(ok)) mean(y[ok]) else 0, length(y))
  up <- ruska:::apply_profile(D, best, det, line)
  # centred over the determined season-years; the undetermined one on the line, clusters at the landscape
  expect_equal(up$D[1, , 1], c(2, 6, 0, -2, -6, 0))
  expect_equal(up$line[, 1], rep(0, 6))
  expect_equal(up$D[2, det[, 1], 1], up$D[1, det[, 1], 1] + 2)
  expect_equal(up$D[, 3, 1], rep(0, 3))
  expect_equal(up$D[, , 2], matrix(0, 3, 6))
})
