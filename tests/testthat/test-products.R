if (!file.exists(file.path(test_cube$dir, "screen.rds"))) suppressMessages(screen_cube(test_cube, max_cells = 100))
if (!file.exists(file.path(test_cube$dir, "clusters.rds"))) suppressMessages(cluster_pixels(test_cube, n_clusters = 3, n_sample = 1000))
if (!file.exists(file.path(test_cube$dir, "pixelfit.rds"))) {
  suppressMessages(cluster_priors(test_cube, max_cells = 100))
  suppressMessages(fit_pixels(test_cube, max_cells = 100))
}

test_that("colour metrics: canopy limit, amp_rel only where asked, intensity per NDVI amplitude", {
  sg <- seq(100, 300, by = 1)
  bump <- function(c0, h, w) h * exp(-((sg - c0) / w)^2)
  # yellowing peak at 240 and a higher litter "peak" at 285 after leaf fall
  cv <- rbind(0.05 + bump(240, 0.15, 10) + bump(285, 0.3, 8))
  canopy <- rbind(sg <= 265)
  m0 <- ruska:::colour_metrics(cv, sg, 1, ref = 180, min_amp = 0.01)
  m1 <- ruska:::colour_metrics(cv, sg, 1, ref = 180, min_amp = 0.01, canopy = canopy, rel = FALSE, ndvi_amp = 0.5)
  expect_equal(unname(m0[1, "peak_doy"]), 285)
  expect_equal(unname(m1[1, "peak_doy"]), 240)
  expect_true(is.na(m1[1, "amp_rel"]) && !is.na(m0[1, "amp_rel"]))
  expect_equal(unname(m1[1, "amp_norm"]), unname(m1[1, "amp"]) / 0.5)
  # canopy days from an NDVI curve: after the peak until a quarter of the way down
  ncv <- rbind(0.2 + 0.5 * exp(-((sg - 200) / 40)^2))
  cd <- ruska:::canopy_days(ncv, 0.25)
  expect_true(all(cd[sg <= 200]))
  expect_false(cd[sg == 300])
  # autumn support: distance from the colour peak to the nearest kept observation
  w <- matrix(c(1, 0, 1, 1), 1)
  cs <- ruska:::colour_support(w, c(200, 238, 250, 280), 1:4, peak_s = 240, ref_s = 210)
  expect_equal(unname(cs[1, "peak_gap"]), 10)
  expect_equal(unname(cs[1, "aut_n"]), 2)
})

test_that("phenological state and rates of curves", {
  t <- 1:200
  x <- 0.2 + 0.5 * exp(-((t - 100) / 30)^2)
  st <- ruska:::curve_state(x, rep(2020, 200), t)
  expect_equal(st$phase[100], "peak")
  expect_equal(st$phase[1], "before")
  expect_equal(st$phase[75], "green-up")
  expect_equal(st$phase[130], "senescence")
  expect_gt(st$rate[80], 0)
  expect_lt(st$rate[120], 0)
  expect_lte(abs(st$days_since_up[which.min(abs(st$stage[1:100] - 0.5))]), 1)
  expect_true(all(is.na(ruska:::curve_state(x, rep(2020, 200), t, state = FALSE)$phase)))
})

test_that("point anomalies split exactly into shared and local timing and level parts", {
  w <- terra::values(terra::rast(ruska_file(test_cube, "water.tif")))[, "water_mask"]
  cells <- which(w == 0)[c(20, 150)]
  r <- terra::rast(file.path(test_cube$dir, "baseline.tif"), lyrs = 1)
  pts <- terra::vect(terra::xyFromCell(r, cells), crs = terra::crs(r))
  ex <- extract_points(test_cube, pts, vars = c("ndvi", "psri"), step = 2, metrics = FALSE)
  cv <- ex$curves
  parts <- cv$anom_timing_shared + cv$anom_timing_local + cv$anom_level_shared + cv$anom_level_local
  expect_equal(cv$anomaly, parts, tolerance = 1e-10)
  expect_equal(cv$anomaly, cv$value - cv$typical, tolerance = 1e-10)
  expect_true(all(is.na(cv$phase[cv$var == "psri"])))
  expect_true(all(cv$phase[cv$var == "ndvi"] %in% c("before", "green-up", "peak", "senescence", "after", NA)))
  yr <- cv$season_year[1]
  d1 <- min(cv$date[cv$season_year == yr]) + 30
  per <- data.frame(point = c(1, 2), start = d1, end = d1 + 6, plot = c("a", "b"))
  sp <- summarise_periods(ex, per)
  expect_equal(nrow(sp), 4)
  expect_true(all(c("plot", "mean_value", "mean_anomaly", "mean_anom_level_local", "phase_mid", "n_obs") %in% names(sp)))
  sel <- cv$point == 1 & cv$var == "ndvi" & cv$date >= d1 & cv$date <= d1 + 6
  expect_equal(sp$mean_value[sp$point == 1 & sp$var == "ndvi"], mean(cv$value[sel]))
})

test_that("typical features hold the typical curves, metrics, between-year SDs and sensitivities", {
  tf <- typical_features(test_cube, step = 20, file = "tf_test.tif")
  nm <- names(tf)
  expect_true(all(c("ndvi_typ_up_doy", "ndvi_sd_peak", "ndvi_tau", "ndvi_b", "n_years") %in% nm))
  expect_true(any(grepl("^ndvi_d[0-9]+$", nm)))
  v <- terra::values(tf)
  expect_true(all(v[, "n_years"] >= 0 & v[, "n_years"] <= length(readRDS(file.path(test_cube$dir, "priors.rds"))$axis$years)))
  m <- terra::values(terra::rast(ruska_file(test_cube, "metrics_ndvi.tif")))
  expect_equal(v[, "ndvi_typ_peak"], m[, "typical_peak"], tolerance = 1e-6)
})

test_that("the snow-free season is the longest snow-free run", {
  s <- c(10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130)
  st <- rbind(
    c(1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 1),        # false snow-free in winter: melt (60, 70)
    c(1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1),        # two-observation summer snowfall: one season
    c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),        # glacier
    c(0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1),        # snow-free from the start
    c(1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1))        # single snow-free observation is not a run
  st2 <- ruska:::drop_ephemeral(st, s, 10)
  st2 <- ruska:::drop_snow_episodes(st2, s, 30)
  expect_equal(st2[2, 7:8], c(0, 0))
  expect_equal(st2[5, 4], 1)
  r <- ruska:::snow_free_season(st2, s)
  expect_equal(r$melt_lo, c(60, 30, 130, NA, 60))
  expect_equal(r$melt_hi, c(70, 40, NA, 10, 70))
  expect_equal(r$melt_flag, c(0, 0, 2, 1, 0))
  expect_equal(r$on_lo, c(110, 120, NA, 90, 90))
  expect_equal(r$on_hi, c(120, 130, NA, 100, 100))
  expect_equal(r$on_flag, c(0, 0, 1, 0, 0))
})

test_that("snow_dates() recovers the simulated melt-out", {
  sn <- snow_dates(test_cube, file = "snow_test.tif")
  v <- terra::values(sn)
  ax <- readRDS(file.path(test_cube$dir, "priors.rds"))$axis
  p <- test_truth$pixels
  for (yr in intersect(ax$years, test_truth$years$year)) {
    tm <- ruska:::sim_timing(p, yr, test_truth$years, test_truth$timing)
    ok <- v[, paste0(yr, "_melt_flag")] %in% 0 & p$type != "lake"
    if (sum(ok) < 20) next
    e <- v[ok, paste0(yr, "_melt_doy")] - tm$melt[ok]
    expect_lt(sqrt(mean(e^2)), 6)
    expect_gt(mean(tm$melt[ok] >= v[ok, paste0(yr, "_melt_lo")] - 4 & tm$melt[ok] <= v[ok, paste0(yr, "_melt_hi")] + 4), 0.9)
  }
  file.copy(ruska_file(test_cube, "snow_test.tif"), file.path(ruska_dirs(test_cube)$results, "snow.tif"), overwrite = TRUE)
  ex <- extract_points(test_cube, terra::vect(terra::xyFromCell(terra::rast(file.path(test_cube$dir, "SCL.tif"), lyrs = 1), 100),
                                              crs = terra::crs(terra::rast(file.path(test_cube$dir, "SCL.tif"), lyrs = 1))),
                       vars = "ndvi", metrics = FALSE, obs = FALSE)
  expect_true(all(c("melt_doy", "melt_lo", "melt_hi", "melt_flag") %in% names(ex$snow)))
})

test_that("colour_summary() gives balance layers and per-year summaries", {
  cs <- colour_summary(test_cube, file = "colour_test.tif")
  expect_true(all(c("season_year", "cluster", "reliable", "balance", "red_onset", "yellow_intensity") %in% names(cs)))
  expect_true(all(cs$reliable >= 0 & cs$reliable <= 1))
  r <- terra::rast(ruska_file(test_cube, "colour_test.tif"))
  expect_true("typical_balance" %in% names(r))
  # red heath vs yellow birch on the synthetic site
  tb <- terra::values(r[["typical_balance"]])[, 1]
  p <- test_truth$pixels
  expect_gt(stats::median(tb[p$type == "heath"], na.rm = TRUE), stats::median(tb[p$type == "birch_forest"], na.rm = TRUE))
})
