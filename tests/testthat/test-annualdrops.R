test_that("annual_drops() maps a planted defoliation and little else", {
  skip_on_cran()
  b <- file.path(tempdir(), "ruska_test_drops")
  unlink(b, recursive = TRUE)
  tr <- suppressMessages(simulate_landsat_site(b, nrow = 24, ncol = 24, years = 2007:2018, revisit = 6, seed = 3,
    sats = "auto", defoliation = list(year = 2013, doy = 190, share = 0.4)))
  cube <- suppressMessages(build_cube("synthetic_ls", b))
  suppressMessages(screen_cube(cube))
  suppressMessages(cluster_pixels(cube, n_clusters = 3, min_kept = 5))
  suppressMessages(sensor_offsets(cube, priors = sensor_priors(source = "literature")))
  suppressMessages(cluster_priors(cube))
  suppressMessages(fit_pixels(cube, n_draws = 5))
  expect_error(annual_drops(cube), "relative_change")
  suppressMessages(relative_change(cube, vars = "ndvi"))
  cl <- terra::values(terra::rast(ruska_file(cube, "class.tif")))[, 1]
  ev <- tr$timing$events$cell
  ev <- ev[cl[ev] > 0]
  other <- setdiff(which(cl > 0), ev)
  expect_gt(length(ev), 10)
  for (src in c("relchange", "anomaly", "abrupt")) {
    tab <- suppressMessages(annual_drops(cube, source = src))
    expect_true(all(c("season_year", "n_tested", "n_drop", "share", "area_ha", "median_drop") %in% names(tab)))
    m <- terra::values(terra::rast(ruska_file(cube, paste0("drops_", src, "_ndvi.tif"))))
    expect_equal(colnames(m), as.character(tab$season_year))
    hit <- is.finite(m) & m < 0
    # no false alarms outside the patch in the event year
    expect_lt(mean(hit[other, "2013"]), 0.01)
    if (src == "relchange") {
      expect_gt(mean(hit[ev, "2013"]), 0.3)
      # the simulated drought of 2012 lowers heath and meadow, not birch: a real relative drop
      ty <- tr$pixels$type
      expect_gt(mean(hit[ty %in% c("heath", "meadow"), "2012"]), 0.5)
      expect_lt(mean(hit[ty == "birch_forest", "2012"]), 0.05)
      # other years rare
      expect_lt(mean(tab$share[!tab$season_year %in% 2012:2013], na.rm = TRUE), 0.01)
      expect_true(all(m[hit] <= -0.03))
    }
    expect_true(file.exists(file.path(ruska_dirs(cube)$summary, paste0("drop_area_", src, "_ndvi.csv"))))
  }
  expect_true(file.exists(file.path(ruska_dirs(cube)$figures, "drop_area_relchange_ndvi.png")))
  # spatial pooling: pixel-years below min_obs judged with their neighbours; without it they stay untested
  tab <- suppressMessages(annual_drops(cube, min_obs = 6, plot = FALSE))
  tab0 <- suppressMessages(annual_drops(cube, min_obs = 6, spatial = FALSE, plot = FALSE))
  expect_true(all(c("area_ha_pooled", "n_pooled") %in% names(tab)))
  expect_gt(sum(tab$n_tested), sum(tab0$n_tested))
  bs <- terra::values(terra::rast(ruska_file(cube, "drops_relchange_ndvi_basis.tif")))
  expect_true(all(bs[is.finite(bs)] %in% 0:2))
  m <- terra::values(terra::rast(ruska_file(cube, "drops_relchange_ndvi.tif")))
  hit <- is.finite(m) & m < 0
  # pooled pixels are not flagged more often than own ones outside the event and drought years
  q <- !colnames(m) %in% c("2012", "2013")
  expect_lt(mean(hit[, q][bs[, q] %in% 1:2]), 0.01)
  # event_trends(): the trend split into a background trend and the events' effect
  suppressMessages(annual_drops(cube, plot = FALSE))
  et <- suppressMessages(event_trends(cube, year_range = c(2007, 2018)))
  expect_true(all(c("level", "trend_all", "trend_background", "event_effect", "event_share",
                    "share_px_with_events") %in% names(et)))
  expect_equal(et$level[1], "landscape")
  e <- terra::values(terra::rast(ruska_file(cube, "event_trends_ndvi.tif")))
  expect_true(all(c("trend_all", "trend_background", "event_effect", "event_effect_se", "n_event_years") %in% colnames(e)))
  expect_gt(mean(e[ev, "n_event_years"] > 0, na.rm = TRUE), 0.3)
  # pixels without events: background = observed trend, effect 0
  no <- which(is.finite(e[, "trend_all"]) & e[, "n_excluded"] == 0)
  expect_equal(e[no, "event_effect"], rep(0, length(no)))
  expect_equal(e[no, "trend_background"], e[no, "trend_all"])
  expect_equal(et$trend_all[1], et$trend_background[1] + et$event_effect[1], tolerance = 1e-3)
  # pixels outside the patch: hardly any effect
  expect_lt(abs(mean(e[other, "event_effect"], na.rm = TRUE)), 0.005)
})
