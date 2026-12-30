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
      # rises by the same rule: rarer than the drops of the event year
      i <- tab$season_year == 2013
      expect_lt(tab$share_rise[i], 0.5 * tab$share[i])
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
  # a drop that stays, in a landscape that rises: the drop's part of the slope is the event's, the shared rise
  # the background's
  put <- function(name, change) {
    f <- ruska_file(cube, name)
    r <- terra::rast(f)
    r <- terra::setValues(r, change(terra::values(r)))
    tmp <- tempfile(fileext = ".tif")
    terra::writeRaster(r, tmp, datatype = "FLT4S")
    file.copy(tmp, f, overwrite = TRUE)
  }
  y <- 2007:2018
  put("metrics_ndvi.tif", function(v) {
    k <- paste0(y, "_mean")
    v[, k] <- rep(0.5 + 0.12 * (y >= 2012), each = nrow(v))
    v[ev, k] <- v[ev, k] - rep(0.15 * (y >= 2010), each = length(ev))
    v
  })
  put("drops_relchange_ndvi.tif", function(v) {
    v[] <- 0
    v[ev, c("2010", "2011")] <- -0.15
    v
  })
  et <- suppressMessages(event_trends(cube, year_range = range(y)))
  e <- terra::values(terra::rast(ruska_file(cube, "event_trends_ndvi.tif")))
  full <- ev[e[ev, "n_years"] == length(y)]
  expect_gt(length(full), 0)
  slope <- function(v) rep(10 * stats::coef(stats::lm(v ~ y))[[2]], length(full))
  expect_equal(e[full, "event_effect"], slope(-0.15 * (y >= 2010)), tolerance = 1e-4)
  expect_equal(e[full, "trend_background"], slope(0.12 * (y >= 2012)), tolerance = 1e-4)
  expect_equal(e[full, "legacy"], rep(-0.15, length(full)), tolerance = 1e-4)
  expect_equal(et$event_effect[1], slope(-0.15 * (y >= 2010))[1] * mean(is.finite(e[ev, "trend_all"])) * length(ev) / et$n_px[1],
               tolerance = 0.02)
})

# yearly values with a drop of `delta` in year t0 that recovers with completeness C and time scale tr (years)
sim_drop_years <- function(N, ny, t0, delta, C, tr, sd = 0.02) {
  k <- pmax(0, seq_len(ny) - t0)
  mu <- ifelse(seq_len(ny) < t0, 0, -delta * (1 - C * (1 - exp(-k / tr))))
  matrix(mu, N, ny, byrow = TRUE) + matrix(stats::rnorm(N * ny, 0, sd), N)
}
run_drop_filter <- function(m, sd = 0.02, tau = 0.01, z = 3, hold_years = 5) {
  st <- drops_start(nrow(m))
  hit <- matrix(FALSE, nrow(m), ncol(m))
  for (t in seq_len(ncol(m))) {
    st$P <- st$P + tau^2
    d <- m[, t] - st$a
    h <- is.finite(d) & st$k >= 3 & d / sqrt(st$P + sd^2) < -z & d <= -0.03
    hit[, t] <- h
    st <- drops_update(st, m[, t], rep(sd^2, nrow(m)), h, hold_years = hold_years)
  }
  hit
}

test_that("drops are found whether the pixel recovers or not", {
  set.seed(4)
  none <- run_drop_filter(sim_drop_years(500, 30, 15, 0, 0, 1))
  expect_lt(mean(none), 0.003)
  lasting <- run_drop_filter(sim_drop_years(300, 30, 15, 0.15, 0, 1))
  slow <- run_drop_filter(sim_drop_years(300, 30, 15, 0.15, 1, 8))
  quick <- run_drop_filter(sim_drop_years(300, 30, 15, 0.15, 1, 0.4))
  for (h in list(lasting, slow, quick)) expect_gt(mean(h[, 15]), 0.97)
  # a lasting drop is kept for five years, then the low level is the pixel's new level
  expect_gt(mean(lasting[, 16:19]), 0.95)
  expect_lt(mean(lasting[, 21:30]), 0.03)
  # a pixel that is back is no longer down
  expect_lt(mean(quick[, 17:30]), 0.01)
  # years without data neither end nor lengthen an event
  st <- drops_start(1)
  for (v in c(0.5, 0.5, 0.5, 0.5)) st <- drops_update(st, v, 1e-4, FALSE)
  st <- drops_update(st, 0.3, 1e-4, TRUE)
  s2 <- drops_update(st, NA, NA, FALSE, tested = FALSE)
  expect_equal(s2[c("a", "held")], st[c("a", "held")])
  expect_equal(st$a, 0.5)
})

test_that("the effect of events is found whether the loss is regained or not", {
  set.seed(6)
  yrs <- 1987:2026
  n <- 4000
  # pixels relative to their cluster: own level, own slope (sd 0.004 per decade) and scatter with lag-1 correlation 0.3
  noise <- matrix(stats::rnorm(n * length(yrs), 0, 0.015 * sqrt(1 - 0.3^2)), n)
  for (t in 2:length(yrs)) noise[, t] <- noise[, t] + 0.3 * noise[, t - 1]
  N <- stats::rnorm(n, 0, 0.05) + outer(stats::rnorm(n, 0, 4e-4), yrs - 2006) + noise
  N[matrix(stats::runif(length(N)), n) < 0.2] <- NA
  f <- ols_rows(N, is.finite(N), yrs)
  ac <- pooled_ac1(N - f$a - outer(f$b, yrs))
  expect_equal(ac, 0.3, tolerance = 0.2)
  cs <- cluster_scatter(rbind(c(0, 0, 0, 0), c(sum(f$b^2), sum(f$se^2), sum(f$s2), n)), ac)
  expect_equal(10 * sqrt(cs$t2[2]), 0.004, tolerance = 0.2)
  expect_equal(cs$t2[1], cs$t2[2])                         # a cluster without pixels takes the value of all
  for (left in c(0, 0.3, 1)) for (first in c(1998, 2006, 2018)) {
    d <- 0.07 * ifelse(yrs < first, 0, ifelse(yrs < first + 2, 1, left))
    X <- N - rep(d, each = n)
    ev <- is.finite(X) & rep(yrs %in% c(first, first + 1), each = n)
    ev[is.na(ev)] <- FALSE
    x <- event_course(X, ev, yrs, 5, rep(cs$s2[2], n), rep(cs$t2[2], n))
    i <- which(x$hit & x$n0 >= 3 & rowSums(ev) == 2)
    fa <- ols_rows(X, is.finite(X), yrs)
    h <- ifelse(is.finite(X), fa$h, 0)
    eff <- rowSums(h * x$since * ifelse(is.finite(X), X - x$own, 0))
    true <- -rowSums(h * rep(d, each = n))
    w <- x$weights(h * x$since)
    z <- (eff - true) / sqrt(x$s2 * rowSums(w$g^2) + w$left)
    expect_lt(abs(10 * mean((eff - true)[i])), 3e-4)
    expect_gt(mean(abs(z[i]) < 1.96), 0.9)
    expect_lt(mean(abs(z[i]) < 1.96), 0.99)
  }
})

test_that("ols_rows() fits one slope with a level per stage", {
  yrs <- 1991:2020
  y <- rbind(0.01 * (yrs - 1991) / 10, 0.01 * (yrs - 1991) / 10 - 0.1 * (yrs > 2005))
  f <- ols_rows(y, matrix(TRUE, 2, 30), yrs, rbind(rep(0L, 30), (yrs > 2005) * 1L))
  expect_equal(10 * f$b, c(0.01, 0.01), tolerance = 1e-8)
  # one stage: ordinary least squares
  set.seed(1)
  z <- matrix(stats::rnorm(60), 2)
  g <- ols_rows(z, matrix(TRUE, 2, 30), yrs)
  cf <- summary(stats::lm(z[1, ] ~ yrs))$coefficients
  expect_equal(c(g$a[1], g$b[1], g$se[1]), c(cf[1, 1], cf[2, 1], cf[2, 2]), tolerance = 1e-8)
})
