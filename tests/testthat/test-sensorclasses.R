test_that("sensor classes split early TM and off-nominal OLI", {
  set.seed(1)
  n_oli <- 60
  sc <- data.frame(
    sensor = c(rep("TM", 4), rep("ETM", 2), rep("OLI", n_oli)),
    satid = c(rep("LT05", 4), "LE07", "LE07", rep("LC08", n_oli)),
    date = c("1990-07-01", "1998-12-31", "1999-01-01", "2005-07-01", "2010-07-01", "2021-07-01",
             format(as.Date("2015-06-01") + seq_len(n_oli))),
    stringsAsFactors = FALSE)
  # nominal OLI around 11:00 solar time, the last 12 in the evening (~19:30)
  sc$solar_hour <- c(rep(10.5, 6), stats::rnorm(n_oli - 12, 11, 0.2), stats::rnorm(12, 19.5, 0.2))
  cls <- ruska:::sensor_class(sc)
  expect_equal(cls[1:6], c("TM0", "TM0", "TM", "TM", "ETM", "ETMd"))
  expect_equal(sum(cls == "OLIe"), 12)
  expect_true(all(cls[(nrow(sc) - 11):nrow(sc)] == "OLIe"))
  expect_equal(ruska:::sensor_class(sc, split_tm = FALSE)[1:2], c("TM", "TM"))
  # too few off-nominal scenes: they stay OLI
  sc2 <- sc[-((nrow(sc) - 5):nrow(sc)), ]
  expect_false(any(ruska:::sensor_class(sc2) == "OLIe"))
  # a site where the nominal overpass straddles midnight UTC in solar time terms
  sc3 <- sc
  sc3$solar_hour <- (sc$solar_hour + 13) %% 24
  expect_equal(sum(ruska:::sensor_class(sc3) == "OLIe"), 12)
  expect_equal(ruska:::sensor_family(c("TM0", "OLIe", "ETMd", "OLI")), c("TM", "OLI", "ETM", "OLI"))
})

test_that("Landsat 5 period table and early-TM offsets", {
  per <- sensor_periods()
  expect_false(is.null(per))
  expect_true(all(c("ndvi", "nirv", "ndmi") %in% per$var))
  d <- ruska:::period_delta(per, "ndmi", "TM", c(1990, 2000, 2003, 2006, 2010, 2015))
  tm <- per[per$var == "ndmi" & per$sensor == "TM", ]
  expect_equal(d, c(0, tm$delta[1], tm$delta[2], tm$delta[3], tm$delta[4], 0))
  # weighted mean of the period deltas over the pairs is 0: TM's offset stays their centre
  for (v in unique(per$var)) {
    q <- per[per$var == v & per$sensor == "TM", ]
    expect_lt(abs(sum(q$delta * q$n_pairs) / sum(q$n_pairs)), 1e-4)
  }
  pr <- sensor_priors(source = "global")
  expect_true(all(c("TM0", "OLIe") %in% pr$sensor))
  p0 <- pr[pr$var == "ndvi" & pr$sensor == "TM0", ]
  p1 <- pr[pr$var == "ndvi" & pr$sensor == "TM", ]
  expect_gt(p0$offset_sd, p1$offset_sd)
  # early TM from the site's TM estimate
  so <- list(coef = data.frame(var = "ndvi", sensor = c("TM", "TM0"), offset = c(-0.07, -0.02),
                               offset_sd = c(0.005, 0.03), offset_source = c("pairs", "prior"),
                               prior_sd = c(0.02, 0.03), stringsAsFactors = FALSE))
  so2 <- ruska:::early_tm_offsets(so, per)
  t0 <- per[per$var == "ndvi" & per$sensor == "TM0", ]
  expect_equal(so2$coef$offset[2], -0.07 + t0$delta, tolerance = 1e-12)
  expect_equal(so2$coef$offset_sd[2], sqrt(0.005^2 + t0$delta_sd^2 + t0$extra_sd^2), tolerance = 1e-12)
  expect_equal(so2$coef$offset_parent[2], "TM")
})

test_that("geometry correction has the sign of the misregistration", {
  dir <- tempfile("geomcube")
  dir.create(dir)
  k <- 12
  nr <- 6; nc <- 10
  # a step edge between columns 5 and 6 (NDVI 0.2 | 0.6), the same in every coefficient (basis sums to 1)
  val <- rep(c(rep(0.2, 5), rep(0.6, 5)), nr)
  r <- terra::rast(nrows = nr, ncols = nc, nlyrs = k, xmin = 0, xmax = nc * 30, ymin = 0, ymax = nr * 30,
                   crs = "EPSG:32634")
  terra::values(r) <- matrix(val, nr * nc, k)
  names(r) <- paste0("ndvi", sprintf("_c%02d", seq_len(k)))
  terra::writeRaster(r, file.path(dir, "baseline.tif"))
  cube <- list(dir = dir)
  doy <- c(180, 200)
  Xb <- ruska:::cyclic_basis(doy, k)
  expect_equal(rowSums(Xb), c(1, 1), tolerance = 1e-8)
  geom <- data.frame(sensor = c("ETM", "OLI"), dx = c(0.2, 0), dy = c(0, 0))
  off <- ruska:::geometry_correction(cube, geom, "ndvi", c("ETM", "OLI"), Xb, row = 2, nrows = 3, k = k)
  expect_equal(dim(off), c(3 * nc, 2))
  # content 0.2 px east: pixels at the edge read too low on the bright side, corrected upwards (off < 0)
  m <- matrix(off[, 1], 3, nc, byrow = TRUE)
  expect_equal(m[1, 5], -(0.4 / 2) * 0.2, tolerance = 1e-6)
  expect_equal(m[1, 6], -(0.4 / 2) * 0.2, tolerance = 1e-6)
  expect_true(all(m[, c(1:4, 7:10)] == 0))
  expect_true(all(off[, 2] == 0))
  # no offsets: no correction
  expect_null(ruska:::geometry_correction(cube, geom[2, ], "ndvi", c("OLI", "OLI"), Xb, 2, 3, k))
})

test_that("evening offsets are a robust mean over pairs, shrunk to the prior", {
  set.seed(3)
  np <- 40; npx <- 200
  pair_eff <- rnorm(np, 0, 0.02); pair_eff[1:4] <- 0.3       # 4 contaminated pairs
  pd <- data.frame(pair = rep(seq_len(np), each = npx), sensor_a = "OLIe", sensor_b = "OLI",
                   level = runif(np * npx, 0.2, 0.6), db = rnorm(np * npx, -0.004, 0.003))
  lv <- pmin(pmax(pd$level, 0), 0.9) - 0.5
  pd$ndvi <- 0.03 + (-0.05) * lv + (-0.28) * lv^2 + pair_eff[pd$pair] + rnorm(nrow(pd), 0, 0.02)
  pri <- data.frame(var = "ndvi", sensor = "OLIe", offset = 0.01, offset_sd = 0.015, slope = -0.05, slope_sd = 0.02,
                    curv = -0.28, curv_sd = 0.1, haze = -0.5, haze_sd = 0.3, blue0 = -0.004)
  e <- ruska:::evening_offsets(pd, "ndvi", pri)
  expect_equal(e$n_pairs, np)
  expect_lt(abs(e$pair_offset - 0.03), 3 * e$pair_offset_se + 0.003)    # outlier pairs do not pull it
  expect_true(e$offset > 0.01 && e$offset < e$pair_offset + 1e-9)       # between prior and data
  expect_lt(e$offset_sd, pri$offset_sd)
  expect_null(ruska:::evening_offsets(pd[pd$pair <= 5, ], "ndvi", pri))  # too few pairs
})

test_that("fe_wls gives unidentified terms an infinite SE, so priors decide them", {
  fe_wls <- getFromNamespace("fe_wls", "ruska")
  set.seed(1)
  g <- rep(1:50, each = 4)
  x1 <- rnorm(200)
  x2 <- rep(rnorm(50), each = 4)          # constant within every group: no information
  y <- 0.5 * x1 + rnorm(200, sd = 0.1)
  f <- fe_wls(y, cbind(x1 = x1, x2 = x2), g, rep(1, 200), cluster = g)
  expect_true(is.finite(f$se[["x1"]]) && f$se[["x1"]] > 0)
  expect_true(is.infinite(f$se[["x2"]]))
})

test_that("the shade surface is looked up by the pixel's own brightness with shade_key 'intrinsic'", {
  ns <- asNamespace("ruska")
  sf <- ns$shade_surface()
  skip_if(is.null(sf))
  sv <- sf[sf$var == "ndvi", ]
  # a dark observation of a pixel that is bright in its baseline (low sun, shaded slope at acquisition)
  k_obs <- ns$shade_keys("observed", ci = 0.2, nir = 0.04, ci0 = 0.7, nir0 = 0.25)
  k_int <- ns$shade_keys("intrinsic", ci = 0.2, nir = 0.04, ci0 = 0.7, nir0 = 0.25)
  expect_lt(ns$shade_obs(sv, "ETMd", k_obs$ci, k_obs$nir), -0.05)
  expect_lt(abs(ns$shade_obs(sv, "ETMd", k_int$ci, k_int$nir)), 0.01)
  # without a baseline NIR the observed values are used
  k_fb <- ns$shade_keys("intrinsic", ci = 0.2, nir = 0.04, ci0 = 0.7, nir0 = NULL)
  expect_equal(k_fb$nir, 0.04)
  expect_equal(ns$shade_key(list(key_shade = "intrinsic")), "intrinsic")
  expect_equal(ns$shade_key(list(shade = NULL)), "observed")
})
