# The whole workflow on a small synthetic area with known snow and seasons: the calls of inst/scripts/run_full_site.R,
# from snowman's classification of the images to the joint report of kinos and ruska. Nothing is downloaded: the images,
# the static map layers and the weather are made here. Takes about seven minutes on two cores. To look at the files
# afterwards, name a new folder for them first: Sys.setenv(RUSKA_KEEP_CHAIN = "/path/chain").

# The area as snowman leaves it after the downloads, and a folder of daily weather rasters for kinos
chain_site <- function(base, site = "chain", n = 28, years = 2004:2019, seed = 4) {
  dir.create(base)
  # the ground rises northwards, so that the snow melts later there; twelve dates a year, most of them clear
  dem <- matrix(rep(seq(900, 420, length.out = n), n), n) + outer(1:n, 1:n, function(i, j) 25 * sin(i / 3) * cos(j / 4))
  set.seed(seed)
  doy <- c(78, 104, 121, 135, 149, 164, 181, 202, 224, 245, 264, 290)
  dates <- sort(as.Date(sprintf("%d-01-01", rep(years, each = length(doy)))) + doy + sample(-4:4, length(doy) * length(years), TRUE))
  truth <- suppressMessages(simulate_landsat_site(base, site, sats = "auto", nrow = n, ncol = n, years = years, dates = dates,
    cloud = stats::rbeta(length(dates), 0.5, 3), drought_year = 2012, seed = seed, terrain = list(dem = dem, lonlat = c(20.8, 69.1))))
  d <- file.path(base, site)
  unlink(file.path(d, "classifications"), recursive = TRUE)                    # snowman classifies the images itself
  # the scene table with the shares that snowman notes after a download
  tab <- file.path(d, "imagery", "lss_final.csv")
  x <- utils::read.csv(tab, colClasses = c(time = "character"))
  x$fill_proportion <- 0
  x$cloud_proportion <- vapply(x$file, function(f) {
    qa <- terra::values(terra::rast(file.path(d, "imagery", f))[["QA_PIXEL"]], mat = FALSE)
    mean(bitwAnd(qa, 768L) == 768L, na.rm = TRUE)
  }, 0)
  x$clear_proportion <- 1 - x$cloud_proportion
  utils::write.csv(x, tab, row.names = FALSE)
  # the layers of snowman::calc_static_predictors(): forest below about 600 m, a road, the simulated lake
  img <- terra::rast(file.path(d, "imagery", x$file[1]))[[1]]
  put <- function(v, f) terra::writeRaster(terra::setValues(img, v), file.path(d, "predictors", f), overwrite = TRUE)
  cop <- terra::crop(terra::rast(file.path(d, "predictors", "COPDEM.tif")), img) * 1
  z <- terra::values(cop, mat = FALSE)
  slope <- terra::values(terra::terrain(cop, "slope"), mat = FALSE)
  slope[is.na(slope)] <- stats::median(slope, na.rm = TRUE)
  lake <- truth$pixels$type == "lake"
  cover <- ifelse(lake, 80, ifelse(z < 600 & stats::runif(n^2) < 0.8, 10, ifelse(z > 850, 60, 30)))
  cover[terra::colFromCell(img, seq_len(n^2)) == 3 & z < 500] <- 50
  put(z, "COPDEM.tif"); put(round(100 * slope), "slope.tif"); put(cover, "ESALC.tif"); put(as.numeric(lake), "ESAW.tif")
  # daily weather, one file per variable and year: colder springs in the years with a late melt
  era <- file.path(base, "era5"); dir.create(era)
  grid <- terra::rast(xmin = 20, xmax = 21.75, ymin = 68.5, ymax = 69.75, resolution = 0.25, crs = "EPSG:4326")
  for (y in (min(years) - 6):max(years)) {
    day <- seq(as.Date(sprintf("%d-01-01", y)), as.Date(sprintf("%d-12-31", y)), by = 1)
    doy <- as.integer(format(day, "%j")); late <- c(truth$years$spring[truth$years$year == y], 0)[1]
    v <- list("2m_temperature" = -3 - 11 * cos(2 * pi * (doy - 20) / 365) - 0.2 * late * exp(-((doy - 140) / 40)^2) +
                stats::rnorm(length(doy), 0, 2),
              total_precipitation = stats::rexp(length(doy), 1 / 1.6),
              surface_solar_radiation_downwards = pmax(5, 120 - 110 * cos(2 * pi * (doy - 172) / 365)))
    for (k in names(v)) {
      r <- terra::rast(grid, nlyrs = length(day)); names(r) <- format(day)
      terra::values(r) <- rep(v[[k]], each = terra::ncell(grid))
      terra::writeRaster(r, file.path(era, sprintf("ERA5_daily_%s_%d.tif", k, y)))
    }
  }
  terra::writeRaster(terra::setValues(grid, 650), file.path(era, "elevation.tif"))
  list(base = base, site = site, dir = d, era = era, truth = truth)
}

# run_full_site.R in an R session of its own, with settings for this small area. The images are already there, so the
# download is logged as done; kinos gets a small model and the weather of chain_site(). Returns the path of the log.
run_chain <- function(s) {
  src <- readLines(system.file("scripts", "run_full_site.R", package = "ruska"))
  at <- function(pattern) { i <- grep(pattern, src); stopifnot(length(i) == 1); i }
  settings <- at("^# ---- Settings"); after <- at("^terraOptions\\(memmax"); kinos <- at("^if \\(run_kinos_too\\)")
  q <- function(x) deparse(normalizePath(x, winslash = "/"))
  dir.create(file.path(s$dir, "ruska"))
  utils::write.csv(data.frame(site = s$site, step = c("snowman: download", "snowman: static predictors"), status = "ok", start = "",
                              minutes = 0, peak_mem_gb = 0, job_peak_gb = 0, cores = 1, message = "made by the test"),
                   file.path(s$dir, "ruska", "timing.csv"), row.names = FALSE)
  script <- c(sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = "")), src[seq_len(settings - 1)],
    sprintf("site <- \"%s\"; base_dir <- %s; era <- %s", s$site, q(s$base), q(s$era)),
    "polys <- rast(list.files(file.path(base_dir, site, 'imagery'), 'tif$', full.names = TRUE)[1]) |> ext() |> as.polygons(crs = 'EPSG:32634') |> st_as_sf()",
    "polys$name <- site",
    "cores <- 3; memmax <- 2; n_clusters <- 3; n_draws <- 5; max_obs <- 8e5; modis_file <- NA; extra_predictors <- NULL",
    "run_snowman <- run_snow_vars <- run_kinos_too <- run_analyses <- TRUE; run_tuning <- run_y99 <- run_eras <- FALSE",
    src[after:(kinos - 1)],
    "small <- kinos::kinos_settings(n_random = 150, n_clusters = 5, thin_step = 1, late_tail = list(quantile = 0.95, n = 10), threads = 2,",
    "  model = list(n_folds = 3, max_rounds = 300, early_stop = 20, lgb_params = list(objective = 'cross_entropy', learning_rate = 0.1,",
    "    num_leaves = 15, min_data_in_leaf = 20, feature_fraction = 0.8, bagging_fraction = 0.8, bagging_freq = 5, lambda_l2 = 1, verbose = -1)),",
    "  assim = list(fixed = c(pixel_sd = 0.8, ell_scale = 1), n_samples = 5), maps = list(n_rounds = 50, n_components = 3))",
    "kl <- kinos::kinos_landscape(site, snowman_dir = base_dir, aoi = aoi, settings = small)",
    "kinos::get_weather(kl, source = 'rasters', dir = era, vars = kinos::era_var_map(T = '2m_temperature', P = 'total_precipitation',",
    "  SW = 'surface_solar_radiation_downwards', elev = file.path(era, 'elevation.tif')))",
    src[kinos:length(src)])
  f <- file.path(s$base, "run.R"); log <- file.path(s$base, "run.log")
  writeLines(script, f)
  suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(f), stdout = log, stderr = log, timeout = 3600))
  log
}

test_that("snowman, kinos and ruska run one after the other and find the simulated snow and seasons", {
  skip_on_cran()
  skip_if_not_installed("snowman", "0.4.0"); skip_if_not_installed("kinos", "0.0.0.9008")
  for (p in c("lightgbm", "mgcv", "sf", "dplyr")) skip_if_not_installed(p)
  keep <- Sys.getenv("RUSKA_KEEP_CHAIN")
  s <- chain_site(if (nzchar(keep)) keep else tempfile("three_packages_"))
  if (!nzchar(keep)) on.exit(unlink(s$base, recursive = TRUE))
  log <- run_chain(s)
  steps <- utils::read.csv(file.path(s$dir, "ruska", "timing.csv"))
  expect_true(all(steps$status == "ok") && "ruska: report_results" %in% steps$step,
              info = paste(utils::tail(readLines(log, warn = FALSE), 25), collapse = "\n"))
  said <- readLines(log, warn = FALSE)
  expect_false(any(grepl("failed", said)), info = paste(grep("failed", said, value = TRUE), collapse = "\n"))

  tr <- s$truth; px <- tr$pixels; land <- px$type != "lake"; yrs <- tr$years$year
  melt <- px$melt + tr$timing$spring                                              # pixel x year, day of the year
  f <- tr$scenes$file; day <- as.Date(tr$scenes$date); doy <- as.integer(format(day, "%j"))
  # snowman: snow and bare ground in the images until August, more than four days away from the melt-out
  hit <- rowSums(vapply(which(doy < 220), function(i) {
    v <- terra::values(terra::rast(file.path(s$dir, "classifications", f[i]), lyrs = 1), mat = FALSE)
    m <- melt[, match(as.integer(format(day[i], "%Y")), yrs)]
    clear <- land & v %in% c(1, 3); snow <- clear & doy[i] < m - 4; bare <- clear & doy[i] > m + 4
    c(sum(v[snow] == 3), sum(snow), sum(v[bare] == 1), sum(bare))
  }, numeric(4)))
  expect_gt(hit[1] / hit[2], 0.97); expect_gt(hit[3] / hit[4], 0.97)

  # kinos: the yearly maps of melt-out, and their trend
  r <- terra::rast(file.path(s$dir, "kinos", "results", "maps", "sdd_annual.tif"))
  hy <- as.integer(gsub("\\D", "", names(r))); expect_true(all(yrs %in% hy) && min(hy) < min(yrs))     # before the images as well
  start <- readRDS(file.path(s$dir, "kinos", "model", "kit.rds"))$hydro_start_month
  img <- terra::rast(file.path(s$dir, "imagery", f[1]))[[1]]
  ce <- terra::cellFromXY(img, terra::xyFromCell(r, seq_len(terra::ncell(r))))
  m_k <- vapply(yrs, function(y) terra::values(r[[match(y, hy)]], mat = FALSE) +
                  as.numeric(as.Date(sprintf("%d-%02d-01", y - 1, start)) - as.Date(sprintf("%d-01-01", y))), numeric(terra::ncell(r)))
  m_t <- melt[ce, ]; ok <- stats::complete.cases(m_k)
  expect_gt(mean(ok), 0.5)                                                      # all but the forest and the lake
  expect_lt(abs(mean(m_k[ok, ] - m_t[ok, ])), 5)
  expect_gt(stats::cor(as.vector(m_k[ok, ]), as.vector(m_t[ok, ])), 0.8)
  slope <- function(M) 10 * stats::coef(stats::lm(colMeans(M) ~ yrs))[[2]]
  expect_equal(slope(m_k[ok, ]), slope(m_t[ok, ]), tolerance = 0.35)

  # ruska: the landscape's early and late springs, with the snow and weather of kinos
  sm <- function(f) utils::read.csv(file.path(s$dir, "ruska", "summary", f))
  sh <- sm("shifts.csv"); sh <- sh[sh$cluster == 0 & sh$phase == "spring" & sh$determined, ]
  true <- colMeans(tr$timing$spring[land, ])[match(sh$season_year, yrs)]
  expect_gt(nrow(sh), 9); expect_gt(stats::cor(sh$shift, true), 0.85)
  y <- sm("years.csv"); expect_equal(y$kinos_year, y$season_year)
  expect_true(any(grepl("sdd|melt|snow", sm("climate_terms_ndvi.csv")$term)))
  expect_length(list.files(file.path(s$dir, "ruska", "results"), "^snow_scd_change_"), 1)
  mm <- terra::values(terra::rast(file.path(s$dir, "ruska", "results", "snow.tif"))[["melt_median"]], mat = FALSE)
  expect_lt(abs(mean(mm - apply(melt, 1, stats::median), na.rm = TRUE)), 5)       # its own melt-out dates

  # one report with the parts of both packages, and tables that collect_summaries() reads
  text <- readLines(file.path(s$dir, "report", "report.md"))
  for (part in c("^## .*[Ss]now", "^## .*[Gg]reen")) expect_true(any(grepl(part, text)))
  expect_true(file.exists(file.path(s$dir, "report", "report.html")))
})
