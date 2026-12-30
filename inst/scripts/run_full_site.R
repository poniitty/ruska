# ==========================================================================
# Full run of one study area with snowman, kinos (optional) and ruska, every step timed.
# Run in an RStudio Server session on Roihu, one site per fresh session
# (Session > Restart R between sites).
#
# Once before the first run (and after each update: the worker processes
# load the installed ruska, so reinstall before running):
# remotes::install_github("poniitty/snowman")   # download, geolocation, classification
# remotes::install_github("poniitty/kinos")     # daily snow (optional; also install.packages("lightgbm"))
# remotes::install_github("poniitty/ruska")
# install.packages("mgcv")                       # only for greening_drivers()
#
# A step logged as "ok" in timing.csv is skipped on a rerun; to redo a step,
# delete its row from timing.csv (and the rows of the steps after it).
#
# Outputs: <base_dir>/<site>/ruska/cube     working data (removable at the end)
#          <base_dir>/<site>/ruska/results  maps and products
#          <base_dir>/<site>/ruska/summary  tables (with a site column), figures, provenance
#          <base_dir>/<site>/report         report_results(): report.md / report.html of kinos + ruska
#          <base_dir>/<site>/pipeline       run times and versions for the report
#
# Restart R after installing a new version: a loaded ruska stays in the session.
# ==========================================================================
library(snowman)
library(ruska)
library(terra)
library(sf)
library(dplyr)

# ---- Settings ---------------------------------------------------------------------------------------
polys <- st_read("/projappl/project_2003061/project_2003061/repos/global_snow_trends/aoi/study_areas_polygons_600.gpkg")

site       <- "rastigaisa"
base_dir   <- "/scratch/project_2018604/snowman"      # <base_dir>/<site>/ (snowman), <base_dir>/<site>/ruska/ (ruska)
cores      <- parallelly::availableCores()               # the cores of this session, not of the node
memmax     <- 3                                      # GB per worker; ruska lowers it to fit the job's memory
n_clusters <- 8
n_draws    <- 10                                     # posterior draws in fit_pixels(): SEs of the yearly metrics,
                                                     # needed by annual_drops(source = "anomaly"); 0 saves ~1/3 of
                                                     # fit_pixels' time (the trends have their own draws)

run_snowman   <- FALSE  # TRUE: download, geolocate and classify (steps already logged as done are skipped)
run_snow_vars <- FALSE  # TRUE: snowman's snow variables (needed once by kinos; a predictor in greening_drivers())
run_kinos_too <- FALSE  # TRUE: kinos between snowman and ruska: daily snow since 1950, its trends and drivers. ruska
                        # uses its weather and snow maps (climate_response(), greening_drivers()). Needs the
                        # Copernicus token described in kinos' README
run_tuning    <- FALSE  # tune_smoothing(): ~20 min per site on one core
run_y99       <- TRUE   # sensitivity: trends over 1999-2026 on 3000 sampled pixels (TM-era check)
run_eras      <- TRUE   # trends within each sensor era (TM, ETM+, OLI): independent of the sensor correction;
                        # maps of the key metrics per era in results/trend_<v>_eras.tif
run_analyses  <- TRUE   # treeline test and drivers of greening (needs mgcv)
modis_file    <- NA     # path to <site>_modis_1.rds for the MODIS check, NA to skip
max_obs       <- 8e5    # sensor_offsets(); 4e5 if that step runs out of memory
extra_predictors <- NULL  # e.g. list(grazing = "/path/reindeer_density.tif"): own rasters for greening_drivers()

terraOptions(memmax = memmax)
aoi <- polys |> filter(name == site)
stopifnot(nrow(aoi) == 1)

cube_dir <- file.path(base_dir, site, "ruska", "cube")
log_dir  <- file.path(base_dir, site, "ruska")       # outside the cube, so it exists before build_cube()
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
timing_file <- file.path(log_dir, "timing.csv")
out_dir     <- file.path(log_dir, "run_outputs")

# ---- Timing helper ----------------------------------------------------------------------------------
# Times one step and appends a row to timing.csv at once, so finished steps stay recorded if the
# session dies later. A step already logged as "ok" is skipped, so a rerun continues where it stopped.
# peak_mem_gb: this R process; job_peak_gb: the whole job incl. workers (cgroup peak, cumulative).
job_peak_gb <- function() {
  f <- c("/sys/fs/cgroup/memory.peak", "/sys/fs/cgroup/memory/memory.max_usage_in_bytes")
  f <- f[file.exists(f)]
  if (!length(f)) return(NA_real_)
  round(suppressWarnings(as.numeric(readLines(f[1], warn = FALSE)[1])) / 1024^3, 2)
}
done_steps <- function() {
  if (!file.exists(timing_file)) return(character(0))
  d <- read.csv(timing_file, stringsAsFactors = FALSE)
  d$step[d$status == "ok"]
}
timed <- function(step, expr) {
  if (step %in% done_steps()) { message("         SKIP  ", step, " (done earlier)"); return(invisible(NULL)) }
  invisible(gc(reset = TRUE))
  t0 <- Sys.time()
  message(format(t0, "%H:%M:%S"), "  START ", step)
  status <- "ok"; msg <- ""
  res <- tryCatch(force(expr), error = function(e) { status <<- "error"; msg <<- conditionMessage(e); NULL })
  min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  g <- gc()
  peak_gb <- sum(g[, ncol(g)]) / 1024             # "max used" column, Mb -> GB
  row <- data.frame(site = site, step = step, status = status, start = format(t0, "%Y-%m-%d %H:%M:%S"),
                    minutes = round(min, 2), peak_mem_gb = round(peak_gb, 2), job_peak_gb = job_peak_gb(),
                    cores = cores, message = msg)
  write.table(row, timing_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(timing_file), append = file.exists(timing_file))
  message(format(Sys.time(), "%H:%M:%S"), sprintf("  %s  %s: %.1f min, peak %.1f GB (job %s GB)",
                                                  if (status == "ok") "DONE " else "ERROR", step, min, peak_gb, row$job_peak_gb))
  if (status == "error") stop("Step '", step, "' failed: ", msg, call. = FALSE)
  if (!is.null(res) && !is.data.frame(res) || is.data.frame(res) && nrow(res) < 5000) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    nm <- gsub("[^A-Za-z0-9]+", "_", step)
    saveRDS(res, file.path(out_dir, paste0(nm, ".rds")))
    capture.output(print(res), file = file.path(out_dir, paste0(nm, ".txt")))
  }
  invisible(res)
}
cube <- function() open_cube(cube_dir)

t_all <- Sys.time()
message("Site ", site, ", ", cores, " cores, memmax ", memmax, ", job memory ",
        round(ruska:::job_memory_gb(), 1), " GB")

# ---- 0. snowman (optional) --------------------------------------------------------------------------
# Order matters: the static layers (Copernicus DEM, WorldCover) come first, then the geolocation check, which
# downloads displaced scenes again and sets old Tier 2 scenes without a place aside (list and images in
# imagery/geolocation_rejected/), and only then the per-scene predictors and the classification (so displaced
# scenes are classified at their true place). kinos and ruska rely on this check (snowman 0.3.0 or later).
if (run_snowman) {
  timed("snowman: download", { extract_landsat(
    aoi = aoi, site_name = site, aoi_size = 5, start_date = "1984-01-01", end_date = "2026-12-31",
    months = 1:12, sats = c("LT04", "LT05", "LE07", "LC08", "LC09"), minclouds = 90,
    base_landsat_dir = base_dir, workers = cores, process_workers = cores); NULL })
  # images downloaded before 2026-12-24 where the area covers two WRS rows of a path hold averaged quality
  # flags: they are downloaded again (new downloads: nothing to do)
  timed("snowman: quality flags", repair_landsat_qa(site, base_dir, workers = cores))
  image_df <- search_image_df(site_name = site, base_landsat_dir = base_dir)
  timed("snowman: static predictors", {
    calc_static_predictors(image_df, site_name = site, base_landsat_dir = base_dir); NULL })
  timed("snowman: locate_landsat", {
    locate_landsat(image_df, site_name = site, base_landsat_dir = base_dir, workers = cores); NULL })
  image_df <- search_image_df(site_name = site, base_landsat_dir = base_dir)   # without the scenes set aside
  timed("snowman: predictors", { calc_predictors(image_df, site_name = site, base_landsat_dir = base_dir); NULL })
  # after new classifier models (classify_landsat() warns when a site holds classifications of others): add force = TRUE
  # once, and delete the rows of this step and of all steps after it from timing.csv
  timed("snowman: classify", { classify_landsat(image_df, site_name = site, base_landsat_dir = base_dir,
                                                workers = cores - 1); NULL })
}
if (run_snow_vars) {
  image_df <- search_image_df(site_name = site, base_landsat_dir = base_dir)
  timed("snowman: snow variables", { calc_snow_variables(image_df, site_name = site, base_landsat_dir = base_dir,
                                                         workers = cores); NULL })
}

if (run_kinos_too) {
  # called with kinos:: because the two packages share some function names (find_treeline(), screen_predictors(),
  # collect_summaries()); finished steps are skipped on a rerun
  timed("kinos: run_kinos", {
    kl <- kinos::kinos_landscape(site, snowman_dir = base_dir, aoi = aoi)
    kinos::run_kinos(kl, summary_map = TRUE); NULL })
}

# ---- 1. cube, screening, clusters -------------------------------------------------------------------
# build_cube() takes snowman's geolocation check over (its own check only runs where that is missing) and
# rebuilds itself when snowman's files changed (e.g. after locate_landsat()).
# screen_cube() masks water and shores, built-up land and fields (WorldCover, with a 1-px ring); on an
# existing screening with an older mask it renews only the mask.
timed("ruska: build_cube", { build_cube(site, base_dir, workers = cores, memmax = memmax, geometry = TRUE); NULL })
timed("ruska: screen_cube", { screen_cube(cube(), workers = cores, memmax = memmax,
                                          mask_built = TRUE, mask_fields = TRUE); NULL })
timed("ruska: cluster_pixels", { cluster_pixels(cube(), n_clusters = n_clusters); NULL })

# ---- 2. sensor harmonisation and priors -------------------------------------------------------------
# sensor_offsets(): global prior from the 988-area pair set, local scene pairs, shade-darkness surface,
# Landsat 5 periods, sensor classes TM0 / TM / ETM / ETMd / OLI / OLIe, sub-pixel geometry, sharpness.
timed("ruska: sensor_offsets", sensor_offsets(cube(), max_obs = max_obs))
timed("ruska: cluster_priors", {
  p <- cluster_priors(cube(), workers = cores, memmax = memmax)
  list(converged = p$converged, passes = p$passes)
})
if (run_tuning) timed("ruska: tune_smoothing", tune_smoothing(cube(), workers = cores))

# ---- 3. phenology -----------------------------------------------------------------------------------
timed("ruska: fit_pixels", { fit_pixels(cube(), workers = cores, memmax = memmax, n_draws = n_draws); NULL })
timed("ruska: typical_features", { typical_features(cube()); NULL })
timed("ruska: snow_dates", { snow_dates(cube()); NULL })

# ---- 4. trends, relative change, drops, checks ------------------------------------------------------
timed("ruska: fit_trends", {
  res <- fit_trends(cube(), workers = cores, memmax = memmax)
  if (inherits(res, "ruska_no_trends")) res else {
    tr <- readRDS(ruska_file(cube(), "trends.rds"))
    list(landscape = tr$landscape, timing_support = tr$timing_support)
  }
})
# fit_trends() chooses the trend period from the amount of data (trend_period(): early eras with mostly
# unobserved season-years are left out) and estimates no trends at all when no period of >= 15 years
# qualifies (summary/trend_period.csv and landscape_trends.csv say why): the trend-based steps below
# are then skipped
has_trends <- function() file.exists(ruska_file(cube(), "trend_ndvi.tif"))
period_start <- function() {
  f <- file.path(ruska_dirs(cube())$summary, "trend_period.csv")
  if (file.exists(f)) read.csv(f)$start[1] else NA
}
if (run_y99 && has_trends() && isTRUE(period_start() < 1999)) {
  # the same model over 1999-2026 on 3000 sampled pixels: where it differs much from the full period, the
  # TM era (or its correction) drives the full-period trend; results/sensitivity/trend_<v>_y99.tif
  timed("ruska: fit_trends 1999-2026", {
    fit_trends(cube(), year_range = c(1999, 2026), pixels = 3000, suffix = "_y99", workers = cores, memmax = memmax)
    tr <- readRDS(ruska_file(cube(), "trends_y99.rds"))
    list(landscape = tr$landscape)
  })
}
if (run_eras && has_trends()) {
  timed("ruska: fit_era_trends", {
    fit_era_trends(cube(), workers = cores, memmax = memmax)
    ef <- file.path(ruska_dirs(cube())$summary, "era_trends.csv")
    if (file.exists(ef)) read.csv(ef) else NULL
  })
}
timed("ruska: sen_trends", { sen_trends(cube()); NULL })
# relative_change() peaked at ~9.6 GB at Rastigaisa (1500 scenes): fewer workers if memory is tight
timed("ruska: relative_change", { relative_change(cube(), workers = cores, memmax = memmax); NULL })
timed("ruska: relchange_diagnostics", relchange_diagnostics(cube()))
# Annual maps of significant NDVI drops: relative to the landscape and to each pixel's own level in the years
# before (z < -3, >= 0.03 NDVI), so that lasting drops are found as well as passing ones; pixels with too few
# observations (Landsat 7 scan-line gaps) judged with their neighbours.
# results/drops_relchange_ndvi.tif (+ _basis.tif), summary/drop_area_relchange_ndvi.csv, figures.
timed("ruska: annual_drops", annual_drops(cube()))
if (n_draws > 0) {
  # absolute drops against the typical value (landscape-wide dry years count too)
  timed("ruska: annual_drops anomaly", annual_drops(cube(), source = "anomaly"))
}
# How much of the trend the browning events make: per pixel the trend of the yearly season mean over the
# trend period, its background (all years since the first event replaced by the pixel's course without it) and
# the events' effect; results/event_trends_ndvi.tif, summary/event_trends_ndvi.csv
if (has_trends()) timed("ruska: event_trends", event_trends(cube()))
if (has_trends()) timed("ruska: trend_diagnostics", trend_diagnostics(cube()))
if (!is.na(modis_file) && file.exists(modis_file)) {
  timed("ruska: modis_check", modis_check(cube(), modis_file))
}

# ---- 5. where greening happens: treeline and environmental drivers ----------------------------------
if (run_analyses) {
  timed("ruska: site_predictors", { site_predictors(cube()); NULL })
  # the treeline as in kinos (tilted plane only on sites >= 10 km across); where there is no clear forest
  # line it says why (summary/treeline.csv, detected FALSE), and the treeline test is skipped
  timed("ruska: find_treeline", find_treeline(cube()))
  tlc <- ruska_file(cube(), "treeline.csv")
  has_treeline <- file.exists(tlc) && isTRUE(as.logical(read.csv(tlc)$detected[1]))
  if (has_treeline && has_trends()) {
    timed("ruska: treeline_greening trend", treeline_greening(cube(), "trend", vars = c("ndvi", "nirv")))
    timed("ruska: treeline_greening relchange", treeline_greening(cube(), "relchange", vars = "ndvi"))
  }
  # GAMs on 30 000 sampled pixels, weighted by trend precision; partial effects with the raw patterns
  # beside them (grey), importance and block cross-validation; summary/drivers/, summary/figures/
  if (has_trends()) {
    timed("ruska: greening_drivers trend", {
      greening_drivers(cube(), "trend", vars = "ndvi", extra = extra_predictors)$fit })
    timed("ruska: greening_drivers trend nirv", {
      greening_drivers(cube(), "trend", vars = "nirv", metrics = c("mean", "peak"), extra = extra_predictors)$fit })
  }
  timed("ruska: greening_drivers typical", {
    greening_drivers(cube(), "typical", vars = "ndvi", extra = extra_predictors)$fit })
}

# ---- 5b. recovery, and climate responses (these need kinos' weather and snow maps of the site) --------
# kinos must have run for the same site (<base>/<site>/kinos/weather/ and results/maps/sdd_annual.tif).
# climate_response(): per response (green-up and senescence timing, peak and season-mean NDVI) the
# landscape's climate model chosen by blocked cross-validation (+ permutation test), every pixel's
# sensitivities shrunk to its cluster, the observed trend split into climate-expected and unexplained
# parts, and stability (climate share, residual SD, residual autocorrelation). results/climate_ndvi.tif,
# summary/climate_*.csv. recovery(): resistance and recovered shares after each significant drop
# (annual_drops() above), results/recovery_ndvi.tif / .csv.gz, summary/recovery_ndvi.csv.
timed("ruska: recovery", recovery(cube()))
kinos_ok <- file.exists(file.path(base_dir, site, "kinos", "weather", "daily.csv.gz"))
if (kinos_ok && n_draws > 0) timed("ruska: climate_response", climate_response(cube())$landscape)

# ---- 6. report and summary --------------------------------------------------------------------------
# site_report(): per-year table, warnings, figures, and summary/ (site.csv / site.json, years, clusters,
# sensor offsets, landscape trends, timing support, haze, MODIS offsets, README files)
timed("ruska: site_report", { r <- site_report(cube()); list(warnings = r$warnings) })

# ---- 7. results report of the site (kinos and ruska) -------------------------------------------------
# report_results() writes <base_dir>/<site>/report/report.md and report.html (figures embedded); it uses
# what exists, so it also works before kinos has run. Its appendix reads the run times and versions from
# <base_dir>/<site>/pipeline/, so copy them there first.
pipe_dir <- file.path(base_dir, site, "pipeline")
dir.create(pipe_dir, showWarnings = FALSE, recursive = TRUE)
file.copy(timing_file, file.path(pipe_dir, "timing.csv"), overwrite = TRUE)
pk <- c("ruska", "snowman", "kinos", "terra", "mgcv")
pk <- pk[vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
writeLines(c(R.version.string, paste(pk, vapply(pk, function(p) as.character(packageVersion(p)), ""))),
           file.path(pipe_dir, "versions.txt"))
# After kinos has run for the site later, call report_results(file.path(base_dir, site)) again (or delete
# this step's row from timing.csv), so the report includes snow and the weather sections.
timed("ruska: report_results", {
  rp <- report_results(file.path(base_dir, site))
  attr(rp, "flags")
})

# ---- Summary ----------------------------------------------------------------------------------------
message("\nTotal ", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " min this session")
tm <- read.csv(timing_file)
print(tm[, c("step", "status", "minutes", "peak_mem_gb", "job_peak_gb")], row.names = FALSE)
sm <- ruska_dirs(cube())$summary
show_csv <- function(f, title, cols = NULL, keep = NULL) {
  f <- file.path(sm, f)
  if (!file.exists(f)) return(invisible(NULL))
  d <- read.csv(f)
  if (!is.null(keep)) d <- d[keep(d), , drop = FALSE]
  if (!is.null(cols)) d <- d[, intersect(cols, names(d)), drop = FALSE]
  cat("\n", title, ":\n", sep = ""); print(d, row.names = FALSE)
}
key <- function(d) d$var %in% c("ndvi", "nirv") &
  d$metric %in% c("mean", "peak", "integral", "amplitude_rel", "spring_shift", "autumn_shift")
show_csv("landscape_trends.csv", "Landscape trends (per decade; all metrics in summary/landscape_trends.csv)",
         c("var", "metric", "trend", "se", "se_sensor", "z", "reliable"), keep = key)
lt99 <- file.path(out_dir, "ruska_fit_trends_1999_2026.rds")
if (file.exists(lt99)) {
  d <- readRDS(lt99)$landscape
  cat("\nLandscape trends 1999-2026 (3000 px):\n")
  print(d[key(d), intersect(c("var", "metric", "trend", "se", "z"), names(d))], row.names = FALSE)
}
dr <- file.path(sm, "drop_area_relchange_ndvi.csv")
if (file.exists(dr)) {
  d <- read.csv(dr); d <- d[is.finite(d$share) & d$share > 0.01, ]
  cat("\nYears with significant NDVI drops in > 1 % of the pixels:\n")
  print(d[, c("season_year", "share", "area_ha", "area_ha_pooled", "median_drop")], row.names = FALSE)
}
show_csv("treeline_tests_trend.csv", "Treeline tests (trend)")
show_csv("drivers/drivers_trend_fit.csv", "Drivers of the trends: model fit",
         c("response", "n", "dev_expl", "cv_r2", "cv_r2_no_location", "n_blocks"))
rw <- file.path(out_dir, "ruska_site_report.rds")
if (file.exists(rw)) { cat("\nReport warnings:\n"); writeLines(readRDS(rw)$warnings) }
fl <- file.path(out_dir, "ruska_report_results.rds")
if (file.exists(fl)) {
  f <- readRDS(fl); f <- f[f$status %in% c("check", "fail"), , drop = FALSE]
  cat("\nQuality flags needing attention (", nrow(f), "; full report in ", file.path(base_dir, site, "report"), "):\n", sep = "")
  if (nrow(f)) print(f[, c("area", "check", "status", "value")], row.names = FALSE)
}

# ---- Optional: free space once everything that needs the data is done -------------------------------
# What stays in any case: results/ and summary/ (maps, tables, figures, provenance).
# "intermediate": caches; "sensitivity": side runs (e.g. the 1999-2026 trends); "yearly": the per-year
# relative-change layers (~90 % of relchange; annual_drops() needs them, so run it first);
# "archive": the whole cube folder + sensitivity (guarded: needs the site_report() summary and
# snowman's imagery present, since the cube can be rebuilt from it).
# clean_ruska(cube(), c("intermediate", "sensitivity"))                  # dry run: lists what would go
# clean_ruska(cube(), c("intermediate", "sensitivity"), dry_run = FALSE)
# clean_ruska(cube(), "archive", dry_run = FALSE)                          # keep only results/ and summary/
