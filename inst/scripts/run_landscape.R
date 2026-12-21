# Full ruska workflow for one landscape: from snowman's Sentinel-2 files to phenology metrics and products.
#
# Run interactively (e.g. in an RStudio Server session), section by section the first time. Each step
# writes into <base_dir>/<site>/ruska/ (see ?ruska_dirs), so a stopped session can carry on from the last
# finished step. Steps marked "optional" can be skipped.
#   cube/     working data (stacks, screening, baselines, priors, pixel fits): removable at the end
#   results/  per-pixel products (metrics, uncertainties, support, snow, colour, clusters, classes)
#   summary/  small tables with a site column (site.csv, years.csv, ...), figures, diagnostics, provenance
#
# Memory: `memmax` is GB per worker; plan for about workers * memmax + 4 GB in the session.

library(ruska)
library(terra)

# ---- Settings ---------------------------------------------------------------------------------------

site     <- "kilpisjarvi_5km"                       # snowman site name
base_dir <- "/scratch/<project>/ruska_data/S2"      # snowman's base directory for Sentinel-2
workers  <- 8                                       # parallel workers (blocks of rows)
memmax   <- 3                                       # GB per worker
n_clusters <- 8                                     # clusters of similar pixels (8-12 for a 5 km site)
n_draws  <- 10                                      # posterior draws per pixel-year for the SEs (0: none;
                                                    # 10 gives SEs to about +-25 %, 20 to +-16 %, ~20 % slower)
points_file <- NULL                                 # optional: a GeoPackage of sites, e.g. "plots.gpkg"
points_id   <- "plot"                               # its identifier column

# ---- 0. Data cube -----------------------------------------------------------------------------------
# Stacks the snowman images (reflectances, SCL) and the snowman classification (cloud, snow and water
# probabilities) into one multi-layer GeoTIFF per variable. classification = "auto" uses snowman's
# probabilities where they exist and SCL elsewhere.

cube <- build_cube(site, base_dir, classification = "auto", workers = workers, memmax = memmax)
cube

# ---- 1-2. Baselines, screening and water mask -------------------------------------------------------
# A robust seasonal baseline per pixel, then every observation is screened for transient contamination
# (haze, thin cloud, shadow, over-correction) in two passes; persistent steps such as fire scars are
# kept. Writes screen.tif, baseline.tif, water.tif, screen.rds.

screen_cube(cube, workers = workers, memmax = memmax)
screen_summary(cube)                                # what each test removed, overall and by month

# ---- Classes and clusters ---------------------------------------------------------------------------
# Every pixel gets a class (class.tif: 0 water, 1 static = bare ground, 2 weak season, 3 seasonal; later
# 4 flexible). Static pixels get mean and peak only (no timing or colour) and take no part in the
# clusters. Then pixels with similar baselines are grouped; each cluster's year-to-year behaviour is the
# prior for its pixels.

cluster_pixels(cube, n_clusters = n_clusters)        # static_peak = 0.15: NDVI peak below which a pixel is bare
table(values(rast(ruska_file(cube, "class.tif"), lyrs = 1)), useNA = "ifany")
plot(rast(ruska_file(cube, "cluster.tif")))

# Optional quick diagnosis per cluster (seasonality, multiple peaks, steps): a first idea of where the
# flexible mode may be needed. The mode is decided by fit below.
diagnose_site(cube)

# ---- 3. Season axis and cluster priors --------------------------------------------------------------
# Season-years start in the middle of the unobserved winter (or at the greenness minimum where there is
# no winter gap). Per cluster and season-year: spring and autumn timing shifts and a level anomaly.
# Passes continue until the shifts settle (at most 12).

priors <- cluster_priors(cube, workers = workers, memmax = memmax)
priors$axis[c("start_doy", "window", "rule")]
priors$converged

# ---- Smoothness and modes from held-out scenes ------------------------------------------------------
# Chooses each index's smoothness by predicting held-out scenes (priors refitted without them), and per
# cluster whether the seasonal (timing) mode or the flexible mode predicts better. Saves smoothing.rds,
# which fit_pixels() uses. About 10-30 min on a few thousand sampled pixels.

tn <- tune_smoothing(cube, workers = min(workers, 4), compare_modes = TRUE)
tn$lambda
tn$modes[, c("cluster", "ratio", "mode")]

# If some clusters predict better in the flexible mode (rain pulses, two rainy seasons, grazing, crops),
# refit the priors with those clusters flexible. In tundra this normally does not happen.
if (!is.null(tn$modes) && any(tn$modes$mode == "flexible")) {
  # started from the shifts just estimated (skips the grid search and most of the passes)
  priors <- cluster_priors(cube, general = "fit", init = priors$timing, workers = workers, memmax = memmax)
}

# ---- 4. Pixel models, metrics and uncertainties -----------------------------------------------------
# Every pixel and season-year: typical curve shifted by timing + cluster level + own anomaly; drops and
# steps flagged; metrics with standard errors from posterior draws. Writes metrics_<index>.tif,
# uncertainty_<index>.tif, fit_<index>.tif, support.tif, drops.tif, events.tif.

fit_pixels(cube, n_draws = n_draws, workers = workers, memmax = memmax)

# Annual maps of significant NDVI drops against each pixel's typical value (absolute: a landscape-wide
# dry year counts; its SEs leave out the shared cluster-year part). After relative_change() the default
# source = "relchange" gives drops relative to the landscape instead.
# annual_drops(cube, source = "anomaly")

# ---- First look: the site report --------------------------------------------------------------------
# Data and shifts per season-year, convergence, modes, screening, events, haze episodes and warnings
# in plain language; tables in summary/, plots in summary/figures.

rep <- site_report(cube)
rep$warnings
rep$years

# ---- Products ---------------------------------------------------------------------------------------

# Snow melt-out and snow-on per pixel and season-year, with brackets and SEs (snow.tif). Run before the
# colour summary (snow-cut flags) and the typical features (melt timing).
snow_dates(cube)

# Autumn colour: red / yellow balance per pixel-year with SEs, reliability and snow-cut flags (colour.tif),
# and onset, intensity and balance per season-year and cluster (colour_summary.csv).
cs <- colour_summary(cube)
cs[cs$cluster == 0, ]

# Typical patterns per pixel for vegetation models: typical curves every 10 days, typical metrics,
# between-year variability, sensitivities tau and b, melt timing (typical_features.tif).
tf <- typical_features(cube)

# Optional: daily curves, anomalies (timing / level, shared / local), phenological state and snow dates
# at sites, and their means over sampling intervals.
if (!is.null(points_file)) {
  ex <- extract_points(cube, points_file, id = points_id)
  head(ex$curves)
  # periods <- data.frame(plot = ..., start = as.Date(...), end = as.Date(...))
  # sp <- summarise_periods(ex, periods)
}

# ---- A few maps -------------------------------------------------------------------------------------

m  <- rast(ruska_file(cube, "metrics_ndvi.tif"))
u  <- rast(ruska_file(cube, "uncertainty_ndvi.tif"))
sn <- rast(ruska_file(cube, "snow.tif"))
yr <- max(priors$axis$years)

plot(m[["typical_up_doy"]], main = "Typical green-up day (NDVI half-way)")
plot(m[[paste0(yr, "_up_doy")]] - m[["typical_up_doy"]], main = paste("Green-up anomaly", yr, "(days)"))
plot(u[[paste0(yr, "_up_doy_se")]], main = paste("SE of green-up", yr, "(days)"))
plot(m[[paste0(yr, "_peak")]] - m[["typical_peak"]], main = paste("Peak NDVI anomaly", yr))
plot(sn[["melt_median"]], main = "Median melt-out day")
plot(rast(ruska_file(cube, "colour.tif"))[["typical_balance"]], main = "Red (+) / yellow (-) balance")

# ---- Optional: treeline and environmental drivers (see run_landsat_trends.R) ------------------------
# For Sentinel-2 the responses are typical values or relative change (no trends):
# site_predictors(cube); find_treeline(cube)
# treeline_greening(cube, response = "relchange", vars = "ndvi")
# greening_drivers(cube, response = "typical", vars = c("ndvi", "psri", "mari"))

# ---- Finish: summary and clean-up -------------------------------------------------------------------
# The report again, now with every product in place: it (re)writes summary/ (tables, figures, provenance).
# Then, once nothing else needs the observations (kinos, further runs), clean_ruska() can remove the cube
# folder and keep results/ and summary/ as the permanent record (dry run first: it lists what would go).

rep <- site_report(cube)
clean_ruska(cube, "archive")                      # dry run: what would be removed, and how much
# clean_ruska(cube, "archive", dry_run = FALSE)
