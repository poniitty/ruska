# Landsat greening trends for one landscape, 1984-2026: from snowman's Landsat files to harmonised
# phenology trends with their uncertainty and diagnostics. First draft of the production workflow
# (2026-12-14); see inst/scripts/WORKFLOW.md for the whole chain (imagery, pairs, global sensor model).
#
# Run interactively (RStudio Server on Roihu), section by section the first time. Each step writes into
# <base_dir>/<site>/ruska/ (see ?ruska_dirs), so a stopped session carries on from the last finished step:
#   cube/     working data (stacks, screening, baselines, priors, sensor corrections): removable at the end
#   results/  per-pixel products (trend_<index>.tif, relchange_<index>.tif, clusters, classes, water);
#             side runs with a suffix in results/sensitivity/
#   summary/  small tables with a site column (site.csv, landscape_trends.csv, sensor_offsets.csv, years.csv,
#             ...), figures, diagnostics, provenance: collect_summaries() binds them over many sites
# Memory: memmax is GB per worker; check_memmax() lowers it to fit the job. Time for a 150 x 150 px (4.5 km)
# landscape with ~1000 scenes, 2 workers: cube + screening ~5 min, sensor offsets 5-20 min (pairs), priors
# 5-12 min, trends 10-15 min, diagnostics ~5 min, sensitivity runs ~10 min each.

library(ruska)
library(terra)

# ---- Settings ---------------------------------------------------------------------------------------

site       <- "kilpisjarvi_10km"                    # snowman site name
base_dir   <- "/scratch/<project>/ruska_data/LS"    # snowman's base directory for Landsat
workers    <- 8
memmax     <- 3
n_clusters <- 8

# ---- 0. Imagery with snowman (once per landscape) ---------------------------------------------------
# extract_landsat(aoi = list(lon = ..., lat = ...), site_name = site, aoi_size = 5,
#                 start_date = "1984-01-01", end_date = "2026-12-31", months = 1:12,
#                 sats = c("LT04", "LT05", "LE07", "LC08", "LC09"), minclouds = 80,
#                 base_landsat_dir = base_dir, workers = workers)
# image_df <- search_image_df(site_name = site, base_landsat_dir = base_dir)
# calc_static_predictors(image_df, site_name = site, base_landsat_dir = base_dir)   # COPDEM, slope, WorldCover
# image_df <- locate_landsat(image_df, site_name = site, base_landsat_dir = base_dir, workers = workers)
#                            # TM geolocation: relocates displaced scenes, drops Tier 2 scenes without a match
# calc_predictors(image_df, site_name = site, base_landsat_dir = base_dir)   # median images
# classify_landsat(image_df, site_name = site, base_landsat_dir = base_dir, workers = workers)

# ---- 1. Cube, screening, terrain, classes and clusters ----------------------------------------------
# Landsat bands are stored under the nearest Sentinel-2 names on the Sentinel-2 scale; QA_PIXEL / QA_RADSAT
# become SCL-like classes. Screening is centred per sensor (sensor_centre), so that the sensors' level
# differences do not decide which observations are flagged. Water, built-up land and fields (ESA WorldCover
# 50 / 40) with a 1-px ring are masked from here on (screen_cube(mask_built, mask_fields, landcover_buffer));
# on an existing screening screen_cube() renews only the mask (then rerun cluster_pixels() and the rest).

# build_cube() carries snowman's geolocation status (geo_status) and rebuilds when locate_landsat() has
# relocated scenes; its geometry_check() is the fine-tuning on the snow-free pixels (up to 3 px, sub-pixel vectors)
cube <- build_cube(site, base_dir, classification = "auto", workers = workers, memmax = memmax)
screen_cube(cube, workers = workers, memmax = memmax)
terrain_layers(cube)                                   # slope / aspect from predictors/COPDEM.tif
cluster_pixels(cube, n_clusters = n_clusters)          # greenness-curve clusters (features = "shape" for
                                                       # shape + terrain clusters; see CLAUDE.md)

# ---- 2. Sensor harmonisation ------------------------------------------------------------------------
# One model for all sensor differences relative to OLI (R/sensors.R, R/sensorpairfit.R, R/shade.R):
#  - the global prior (inst/extdata/sensor_prior_global.csv): offsets by landscape greenness and latitude
#    (random-effects meta-regression over ~600 pair areas, tau = between-area spread), level shape, season
#    shape, haze response and late-ETM+ drift estimated once from all pairs together (within areas, pairs
#    weighted equally);
#  - the shade-darkness surface (inst/extdata/sensor_shade_surface.csv): extra NDVI difference of dark and
#    shaded pixels, by the observation's own NIR reflectance and sun incidence;
#  - local evidence: near-simultaneous scene pairs of the landscape (<= 3 days), haze-corrected, combined
#    with the prior by precision, with a penalty for few pairs; sensors without pairs from the
#    overlap years (20-day windows); offsets identified only by trend continuity stay at the prior.
# The printout lists per sensor the offset, its source and prior_z (pairs vs prior); |prior_z| > 2.5 is
# flagged with a message.

so <- sensor_offsets(cube)
so$coef[, c("var", "sensor", "offset", "offset_sd", "offset_source", "n_pairs", "prior_z", "data_share")]

# Checks of the correction (optional, ~10 min): near-coincident pairs, observed vs predicted differences
# (|z| <= ~2 expected), and placebo / split-half tests of the overlap estimates.
pc <- sensor_pairs(cube, max_days = 3)
rb <- sensor_robustness(cube)
# sensor_inflate(cube, rb)    # widens offset SDs by the placebo-era z where continuity identification fails

# ---- 3. Cluster priors --------------------------------------------------------------------------------
# Per cluster and season-year: spring / autumn shifts and a level anomaly; with >= 15 season-years the
# landscape shifts shrink towards a line (undetermined early springs take the line, not 0).

priors <- cluster_priors(cube, workers = workers, memmax = memmax)
priors$converged

# ---- 4. Trends ----------------------------------------------------------------------------------------
# Per pixel: trends of spring and autumn timing, amplitude and level, with the typical curve at t0; cluster
# trends removed from the priors (detrended), pixel trends with an EM-estimated prior around the landscape
# mean, season-years weighted equally (year_weight). SEs from 30 draws incl. sensor-offset uncertainty.
# Writes results/trend_<var>.tif (layers *_trend, *_trend_se, typical_*), results/trends.rds and
# summary/landscape_trends.csv.

fit_trends(cube, workers = workers, memmax = memmax)
tr <- rast(ruska_file(cube, "trend_ndvi.tif"))
plot(tr[[c("peak_trend", "mean_trend", "spring_shift_trend", "autumn_shift_trend")]])

# ---- 5. Diagnostics and sensitivity -----------------------------------------------------------------
# trend_diagnostics(): within-sensor era trends (no harmonisation) vs the harmonised trend, residual
# offsets per cluster and their dependence on greenness (flags). aspect_diagnostics(): pole- vs
# equator-facing contrasts by era and in shared years (for slope-aspect questions).

td <- trend_diagnostics(cube)
td$flags
ad <- aspect_diagnostics(cube)

# Sensitivity on a pixel subset (~3000 px each; compare with the main run at the same pixels):
#  - "global": the global prior's offsets without the local pair update;
#  - 1999-2026 only (ETM+ / OLI era): the TM era's influence.
s_glob <- trend_sensitivity(cube, "global", workers = workers, memmax = memmax)
fit_trends(cube, year_range = c(1999, 2026), pixels = 3000, suffix = "_y99", workers = workers, memmax = memmax)

# Report per landscape (the main product and its flags): median trends, share |z| > 2, the correction
# used (so$priors version, offsets, sources), the sensitivity differences and the diagnostics flags.
site_report(cube)

# ---- 6. Relative change (what kind of change, and where) ---------------------------------------------
# Independent of the harmonisation: every scene is compared with itself (scene intercept, the year's
# general timing, and the sensors' level-dependent differences estimated from shared years), so each
# pixel's position relative to its landscape can be followed in indices whose absolute values cannot be
# harmonised (brightness, water, red-green ratio). Per season-year a smoothed relative position (random
# walk with heavy-tailed steps) and the year's departure from it; per period (default 5 years) means and
# changes; breakpoint candidates (largest persistent step) and episodes (largest one-year departure).
# Landscape-wide change is invisible by design: read these maps beside the trend maps.
# relchange_diagnostics(): share of steps / episodes per year (spikes at sensor changes are artefact
# signatures) and association of the total change with level and slope orientation.

relative_change(cube, workers = workers, memmax = memmax)
rd <- relchange_diagnostics(cube)
rd$summary
rc <- rast(ruska_file(cube, "relchange_ndvi.tif"))
plot(rc[[c("change_total", "change_total_z", "break_year", "episode_year")]])

# Annual maps of significant drops: per season-year the pixels whose NDVI fell clearly below their own
# level in the years before, relative to the landscape (z < -3 and >= 0.03 NDVI): outbreaks, browning,
# disturbance, whether they pass or last.
# results/drops_relchange_ndvi.tif (drop size, 0 = tested and no drop, NA = no data), area per year in
# summary/drop_area_relchange_ndvi.csv, figures/drop_area_* and drop_maps_*. source = "anomaly" (after
# fit_pixels(n_draws > 0)) gives absolute drops against the typical value instead (landscape-wide dry
# years count); source = "abrupt" the within-season drops of drops.tif (rare with Landsat).
drops <- annual_drops(cube)
drops[drops$share > 0.01, ]

# ---- 7. Where greening happens: treeline and environmental drivers ------------------------------------
# site_predictors(): topography (elevation, slope, aspect at pixel and hillside scale, topographic position,
# wetness index, solar radiation), distance to streams and water, land cover and tree cover around, snow
# (snowman's snow_variables.tif) and kinos' snow trends where they exist, elevation above the treeline:
# results/predictors.tif. find_treeline(): the elevational treeline as in kinos (summary/treeline.csv).
# treeline_greening(): greening profile across the treeline (25 m bands, spatial block bootstrap) and tests
# (tundra above vs forest below, near zones, ecotone hump, peak elevation). greening_drivers(): a GAM per
# response with precision weights (trend SEs), a broad location smooth and spatial block CV; importance,
# response shapes, fit (summary/drivers/, figures). The same for typical values: response = "typical".

site_predictors(cube)
tl <- find_treeline(cube)
tg <- treeline_greening(cube, vars = c("ndvi", "nirv"))
gd <- greening_drivers(cube, vars = "ndvi")                       # trends (per decade)
gt <- greening_drivers(cube, response = "typical", vars = "ndvi")  # typical values (predictors for SDMs)
# Own layers (grazing, geology, soil ...): greening_drivers(cube, extra = list(grazing = "grazing.tif"))

# ---- 8. Summary and clean-up ---------------------------------------------------------------------------
# The report again, now with every product in place: it (re)writes summary/ (site.csv, years.csv,
# landscape_trends.csv, sensor_offsets.csv, figures, provenance). Over many sites:
#   s <- collect_summaries(Sys.glob(file.path(base_dir, "*", "ruska", "summary")), c("site", "landscape_trends"))
# Once nothing else needs the observations (kinos, further runs), clean_ruska() removes the cube folder and the
# side runs and keeps results/ and summary/ (dry run first). "yearly" also drops the per-year relative-change
# layers (~90 % of relchange_*; the period changes, breaks and episodes stay).

site_report(cube)
clean_ruska(cube, "archive")                      # dry run: what would be removed, and how much
# clean_ruska(cube, c("archive", "yearly"), dry_run = FALSE)
