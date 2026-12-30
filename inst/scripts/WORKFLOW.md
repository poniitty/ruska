# Landsat greening trends: the whole workflow (first draft, 2026-12-14)

From satellite imagery to per-pixel phenology trends with harmonised sensors, for many tundra and
alpine landscapes. Two parts: (A) the global sensor model, built once from scene pairs worldwide;
(B) the per-landscape workflow, run for each region. All in R, interactively on Roihu (RStudio Server).

```
A. Global sensor model (once; update when new pairs come)
   A1 sample pair points (pair_sample.R)  ->  A2 pair chips (run_pair_sampling / pair_extract.R)
   A3 pair cells (pair_analyse.R)  ->  A4 binned pixel differences (pair_bins.R)
   A5 joint model (fit_global_model.R)  ->  inst/extdata/sensor_prior_global.csv
                                            inst/extdata/sensor_shade_surface.csv
B. Per landscape (run_landsat_trends.R)
   B0 snowman: extract_landsat, calc_static_predictors, locate_landsat, calc_predictors, classify_landsat
   B1 build_cube, screen_cube, terrain_layers, cluster_pixels
   B2 sensor_offsets  (global prior + shade surface + the landscape's own pairs)
   B3 cluster_priors  B4 fit_trends  B5 diagnostics and sensitivity  B6 report
```

## A. The global sensor model

**Why one global model.** Landsat TM, ETM+ (and ETM+ after its 2020 orbit drift) and OLI differ in
band passes and in their surface-reflectance processing (LEDAPS vs LaSRC). The differences in NDVI are
of the size of decadal greening (TM - OLI about -0.07 at NDVI 0.5), so a trend analysis is only as good
as its correction. Within one landscape the overlap of sensors is often short or thin, and local
estimates scatter more than their standard errors suggest (each pair carries its own conditions). So
the correction is built from pairs of near-simultaneous scenes (<= 3 days apart) in ~800 areas
worldwide, and each landscape's own pairs only update it where they are many.

**A1-A2. Pairs.** `inst/scripts/pairs/pair_sample.R` samples points over all latitudes (equal draws per
|latitude| band, polar bands included; a steep-terrain stratum; avoid earlier points), finds pairs of
scenes of different sensors <= 3 days apart in the Planetary Computer catalogue, and stores a 5 x 5 km
chip of each (bands, QA, atmospheric QA, terrain, sun angles, horizon angles). `pair_extract.R` does the
same from snowman extractions. See `inst/scripts/pairs/README.md`.

**A3. Pair cells.** `pair_analyse.R`: per pair, pixels clear in both scenes; NDVI / NIRv / NDMI differences
binned by level and blue difference (haze) into cells (pair x level bin x blue bin) with band medians.

**A4. Binned pixel differences.** `pair_bins.R`: within each pair, each pixel's difference relative to the
pair's sunlit pixels, by sun incidence (cos i), NIR brightness and pair sun class. This isolates the
part of the sensor difference that depends on the pixel's own darkness and shade.

**A5. Joint model.** `fit_global_model.R` (R/shade.R, R/sensors.R read its outputs):

- Every term except the offset is estimated once from all pairs together, within areas (area intercepts
  absorbed), pairs weighted equally, robustly, with standard errors clustered by area: level slope and
  curvature, haze response (blue difference beyond the sensors' clean-air difference), season shape,
  date difference, late-ETM+ drift. (The earlier per-area fits averaged by random effects gave the
  imprecise areas as much say as precise ones, and their estimates leaned one way: season shape, haze
  slope, level slope and the deep-shade term came out 2-15 x too large.)
- The offset is an area-level quantity: area intercepts are pooled by a random-effects meta-regression on
  landscape greenness and |latitude|; tau (between-area SD) is part of the prior's width. TM - OLI comes
  from (ETM+ - OLI) - (ETM+ - TM) per area.
- The shade-darkness surface: from A4, pooled over all areas with pairs weighted equally, NDVI offset of
  ETM+ and TM beyond the level function, tabulated by cos i x NIR (ETM+ - OLI: about -0.06 at NIR
  0.05-0.1 and -0.19 below 0.05 on shaded slopes, -0.01 / -0.02 sunlit; TM about 1.5 x that; placebo
  Landsat 8 - 9 flat). The pattern looks like additive band differences acting on NDVI as 1 /
  brightness.
- Validation: leave-area-out prediction of held-out areas' pairs (10 folds; offsets from the pooled
  model only): pair RMSE 4-10 % below the previous prior table (NDVI ETM+ - OLI 0.0324 -> 0.0311,
  ETMd 0.0412 -> 0.0373) (`global_model_cv.csv`).

Outputs: `inst/extdata/sensor_prior_global.csv` (version `pairs808-joint-2026-12-14`),
`inst/extdata/sensor_shade_surface.csv` (`pairs781-bins-2026-12-14`). Rerun A3-A5 when the new pair set
arrives; the package then picks the tables up on reinstall.

## B. Per landscape

`inst/scripts/run_landsat_trends.R`, section by section.

**B0. Imagery (snowman).** `extract_landsat()` (1984-2026, all months, LT04/LT05/LE07/LC08/LC09),
`calc_static_predictors()` (COPDEM, Copernicus GLO-30, slope, ESA WorldCover), `locate_landsat()` (geolocation, version
0.3.0 or later: displaced scenes downloaded again at their true place, old Tier 2 scenes without a place set
aside; status in lss_final.csv `geo_status`, the offset left in each image `geo_x`, `geo_y`), `calc_predictors()`
(median images), `classify_landsat()` (cloud, snow, water probabilities). ruska takes this check over; its own
(`geometry_check()`) only runs where it is missing.

**B1. Cube and screening.** `build_cube()` (Landsat bands under Sentinel-2 names and scale, QA as
SCL-like classes), `screen_cube()` (robust seasonal baseline per pixel, transient contamination tests in
two passes, centred per sensor), `terrain_layers()`, `cluster_pixels()` (clusters of similar typical
curves; their year-to-year behaviour is the prior for their pixels).

**B2. Sensor offsets.** `sensor_offsets()`: per index and sensor an offset function relative to OLI
(offset + level shape + season shape + drift + shade-darkness surface for NDVI). Order of evidence:
(1) the global prior at the landscape's greenness and latitude; (2) the landscape's own scene pairs
(<= 3 days; haze term; penalty (1.9 tau)^2 / n_pairs for few pairs) combined by precision; (3) where a
sensor has no pairs, the shared years in 20-day windows; (4) an offset that only trend continuity could
identify stays at the prior (continuity is kept as a diagnostic). Prints prior_z (local pairs vs prior;
message at |z| > 2.5).

**B3-B4. Priors and trends.** `cluster_priors()` (cluster-year timing shifts and level anomalies; the
landscape shifts shrink towards a line for long records), `fit_trends()` (per pixel spring / autumn
timing, amplitude and level trends around a typical curve; equal weight per season-year; SEs from draws
incl. sensor-offset uncertainty). Outputs `results/trend_<index>.tif`, `results/trends.rds`,
`summary/landscape_trends.csv`.

**B5. Diagnostics and sensitivity.**
- `trend_diagnostics()`: within-sensor era trends (no correction) vs the harmonised trend; residual
  offsets per cluster and their dependence on greenness (a flag means the correction's level shape is
  off at this landscape).
- `sensor_pairs()`: observed vs predicted pair differences (near-coincident pairs, model-free check).
- `sensor_robustness()`: placebo satellites / eras, split halves.
- `aspect_diagnostics()`: pole- vs equator-facing contrasts by era and in shared years (for slope-aspect
  questions; the shade-darkness surface is what most affects these).
- `trend_sensitivity(cube, "global")` (offsets without the local pair update) and
  `fit_trends(year_range = c(1999, 2026), pixels = 3000, suffix = "_y99")` (without the TM era): their
  differences from the main run are the structural uncertainty to report beside the SEs.

**B6. Report per landscape.** Median trends and shares with |z| > 2 per index and metric, the correction
(prior version, offsets, sources, prior_z), sensitivity differences, diagnostics flags.

**B8. Where greening happens (2026-12-21).** `site_predictors(cube)` (results/predictors.tif: topography,
wetness index, solar radiation, distance to streams and water, land cover and tree cover around, snowman's snow
variables, kinos' snow trends where kinos ran in the same site folder, elevation above the treeline);
`find_treeline(cube)` (kinos' model, tilt only on sites >= 10 km across); `treeline_greening(cube)` (profile across
the treeline, block-bootstrap tests: tundra vs forest, near zones, ecotone hump, peak elevation);
`greening_drivers(cube)` (GAM per response, precision weights from the trend SEs, broad location smooth, spatial
block CV, importance, response shapes; `response = "typical"` for typical values). Over sites:
`collect_summaries(..., c("treeline_tests_trend", "drivers/drivers_trend_importance"))`.

**B7. What is kept (2026-12-21).** Per site, three folders under `<base>/<site>/ruska/` (`?ruska_dirs`):

| Folder | Holds | Kept? |
|---|---|---|
| `cube/` | per-scene stacks, screening layers and caches, baselines, priors, sensor corrections, pixel fits | working data: removable, rebuildable from snowman's files |
| `results/` | `trend_<index>.tif`, `trends.rds`, `relchange_<index>.tif` (periods, changes, breaks, episodes), `relchange_<index>_years.tif` (per year, ~90 % of relchange), `cluster.tif`, `class.tif`, `water.tif`; Sentinel-2: `metrics_*`, `uncertainty_*`, `support`, `drops`, `snow`, `colour`, `typical_features` | yes (per-year relchange optional) |
| `results/sensitivity/` | side runs with a suffix (`_y99`, `_global`, era trends) | removable |
| `summary/` | `site.csv` / `site.json`, `years.csv`, `landscape_trends.csv`, `timing_support.csv`, `sensor_offsets.csv`, `sensor_sharpness.csv`, `sensor_positions.csv`, `clusters.csv`, `classes.csv`, `shifts.csv`, `trend_sensitivity_*.csv`, `warnings.txt`; `diagnostics/`, `figures/`, `provenance/` (scene tables, priors, sensor corrections as used, ~1 MB) | yes |

`site_report()` writes the summary (every CSV with a `site` column); `collect_summaries()` binds the tables of many
sites. `clean_ruska(cube, "archive")` removes `cube/` and `results/sensitivity/` and keeps the rest
(guarded: summary written, snowman's imagery there for a rebuild, unless `force = TRUE`); `"yearly"` also drops
the per-year relchange layers. Runs before this layout wrote everything into `cube/`: they stay readable, and
`organise_outputs(cube, dry_run = FALSE)` moves them (then `site_report()`).
Sizes (Kilpisjarvi Landsat subset, 150 x 150 px, 1076 scenes; x20 at 20 km): cube folder ~255 MB, relchange 110 MB
(per-year ~95), trends 2 MB per index, summary ~1 MB.

## Status of the draft (2026-12-14)

- Global model: fitted on the 808-area set (A5); the new global pair set (polar bands, steep terrain,
  horizon angles) is to be added (rerun A3-A5 on both sets together).
- Shade surface: NDVI only; NIRv and NDMI have no surface yet (their dark-pixel pattern is smaller in the
  cells: see `global_model_cv.csv`, dark_bias columns).
- Cast shadows (horizon) are not in the surface; the new pair set stores horizon angles for this.
- Test landscapes (9 sites, full B2-B5 with this correction; dev/history.md "Step 5"): runs end to end; the shade
  surface removes most of the earlier pole-slope greening pattern at steep sites; Kilpisjarvi is now robust to
  dropping the TM era. Svalbard (no local pairs) is under-corrected by the prior (residual ETM - OLI -0.056 in its
  shared year; trend 0.038 / decade): high-Arctic sparse landscapes need the polar pair sample in the prior, and
  the report must flag "prior-only" sites whose harmonised trend exceeds every within-era trend.
- Simulator: a true pole- vs equator-slope trend difference is recovered to 80-100 %.
- Memory on 6-GB machines: fit_trends with 1 worker; sensor_offsets(max_obs = 4e5) for > 1000 scenes.

## C. Relative change (diagnostic of the kind of change, 2026-12-14)

`relative_change()` after B1 (needs screening; uses the priors' season axis if there): per index the pixel's
position relative to its landscape, scene by scene, with no sensor harmonisation (scene terms remove what a scene
shares, incl. the sensors' level-dependent differences estimated from shared years). Indices beyond the trend set:
NBR, BITM (visible brightness), SWM (water / bare), RGR (autumn red-green ratio, Landsat) or PSRI / mARI / ARI
(Sentinel-2). Outputs per season-year, per 5-year period and the change between periods, plus the largest step
(persistent break) and the largest one-year episode per pixel. `relchange_diagnostics()`: steps / episodes per year
(spikes at sensor changes = artefact signature), association of the total change with level and slope orientation.
Read beside the trend maps: landscape-wide change is invisible here by design. About 5 min for 22 500 px x 7 indices on
one core (Kilpisjarvi Landsat); the 2004 birch event stands out as an episode there.

`annual_drops()` after it: per season-year a map of significant drops (default the year's departure from the pixel's
own path, z < -3 and >= 0.03; `source = "anomaly"` against the typical value after `fit_pixels(n_draws > 0)`,
`"abrupt"` from drops.tif) and the drop area per year (summary/drop_area_*.csv). Kilpisjarvi Landsat subset: 2004
187 ha (12 % of the tested pixels), 2005 128 ha (10 %), otherwise < 3 %.
