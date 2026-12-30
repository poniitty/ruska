# ruska: notes for development

ruska fits pixel-wise, multi-index land surface phenology to Landsat (1984-) and Sentinel-2 (2015-) images, and for Landsat
the trends of greenness, their events, and their links to snow, weather and terrain. snowman (github.com/poniitty/snowman)
downloads, places and classifies the images; kinos (github.com/poniitty/kinos) adds daily snow and weather.

This file holds what has to be known to work on the package. The reasons, tests and numbers behind it are in
[`dev/history.md`](dev/history.md) (270 kB, in the order in which things were decided). **Before changing a method, search it
for the function or the setting**: many obvious alternatives have been tried. When a method changes, add a dated entry at its
end and correct this file. What users need is in README.md (workflow), OUTPUTS.md (every file, layer and column) and NEWS.md.

## Working conventions

- R only: base R, terra, Matrix, future.apply. Few dependencies; compiled code only for a considerable gain in speed. snowman,
  kinos and mgcv are in Suggests.
- The code is run interactively in RStudio Server sessions on CSC Roihu, not as Slurm batch jobs. Parallel work: `future`
  multisession, one block of rows or one scene per task, blocks sized from `memmax` (GB per worker). `set_workers()` keeps every
  worker to one thread and to the job's cores.
- Work goes on branches with pull requests, which the maintainer merges after testing on real data on Roihu.
- Every method gets a test on a synthetic site with known truth (`simulate_s2_site()`, `simulate_landsat_site()`).
  `test-three-packages.R` runs snowman, kinos and ruska one after the other on a small synthetic site with the calls of
  `inst/scripts/run_full_site.R`: keep that script in step with the functions.
- Parallel workers load the **installed** ruska: reinstall after a change, before the tests or any parallel run.
- Help pages: roxygen2 7.3.1. Version 8 rewrites DESCRIPTION and drops the S3method lines of NAMESPACE: generate the pages in a copy
  and take over only the `.Rd` files.
- A changed layer, column or file name also changes OUTPUTS.md, `report_results()` and maybe kinos.
- Real-data tests are expensive (a 150 x 150 px Landsat site with 1100 scenes: about an hour on two cores). Compare methods on whole
  held-out scenes (`holdout_scenes()`), never on random held-out observations: scene artefacts look predictive there.

## Principles agreed with the maintainer

- **The curves follow what the index really did**, whatever the cause. Damage, harvest or fire is flagged (`drops.tif`,
  `events.tif`), not removed. Local events must not move the cluster priors (robust weights).
- **No climate data in the phenology models**; snow only excludes observations. Climate comes in afterwards
  (`climate_response()`, `greening_drivers()`), otherwise the analyses would be circular.
- Realism before a close fit: a typical season has one peak and no wiggles; years differ by an earlier or later spring and autumn and
  by a lower or higher season. The flexible mode (no timing, any shape) is for places where this does not hold.
- All biomes and both hemispheres: time is continuous, season-years are defined per landscape, no calendar-year assumptions.
- No trends from Sentinel-2 (too short). Landsat trends are meant for natural, mostly tundra areas.
- The sensors are harmonised inside the statistical model and per site, with a global prior; no fixed global coefficients. An
  offset that only the continuity of the trend could identify stays at the prior.
- Values without support are withheld rather than reported (timing metrics above all), and every product carries its data support or
  standard error. Errors allow for autocorrelated years. Results name the period that they describe.
- Drivers of greening: elevation (not the distance to the treeline), a treeline belt only where the site clearly spans the line,
  land cover, terrain, TWI, mean snow duration and its change. No distance to streams, no tree share, no location smooth by default.

## Files

- **snowman, read** (`<base>/<site>/`): `imagery/<scene>.tif` (INT2U, 0 = no data, 65535 = saturated; Landsat Collection 2 digital
  numbers with QA_PIXEL and QA_RADSAT, Sentinel-2 bands with SCL), the scene table `imagery/lss_final.csv` or `s2s_final.csv` (with
  `geo_*`, the result of `snowman::locate_landsat()`), `classifications/<scene>.tif` (class and probabilities in %, INT1U),
  `predictors/` (COPDEM or ALOSDEM, slope x 100, ESALC, ESAW), `snow_variables.tif`. Sentinel-2 from processing baseline 04.00 (25
  January 2022): 1000 is subtracted from the digital numbers.
- **kinos, read** (`<site>/kinos/`): `weather/cells.csv` and `daily.csv.gz`, `results/maps/{sdd,onset,scd}_annual.tif` (days of the
  hydrological year, which is named by the year it ends in; melt-out of 366 or more: the snow survived), `kinos.rds`. Join yearly
  tables of the two packages by `kinos_year` in `years.csv`, not by the year's number (southern hemisphere).
- **Written** (`<site>/ruska/`, R/paths.R): `cube/` (working data, rebuildable), `results/` (maps and products, side runs with a suffix
  in `results/sensitivity/`), `summary/` (tables with a `site` column, figures, provenance). Find files with `ruska_file()`; write
  with `out_path()`. `clean_ruska()` removes parts, `<site>/report/` is the report of kinos and ruska (`report_results()`).

## The steps

`inst/scripts/run_full_site.R` shows them in order. Defaults are those of the functions; the points below are the ones that are easy
to get wrong.

| Step | What it does, and what to know |
|---|---|
| `build_cube()` | Reflectance and quality stacks in row strips, scene table. Landsat bands are stored under the nearest Sentinel-2 names and scale, so everything after it is common. Rebuilds itself when snowman's files change. `geometry_check()` takes over snowman's geolocation; its own image comparison is only for sites without it and for Sentinel-2 |
| `screen_cube()` | Stage 1: robust cyclic baseline per pixel. Stage 2: every observation against its trusted neighbours within 20 days (two passes), flags for local and scene-wide haze. Only transient departures are removed. Masks water, shores, built-up land and fields. The final codes are cached (`codes.tif`) |
| `cluster_pixels()` | Clusters of similar typical curves (`features = "curve"`; `"shape"` groups by shape instead of greenness), classes water / static / weak / seasonal / flexible. Static pixels get no model |
| `sensor_offsets()` | Landsat only, `sensors.rds` version 7. Classes TM0 (before 1999), TM, ETM, ETMd (from 2020), OLI (reference), OLIe (evening passes in the high Arctic). Offsets are functions of the NDVI level and the season, from scene pairs within 3 days, else from shared years (at least 3), combined with the global prior (988 areas, `inst/extdata/`). Plus: shade-darkness surface (looked up by the pixel's own brightness, not the observation's), sun timing, periods of Landsat 5, offsets of a few metres, sharpness. `sensor_robustness()`, `trend_diagnostics()`, `modis_check()` and `sensor_pairs()` test it |
| `cluster_priors()` | Per cluster and season-year a spring and an autumn shift and a level curve, robust, from NDVI timing. The landscape's shifts are the modes of a profile of the objective (`shift_profile()`), because the linearised passes stay near their start; a phase whose error is above 7 days is undetermined and takes the value of a line through the years. At least 10 000 pixels |
| `tune_smoothing()` | Optional: lambda per index on held-out scenes; seasonal or flexible mode per cluster by held-out error |
| `fit_pixels()` | Per pixel y = typical curve(day - shift) + shared level + own smooth curve. Lambda 100 for NDVI (needed to find drops), 3 for PSRI, 10 for mARI; mu 0.1, or local damage before the peak is shrunk away. `n_draws` posterior draws give the errors. Timing metrics are masked where the season is weak, the error large, or no season comes back (`max_timing_sd`) |
| `typical_features()`, `colour_summary()`, `snow_dates()`, `extract_points()` | Typical seasons as predictors, autumn colour, melt-out and snow-on days (an output, never an input of the model), curves at points |
| `trend_period()`, `fit_trends()` | Period: first observed year from which every ten years have at least 30 % observed ones, 15 years at least. Trends of timing, amplitude and level inside the phenology model: the clusters' own trends are taken out of the priors, every year weighs the same, prior widths by EM. Landscape errors include the shared parts and the sensor offsets. Peak and amplitude trends are flagged unreliable with fewer than 5 determined early years |
| `sen_trends()`, `fit_era_trends()`, `trend_sensitivity()` | Checks: rank-based, within one sensor, with other corrections or periods |
| `relative_change()` | Change relative to the landscape, without any harmonisation; paths with fat-tailed steps, episodes, breaks |
| `annual_drops()`, `recovery()`, `event_trends()` | Years below a pixel's own earlier level (`baseline = "before"`, so that lasting drops are found), what came back, and the part of the trend that the events make, against the undisturbed pixels of the cluster |
| `climate_response()` | Models of the yearly timing and greenness on kinos' weather and melt-out, chosen by blocked cross-validation, block permutation (4 years); the trend that the weather does not explain |
| `site_predictors()`, `find_treeline()`, `treeline_greening()`, `greening_drivers()` | Predictor maps, tests at the treeline, GAMs with spatial block cross-validation and errors from a block jackknife |
| `site_report()`, `report_results()`, `collect_summaries()` | Tables, figures and warnings; the joint report with kinos; tables of many sites together |

Other sizes to know: 5 km Landsat site (28 000 px, 600-1100 scenes) 20-50 min on 8 workers. At high latitudes autumn timing is
weakly determined; in the tropics no season may come back, and then only level trends remain.

## Open points

- Level trends are uncertain by about 0.005-0.01 NDVI per decade at a single site because of the harmonisation, more where Landsat 7 or
  5 hardly overlap Landsat 8 (high Arctic). The errors of the level shape, haze, sun-timing and shade terms are not in the standard
  errors of the trends, nor is that of the sharpness.
- Late Landsat 7 at low latitudes reads NIRv too low (the timing term is additive; observations with the sun more than 15 degrees
  lower than Landsat 8's are left out). At Toolik its NDVI pairs disagree with the correction.
- Haze over several days passes the screening (`scene_check()` reports it). Cast shadows are not modelled. Evergreen canopies change
  with the sun's height, not only with the season.
- Trends are linear by construction; abrupt lasting shifts are only seen by `relative_change()` and `annual_drops()`.
- Metrics of a second growing season have no standard errors.
- Validation against ground data (PhenoCam, field data) is still to come. The maintainer repeats all validation runs when the
  three packages are final.
