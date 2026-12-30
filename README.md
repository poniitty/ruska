# ruska

Pixel-wise, multi-index land surface phenology from Sentinel-2, and phenology-aware greening trends
from Landsat (1984-).

*Ruska* is the Finnish word for the autumn colours of the northern fells. For every pixel of a
landscape the package models the typical annual cycle and each year's departure from it in greenness,
moisture and autumn colour, and turns them into annual metrics with uncertainties, anomaly maps,
daily curves at chosen sites, autumn-colour summaries, snow melt-out dates and features for vegetation
models. It is built for natural landscapes, tundra first, but runs on any vegetated surface in either
hemisphere.

Two workflows share the same code:

- **Sentinel-2** (2015-): phenology, anomalies, autumn colour and snow products at 10-20 m. Trends are
  deliberately not estimated from Sentinel-2; the series is too short.
- **Landsat** (1984-): long-term greening trends at 30 m, measured as changes of each pixel's seasonal
  curve (earlier or later spring and autumn, a higher peak, an overall lift) rather than of an annual
  statistic, with the TM, ETM+ and OLI sensor differences corrected inside the workflow and their
  uncertainty carried into the trend standard errors. A second, correction-free method maps where
  within a landscape change has been faster or slower. See [Landsat trends](#landsat-trends).

## Installation

```r
# install.packages("remotes")
remotes::install_github("poniitty/snowman")   # download, geolocation and classification
remotes::install_github("poniitty/ruska")
install.packages("mgcv")                       # optional: greening_drivers()
```

Parallel steps run their blocks in `future` worker processes, which load the *installed* ruska:
reinstall after updating the package, before running.

ruska starts from the output files of [snowman](https://github.com/poniitty/snowman): Sentinel-2
reflectance images with Sen2Cor's scene classification (SCL), or Landsat Collection 2 Level-2 surface
reflectance with its quality bands, the scene table, and optionally snowman's per-pixel cloud, snow and
water probabilities, its elevation model (Copernicus GLO-30, `predictors/COPDEM.tif`; ALOS World 3D in
older runs) and land cover (ESA WorldCover, `predictors/ESALC.tif`).

## Running a landscape

`build_cube()` recognises the platform from snowman's scene table, so the first steps are the same for
both. The Sentinel-2 workflow is shown here; the Landsat workflow is under
[Landsat trends](#landsat-trends).

`inst/scripts/run_landscape.R` runs the whole Sentinel-2 workflow on one landscape, from the snowman
files to the products, with comments on each step. `inst/scripts/run_full_site.R` runs one Landsat site
end to end (snowman and kinos if wanted, then ruska), timing every step and continuing where it stopped:

```r
file.edit(system.file("scripts", "run_landscape.R", package = "ruska"))
file.edit(system.file("scripts", "run_full_site.R", package = "ruska"))
```

In short:

```r
library(ruska)
cube <- build_cube(site, base_dir, workers = 8)       # stage 0: data cube
screen_cube(cube, workers = 8, memmax = 3)             # stages 1-2: baselines, screening, masks
cluster_pixels(cube, n_clusters = 8)                   # clusters of similar pixels
cluster_priors(cube, workers = 8)                      # stage 3: season axis, cluster timing and levels
tune_smoothing(cube, workers = 4)                      # smoothness per index and mode per cluster
fit_pixels(cube, workers = 8, memmax = 3)              # stage 4: pixel models, metrics, uncertainties
site_report(cube)                                      # first look: data, convergence, warnings
snow_dates(cube); colour_summary(cube); typical_features(cube)   # products
ex <- extract_points(cube, "plots.gpkg", id = "plot") # daily curves and anomalies at sites
```

Everything runs in R (base R and terra, with `future` for parallel blocks), interactively, for example
in an RStudio Server session. `memmax` is the memory per worker in GB; plan for about
`workers * memmax + 4` GB in the session. The parallel steps lower `memmax` themselves when it would not
fit the job's memory (Slurm or cgroup limit), start their workers single-threaded and spread them over
the job's cores (HPC environments often pin every process to one core).

Every step reads its inputs from the files of the earlier steps, so a session can stop between steps
and continue later; `open_cube(cube_dir)` reopens a cube.

## Method

The method has five stages. Each section says what is done and, briefly, why.

### Stage 0: data cube

`build_cube()` stacks the snowman files into one multi-layer GeoTIFF per band and quality layer (one
layer per scene). It stores reflectances, not indices, so any index can be computed later without
rebuilding. Reflectances of processing baseline 04.00 and later are corrected for their offset. Masks
combine SCL with snowman's cloud and snow probabilities, buffers around clouds and snow, and a minimum
sun elevation. SCL is kept besides snowman because snowman deliberately classifies hazy pixels as land;
snowman is kept besides SCL because it detects snow and cloud over snow much more reliably. The
snowman classification is optional: without it, masks rest on SCL and a spectral snow test.

| Index | Bands | Describes |
|---|---|---|
| NDVI | B04, B08 | greenness |
| NIRv | B04, B08 | greenness x NIR, closer to productivity |
| NDMI | B08, B11 | canopy water content |
| PSRI | B02, B04, B06 | autumn yellowing (carotenoids relative to chlorophyll) |
| mARI | B03, B05, B07 | autumn reddening (anthocyanins) |
| ARI (optional) | B03, B05 | reddening without mARI's NIR factor |
| RCC, GCC | B02, B03, B04 | red and green chromatic coordinates, as in PhenoCam |
| CIre (optional) | B05, B07 | red-edge chlorophyll |

### Stages 1-2: baselines and screening

Cloud masks miss thin cloud, haze, shadows and Sen2Cor's atmospheric over-correction, and a few such
observations distort a pixel's curve badly. `screen_cube()` therefore screens every observation
against the pixel's own data.

- **Robust baseline per pixel** (`fit_baseline()`): a cyclic P-spline over the day of year, pooled over
  years and fitted with robust weights from blue, NIR, SWIR and NDVI together. A first-order penalty
  bridges the snow gap flat; without it the curve overshot in winter. It is a reference for screening
  and clustering, not the phenology model.
- **Transient, not persistent departures.** An observation is judged on its departure from the baseline
  minus the departure of trusted neighbours within ±20 days. Haze and shadow are transient; a drought
  summer lasts for weeks and so is kept. Tests: brightened blue (haze, thin cloud), darkened NIR and
  SWIR (shadow), a combined departure, and over-corrected blue.
- **Uncertain classes are tested, not dropped.** Sen2Cor often calls dense vegetation "shadow" or "dark
  area"; such observations are kept when they agree with the baseline (and get half weight later).
- **Local area flags.** An observation is also rejected when its surroundings in the same scene
  (±300 m) are mostly contaminated. Scene-wide rules threw away the clean halves of partly cloudy
  scenes, so whole scenes are rejected only when contaminated nearly everywhere.
- **Two passes**, so that runs of contaminated scenes do not hide each other as neighbours.
- **Steps are kept**: a dark observation that stays dark in the following weeks (a fire scar, a
  harvest) is real change, not shadow.
- **Masks**: pixels mostly classed water, plus a one-pixel shore ring, are excluded downstream; so are
  built-up land and fields (ESA WorldCover classes 50 and 40, each with a one-pixel ring;
  `mask_built`, `mask_fields`, both on by default), because roads, buildings and crops are not the
  natural vegetation the models assume. On an existing screening, `screen_cube()` renews only the mask
  when its settings change (then rerun `cluster_pixels()` and the later steps).
- **Low sun**: late-season observations with the sun below 20° and blue above red (a low-sun colour
  artefact over snow-free ground) are left out of the models.
- **Darkness**: observations with NIR (B08) below 0.03, or for the colour indices green or red-edge
  below 0.01, are left out of the models. In deep terrain shadow, mostly over bare ground, the ratio
  indices jump about (mARI divides by green and red-edge reflectance); sunlit vegetation is never that
  dark in NIR. The screening already removes nearly all such observations (South Alps subset: 15 of
  5700 dark observations were kept); this rule is a safety net.
- **Large sun deficits** (multi-sensor Landsat cubes): observations taken with the sun more than 15°
  below the reference sensor's typical sun of the day are left out of the models. Only late Landsat 7
  at low latitudes reaches that (Kilimanjaro 2021-2023: 18-32°), beyond the range where the correction's
  sun terms were calibrated; Landsat 8 and 9 cover those years.

`cluster_pixels()` groups pixels with similar baselines (k-means on several indices). Clusters let
pixels share information: what a year looked like for similar vegetation in the same landscape is the
prior for each pixel, and carries data-poor pixel-years.

Before clustering, every pixel gets a class (`class.tif`): water, **static** (bare rock, scree,
glacier, bare soil: typical NDVI peak below 0.15, or seasonal amplitude below 0.04 with a peak below
0.25), weak season (relative amplitude below 0.2: evergreen, sparse vegetation), seasonal, and later
flexible. Static pixels get no cluster, take no part in the priors and are not modelled dynamically;
they still get each year's mean and peak (their typical curve plus the year's median departure), so
level maps stay complete, but no timing or colour metrics. Why: on bare ground, often in shadow, the
curves are flat noise, so their timing values were random and they diluted the clusters' timing. The
rule uses absolute NDVI rather than a signal-to-noise ratio of the stage-1 fit, whose residual scale is
inflated by the blurred baselines (a ratio rule would have classed 18 % of the vegetated Kilpisjärvi
pixels as static). South Alps subset: 12 % static (the bare centre); Kilpisjärvi subset: none.

### Stage 3: season axis and cluster priors

**Season-years without a calendar.** Time runs continuously. Season-years start in the middle of the
landscape's longest gap in observations (the unobserved winter in the north, in either hemisphere),
or, where there is no gap of 30 days or more, at the minimum of the landscape's greenness (tropics,
savannas, Mediterranean). Metrics are computed over the window holding 2-98 % of the observations.

**Years differ mostly in timing.** In seasonal landscapes, a year is mostly the same season earlier or
later (snowmelt, spring temperature), so timing is modelled explicitly instead of as an additive
anomaly. Each cluster and season-year gets a spring shift and an autumn shift in days. A shift acts
through the slope of each pixel's own typical curve, so a landscape-wide early spring moves a snowbed's
green-up at the snowbed's time, not on a common calendar date. Checked against snowmelt, which the
model never uses: landscape spring shifts follow melt-out anomalies (Kilpisjärvi r 0.85, South Alps
r 0.98). Threshold-crossing dates did worse (r 0.63), because they read a greener year as an earlier
one.

**Level anomalies scale the season.** Besides timing, a year can be greener or browner. For greenness
and moisture indices this level anomaly scales the pixel's seasonal amplitude, so it follows the pixel's
own green-up and senescence, vanishes outside the season and cannot add wiggles. Colour indices keep an
additive level.

**Robust and well-behaved estimation.**
- Level anomalies are robust: a damaged patch (moth outbreak) must not pull down the undamaged pixels of
  its cluster, while a cluster-wide drought still moves the level.
- Priors are expressed in "scenes' worth" of information, because thousands of correlated pixels
  overstate it; otherwise standard errors of 0.1 days let any prior vanish.
- Undetermined phases (e.g. no spring imagery in the first year) take the landscape's value; where the
  landscape's own shift is unknown, the value of a line through the known years. A weak prior on its slope
  (20 days over the whole record) keeps a few recent years from carrying it far back.
- The landscape's shifts come from the profile of the objective over a grid of shifts, not only from
  linearised passes. In autumn the objective is often broad or has two minima (an early autumn or a less
  green one), and the passes then depended on their start. A shift known to worse than 7 days (or than the
  years really differ, where that is more) counts as undetermined and does not enter the timing trends.
- Passes continue until no shift changes by more than a day (at most 12), with step caps and damping.
- A grid search gives starting shifts where green-up varies by more than a month (rain-driven savannas).

**Two modes, chosen by fit.** The *seasonal* mode (above) suits landscapes where years shift a common
season. Where the curve shape itself varies (rain pulses, two rainy seasons, grazing, fire, crops), the
*flexible* mode drops the shifts and the one-peak shape and lets each pixel-year follow its data. The
mode is chosen per cluster by held-out prediction error in `tune_smoothing()`, because rule-of-thumb
diagnostics misclassified clusters. At Kilpisjärvi all clusters stayed seasonal; at Serengeti six of
eight went flexible.

### Stage 4: pixel models

`fit_pixels()` fits each pixel and season-year as

    value = typical curve (shifted by timing) + b x cluster level + own anomaly + error,
    timing = tau x cluster shift + the pixel's own spring and autumn shifts.

- **Typical curve: registered and shape-constrained.** The typical curve is refitted on time-aligned
  observations (curve registration), so it keeps the shape of one season instead of the blurred average
  of shifted seasons; shifts measured against the blurred curve came out about half too small. For
  greenness it has one peak in the season (seasonal mode), and for colour indices a summer minimum and
  one autumn peak, both with robust weights. The goal is realistic curves rather than a close fit: a
  typical year has no wiggles, so peak value and peak day are not driven by noise on a summer plateau.
- **Pixel sensitivities.** `tau` scales how strongly the pixel follows its cluster's timing (snowbeds
  may respond more than ridges), and `b` how strongly it follows the cluster's level anomaly.
- **Own anomaly.** A smooth curve per pixel-year (smoothness `lambda`, shrinkage `mu`) carries what is
  local, such as damage before the peak, which cuts the peak rather than causing a drop. `mu` is
  small (0.1) because a strong shrinkage hid such damage.
- **Abrupt drops stay in the curves.** Runs of observations far below the fit (defoliation, frost,
  grazing), starting after normal greenness had been reached and not recovering within 20 days, are
  flagged (`drops.tif`: day, size, observations), and the curve follows them: the curves describe the
  realised dynamics, whatever the cause. `drop_exclude = TRUE` gives the undamaged phenology instead.
  Steps in NDMI and NIR (fires, harvests, grazing) are flagged in `events.tif`, typed as darkening or
  brightening.
- **Continuous curves where there is no winter.** Where the season axis found no winter gap, the own
  curve is fitted as one spline over the whole series and the cluster curves are blended across
  season-year boundaries, so curves do not jump at the boundaries. Where plants are dormant under snow,
  the gap is kept: nothing is observed there and there is nothing to join.
- **Uncertainty.** For each pixel-year the own shifts and own curve are drawn from their posterior,
  and the curve and metrics are recomputed for each draw; the spread is the standard error
  (`uncertainty_<index>.tif`). The data shares say how much of a pixel-year comes from its own
  observations rather than its cluster. These SEs describe pixel-level precision given the cluster
  priors, not errors shared by a whole cluster-year.
- **Data support.** Every pixel-year gets its count of kept observations (`support.tif`), because
  cloudiness correlates with weather and the prior dominates data-poor years.

**Smoothness from held-out scenes.** `tune_smoothing()` chooses each index's smoothness by predicting
whole held-out scenes, not random observations, because random hold-out rewards curves that follow
scene-wide artefacts (haze, illumination). The priors are refitted without the held-out scenes, so no
part of the model has seen them ("honest" tuning). It takes the stiffest candidate within 0.5 % of the
best error, because differences are small and dominated by scene noise. Smoothness is site-specific:
PSRI wanted stiff curves at Kilpisjärvi and flexible ones at Varangerbotn.

### Metrics

Annual metrics per pixel and season-year, and for the typical curve (`metrics_<index>.tif`):

- **Greenness and moisture:** `mean` over the window, `peak`, `peak_doy` (the middle of the days within
  10 % of the peak, so flat tops do not jitter), `up_doy` and `down_doy` (half-way between the
  season's edge and the peak), `spring_shift` and `autumn_shift`.
  - Half-way dates are used because they are the most robust in published comparisons with
    PhenoCam and ground observations. Senescence dates are less reliable than green-up dates
    everywhere, in this package as in operational products.
  - Where the seasonal amplitude is under 20 % of the peak (evergreen canopies, rainforest),
    `peak_doy` and `down_doy` are left out: the peak there can land anywhere on the plateau, e.g. in
    October from sun-angle effects in boreal conifers.
- **Two growing seasons:** where a pixel's typical curve has two peaks (two rainy seasons), each
  season gets its mean, peak, peak day and half-way dates (`s1_*`, `s2_*`). The season-year is split
  at the trough of the typical curve, because rains that merge or fail in single years made seasons
  found year by year jump between the short and long rains.
- **Autumn colour** (PSRI yellowing, mARI reddening), relative to each pixel's own mid-summer (its NDVI
  peak that year):
  - `summer`, `peak`, `peak_doy`; the intensity `amp` (peak minus summer), `amp_norm` (per unit of
    the pixel's seasonal NDVI amplitude, comparable between sparse, mixed and dense canopies) and, for
    mARI, `amp_rel` (relative to its summer level, which follows canopy density through mARI's NIR
    factor).
  - `up_doy` and `down_doy` above half the intensity. Timing is given only where there is clear
    colour; the intensity everywhere.
  - The PSRI peak is searched only while the canopy is present, because litter after leaf fall keeps
    PSRI high.
  - `peak_gap` (days from the colour peak to the nearest kept observation) and `aut_n` show whether
    the short colour peak was actually observed; an unobserved peak is underestimated.
- **Plausibility rules** leave timing metrics (days and shifts) out where they cannot be trusted, while
  the curves and level metrics stay:
  - everywhere where the typical seasonal amplitude is below 3 times the pixel's robust residual scale
    (no season to time);
  - per season-year where the metric's standard error exceeds 10 days;
  - at sites with a dormant winter, for sparse pixels (typical NDVI peak below 0.3) whose typical
    NDVI peak falls in the last third of the season window: an autumn artefact at the edge of bare
    ground, not a season (South Alps: 1.2 % of the modelled pixels, which held 89 % of the green-up
    dates later than day 220).
  A rule on the number of observations in each half of the season (`min_obs`) is available but off:
  at 3 it removed 16-29 % of the Kilpisjärvi and 61 % of the South Alps green-up dates, values with
  standard errors of about 2 days that rest on the cluster priors rather than outliers. The support
  and data-share layers tell how much of a value is the pixel's own data.

### Products

- **`snow_dates()`**: melt-out and snow-on per pixel and season-year from snowman's snow probabilities
  (SCL only for scenes without them).
  - The snow-free season is the pixel-year's longest run of snow-free observations; melt-out is
    bracketed by the last snow observation before it and its first observation, snow-on mirrored
    after it. Brief snowfalls (one observation, or two between snow-free runs at most 20 days apart)
    do not split it, a single false snow-free observation in winter (shadowed snow) does not start
    it, and very dark observations count as unknown. The bracket width gives the standard error;
    brackets wider than 30 days are not dated, and the median over years needs at least 3 dated years.
  - An earlier rule searched melt-out only up to the pixel's NDVI peak. On bare rock and in deep shadow
    that peak can fall on any day, so melt-out was missed (holes) or read far too early (speckle).
  - It is an output only, never a model input, so that phenology and snow stay independent for later
    analyses.
  - Synthetic site: error about 3 days, truth inside the bracket. At Kilpisjärvi the melt-out
    anomalies follow the modelled spring shifts.
- **`colour_summary()`**: the red/yellow balance per pixel-year (log2 of red over yellow intensity,
  each relative to its landscape median) with its standard error.
  - Flags pixel-years whose colour peak was not observed, and colour seasons cut short by early snow.
  - Summarises onset, intensity and balance per season-year and cluster.
- **`typical_features()`**: per pixel, for vegetation models, the typical curve every 10 days for
  each index, the typical metrics, the between-year variability of the annual metrics, the
  sensitivities `tau` and `b`, and median melt-out and its variability.
  - The typical curves are registered normal years, which describe vegetation better than plain
    multi-year averages.
- **`extract_points()`**: daily fitted curves at points (e.g. a GeoPackage of plots), the observations
  the model used, and the metrics with SEs.
  - The anomaly from the typical curve is split into four additive parts: timing or level, shared by
    the pixel's cluster or local to the pixel. A shared anomaly points to the year's weather; a local
    one to the site (microclimate, damage).
  - Also the rate of change, the phenological stage and phase, days since green-up, and the snow
    dates.
  - `summarise_periods()` averages all of this over sampling intervals.
- **`site_report()`**: per season-year data, shifts, anomalies and SEs; convergence; modes;
  screening; events.
  - Plain-language warnings, including haze episodes found by `scene_check()` (scenes sitting well
    below the fitted curves across the landscape, which the screening missed).

- **`report_results(site)`**: one readable report of a site's kinos and ruska results (see
  [Weather, recovery and the results report](#weather-recovery-and-the-results-report)).

### Output files

Each site gets three folders under `<base_dir>/<site>/ruska/`:

| Folder | Contents |
|---|---|
| `cube/` | working data: image stacks, screening, baselines, clusters' priors, sensor corrections, smoothing, pixel model coefficients (`fit_<index>.tif`, `pixelfit.rds`) |
| `results/` | products: `metrics_`, `uncertainty_`, `trend_`, `relchange_` and `drops_<source>_` per index, `support.tif`, `drops.tif`, `events.tif`, `snow.tif`, `colour.tif`, `typical_features.tif`, `cluster.tif`, `class.tif`, `water.tif`, `predictors.tif`, `treeline.tif`; side runs with a suffix in `results/sensitivity/` |
| `summary/` | small tables with a `site` column (`site.csv`, `years.csv`, `landscape_trends.csv`, `sensor_offsets.csv`, `drop_area_*.csv`, `treeline*.csv`, `drivers/`), `site.json`, `warnings.txt`, `diagnostics/`, `figures/` (report plots) and `provenance/` (scene tables, screening, clusters, priors and the sensor correction as used) |

[OUTPUTS.md](OUTPUTS.md) documents every output file, layer and table column, with units and how to read
them. `README.txt` in `results/` and `summary/` lists every file. `ruska_file(cube, name)` finds a file in
any of the folders (and in the cube folder of runs from older versions; `organise_outputs()` moves such
runs into this layout). `collect_summaries(paths)` binds the summary tables of many sites into one
table each.

Daily values are not stored for all pixels (about seven times the size of the coefficients);
`extract_points()` and `pixel_fit()` rebuild any pixel's daily curves.

**Keeping the archive small.** `clean_ruska(cube, what)` removes named parts only, after a dry run by
default: `"intermediate"` (caches), `"sensitivity"` (side runs), `"yearly"` (the per-year layers of
relative change, ~90 % of its size; `annual_drops()` needs them), `"models"` (pixel model
coefficients), `"cube"` (the image stacks; only while snowman's images exist, so it can be rebuilt),
`"workspace"` (the whole cube folder, after `site_report()` has written the summary and provenance)
and `"archive"` (workspace and sensitivity runs: only `results/` and `summary/` remain). Results and
summaries are never removed. Bylot subset (1408 scenes): 422 MB in all, 104 MB after `"archive"`,
31 MB with `"yearly"` too.

### Validation and known limitations

Every stage is tested against a synthetic site with known truth (`simulate_s2_site()`: birch forest
with yellow and heath with red autumn colours, meadows, barren ground, a lake, a drought year,
defoliation, snow, and realistic contamination). On real data the timing was checked against snowmelt,
and the workflow was run on subsets of nine sites around the world, three northern Fennoscandian sites
and one alpine site.

Known limitations:
- **Haze episodes:** multi-day episodes can pass the screening; `site_report()` flags them.
- **Sun angle:** illumination effects in evergreen canopies are not corrected.
- **What the SEs cover:** they are conditional on the cluster priors.
- **Gaps in the SEs:** the two-season metrics have no SEs.
- **Melt-out under canopy:** under dense canopy, melt-out may read early.
- **Terrain shadow:** there is no DEM-based illumination correction. Shadow that varies between scenes
  is screened out, deep shadow is dropped by the darkness rule, and bare ground is static; shadow that
  recurs every year on the same slopes at the same time of the season enters the typical curves.
  `inst/scripts/shadow_check.R` measures with the site's DEM whether kept observations on weakly lit
  slopes are still biased.

## Landsat trends

Greening in tundra and mountains is usually measured as the trend of an annual statistic of Landsat
NDVI, such as the summer maximum, after the three sensor generations have been made comparable with
fixed coefficients. Both steps are biased:

- **Sampling changes over time.** At Kilpisjärvi a pixel had 0.2-3.4 usable summer images a year in
  1984-98 and 9-16 in 2023-26. A maximum from one or two images misses the peak, so rising image
  numbers alone look like greening (Bayle et al. 2024).
- **Timing is mistaken for greenness.** On a fixed date an early year looks greener.
- **The sensors differ, and not by a constant.** TM and ETM+ read NDVI about 0.08 and 0.05 lower than
  OLI at NDVI 0.5, and the difference changes with the greenness of the pixel, the sun, the haze, the
  overpass time and the darkness of shaded slopes. An error of 0.01 in the TM correction makes a false
  trend of about 0.003 NDVI per decade.

`inst/scripts/run_landsat_trends.R` runs the workflow with comments on each step, and
`inst/scripts/WORKFLOW.md` describes the whole chain from imagery to the global sensor model. In short:

```r
library(ruska)
cube <- build_cube(site, base_dir, workers = 8)        # Landsat bands on the Sentinel-2 names and scale,
                                                        # geometry check of every scene
screen_cube(cube, workers = 8, memmax = 3)              # screening (centred per sensor) and masks
cluster_pixels(cube, n_clusters = 8)
sensor_offsets(cube)                                    # sensor correction: global model + local pairs
sensor_pairs(cube)                                      # check: same-day pairs, observed vs predicted
cluster_priors(cube, workers = 8)                       # yearly shifts and greenness anomalies
fit_pixels(cube, workers = 8, n_draws = 10)             # yearly curves and metrics (as for Sentinel-2)
fit_trends(cube, workers = 8)                           # pixel and landscape trends with standard errors
fit_trends(cube, year_range = c(1999, 2026), pixels = 3000, suffix = "_y99")  # without the TM-only era
fit_era_trends(cube, workers = 8)                       # trends within TM, ETM+ and OLI, with era maps
sen_trends(cube)                                        # Theil-Sen trends of the yearly metrics
relative_change(cube)                                   # correction-free relative change
annual_drops(cube)                                      # yearly maps and area of significant drops
trend_diagnostics(cube)                                 # within-era trends, residual offsets, flags
modis_check(cube, "site_modis.rds")                     # optional: harmonisation against MODIS
find_treeline(cube); site_predictors(cube)              # where greening happens:
treeline_greening(cube); greening_drivers(cube)         #   treeline test, environmental drivers
recovery(cube)                                          # recovery after the drops
climate_response(cube)                                  # weather sensitivity (needs kinos)
site_report(cube)                                       # warnings, summary tables, figures
report_results(file.path(base_dir, site))               # one report of the kinos and ruska results
```

Before the cube, snowman's `locate_landsat()` (version 0.3.0 or later) finds the place of every Landsat scene
that can be displaced: such scenes are downloaded again at their true place, and old Tier 2 scenes whose
place cannot be found are set aside (run it after `calc_static_predictors()` and before the classification).
`build_cube()` takes the result over and compares no images itself; its own check (`geometry_check()`) only
runs at sites made with older versions of snowman, and for Sentinel-2. This matters: a scrambled Tier 2 TM
scene reads every pixel at about the landscape mean, and at Kilpisjärvi such scenes alone made bare rock
brown by -0.018 NDVI per decade.

The sensors also differ in position by a few metres. snowman measures this offset in each scene, without
moving the image, and `sensor_offsets()` turns it into one offset per sensor relative to Landsat 8-9
(`geometry_vectors()`). The models correct every observation for it, which matters at sharp edges such as
snowbeds, shores and the treeline.

### What the trend model does

Each pixel has a typical seasonal curve, aligned over years and with one peak. Each year departs from
it by a spring and an autumn shift (days) and by a weaker or stronger season, shared partly by a
cluster of similar pixels and partly the pixel's own. Trends are four gradual changes per pixel and
index: spring shift, autumn shift, seasonal amplitude and overall level, per decade. From the fitted
curves `fit_trends()` reports trends of the season mean (integral), median, peak, amplitude, peak day,
half-way green-up and senescence days and season length, each with its standard error
(`trend_<index>.tif`).

- **Only where the data carry it.** The trend period starts where the record becomes dense enough
  (`trend_period()`: from the first year after which every decade has at least 30 % of its season-years
  seen clear at least once); with fewer than 15 years no trends are estimated at all, and the summary
  says why. Timing metrics and timing trends are left out where a pixel's green-up or senescence day does
  not repeat from year to year (flat or noisy years, e.g. tropical mountains); the season mean, median,
  integral and peak remain.
- **Every observation counts by its place in the season**, so a year with three images in early July
  and a year with fifteen estimate the same quantities; the first leans more on the cluster's yearly
  values. The number of usable observations is written out with every product.
- **Equal weight per year.** Otherwise the image-rich recent decade decides the trend.
- **Trends from the pixel's own data**, with a prior centred on the landscape's mean trend whose width
  is estimated from the data. Cluster trends are removed from the yearly priors, so trend maps do not
  follow the clusters.
- **Weak or irregular seasonality.** Pixels whose relative NDVI amplitude is below 0.2 (bare ground,
  sparse vegetation, evergreen or afroalpine pixels) are fitted without timing: no shifts, no one-peak
  constraint, and only level, mean, median, peak and amplitude trends.
  `cluster_priors(general = "weak")` does the same for whole clusters.

### Sensor correction

Every TM and ETM+ observation is put on the OLI scale before the models see it. The correction comes
from a global model fitted to image pairs taken by two sensors 1-3 days apart (where neighbouring orbit
paths overlap, and while two satellites flew together) in 994 areas worldwide, with Landsat 8 against
Landsat 9 as a placebo. Terms:

| Term | NDVI, ETM+ vs OLI |
|---|---|
| Offset at NDVI 0.5, clean air, OLI's overpass time | -0.048 (late ETM+ -0.044, TM -0.077) |
| Dependence on greenness (quadratic) | largest at middle greenness |
| Season | late summer about 0.01 more negative |
| Haze difference between the scenes (blue band) | -1.4 per unit of blue |
| Overpass time, same for all sensors | -0.008 per 10° of sun-elevation difference |
| Low sun, below 30° | -0.010 per 10° |
| Beyond 68° latitude | -0.011 per 10° |
| Dark and shaded pixels (a surface over NIR brightness and sun incidence) | up to -0.19 |

The table is in `inst/extdata/sensor_prior_global.csv` and `inst/extdata/sensor_shade_surface.csv`
(NDVI, NIRv and NDMI). The shade-darkness surface is looked up by each pixel's own brightness and
shading (its near-infrared baseline on the day, cos i under OLI's typical sun), not by what one image saw:
darkness that comes from a lower sun at acquisition (late Landsat 7 at low latitudes) belongs to the
sun-angle terms, which are the same for all sensors. Pooled between areas, the offsets still differ by about 0.010 NDVI. Each site
starts from the global model and moves away from it only with its own evidence: its own same-day pairs
(penalised when few), then shared years without pairs. Offsets that only trend continuity could
identify are never used; they are reported as a diagnostic, because they absorbed real steps where an
early era was sparse. The correction's uncertainty enters every level trend's standard error through
each sensor's changing share of the observations. `sensor_offsets()` records per sensor the offset,
its source (own pairs, shared years, global model only) and how far the site's data moved it.

The global model predicts the pairs of 180 areas it had not seen as well as a model fitted on those
areas (NDVI error 0.0269 vs 0.0268).

**Sensor classes.** TM0 (Landsat 4-5 before 1999, with no pairs to check it), TM, ETM (Landsat 7 to
2019), ETMd (Landsat 7 from 2020, after its orbit drifted to earlier overpasses), OLI (Landsat 8-9, the
reference) and OLIe (evening OLI scenes, which exist only above about 74°N; their own offset from a
pooled sample of 54 high-Arctic areas and the site's own evening-midday pairs).

**Beyond the offset**, each observation also gets:
- **Landsat 5 by period**: small calibration differences between 1999-2001, 2002-04, 2005-08 and
  2009-11 from ETM+-TM pairs; TM0 inherits the earliest period with its spread as extra uncertainty.
- **Sub-pixel geometry**: each sensor class's median position offset against OLI (a few metres), corrected
  through the slope of the pixel's typical NDVI surface instead of resampling.
- **Sharpness**: TM and ETM+ blur the landscape more than OLI, so as OLI takes over, edges next to dark
  narrow features (roads, streams, snowbeds) seem to green and the features to brown. A term per sensor
  class times the local curvature (Laplacian) of the typical NDVI surface removes 85-90 % of it.

### Checks and sensitivity runs

- `sensor_pairs()`: model-free sensor differences in a site's own same-day pairs, against the model.
- `sensor_robustness()`: placebo satellites (Landsat 9 against 8), placebo eras, split halves.
- `fit_era_trends()`: one trend per sensor (`trend_<index>_era_TM.tif`, `_ETM`, `_OLI`). Sensor offsets
  cancel within one sensor, so these trends do not depend on them. They show the trend shape where data
  are rich, and the OLI trend (2013-) is a recent trend without any correction. The main maps of the key
  metrics per era go to `results/trend_<index>_eras.tif` (`<era>_mean_trend`, `_integral_trend`,
  `_peak_trend` with `_se`, and `<era>_first_year` / `_last_year`) and the landscape trends per era to
  `summary/era_trends.csv` (`era_trend_maps()`).
- `fit_trends(year_range = c(1999, 2026))`: the trend without the sparse TM-only era.
- `trend_diagnostics()`: within-era trends, residual offsets after correction and their dependence on
  greenness, with plain-language flags (`diagnostics/trend_diagnostics.json`).
- `trend_sensitivity()`: trends with an alternative correction on a pixel sample.
- `modis_check()`: compares every Landsat scene with MODIS NBAR of the same day (MCD43A4, from a
  separate extraction), aggregated to 500 m cells; residual offsets per sensor and the trend of Landsat
  minus MODIS test the harmonisation independently of the pairs. At Svalbard, Bylot and Kilpisjärvi the
  harmonised Landsat trend agreed with MODIS within 0.003 NDVI per decade over 2000-2026.
  `apply_modis_offsets()` can fold the MODIS evidence into the correction (off by default).
- Every table of trends, drivers, treeline tests, climate responses and recovery states the season-years it
  describes (`period_start`, `period_end`); the trend maps carry each pixel's `first_year` / `last_year`.
- `fit_trends()` also reports **landscape trends** (`summary/landscape_trends.csv`): the mean pixel
  trend per metric with a standard error that includes the errors shared by the whole site (sensor
  offsets, cluster trends), and whether timing trends rest on enough determined early years.

### Relative change

`relative_change()` compares each pixel, in every image, with what the rest of its landscape shows in
the same image. Whatever affects the whole image cancels: haze, the sensor, the sun, the year's weather
and any error of the sensor correction. What remains is each pixel's position within its landscape,
followed over the years: yearly relative positions with standard errors, changes between 5-year
periods, persistent breaks and one-year episodes (such as insect damage). Indices: NDVI, NIRv, NDMI,
NBR, BITM, SWM and RGR. A change shared by the whole landscape cancels by design, so this maps where
change was faster or slower, not how much the landscape changed. Where it agrees with the trend maps,
a spatial pattern survives two independent treatments of the sensors.

### Annual drop maps

`annual_drops()` maps, for every season-year, the pixels whose index fell significantly below what was
expected, and sums their area (`results/drops_<source>_<index>.tif`, `summary/drop_area_*.csv`,
figures). Three definitions:

| `source` | A drop is | Needs |
|---|---|---|
| `"relchange"` (default) | the year's position within the landscape below the pixel's own level in the years before: outbreaks, browning, disturbance, whether they pass or last; neither slow change nor landscape-wide years count | `relative_change()` |
| `"anomaly"` | the year's season mean below the pixel's typical value: absolute, so a landscape-wide dry year counts too | `fit_pixels(n_draws > 0)` |
| `"abrupt"` | the within-season drops of `drops.tif` (rare with Landsat's few images per season) | `fit_pixels()` |

A drop must lie below `z` = 3 standard errors and be at least `min_drop` = 0.03 index units. Pixels with
too few observations of their own in a year (Landsat 7's scan-line gaps after 2003, cloud edges) are
judged together with the well-observed pixels of the same cluster within 3 pixels (empirical Bayes), so
the maps are not striped; `drops_*_basis.tif` says which pixels were judged so. In quiet years such
pixels are flagged as often as well-observed ones. Kilpisjärvi subset: 2004 228 ha (14 % of the tested
pixels), the mid-2000s geometrid outbreak in mountain birch; 2005 207 ha, of which 47 ha were new; 2013
82 ha (5 %); other years below 4 %. Rises of the same size (`share_rise`), which show the rate of false
alarms, stay below 1 % in every year.

**Events versus smooth trends.** `event_trends(cube)` splits each pixel's trend of the yearly season mean
into a background trend and the effect of its browning events, i.e. of the drops in the relative-change maps
above. All years from the first drop on are compared with the pixel's course without the event: its
cluster's year values plus its own level and slope relative to them, the slope drawn towards the cluster's as
far as the pixel's undisturbed years are few. What these years add to the slope is the events' effect, with
an SE: the drop, the regrowth, and the loss that stays (`legacy`). Bad years of the whole landscape are no
events here (`results/event_trends_<index>.tif`; `summary/event_trends_<index>.csv` with the landscape's
trend, background, effect and event share). Kilpisjärvi subset, NDVI 1984-2026: +0.0043 per decade =
background +0.0056, events -0.0013 ± 0.0002; about 70 % of this comes from the pixels hit by the outbreak of
2004-05, which are still 0.01-0.02 below their course without it.

### Where greening happens

- `site_predictors()`: elevation, slope, aspect at pixel and hillside scale, topographic position,
  wetness (TWI, flow routed on the depression-filled DEM; no distance to streams, whose threshold would not
  mean the same across climates), potential summer radiation, distance to water (also log-scaled), land cover and tree cover around, kinos' mean snow-cover
  duration (or melt-out day) and snow trends, with the forests that kinos leaves out filled from the terrain
  and the nearby open ground (`snow_imputed`), snowman's snow variables, the vertical distance to the
  treeline and a treeline belt (where the site clearly spans the line) (`results/predictors.tif`).
  `snow_scd_change()`: the change of kinos' snow-cover duration over the years of a greenness trend, from its
  yearly maps, forests filled the same way.
- `find_treeline()`: the elevational treeline, with the model of the sibling package kinos (forest share
  by elevation, with aspect and, on sites of 10 km or more, a tilted plane).
- `treeline_greening()`: greening in 25 m bands of elevation above and below the line; tests whether
  greening differs above and below, just above and just below, peaks at the treeline, and where it
  peaks. Pixels are weighted by the precision of their trends; confidence intervals come from a block
  bootstrap over 1 km blocks.
- `greening_drivers()`: per metric a GAM (mgcv) on a large pixel sample with a planned predictor set
  (`default_driver_predictors()`: one predictor per aspect of the environment, on its natural scale;
  elevation always in, the treeline as a zone on top of it; snow-cover duration and, for trends, its
  change over the same years; no tree cover around, which elevation, the belt and the forest class carry). Predictors that the ones before them already
  describe (nonlinear spline R2 > 0.7 with one, or > 0.9 with all together) are left out first
  (`screen_predictors()`, table `drivers_<response>_screening.csv`). A smooth of location is optional
  (`spatial = TRUE`; off by default, as it lowered the block-CV skill). Pixels are weighted by trend
  precision; the output reports model fit with spatial block cross-validation (also of location alone),
  variable importance, response shapes in words and figures, and for trends also typical values as
  responses. Predictors in a landscape overlap (forest, elevation below the treeline and one
  location), so a partial effect can even have the opposite sign of the raw pattern; the figures show the
  raw weighted means beside each partial effect, and flag strongly overlapping terms. Own rasters
  (grazing, geology) can be added with `extra`.

### Weather, recovery and the results report

These steps read the fitted results; weather never enters the phenology or trend models, so the
attribution is not circular.

- `read_kinos()` reads the sibling package kinos' daily ERA5-Land weather of the site (lapse-rate
  corrected to each pixel's elevation) and its yearly snow maps, on the cube grid. kinos maps snow only
  in the open; forest pixels are filled from the terrain and the nearby open ground (`snow_imputed`).
- `climate_response()`: per response (spring and autumn shift, peak and season mean of an index) and
  pixel, the sensitivity to weather features placed by the pixel's own phenology and melt-out: melt-out
  day, temperature after melt-out, frost after melt-out, summer temperature, vapour pressure deficit,
  precipitation and radiation, autumn temperature, winter thaw and rain, and the previous summer. The
  model is chosen at landscape level by blocked cross-validation (with a permutation test), fitted per
  pixel by weighted regression with a linear trend, and shrunk towards the cluster. The observed trend is
  split into a climate-expected part (sensitivity x the trend of the weather) and an unexplained part
  (grazing, people, lagged vegetation change, correction errors). Also the climate and residual
  variability and their autocorrelation, as measures of stability. `results/climate_<index>.tif`,
  `summary/climate_{landscape,terms,pixels}_<index>.csv`.
- `recovery()`: for every pixel and browning event of `annual_drops()` (relative change), the drop
  (resistance), the recovered share 1-2, 4-6, 9-11 and 14-16 years after the low point, and an
  exponential recovery curve; events with too few later years are censored. The low point is the lowest of
  several noisy years, so scatter alone looks like some recovery: compare the shares with `rec_noise`, what
  a pixel that never recovers would show.
  `results/recovery_<index>.tif`, `recovery_<index>.csv.gz`, `summary/recovery_<index>.csv`.
- `report_results(site)` writes one readable report of everything kinos and ruska have produced for a
  site, in `<site>/report/`: `report.md` with its `figures/`, and a self-contained `report.html` (figures
  embedded; share it as one file or print it to PDF from a browser). It opens with headlines and a
  table of quality flags (OK / CHECK / PROBLEM: scene and mask shares, geometry rejections, convergence,
  data-poor years, undetermined timing, sensor offsets and their source, harmonisation diagnostics, haze,
  report warnings; kinos's snow model skill and coverage), then snow and what drives its change (kinos),
  greenness trends and their sensor eras, browning and recovery, treeline and drivers, weather and the
  greenness trend, and an appendix (sensor offsets, warnings, run times and versions). Nothing is recomputed: numbers come from
  the result tables with their periods. Sections whose files are missing are skipped and listed under
  "Not available", so it works for kinos alone, ruska alone, or a partial run, and for a folder gathered
  for sharing. It returns the path with the flags and the missing parts as attributes.

### Validation

- Synthetic sites with known trends (`simulate_landsat_site()`), including sites replaying the real
  image calendars of five Arctic sites with simulated sensor differences: timing trends within 1 day
  per decade; pixel trends r 0.89-0.97 with the truth, 95 % intervals covering 94-100 %.
- A terrain simulation with real overpass times recovers a true difference in greening between north-
  and south-facing slopes to 80-100 %.
- Test sites, 150 × 150 pixels each: Kilpisjärvi, Toolik, Bylot, Togiak, Svalbard, Cairngorms, Pizol,
  Mt Elgon and Kosciuszko. Median pixel trends in peak NDVI +0.008 to +0.033 per decade at six of seven
  sites run so far; trend and relative change agree pixel by pixel at r 0.54-0.90.

Known limitations: before about 2000 most sites have few images, all TM, so full-period trends and their
spatial patterns can depend on the TM correction (report 1999-2026 beside them); the MODIS check cannot
reach before 2000. Above about 72°N,
Landsat 7 stopped imaging soon after Landsat 8 started, so ETM+ and OLI overlap in one or two summers
only and those sites rely on the global model. The trend model assumes gradual change; fires and
outbreaks are flagged, not modelled as breaks.

## Trying it without data

```r
truth <- simulate_s2_site(tempdir(), nrow = 40, ncol = 40)
cube  <- build_cube("synthetic", tempdir())

# Landsat: satellites in turn 1984-, optional band gains per satellite for harmonisation tests
truth_ls <- simulate_landsat_site(file.path(tempdir(), "ls"), nrow = 20, ncol = 20, years = 1999:2020,
                                  sensor_gain = list(LE07 = c(B08 = 0.96)))
cube_ls  <- build_cube("synthetic_ls", file.path(tempdir(), "ls"))
```
