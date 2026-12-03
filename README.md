# ruska

Modelling multi-index land-surface phenology and trends with Sentinel-2 and Landsat.

*Ruska* is the Finnish word for the autumn colours of the northern fells. The package models, pixel
by pixel, the typical annual cycle, the annual anomalies and the long-term change of greenness,
moisture and autumn colour indices from satellite image time series.

The package is in early development. The data cube (stage 0) and the screening of contaminated
observations (stages 1-2) are in place; the phenology models are next.

## Installation

```r
# install.packages("remotes")
remotes::install_github("poniitty/snowman")   # download and classification
remotes::install_github("poniitty/ruska")
```

## Workflow

### 1. Download and classify the imagery with snowman

```r
library(snowman)

site     <- "kilpisjarvi_5km"
base_dir <- "/scratch/<project>/ruska_data/S2"

image_df <- extract_sentinel2(aoi = list(lon = 20.817705, lat = 69.063719), site_name = site,
                              aoi_size = 2.5, start_date = "2015-07-01", end_date = "2026-11-30",
                              minclouds = 90, min_clear = 0.05, bands = "all",
                              base_sentinel2_dir = base_dir, workers = 16)
calc_predictors_s2(image_df, site_name = site, base_sentinel2_dir = base_dir, workers = 8)
classify_sentinel2(image_df, site_name = site, base_sentinel2_dir = base_dir, workers = 8)
```

Keep the images after classification: ruska reads the reflectances from them.

The classification is optional but recommended: its cloud and snow probabilities detect snow and
cloud over snow better than SCL in snowy landscapes. Without it, use
`build_cube(..., classification = "none")`, and the masks rest on SCL and spectral snow tests.

### 2. Build the data cube

```r
library(ruska)

cube <- build_cube(site, base_dir, workers = 8)
cube
```

The cube is one multi-layer GeoTIFF per variable (reflectance bands, SCL, snowman cloud, snow and
water probabilities, distances to cloud and snow) with one layer per scene, in
`<base_dir>/<site>/ruska/cube`.

### 3. Look at pixels and blocks

```r
# one pixel's time series with indices and quality weights
ps <- pixel_series(cube, x = 492500, y = 7665500)
plot(ndvi ~ date, data = ps[ps$weight > 0, ])

# a block of rows as pixel x scene matrices
blk <- read_cube(cube, row = 1, nrows = 50)
w   <- qa_weights(blk)                         # 0/1 weights from SCL, snowman and buffers
ind <- calc_indices(blk$refl, default_indices())
```

`qa_weights()` sets the masking thresholds (accepted SCL classes, snowman probabilities, buffers
around clouds and snow, minimum sun elevation) without rebuilding the cube.

### 4. Screen the observations and cluster the pixels

```r
screen_cube(cube, workers = 8, memmax = 3)   # baselines, screening, water mask; writes screen.tif, baseline.tif, water.tif, screen.rds
cl <- cluster_pixels(cube, n_clusters = 12)

ps <- pixel_series(cube, cell = 125000)   # now with the screening code and the baselines
plot(ndvi ~ date, data = ps, col = c("grey80", "black")[ps$weight + 1], pch = 16, cex = 0.6)
```

The screening fits a robust seasonal baseline for every pixel and rejects observations that depart
from it *transiently*: brightened blue (haze, thin cloud), darkened NIR and SWIR (shadow) or a
combined departure, while departures that persist over weeks (e.g. a drought summer) are kept.
Observations that Sen2Cor flags as cloud shadow, cirrus or dark area, or that lie next to clouds, are
uncertain: they are kept when they agree with the baseline. When reading, `read_screen()` also
rejects observations whose neighbourhood (within 300 m, in the same scene) is mostly contaminated, and
whole scenes that are contaminated nearly everywhere. Codes: 1 clear and kept, 2 uncertain and kept,
11 bright, 12 dark, 13 other, 14 local or whole-scene flag, 15 atmospheric over-correction,
16 snow-mixed, 0 rejected by the quality layers.

`screen_summary(cube)` counts, block by block, what each test and flag removes, overall and by month.
Reading the whole cube at once with `read_screen(cube)` is possible but needs memory for a
pixels x scenes integer matrix (about 1 GB for 250 000 pixels and 900 scenes); downstream stages read
it in blocks.

### 5. Cluster priors, pixel models and phenology metrics

```r
cluster_priors(cube, workers = 8)              # cluster timing shifts and level anomalies per season-year
                                               # (passes until the shifts settle, at most 12)
tune_smoothing(cube, workers = 4)              # optional: smoothness per index from held-out scenes;
                                               # fit_pixels() then uses it (smoothing.rds)
fit_pixels(cube, workers = 8)                  # writes metrics_<index>.tif, fit_<index>.tif, support.tif
# smoothness of each pixel's own season-year curves by index: the default lets the colour indices
# follow their sharp autumn peaks; e.g. fit_pixels(cube, lambda = c(100, psri = 1, mari = 3))

m <- terra::rast(file.path(cube$dir, "metrics_ndvi.tif"))
plot(m[["2022_spring_shift"]])                 # days later (+) or earlier (-) than typical in spring 2022
plot(m[["2022_mean"]] - m[["typical_mean"]])   # season-mean NDVI anomaly of 2022

pf <- pixel_fit(cube, cell = 125000)           # one pixel's fitted curves and observations

site_report(cube)                              # data per season-year, convergence, drops, warnings, plots
```

`site_report()` is the first thing to look at for a new site. It tabulates every season-year (scenes,
kept observations per pixel, landscape shifts, level and peak anomalies, share of pixels with abrupt
drops), the clusters and the convergence of the shifts, writes a few plots (`report/` in the cube
directory: data and shifts per year, drops, maps of the clusters and typical curves, spring shift maps)
and lists warnings in plain language: shifts still changing, undetermined phases, data-poor years,
drops in more than 1 % of the pixels (a possible outbreak or frost event), small clusters, many
whole-scene flags.

`memmax` (GB per worker, default 2) sets the block size of `cluster_priors()` and `fit_pixels()`; with
`w` workers plan for about `w * memmax + 4` GB in the session (e.g. 8 workers and `memmax = 3` in a
32 GB session).

Time runs continuously; season-years start in the middle of the landscape's longest gap in
observations (in the north, mid-winter), so no calendar year is assumed. Years mostly differ in
*timing*: the same season comes earlier or later. Each season-year of a pixel is therefore modelled as
its typical curve shifted in time, separately in spring (before the pixel's peak) and in autumn (after
it), plus a smooth level anomaly and a small remaining deviation of its own. The shifts and level
anomalies of the pixel's cluster in that year are the prior; the pixel scales them (sensitivities `tau`
and `b`) and adds its own. Because a shift acts through the slope of each pixel's own typical curve, a
landscape-wide early spring moves a late snowbed's green-up at the snowbed's own time. The typical
curves are refitted on time-aligned observations (curve registration), so they keep the shape of one
season instead of the blurred average of shifted seasons.

The curves are meant to be realistic rather than to follow every observation. The typical curve of
a greenness index has a single peak in the season (a shape constraint) and is fitted with robust
weights, and a greener or browner summer scales the pixel's own seasonal amplitude instead of adding a
free-form curve, so it vanishes outside the season and adds no wiggles. Peak value and peak day are
therefore not driven by noise on the summer plateau. To check smoothing choices, hold out whole scenes
rather than random observations:

```r
hs <- holdout_scenes(cube, share = 0.1)
cluster_priors(cube, exclude_scenes = hs, workers = 8)
calibrate_pixel_model(cube, vars = c("ndvi", "mari"), lambda = c(30, 100, 300), mu = c(0.3, 1, 3))
cluster_priors(cube, workers = 8)              # then refit the priors with all scenes
```

Abrupt drops in greenness, such as moth defoliation, frost damage or grazing, are flagged. A drop is a
run of observations well below the pixel's fit, starting after the pixel had reached normal greenness
that season, so a late green-up or a drought that keeps a pixel low from the start is not a drop, and a
dip the index recovers from within 20 days (hazy scenes that slipped through) is not one either. The
season-year curves follow the realised dynamics, drops included (the drop's observations are not
down-weighted as outliers), and `drops.tif` records the day each drop starts, its size and the number
of low observations. With `fit_pixels(drop_exclude = TRUE)` the curves describe the undamaged phenology
instead. Cluster level anomalies are estimated robustly, so a damaged patch does not pull down the
undamaged pixels of its cluster, while a cluster-wide drought still moves the level.

```r
d <- terra::rast(file.path(cube$dir, "drops.tif"))
plot(d[["2023_drop_size"]])
```

For the autumn colour indices (PSRI for yellowing, mARI for reddening) the metrics describe the colour
season relative to each pixel's own mid-summer (the day of its NDVI peak that year): `summer`, `peak`,
`peak_doy`, the colour intensity `amp` (peak minus summer) and `amp_rel` (relative to the summer level,
comparable across canopy densities), `up_doy` and `down_doy` (above half the intensity) and `days`.
Colour timing is reported only where there is clear colour; the intensity is reported everywhere.

```r
mp <- terra::rast(file.path(cube$dir, "metrics_psri.tif"))
mm <- terra::rast(file.path(cube$dir, "metrics_mari.tif"))
plot(log2(mp[["typical_amp"]] / mm[["typical_amp_rel"]]))   # yellow (+) vs red (-), up to a constant
```

In data-rich years the pixel's own data dominate; in data-poor years the cluster prior carries the
estimate, which is why every pixel-year also gets a data support layer (`support.tif`, kept
observations within the season window) and standard errors (`uncertainty_<index>.tif`). The standard
errors come from posterior draws of each pixel-year's own shifts and level curve: every draw rebuilds
the year's curve and its metrics, and their spread is the standard error (e.g. `2022_up_doy_se`). The
data shares (`2022_spring_share`, `2022_autumn_share`, `2022_level_share`) say how much of the
pixel-year comes from its own observations rather than its cluster: near 0, the year's anomaly at that
pixel is essentially the cluster's. The standard errors describe pixel-level precision given the
cluster's estimates, not errors shared by a whole cluster-year, and they make good weights for trends.

```r
u <- terra::rast(file.path(cube$dir, "uncertainty_ndvi.tif"))
plot(u[["2022_up_doy_se"]])                    # standard error of the green-up day in 2022 (days)
plot(u[["2022_spring_share"]])                 # 0 = cluster prior only, 1 = pixel's own data
```

Experimental options of `cluster_priors()`: `rates = TRUE` also estimates the *speed* of green-up and
senescence of every cluster and season-year (a spring rate of 0.1 stretches the green-up by about 10 %
around its half-way day), and `scene_offsets = TRUE` removes small scene-wide artefacts that the
screening lets through. Neither improved the Kilpisjarvi results (see their help pages), so both are off
by default; they may pay off at sites where years differ strongly in the speed of the season or where
scenes carry strong artefacts. Metrics per season-year: `mean`, `peak`, `peak_doy`, `up_doy`
and `down_doy` (half-way between the season-edge value and the peak), `spring_shift` and
`autumn_shift` (days), and the same curve metrics for the typical curve (`typical_*`). The additive
model of earlier versions remains available with `cluster_priors(timing = FALSE)` and
`fit_pixels(timing = FALSE)`.

### Indices

| Index | Bands | Describes |
|---|---|---|
| NDVI | B04, B08 | greenness |
| NIRv | B04, B08 | greenness x NIR, closer to productivity |
| NDMI | B08, B11 | canopy water content |
| PSRI | B02, B04, B06 | autumn yellowing (carotenoids / chlorophyll) |
| mARI | B03, B05, B07 | autumn reddening (anthocyanins) |
| RCC, GCC | B02, B03, B04 | red and green chromatic coordinates, as in PhenoCam |
| CIre | B05, B07 | red-edge chlorophyll |

See `ruska_indices()`.

## Trying it without data

`simulate_s2_site()` writes a synthetic site in snowman's format, with known phenology (birch forest
with yellow and heath with red autumn colours, meadows, barren ground, a lake), a drought year and
realistic contamination (clouds, haze, shadows, partial snow) detected imperfectly by SCL and the
classifier:

```r
truth <- simulate_s2_site(tempdir(), nrow = 40, ncol = 40)
cube  <- build_cube("synthetic", tempdir())
```
