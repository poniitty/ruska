# ruska outputs: files, layers and variables

This document describes the files that ruska writes for a site, and how to read the layers and columns
in them. It covers the files that are meant to be used and those needed to interpret them. It leaves out
the working data in the cube folder, except where a product depends on it.

For the methods behind the numbers, see the [README](README.md) and the help pages of the functions
named here (`?fit_pixels`, `?fit_trends`, ...).

## Contents

1. [Where the files are](#1-where-the-files-are)
2. [Conventions used in every file](#2-conventions-used-in-every-file)
3. [Which file answers which question](#3-which-file-answers-which-question)
4. [Phenology per season-year (Sentinel-2 and Landsat)](#4-phenology-per-season-year)
5. [Long-term trends (Landsat)](#5-long-term-trends-landsat)
6. [Relative change, drops and recovery](#6-relative-change-drops-and-recovery)
7. [Snow, autumn colour and typical features](#7-snow-autumn-colour-and-typical-features)
8. [Climate responses](#8-climate-responses)
9. [Masks, classes, clusters and predictors](#9-masks-classes-clusters-and-predictors)
10. [Treeline and drivers of greening](#10-treeline-and-drivers-of-greening)
11. [Summary tables](#11-summary-tables)
12. [Diagnostics and provenance](#12-diagnostics-and-provenance)
13. [Reading the outputs in R](#13-reading-the-outputs-in-r)
14. [Pitfalls in interpretation](#14-pitfalls-in-interpretation)

---

## 1. Where the files are

Each site gets three folders under `<base_dir>/<site>/ruska/`:

| Folder | Contents | Keep? |
|---|---|---|
| `cube/` | Working data: image stacks, screening, baselines, priors, sensor corrections, pixel model coefficients | Can be removed after the run (`clean_ruska(cube, "archive")`) |
| `results/` | Per-pixel products (GeoTIFF), and a few R objects of settings | Yes |
| `results/sensitivity/` | Side runs with a suffix in the name (e.g. `_y99`, `_era_OLI`) | Optional |
| `summary/` | Small tables (CSV) with a `site` column, `site.json`, `warnings.txt`, `figures/`, `diagnostics/`, `provenance/` | Yes |

`report_results()` writes a combined kinos and ruska report one level up, in `<base_dir>/<site>/report/`
(see [11.6](#116-the-results-report-report_results)).

A cube folder named `cube<tag>` writes to `results<tag>/` and `summary<tag>/`. Every folder has a
`README.txt` that lists its files.

`ruska_file(cube, "name.tif")` finds a file in `results/`, `results/sensitivity/`, `summary/` or the cube
folder, so code does not need to know where a file lives (runs of older versions wrote everything into
the cube folder).

`collect_summaries(paths)` binds the CSV tables of many sites into one table each, by their `site` column.

---

## 2. Conventions used in every file

### Grid and missing values

- Every per-pixel GeoTIFF shares the grid of the cube: CRS, extent and resolution of the snowman site
  (10 m for Sentinel-2, 30 m for Landsat).
- Result rasters are 32-bit float (DEFLATE, PREDICTOR=3). Layer names say what each layer is: read them
  with `names(terra::rast(f))`.
- **NA** means one of:
  - the pixel is masked: water, shore, built-up land or fields (`water.tif`; class 0);
  - the pixel has no model for this metric (e.g. timing of static pixels);
  - a plausibility rule left the value out (see [4.1](#41-metrics_indextif));
  - there was not enough data (e.g. a season-year with no kept observations, a trend with too few years).

### Season-years

- Time is continuous: a **season-year** does not have to be a calendar year. Each season-year starts on
  a fixed day of the year (`season_start_doy` in `site.csv`):
  - in the middle of the landscape's longest period without observations (the unobserved winter), where
    there is one (rule "gap");
  - otherwise at the landscape's greenness minimum (rule "greenness": tropics, drylands, Mediterranean).
- A season-year is labelled with the **calendar year in which it starts**. In the north, with a start
  in mid-winter (e.g. day 26), season-year 2020 is the growing season of 2020.
- Metrics are computed over the **season window**: the days of the season-year that hold 2-98 % of the
  landscape's kept observations (`window_start_doy`, `window_end_doy` in `site.csv`). Season-mean,
  integral and median values refer to this window.

### Days and dates

| Quantity | Unit | Notes |
|---|---|---|
| `*_doy` in `metrics_`, `snow.tif`, `drops.tif`, `events.tif` | Calendar day of the year (1-365) | Wraps at New Year. At sites without a winter gap a season can cross New Year: take differences modulo 365 there |
| `*_doy_trend`, `season_length_trend` | Days per decade | Positive = later / longer |
| `spring_shift`, `autumn_shift` | Days | Timing of that season-year relative to the pixel's typical year. **Positive = later** |
| `<var>_sd_*doy` in `typical_features.tif` | Days | Between-year SD, computed on season days (no New Year problem) |
| `<var>_d<doy>` in `typical_features.tif` | Layer name holds the calendar day | The value is the index on that day |

### Trends, standard errors and significance

- All trends are **per decade** (index units, days, or fractions per 10 years).
- `_se` is a standard error in the same unit; `_z` is a value divided by its SE.
- Pixel SEs describe how precisely that pixel is known. Most of them **leave out** the errors that all
  pixels of a site share (sensor offsets, the cluster's year-to-year scatter). For a site-level
  statement, use the landscape tables (`landscape_trends.csv`), not the share of pixels with |z| > 2.
  See [14](#14-pitfalls-in-interpretation).

### Indices

Indices are computed from reflectance on the fly; the files name them in lower case. Landsat has no
red-edge bands, so PSRI, mARI, ARI and CIre exist only for Sentinel-2. `ruska_indices()` lists them all.

| Index | Group | Formula | Use |
|---|---|---|---|
| `ndvi` | greenness | (NIR - red) / (NIR + red) | Main greenness index; timing of every index comes from it |
| `nirv` | greenness | NDVI x NIR | Greenness scaled by canopy reflectance; closer to productivity |
| `ndmi` | moisture | (NIR - SWIR1) / (NIR + SWIR1) | Canopy and surface moisture, water content |
| `nbr` | moisture | (NIR - SWIR2) / (NIR + SWIR2) | Burn scars, disturbance (Landsat) |
| `cire` | greenness | B07 / B05 - 1 | Red-edge chlorophyll (optional) |
| `psri` | autumn | (B04 - B02) / B06 | Yellowing (carotenoids / chlorophyll) |
| `mari` | autumn | (1/B03 - 1/B05) x B07 | Reddening (anthocyanins); follows canopy density through B07 |
| `ari` | autumn | 1/B03 - 1/B05 | Reddening without the NIR factor (optional) |
| `rcc`, `gcc` | autumn | red or green / (blue + green + red) | PhenoCam-like chromatic coordinates |
| `bitm` | diagnostic | visible brightness | Relative change only (lichen, bare ground bright) |
| `swm` | diagnostic | (blue + green) / (NIR + SWIR1) | Relative change only (wet and bare surfaces) |
| `rgr` | diagnostic | log(red / green) | Relative change only (autumn colour without red-edge bands) |

"Typical" always means the pixel's **typical year**: its multi-year curve, registered for timing (so it
is not blurred by early and late years). In trend files it is the typical year at the reference year
`t0` of the trend model.

---

## 3. Which file answers which question

| Question | File(s) |
|---|---|
| What is the pixel's normal seasonal curve and its timing? | `typical_features.tif`, `typical_*` layers of `metrics_<index>.tif` |
| How did a given year differ (earlier, later, greener)? | `metrics_<index>.tif` (year layers) with `uncertainty_<index>.tif` and `support.tif` |
| Is the landscape greening, and how confidently? | `summary/landscape_trends.csv` |
| Where is it greening? | `trend_<index>.tif` (main), `trend_<index>_eras.tif` (per sensor era), `sen_<index>.tif` (model-free) |
| What kind of change: longer season, higher peak, or a level shift? | `trend_<index>.tif`: `spring_shift_trend`, `autumn_shift_trend`, `amplitude_rel_trend`, `level_trend`, and metric trends |
| Which parts of the landscape diverged from the rest? | `relchange_<index>.tif` |
| Where and when were there browning events? | `drops_relchange_<index>.tif`, `summary/drop_area_relchange_<index>.csv` |
| How much of the trend do the browning events make? | `event_trends_<index>.tif`, `summary/event_trends_<index>.csv` |
| How did pixels recover after them? | `recovery_<index>.tif`, `recovery_<index>.csv.gz`, `summary/recovery_<index>.csv` |
| How do pixels respond to weather, and which part of the trend is climate? | `climate_<index>.tif`, `summary/climate_*_<index>.csv` |
| When does snow melt? | `snow.tif`, `sen_melt.tif` |
| How intense and how red or yellow was the autumn? (Sentinel-2) | `metrics_psri.tif`, `metrics_mari.tif`, `colour.tif`, `summary/colour_summary.csv` |
| Does greening differ across the treeline? | `summary/treeline_tests_*.csv`, `treeline_profile_*.csv` |
| What explains where greening happens? | `summary/drivers/drivers_*` |
| What did the whole site show, in one document? | `<site>/report/report.html` (`report_results()`) |
| Can the results of a year or period be trusted? | `support.tif`, `uncertainty_<index>.tif`, `summary/years.csv`, `summary/warnings.txt`, `summary/timing_support.csv` |

---

## 4. Phenology per season-year

Written by `fit_pixels()`. The pixel model fits each season-year's curve as the pixel's typical curve
shifted in time (spring and autumn separately), scaled in level, plus a smooth own anomaly. Curves follow
what happened, including damage. Metrics come from these curves, not from single observations.

### 4.1 `metrics_<index>.tif`

One file per fitted index. Layers: `typical_<metric>` (the pixel's typical year) and `<year>_<metric>`
(each season-year).

**Greenness and moisture indices** (NDVI, NIRv, NDMI, NBR, CIre):

| Metric | Unit | Meaning |
|---|---|---|
| `mean` | index | Mean of the curve over the season window (= integral / window length) |
| `peak` | index | Maximum of the curve |
| `peak_doy` | day of year | Middle of the days within 10 % of the amplitude from the peak (stable on flat tops) |
| `up_doy` | day of year | Green-up: first day half-way between the window-edge value and the peak |
| `down_doy` | day of year | Senescence: last day half-way between the window-edge value and the peak |
| `spring_shift` | days | Timing of the season-year's spring relative to the typical year (positive = later). Year layers only |
| `autumn_shift` | days | The same for autumn |
| `n_peaks` | count | Peaks of the curve with prominence of at least 25 % of the amplitude (within +-14 d) |
| `s1_mean`, `s1_peak`, `s1_peak_doy`, `s1_up_doy`, `s1_down_doy` | as above | First growing season, where the typical curve has two (split at its trough); NA for one-season pixels |
| `s2_*` | as above | Second growing season |
| `trough`, `trough_doy` | index, day | Lowest value between the two highest peaks |
| `typical_ndvi_rel_amp` | fraction | (max - min) / max of the pixel's stage-1 NDVI baseline in the window. Typical layer only |

**Autumn colour indices** (PSRI, mARI, ARI; Sentinel-2): measured relative to the pixel's own mid-summer,
the day of its NDVI peak that season-year.

| Metric | Unit | Meaning |
|---|---|---|
| `summer` | index | Level at the NDVI peak (the pixel's summer colour) |
| `peak` | index | Colour maximum after the NDVI peak. PSRI: only while the canopy is still present (not litter) |
| `peak_doy` | day of year | Day of that maximum |
| `amp` | index | Colour intensity: `peak - summer`. Given everywhere |
| `amp_norm` | ratio | `amp` per unit of the pixel's typical NDVI amplitude: comparable between sparse and dense canopies |
| `amp_rel` | ratio | `amp / summer` (mARI and ARI only; NA for PSRI) |
| `up_doy`, `down_doy` | day of year | First / last day above half the intensity (onset and end of colour); `down_doy` NA if the colour has not faded by the window end |
| `days` | days | Duration between them |
| `spring_shift`, `autumn_shift` | days | As for greenness |
| `peak_gap` | days | From the modelled colour peak to the nearest kept observation. **Large gap = the peak was not observed and the intensity is probably underestimated** |
| `aut_n` | count | Kept observations after the NDVI peak |

Values left out (NA) by design:

- Timing metrics (days and shifts) where the typical seasonal amplitude is below 3 times the pixel's
  residual scale (no season to time).
- Timing metrics of a season-year whose standard error is above 10 days.
- `peak_doy` and `down_doy` where `typical_ndvi_rel_amp` < 0.2 (evergreen, weakly seasonal pixels: the
  peak can land anywhere on the plateau).
- A timing metric that does not repeat between years: where the robust spread (1.4826 x MAD) of a pixel's
  green-up, senescence or peak day over the season-years exceeds 30 days, that metric (and its shift) is
  NA in every year and the typical year (`fit_pixels(max_timing_sd)`; flat or noisy tropical-mountain
  years, where half-way days jump between parts of the year). Trends of these metrics are NA too.
- Colour timing where the colour intensity is below 0.5 residual scales (no colour to time); `amp` is
  kept.
- Static pixels (class 1, bare ground): only `mean` and `peak`, as the typical curve plus the year's median
  departure.

### 4.2 `uncertainty_<index>.tif`

Written when `fit_pixels(n_draws > 0)`. Per season-year: `<year>_<metric>_se` for each metric of
`metrics_<index>.tif` that the draws compute (mean, peak, peak_doy, up_doy, down_doy, shifts; for colour
also summer, amp, amp_rel, amp_norm, days). Two-season metrics (`s1_*`, `s2_*`) have no SEs.

The SE is the SD of the metric over draws from the posterior of the pixel's own shifts and own level
curve. It is **conditional** on the typical curve, the pixel's sensitivities and the cluster priors: it
describes pixel-level precision, not the error that a whole cluster shares in a year.

Data shares (0-1) per season-year tell how much of the estimate is the pixel's own data rather than
the prior (1 - posterior variance / prior variance):

| Layer | Meaning |
|---|---|
| `<year>_spring_share` | Share of the pixel's own spring shift that comes from its data. Low = the spring timing is the cluster's |
| `<year>_autumn_share` | The same for autumn (often low: autumn timing rests mostly on the cluster priors) |
| `<year>_level_share` | The same for the season-mean of the pixel's own level anomaly |

### 4.3 `support.tif`

`<year>_n`: kept observations per pixel and season-year inside the season window. **Read it with every
anomaly**: cloudiness correlates with weather, and in data-poor years the curve leans on the priors.
As a rule of thumb, fewer than 5 observations is data-poor.

### 4.4 `drops.tif`

Abrupt within-season drops of NDVI (defoliation, frost damage): a run of at least 3 kept observations
well below the pixel's fit, after normal greenness that season, that does not recover within 20 days.
Per season-year:

| Layer | Unit | Meaning |
|---|---|---|
| `<year>_drop_doy` | day of year | First low observation |
| `<year>_drop_size` | index | Mean residual of the run (negative) |
| `<year>_drop_n` | count | Observations in the run |

NA = no drop. The curves include the drop (the default), so the metrics describe the damaged season.
With Landsat's sampling few drops are found; use `drops_relchange_*` ([6.2](#62-drops_source_indextif)).

### 4.5 `events.tif`

Abrupt surface changes found in NDMI: fire scars, harvests, clear-cuts, heavy grazing. Only flagged;
the curves follow the observations either way.

| Layer | Unit | Meaning |
|---|---|---|
| `<year>_step_doy` | day of year | Date of the step |
| `<year>_step_size` | NDMI | Size of the step down |
| `<year>_step_n` | count | Observations confirming it |
| `<year>_step_type` | code | 1 darkening (red stays or falls: fire scar, flooding); 2 brightening (red rises > 10 %: harvest, mowing, grazing, clear-cut) |

---

## 5. Long-term trends (Landsat)

Written by `fit_trends()`. One model per pixel over the whole record, with linear trends in spring and
autumn timing, seasonal amplitude and level, on top of the year-to-year anomalies of the cluster priors.
Sensors are harmonised beforehand (`sensor_offsets()`).

### 5.1 `trend_<index>.tif`

**Model coefficients** (per decade):

| Layer | Unit | Meaning |
|---|---|---|
| `spring_shift_trend` | days / decade | Trend of spring timing. Negative = earlier spring |
| `autumn_shift_trend` | days / decade | Trend of autumn timing. Positive = later autumn |
| `amplitude_rel_trend` | fraction / decade | Change of the seasonal amplitude relative to the typical amplitude (0.05 = +5 % per decade) |
| `level_trend` | index / decade | Season-wide additive level change (for NDVI, NIRv and NDMI kept small: change goes to the amplitude first) |

**Metric trends** (from the fitted trend curves at t0 +- 5 years):

| Layer | Unit | Meaning |
|---|---|---|
| `mean_trend` | index / decade | Season-window mean |
| `median_trend` | index / decade | Median over the window |
| `peak_trend` | index / decade | Peak |
| `amplitude_trend` | index / decade | Peak minus window minimum |
| `integral_trend` | index x days / decade | Area under the curve over the window |
| `integral_small_trend` | index x days / decade | Area above the typical curve's minimum (the seasonal part) |
| `peak_doy_trend`, `up_doy_trend`, `down_doy_trend` | days / decade | Timing |
| `season_length_trend` | days / decade | `down_doy - up_doy` |

Each has a `_trend_se`. The SE includes the pixel's posterior, the removed cluster trends (their year
scatter), the landscape prior mean and the sensor offsets.

**Typical values** at the reference year t0 (the middle of the period; in `trends.rds$t0`):
`typical_mean`, `typical_median`, `typical_peak`, `typical_amplitude`, `typical_peak_doy`,
`typical_up_doy`, `typical_down_doy`, `typical_season_length`, `typical_integral`,
`typical_integral_small`, `typical_ndvi_rel_amp`.

**Data and flags:**

| Layer | Meaning |
|---|---|
| `n_obs` | Kept observations in the fit |
| `n_years` | Season-years with observations |
| `first_year`, `last_year` | First and last season-year with observations. **The period the trend describes** |
| `sparse` | 1 = sparse or no vegetation (stage-1 NDVI peak < 0.25 or seasonal range < 0.08): only typical values are given (default); 0 otherwise |

Timing trends are also NA for:

- weakly seasonal pixels (`typical_ndvi_rel_amp` < 0.2);
- pixels whose typical season is shorter than 40 days (late snowbeds). Their melt-out trend
  (`sen_melt.tif`) describes their timing better.

Level, peak and integral trends are kept for both.

### 5.2 `trend_<index>_eras.tif`

The within-era trends of `fit_era_trends()`: one fit per sensor generation (TM = TM0 + TM, ETM = ETM+
incl. drifted late Landsat 7, OLI = Landsat 8 and 9 incl. evening scenes), from that sensor's
observations only. They therefore **do not depend on the sensor harmonisation**. They are short (ETM+ at
high latitudes about 1999-2013), so read each with its SE and period.

| Layer | Meaning |
|---|---|
| `<era>_<metric>_trend`, `<era>_<metric>_trend_se` | Per decade; default metrics `mean`, `integral`, `peak` |
| `<era>_first_year`, `<era>_last_year` | The season-years of the pixel's observations in that era |

The full era fits are in `results/sensitivity/trend_<index>_era_<era>.tif`. Their landscape trends are
in `summary/era_trends.csv`.

### 5.3 `sen_<index>.tif` and `sen_melt.tif`

Written by `sen_trends()`. Model-free Theil-Sen slopes of the yearly metrics of `fit_pixels()`. Only
season-years with at least 3 kept observations count, and at least 10 such years are needed. Per metric
(default `mean`, `peak`, `integral`):

| Layer | Meaning |
|---|---|
| `<metric>_sen` | Theil-Sen slope per decade |
| `<metric>_sen_lo`, `<metric>_sen_hi` | 95 % interval of the slope, widened for the autocorrelation of the yearly values (one value per metric and site) |
| `<metric>_mk_z` | Mann-Kendall z, reduced for the same |
| `<metric>_n_years` | Years used |

`sen_melt.tif` holds the same for the melt-out day (`melt_*`), in days per decade.

Note: with Landsat, few pixel-years before ~2000 have 3 observations, so Sen slopes of sparse or
snowbed pixels describe mostly 2000 onwards. Check `n_years`.

### 5.4 `trends.rds`

Settings and site-level results (R object, `readRDS()`):

- `t0`: the reference year;
- `period`: first and last season-year used;
- `prior_sd`, `prior_mean`, `em`: the estimated spreads of the pixel trends;
- cluster trends;
- `landscape`: the landscape trend table (also `landscape_trends.csv`);
- `timing_support`.

Side runs: `results/sensitivity/trends<suffix>.rds` with `trend_<index><suffix>.tif`, e.g. `_y99` for
1999-2026 (`fit_trends(year_range = c(1999, 2026), suffix = "_y99")`).

---

## 6. Relative change, drops and recovery

### 6.1 `relchange_<index>.tif` and `relchange_<index>_years.tif`

Written by `relative_change()`. Follows each pixel's **position relative to the rest of its landscape**
through the years. Landscape-wide change (weather of a year, sensor differences, a site-wide greening)
cancels by design, so no sensor harmonisation is needed. It shows where parts of the landscape diverged
from the rest. Values are in index units, **centred on the pixel's own mean over its observed years**,
and on the landscape's median pixel per layer.

`relchange_<index>.tif` (periods of 5 years by default; `<first>_<last>` are the first and last
season-year of a period):

| Layer | Meaning |
|---|---|
| `<first>_<last>_rel`, `_se`, `_n` | Mean relative position over the period, its SE, effective observations |
| `change_<a>_<b>_<c>_<d>`, `_z` | Change from period a-b to period c-d, and its z |
| `change_total`, `change_total_z` | Change from the first to the last period |
| `break_z`, `break_year`, `break_step` | Largest step between consecutive years: its z, the year after the step, and its size |
| `episode_z`, `episode_year`, `episode_size` | Largest one-year departure from the smooth path (years with >= 3 effective obs): z, year, size |
| `typical_mean` | The pixel's typical level in the index window |
| `n_total` | Effective observations in all |

`relchange_<index>_years.tif` (per season-year; about 90 % of the size, removable with
`clean_ruska(what = "yearly")`, but `annual_drops()` and `recovery()` need it):

| Layer | Meaning |
|---|---|
| `<year>_rel` | Smoothed relative position |
| `<year>_se` | Its SE |
| `<year>_n` | Effective observations |
| `<year>_anom` | The year's departure from the smooth path |
| `<year>_anom_z` | That departure in SEs |

`relchange.rds` holds the settings, the step scale `tau` per index, the scene terms, the index windows
(default the middle 0.2-0.85 of the season window; colour indices the second half) and the share of
large steps per year.

### 6.2 `drops_<source>_<index>.tif`

Written by `annual_drops()`. One layer per season-year (named by the year):

- the significant drop in index units (negative), where the pixel-year is more than 3 SE and at least 0.03
  index units below expectation;
- 0 = tested, no drop;
- NA = not tested.

`<source>` says what is compared:

| Source | Compared with | Captures |
|---|---|---|
| `relchange` (main) | the pixel's own level in the years before, landscape-wide year effects removed | Local browning: outbreaks, disturbance, whether it passes or lasts. Slow change does not count, nor a drop shared by the whole landscape |
| `anomaly` | the pixel's typical value, in its own SEs | Absolute low years, incl. landscape-wide dry years and the low early end of a greening trend |
| `abrupt` | `drops.tif` | Within-season drops only (rare with Landsat) |

In `relchange`, a pixel that stays down keeps its drop (measured from the level before the event) in the
following years, until it is back or, after 5 such years, the low level counts as its new level. So a year's
area holds the damage of that year and what is left of earlier damage; `n_new` / `area_new_ha` count only the
pixels whose event started in that year. The first three observed years of a pixel cannot be judged.
(Files made before 2026-12-24 compared each year with the smooth path through all years, which follows a
drop that lasts: they hold only drops that were soon regained.)

`drops_<source>_<index>_basis.tif` says how each pixel-year was judged: 0 own observations; 1 own
observations below `min_obs`, pooled with the well-observed neighbours of the same cluster (e.g. Landsat
7 scan-line gaps); 2 neighbours only.

`summary/drop_area_<source>_<index>.csv`: per season-year `n_tested`, `n_drop`, `share` (of tested),
`area_ha`, `tested_ha`, `area_ha_pooled` (part of the area from pooled pixels), `n_pooled`, `n_new`,
`area_new_ha` (events that started in that year), `n_rise`, `share_rise` (pixels as far above their level by
the same rule: about the rate of false alarms, so compare `share` with it), `median_drop`, `p10_drop` (index
units), `median_z`. Figures: `summary/figures/drop_area_*.png`, `drop_maps_*.png`.

### 6.2b Trends with and without the events: `event_trends_<index>.tif`, `summary/event_trends_<index>.csv`

`event_trends()`: the slope of the pixel's yearly season mean (default) over the trend period (equal
weight per season-year), split into a background trend and the events' effect. Events are the drops of
`drops_relchange_<index>.tif` (relative to the landscape; bad years of the whole landscape are no events here).
All years from a pixel's first drop on are compared with its course without the event: the year values of the
cluster's pixels without events, plus the pixel's own level (from the years before) and slope relative to them,
the slope drawn towards the cluster's by the weight of its evidence. The effect is what the departures from this
course add to the slope: the drop, the regrowth and the loss that stays. No rule decides when a pixel
has recovered, so a later change with another cause counts for the event too. Vegetated pixels only
(`class.tif` 2-4); static and masked pixels and those with fewer than 8 usable years are NA, and so are
pixels with an event that have fewer than 3 years before it, or whose cluster has hardly any pixels without one.

| Layer | Meaning |
|---|---|
| `trend_all`, `trend_all_se` | Least-squares trend of the yearly values, per decade |
| `trend_background`, `trend_background_se` | Trend without the events (equal to `trend_all` where there were none) |
| `event_effect`, `event_effect_se` | `trend_all - trend_background`; negative: the events pulled the trend down |
| `n_years`, `n_event_years`, `n_excluded` | Years used; drop years; years with data from the first drop on |
| `first_event` | Season-year of the first drop |
| `legacy`, `legacy_se` | Mean departure from the course without the event in the years after the last drop (index units); negative: part of the loss has stayed |

CSV rows: `landscape` (from the mean series of all fitted pixels, years without data filled alike in the
observed and the background series; SEs of the trends from the series' year-to-year scatter, SE of the effect
from the scatter that the event pixels share before their events), `pixels`
(means of the pixel values) and per `cluster`; columns `trend_all`, `trend_background`, `event_effect`,
`event_share` (effect / trend), `share_px_with_events`, `share_px_legacy` (legacy below -2 SE), `legacy` (mean of
the pixels with an event), `share_px_effect_sig` (|effect| > 2 SE), `period_start` / `period_end`. Checks: events
planted in real pixel series were found without bias and the SEs held; on six synthetic sites 91-101 % of the true
effect was found. Events that the drop maps missed stay in the background.

### 6.3 Recovery: `recovery_<index>.tif`, `recovery_<index>.csv.gz`, `summary/recovery_<index>.csv`

Written by `recovery()`, from the relative positions (`_rel + _anom`) of pixels with a relchange drop.
Drop years without a tested normal year between them form one event.

| Variable | Unit | Meaning |
|---|---|---|
| `event_start`, `event_end`, `trough_year` | season-year | The event and its lowest year |
| `pre` | index | Mean relative position over the 5 years before the event (>= 2 with data) |
| `resistance` | index | Drop: pre minus the trough, the lowest of the event's first three years (larger = less resistant) |
| `resistance_rel` | fraction | Drop relative to the pixel's typical seasonal amplitude |
| `rec_1_2`, `rec_4_6`, `rec_9_11`, `rec_14_16` | fraction | **Model-free recovered share**: mean position 1-2, 4-6, 9-11, 14-16 years after the trough relative to the drop (0 = still at the trough, 1 = back at the pre-event position, > 1 overshoot); NA beyond the record |
| `rec_noise` | fraction | Recovered share that noise alone gives a pixel that did not recover at all (the trough is a low noisy year that passed a test): read `rec_*` against it; about 0.1 |
| `tau` | years | Time scale of an exponential recovery curve (small = fast) |
| `completeness` | fraction | Asymptote of the curve relative to the drop (< 1 = a new, lower state) |
| `recovered_5` | fraction | Share of the drop regained 5 years after the trough (from the curve) |
| `years_to_80` | years | Years to regain 80 % (NA if the curve never gets there) |
| `n_post` | count | Years with data after the trough. Fewer than 3: recovery measures NA (censored) |

- `recovery_<index>.csv.gz`: one row per pixel-event, with `cell`, `x`, `y`, `cluster`.
- `recovery_<index>.tif`: the largest event per pixel.
- `summary/recovery_<index>.csv`: medians per event start year and cluster, with `n_pixels`,
  `n_measured`, `period_start`, `period_end`.

The fixed-horizon shares (`rec_*`) are more robust than `tau` with Landsat's sparse years: real
recoveries are often fast regrowth followed by a lasting deficit, which one exponential curve cannot
describe.

---

## 7. Snow, autumn colour and typical features

### 7.1 `snow.tif`

Written by `snow_dates()` from snowman's snow probabilities (SCL for unclassified scenes). An output
only: snow is never a predictor in the phenology models. Per season-year:

| Layer | Unit | Meaning |
|---|---|---|
| `<year>_melt_doy` | day of year | Melt-out: midpoint of the last snow and the first snow-free observation before the summer's snow-free run |
| `<year>_melt_lo`, `<year>_melt_hi` | day of year | The bracket |
| `<year>_melt_se` | days | Bracket width / sqrt(12) |
| `<year>_melt_flag` | code | 0 bracketed; 1 no snow seen before the run (only `melt_hi`); 2 snow all season (only `melt_lo`); 3 bracket > 30 days (not dated, bounds kept) |
| `<year>_snowon_doy`, `_snowon_lo`, `_snowon_hi`, `_snowon_flag` | as above | Snow-on after the snow-free run; flag 1 no snow-free observation, 2 no snow by the end of the season-year |
| `melt_median` | day of year | Median melt-out over the bracketed years (needs >= 3) |
| `melt_sd` | days | Its between-year SD |
| `melt_n` | count | Bracketed years |

Melt-out is when the pixel became mostly snow-free; sub-pixel patches can remain. Under dense canopy it
may be read early.

### 7.2 `colour.tif` and `summary/colour_summary.csv` (Sentinel-2)

Written by `colour_summary()` from PSRI (yellow) and mARI (red).

| Layer | Meaning |
|---|---|
| `<year>_balance` | log2 of (red / yellow intensity), each relative to its landscape median: 0 = the landscape's usual mix, +1 = twice as red relative to yellow |
| `<year>_balance_se` | Its SE |
| `<year>_reliable` | 1 = both colour peaks observed (`peak_gap` <= 10 d) and onsets defined |
| `<year>_snow_cut` | 1 = snow-on before or within 7 days of the later colour peak (intensity may be truncated) |
| `typical_balance` | Balance of the typical year |

`colour_summary.csv`, per season-year and cluster (0 = landscape), over reliable pixels:

- `pixels`, `reliable` (share), `snow_cut` (share);
- onsets `yellow_onset`, `red_onset` (day of year, medians) with their IQR and SEs;
- intensities `yellow_intensity`, `red_intensity` and their SEs;
- `balance`, `balance_iqr`, `balance_se`.

### 7.3 `typical_features.tif`

Written by `typical_features()`, as predictors for vegetation models. Per index `<var>`:

| Layers | Meaning |
|---|---|
| `<var>_d<doy>` | Typical curve every 10 days over the season window (layer name = calendar day) |
| `<var>_typ_<metric>` | Typical metrics, as in `metrics_<var>.tif` |
| `<var>_sd_<metric>` | Between-year SD of the yearly metrics (years with >= 5 kept obs; days as season days) |
| `<var>_tau` | Timing sensitivity: how strongly the pixel's timing follows its cluster's early and late years (1 = as the cluster) |
| `<var>_b` | Level sensitivity: how strongly its level follows the cluster's good and poor years (1 = as the cluster) |

Once per file:

- `n_years`: season-years with enough support;
- `class`: see [9.2](#92-classtif-and-clustertif);
- with `snow.tif`: `melt_median`, `melt_sd`, `melt_n`.

---

## 8. Climate responses

Written by `climate_response()` from kinos' weather and snow. Climate never enters the phenology model:
this stage relates the fitted yearly values to climate afterwards. Responses: `spring_shift`,
`autumn_shift`, `peak`, `mean` of an index (default NDVI).

### 8.1 Climate features

Every window is placed by the pixel's own typical phenology and its own melt-out that year.

| Feature | Window | Unit |
|---|---|---|
| `melt` | Snow disappearance (kinos) | day of season-year |
| `t_spring` | Mean air temperature, 30 days after melt-out | degC |
| `frost` | Freezing degree days, melt-out + 7 d to the typical peak | degC d |
| `t_summer` | Mean air temperature, typical green-up to typical senescence | degC |
| `vpd_summer` | Mean vapour pressure deficit, same window | kPa |
| `p_summer` | Precipitation, same window | mm |
| `sw_summer` | Mean shortwave radiation, green-up to peak | W m-2 |
| `t_autumn` | Mean air temperature within 20 days of typical senescence | degC |
| `winter_thaw` | Thawing degree days, previous autumn + 30 d to melt-out | degC d |
| `winter_rain` | Precipitation above 0.5 degC in the same winter | mm |
| `t_summer_prev` | Previous season-year's `t_summer` | degC |

Base models (`default_climate_models()`):

- spring shift: `melt` + `t_spring` (optional `frost`);
- autumn shift: `t_autumn` + `t_summer` (optional `melt`);
- peak and mean: `melt` + `t_summer` (optional groups: lag `t_summer_prev`, winter `winter_thaw` +
  `winter_rain`, moisture `vpd_summer` + `p_summer`).

The model is selected at landscape level by blocked cross-validation.

### 8.2 `climate_<index>.tif`

Per response `<r>` and each feature `<f>` of the selected model:

| Layer | Meaning |
|---|---|
| `<r>_<f>` | Sensitivity: change of the response per unit of the feature (e.g. days per day of melt-out; NDVI per degC), shrunk towards the cluster mean |
| `<r>_<f>_se`, `<r>_<f>_z` | SE and raw (unshrunk) z |
| `<r>_<f>_std` | Effect of a one-standard-deviation year of that feature |
| `<r>_trend_obs` | Observed trend of the response, per decade |
| `<r>_trend_climate` | Climate-expected part: sensitivity x the trend of each feature |
| `<r>_trend_unexplained`, `_se` | The rest (`obs = climate + unexplained`): not explained by year-to-year climate sensitivity (grazing, people, disturbance, slow lagged vegetation change, sensor-correction error, and the part of the climate signal lost through errors in the weather and melt-out data): not the same as non-climatic. The SE allows for runs of good and bad years |
| `<r>_climate_sd` | SD of the climate-driven part of the yearly values |
| `<r>_resid_sd` | Residual SD beyond measurement error (erratic variation) |
| `<r>_climate_share` | Climate share of the year-to-year variance |
| `<r>_resid_ac1` | Lag-1 autocorrelation of the residuals (slow return to normal) |
| `<r>_n_years` | Years used |
| `<r>_<f>_added`, `_added_z` | Features of optional groups not selected for the landscape, fitted on top per pixel: where they matter locally |

`snow_imputed`: 1 where kinos had no snow (forests) and it was filled from the terrain and nearby open
ground. Read snow sensitivities there with care.

### 8.3 Climate tables

- `summary/climate_landscape_<index>.csv`: every candidate model per response. Columns:
  - `terms`;
  - `cv_skill` (cross-validated skill over a trend-only model) and `skill_se`;
  - `max_vif` (collinearity), `r2`;
  - landscape trends `trend_obs`, `trend_climate`, `trend_unexplained` (+ `_se`);
  - `coefs`, `n_years`;
  - `selected`;
  - `perm_p`: chance of that skill without any climate signal (climate years permuted in blocks of four
    consecutive years, since good and bad years come in runs; single-year permutations in runs before 0.0.5).

  **Check `perm_p` before interpreting a response.**
- `summary/climate_terms_<index>.csv`: per response and term, pixel median and 10-90 % range of the
  sensitivity, `share_z2` (pixels with |z| > 2), `std_median`, `in_model`.
- `summary/climate_pixels_<index>.csv`: pixel medians of the trend split, `share_unexplained_z2`,
  `climate_share`, `resid_sd`, `resid_ac1`.

All three have `period_start` / `period_end`. `results/climate.rds` holds everything incl. cluster
shrinkage means.

---

## 9. Masks, classes, clusters and predictors

### 9.1 `water.tif`

| Layer | Meaning |
|---|---|
| `water_share` | Share of clear snow-free observations classed water (snowman's classification where it exists; the Sen2Cor / Landsat QA water class only for unclassified observations with a water spectrum) |
| `water_mask` | 1 = left out of all models: water (share >= 0.5) and a 1-px shore ring, plus built-up land and fields |
| `built_mask`, `field_mask` | ESA WorldCover built-up (50) and cropland (40) with a 1-px ring |

### 9.2 `class.tif` and `cluster.tif`

`class` (also `class_stage1` before flexible clusters were marked):

| Code | Class | Treatment |
|---|---|---|
| 0 | Water / masked | No model |
| 1 | Static (bare ground; stage-1 NDVI peak < 0.15 or tiny amplitude) | Mean and peak only, no timing |
| 2 | Weak season (relative amplitude < 0.2) | Timing partly withheld |
| 3 | Seasonal | Full timing model |
| 4 | Flexible (cluster fitted without timing) | Any curve shape, no shifts |

`cluster`: 1..k, pixels with similar typical curves (NA or 0 without a cluster). Clusters carry the
shared year-to-year anomalies; they are greenness and shape classes, not vegetation types.
`summary/clusters.csv` describes them.

### 9.3 `predictors.tif`

Written by `site_predictors()` for the drivers and treeline analyses. Layers present depend on the
inputs (DEM, ESA WorldCover, snowman snow variables, kinos):

| Layer | Unit | Meaning |
|---|---|---|
| `elevation` | m | Copernicus DEM (else ALOS) |
| `slope` | degrees | |
| `northness`, `eastness` | -1..1 | sin(slope) x cos / sin(aspect) |
| `northness_hill`, `eastness_hill` | -1..1 | The same of the hillside (DEM smoothed over 300 m) |
| `tpi_small`, `tpi_large` | m | Elevation minus the mean within 150 m / 1 km (hollows negative) |
| `twi` | - | Topographic wetness index, D8 on the depression-filled DEM |
| `solar` | ratio | Clear-sky direct radiation over the season window relative to flat ground (no cast shadows) |
| `dist_water`, `log_dist_water` | m, log10(m + pixel) | Distance to water |
| `landcover` | code | ESA WorldCover (10 tree, 20 shrub, 30 grass, 60 bare, 70 snow and ice, 90 wetland, 100 moss and lichen) |
| `tree_share` | 0-1 | Tree cover within 300 m (not a drivers predictor) |
| `snow_scd` | days | Mean snow-cover duration (kinos where available, else snowman) |
| `snow_sdd` | day of year | Mean melt-out (kinos), where kinos has no duration maps |
| `snow_melt`, `snow_onset` | day | snowman's multi-year melt-out and onset |
| `snow_imputed` | 0/1 | 1 = kinos snow filled from terrain and nearby open ground (forests) |
| `kinos_scd_trend`, `kinos_sdd_trend`, `kinos_onset_trend` | days / decade | kinos snow trends (longest period; SCD trend gaps filled as above). Not used by the drivers models, which take `snow_scd_change` over the response's own years (9.5) |
| `dz_treeline` | m | Elevation above the treeline (negative below) |
| `treeline_belt` | 0/1 | Within 200 m horizontally and 50 m vertically of the treeline (`site_predictors(belt_m, belt_dz)`); 0 everywhere where no line crosses the window or where less than `belt_side` (10 %) of the land lies outside the belt on either side of the line (the site does not clearly span the treeline) |

### 9.5 `snow_scd_change_<first>_<last>.tif`

Written by `snow_scd_change(cube, years)` (called by `greening_drivers()` for trend, Sen and relative-change
responses, with the response's own years) where kinos' `results/maps/scd_annual.tif` exists and covers at least
80 % of the years:

| Layer | Unit | Meaning |
|---|---|---|
| `snow_scd_change` | days / decade | Least-squares trend of kinos' yearly snow-cover duration over the years (each season-year with the hydrological year in which its growing season starts, so the snow before it). Every pixel kinos mapped has a value: a year without snow counts as few snow days, not as missing |
| `snow_change_imputed` | 0/1 | 1 = filled from the terrain and the nearby open ground (kinos leaves forests out) |

### 9.4 `treeline.tif`

| Layer | Meaning |
|---|---|
| `dz_treeline` | Elevation above the fitted treeline (m) |
| `tundra` | 1 above the line |

---

## 10. Treeline and drivers of greening

### 10.1 Treeline (`summary/treeline*.csv`)

`treeline.csv` (`find_treeline()`):

- `detected` and `reason`;
- the fitted line: `z_mean`, `z_flat`, `z_north` / `z_south` / `z_east` / `z_west` (line elevation on
  such slopes), `width_m` (10-90 % transition width);
- forest shares above and beyond the line, `tundra_share`;
- coefficients, and kinos' treeline for comparison.

`treeline_profile_<response>.csv` (`treeline_greening()`): per response and 25 m band of `dz_treeline`:
`dz_lo`, `dz_hi`, `dz_mid`, `n_px`, weighted `mean` with bootstrap `lo` / `hi`, `used` (enough pixels),
`zone`.

`treeline_tests_<response>.csv`: `estimate`, 95 % bootstrap `lo` / `hi` (spatial blocks of 1 km), `p`,
`note`, `n_px`, `n_blocks`, `units` for:

| Test | Meaning |
|---|---|
| `above_minus_below` | Tundra above the transition minus forest below it |
| `near_above_minus_near_below` | The 150 m zones on either side of the transition |
| `ecotone_hump` | Ecotone vs the line between the far zones: > 0 = a peak at the treeline beyond the elevation gradient |
| `peak_dz_m` | Elevation (m above the line) of the profile's peak; `note` gives the bootstrap share of peaks in each zone |
| `mean_<zone>` | Mean of each zone (`far_below`, `near_below`, `ecotone`, `near_above`, `far_above`) |

"not testable" in `note` = a zone has too few pixels.

### 10.2 Drivers (`summary/drivers/`)

Written by `greening_drivers()`: per response a GAM of the pixel values on the predictors, weighted by
precision. Default responses are the trends of NDVI `mean`, `peak`, `integral`, `amplitude_rel`,
`spring_shift`, `autumn_shift`, `season_length`. The model has no location smooth by default
(`spatial = FALSE`).

- `drivers_<response>_screening.csv`: which predictors were dropped before fitting, and why. Columns:
  - `kept`;
  - `r2_pair` and `pair_with`: the R² with the best single kept predictor (> 0.7 drops);
  - `r2_joint`: with all kept predictors together (> 0.9 drops);
  - `reason`.
- `drivers_<response>_fit.csv`, the model's skill. Columns:
  - `n`, `n_blocks`;
  - `dev_expl`, `r2_adj`;
  - `cv_r2`: spatial block cross-validation, the honest skill;
  - `cv_r2_no_location`, `cv_r2_location_only`: how much location alone predicts;
  - `predictors`, `period_start`, `period_end`;
  - `snow_change_start`, `snow_change_end`: the years of `snow_scd_change` when it was a predictor.
- `drivers_<response>_importance.csv`, per term:
  - `unique_dev`: deviance explained lost when the term is dropped, i.e. its unique contribution;
  - `alone_dev`: the term alone;
  - `edf`, `p`;
  - `concurvity` and `concurvity_worst` (> 0.9: the term is hard to separate from others);
  - `shape` in words (flat, rising, falling, hump, valley), `effect_range`, `x_at_max`.
- `drivers_<response>_shapes.csv`: response curves.
  - `kind` "partial": the GAM's partial effect with `lo` / `hi`.
  - `kind` "marginal": the raw weighted means in bins.
  - Columns `term`, `x`, `effect`, `level` (for land cover).

  A partial effect can differ in sign from the raw pattern where predictors overlap (e.g. forest pixels
  near the treeline): compare both.

---

## 11. Summary tables

All in `summary/`, each with a `site` column (bind sites with `collect_summaries()`). Written by
`site_report()` unless noted.

### 11.1 `site.csv` / `site.json`

One row of key facts:

- `platform`, `lon`, `lat`, `rows`, `cols`, `resolution`, `epsg`;
- `scenes`, `first_date`, `last_date`, `sensors` (counts per sensor class);
- `season_start_doy`, `window_start_doy`, `window_end_doy`, `unobserved_days`;
- shares: `masked_share`, `built_share`, `field_share`, `static_share`, `weak_share`, `flexible_share`,
  `whole_scene_flag_share`, `pass_masks`, `kept_of_passed`;
- `clusters`, `priors_converged`, `priors_passes`;
- `sensor_prior_version`, `warnings` (count), `ruska_version`, `created`.

### 11.2 `years.csv`

One row per season-year (landscape medians over a pixel sample):

| Column | Meaning |
|---|---|
| `season_year`, `kinos_year` | The season-year, and kinos' number (`hyear`) of the hydrological year with the snow before that season. Join the yearly tables of the two packages by `kinos_year`: the numbers are the same in the north; south of the equator kinos' is one higher (it names a year by its end, ruska a season by its start) |
| `scenes`, `scenes_used`, `scenes_in_window`, `whole_scene_flags`, `cloud_fraction` | Data |
| `spring_shift`, `autumn_shift` | Landscape shifts (days, positive = later) from the cluster priors |
| `spring_info`, `autumn_info` | Timing information relative to a well-observed year (upper quartile of the years with data); below 0.2 the shift is not determined |
| `spring_shift_se`, `autumn_shift_se` | Standard error of the landscape's shift (days), from the profile of its objective with the scenes as independent units |
| `spring_determined`, `autumn_determined` | FALSE = too little data, or a standard error above 7 days (above the spread of the shifts between years where that is larger): no shift estimated (it takes the value of the line through the other years, or 0) |
| `spring_cluster_sd`, `autumn_cluster_sd` | Spread of the cluster shifts (days) |
| `level` | Landscape level anomaly of the report index (season-window mean of its level curve) |
| `support_median`, `support_low` | Median kept observations per pixel; share of pixels below 5 |
| `peak_anomaly`, `mean_anomaly`, `peak_doy_anomaly`, `up_doy_anomaly`, `down_doy_anomaly` | Median pixel anomaly from the typical year |
| `spring_share`, `autumn_share`, `level_share` | Median data shares ([4.2](#42-uncertainty_indextif)) |
| `up_doy_se`, `down_doy_se`, `peak_se` | Median SEs |
| `drop_share`, `drop_size`, `drop_doy` | Abrupt drops (`drops.tif`) |
| `step_share`, `step_doy`, `step_dark` | Events (`events.tif`); `step_dark` = share of darkening (fire-like) steps |
| `haze_scenes`, `haze_share` | Haze episodes found by `scene_check()` |

### 11.3 Trend tables

`landscape_trends.csv` (`fit_trends()`): the landscape trend per index and metric. **The main answer to
"is the site greening?"**

| Column | Meaning |
|---|---|
| `var`, `metric` | Index and metric (as in `trend_<index>.tif`) |
| `trend` | Mean of the pixel trends, per decade. Timing trends have a weak prior (a change of 20 days over the whole record), which matters only where few years are known |
| `se` | SE including the errors all pixels share (cluster trends, prior mean, sensor offsets) |
| `se_sensor` | The part of `se` from the sensor offsets alone |
| `z` | trend / se |
| `n` | Pixels |
| `early_years` | Determined landscape springs / autumns in the first half of the period |
| `reliable` | FALSE where `early_years` < 5 for timing metrics (and peak, amplitude): the trend then rests on few early years |
| `period_start`, `period_end` | **The season-years the trend describes** |
| `note` | Why a row has no trend: timing not applicable (fewer than 3 in 4 pixels have a timing trend), or no trends at all (`trend_period()`) |

When no period qualifies (`trend_period()`, below), no trends are estimated: `landscape_trends.csv`
then holds one row with `note` giving the reason, and there are no `trend_<index>.tif` files.

- `trend_period.csv` (`trend_period()`, run by `fit_trends()`, `fit_era_trends()` and `sen_trends()`):
  per season-year `views` (mean kept observations per land pixel in the season window = clear views of
  the landscape), `observed` (views >= 1), `in_period`, and the decision (`start`, `end`, `ok`,
  `reason`). The period starts at the first observed season-year from which every 10-year run holds at
  least 30 % observed years; at least 15 years and 10 observed years are needed for any trend. Earlier
  years take no part in the trends.
- `timing_support.csv`: per phase (spring, autumn) determined years in the first and second half of
  the period, and `first_mostly_determined_year`. From that year on, timing trends are well supported
  (use it as `year_range`).
- `era_trends.csv` (`era_trend_maps()`): `era` plus the landscape columns above, per sensor era.
- `trend_sensitivity_<variant>.csv` (`trend_sensitivity()`): how the trends change under an alternative
  harmonisation (medians, difference percentiles, r, |diff| / SE).

### 11.4 Sensor correction (Landsat)

`sensor_offsets.csv`: the harmonisation that was applied. One row per index and sensor class (TM0 =
TM before 1999, TM, ETM, ETMd = Landsat 7 from 2020, OLIe = evening OLI scenes; `reference` OLI). The
correction removed from a sensor's observation is:

```
offset + slope (L - 0.5) + curv (L - 0.5)^2 + shape1 x1 + shape2 x2 (+ terms below)
```

where L is the pixel's typical NDVI level on the day, x1 and x2 are the season position terms, and the
terms below are added where they apply. **A negative offset means the sensor reads lower than OLI.**

| Column | Meaning |
|---|---|
| `offset`, `offset_sd` | At NDVI level 0.5, in index units |
| `slope`, `curv` | Level dependence |
| `shape1`, `shape2` | Season shape |
| `offset_source` | Where the offset came from: `pairs` (near-simultaneous scene pairs at the site), `overlap` (shared years), `pair-mean` (evening OLI), `prior` (global prior only), `trend` (continuity); `+period` = TM0 from TM plus the Landsat 5 period correction, `+modis` = updated by `apply_modis_offsets()` |
| `prior_offset`, `prior_sd`, `prior_version` | The global prior from about 1000 pair areas worldwide |
| `data_share` | Share of the offset's information from the site's own data (0 = prior only) |
| `shared_years` | Years observed by both the sensor and OLI |
| `lowsun`, `cillum`, `cdark`, `haze` | Low-sun, illumination, deep-shade and haze terms |

`sensor_sharpness.csv`: per index and sensor, `k` (and `k_se`): the blur coefficient that is removed
from observations as `k x` the Laplacian of the baseline. `k_data` is the site's own estimate, `source`
says where `k` came from.

`sensor_positions.csv`: per sensor class, how many metres east (`east_m`) and south (`south_m`) of Landsat 8-9 its
images lie, with standard errors, from `n_scenes` clear scenes with little snow (measured by
`snowman::locate_landsat()`). The models correct every observation for it, in proportion to the slope of the
greenness surface around the pixel. 0 where a class has fewer than 10 such scenes.

### 11.5 Other tables

- `clusters.csv`: per cluster `share` of pixels, median `support` (kept obs per pixel-year), typical peak and timing, `mode`
  (seasonal / flexible).
- `classes.csv`: shares of the classes of [9.2](#92-classtif-and-clustertif).
- `shifts.csv`: per cluster (0 = landscape), season-year and phase the `shift` (days) and whether it was
  `determined`.
- `warnings.txt`: the report's plain-language warnings. **Read it first** for every new site.
- `README.txt`: the file list.

### 11.6 The results report (`report_results()`)

`report_results(<base_dir>/<site>)` reads the result tables and maps of kinos and ruska for one site and
writes `<site>/report/`:

| File | Contents |
|---|---|
| `report.md` | The report in markdown |
| `report.html` | The same as one self-contained page with the figures embedded (share it alone, print it to PDF from a browser) |
| `figures/*.png` | Its figures: maps aggregated to about 240 px across, time series, and copies of the figures ruska and kinos made |
| `quality_flags.csv` | "Quality at a glance" as a table (site, area, check, status `ok` / `check` / `fail` / `info`, value, note): over many sites, `collect_summaries(paths)$quality_flags` |

Sections, in order:

1. Headlines (snow, greenness, weather, browning).
2. Quality at a glance.
3. Site and data.
4. Snow, and what drives the snow change (kinos).
5. Greenness trends and their sensor eras.
6. Browning and recovery.
7. Treeline and where greening happens.
8. Weather and the greenness trend.
9. Appendix (sensor offsets, warnings in full, run times, versions).
10. "Not available": the parts left out and the files they needed.

A section is skipped when its files are missing, and noted when it fails, so the report works for kinos
alone, ruska alone and partial runs. Nothing is recomputed: every number is from a result table, with its
period. The greenness sections use one index (`var`, default NDVI).

**Quality flags.** Each check has the status OK (within the usual range), CHECK (read the note before
relying on the related results), PROBLEM (do not use the related results as they are) or info. The
ruska checks are:

| Check | Status rule (from) |
|---|---|
| Scenes flagged as a whole | CHECK at >= 15 %, PROBLEM at >= 30 % (`site.csv`) |
| Geolocation of the scenes | CHECK where snowman could not verify the place of >= 15 % of the scenes (`provenance/geometry.csv`) |
| Scenes rejected by the geometry check | instead of the one above, at sites that snowman 0.3.0 or later has not checked: CHECK at >= 15 %, PROBLEM at >= 30 % (`provenance/geometry.csv`) |
| Landscape timing model converged | CHECK if the cluster priors did not converge (`site.csv`) |
| Season-years with few observations | CHECK at >= 20 %, PROBLEM at >= 60 % of the years (`years.csv`) |
| Yearly spring shifts determined, Yearly autumn shifts determined | CHECK at >= 25 % undetermined; springs PROBLEM at >= 50 % (`years.csv`). In the far north many autumns are undetermined |
| Timing trends supported by early years | CHECK if any metric of the index is not `reliable` in `landscape_trends.csv` (fewer than 5 determined early years); notes the first mostly determined spring (`timing_support.csv`) |
| Sensor offsets | CHECK if an offset comes from the global prior only, or the site's pairs differ from the prior by |z| > 2.5 (`sensor_offsets.csv`) |
| Harmonisation diagnostics | CHECK if `trend_diagnostics()` raised flags |
| Possible haze episodes | CHECK if `scene_check()` found any (`diagnostics/haze_episodes.csv`) |
| Warnings of the site report | CHECK if `warnings.txt` has any |

Scene, pixel-date and mask shares are given as info. The kinos checks are the share of the landscape
mapped, the out-of-fold skill of the daily snow model (also its worst fold), the melt-out timing check,
the annual maps against the pixel trends, the sensor corrections of the snow maps, and the treeline.

The function returns the path of `report.md`, with the attributes `html` (path), `flags` (the table
above as a data frame) and `missing` (the parts left out).

Files read (all optional): from ruska `summary/site.csv`, `years.csv`, `landscape_trends.csv`,
`timing_support.csv`, `era_trends.csv`, `sensor_offsets.csv`, `sensor_sharpness.csv`, `sensor_positions.csv`, `warnings.txt`,
`drop_area_relchange_<var>.csv`, `recovery_<var>.csv`, `treeline_tests_trend.csv`,
`drivers/drivers_trend_*.csv`, `climate_landscape_<var>.csv`, `diagnostics/` (convergence, haze,
relative change, trend diagnostics), `provenance/geometry.csv`, and the result rasters for the maps;
from kinos `summary/key_numbers.csv`, `results/landscape_trends.csv`, its map, driver and diagnostic
tables. Run times and versions come from `<site>/pipeline/timing.csv` and `<site>/pipeline/versions.txt`
when they exist (`inst/scripts/run_full_site.R` writes them). A folder gathered for sharing can hold
large rasters as small previews in `pipeline/preview/`, named by their path with `/` replaced by `__`.

---

## 12. Diagnostics and provenance

`summary/diagnostics/` (for checking, not for analysis):

| File | Contents |
|---|---|
| `convergence.csv` | Largest change of landscape and cluster shifts per pass of the priors (should settle below ~1 day) |
| `screening_by_month.csv` | Shares of observations removed by each screening rule, per month |
| `haze_episodes.csv` | Runs of scenes that sit well below the fitted curves (haze that passed the screening) |
| `trend_diagnostics.json`, `.txt`, `trend_eras_<index>.csv`, `residual_offsets_<index>.csv` | `trend_diagnostics()`: within-sensor era trends per cluster, residual offsets after harmonisation, flags |
| `relchange_summary.csv`, `relchange_steps.csv` | `relchange_diagnostics()`: steps at sensor changes, association with level and slope orientation |
| `modis_offsets.csv` | `modis_check()`: harmonised Landsat minus MODIS per sensor (an independent check of the correction) |

`summary/figures/`: report plots (season-year overview, maps, spring-shift maps, drops, drop areas and
maps, treeline profiles, driver shapes).

`summary/provenance/`: copies of the cube's metadata as used, so results stay interpretable after
the cube folder is deleted:

- `cube.rds`, `scenes.csv` (every scene with date, sensor, sun angles, geometry status and shifts);
- `screen_scenes.csv` (per scene kept observations, flag shares), `screen.rds`, `codes.rds`;
- `geometry.csv` (geolocation of every scene: snowman's status `geo_status`, the offset that is left in the
  image, `shift_est_x` and `shift_est_y` in pixels east and south, and the height of its match `z`; at sites that
  snowman 0.3.0 or later has not checked, the results of ruska's own check, `source` empty or absent);
- `clusters.rds`, `priors.rds` (season axis, cluster shifts and levels), `sensors.rds`;
- `smoothing.rds`, `diagnosis.rds`, `pixelfit.rds` (settings of the pixel fit), `modis_check.rds`.

---

## 13. Reading the outputs in R

```r
library(terra)
cube <- ruska::open_cube("<base>/<site>/ruska/cube")
f <- function(x) ruska::ruska_file(cube, x)

# a year's anomaly of peak NDVI with its uncertainty and support
m <- rast(f("metrics_ndvi.tif")); u <- rast(f("uncertainty_ndvi.tif")); s <- rast(f("support.tif"))
anom <- m[["2023_peak"]] - m[["typical_peak"]]
z <- anom / u[["2023_peak_se"]]
anom[s[["2023_n"]] < 3] <- NA                       # leave data-poor pixels out

# trends and the period they describe
tr <- rast(f("trend_ndvi.tif"))
plot(tr[["mean_trend"]]); range(values(tr[["first_year"]]), na.rm = TRUE)
read.csv(f("landscape_trends.csv"))

# season-years and their landscape shifts
y <- read.csv(f("years.csv")); y[, c("season_year", "spring_shift", "support_median")]

# daily curves of points (not stored for all pixels)
ex <- ruska::extract_points(cube, "plots.gpkg")

# all sites at once
ruska::collect_summaries(c("<base>/siteA/ruska/cube", "<base>/siteB/ruska/cube"))
```

Daily curves are not stored for every pixel. `extract_points()` and `pixel_fit()` rebuild any pixel's
daily fitted curves, its typical curve, shifts and the kept observations from the model coefficients.
They need `pixelfit.rds` and `fit_<index>.tif`, so they work only while `clean_ruska("models")` has not
been run.

---

## 14. Pitfalls in interpretation

- **Say which period.** Full-period Landsat trends (from 1984) and 1999-onward trends can differ
  because early TM data are sparse and their correction is less certain. `first_year` / `last_year`,
  `period_start` / `period_end` and `timing_support.csv` say what a value describes.
- **Pixel z vs landscape z.** Pixels of a site share the sensor offsets and the cluster year scatter, so
  most pixels can pass |z| > 2 while the landscape trend does not. Use `landscape_trends.csv` for the
  site. Use pixel maps for the pattern within it.
- **Sensor harmonisation is the largest uncertainty of level trends.** At sites with few local scene
  pairs (`data_share` near 0 in `sensor_offsets.csv`, typical of the High Arctic), the offsets come from
  the global prior. `se_sensor` and the era maps (which do not depend on the correction) show how much
  rests on it.
- **Support.** A season-year anomaly with few kept observations rests on the cluster priors. Check
  `support.tif` and the data shares in `uncertainty_<index>.tif`.
- **Autumn timing** rests mostly on the cluster priors in the north (`autumn_share` low): read pixel-level
  autumn anomalies as weak, and prefer `up_doy` / `down_doy` over `peak_doy` on flat-topped curves.
- **Sparse and bare pixels.** A few hundredths of NDVI of seasonal signal changes as easily with lichen,
  moisture or snow remnants as with vegetation. Trends are masked (`sparse`). Static pixels have no
  timing.
- **Colour intensity is underestimated when the peak was not observed:** filter by `peak_gap` or the
  `reliable` layer.
- **Relative change cannot see landscape-wide change** by design. A landscape that greens everywhere
  shows no relative change; use the trends for that.
- **"Unexplained" trend** in the climate outputs is not proof of a non-climatic cause. It is what the
  year-to-year sensitivity does not account for, including lagged vegetation change and correction
  errors. Check `perm_p` of the landscape model first.
- **Days of year at sites without a winter gap** wrap at New Year: compute differences modulo 365.
