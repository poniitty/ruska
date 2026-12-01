# ruska: notes for development

R package for pixel-wise, multi-index land surface phenology from Sentinel-2 (Landsat later).
Imagery is downloaded and classified with the sibling package snowman (github.com/poniitty/snowman);
ruska starts from snowman's output files.

## Working conventions

- R only, base R + terra (+ future.apply for parallel work). Keep dependencies light; snowman is in
  Suggests, not Imports (it pulls classifiers and STAC clients that ruska does not need).
- The code is run interactively in RStudio Server sessions on CSC Roihu, not as Slurm batch jobs.
  Parallelism: `future` multisession, one block or scene per task; respect job memory.
- Development happens on branches with pull requests; the maintainer tests on real data on Roihu.
- Every stage gets tests against the synthetic site (`simulate_s2_site()`), which has known truth.
- Roxygen documentation; run `roxygen2::roxygenise()` after changing documented functions.

## snowman file conventions (mirrored in R/sentinel2.R)

- `<base>/<site>/imagery/<file>.tif`: reflectance bands + SCL, INT2U, NAflag 0, layers named
  B01...B12, B8A, SCL (unnamed 13-layer images of old versions: default order).
- `<base>/<site>/imagery/s2s_final.csv`: scene table, incl. PROCESSING_BASELINE, SUN_ELEVATION,
  SUN_AZIMUTH, RELATIVE_ORBIT.
- `<base>/<site>/classifications/<file>.tif`: class, land, water, snow, cloud, artif (%), INT1U.
- Baseline >= 04.00 (or date >= 2022-01-25 if unknown): subtract 1000 from reflectance DN, minimum 1.
  Tested against `snowman::read_sentinel2()` when snowman is installed.

## Design decisions (agreed with the maintainer)

- Natural landscapes; abrupt changes (clear-cuts, fires) are flagged and excluded, not modelled.
- Works across biomes and hemispheres: no calendar-year assumptions; time is continuous and
  season-years are defined afterwards per landscape (start at the landscape NDVI minimum).
- No climate data in the phenology model (to avoid circularity in later analyses). Snow is used only
  to exclude observations (snowman snow probability + SCL), never as a predictor.
- SCL is used besides snowman, because the snowman classifier deliberately keeps hazy pixels as land.
- The snowman classification is optional (`build_cube(classification = "auto"/"require"/"none")`).
  Without it, masks rest on SCL, a spectral snow test (NDSI > 0.4 and NIR > 0.11) in `dist_snow` and
  an NDSI guard in `qa_weights()` (default NDSI <= 0). With "auto", unclassified scenes use that route.
- Indices: NDVI, NIRv, NDMI (greenness, moisture), PSRI and mARI (autumn yellowing and reddening);
  RCC/GCC for PhenoCam comparison; CIre optional. The cube stores reflectance bands, indices are
  computed on the fly.
- Season-years (`season_axis()`): start in the middle of the landscape's longest gap in kept
  observations (the unobserved winter in the north; works in either hemisphere); metrics are computed
  over the window covering 2-98 % of the landscape's kept observations.
- Stage 3 cluster priors (`cluster_priors()`): per cluster (cluster 0 = whole landscape) and scene,
  a clipped mean of the pixels' standardised residuals from their stage-1 baselines; smoothed per
  cluster and season-year with a non-cyclic cubic B-spline (k = 48, lambda 0.3, mu 0.01). A cluster-year
  with fewer than 3 scenes falls back to cluster 0. Saved as priors.rds.
- Stage 4 pixel model (`fit_pixels()`): y = base(doy) + b * A_c(t) + g_y(s) + e on standardised
  residuals; b (sensitivity to the cluster anomaly) shrunk to 1 (rho 10), g_y (own season-year anomaly,
  B-spline k = 48) smoothed (lambda 1) and shrunk to 0 (mu 3); uncertain observations weight 0.5; one
  robust (biweight) reweighting. Banded batched Cholesky (bandwidth 3), vectorised over pixels; all
  variables share the observations and weights, each has its own fit. Smoothing parameters chosen by
  held-out cross-validation (`calibrate_pixel_model()`, mgcv not needed); on the synthetic site mu 3
  beat mu 1 (relative error 0.599 vs 0.604).
- Metrics per pixel and season-year (and of the typical curve): mean, peak, peak_doy (middle of the days
  within 10 % of the amplitude from the peak, so flat tops do not jitter), up_doy and down_doy (half-way
  between the window-edge value and the peak). support.tif = kept observations per pixel-year in the
  window. Outputs metrics_<var>.tif, fit_<var>.tif (b + season-year coefficients), support.tif,
  pixelfit.rds; `pixel_fit()` rebuilds one pixel's curves.
- Stage 3-4 synthetic check (40 x 40, 2019-2023, drought 2021): season-mean RMSE 0.014, peak 0.010;
  drought mean anomaly -0.046 vs truth -0.047 (r 0.99; meadow -0.124/-0.119, heath -0.065/-0.073,
  birch -0.010/-0.019); peak_doy RMSE 1.7 d, up_doy 2.5 d (slope 0.80), down_doy 1.9 d (slope 1.35).
  Drought year thinned to 3 observations in half of the pixels: with the prior those pixels still give
  -0.046 (RMSE 0.006); without it -0.001 (RMSE 0.052), so the prior carries data-poor years and the
  support layer must travel with every anomaly. Speed: 1600 px x 5 indices x 5 years in 13 s, about
  2.3 h per million pixels per core.
- Memory (stages 3-4): blocks are sized from `memmax` (GB per worker process) by `pm_blocks()`: per pixel
  ~170 B per cube scene + 5000 B per season-year for the pixel models (130 B per scene for the priors),
  12 B per pixel-scene for the screening codes incl. the read_screen() halo (30 rows at 300 m), 0.5 GB
  fixed. The core fit works one variable and one season-year at a time (was ~300 B per pixel-scene, all
  variables at once: the first Kilpisjarvi run with 8 workers / 32 GB crashed RStudio). GDAL's block
  cache is capped at 256 MB (`terra::gdalCache`; default 5 % of the RAM GDAL sees, per process).
  Multi-layer outputs of fit_pixels() are striped, not tiled (tiles of 433 layers half-written by
  row blocks held ~0.6 GB). Explicit gc() calls cost 20 % time for no gain. Synthetic 501-px-wide site:
  2 workers x memmax 2 peaked at 3.7 GB in total. Note: the cube itself is tiled (256 x 256), so row
  blocks decompress whole tile rows (read amplification); striping the cube could speed reading.
- Every pixel-year gets a data-support layer, because cloudiness correlates with weather and the
  prior dominates in data-poor years.
- Validation built in: held-out observations, synthetic contamination and drought injection.

- Observation classes (`qa_classes()`): 0 rejected, 1 clear, 2 uncertain. Uncertain = SCL 3 (shadow),
  10 (cirrus), 2 (dark area) or within the cloud buffer; Sen2Cor flags these often over dark dense
  vegetation (seen in Kilpisjarvi: most peak-season observations dropped were SCL 3). The screening
  decides. `dist_cloud` counts only SCL 8/9 and snowman cloud (cube format 2). Default `min_sun` 10.
- Stage 1 baseline: cyclic cubic P-spline over day of year (k = 36, lambda = 0.03 relative to the
  pixel's summed weights, plus a first-order penalty with weight kappa = 3 so that the snow gap is
  bridged flat instead of overshooting: seen at Kilpisjarvi, baseline > 1 in winter), pooled over years;
  the largest gap in a pixel's observations (`gap_start`, `gap_end`) marks where it is undefined; shared robust (biweight) weights from the combined
  standardised residual of B02, B08, B11 and NDVI. Batched: X'WX from sparse banded products (Matrix),
  batched Cholesky vectorised over pixels.
- Stage 2 screening: transient residual = standardised residual minus weighted mean residual of trusted
  neighbours within +-20 days (persistent anomalies such as droughts are not removed). Tests: bright
  (blue up), dark (NIR and SWIR down), other (combined, only with trusted same-year neighbours, so
  the first observations after snowmelt are judged on contamination signatures only), over-corrected
  (blue < 0.005 or transiently far below the baseline, code 15: Sen2Cor clips negative reflectance; at
  Kilpisjarvi blue 0.0001 with NDVI 0.8 in May, on consecutive dates); uncertain observations use
  thresholds x 0.6. Bright observations within 3 px of snow are snow-mixed (code 16), not counted as
  contamination. Area flags at read time (`read_screen()`, code 14): local (share of signatures within
  +-300 m > 0.5, at least 30 screened neighbours; or mean transient blue of the kept neighbours > 1,
  stored per observation in tblue.tif), plus whole scenes only when nearly all contaminated (share >
  0.8 or mean transient blue > 2). At Kilpisjarvi a scene-wide blue rule (> 1) flagged 108 partly
  cloudy scenes and removed 10 % of the kept observations: mean blue rose with cloud cover (haze and
  adjacency near clouds), so it is applied locally. A site-wide 50 % rule flagged many partly cloudy
  Kilpisjarvi scenes and threw away their clean halves (flag share rose with cloud fraction; no
  orbit effect).
  At Kilpisjarvi the SCL 3 observations of a test pixel were real shadows (very dark), correctly
  rejected as dark.
- Kilpisjarvi screening check (median index departure from the baseline by code, three row blocks):
  kept clear (1) NDVI +0.01; local-blue flagged (18) NDVI -0.03..-0.04, mARI -0.2..-0.5, PSRI -0.04
  (bright 11: NDVI -0.14..-0.17, PSRI -0.07), so the local blue flag (threshold 1) removes real
  contamination. Kept uncertain observations (2) are mildly biased (NDVI -0.01..-0.03, mARI
  -0.05..-0.18): give them lower weight in the pixel models (stage 4).
- Totals at Kilpisjarvi (5 km, 928 scenes): 24 % of pixel-dates pass the masks; of these 63 % kept,
  26 % rejected per pixel, 11 % by area flags; about 140 kept observations per pixel.
- On the synthetic site: clean kept 98 % (masks alone 74 %), haze/thin cloud/shadow kept <= 2 %, false
  SCL shadows recovered 99 %, drought-year retention equal to other years.

## Stages

0. Data cube from snowman outputs, masks, indices, synthetic site.
1. Robust seasonal baseline per pixel, multiband (`fit_baseline()`, inside `screen_cube()`).
2. Screening (`screen_cube()`, `read_screen()`) and clusters from the baselines (`cluster_pixels()`).
3. Season axis and cluster priors (`season_axis()`, `cluster_priors()`).
4. Pixel models, metrics and support layers (`fit_pixels()`, `pixel_fit()`, `calibrate_pixel_model()`).
5. Anomaly products, trends, validation on real data (PhenoCam, field data).

Later: Landsat 1984- with local sensor harmonisation (sensor offsets as functions of NDVI level,
illumination and acquisition geometry, identified from overlap periods). A separate future package
(working name greenman) for the climate-driven semi-mechanistic model.
