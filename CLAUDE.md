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
- Pixel model (stage 4, to come): penalised splines fitted as batched penalised weighted least squares
  (shared basis and weights for all indices, own smoothing parameter per index), with a cluster
  (landscape) prior: pixel = a + b * cluster curve + own seasonal deviation + own anomaly. Smoothing
  parameters calibrated with mgcv on sample pixels. Robust weights: one joint set per observation,
  driven by contamination signals (blue, brightness, transience), not by single-index residuals.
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
3. Cluster priors and smoothing-parameter calibration.
4. Pixel models.
5. Metrics, anomalies, support layers, validation.

Later: Landsat 1984- with local sensor harmonisation (sensor offsets as functions of NDVI level,
illumination and acquisition geometry, identified from overlap periods). A separate future package
(working name greenman) for the climate-driven semi-mechanistic model.
