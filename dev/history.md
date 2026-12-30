# ruska: history of the development

The decisions made while ruska was developed, with the reasons, tests and numbers behind them. Until 30 December 2026 this
was `CLAUDE.md`; the short `CLAUDE.md` now holds only what has to be known to work on the package. The text below is
unchanged and roughly in the order in which it was written: an entry can be superseded by a later one, and some later entries
stand after the section "Stages". Search for the name of a function, a setting or a date. New entries go to the end, with the
date.

# Notes until 30 December 2026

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

- Natural landscapes; abrupt changes (defoliation, frost, fires, clear-cuts) are flagged, and the curves
  follow the realised dynamics (see "Drops stay in the curves"); a permanent change (fire, clear-cut)
  still breaks the assumption of one typical year per pixel.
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
- Timing (agreed 2026-12-01): year-to-year variation is mostly the same season shifted in time
  (snowmelt), so timing is modelled explicitly instead of as additive anomalies. A shift acts through the
  slope of the pixel's own typical curve: base_i(s - delta) ~ base_i(s) - delta * base_i'(s), linear in
  delta (Gauss-Newton around the current shift, re-evaluated). Shifts are split into spring (before the
  pixel's NDVI peak) and autumn (after it), smooth transition `width` 10 d, so a cluster-wide early spring
  moves a snowbed's green-up at the snowbed's time. Curve registration is essential: the stage-1 curve
  pooled over years is a blurred ramp (Kilpisjarvi-like snow gaps and +-10 d shifts), and shifts relative
  to it came out about half too small for early springs; the typical curve is refitted on aligned
  observations (doy - shift; `refit_typical()`, in chunks of 2000 px) and the shifts re-estimated,
  alternately. Cluster shifts are estimated from NDVI and shared by all indices; in stage 4 every index
  has its own tau and own shifts.
- Stage 3 cluster priors (`cluster_priors()`): per cluster (0 = whole landscape) and season-year a spring
  and an autumn shift (days) plus a smooth level anomaly (now: amplitude form for greenness/moisture
  indices, own basis k_level 24, lambda 3, robust; see "Smooth, realistic curves" and "Drops"), from
  precision-weighted, clipped (6 scales) departures; evenly spaced row blocks covering `max_pixels` = 1e5
  px. Shifts are estimated from NDVI (`timing_vars`) and used for all indices (mARI/PSRI/NIRv shifts did
  not converge, changes 9-14 d per pass; every index still gets its own tau and own shifts in stage 4).
  Priors are in scenes' worth of average timing information, because precision-weighted sums over
  thousands of correlated pixels overstate information (standard errors came out ~0.1 d, and a prior sd
  in days vanished): landscape towards 0 (`timing_scenes` 1), cluster towards the landscape's shift of
  the year (`cluster_scenes` 3). A phase (spring/autumn) of a season-year is undetermined when its
  information (summed scene means of squared slopes) is < `min_info` 0.2 of the median year's (e.g.
  2015 spring at Kilpisjarvi: imagery starts 5 Aug 2015): it gets the landscape's shift (0 for the
  landscape) and is left out of the centring over years. Passes: 6, steps capped at 10 d (`max_step`),
  sign-flipping steps halved, every 3rd pass a landscape-wide linear extrapolation of the steps (ratio
  <= 0.75, extra <= 5 d, only phases with info >= 0.5 of the median). Without these, 2016 (Sentinel-2A
  only, almost no August-September data) drifted to +41 d spring / -55 d autumn and dragged the others
  through the centring. A cluster-year with fewer than 3 scenes falls back to cluster 0.
  `timing = FALSE` gives the level curves only (for the additive model). Saved as priors.rds (`coef`,
  `timing`, `determined`, `info`, `history` of the passes).
- Kilpisjarvi subset (150 x 150 px from the centre, 928 scenes, 2015-2026, 8 clusters): landscape NDVI
  spring shifts converge to +-0.3 d by pass 6: late 2017 (+9), 2020 (+6), 2025 (+6); early 2024 (-10),
  2026 (-11); autumn 2016 -18 d (few data, treat with care). Pixel curves follow early/late green-up;
  shift maps follow the terrain. Honest held-out RMSE on 8 rows (NDVI / mARI; pixel lambda 100, mu
  0.3-1): additive 0.0384 / 0.424; timing with level lambda 0.3: 0.0381 / 0.429 (2024 spring -7.7 d),
  lambda 1: 0.0387 / 0.438 (-8.5 d), lambda 3: 0.0391 / 0.444 (-10 d). So flexible level curves predict a
  little better but take part of the limb changes from the timing; synthetic (pure shifts) favours
  lambda 3 (cluster-shift RMSE 2.1 vs 3.6 d at 0.3). (Default then 1; now 3 with the amplitude form.)
  own_sd 10 or 20 predicted worse than 5.
  Priors 7 min, pixel fit 8 min for 22 500 px on one core (2 for priors) here.
- Smooth, realistic curves (agreed 2026-12-01): the maintainer wants robustness and realism, not a close
  fit; a typical year has no wiggles, and years differ by earlier/later or faster/slower green-up and
  senescence and overall lower/higher greenness. Wiggles had two sources: (1) the typical curve, refitted
  with the stage-1 settings (36 knots, light penalty, tuned for screening) and without robust weights
  (Kilpisjarvi typical NDVI curves: 4.2 turning points in the season window); (2) the cluster level
  curves (48 knots), which added about 1.4 turning points to every season-year curve; the pixels' own
  g_y (lambda 100) added nothing. Fixes:
  - `refit_typical()`: shape constraint for greenness indices (`typ_unimodal` = ndvi, nirv, cire): one
    peak in the season window, via an iterated penalty on wrong-signed coefficient differences in season
    order (Bollaerts, Eilers & van Mechelen 2006; monotone B-spline coefficients give a monotone curve; up
    to 6 iterations, a penalised difference stays penalised); robust biweight weights (c 4, 2 rounds);
    a stiffer second-difference penalty blunted the limbs instead (toy: error 0.014 -> 0.031 at lambda
    0.3), so smoothness comes from shape and robustness. Per-pixel systems solved with a loop over base
    chol() (2.5x faster than the batched version at k 36). Kilpisjarvi: 1.00 turning point.
  - Level anomalies of greenness/moisture indices (`level_amplitude` = ndvi, nirv, ndmi, cire) scale the
    pixel's seasonal amplitude: level term = a_c(s) * (typ(doy - shift) - winter level), so they follow
    the pixel's own limbs, vanish outside the season and cannot add wiggles of their own; colour indices
    stay additive. Own basis `k_level` (default 24, knots ~17 d apart) instead of k = 48; lambda 3.
  - Validation with whole held-out scenes (`holdout_scenes()`, `cluster_priors(exclude_scenes = )`,
    `calibrate_pixel_model(scenes = )`): random held-out points sit in scenes the model has seen, so
    level curves that follow scene-wide artefacts (haze, illumination, atmospheric correction) look
    predictive. Kilpisjarvi, 37 held-out scenes, NDVI / mARI: additive k_level 48 0.0370 / 0.376;
    amplitude 48: 0.0374 / 0.379; 24: 0.0378 / 0.367; 12: 0.0381 / 0.364; additive 12: 0.0386 / 0.365.
    With random hold-out the ranking looked very different (amplitude 12: 0.0415 / 0.472 vs 0.0389 /
    0.437 old), i.e. the fine level structure was largely scene artefacts (clearly for mARI).
    Season-year curve turning points: old 3.7, amplitude 48: 2.4, 24: 2.1, 12: 1.9. Between-year SD of
    peak NDVI and peak day barely changed (0.037-0.040, 6.6-7.5 d).
  - Defaults now: cluster level lambda 3, k_level 24; pixel lambda 100, mu 1 (Kilpisjarvi calibration);
    priors run the non-timing variables only in the final pass (5x cheaper). Synthetic: peak RMSE 0.0091,
    peak_doy 1.6 d, up/down_doy 2.2 d.
- Drops (agreed 2026-12-01; abrupt negative changes such as moth defoliation of mountain birch, frost
  damage, grazing are flagged and excluded, not modelled; positive changes are smooth):
  - `detect_drops()` inside `pm_fit_timing()`, between the two fitting rounds: per pixel-year the longest
    run of >= `drop_min` 3 kept NDVI observations below -`drop_k` 3.5 robust residual scales of the
    pixel's own fit (MAD of the round-1 residuals; the stage-1 scales are inflated by the blurred
    baselines: 0.072 for a birch pixel whose drop was 0.13-0.19), within the season window, after
    >= `drop_pre` 2 normal observations (e > -1) where the pixel's shifted typical curve is in the upper
    half of its seasonal amplitude (a drop starts from normal greenness reached that season; a late
    green-up or a drought that keeps the pixel low from the start does not count). Values between -k
    and -1 neither extend nor break a run. The run's observations get weight 0 in round 2, so the
    curves and metrics describe the undamaged phenology; `drops.tif` holds per season-year
    drop_doy (first low observation), drop_size (mean residual, index units), drop_n.
  - Robust cluster levels (`cluster_priors(robust_level = TRUE)`): from the second pass, observations are
    biweight-weighted (c 4) by their distance from the previous pass's cluster level relative to their
    pixel's robust scale; non-timing indices run in the last two passes so they get this too. Without it
    a synthetic outbreak covering 37 % of a birch cluster lowered that cluster's 2023 level by 19 % (and
    so every undamaged pixel in it); with it +2 %.
  - Synthetic (40 x 40, 2019-2023, drought 2021, 40 % of birch defoliated in 2023 at day 190, severity
    0.35-0.65): 100 % of the 166 event pixels detected, start +5.4 d (sd 3.4; first clearly low
    observation), size -0.13; their 2023 peak vs the undamaged truth +0.005 (without detection -0.036),
    season mean -0.021 (-0.056; late-season observations after the run still pull the autumn shift).
    False alarms: none outside the drought year; in the drought year meadows (35 % greenness loss,
    their cluster mostly heath) 5.7 % without the normal-greenness condition, 1.9 % with it, 1.4 % at
    k 3.5 (1.0 % at k 4). Drought anomalies on the drought site with robust levels and drops: meadow
    -0.100 (truth -0.107), heath -0.071 (-0.074), birch -0.047 (-0.048).
- Autumn colour (agreed 2026-12-02): metrics for PSRI (yellowing), mARI (reddening) and the optional ARI
  must describe ecological differences between sites; the greenness metrics (mean, peak, half-way days)
  are wrong for them (the PSRI "peak" can land in spring: high PSRI after snowmelt from the brown canopy).
  - Kilpisjarvi shapes: PSRI high in spring, summer minimum (~doy 210), autumn peak ~doy 260-265, falling
    at leaf fall/snow; mARI rising through the summer to an autumn peak at the same time, with summer
    bumps in the typical curves (birch). mARI multiplies by NIR (B07), so it follows canopy density
    (summer level 0.75 at NDVI peak < 0.45, 2.5 at > 0.72).
  - `refit_typical()` valley-peak shape for `typ_valley` (psri, mari, ari): falling to a summer minimum,
    rising to one autumn maximum (searched in the later half of the season window), falling after it.
    Synthetic: 2 turning points (plain 3-7); mARI intensity r 0.98 (a mask bug that let the minimum be
    found after the peak flattened the red peak: 0.30 vs truth 0.43; fixed: 0.39).
  - `colour_metrics()` (metric set of the "autumn" index group with timing): relative to the pixel's own
    mid-summer = the day of its NDVI peak in that season-year (NDVI is computed first in each block; the
    stage-1 NDVI peak is the fallback): summer, peak, peak_doy (maximum after the NDVI peak), amp (peak -
    summer), amp_rel (amp / summer; for mARI comparable across canopy densities), up_doy / down_doy (first
    / last day above half the intensity; down_doy and days NA if the colour has not faded by the window
    end), days. Timing metrics only where amp > `colour_min` 0.5 residual scales of the index (birch and
    meadow have no red: their tiny noisy amp gave random peak days, mARI peak_doy RMSE 10 d -> 1.3-2.9 d);
    amp is kept everywhere.
  - Synthetic (birch 90 % yellow, heath 75 % red): PSRI onset RMSE 1.8 d (r 0.98), intensity r 0.94 (birch
    0.28 / truth 0.28, heath 0.18 / 0.19), peak day 5.9 d (synthetic PSRI levels off at the bare-ground
    value instead of fading, so no down_doy); mARI peak day 2.9 d, onset 3.9 d, end 3.2 d, intensity r 0.98
    (heath 0.39 / 0.43, birch and meadow ~0.03 / 0).
  - Kilpisjarvi subset: colour timing defined for 99 % (PSRI) / 86 % (mARI) of pixels; between years the
    colour onsets follow the NDVI decline (r 0.85 PSRI, 0.86 mARI over 2017-2026); reddening intensity
    varies between years (+-0.2: more red 2019-2022, 2025; less 2023, 2024, 2026); a yellow/red balance map
    (log2 of the intensities relative to their landscape medians) shows yellow lines and patches (likely
    birch/willow along valleys and streams) against red heath; mARI amp still rises with NDVI class
    (0.06 -> 0.59; amp_rel 0.09 -> 0.23), hence amp_rel and the ARI index (1/B03 - 1/B05, no NIR factor;
    needs screen_cube(indices = c(default_indices(), "ari"))).
- Timing validation against snowmelt (Kilpisjarvi subset, 2017-2026, landscape NDVI spring shifts vs the
  median per-pixel melt-out anomaly from snowman p_snow / SCL 11 in clear observations): current model
  (amplitude levels, shape-constrained typical curves, robust levels) r 0.85, RMSE 4.3 d; the model
  before the smoothing changes r 0.53, RMSE 7.2 d; an empirical green-up date (first crossing of half
  the pixel's NDVI range) r 0.63. The empirical green-up and the old additive model agree with each
  other (r 0.97) because both read a greener year as an earlier one; e.g. 2018 melted ~16 d early
  (warm May) but looked neutral to them (+1 / +3 d), the current model -4 d, 2019 (melt -6 d) -7 d.
  So threshold-crossing dates are not a valid check of the shifts; use snowmelt (independent of the
  model, which uses snow only to exclude observations) or ground observations. Green-up need not equal
  melt-out (it lags and depends on early-summer temperatures).
- Calibration leak (fixed): the additive model's held-out errors used the stage-1 baselines, which were
  fitted with the held-out observations; `calibrate_pixel_model()` now refits them without (the timing
  model refits its typical curves itself). With the leak the additive model looked 10 % (NDVI) to 15 %
  (mARI) better than the timing model; most of that was the leak.
- Stage 4 pixel model (`fit_pixels()`, timing): y = typ(doy - shift) + b * A_c(s) + scale * g_y(s) + e,
  shift = tau * D_c + d_sp * h + d_au * (1 - h); tau shrunk to 1 (rho_tau 10), own shifts to 0 (own_sd 5 d),
  b to 1 (rho 10), g_y (own season-year anomaly, B-spline k = 48) smoothed (lambda, default 100; PSRI 3, mARI and ARI 10) and
  shrunk (mu, default 0.1); with amplitude levels the level term is b * a_c(s) * (typ - winter level);
  g_y and the own shifts of a year solved jointly (bordered banded system: Schur complement on the 2
  shift columns), (tau, b) per pixel; 2 rounds (refit typical, 2 GN steps, robust reweighting between),
  uncertain observations weight 0.5. The additive model (`timing = FALSE`, priors without timing) is
  y = base(doy) + b * A_c(t) + g_y(s) + e on the stage-1 baselines (`pm_fit_core()`, one variable and
  year at a time). Smoothing parameters by held-out cross-validation (`calibrate_pixel_model()`).
  Kilpisjarvi additive calibration (before timing): lambda 100-300, mu 0.3 best (rel 0.910-0.915; NDVI flat
  over lambda 30-300, mARI wants smoother); random hold-out barely penalises stiff timing.
- Metrics per pixel and season-year (and of the typical curve): mean, peak, peak_doy (middle of the days
  within 10 % of the amplitude from the peak, so flat tops do not jitter), up_doy and down_doy (half-way
  between the window-edge value and the peak). support.tif = kept observations per pixel-year in the
  window. Outputs metrics_<var>.tif, fit_<var>.tif (b + season-year coefficients), support.tif,
  pixelfit.rds; `pixel_fit()` rebuilds one pixel's curves.
- Stage 3-4 synthetic check, additive model (old simulator: one landscape shift, sd 5 d; 40 x 40,
  2019-2023, drought 2021): season-mean RMSE 0.014, drought anomaly -0.046 vs -0.047; peak_doy RMSE
  1.7 d, up_doy 2.5 d (slope 0.80); drought year thinned to 3 obs: with the prior -0.046 (RMSE 0.006),
  without -0.001 (RMSE 0.052), so the prior carries data-poor years and the support layer must travel
  with every anomaly.
- Timing check (simulator with spring sd 7 d / autumn sd 5 d landscape shifts, type sensitivities
  0.8-1.3, pixel deviations sd 2 / 1.5 d; 40 x 40, 2019-2023, drought 2021; lambda 30, mu 0.3):
  up_doy anomaly vs true spring shift RMSE 1.8 d (slope 0.89) with timing vs 4.2 d (0.77) additive;
  down_doy 1.9-2.1 d vs 2.9 d; shift layers spring 1.2 d (slope 0.98), autumn 1.9-2.1 d (slope 1.1;
  autumn mixes with the drought's amplitude drop); season-mean anomaly RMSE 0.0049 vs 0.0063. Late-spring
  year thinned to 3 obs in half of the pixels: spring shift RMSE 1.8 d (1.3 d full); without priors the
  thinned shifts collapse (2.3 of 14 d). Cost: priors about 1.5x a plain pass per pass; pixel fit about
  2.7x the additive one (35 000 px x 441 scenes x 5 indices: 456 s on one core).
- Memory (stages 3-4): blocks are sized from `memmax` (GB per worker process) by `pm_blocks()`: per pixel
  ~170 B per cube scene + 5000 B per season-year for the additive pixel models, 380 B with timing (130 /
  330 B per scene for the priors without / with timing),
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
- Metric uncertainty (agreed 2026-12-02; `fit_pixels(n_draws = 20)`, timing model only): per pixel-year
  the own shifts and own level curve g_y are drawn from their posterior and the year curve and metrics
  recomputed; SD over draws = SE (`uncertainty_<var>.tif`: `<year>_<metric>_se`, `_spring_shift_se`,
  `_autumn_shift_se`, data shares `_spring_share`, `_autumn_share`, `_level_share` = 1 - posterior /
  prior variance of the own spring shift, autumn shift, season mean of g). Posterior = sigma^2 x inverse
  of the fit's penalised system (mgcv convention, so the posterior mean is the fitted estimate; sigma^2 =
  weighted mean square residual of the pixel, standardised units, floor 0.05^2). An earlier version put
  the data at precision W / sigma^2 against unscaled priors: larger SEs (synthetic spring 1.05 d,
  coverage 0.99) but inconsistent with the estimates; now spring SE 0.63 d vs RMSE 1.08 (coverage of
  +-1.96 SE 0.90), autumn 0.74 vs 2.9 (0.55: the autumn error is shared by a type-year, the drought's
  amplitude drop read as an autumn shift; within-cluster RMSE 1.2). So SEs are conditional on the
  typical curve, tau, b and the cluster priors: they describe pixel-level precision, not shared
  cluster-year errors. Draws factorise per year: `posterior_year()` (banded Cholesky of g's block,
  V = B^-1 C', 2 x 2 Schur complement of the shifts), `chol_band_back()`; the typical curve is tabulated
  per day (`curve_table()`, `table_eval()`, linear interpolation) instead of evaluating the spline per
  draw: cost 1.5x the fit without draws (was 3x); Kilpisjarvi subset 12.7 min on 2 workers. Kilpisjarvi
  (final version): spring shift SE 1.7-2.1 d in normal years (2.4-2.6 in 2015/2016, i.e. sigma ~0.5 of
  own_sd), spring share 0.36-0.60 (2015 0.01, 2016 0.07); autumn share 0.02-0.30 (autumn timing mostly
  from the cluster priors); level share 0.25-0.54; up_doy SE 1.2-1.8 d, down_doy 1.9-2.7 d, peak_doy
  1.7-5.7 d (flat summer tops: prefer up/down_doy); peak SE 0.007-0.009; mARI amp SE 0.07 at median amp
  0.23, peak_doy SE 3.1 d; PSRI up_doy SE 2.8 d. up_doy SE by support: <= 2 obs 9.9 d, 3-5 2.1, 6-10
  1.75, 11-20 1.64.
- Experimental, off by default (2026-12-02), both kept for sites where they may matter:
  - Scene offsets (`cluster_priors(scene_offsets = TRUE)`): per cluster and scene the transient part of
    the scene's mean departure from the fit (minus the mean of the cluster's scenes within +-10 d),
    shrunk by s2 / Var (s2 by the method of moments), added to the level prior at the observations in
    the pixel models (`prior_obs()`; metrics use the smooth curves). A first version also refitted the
    level curves and shifts by GLS with a scene random effect (Woodbury: scene stats scaled by
    1 / (1 + s2 W), timing stats minus c T_a T_b): on a synthetic site with simulated path-radiance /
    gain errors (`simulate_s2_site(scene_noise = 0.15)`) it made peak RMSE 0.0085 -> 0.0101 and spring
    shifts 0.66 -> 0.81 d, so it was removed. Transient offsets: no change on that site (offsets vs
    simulated errors r -0.39 only: most scene departures are not the simulated artefacts); Kilpisjarvi
    scene hold-out NDVI 0.0376 -> 0.0386, mARI 0.369 -> 0.363; scene noise sd 0.07-0.12 of the NDVI
    amplitude.
  - Rates (`cluster_priors(rates = TRUE)`): timing parameters 3-4 per cluster-year, r adds r * (s -
    limb centre) days, centres = stage-1 NDVI half-way days, spring/autumn split by a sharp (3 d)
    weight at the peak (`pixel_limbs()`, `rate_terms()`, `cluster_shift()`; with the 10 d shift weight
    the autumn rate leaked onto the green-up through (s - autumn centre) of -50 d, and spring rates came
    out at 0.4 of the truth); pixels follow tau * cluster rates; stats generalised to nt parameters
    (`timing_stat_names()`). Synthetic with `rate_sd = 0.25`: spring rates at ~0.55 of the truth
    (1 - 1 / r), autumn not recovered; peak RMSE 0.0101 -> 0.0087, mARI up_doy 3.69 -> 3.45 d. No-rate
    synthetic: spurious +-0.15, metrics about equal (spring shift 0.99 -> 1.14 d). Kilpisjarvi: not
    converged at pass 6 (rate steps at the 0.1 cap), spring rates up to +0.46 (2018), spring shifts vs
    snowmelt r 0.84 -> 0.72. If revisited: pixel-level own rates are not modelled; check identifiability
    against the amplitude level and the gaps at melt-out.
- New test sites (2026-12-02, releases `varangerbotn` / `Alps` of poniitty/ruska-testdata, assets
  `varangerbotn_sub.tar`, `alps_sub.tar`: ready cubes, 150 x 150 px; run with 8 clusters, memmax 1.5 x 2
  workers, n_draws 10):
  - Varangerbotn (1027 scenes 2015-2026, UTM 35N, 4 orbits): season start day 16, window doy 136-288.
    E-W elongated features in all baselines and cluster maps (residual scales, NDMI peak, winter snow
    patterns): looked like striping but are in a native 10 m band too and follow the terrain, most likely
    raised beach ridges (to be confirmed by the maintainer). Spring shifts 2017 +11.5, 2026 -10.5, others
    within +-3.5 d. Snowmelt check r 0.56 (melt-out anomalies +-15 d, green-up shifts +-5 d; 2019 melt
    -15 d but green-up +3 d): melt-out under birch canopy is hard to detect and lowland green-up is
    temperature-limited, so this check is weaker here. Drops: 1.7 % of pixels in 2020, start doy 226-229,
    were a run of hazy / cloud-edge scenes (13-17 Aug 2020, blue 0.05-0.10 vs 0.03, partly cloudy 34-58 %)
    that defeated the transient screening (neighbours hazy too) and the local area flags (share 0.15-0.42)
    and recovered by late August. Added the recovery test to `detect_drops()` (`fit_pixels(drop_recover =
    20)`: a run after which two kept observations come back above the run mean + half the depth within
    20 days is not a drop): 2020 1.7 % -> 0.24 % (0.93 % with 0.7 of the depth). Synthetic defoliation unchanged
    (166 / 166, false alarms 1.6 % in the drought year). Open: multi-day haze episodes pass the screening
    and also bias the curves of undamaged pixels.
  - South Alps (611 scenes, one orbit, year-round data): season start day 74 (unobserved period 65 d),
    window doy 158-315. Priors converged (last pass 0.9 d). Spring shifts 2022 -15.3 (snow-poor drought
    year), 2024 +14.1, 2026 -10.7; peak anomaly 2022 -0.027. Snowmelt check r 0.98, RMSE 3.2 d on the 5
    years with melt-out in > 20 % of pixels (2022 melt -30 d, shift -15). Bare/rocky centre: noisy
    typical up_doy there.
  - `screen_cube()` memory: 10 000 px x 1027 scenes took 3.3 GB per worker (2 workers OOM in a ~6 GB
    container); blocks now sized by `memmax` (350 B per pixel-scene). A missing screen.rds (screening not
    run or stopped) now gives a clear error (`read_screening()`).
- Water and shores (2026-12-02, maintainer's request): `water_mask()` (run at the end of `screen_cube()`,
  or once on an existing cube) writes water.tif: share of clear snow-free observations (SCL 4/5/6)
  classed water (SCL 6 or snowman p_water >= 50) and a mask (share >= `water_max` 0.5 plus a
  `water_buffer` 1-px shore ring). Masked pixels get code 20 in `read_screen()` (no kept observations
  anywhere downstream), no cluster, NA metrics. Varangerbotn subset: lake and pond 314 px + 109 shore
  px (1.9 %); wet mires and dense vegetation that Sen2Cor sometimes calls water have shares <= 0.2 with
  peak NDVI 0.7-0.8, so they stay. Existing cubes: water_mask(cube), then cluster_pixels() and the rest.
- Pixel shrinkage `mu` 1 -> 0.1 (2026-12-02): local damage before the NDVI peak (maintainer: insect
  damage cuts the peak rather than causing a drop) is not flagged as a drop, so it must come through
  the pixel's own g_y, which mu = 1 shrank strongly. Synthetic (40 x 40, 2019-2023, 40 % of heath
  defoliated in 2022 from doy 165, severity 0.5; true 2022 peak anomaly -0.166 vs undamaged +0.023):
  estimated -0.048 / -0.101 / -0.137 at mu 1 / 0.3 / 0.1 (level share 0.37 / 0.66 / 0.85; drops flagged
  in 28 / 13 / 0 % of the damaged pixels, which then hid the damage from the curves); undamaged
  pixel-year peak anomaly RMSE 0.0028 / 0.0031 / 0.0034. Kilpisjarvi scene hold-out (37 scenes, lambda
  100): NDVI 0.0376 / 0.0371 / 0.0370, mARI 0.369 / 0.371 / 0.373. So 0.1.
- Drops stay in the curves (maintainer, 2026-12-02: "model the realised index dynamics whatever the reason;
  record flags, but the effects must stay in the annual curves"; this replaces "flagged and excluded").
  `fit_pixels(drop_exclude = FALSE)` default: detected drop observations keep full weight in round 2
  (exempt from the robust biweight, which treated them as outliers) and their pixel-year's data get
  `drop_boost` 10 x weight against the g_y smoothness/shrinkage (and own-shift priors), so the smooth
  curve follows the abrupt drop. Synthetic defoliation (s2d, 2023, day 190, just after the peak; true
  damaged season mean 0.442, peak 0.711; undamaged 0.554 / 0.721): excluded 0.522 / 0.701 (RMSE 0.087),
  kept boost 1 0.452 / 0.608 (smeared drop lowers the peak), boost 10 0.442 / 0.683 (RMSE 0.007), boost 30
  0.440 / 0.695. Detection 159 / 166 with mu 0.1 (was 166 at mu 1). `drop_exclude = TRUE` keeps the
  old undamaged-phenology option. Cluster levels stay robust (a damaged patch must not move its cluster).
- Colour-index fit (maintainer, 2026-12-02: a Varanger PSRI season-year curve missed plentiful spring and
  autumn-peak observations; "needs to be improved a lot"). Diagnosis on Varanger rows 60-65 and 110-115
  (scene hold-out: 10 % of the scenes, all pixels): mu and the robust weights were not the cause (PSRI
  residual RMSE 0.032 / 0.031 / 0.030 at mu 1 / 0.1 / 0.01). Two causes:
  - g_y penalty: lambda 100 (tuned on NDVI) in units of observation precision; PSRI's stage-1 scale is
    large (0.048), so a short autumn bump was far too costly. Share of pixel-years with a phase mean
    residual > 0.03: spring 10 % -> 2 %, autumn 235-265 7 % -> 2 % at lambda 3. Held-out PSRI 0.0399
    (100), 0.0389 (10), 0.0389 (3), 0.0394 (1); mARI 0.601 (100), 0.603 (10), 0.608 (3); NDVI 0.0420 (100),
    0.0418 (30, 10). Per-variable lambda/mu (`year_penalties()`, named vectors; `pen_groups()` computes the
    banded factors once per distinct penalty). Default `fit_pixels(lambda = c(100, psri = 3, mari = 10,
    ari = 10))`. NDVI stays 100: at 30 the round-1 fit absorbed part of abrupt drops (synthetic
    defoliation detected 117 instead of 159 / 166; curves equally good: damaged 2023 mean 0.444 vs 0.442
    truth).
  - Low-sun colour artefact: late in the season (sun < ~18 deg) kept observations often have blue > red
    over snow-free ground (NDSI < 0, NDVI normal: z ~0), PSRI 2-3 residual scales low (to -0.6); they
    pulled the typical curves below the summer minimum after the autumn peak (curves diving to -0.2 at
    the window end). In summer blue > red is common over dense canopy (10 % of July-August observations,
    harmless). `pm_block_data()` drops observations with sun < `screen_args$low_sun_blue` (default 20)
    and B02 > B04 for all indices (stages 3-4; 1.2 % of kept observations at Varanger). With both
    changes: held-out PSRI 0.0399 -> 0.0364, late-season (> doy 265) misfit share 17 % -> 5 %, spring 10 %
    -> 1.6 %; NDVI unchanged (0.0419), mARI 0.601 -> 0.604.
  - Rejected: no first-order (kappa) penalty inside the season window of the typical curve (fit better,
    held-out PSRI worse: 0.0418 vs 0.0400); no robust weights in the typical curve (held-out worse).
  - Synthetic (smooth colour truths, so less smoothing can only add noise): NDVI metrics equal or slightly
    better; PSRI peak / amp RMSE +8 % (0.0129 -> 0.0139), mARI amp +10 %, colour timing unchanged.
- Utsjoki subset (release `Utsjoki`, asset `Utsjoki_sub.tar`, 1072 scenes 2015-2026, 150 x 150 px; Macaria
  fusca outbreak on Betula nana reported 2021-2023; run 2026-12-03 with the model before the colour-fit
  changes, 8 clusters, n_draws 10): water 7.6 %; priors not converged at pass 6 (clusters 4, 6, 8 up to
  9.6 d; use passes 9). Peak NDVI anomaly relative to the pixel's median of 2017-2020 and 2024-2026:
  landscape median 2019 -0.058, 2021 -0.032, 2022 -0.052, 2023 -0.066, 2024 +0.017; pixels < -0.08 and
  < -3 SE: 22 % (2019), 14 % (2022), 37 % (2023), 0 % (2024). 2019 hit all clusters alike (birch-forest
  clusters -0.07..-0.08); 2022-2023 concentrate in clusters 4 and 8 (typical peak NDVI 0.58 / 0.64,
  heath; 2023 -0.080 / -0.103, 26 % strongly low in both years) while the greenest clusters lost
  -0.02..-0.04. Within those clusters pixel anomalies of 2022 and 2023 correlate (r 0.69-0.74), also with
  2019 (0.54-0.80), not with 2024 (0.1). Example pixels: flattened NDVI curves (peak ~0.55 vs 0.65-0.72)
  and PSRI without its summer minimum in 2023 (browning); full recovery, even above typical, in 2024. No
  drops flagged (damage before the peak), as expected: the signal is in the season-year curves.
- Finishing the northern workflow (2026-12-03):
  - Cluster priors run until the shifts settle: `cluster_priors(passes = 12, tol = 1)`: timing-only passes
    until no determined shift changes by more than `tol` days (or passes - 2 are used), then two final
    passes with all variables (shifts still updated, no extrapolation); `priors$converged`, `priors$passes`.
    The every-3rd-pass extrapolation makes the jumps at passes 3 and 6 (Utsjoki: largest changes 10, 10, 7,
    4.4, 3.9, 9.7, 1.6, 1.2, 0.5 d, converged at pass 9, 11 passes in all). The drifting elements at Utsjoki
    were heath clusters' autumns in the outbreak years 2022-2023 (amplitude loss partly read as a shift).
  - Screening in two passes (`screen_cube(passes = 2)`): observations flagged in the first pass are left
    out of the neighbour means of the second, so that runs of contaminated scenes do not hide each other.
    Varanger: 0.9 % fewer kept observations; those removed only by pass 2 have blue +0.82, NDVI -0.60,
    PSRI -0.58, mARI -0.78 baseline scales (kept: -0.30, +0.25, +0.05, +0.14), i.e. contamination.
    Synthetic: clean kept 95.34 -> 95.29 %, thin cloud kept 1.06 -> 0.98 %. It does not catch the August
    2020 haze run at Varanger (13-17 Aug, kept obs -7..-11 %): landscape-mean NDVI -1.6..-2.1 baseline
    scales but blue only +0.4..+0.7 (normal range up to 1.2), and per observation the departures stay
    under the thresholds; a scene- or area-level NDVI test would also catch the onset of real large drops
    (defoliation), so it is left open (the drop recovery rule keeps it from being flagged as a drop).
  - `tune_smoothing()`: lambda per variable from held-out scenes on evenly spaced row blocks (default about
    4000 px, 10 % of the season's scenes; honest when the priors left those scenes out), production fits
    (robust, drops); the stiffest candidate within `tol` 0.5 % of the best held-out RMSE; NDVI fixed at 100
    (`fixed`, drop detection). Saved as smoothing.rds; `fit_pixels(lambda = NULL)` (now the default) uses it,
    otherwise c(100, psri = 3, mari = 10, ari = 10). Held-out RMSE over lambda 1 / 3 / 10 / 30 / 100 / 300
    (3000 px, scenes seen by the priors, ~20 min per site on one core):
    Kilpisjarvi NDVI 0.0332 / 0.0329 / 0.0328 / 0.0330 / 0.0332 / 0.0333, NIRv 0.0242..0.0236, NDMI best 3
    (0.0359), PSRI 0.0304 / 0.0297 / 0.0291 / 0.0288 / 0.0285 / 0.0284 (stiff best), mARI flat 0.332-0.334;
    Varanger (with the low-sun rule) NDVI flat 0.0434-0.0437, NIRv best 1 (0.0326), NDMI best 3 (0.0398),
    PSRI 0.0359 / 0.0360 / 0.0362 / 0.0364 / 0.0365 / 0.0365, mARI best 3-10 (0.539) vs 0.544 at 300. So the
    PSRI smoothness is site-specific (Varanger wants flexible curves, Kilpisjarvi stiff) and the hand-set
    default (3) would be wrong at Kilpisjarvi; and held-out errors are dominated by scene noise (differences of
    1-7 %), which is why the tolerance is small. Most of the Varanger PSRI gain (0.0399 -> 0.0364) came from
    the low-sun rule, the visible fit at the autumn peaks from the smaller lambda.
  - Utsjoki refit with all of this (priors converged in 11 passes / 28 min, fit 42 min on 2 workers with
    other jobs running): outbreak signal unchanged (pixel peak anomalies old vs new r 0.976 / 0.995 in 2022 /
    2023; clusters 4 / 8 2023 -0.079 / -0.102 vs -0.080 / -0.103), the convergence warnings of the report gone.
- Roihu run times: a fit of a full 5 km site took hours when the 8 workers got 12-27 % CPU each on a
  shared node (load 330); per block, measured here, 750 px x 1027 scenes took 44 s (55-61 s with 20
  draws) and 1.0 GB at memmax 1. `screen_cube()` / `fit_pixels()` print progress with time left.
- Speed (2026-12-03, profiled on a Varanger block, 900 px x 1027 scenes, 20 draws; same machine): 79 s -> 59 s,
  results identical (NDVI/NIRv/NDMI/mARI metrics to 1e-10; 2e-5 of PSRI values differ, by float order).
  `table_eval()` / `cyclic_eval()` use linear indices and wrap only out-of-period positions (`%%` and
  two-column matrix indices were the cost; beware a 2-column index matrix being read as matrix
  indexing); `bspline4()` without `^`; `refit_typical()` sums the 10 distinct basis products per pixel and
  knot interval with one rowsum() instead of a 16-fold sparseMatrix (7.8 -> ~2 s); `box_sum3()` builds the
  integral image with loops over one dimension and returns only the block's rows, so `read_screen()` of
  6 rows with a 300 m halo takes 4.5 s instead of 12.3 s (3 of 924 000 codes changed, float order of the
  tblue sums). Left: `%*%` and banded solves (~25 %), cube reads (~10 %, tiled cube), and the priors
  re-read every block in every pass (caching the final screening codes as a raster would save that).
- Parallel set-up (2026-12-06): `set_workers()` (used by every parallel step) starts the future
  multisession workers with OMP/MKL/OpenBLAS/BLIS/Accelerate threads 1 (env vars at worker start-up via
  `rscript_envs`; thread counts are fixed when a library loads) and caps `workers` at
  `future::availableCores()` (Slurm, cgroups). On Roihu each of 8 workers had started 8 OpenMP threads
  on the job's 8 cores (affinity printout `Process ... level 1 thread 000-007 affinity 16-23`): the pixel
  fit ran ~4x slower than the per-block measurement (19 vs ~5 min per 9-row block). A plan set by the
  user is kept; its workers are checked once per session (message if threaded). A single process
  (workers = 1) keeps the session's BLAS threads (changing them needs RhpcBLASctl).
  Then (Utsjoki, same day) no speed-up: top showed the 8 workers and rsession at 12.4 % CPU each (~1.1
  cores for the job; node load 350 of 384 cores, 13 % idle, so not node contention). Confirmed: all 8
  workers Cpus_allowed_list 278 (rsession 278-285); Roihu's environment sets OMP_PROC_BIND=close,
  OMP_PLACES=cores, OMP_NUM_THREADS=8, OMP_DISPLAY_AFFINITY=true. Diagnosis: all on one core. With OMP_PROC_BIND set in the HPC environment, a single-threaded OpenMP runtime binds its
  process to the first core of its list, and worker processes inherit the affinity of the session that
  starts them. Fix: workers also get OMP_PROC_BIND=false, KMP_AFFINITY=disabled, and `worker_setup()`
  (first call in every worker task, with the GDAL cache cap) widens the affinity to the job's CPUs
  (`job_cpus()`: cgroup cpuset, else Cpus_allowed_list; passed as RUSKA_CPUS) with parallel::mcaffinity();
  workers are capped at max(availableCores(), job CPUs). Tested by pinning a session to one core.
  Confirmed on Roihu (Alps 5 km, 611 scenes, 8 workers x memmax 3): screening 2 min, priors 6 min (12
  passes), pixel fit 4 min per 14-row block at CPU 99 %, ~20 min in all (Kilpisjarvi before: fit 2.5 h).
  The Alps fit then crashed the R session after 24 of 36 blocks (8 workers x memmax 3, 32 GB job):
  the main session collects a whole batch of block results (one per worker) before writing, and their
  size depends on pixels x output layers (~5000 doubles per pixel with 20 draws), not on scenes, so a
  site with few scenes gets big blocks (14 rows) and ~2-4 GB of results in the main session on top of
  RStudio's own (~6 GB seen at Utsjoki). Fixes: fit_pixels() caps block cells at memmax / (workers x
  output bytes x 2.5); `check_memmax()` lowers memmax so that (workers + 1) x memmax <= 80 % of the
  job's memory (`job_memory_gb()`: SLURM_MEM_PER_NODE / _PER_CPU, else cgroup memory.max), in
  screen_cube(), cluster_priors() and fit_pixels().
  Alps 5 km then finished in 46 min (memmax auto 2.8, 6-row blocks, fit 21 min). Full area: season start
  day 11 (winter gap only 30 d, lower snow-free terrain; subset 74), window season days 103-314; spring
  shifts 2022 -14.3, 2024 +11.2, 2026 -10.6 (subset -15.3, +14.1, -10.7); 2017 level -0.13, autumn
  -9.9 d, down_doy -20 d; colour reliable shares 0.01-0.37, red onset (doy ~205-245) before yellow
  (~230-270), to be looked at. scene_check() flagged a January 2022 episode: it now judges only
  scenes in the season window.
- Static class, snow rule, plausibility and darkness rules (2026-12-07; maintainer: melt_median speckle
  and holes on rock / in shadow, "shooting" outliers, non-vegetated areas):
  - Melt-out speckle cause: snow_dates() searched melt-out only up to the pixel's stage-1 NDVI peak; on
    rock / in shadow that peak falls anywhere, so the window ended under snow (holes) or a false
    snow-free observation (shadowed snow) gave an early date; plus medians of a single year. Now
    `snow_free_season()`: the season-year's longest snow-free run (days spanned, ties by count) after
    `drop_ephemeral()` (lone snow, +-10 d) and `drop_snow_episodes()` (<= 2 snow obs between snow-free
    runs of >= 2 obs, runs <= 20 d apart; a single snow-free obs is no run); dark obs (B08 < 0.03)
    unknown; flag 3 = bracket > `max_bracket` 30 d (not dated); melt_median needs `min_years` 3. Alps
    subset: changes only on bare pixels (|diff| > 15 d: 1.3 % of peak NDVI < 0.2, 0.1 % elsewhere),
    late outliers (doy 280-300) gone; Kilpisjarvi subset identical (median |diff| 0); 12 % of Alps
    pixel-years flag 3 (one orbit, cloudy springs).
  - Class (`cluster_pixels()`, class.tif layers class / class_stage1): 0 water, 1 static (stage-1 NDVI
    peak in the window < `static_peak` 0.15, or amplitude < `static_amp` 0.04 with peak < 0.25), 2 weak
    (relative amplitude < 0.2), 3 seasonal; `update_class_flexible()` at the end of fit_pixels() marks
    flexible clusters 4. An snr rule with the stage-1 scale (inflated) would have marked 18 % of the
    vegetated Kilpisjarvi subset (amp / scale < 3; < 2: 0.7 %), so absolute NDVI. Alps subset 12 %
    static (the bare centre), Kilpisjarvi 0; synthetic "barren" has NDVI peak ~0.26 (sparse vegetation),
    so the test raises static_peak to 0.3. Static pixels: no cluster, weights 0 in pm_block_data()
    (their obs kept in d$static_obs), metrics from `static_metrics()` (typical = stage-1 baseline mean /
    peak in the window, year = + median departure of kept obs, SE 1.25 x 1.4826 MAD / sqrt(n); colour
    NA), typical_features() uses the baseline as their typical curve and has a `class` layer,
    extract_points() gives them `static_curves()`, site_report() `classes`.
  - Plausibility (`qc_timing()`, fit_pixels(min_snr = 3, max_se = 10, min_obs = 0)): timing metrics NA
    where typical amplitude < 3 x the pixel's robust residual scale (`p$rsd`, MAD of the final fit's
    residuals), per year where SE > 10 d, optionally with < min_obs kept obs in the half of the season
    they describe (`half_season_counts()`: before / after the year's NDVI peak; colour after it), and
    `no_season`: gap-axis sites, typical NDVI peak < 0.3 in the last third of the window (South Alps
    subset: 83 pixels with typical green-up doy 248-272, NDVI peak 0.12-0.19 in October; the rule
    flags 233 px = 1.2 %, 89 % of the up_doy > 220 outliers; stage-1 peak 0.15-0.3 pixels are otherwise
    plausible, median up_doy 176, so static_peak stays 0.15). min_obs 3 (agreed first) removed 16 / 29 %
    of Kilpisjarvi up / down_doy and 61 % of Alps up_doy with SEs ~2 d (prior-led, not outliers; removed
    values deviate no more from the year median than kept ones), so it is off by default.
  - Darkness (`model_rules()`, `rule_drop()`, screen_args dark_nir 0.03 / dark_vis 0.01, also in
    point_obs()): kept obs with B08 < 0.03, or B03/B05 (mARI, ARI) / B06 (PSRI) < 0.01, dropped. Alps
    subset: of 5700 obs with B08 < 0.03 the screening had kept 15, so a safety net only.
  - Terrain shadow: no DEM correction. `inst/scripts/shadow_check.R`: cos(i) from the DEM and the scene's
    sun angles for the kept obs of a point sample, standardised residuals by cos(i) class and index; run
    it on Roihu with snowman's DEM before deciding on a DEM rule (cost estimate: horizon angles for 36
    azimuths over a buffered 30 m DEM, seconds to minutes per site; the DEM must reach ~10 km beyond
    the site for cast shadows at low sun).
- `site_report()`: per season-year table (scenes, support, landscape shifts, info, determined, cluster
  spread, level, metric anomalies, data shares, SEs, drops), clusters, convergence per pass (landscape
  spring/autumn, clusters), screening shares, plain-language warnings and PNGs in `report/`. Kilpisjarvi:
  autumn landscape shifts still moved at pass 6 (2015 -1.7 d, 2021 +1.3 d; spring <= 0.2 d).

- Global test sites (2026-12-03, release `global` of poniitty/ruska-testdata, 9 cubes of 100 x 100 px:
  Ambanizana (Madagascar rainforest), Ampelonas (Greek cropland), GoldenGate (South African grassland, fires),
  GreenMountain (Vermont deciduous), Lesotho (afroalpine grassland), Oulanka (boreal conifer/mire),
  Palermo (Mediterranean grass/shrub), Saguaro (Sonoran dryland), Serengeti (savanna). Maintainer: no
  vegetated surface is excluded; a natural/tundra mode (the timing model) plus a general mode that follows
  any curve shape (multiple peaks, harvests, burns), less precisely; trend work later uses natural areas.
  - Clear (SCL 4/5) share of pixel-dates: Ambanizana 0.31 (~7.5 kept obs per pixel-year, all months),
    Oulanka 0.40 (none Dec-Jan), GreenMountain 0.57, others 0.72-0.89 (Palermo 72 kept obs per pixel-year).
    SCL marks 6.6 % of Ambanizana pixel-dates snow (false; lowland tropics).
  - Season axis: at 7 sites there is no observation gap; the old rule then took the 5-day bin with the
    fewest kept observations (the cloudy wet season, i.e. the green peak, in the tropics) and could
    return day 368. Now `season_axis(min_gap = 30)`: gap centre if the gap is >= 30 d, else the minimum
    of the median stage-1 NDVI baseline (`greenness_minimum()`); `axis$rule`. Starts: Ambanizana 341,
    Ampelonas 235, GoldenGate 245, GreenMountain 92, Lesotho 245, Palermo 186 (winter-green season inside
    one season-year), Saguaro 183, Serengeti 232; northern sites unchanged (gap).
  - Priors with the new axis: Palermo converged (pass 8, 1154 scenes; 2 workers x memmax 1.5 crashed a
    worker, 1 worker x 2.5 ran); Serengeti did not converge in 12 passes (landscape spring shifts -38..+34 d,
    steps capped at 10 d: rain-driven green-up varies by more than a month, beyond the linearised shift).
  - Crude decomposition of pixel-year departures from the stage-1 baseline (NDVI, in-window, weighted LS
    on -base' (shift) and base - floor (amplitude)): SD of the landscape-year median shift 9-12 d at
    Serengeti, GoldenGate, Lesotho, Saguaro vs 5.6-5.9 d at Kilpisjarvi, Varanger, Utsjoki; 2.5-3.6 d at
    Ambanizana, Ampelonas, GreenMountain; amplitude factor SD 0.44 at Saguaro (pulses), 0.03 GreenMountain.
    R2 values did not separate the regimes (noise and blurred baselines dominate), so the site diagnosis
    needs fitted typical curves, not stage-1 baselines.
  - Fire scars were screened out: 62-78 % of the first observations after a burn (NBR drop >= 0.25, the
    next two also low) were coded dark at GoldenGate / Lesotho. `screen_cube(keep_steps = TRUE,
    step_window = 30)`: a flagged dark/other/over-corrected observation is kept when the following
    observations within 30 d stay at least half as dark in NIR and its NDMI is below the trusted preceding
    ones (a shadow darkens NIR and SWIR alike); kept first post-burn observations GoldenGate 14 -> 88 %,
    Lesotho 23 -> 92 % (incl. uncertain: SCL calls fresh scars "dark area"); Varanger +0.15 % kept.
    Requiring the same departure in the next scenes (|z - z_after| < 1.5) kept only 21 %: scars fade fast.
  - False snow (SCL 11) in the tropics costs no kept data (snow pixels are cloud anyway; neighbours only
    get code 16 instead of 11), so no rule. Oulanka (evergreen conifer): kept NDVI rises from 0.67 (May)
    to 0.75 (October) as the sun sinks, NIR and SWIR fall: an illumination effect, not phenology; the
    typical curve peaks in October. Open: sun-angle effects in evergreen canopies.
  - `cluster_priors(init_range = 60)`: before pass 1 a 3-d grid search per cluster-year and phase
    against the stage-1 baselines (`prior_block_grid()`, `init_shifts()`: parabola refinement, landscape
    value where the weight < 0.2 of the median, centred). Serengeti: 12 passes, last change 6.5 -> 1.5 d;
    landscape spring shifts vs an empirical green-up date (landscape median NDVI crossing) r 0.60 -> 0.86
    (2021: -38 -> -9 d, 2024: -37 -> -19 d). Kilpisjarvi: spring shifts unchanged, autumn within 2 d (2015
    -9.4 -> -11.6), converged.
  - General mode = the additive model (`cluster_priors(timing = FALSE)`, `fit_pixels(timing = FALSE,
    drop_var = c("ndvi", "ndmi"))`): stage-1 baselines as typical curves (no shape constraint),
    metrics + `peak_metrics()` (n_peaks: local maxima over +-14 d with prominence >= 25 % of the
    amplitude; peak2, peak2_doy; trough, trough_doy between the two highest peaks), drops in each drop
    variable without the normal-greenness condition (flagged only). Ampelonas typical n_peaks 1 / 2 / 3+:
    62 / 28 / 10 %. Not done: drop_boost and tune_smoothing() for the additive model.
  - `fit_pixels(events = TRUE)` (both modes): events.tif, per season-year step_doy, step_size, step_n from
    `detect_steps()` on the NDMI departure from the stage-1 baseline (raw NDMI flagged the fast dry-season
    drying in Serengeti every year): step >= max(0.08, 4 x robust scale of successive differences) below
    the median of the 3 previous kept observations (within 60 d), the next 2 (within 30 d) at least half
    as low, NIR down >= 15 % (and staying >= 7.5 % down; drying after a rain pulse lowers NDMI through
    SWIR). Share of pixels with a step per season-year (3 x 3 rows): GoldenGate burn years 37-76 %, others
    0-2 % (row 50 NBR: burns Aug 2016, Jul 2018, Aug 2020, Sep 2023, Aug 2024); Lesotho 2017 / 2023 31-34 %;
    Ampelonas 42-75 % every year (harvests); Serengeti 51-87 % every year at doy 70-190 (grazing by the
    migration or burning; not verified).
  - `diagnose_site()` (after clusters; diagnosis.rds): per cluster amplitude / residual scale (snr), share
    of pixels whose baseline has >= 2 peaks, share of pixel-years with steps, kept obs per pixel-year;
    "general" if multi >= 0.3, steps >= 0.35 or snr < 3; site "natural" if >= 70 % of pixels are in natural
    clusters. Natural: GreenMountain, Lesotho, Oulanka, Palermo (0.73), GoldenGate (steps 0.02-0.30),
    Kilpisjarvi, Varanger, Utsjoki (0.79), Alps (0.83); general: Ambanizana (snr 2.1-2.9, wiggly
    baselines), Ampelonas (steps 0.34-0.62), Saguaro (snr 2.3-2.8), Serengeti (steps 0.24-0.53). The mode is
    a suggestion per site; a per-cluster mode inside one fit is not implemented.
  - Per-cluster modes (2026-12-03, maintainer: per-cluster modes where needed, data must lead at
    Serengeti). The general mode now lives inside the timing framework: `cluster_priors(general =
    "diagnosis" | cluster numbers)`; general-mode pixels (`general_pixels()`) get cluster and own shifts
    fixed at 0 (D forced 0 each pass, own-shift prior nu 1e4), typical curves without shape constraint
    (`refit_typical(free = )`) and smoothness `typ_lambda_general` 1, additive levels (`level_factor()`),
    no timing information to their cluster or the landscape, the drop condition on normal greenness off,
    and a data weight per variable (`fit_pixels(general_weight = )`, = natural lambda / general lambda from
    `tune_smoothing()`, equivalent to dividing their lambda and mu). Peak metrics now also in the timing
    mode. `pixel_fit()` rebuilt general pixels with the amplitude level (curves looked 0.14 too low at a
    Serengeti peak; the fitted metrics were right) - fixed.
  - Ampelonas wiggles came from the typical curve: the stage-1 screening baseline (k 36, lambda 0.03, pooled
    over years with changing crop calendars) had 12 turning points per season-year and every year curve
    inherited them. Typical-curve lambda for general pixels on held-out scenes (NDVI, 8 rows): Ampelonas
    0.03 / 0.3 / 1 / 3 -> 0.178 / 0.175 / 0.176 / 0.180 (turning points 11 / 5 / 3 / 2.6), Serengeti 0.102 /
    0.098 / 0.102 / 0.115, Saguaro 0.058 / 0.056 / 0.056 / 0.058; so 1.
  - Serengeti with clusters 1, 4, 5, 7, 8 general (steps 0.35-0.53; natural 2, 3, 6: 184 of 1400 sampled px):
    the priors' shifts no longer settle (last change 4 d), as only the small natural clusters inform them.
    tune_smoothing() held-out NDVI RMSE of the general pixels over lambda 0.1 / 0.3 / 1 / 3 / 10 / 100:
    0.0445 / 0.0464 / 0.0524 / 0.0594 / 0.0659 / 0.0743 (they want flexible curves: rain pulses, grazing,
    fire); natural pixels NDVI flat (0.0572), NIRv/NDMI/PSRI best at 1 (grid edge). Example general pixel:
    the season-year curves follow 0.8 peaks the timing model had flattened.
  - Ampelonas, all clusters general: general NDVI 0.1 best (0.0851), 0.3 0.0859, 1 0.0891, 100 0.1077; at 0.1
    the year curves wiggle through data gaps, hence `tune_smoothing(tol_general = 0.02)` (-> NDVI 0.3,
    NIRv 0.1, NDMI/PSRI 0.3, mARI 3). Example pixel 4883: typical curve 12 -> 6 turning points per year, year
    curves 11 -> 10 (they follow observations that scatter by +-0.1 within weeks; whether that is crop
    dynamics or noise is open; a stiffer lambda by hand is the fallback).
  - Low sun at polar sites (kept NDVI, Sep-Nov, minus the same pixel's 8 Aug-2 Sep median, by sun elevation,
    4 x 5 rows): Kilpisjarvi -0.07..-0.13, Varanger -0.05..-0.19, Utsjoki -0.04..-0.07 (falling as the
    sun sinks: senescence dominates; no late rise in the landscape medians); Oulanka (evergreen) +0.002..
    +0.005 at 15-25 deg, -0.03 at 10-15 deg where 98 % of observations have blue > red and are dropped by
    the low-sun rule. Monthly medians Oulanka Aug 0.735, Sep 0.735, Oct 0.751: the October "peak" is a
    plateau + 0.016.
  - Mode sensitivity (Serengeti, mixed fit vs all clusters seasonal, same smoothing): clusters seasonal in
    both fits barely change (median |diff| peak 0.003, up_doy 2 d: only through the landscape priors).
    Clusters that switch: season mean robust (median |diff| 0.007, pixel-year anomalies r 0.92), peak 0.048
    (p90 0.14; anomalies r 0.47), up_doy 14 d, down_doy 6 d, peak_doy 12 d (anomalies r 0.23-0.58; up_doy and
    peak_doy jump between the short- and long-rains peaks, anomaly SD 64-138 d in both fits). 55 % of their
    pixel-years have 2+ peaks in the flexible fit vs 4 % in the seasonal one (one-peak shape constraint);
    in-sample NDVI residual RMSE 0.021 flexible vs 0.052 seasonal (seasonal-in-both clusters 0.049 vs 0.048).
    Cluster 1 (steps 0.35, general) vs cluster 2 (0.34, seasonal) shows the threshold's arbitrariness: cluster
    1 peak diff 0.029, up_doy 10 d. So the mode should be chosen by fit (held-out error per cluster), and
    timing metrics for two rainy seasons need per-peak definitions.
- Round 2026-12-03 (late), after the maintainer agreed to items 1-8 (as far as wise):
  - Modes renamed after their assumptions: "seasonal" (timing model) and "flexible" (no timing, any shape,
    data-led), not natural / general; a natural savanna can need the flexible mode. `cluster_priors(general =
    )` keeps its name; diagnosis.rds modes are "seasonal" / "flexible" ("general" still read).
  - Fit-based modes: `tune_smoothing(compare_modes = TRUE, mode_margin = 0.03)` compares per cluster the
    held-out RMSE of the seasonal fits (lambda grid, each variable at its best value; NDVI not held at its
    fixed 100) with the flexible alternative (priors with all clusters flexible and level priors 0; lambda
    0.03 / 0.1 / 0.3 / 1 / 10); flexible where the geometric mean of the RMSE ratios over the variables is
    < 0.97. Saved as smoothing.rds `modes` (+ `mode_sums`); `cluster_priors(general = "fit")`. Kilpisjarvi:
    all 8 clusters seasonal (ratios 1.00-1.04, NDVI 1.00-1.05; 7 min for 2000 px); Serengeti (all-seasonal
    priors): flexible in 1, 2, 4, 5, 7, 8 (ratio 0.90-0.95, NDVI 0.69-0.78), seasonal 3 (0.971, at the
    margin; NDVI 0.84) and 6 (1.00; sparse, typical peak NDVI 0.37). So the diagnosis (steps) had cluster 2
    wrong. Extra cost: 5 fits of the sampled pixels besides the 6 of the tuning.
  - Flexible pixels keep their shrinkage: the data weight divides the smoothness penalty only; an extra
    per-pixel ridge mu (gw - 1) (`band_system(ridge = )`) keeps mu, so curves return to the typical curve
    and the priors in data gaps (before, mu was divided too and gaps were bridged by free extrapolation);
    tuning and production now agree (tuning fits used lambda with mu undivided). The posterior draws use
    the same weights and ridge.
  - `site_report()`: modes per cluster (with the diagnosis values and the held-out ratio), a warning when
    the fitted modes differ from tune_smoothing()'s, when > 70 % of the pixels are flexible and the timing
    did not settle, event shares per season-year (step_share, step_doy, step_dark) with a warning above
    5 %; timing data shares over seasonal pixels only.
  - Event types (`step_type` in events.tif): 1 darkening (red after / before < 1.1: fire scar, flooding),
    2 brightening (harvest, mowing, grazing, clear-cut). 3 x 3 rows: GoldenGate 100 % / 0 %, Lesotho 100 %,
    Ampelonas 14 % / 86 %, Serengeti 42 % / 58 %.
  - `cache_screen()`: final read_screen() codes for the whole cube in codes.tif (INT1U, pixel-interleaved
    strips) + codes.rds (arguments); read_screen() uses it while newer than screen.tif / water.tif /
    screen_scenes.csv and made with the same arguments; cluster_priors() writes it when missing or stale.
    Varanger block of 6 rows: 4.1 -> 0.05 s; the cache took 27 s for 22 500 px x 1027 scenes.
  - Not done, for discussion: honest tuning on scenes the priors never saw, per-season
    timing metrics for two rainy seasons, sun-angle correction in evergreen canopies, stage 5 (anomalies,
    trends).
- Continuous curves without a winter gap (2026-12-04; maintainer: keep the winter gap where plant
  activity shuts down - nothing to join -, but join the season-years where there is no winter break, and
  let the data lead as in a continuous GAM): `fit_pixels(continuous = NULL)` -> TRUE where
  `axis$rule == "greenness"` (timing model only). In the last round, after the timing, tau and b, each
  pixel's own curve is refitted as one B-spline over the whole series (`series_basis()`, the knot spacing
  of the season-year basis, same lambda and mu per day, same weights incl. robust / drop boost / flexible
  weight and ridge): one extra banded solve per variable (Serengeti fit 11.4 min on one worker, about the
  same as before). Its coefficients fill the season-years' g slots in order (pixel_fit() rebuilds them).
  The cluster level curves are blended across boundaries (`prior_at(fade = 20)`: half and half at the
  boundary, weights falling linearly to 0 at 20 d). Serengeti one-day jumps at the boundaries (NDVI,
  6 x 12 sampled pixels): 0.020 median / 0.065 p90 before -> 0.001 / 0.004; with the continuous own curve
  alone still 0.020 (the jumps came from the cluster level curves, the own part was already continuous).
  Shifts are still estimated per season-year (the boundary is at the greenness minimum, where the curve is
  flat), and the posterior draws (SEs) still use the season-year systems.
- Two growing seasons per season-year (2026-12-04): `peak_metrics()` gives per season s1 / s2 (time order)
  mean, peak, peak_doy, up_doy, down_doy (half-way from the season's own minimum on each side), replacing
  peak2 / peak2_doy; the season-year is split at the trough of the pixel's typical curve
  (`season_split()`, two peaks at prominence >= 0.1; NA = one season, s2 NA). Seasons defined by the
  peaks found in each year mixed the short and long rains at Serengeti (rains merge into one season or
  one fails in many years; typical-curve dip only 10-15 % of the amplitude): between-year SD of the
  half-way days (80 sampled px, NDVI) s1 down 55 -> 20 d, s2 up 26 -> 10 d, s2 down 8 -> 10 d, s1 up 29 d
  both ways; 55 of 80 pixels have a split. No SEs for these (the draws compute the main metrics only).
- `extract_points(cube, points)` (2026-12-04): points (GeoPackage path, SpatVector or sf; reprojected,
  polygons to centroids) -> curves (daily fitted values per season-year window, typical curve, shifts,
  resid_sd = MAD of the pixel's kept residuals, n_eff = triangular-weighted kept obs within +-15 d,
  days_to_obs, se = resid_sd / sqrt(max(n_eff, 1)): a support-based rough SE, not the posterior), kept
  observations (as the models used them: cached screening codes 1/2 minus the low-sun rule), metrics
  with SEs and support. Reads only the points' cells (`point_obs()`, `pixel_fit_state()` and pre-read rows
  shared by `pixel_fit(state = , series = FALSE)`): Kilpisjarvi 100 points 22 s (was ~10 s per point via
  pixel_series(), which reads whole cube rows). terra 1.7.65 segfaulted writing a GeoPackage in a session
  after the fitting steps (tests write the points first); reading works.
- Round 2026-12-05 (maintainer: proceed with the ranked list, parsimoniously):
  - Haze episodes: `scene_check()` (regular sample of 300 px via extract_points(); per scene the median of
    (kept obs - fitted curve) / pixel resid_sd; scene flagged below `z` -2 with >= 20 sampled obs; episodes =
    >= 2 flagged scenes within 7 d, with their share of the season-year's observations), ~20 s, run by
    `site_report(haze = TRUE)` (table `haze`, years$haze_scenes / haze_share, a warning per episode). Real
    damage does not show (the curves follow it), haze does (transient). Varangerbotn: 2020-08-13..17 (3 scenes,
    z -4.8, 5 % of the year's obs), 2019-06-11..16 (-2.4), 2021-08-17..19 (-3.3), 2021-08-27..29 (-3.3); 5 % of
    scenes are below -2.4 (single low scenes are common, hence the 2-scene rule). Report only, no reweighting.
  - Weak seasons / evergreen: `fit_pixels(min_rel_amp = 0.2)`: where (max - min) / max of the pixel's stage-1
    NDVI baseline in the season window is below 0.2, peak_doy and down_doy (also s1_/s2_ and their SEs) of
    the non-colour indices are NA (`mask_low_season()`); the ratio is written as `typical_ndvi_rel_amp` in
    metrics of non-colour indices. Share below 0.2: Oulanka 35 %, Ambanizana 50 %, Kilpisjarvi and Utsjoki 1 %,
    Varangerbotn, GreenMountain, Serengeti 0 (medians 0.23 / 0.20 / 0.28-0.32 / 0.47-0.68).
  - Boundary SEs at no-gap sites left as they are (season-year systems); per-season metrics still without SEs.
  - Honest tuning: `tune_smoothing(honest = TRUE)` (default) refits the priors without the held-out scenes
    (`holdout_priors()`: production settings, started from their shifts via `cluster_priors(init = )`, about
    `honest_pixels` 3e4 px, saved as priors_holdout.rds via `cluster_priors(file = )`, reused while newer than
    priors.rds and for the same scenes). Same 2000 px and scenes as before: Kilpisjarvi held-out RMSE +1..3 %
    (more for stiff candidates), NIRv lambda 100 -> 30, mARI 300 -> 10 (flat), modes all seasonal, 11 min
    (priors ~4); Serengeti (all-seasonal priors) +3..8 %, lambdas unchanged, flexible/seasonal ratios 2-5 %
    lower, cluster 3 0.971 -> 0.948 (now flexible), 6 stays seasonal; 9.7 min. (Code changes since the old
    runs, e.g. the flexible ridge, also enter the ratio differences.)
- Products for the maintainer's three uses (2026-12-05): (1) site dynamics linked to weekly sampling and
  local data, (2) landscape patterns of autumn colour (onset, intensity, red vs yellow; ending less
  important), (3) typical patterns as predictors of vegetation classes / parameters. Tundra first, but
  general. Anomalies relative to the typical curve (maintainer's choice), split into shared vs local.
  - `typical_features()`: typical curve every `step` days per index, typical metrics, between-year SD of
    annual metrics (years with >= 5 obs; days as season days), tau, b, n_years, and melt_median / melt_sd /
    melt_n when snow.tif exists. Kilpisjarvi 22 500 px: 145 layers, 14 s (up_doy SD median 6.3 d, peak SD
    0.035, tau 0.88-1.13).
  - `extract_points()` curves: anomaly = value - typical = anom_timing_shared (typical shifted by tau x the
    cluster's shifts, minus typical) + anom_timing_local (own shifts) + anom_level_shared (b x cluster level)
    + anom_level_local (own g_y); exact (4e-16). `pixel_fit()` returns `shifted_shared` and `own`.
    State: rate (slope per day), stage (position between the season's minimum on that side of the peak and
    the peak), phase (before / green-up / peak >= 0.9 / senescence / after, 15 % thresholds as MCD12Q2 /
    MS-LSP), days_since_up; NA state for colour indices. `summarise_periods(ex, periods)`: means over
    sampling intervals per point and index, phase at the middle, kept obs. With snow.tif also `ex$snow`.
  - Colour fixes in `fit_pixels()` (timing mode): PSRI peak only while the canopy is present (NDVI year
    curve >= `colour_canopy` 0.25 of the way from its post-peak minimum to its peak; `canopy_days()`; not
    for mARI: heath keeps red leaves and reddening lowers NDVI); amp_rel only for `colour_rel_vars` (mARI,
    ARI; Kilpisjarvi PSRI summer level 0.04-0.11, ratio unstable); new amp_norm = amp / typical NDVI
    amplitude (> 0.05; SE = amp SE / NDVI amplitude); per season-year peak_gap (days from the modelled
    colour peak to the nearest kept observation) and aut_n (kept obs after the NDVI peak). Draws do not use
    the canopy limit. Kilpisjarvi refit 9.2 min (2 workers, n_draws 10): PSRI peak_gap median 6 d (p90 23).
  - `colour_summary()`: colour.tif (per year balance = log2 of red / yellow intensity, each over the
    landscape median of all years' intensities, offset 10 % of the median; typical_balance with the typical
    medians; balance_se from the intensity SEs; reliable = peak_gap <= 10 for both indices and onsets
    defined; snow_cut = snow-on <= later colour peak + 7 d) and colour_summary.csv per season-year and
    cluster. Kilpisjarvi: redder 2019-2022 (balance +0.53..+0.74), less 2016-2018, 2023-2024, 2026 (as found
    earlier); snow cut 2020 53 %, 2023 54 %, 2024 85 % (snow-on medians ~268-270, colour peaks ~262), reliable
    shares 0.01 (2016) to 0.89 (2025). Cluster balance 2020 from -0.38 (cluster 3, yellow) to +1.16.
    (A first snow-cut rule against the colour end flagged > 90 %: PSRI rarely fades, litter.)
  - `snow_dates()` (output only, not a model input): per pixel and season-year melt-out = midpoint of the
    last spring snow observation and the first snow-free one after it (spring = until the pixel's stage-1
    NDVI peak), snow-on mirrored after the peak; snowman p_snow >= 50 snow, < 20 snow-free, in between
    skipped, clear = p_cloud <= 30, sun >= 5; SCL (11 / 4-5) only for scenes without classification;
    lone snow observations between snow-free ones within 10 d ignored; SE = bracket width / sqrt(12);
    flags 0 bracketed, 1 before the first obs (hi only), 2 not by the end (lo only). Synthetic (30 x 30,
    3 years, revisit 3): 96 % bracketed, RMSE 3.1-3.4 d, bias +1.4..+2.2 d (mostly snow-free = after the
    50 % cover point), truth within bracket +-4 d 100 %, +-1.96 SE coverage 0.92-0.97. Kilpisjarvi (23 s):
    all bracketed, median bracket 2-18 d by year (2023 cloudy), pixel median melt doy 140-162, between-year
    SD 10.5 d (green-up 6.3 d); landscape melt anomaly vs NDVI spring shift r 0.78, pixel-year melt vs
    up_doy anomalies r 0.55; green-up a median 28 d after melt-out.
- No trend analysis with Sentinel-2 (maintainer 2026-12-04): stage 5 = anomaly products and validation.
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

## Landsat (started 2026-12-07)

Maintainer's aims: (1) multi-year typical phenology and index characteristics per pixel as predictors
(vegetation models, habitat classification, SDMs); (2) trends that account for phenology and its change,
uneven observation numbers and uncertainty, separating a longer season, a higher peak and a season-wide
level increase (peak NDVI alone depends on observation number and quality); (3) sensor harmonisation inside
the statistical model, solved locally (level nonlinearity, illumination: latitude, terrain, sun angle),
not global linear coefficients. Long-term change is the priority; browning episodes matter for mechanisms.

- snowman Landsat files (`extract_landsat()`): `<base>/<site>/imagery/<file>.tif`, Collection 2 Level-2
  DN (INT2U, NAflag 0), layers named after the assets: SR_B1..SR_B7, ST_B6 (TM/ETM) or ST_B10 (OLI),
  QA_PIXEL, QA_RADSAT; `imagery/lss_final.csv` (file, id, DATE_ACQUIRED, CLOUD_COVER, SUN_ELEVATION,
  area, collection, tier, satid, path, row, date, time; no sun azimuth: computed); `classifications/` as
  for Sentinel-2; `predictors/` ALOSDEM.tif, slope.tif, ESALC.tif, ESAW.tif. File names
  `<sat>_L2SP_<pathrow>_<date>_<procdate>_02_<tier>_<hhmmss>GMT.tif`.
- `build_cube()` detects the platform from the scene table (`site_platform()`). Landsat bands are stored
  under the nearest Sentinel-2 names (B02 blue, B03 green, B04 red, B08 NIR, B11 SWIR1, B12 SWIR2) on the
  Sentinel-2 scale (refl x 10000 + 1000, offset 1000), so indices, screening and models run unchanged;
  QA_PIXEL / QA_RADSAT become SCL-like classes (`landsat_scl()`: fill 0, saturated 1, cloud 9 / 8 by
  confidence, shadow 3, cirrus 10, snow 11, water 6, dilated cloud 2 = uncertain, clear 4, else 7).
  scenes.csv `sensor` TM / ETM / OLI, `relative_orbit` = WRS path, `tile` = path+row; `meta$platform`.
- Indices: `default_indices(cube)` keeps those the bands allow (Landsat: NDVI, NIRv, NDMI; no PSRI / mARI,
  which need red-edge bands); `nbr` added. `cluster_pixels(vars = NULL)` uses the fitted ones.
- `simulate_landsat_site()`: the synthetic Sentinel-2 site rewritten as Landsat files, satellites in turn,
  optional per-satellite band gains (`sensor_gain`) for harmonisation tests.
- `landsat_scl()` QA_RADSAT (QA version 2, `landsat_qa_version` in the cube settings, so older Landsat
  cubes are rebuilt): saturation (bits 0-6) marks only otherwise clear pixels (Kilpisjarvi: 17 % of
  pixel-dates were "saturated", 62 % of them snow, 38 % cloud by snowman), dropped pixels (bit 9) and terrain
  occlusion (bit 11) are fill. The C2 shadow flag marks 12 % of pixel-dates (a quarter snow): uncertain, as SCL 3.
- `subset_site()`: centred (or given) square crop of a snowman site, same layout, tar for releases.
- Kilpisjarvi Landsat subset (release `Kilpisjarvi-Landsat`, asset kilpisjarvi_10km_sub.tar, 150 x 150 px
  at 30 m, 1076 scenes 1984-2026: 347 TM, 320 ETM+, 409 OLI; cube 2 min, screening 2 min; water 11.9 %;
  season start day 26, window season days 126-250). Kept in-window obs per pixel-year: 1984-98 0.2-3.4
  (TM only), 1999-2012 1-5 (8.7 in 2006), 2013-22 4.5-9, 2023-26 9-16; ~190 in all. Within-season timing:
  late third 16 % of obs in 1984-98, 30 % in 2013-26 (median season day 176 vs 187), so annual
  statistics are biased by sampling as well as by count. L7 overpass drifted from ~10:10 to ~09:10 GMT
  (2020-23, 08:00 in 2023).
- `sensor_offsets()`: departures of kept in-season obs from the stage-1 baseline, cluster x season-year
  effects absorbed (within transformation, `fe_wls()`), offset_s + slope_s x (NDVI level - 0.5) per
  sensor vs OLI, biweight; sensors.rds. Kilpisjarvi (30 rows, 2.5 min): NDVI ETM -0.025 (slope +0.027:
  gap smaller at high NDVI, as Roy 2016 / Xu & Guo 2014), TM -0.042 (TM is tied to OLI only through
  ETM, 7 shared years); NIRv -0.013 / -0.012; NDMI -0.020 / -0.016. Offsets at 0.5 were stable between
  year and cluster x year effects; the TM slope was not (-0.04 / -0.01). The TM-to-OLI step (~0.04 NDVI)
  is about half the uncorrected 1984-98 to 2023-26 change (~0.10). Synthetic test: ETM NIR x 0.94 is
  recovered, no offset where none was simulated.
- Literature (inst/notes/landsat_harmonisation_review.md): OLI - ETM+ surface NDVI +0.0165 over CONUS,
  level-dependent (Roy 2016); regional/seasonal functions beat global ones (Richardson 2025); Arctic
  greening work cross-calibrated L5/L8 to L7 with random forests on NDVI, doy and coordinates and estimated
  annual max NDVI from 17-year phenology fits (Berner 2020, LandsatTS); rising summer observation counts
  explain ~half of Alpine late-melt greening of annual max NDVI (Bayle 2024); L7 drift +0.003 NDVI by
  2020, more later (Qiu 2021). No method puts sensor terms, phenology and trend in one model with
  propagated uncertainty: that is the ruska design.
- Trend model (agreed direction, maintainer 2026-12-07: annual curves cannot be relied on before ~2000;
  the phenology model is a control for phenology; landscape priors tell early/late years and reduce pixel
  uncertainty; outputs: trends of integral, median and peak greenness, peak timing, amplitude etc., so
  that the kind of vegetation change can be inferred; tundra and tropical mountains only, slow gradual
  change, abrupt shifts only where the data clearly show them): y = typ(s - shift_y) with
  shift_y = tau D_c(y) + beta_sp (y - y0) [spring] / beta_au (y - y0) [autumn], amplitude x
  (1 + beta_amp (y - y0)) and level + beta_lev (y - y0), cluster-year shifts and levels from the priors
  as anomalies, sensor terms offset_s(level) [+ sun-elevation term for the L7 drift] in the observation
  model, years shrunk to the priors; trend metrics from the fitted trend curves, SEs from draws incl. the
  sensor terms.
- Papers read in full later (maintainer's PDFs): Ju & Masek 2016 (L5 NDVI 0.019 below L7 from 3-day
  triplets above 54 N, multiplicative 1.037: the TM gap grows with NDVI, which the linear level term
  covers; view direction 0.002-0.004 NDVI only), Qiu 2021 (L7 drift: ~40 min earlier, SZA +8 deg by
  2020, NDVI +0.0026, SWIR1 -0.0067, more from 2021: hence `sensor_class()`: LE07 from 2020 = "ETMd", its
  own offsets), Bayle 2024 (1 obs underestimates NDVImax 30 % late-melt / 11 % early; false trends up
  to 0.0015 NDVI/yr; medians biased alike; remedy: multi-year phenology models).
- Harmonisation in the models: `pm_block_data()` subtracts offset_s(level) (`sensor_offset_matrix()`,
  level = stage-1 NDVI baseline at the doy) from every observation of a multi-sensor cube with
  sensors.rds; `cluster_priors()` runs `sensor_offsets()` first if sensors.rds is missing (delete it, or
  rerun sensor_offsets(), and rerun the priors after changing the sensor classes).
- `fit_trends()` (R/trends.R; agreed design): per pixel theta = (tau, b, beta_sp, beta_au, beta_amp,
  beta_lev) with t = (season_year - t0) / 10: shift += (beta_sp h + beta_au (1 - h)) t, level += (beta_amp
  (typ - floor) + beta_lev) t; solved directly from the profiled system (`trend_gn_step()`: per season-year
  the own curve g and own shifts eliminated, as the bordered banded system of pm_fit_timing(); exact joint
  solution and its inverse for the SEs) inside `pm_fit_timing(trend = )` (Gauss-Newton steps, 2 robust
  rounds; continuous own curves off with trends); typical curve refitted on observations minus the level
  trend, so it describes year t0. Pixel betas are deviations from the cluster dynamics (tau x D_c(y),
  b x A_c(y)); totals add the cluster's linear trends (`cluster_trends()`: equal-weight regression over
  determined years of the yearly cluster shifts and season-mean level anomalies; information weights let
  the data-rich recent years decide: synthetic spring -6.3 vs realised -3.3 d/decade, equal weights -3.6).
  Priors on the deviations (per decade): shifts sd 10 d, amplitude 0.25, level 0.01 (0.05 let amplitude
  and level trade off within the season window: amplitude 0.076 vs 0.043, level -0.011 spurious).
  Metric trends from the trend curves at t = +-0.5 (mean, median, peak, amplitude, peak_doy, up_doy,
  down_doy, season_length), SEs from 20-30 draws of the pixel deviations (sigma^2 x inverse) and the
  cluster trends (their year scatter); sensor-offset uncertainty not yet included. trend_<var>.tif +
  trends.rds. Synthetic (30 x 30, 2001-2020, early years thinned to 35 / 60 %, real-era sensors, ETM NIR
  x 0.96, drought 2010; truth = each pixel's realised linear trend incl. the year effects): spring -3.56 vs
  -3.26 d/decade (r 0.72, RMSE 1.3), autumn 3.56 vs 4.05 (r 0.85), amplitude 0.056 vs 0.043 (r 0.83),
  season length 5.9 vs 7.3; pixel deviations shrunk to the cluster trend (slopes 0.6-0.8); SEs
  conservative against the realised truth (they include the year scatter of the cluster trend). Fit
  33 s for 900 px x 544 scenes on one core.
- Kilpisjarvi Landsat subset, first trend run (2026-12-07; 8 clusters, 2 workers: priors 11 min, not settled
  in 12 passes: changes 2-4 d per pass with 43 sparse years; trends 11.5 min, 30 draws; t0 2005): sensor
  offsets vs OLI at NDVI 0.5: ETM -0.031, ETMd -0.026, TM -0.047 (NDMI -0.030 / -0.009 / -0.026).
  Landscape NDVI trends per decade: spring -2.2 d (SE 1.0), autumn -1.5 d (1.0), amplitude +3.8 % (1.0).
  Pixels (median, p10-p90): peak +0.013 (-0.005..0.025), mean +0.013, amplitude +4.8 %, spring -2.7 d,
  autumn -2.6 d, peak day -2.5 d, season length 0; peak greening |z| > 2 in 54 %, browning 5 % (sparse,
  low-NDVI clusters, peak 0.3-0.4: amplitude -2..-8 %); NDMI mean trend ~0. Earlier autumn is to be
  checked (early era has few late-season observations; snow-on dates; ground data).
  Two defects found and fixed with it: (1) snowman's Landsat classifications are NA in straight bands
  (e.g. columns 44-51, 8 % of pixels in > half of the scenes; images and predictors complete there; a
  snowman issue, likely chunk / tile seams): `qa_classes()` rejected them, so those pixels had ~95 instead
  of ~230 observations and wider SEs (rectangular patches in significance maps); now judged like
  unclassified scenes. (2) Cluster-trend draws shared by a block gave block-shaped SE patches: now per pixel.
- More test sites (2026-12-07, release `more-landsat`: Pizol_sub (Swiss Alps, 878 scenes, steep: slope median
  32 deg), MtElgon_sub (Uganda/Kenya, ~4000 m, 664 scenes, no winter gap: season axis by greenness), Svalbard_sub
  (916 scenes, 15 WRS paths, sun 14-35 deg; 89 % of kept obs OLI)). Full pipeline 2 workers x memmax 1.5:
  priors 6-12 min, trends 10-13 min per site. Priors not settled in 10 passes at Pizol and Mt Elgon.
  fit_trends() crashed at Svalbard on a season-year without scenes in a block (year_basis(numeric(0))): fixed.
- Sensor offsets at Svalbard were the decisive finding: ETM+ and OLI share 3 scenes (2013), TM and ETM+ 9 scenes
  (2006). The landscape FE estimator (cluster x year effects, offsets from shared years only) gave TM +0.018
  (one year) and no ETM correction at all (min_share), and the trend run then showed NDVI mean +0.074 / decade,
  amplitude +27 % / decade, spring -6 d / decade: an artefact. Hence the harmonisation v2 (`sensor_offsets()`):
  - Step 1, observations, cluster x season-year effects absorbed, robust, SEs clustered by scene: level slope b_s
    and sun term c_s x (air mass - site median) per sensor (identified by shared years), and sensor-independent
    illumination terms: dsun (sun elevation minus the season's typical one, harmonic fit over the scenes; /10 deg)
    and dcosi (terrain part of cos i minus that under the typical sun; slope/aspect from snowman's
    predictors/ALOSDEM.tif via `terrain_layers()`, terrain.tif), each with a level interaction. b_s, c_s combined
    with priors (`sensor_priors()`).
  - Step 2, scene x cluster means of the corrected departures: offset a_s against per-cluster linear trends +
    RW2 deviations (sd = rw_scale x year-anomaly sd) + iid year anomalies + scene noise (variances from OLI),
    prior a_s ~ N(literature, 0.03). The scene, not the pixel, is the unit of replication (scene noise sd
    0.025-0.033 NDVI). A sensor with many shared years is identified by them; one with few by trend continuity;
    with neither it stays at the prior and its uncertainty goes into the trend SEs.
  - Offsets (NDVI at level 0.5 and the site's typical sun; overlap-only estimates agree where overlap is rich):
    Pizol (sun 49 deg) ETM -0.013, ETMd -0.020, TM -0.025; Mt Elgon (56) -0.029, -0.002, -0.029; Kilpisjarvi (38)
    -0.027, -0.034, -0.050; Svalbard (27) ETM -0.084 +- 0.008, TM -0.101 +- 0.011 (data share 0.93 / 0.86; the 3
    shared 2013 scenes alone -0.084). Svalbard robust to rw_scale 0.3-10: ETM -0.082..-0.087, TM -0.082..-0.108.
    Tier T2 vs T1 effect 0.005 (not misregistration). Likely cause: LEDAPS (L4-7) and LaSRC (L8-9) diverging at
    low sun (USGS cautions SR at > 65 N and low sun). Within-site sun terms are mixed (Kilpisjarvi ETM -0.018 per
    air-mass unit; Pizol ~0), so the sun dependence is mostly between sites.
  - Illumination terms: NIRv +0.10..+0.17 per unit dcosi (+0.3..+0.5 x level), i.e. reflectance-scaled indices
    carry the terrain illumination; NDMI -0.07..-0.18; NDVI small and site-specific. They matter where a sensor
    observed under another sun: ETMd dsun -2.4 deg (Kilpisjarvi), -8 (Pizol), -13.5 (Mt Elgon); Svalbard TM / ETM
    +3 deg (near-noon paths only) against OLI's many paths (dsun sd 6.6 deg within a season day).
  - `pool_sensor_offsets(cubes)`: meta-regression of the site offsets on site air mass (tau by moments, >= 0.005)
    -> priors with offset_site_sec for sites with little overlap. Leave-Svalbard-out prior: TM -0.082 +- 0.027
    (Svalbard's own -0.101), ETM -0.028 +- 0.040 (three mid-sun sites do not pin the slope). Grows useful with
    more sites.
  - Offset uncertainty in trend SEs (`sensor_trend_sensitivity()`): an offset error moves the cluster's yearly
    levels by delta x the sensor's share of the year's kept obs, so the level trend by delta x h (equal-weight
    regression of the shares on time; Kilpisjarvi h_TM = -0.30 / decade); amplitude form / mean seasonal
    amplitude. Conditional on the harmonisation model: the v1 -> v2 change at Svalbard (0.057 / decade) was far
    larger than any SE, so at low-overlap sites the structural choice dominates.
  - v1 -> v2 trends (NDVI mean per decade, median pixel): Pizol 0.012 -> 0.014, Mt Elgon 0.006 -> 0.005,
    Kilpisjarvi 0.0126 -> 0.0121 (peak trends r 0.998 between runs), Svalbard 0.074 -> 0.017 (amplitude 27 % ->
    9 %, spring -6.1 -> -1.5 d).
- Peak-trend vs peak-level correlation at Kilpisjarvi (maintainer's question; r 0.64, also 0.63 after v2): peak
  trend = amplitude_rel trend x typical amplitude (r 0.96); the pattern is between clusters (sparse clusters 3, 4
  amplitude -8.5 / -2 % per decade, green ones +4..+7 %), within clusters r ~ -0.2. A level-slope error would
  need ~0.27 per NDVI unit (estimate -0.02 +- 0.02) to produce it, so not the correction. Pixel deviations are
  shrunk to the cluster trend, so within-cluster contrasts are muted.
- Spring/autumn coupling (maintainer's question): posterior correlation of a pixel's spring and autumn trend
  deviations -0.17 (p10-p90 -0.29..-0.12); cluster trends per phase use only that phase's determined years (in
  1984-99 54 / 59 springs and 58 / 59 autumns undetermined at Kilpisjarvi). Yearly cluster spring and autumn
  shifts correlate 0.45 (1984-99), 0.18, 0.38 (2013-26, all determined): late springs come with late autumns in
  the data, so the two trends are not independent replicates.
- Weakly seasonal pixels: Mt Elgon 75 % have stage-1 NDVI relative amplitude < 0.2 (Svalbard 30 %, Kilpisjarvi 3 %,
  Pizol 0.2 %); their half-way dates jump (Mt Elgon season-length trend p10 -319 d). fit_trends(min_rel_amp =
  0.2) now leaves out their timing trends (typical_ndvi_rel_amp layer); level / mean / peak trends stay.
- Robustness of the sensor offsets (2026-12-07/08, maintainer: how much could the offsets arise by chance; effect
  of the seasonal sun elevation). `sensor_robustness(cube)` reads the observation table once (`sensor_data()`;
  estimation in `sensor_estimate()`) and repeats the estimation under: placebo satellites (L9 vs L8 within OLI,
  overlap-identified, true ~0), placebo eras (within one sensor class the years before a split relabelled as a
  sensor: identified by trend continuity only, true 0), random scene halves and season-year halves (empirical
  SD = sd(half1 - half2) / 2), and thirds of the season (constant offsets per third vs the full model's shape).
  - Placebo L9 vs L8 (NDVI): Kilpisjarvi -0.001 +- 0.003, Svalbard -0.001 +- 0.004, Pizol -0.002 +- 0.005, Toolik
    +0.003 +- 0.006, Bylot +0.011 +- 0.005 (z 2.2): overlap identification is sound.
  - Step 2 as first built (independent scene x cluster noise and cluster-year anomalies) was over-confident:
    placebo-era z sd 1.7-2.7, split-half ratios 2-4.7 (Kilpisjarvi): 8 clusters counted as 8 replicates of one
    scene / one landscape-year. Now `offset_trend_fit()` has scene effects and landscape-year anomalies shared by
    the clusters (variances from pair covariances of the reference sensor's departures), a landscape RW2 and
    per-cluster linear trends (old version kept as `step2 = "independent"`). Placebo-era z sd: Kilpisjarvi
    1.1-1.3, Pizol 1.0-1.5, Toolik 0.9-1.2 (TM NIRv 1.7), Bylot 0.7-1.2; split ratios mostly 0.6-1.5. ETMd year
    halves 6-9 at Pizol and Toolik: its offset changes from year to year (the drift progresses; 4 years only).
  - Svalbard TM era fails: placebo offsets up to 0.075, z mean -3.8, max 14 (sparse TM years 1985-1998 + 2006, a
    step inside the era): continuity cannot identify the TM offset there. `sensor_inflate(cube, check)` widens
    offset_sd by the RMS placebo z of the sensor's own class (ETMd from ETM; cap 5; offsets unchanged); Svalbard
    NDVI mean trend 0.026 +- 0.0087 -> +- 0.019, amplitude 0.14 +- 0.06 -> +- 0.13: not significant.
  - Seasonal dependence (thirds of the season, constant offsets): Kilpisjarvi offsets larger late (ETM -0.052
    late vs -0.022 / -0.024 early / middle, TM -0.077 vs -0.048 / -0.043; sun 27-30 vs 38-43 deg); Pizol peaks in
    mid-summer (ETM -0.030, TM -0.045 vs -0.005..-0.018 early / late) where the sun is not lowest; Toolik larger
    early and late; Bylot none (constant rms z 0.51). Sun elevation and phenological stage change together, so
    the cause is open (LEDAPS vs LaSRC at low sun; bandpass differences on senescent or full canopies). RMS z of
    the thirds vs prediction (season / sun / constant shape): Kilpisjarvi 1.22 / 1.27 / 1.70, Pizol 2.26 / 2.21 /
    2.09 (no quadratic shape captures the mid-summer peak), Toolik 1.41 / 1.65 / 1.51, Bylot 1.10 / 1.02 / 0.51.
    `sensor_offsets(shape = "season")` (default): quadratic in the season position, centred (offset = season
    mean), estimated from shared years with priors (sd 0.03); "sun" = quadratic in air mass; "none".
  - Trend effect of the shape and step-2 changes (v2 = independent step 2, linear air mass; v3 = shared + season
    shape): Pizol all metrics r >= 0.97 between runs (NDVI mean 0.0144 -> 0.0143); Kilpisjarvi NDVI autumn
    -2.80 -> -2.16 d / decade (SE 2.0), spring -2.71 -> -2.55, level metrics unchanged; Svalbard NDVI mean 0.017 ->
    0.026, amplitude 9 -> 14 %, spring -1.5 -> -2.7 d (about 1 SE; TM offset -0.101 -> -0.077). No air-mass term
    at all (Svalbard, v2 model): trends within 0.3 d / 0.001.
- Bug (fixed 2026-12-08): NIRv and NDMI cluster trends were 0 at every site: `cluster_trends()` took the
  variable's own timing information, which is all zero for non-timing indices (`timing_info_var()` now uses the
  timing variable's), so NIRv / NDMI trends were only the shrunk pixel deviations. Kilpisjarvi NIRv mean 0.0005 ->
  0.0052 / decade, amplitude -0.2 -> +6.4 %, spring +1.0 -> -0.8 d; NDVI unaffected. Package workers load the
  installed ruska: reinstall after code changes, or workers and main session disagree (36 vs 37 layers).
- Landsat set 3 (2026-12-07, release `Landsat-set3`: Toolik_sub 1193 scenes, Bylot_sub 1408, Kosciuszko_sub 1784;
  150 x 150 px). Container memory: the bash cgroup is limited to 6.4 GB in all; Bylot cube building after Toolik
  in the same R session and Kosciuszko screening with 2 workers x 1.5 GB were OOM-killed: one site per R
  process, workers 1 for 1700+ scenes.
  - Toolik (sun 14-45): offsets vs OLI (NDVI, season mean) ETM -0.060 (125 shared scenes, 15 years), ETMd -0.052,
    TM -0.079: high-latitude offsets as large as Svalbard's but overlap-identified; Kilpisjarvi at the same
    latitude -0.028 / -0.053, so the offsets are site-specific, not a function of sun alone. Trends: NDVI mean
    +0.013 / decade (75 % z > 2), amplitude +4 %, spring -1.2 d, autumn +1.6 d; NIRv mean +0.0063 (86 %).
  - Bylot: ETM -0.037 (overlap -0.052), TM -0.067; NDVI mean +0.022 / decade (82 %), amplitude +7 %, spring -2.7 d;
    NIRv mean +0.0068 (77 %).
- Mt Elgon robustness: overlap-identified offsets calibrated (placebo L9 z -0.4, ETM / OLI eras z sd 1.1-1.2), but
  the TM-era placebo fails as at Svalbard (z mean 1.5, sd 4.6, max 11; NIRv max 31): in sparse early eras the year
  anomalies are larger than the model's (estimated from the reference era), so continuity-identified offsets
  and early-era trends carry more uncertainty than reported. `fit_trends(year_range = c(1999, 2026))` leaves the
  early era out (observations and cluster years) for sensitivity runs.
- Model-free check (2026-12-08, maintainer: still doubts about the correction): `sensor_pairs(cube, max_days)`
  takes scene pairs of two sensor classes within 1-3 days (adjacent paths at high latitude; tandem flights),
  pixels kept in both, the difference after the change of the stage-1 baseline between the dates, per pair the
  median, and compares it with the difference the fitted harmonisation predicts for the same pixels (pairs are
  the units). NDVI observed vs predicted (pairs, SE): Kilpisjarvi ETM-OLI -0.029 / -0.025 (22, 0.004), TM-ETM
  -0.025 / -0.026 (16), ETMd-OLI -0.035 / -0.027 (10, z -1.8); Toolik ETM-OLI -0.062 / -0.060 (22, 0.008),
  ETMd-OLI -0.049 / -0.047, TM-ETM -0.019 / -0.017 (26); Bylot ETM-OLI -0.040 / -0.046 (18), TM-ETM -0.033 /
  -0.029; NIRv alike. Svalbard TM-ETM 2 pairs +0.016 vs predicted -0.009 (the continuity-identified TM offset
  again); Pizol / Mt Elgon (one path) only ETMd-OLI pairs (5-7), within 1-2 SE. Single pairs scatter by
  0.015-0.04 NDVI, so a few pairs settle nothing.
- Step 1 in 20-day windows (`sensor_estimate(bin_days = 20)`): sensors compared within the same cluster,
  season-year and 20-day window, so that a season displaced from the pooled stage-1 baseline, sampled on
  different dates by the two sensors, is not read as a sensor difference or a seasonal shape; the shape terms
  are kept only where |z| > 3 (`shape_z`; z in coef$shape_z). Synthetic (test-trends site, ETM NIR x 0.96, no
  seasonal sensor dependence): spring trend error vs realised +1.80 d / decade with constant offsets, +2.40
  with the season shape over cluster-years, +2.11 with windows; autumn +1.05 / +1.40 / +0.79. Without any
  sensor differences and without correction the error is +1.90 / +0.82: a bias of the trend model on that
  site (early years thinned to 40 %), not of the harmonisation; the test threshold is 2.5 d.
- Landsat set 4 (2026-12-08, release `Landsat-set4-V1`: Cairngorms_sub, NiwotRidge_sub, Togiak_sub; Kosciuszko_sub of
  set 3 too, 1784 scenes, workers 1). Togiak: offsets vs OLI (NDVI) ETM -0.048, TM -0.058; pairs ETM-OLI -0.017 obs vs
  -0.016 predicted (36 pairs), TM-ETM -0.026 / -0.019 (14); trends about 0. Cairngorms: ETM -0.033, TM -0.028 (the
  overlap-only ETM estimate -0.063 disagrees; 9 pairs give -0.026 vs predicted -0.033, so the pairs side with the
  model); NDVI mean +0.018 / decade, spring -7.6 d / decade with a kept TM season shape2 -0.074 (suspect; check with
  shape = "none"). Kosciuszko (sensors step): ETM -0.020, TM -0.046. Over all sites with >= 5 pairs (16 site x
  sensor-pair sets) observed vs predicted pair differences: |z| <= 1.3 except Cairngorms ETMd-OLI (-1.9); placebo-era
  RMS z 0.5-1.7 except the TM era at Svalbard (6.8 NDVI / 5.7 NIRv) and Mt Elgon (4.5 / 12.8). So offsets identified
  by overlap are confirmed by pairs and placebos; continuity-only offsets in sparse early eras are not.
- Direct comparisons by level (2026-12-08): ETM+ / TM vs OLI within pixel x season-year x 20-day windows by
  expected-NDVI class: the level dependence is real and often not linear (Kilpisjarvi ETM -0.019 / -0.037 / -0.018
  at < 0.3 / 0.45-0.6 / > 0.75; Togiak steep; Toolik TM flat); ETM+ red 3-9 % higher and NIR 1-11 % lower than
  OLI at most sites; within a site the offset is the same in all clusters (Toolik -0.058..-0.065, chi2/df 0.5);
  elevation adds little once level is accounted for (Bylot, Cairngorms smaller offsets higher up, Pizol larger,
  others none). Hypothesis: LEDAPS vs LaSRC aerosol retrieval (scene-wide; treeless sites have the largest
  offsets); testable with SR_ATMOS_OPACITY / SR_QA_AEROSOL. Hence (sensors.R): a quadratic level term `curv`
  (prior sd 0.3), step 1 groups by pixel (`group = "pixel"`), and `offset_source = "auto"` (offsets from the
  step-1 shared windows where a sensor shares >= 5 years; step 2 otherwise). Shape-only RMS vs the direct
  comparisons 0.0094 (linear) -> 0.0084; Kilpisjarvi 0.0096 -> 0.0036, Toolik 0.0117 -> 0.0132.
- Sampling-replay simulation (2026-12-08, testdata/ls/replay/run_replay.R; `simulate_s2_site(dates, cloud)`,
  `simulate_landsat_site(sats = data.frame(date, satid))`): a 20 x 20 px synthetic landscape observed on the real
  calendar (dates, satellites, local cloud fractions) of Kilpisjarvi, Toolik, Togiak, Bylot, Svalbard, 1984-2026;
  scenarios trends (spring -3, autumn +2 d/decade, peak cover +5 %/decade) or none, with or without band gains
  (TM red x1.15 NIR x0.95, ETM+ x1.06 x0.94: true NDVI offsets -0.075 / -0.046 at 0.5); truth = realised
  per-pixel linear trends incl. year effects, NDVI truth from the clean simulated surface. ~4.5 min per run.
  - Old code (Toolik calendar): spring and autumn trends at 60 % / 40 % of the truth: the TM-era springs are
    undetermined (summer-only scenes) and data-poor years were shrunk towards no shift. Fix: `cluster_priors(
    prior_trend = NULL)` (TRUE for >= 15 season-years): the landscape shifts shrink towards a line refitted each
    pass with the shrinkage undone (`lam` from prior_solve), undetermined years take the line. Priors also
    converge faster (0.3-0.5 min instead of 3-4 min per run).
  - Final code, 34 runs (seeds 1-2 complete): errors (estimate - realised, mean +- SE over runs) with trends and
    sensor differences: spring +0.6 +- 0.5 d/decade, autumn +0.3 +- 0.3, season-mean NDVI -0.0016 +- 0.0019 (truth
    0.035), peak NDVI +0.0050 +- 0.0006 (truth 0.020: +25 %); no trend + sensor differences: peak +0.0027 +- 0.0004
    (false greening), mean 0.0003; trends without sensor differences: mean -0.0075 +- 0.0023, peak +0.0005. Landscape
    spring z RMS 2.15 (SEs about half too small), autumn 1.17. Svalbard calendar worst (spring +2.0, autumn +1.5).
  - Cause of the peak bias: the estimated offsets are attenuated: with gains under-corrected by +0.006 (ETM) /
    +0.013 (TM) at NDVI 0.5 (more at low NDVI), without gains over-corrected by -0.006 / -0.007; partly the prior
    (means -0.015 / -0.03, sd 0.03), partly the step-1 estimate itself (~10 % low in magnitude). Next: find the
    step-1 attenuation, weaker / pooled priors, and inflate landscape timing SEs (or estimate them from the
    year scatter properly).
- Replay round 2 (2026-12-08 evening): diagnosis on kept cubes (replay_keep/, diag_offsets.R, true_offsets.R):
  the true per-observation offsets (gained minus ungained scene, same simulation) conditional on the baseline
  level are ETM -0.0561 / -0.0449 / -0.0262 and TM -0.0906 / -0.0746 / -0.0453 at level 0.25 / 0.5 / 0.75
  (close to the band-gain formula). The step-1 overlap estimates were 96-97 % of these; the prior (sd 0.03)
  pulled 2-4 % more; ETMd from step 2 (4 shared years, below min_overlap_years 5) only 60-70 %. Screening
  selection was not the cause (flag rates equal across sensors; sensor-centred screening changed the
  estimates by < 0.0002). Changes: `screen_cube(sensor_centre = TRUE)` (kept: harmless, principled), offset
  priors sd 0.05, `min_overlap_years` 3, `cluster_trends()` undoes the shrinkage of the yearly shifts with
  `priors$lam` (spring landscape z vs the imposed trend RMS 1.64 -> 1.38).
  - v4 batch (60 runs, 5 calendars x 3 seeds, + null without gains x 2 seeds): peak NDVI trend error
    null/no gains +0.0012 +- 0.0006, null/gains +0.0025 +- 0.0004, trends/no gains +0.0012 +- 0.0006, trends/
    gains +0.0043 +- 0.0004 (v3 +0.0050; truth 0.020); season mean -0.0029 / -0.0007 / -0.0058 / -0.0016;
    spring +0.4..+0.8 d/decade (n.s.), autumn +0.0..+0.3 (Svalbard +1.4, Togiak -1.0). So the peak bias is
    ~+0.001 from the sparse sampling (a dense one-sensor calendar gave -0.001) plus +0.0013..+0.003 from the
    harmonisation: offsets are still under-corrected at low NDVI (ETM +0.007, TM +0.009..+0.013 at 0.25) and
    over-corrected at high NDVI (level shape too flat). Open: why the level shape is flattened in the full
    pipeline (priors on slope / curv? the trend confounding?); a real-data rerun (run_v5.R: Kilpisjarvi,
    Toolik, Bylot, old outputs in ruska/v5_before/) to see how much the real peak trends move.
  - Real-data rerun with the round-2 code (Kilpisjarvi Landsat subset; old outputs in ruska/v5_before/): offsets
    at NDVI 0.5 ETM -0.031 -> -0.046, ETMd -0.040 -> -0.048, TM -0.053 -> -0.086 (TM slope +0.015 -> -0.079, curv
    0.17); median pixel peak trend 0.0121 -> 0.0062 / decade (r 0.92), mean 0.0124 -> 0.0062, amplitude 4.3 ->
    2.8 %; the change grows with greenness (typical peak > 0.7: -0.010; < 0.4: +0.007). Pair check (<= 3 d):
    ETM-OLI observed -0.030 vs predicted -0.037 (z +1.8: now over-corrected; before -0.029 vs -0.025, z -1.0),
    TM-ETM -0.037 vs -0.041. So the 20-day-window estimate (-0.037 also in the direct by-level comparison)
    and the near-coincident pairs (-0.030) disagree by ~0.007 on real data, while on the simulation the window
    estimate was 3-4 % low. Real peak trends move by ~0.006 / decade (half the signal) between two defensible
    harmonisations: the harmonisation is the dominant uncertainty of level trends and must enter the trend SEs
    (or the analysis must run harmonisation variants). Open: why windows and pairs differ (within-window
    phenology? adjacent-path view geometry in the pairs?); Toolik / Bylot reruns (run_v5.R) were in progress.
- Peak trend vs greenness (2026-12-08, maintainer: low-NDVI areas brown, green ones green at Kilpisjarvi, suspicious):
  Kilpisjarvi only (pixel r peak trend vs typical peak 0.45 new / 0.69 old correction; between clusters 0.95, within
  -0.12: the map is the 8 cluster trends, pixel deviations shrunk); other sites (older code) negative or none: Toolik
  -0.35, Togiak -0.55, Mt Elgon -0.45, Pizol -0.23, Svalbard -0.22, Bylot 0.06, Cairngorms 0.09. Within-sensor
  peak-season trends per cluster without any harmonisation (testdata/ls/within_sensor.R; cluster-year medians of
  departures from the stage-1 baseline, middle third of the window): OLI 2013-26 all clusters greening, 0.009 (peak
  0.31) to 0.05 / decade (0.81), r 0.99 with typical peak; ETM 1999-2019 r -0.77; TM r 0.44; the low clusters do not
  brown within any era (TM -0.016 +- 0.014, ETM +0.005, OLI +0.009). So the greening of green clusters is in the data
  (mostly the OLI era); the long-term browning of the sparse clusters comes from the steps between eras, i.e. from
  the correction. Per-cluster free offsets from shared years (cluster_offsets.R, year fixed effects) are smaller than
  both applied corrections: new over-corrects by 0.012 (sparse) to 0.032 (ETM) / 0.037 (TM) (greenest), consistent
  with the pair check; the old one under/over-corrected within -0.008..+0.024. Peak trend = relative amplitude trend
  x typical amplitude, so the amplitude form makes absolute peak trends grow with amplitude (relative amplitude trend
  is hump-shaped: -7 % / decade at peak 0.31, +5 % at 0.6-0.7, +2 % at 0.81); the mean trend also has the additive
  level term, hence the weaker association.
- Trend priors redesigned (2026-12-08, maintainer agreed: clusters are greenness classes, no reason for similar
  trends): `fit_trends(cluster_trend = FALSE)` default: each cluster's linear trends (cluster_trends()) are removed
  from its yearly shifts (`detrend_priors()`) and level anomalies (`trend$lev_ct`, at the observations in
  pm_fit_timing()), so the priors carry the year anomalies only; pixel coefficients are total trends with a prior
  centred on the landscape mean (`trend$mean0`); coefficients start at that mean (started at 0, the first typical
  curve is blurred by the trend's shifts and the shifts come out too small: synthetic spring -8.6 vs -12.4 d/decade
  truth, with the start -11.3). Prior widths `prior_sd = "auto"`: EM on a pilot sample (`pilot_rows()`, about 2000 px,
  `em_steps` 3; `trend_em_update()`: tau^2 = mean((b - m)^2 + posterior var), width = tau / sqrt(median sigma^2)
  because the posterior is sigma^2 x inverse; bounds shifts 1-30 d, amplitude 0.02-1, level 0.001-0.02). For
  amplitude-form indices the level mean stays 0 and its width <= 0.01: a free level mean drifted against the
  amplitude (synthetic amplitude +0.015 / decade too high). SEs: pixel posterior + tau x the removed cluster trend's
  SE (year scatter; without it spring coverage was 0.49) + the prior mean's SE x the prior's share of the posterior
  + sensor offsets. Saved in trends.rds (prior_sd, prior_mean, em). `cluster_trend = TRUE` = the old set-up.
  Synthetic spatial test (testdata/ls/spatial_trend_test.R: 30 x 30, 1999-2022, ETM+ gains, pixel trends from smooth
  random fields unrelated to the types; 4 seeds): old vs new equal in accuracy (r with realised trends 0.89-0.97,
  RMSE equal within 5 %, coverage 0.94-1.00 both; amplitude bias +0.004 old / +0.007 new), between-cluster shares of
  the estimates close to the truth's in both: there the cluster trends are representative, so the old set-up did no
  harm. Kilpisjarvi (same correction): EM widths NDVI spring 1.2 d, autumn 2.0 d, amplitude 0.050, level 0.005 per
  decade (narrower than the old fixed 10 d / 0.25: the pixel data show little spread beyond noise, so pixel maps
  are smoother); peak trends r 0.98 with the old run, median 0.0065 -> 0.0083, correlation with typical peak 0.44 ->
  0.51, sparse cluster 3 still -0.008. So the greenness gradient at Kilpisjarvi is not a prior artefact: it is in the
  pixels' own (harmonised) data, i.e. from the correction's level shape (below). Pilot cost ~3.5 min of 18.6.
- `trend_diagnostics(cube)` (R/trenddiag.R): peak-season (middle third) kept departures from the stage-1 baseline,
  cluster-year-sensor medians (>= 20 obs): within-sensor era trends (no harmonisation), the harmonised full-record
  trend, residual offsets per cluster after the harmonisation (shared years, year fixed effects), their regression
  on cluster typical peak, the model's median pixel trends per cluster; flags (residual landscape offset |z| > 2;
  level dependence |z| > 3 and |r| > 0.7, z optimistic since clusters share scenes; harmonised trend of the opposite
  sign of every significant era trend). Writes diagnostics/trend_diagnostics.json (own `to_json()`, no jsonlite),
  .txt and CSVs. Kilpisjarvi: residual ETM / TM offsets +0.008 at landscape level (n.s.) but rising with cluster
  greenness, slope +0.040 / +0.048 per unit peak NDVI (r 0.97): flagged; eras: TM +0.009 (0.004), ETM +0.001 (0.008),
  OLI +0.034 (0.011), harmonised +0.010 (0.002) per decade.
- Clusters by shape (`cluster_pixels(features = "shape", terrain = TRUE)`): each curve scaled 0-1 between its minimum
  and maximum + relative NDVI amplitude (+ elevation, slope, northness from ALOSDEM via `terrain_features()`), every
  group weighted as one curve. Kilpisjarvi: R2 of typical peak NDVI on 8 clusters 0.96 (curve) -> 0.54. Priors not
  settled in 12 passes (last changes 0.8-3.3 d). Trends (detrended priors, same correction; testdata/ls/
  run_shape_clusters.R, cube copy cube_shape): pixel peak trends r 0.91 with the curve-cluster run, median 0.0083 ->
  0.0080, correlation with typical peak 0.51 -> 0.19, between-cluster share 0.35 -> 0.20, sparse pixels (peak < 0.4)
  -0.0067 -> +0.0005, greenest (> 0.7) 0.0107 -> 0.0065, browning z < -2 2.2 -> 1.1 %; landscape autumn trend -4.0 ->
  -2.7 d / decade (spring -2.3 both). So the cluster definition still matters with detrended priors: the detrended
  year anomalies (b x A'_c) keep the non-linear part of the era steps, which a greenness cluster shares with its
  pixels (correction error by level) and a mixed cluster averages out. Which is closer to the truth is open until the
  correction's level shape is fixed (trend_diagnostics() flags it in both runs: residual ETM / TM slopes +0.054 /
  +0.063 per unit peak with shape clusters). The OLI-era within-sensor trends do show more greening in greener
  clusters (r 0.99), which the shape-cluster run shows less. Defaults left at "curve" until decided.
- Pair-based correction (2026-12-09): why the window estimator over-corrected at Kilpisjarvi. Per season third (full-season
  observation table; cluster-year medians, year FE): ETM free -0.037 / -0.023 / -0.059 (early / mid / late) vs applied
  -0.043 / -0.032 / -0.047; TM -0.066 / -0.056 / -0.120 vs -0.088 / -0.069 / -0.095. Pairs (<= 3 d) by third: ETM-OLI
  -0.028 / -0.028 / -0.047 observed vs -0.041 / -0.032 / -0.054 predicted (TM-ETM early z 2.3): the window fit's
  quadratic season shape (shape2 -0.042 ETM, -0.078 TM, shape1 ~0) puts large offsets at both ends, the data only late.
  Window variants (est_variants.R): 10 / 20 / 40 d and pixel / cluster units give ETM -0.044..-0.049, year groups
  -0.036, no shape -0.038, so the shape term and window comparisons near melt-out / senescence drive it.
  `sensor_offsets(pairs = "auto")` (R/sensorpairfit.R): `sensor_pair_data()` (pixels kept in both scenes of pairs of
  two sensor classes <= `pair_days` 3 apart, difference after the baseline change, up to 3000 px per pair; min pixels
  min(300, 30 % of the site)) and `pair_offsets()`: d = f_A - f_B, f_s = a + b lv + c lv^2 + e1 u + e2 (u^2 - 1/3),
  joint over pairs (TM tied to OLI through ETM; untied sensors' functions from the window fit subtracted), each pair
  equal weight, biweight, pair-clustered sandwich SEs, shape only where |z| > 3, combined with the priors (full
  covariance); used for sensors tied to OLI by >= `min_pairs` 8 pairs per combination; window values kept as
  window_*; sensors.rds version 5, so$pairs. Kilpisjarvi (65 pairs: ETM-OLI 24, ETMd-OLI 23, TM-ETM 18): ETM -0.038
  at 0.5, curv 0.34 (U-shaped as the direct by-level comparisons), no season shape; TM -0.087, curv 0.52, shape kept.
  Residual year-FE check (check_pairfit.R): ETM overall 0.007 -> 0.003 and flat over level classes, but late third
  -0.023 (5 late pairs, shape not kept); TM still +0.011 and level-dependent; RMS over thirds and level classes 0.0105
  -> 0.0101. So the real-data offsets are known to ~0.005-0.01 whichever estimator. Replay (Kilpisjarvi calendar,
  band gains): pairs ETM -0.056 / -0.044 / -0.024 at level 0.25 / 0.5 / 0.75 vs truth -0.056 / -0.045 / -0.026
  (window -0.053 / -0.043 / -0.029); TM -0.089 / -0.070 / -0.040 vs -0.091 / -0.075 / -0.045.
- trend_diagnostics() on the other sites (older corrections, 2026-12-09): level dependence of the residual offsets
  flagged at Bylot (ETM -0.22, TM -0.27 per unit peak), Togiak (-0.11), Cairngorms (ETM -0.09, TM -0.25; harmonised
  trend 0.037 / decade above every era's 0.005-0.024, TM residual -0.059), Kilpisjarvi (+0.04 / +0.05); none at Toolik,
  Svalbard (one shared year), Pizol, Mt Elgon, Kosciuszko. So level-shape errors are common and of either sign.
- Step 3 queue (testdata/ls/step3.R, step3_queue.sh; resumable markers in <site>/ruska/step3/): per site pair-based
  sensor_offsets, priors, trends, diagnostics with curve clusters (cube; previous outputs in ruska/v6_before) and
  shape + terrain clusters (cube_shape: band files symlinked). Package reinstalls while it runs corrupt its lazy-load
  database: dev installs go to /home/claude/rlib_dev (R_LIBS) instead.
- Equal-year weighting of pixel trends (2026-12-09): with detrended priors the pixel's total trend came from all its
  observations, so the data-rich OLI era decided it. Kilpisjarvi (pair correction): pixel amplitude trends ~40 %
  steeper than the equal-year cluster trends (sparse cluster 3 -0.073 vs -0.051, greenest 0.053 vs 0.038; landscape
  autumn -3.8 vs -1.0 d / decade), and the peak-trend / greenness correlation rose to 0.72 (curve) / 0.56 (shape).
  `fit_trends(year_weight = TRUE)` (default): per pixel and season-year the observation weights x (mean kept obs per
  observed year / the year's count), bounded 1/4..4 (`year_weight_cap`). Synthetic spatial test, 4 seeds (obs vs
  year weights): amplitude |error| 0.0071 -> 0.0043, RMSE 0.0162 -> 0.0144, spring |error| 1.48 -> 1.19 d, slope
  0.89 -> 1.01, autumn equal, coverage 0.96-0.99. Kilpisjarvi obs-weighted runs kept in ruska/v7_obsweight/.
  `sensor_pair_data(max_pairs = 60)` per sensor combination, spread over time: Toolik's offsets step had run > 45 min.
- Year weighting did not remove the Kilpisjarvi gradient (pair correction, curve clusters; obs- vs year-weighted:
  peak/greenness cor 0.72 -> 0.67, sparse 20 % -0.009 -> -0.012, greenest +0.018 -> +0.016, browning z < -2 8 -> 12 %;
  sparse cluster 3 amplitude -0.073 -> -0.099): the year weights give the sparse TM years more say. The 1999-2026 trend
  (`fit_trends(year_range = c(1999, 2026))`, testdata/ls/run_y99.R, cube_y99) has no gradient at all: cor -0.005,
  sparse +0.010, greenest +0.010, median +0.0098 / decade, browning 1 %. So the greenness-dependent part of the
  full-period trend comes from the TM era: either real 1984-1998 dynamics (TM within-sensor cluster-3 trend -0.013 +-
  0.014) or the TM correction at low NDVI (year-FE residuals +0.012..+0.023 at levels < 0.5; 18 TM-ETM pairs, curv
  0.52), which the data cannot separate. For the 600 regions: report 1999-2026 trends as the main product and the
  full period with its TM sensitivity (difference) as a flag.
- Step-3 results so far (2026-12-09 morning; pair correction, year weights; testdata/ls/step3_summary.csv): Toolik
  peak trend median 0.0134 (before) / 0.0159 (pairs) / 0.0134 (1999-2026), greenness correlation -0.35 / +0.33 / +0.18;
  pair TM fit (26 pairs) now flagged for level dependence (-0.26 per unit peak, z -4.1) where the window fit was not.
  Bylot 0.0224 / 0.0191 / -0.0047: the full-period greening rests on the TM era (TM within-sensor +0.034 / decade);
  1999-2026 is nearly confounded with the ETM -> OLI switch (ETM ends 2014) and the pair ETM offset (-0.055 at 0.5,
  season shape kept) leaves a residual -0.030 +- 0.020, i.e. probably over-corrected, which pulls the 1999-2026 trend
  down. So 1999-2026 is not automatically safer: where one sensor covers the start and another the end, the
  offset is confounded with the trend. Corrections from different estimators differ by 0.01-0.03 NDVI at some
  sites; level trends of ~0.01 / decade at a single site are within that. sensor_pair_data() read the whole cube's
  screening per pair when codes.tif was missing (Toolik > 30 min): it now caches first.
- Step 3 complete (2026-12-09, 9 sites; testdata/ls/step3_summary.csv; pair correction, year weights, detrended priors;
  median pixel NDVI peak trend per decade before (window correction, v6) / pairs + curve clusters / pairs + shape
  clusters / pairs 1999-2026): Kilpisjarvi 0.0081 / 0.0065 / 0.0066 / 0.0098; Toolik 0.0134 / 0.0159 / 0.0161 / 0.0132;
  Bylot 0.0224 / 0.0191 / 0.0191 / -0.0047; Togiak -0.0001 / -0.0013 / -0.0027 / 0.0014; Svalbard 0.0272 / 0.0047 /
  0.0074 / -0.0033; Cairngorms 0.0237 / 0.0195 / 0.0191 / 0.0259; Pizol 0.0110 / 0.0079 / 0.0072 / 0.0060; Mt Elgon
  - / 0.0060 / 0.0065 / 0.0065; Kosciuszko - / 0.0053 / 0.0058 / 0.0165. Curve vs shape clusters change site medians
  by <= 0.003 (the peak-trend / greenness correlation more: Kilpisjarvi 0.67 / 0.57, Svalbard -0.60 / -0.26); the
  correction and the period change them by up to 0.02. Spring trends (landscape median, d / decade): Svalbard -11.9,
  Cairngorms -10.6, Kosciuszko -8.7, Mt Elgon -5.8, Kilpisjarvi -3.2, others within +-1.5.
- fe_wls() (step 1 of sensor_offsets) has a tiny ridge: Svalbard (one shared ETM-OLI year) stopped with a singular
  system; unidentified terms now fall back to the priors. Svalbard's offsets then came out ETM -0.124, TM -0.131 at
  NDVI 0.5 (continuity-identified, "trend" source; earlier -0.084 / -0.077).
- Determined years (cluster_priors): information relative to the upper quartile of the years with information, not
  the median (sparse records: the median was ~0, and years with 2-5 % of a recent year's information counted as
  determined). Kilpisjarvi Landsat unchanged (32 of 43 springs determined; pixel spring -3.17 -> -3.09 d / decade, peak
  within 0.001). Svalbard springs determined 21 -> 12 of 39 (2013-2026 only); spring trend -11.9 -> -10.0 d / decade,
  without the prior trend line (prior_trend = FALSE) -9.5 (SE 3.7): the Svalbard spring trend comes from the OLI
  years' own shifts (2013 +6 .. 2026 -9 d), not from the priors, so it is a 2013-2026 trend reported per decade.
  Timing trends at sites whose early springs are undetermined describe the recent era only (report the span).
- Pair scripts for the maintainer's 600 areas (Allas): inst/scripts/pair_extract.R (pairs of sensor classes <= 3 d
  apart, clear in both by exact QA_PIXEL clear codes 5440 / 21824 and QA_RADSAT 0 or NA, up to 1000 px per pair, 40
  pairs per combination spread over years, trying candidates until enough pairs give clear pixels; band DN, terrain,
  sun angles) and inst/scripts/pair_analyse.R (per area: quadratic level model on pair x level-bin medians with
  pair-clustered SEs and a date-difference term; band-gain alternative and constant offset by leave-one-pair-out;
  split-half SE check; between areas: DerSimonian-Laird meta-regression on air mass, |latitude|, elevation, NDVI
  level, slope; PDF of maps and level shapes). Mock-tested on the Kilpisjarvi subset (10 pairs per combination: ETM-OLI
  -0.023, L8-L9 -0.005 NDVI). The Allas files are temporary (re-extraction with snowman planned).
- Pilot pair set (2026-12-10, release `paired-Landsat`, pairs_pilot.zip: 42 areas from the maintainer's Allas
  extracts, pair_extract.R; analysed with pair_analyse.R in testdata/pairs_pilot_dl): QA_PIXEL "clear" pixels are
  often hazy in one scene. Without screening ETM+ - OLI NDVI came out -0.10 (median over areas; Kilpisjarvi -0.124 vs
  -0.029 from snowman-cube pairs): in half the ETM-OLI pairs the ETM+ blue was 1.5-37 x OLI's with NIR / SWIR equal.
  Screening on the blue difference did not settle (offset at 0.5 on the same 22 areas -0.111 none, -0.059 |db| <
  0.05, -0.053 < 0.03, -0.041 < 0.015, -0.031 < 0.008): haze is a continuum. Regressing the NDVI difference on the
  blue difference gave the same slope in every combination incl. the L8-L9 placebo (-2.1..-2.3 NDVI per unit blue),
  so pair_analyse.R now has a haze covariate h * db (db = blue difference, reflectance; cells pair x level bin x db
  bin) and drops only |db| > 0.05 (keeps 72-90 % of pixels). Results (NDVI, areas with >= 5 pairs; mean over areas,
  tau = between-area SD beyond the SEs): ETM - OLI a0 -0.031 (SE 0.002, tau 0.007 = median SE: no detectable
  between-area variation; level shape -0.020 / -0.030 / -0.009 at NDVI 0.2 / 0.5 / 0.8, a2 +0.14), late ETM (ETMd) -
  OLI -0.029 (tau 0.022, elevation z 4.9), ETM - TM +0.019 (tau 0.003: universal), L8 - L9 +0.002 (placebo ok); NIRv
  ETM - OLI about -0.014, ETM - TM +0.006. So the ETM+ / TM offsets look close to universal once haze is accounted for,
  and earlier site-specific differences (e.g. Toolik -0.06) may partly be residual haze. Band-gain model predicted
  held-out pairs worse than the quadratic (ETM-OLI RMSE 0.040 vs 0.027). Svalbard areas (adventdalen, pyramiden) have
  only OLI pairs: there the pooled prior is the only information. ruska's own pair fit (sensor_pair_data /
  pair_offsets) has no haze term yet.
- Global pair set, 808 areas (2026-12-13; 587 Allas areas of the maintainer + 221 Planetary Computer points from
  inst/scripts/pairs/pair_sample.R with atmospheric QA; release `pair_cells`, testdata/pairs808): (1) the "haze-free"
  reference was wrong: ETM+ is bluer than OLI also in clean air (pairs with ETM+ atmos_opacity <= 0.05 and OLI
  aerosol level 1: blue +0.006; ETM+ - TM -0.004; L8 - L9 0), so zero blue difference means the OLI scene is the
  hazier one. pair_analyse.R now centres the haze covariate on these values (db0_default). NDVI offsets at 0.5
  (mean over areas): ETM - OLI -0.032 -> -0.045, ETM - TM +0.018 -> +0.025 (TM - OLI about -0.070), L8 - L9 +0.001;
  NIRv unchanged (-0.016, +0.004). The recentred values match the time-series overlap estimates (Toolik -0.061 vs
  -0.060, Bylot -0.056 vs -0.052; Kilpisjarvi -0.044 vs -0.037..-0.046). (2) Between-area spread is real and only
  partly explained: ETM - OLI tau 0.016 after covariates (R2 0.11-0.26); landscape greenness strongest (sparse more
  negative), latitude weak (-0.003 per 10 deg; the earlier "-0.013 near the equator" came from 12 green Allas
  areas; the new low-latitude points give -0.031..-0.036 at db = 0); elevation none once the dem10 cm units were
  fixed (313 Allas areas had dem10 in cm: elevations x100, slopes ~88 deg). (3) Allas vs Planetary Computer: offsets
  0.004 (z 2.6) more negative from the PC points after covariates; in cells without haze difference 0.0035; the
  haze response is steeper in the Allas data (-0.114 vs -0.092 NDVI at blue excess 0.03-0.05), so part of the gap
  is the linear haze term. (4) Offsets shrink with aerosol: clean-cell ETM - OLI -0.035 at low ETM+ opacity, -0.017
  at > 0.4; by OLI aerosol level -0.035 / -0.031 / -0.020. (5) Late ETM+ still drifts by year (see the pilot).
- Global prior and haze term in the local pair fit (2026-12-13): `inst/scripts/pairs/fit_global_prior.R` fits per area x
  sensor combination x index d = a0 + a1 lv + a2 lv^2 + c dt + h (db - db0) on the 808-area pair cells (|db - db0| <=
  0.05, pairs equal weight, biweight, pair-clustered SEs), TM - OLI per area as (ETM - OLI) - (ETM - TM), and between
  areas a DerSimonian-Laird meta-regression of a0 on greenness (lv_med - 0.5) and (|lat| - 60) / 10 (tau = between-area
  SD), random-effects means of a1, a2, h; table inst/extdata/sensor_prior_global.csv (version pairs808-2026-12-13).
  NDVI at 0.5: ETM -0.047 (tau 0.016, +0.035 per unit greenness), ETMd -0.037 (0.020), TM -0.074 (0.019); NIRv -0.017 /
  -0.018 / -0.022 (tau 0.008); NDMI -0.031 / -0.011 / -0.038; haze slope NDVI -1.8..-2.0 per unit blue. Late ETM+ by
  year (NDVI, inverse-variance means over areas): 2020 -0.041, 2021 -0.035, 2022 -0.027, 2023 -0.011 (one ETMd class in
  ruska: the spread is in tau). `sensor_priors(cube)` (default of sensor_offsets() and sensor_robustness()): prior mean
  = the meta-regression at the site's greenness (`site_covariates()`: median over land pixels of the stage-1 NDVI
  baseline averaged over the in-window scene dates) and latitude, sd = sqrt(prediction var + tau^2 + 0.004^2 source);
  `source = "literature"` = the old wide priors (sd 0.05). `sensor_pair_data()` keeps the blue difference db;
  `pair_offsets()` adds h (db - (blue0_A - blue0_B)) (blue0 over OLI: ETM / ETMd 0.006, TM 0.010) with the global haze
  prior and leaves out |db - db0| > 0.05; offsets are those of clean air. New coef columns pair_offset(_se), prior_z
  (pairs-only estimate vs the prior in combined SDs; message at |z| > 2.5), haze; sensors.rds version 6 with `priors`.
  Synthetic tests use the literature prior (simulated sensors have no real-world differences).
- Does local evidence help? Split-half check on the 808 areas (testdata/pairs808/split_half_prior.csv; NDVI, pairs of
  an area split at random x 5, offset from one half vs the other half): areas with a precise local estimate (SE <= 0.004)
  median |error| ETM global 0.0076 / local 0.0059 / shrunk 0.0057, late ETM+ 0.0132 / 0.0071 / 0.0071 (misses > 0.03:
  ETM 6.3 / 3.1 / 3.1 %); SE 0.008-0.015: 0.0155 / 0.0164 / 0.0151; SE > 0.015 (9-19 % of splits) all poor, and there
  the reported SEs are too small (z SD 3.2-3.7 vs ~1 for precise areas): few or heterogeneous pairs make heavy tails.
  So area deviations are reproducible in independent pairs, and partial pooling is never worse than either extreme; the
  overshoot risk sits in imprecise local estimates whose SEs are too small (next: small-sample SE correction and a
  heavy-tailed prior for those).
- Penalty for few pairs and continuity as a diagnostic (2026-12-13, maintainer agreed): the split halves of the 808 areas
  disagreed 2-3x more than their pair-clustered SEs allowed, even for precise areas (raw z SD 2-3.9): every pair carries
  its own condition-dependent offset. Solving for that scatter (robust z SD of the halves = 1): pair_sd 0.029 (ETM+) /
  0.038 (late ETM+) NDVI, i.e. ~1.9 x tau; then coverage of +-1.96 SE 0.84-0.95, and the shrunk offset is as good or
  better (areas with <= 8 pairs per half: median |error| ETM 0.0218 -> 0.0197). `pair_offsets(pair_sd_factor = 1.9)`
  adds (1.9 tau)^2 / n_pairs to the offset variance before the prior is combined (8 pairs: +0.010 SD). Robust SD of
  per-pair mean residuals within areas: median 0.011 (ETM-OLI, ETM-TM), 0.015 (ETMd). `sensor_estimate(continuity =
  "diagnostic")` (default): an offset that only trend continuity (step 2) could identify stays at the prior (source
  "prior"); the step-2 estimate with the prior taken out is kept as continuity_offset / continuity_sd / continuity_z for
  every sensor; sensor_robustness() uses "update" (placebo eras need it).
- Geometry, season, sun and drift in the 808-area pairs (NDVI, per-area terms added to the pair model, random-effects
  means; testdata/pairs808/geometry_terms.csv): view side (sign of the path difference: which scene sees from the
  neighbouring path) ETM-OLI -0.0021, ETMd-OLI -0.0062, ETM-TM -0.0036 and the L8-L9 placebo -0.0023 (tau 0.003): a
  directional reflectance (BRDF) effect of a few thousandths, not a sensor difference (Ju & Masek 2016: 0.002-0.004);
  its change with area mean slope -0.0002 per 10 deg (pixel-level terrain x view direction not tested: cells are
  aggregated). Season (per month, sun held) <= 0.001; sun (per 10 deg higher, pair mean) ETM-OLI +0.0036 (tau 0.003),
  ETM-TM -0.0028, ETMd +0.0017, placebo -0.0002: the offset depends on sun, not season, so the seasonal shapes of the
  time-series windows were sun + within-window phenology. Drift per decade within areas: ETMd-OLI +0.043 (2020 -0.041
  .. 2023 -0.011), ETM-TM +0.007 (L5 drift small).
- Correction by part of the summer (2026-12-13; pair cells, areas >= 40 N, per-area period dummies, no sun term; the
  linear "season" term above could not see this): ETM+ - OLI -0.043 (May-June) / -0.038 (1 Jul-15 Aug) / -0.046 (later),
  late - mid -0.0076 +- 0.0005 (tau 0.008); late ETM+ -0.037 / -0.033 / -0.040; TM - OLI -0.077 / -0.066 / -0.076;
  L8 - L9 flat +0.001. Spring has mid-summer's sun (46 vs 44 deg), so the U-shape is canopy state x band differences
  plus low sun late. Global prior table version pairs808-2026-12-13b: per-area season terms in ruska's season
  position (from the area's 2-98 % pair dates), NDVI shape2 ETM -0.011 (sd 0.011), ETMd -0.007, TM -0.016; late ETM+
  drift +0.004 NDVI / yr (sd 0.004) within areas. sensor_priors() carries shape and drift; the season shape is kept
  whenever its prior is informative (shape2_sd < 0.025), in the pair fit and the windows; sensor_correction() adds
  drift x (scene time - 2021.5) (so$scene_time; window-estimated offsets recentred to 2021.5 by `window_drift()`);
  pair_offsets() estimates the drift where pairs span >= 2 years.
- `fit_trends(pixels = , priors_file = , suffix = )` and `trend_sensitivity(cube, "global")`: priors (`prior_pixels`
  2e4) and trends (`pixels` 3000, pilot half of that, 2 EM steps) with the global prior's offset functions
  (sensors_global.rds via cube$sensor_file, honoured by sensor_table()), compared with the main run at the same pixels
  (trend_sensitivity_global.csv: medians, difference p10/p90, r, |diff| / SE).
- Aspect pattern in the trends (2026-12-13; existing step-3 runs, within clusters): NDVI peak trend per unit
  north-facing slope component Pizol +0.014 / decade, Cairngorms +0.015, Bylot +0.033, Svalbard +0.015, Kilpisjarvi
  +0.007, Mt Elgon -0.015 (equatorial), Kosciuszko -0.007 (southern hemisphere: south slopes are the shaded ones);
  i.e. shaded slopes greening more. Diagnosis on kept observations (sensor_data, 75 rows; testdata/ls/slope_diag.rds;
  north / south = slope > 20 deg, aspect within 60 deg of N / S; contrast = median departure north - south within
  cluster x season-year x third of the season): Pizol mid-season TM -0.014, ETM -0.004, ETMd +0.006, OLI +0.003
  (an era step of ~0.017 between TM and OLI), within-era trends TM +0.007 +- 0.002, OLI +0.008 +- 0.008, ETM 0.000 /
  decade; Cairngorms TM -0.003, ETM -0.002, OLI +0.004, within OLI +0.019 +- 0.005 / decade (a single-sensor change);
  Togiak small (-0.004..+0.004). Self-shadow (cos i < 0.15) share of kept obs on steep north slopes: late season
  21-62 % (TM 36-56 %, OLI 24-62 %), mid 2-16 %; NDVI departure by cos i class within cluster-year-third differs by
  <= 0.005 (Cairngorms -0.0026 at cos i < 0.15 vs +0.0025 above 0.7; Pizol, Togiak none), so self-shadowed kept obs
  are not strongly biased in NDVI and a cos i mask would cost much late-season data for little. Transient blue of
  kept obs slightly higher for ETM+ / TM than OLI (bandpass) and its NDVI slope equal for all sensors. Open: cast
  shadow (horizon) and pixel-level terrain x view direction in the pairs.
- Terrain (2026-12-13, maintainer: north vs south slope greening may become a study question): (1)
  `inst/scripts/pairs/pair_terrain.R` (Roihu, raw pair files of both sources: per pixel elevation, slope, aspect;
  per scene sun and path): pair fixed effects, terms pole-facing (sin slope x cos aspect from the pole), east,
  steepness, cos(i) of the sun on the slope (mean of the scenes), its difference between the scenes, the view
  direction on the slope (adjacent paths: western track looks from the west, 6 deg nominal, heading from the
  inclination), shade; meta over areas (terrain_between()). Pilot (42 Allas areas, NDVI, 30-deg pole minus
  equator slope): L8-L9 placebo +0.001 (z 1), ETM+ - OLI -0.010 (z -4.5), ETM+ - TM +0.012 (z 8.3), so TM vs OLI
  ~-0.022, about the Pizol era step (0.017); per unit cos(i) ETM+ - OLI +0.014, ETM+ - TM -0.019; late ETM+ - OLI
  east-facing +0.027 (z 10) and scene cos(i) difference +0.061 (z 10): late ETM+ flew ~1 h earlier, so the scenes
  light slopes differently (illumination itself, also in the placebo-free combinations). (2) Model: global prior
  cillum (offset per unit cos i - 0.6; NDVI ETM +0.014, ETMd +0.031, TM +0.035, sd 0.011-0.016; version
  +terrain40) and dci (0.066 per unit cos-i difference) via fit_global_prior.R's 4th argument;
  illum_covariates() returns cos(i); sensor_correction() adds cillum x (ci - 0.6); pair_offsets() estimates
  cillum per sensor and dci (shared); window-estimated sensors take the prior's cillum. (3) aspect_diagnostics():
  contrasts by era, same-years test, within-era trends, acquisition illumination. (4) simulate_landsat_site(
  terrain = ): ridges (or a DEM), overpass local times with drifts (TM 9.75 -> 9.2 h 1995-2011, ETM+ 10.0 -> 9.0
  h 2017-2023, OLI 10.1), sun per scene at `lonlat`, per band direct x cos(i) / sin(sun) x lit + diffuse x sky
  view (diffuse shares at 45 deg B02 0.30 .. B12 0.04, growing at low sun), cast shadows by ray marching on the
  buffered DEM, sensor additive errors and quantisation; predictors/ALOSDEM.tif and SUN_AZIMUTH written.
  testdata/ls/terrain_sim/run_terrain_sim.R (24 x 24 px, 30-deg ridges every 12 px, same surface trends on all
  slopes, real calendars, production set-up incl. the global prior): artefact per unit pole (= 30-deg pole minus
  equator slope), per decade: Pizol (47 N) illumination only peak -0.0019 +- 0.0007, mean +0.0017, relative
  amplitude -0.017 +- 0.0015, autumn +0.22 d; with sensor errors (TM red +0.004, ETM+ +0.002, TM quantisation
  0.003) peak +0.0001, mean +0.0038, amplitude -0.016, autumn +0.31 d; Kilpisjarvi (69 N) illumination only
  peak 0.0000 +- 0.0003, mean -0.0026 +- 0.0010, amplitude 0.000, spring +0.46 +- 0.19 d, autumn -0.32 +- 0.10 d;
  with errors the same. So the sensor errors (as simulated) are absorbed; what remains comes from illumination x
  acquisition timing (linear dcosi term, no cast-shadow mask), is small for peak / mean NDVI (<= 0.004 / decade,
  vs the observed Pizol / Cairngorms +0.014 / +0.015) but not for the relative amplitude at Pizol and the timing
  at Kilpisjarvi. One seed each; the illumination model is the simulator's own.
- Full terrain run (2026-12-13, maintainer's Roihu run of pair_terrain.R, 781 areas; testdata/pairs808/terrain): NDVI
  per 30-deg pole minus equator slope ETM+ - OLI -0.0050 (tau 0.003), TM - OLI -0.013, placebo 0; per unit cos i
  ETM+ +0.011, TM +0.027; dci (both scenes' illumination, sensor-independent, placebo too) +0.02..+0.06; east term
  only where overpass times differ (TM, late ETM+). Binned partial residuals by cos i class (< 0.3 / 0.3-0.5 /
  0.5-0.7 / > 0.7): ETM+ - OLI -0.014 / +0.001 / +0.004 / +0.005, TM - OLI ~-0.019 / 0 / +0.006 / +0.009, placebo
  flat: the difference sits in deep shade / low sun, and pair scatter is ~40 % larger there. Changes:
  - Correction term = cillum (ci - 0.6) + cdark max(0, 0.3 - ci) (`sensor_correction()`); global prior from the bins
    (fit_global_prior.R reads pair_terrain_bins.csv next to the coef file; per area WLS on class mid-points, meta
    over areas): NDVI cillum ETM +0.005, ETMd +0.011, TM +0.012 (sd 0.006-0.012), cdark -0.061 / -0.067 / -0.102
    (sd 0.06-0.09); NIRv / NDMI their own (NDMI cdark positive). Version pairs808-2026-12-13b+terrain781. The deep-
    shade step varies by region (ETM - OLI per area: |lat| < 45 -0.027, 45-62 -0.054..-0.061, 62-68 -0.044, > 68
    -0.023; more with relief), hence wide sds. pair_terrain.R now also fits `dark` per area (M_shape).
  - Local pair fit (`pair_offsets()`): cillum and cdark per sensor with each scene's own cos i (ci +- dci / 2).
  - Step-1 terrain illumination term (`sensor_estimate()`, dcosi) combined with the global dci prior.
  - Deep-shade down-weighting in the models (`pm_block_data()`; screen_args shade_ci 0.2, shade_weight 0.5; 1 off):
    multi-sensor cubes with terrain.
  - Checks (2026-12-13): Pizol same-years test (ETMd - OLI north-south contrast): raw +0.011 (z 1.5), previous
    correction +0.012 (1.7), with cillum + cdark +0.022 (3.4; east-west -0.018, z -3.8), cillum only +0.018 (2.6),
    neither +0.012 (1.6). Terrain simulator (no sensor-specific terrain effect, real calendars): Pizol (no pairs,
    prior only) pole artefact peak -0.0019 -> -0.0006, rel. amplitude -0.017 -> -0.012, autumn +0.22 -> +0.45 d;
    Kilpisjarvi pairs estimated ETMd / TM cdark +0.03 / +0.04 where the truth is 0. So the sensor-specific terms
    absorb non-linear illumination physics x overpass-time differences (the bins were residuals without the dci
    term). `sensor_offsets(terrain_terms = FALSE)` (default): estimated (cillum_est, cdark_est), not applied. To
    revisit: pair_terrain.R M_shape (dark with dci, pair FE) on Roihu; the deep-shade down-weighting stays.
  - Within-pair deep-shade term (maintainer's rerun of pair_terrain.R with M_shape, 2026-12-13; pair fixed
    effects, dci held; testdata/pairs808/terrain2): NDVI dark (per unit of the scenes' mean max(0, 0.3 - cos i))
    ETM - OLI -0.099 (z -48, tau 0.043), ETMd - OLI8 / 9 -0.082 / -0.070, ETM - TM +0.020 (TM - OLI ~ -0.12),
    placebo OLI8 - OLI9 +0.0002 (z 0.3). By |lat| band ETM - OLI -0.07 (< 45) / -0.16 / -0.25 (55-62) / -0.11 /
    -0.05 (> 68). Not correlated with the east term or the sun across areas (|r| <= 0.07). Pilot (42 areas) with
    a shared deep-shade difference term ddark = max(0, 0.3 - ci_a) - max(0, 0.3 - ci_b) (M_shape2): NDVI ddark
    ~0 (ETMd 0.01 +- 0.03) and the sensor dark terms unchanged (ETMd -0.21 -> -0.25 / -0.23 -> -0.17), so they
    are not time-of-day physics. The global prior now takes cdark from these per-area estimates (NDVI ETM -0.100,
    ETMd -0.089, TM -0.114, sd 0.04-0.05; NDMI +0.05..+0.16; NIRv ~0). The conflict with the Pizol same-years
    test and the simulator stays open, so terrain_terms stays FALSE; `trend_sensitivity(cube, "terrain")`
    applies the estimated terms (cillum_est, cdark_est) and reports `pole_diff`, the trend difference per unit
    pole-facing slope component (within clusters).
  - Deep shade in kept observations (sensor_data, 40 rows, slopes > 20 deg; testdata/ls/hinge_share.R): share of
    kept obs with cos i < 0.3 on pole-facing slopes Pizol TM 0.41 / ETM 0.35 / OLI 0.25, Cairngorms 0.33 / 0.37 /
    0.26, Kilpisjarvi 0.38 / 0.51 / 0.55, Toolik 0.68 / 0.54 / 0.45; equator-facing ~0. Mean hinge on pole slopes
    0.03-0.10, so at cdark ~-0.10 to -0.12 the uncorrected pole-minus-equator sensor difference is ~0.003-0.012
    NDVI (TM largest at Toolik / Pizol): a TM -> OLI switch then reads as ~+0.001-0.004 / decade extra greening
    of pole slopes (same sign as the observed +0.007..+0.033), less for 1999-2026.
  - With the shared deep-shade term (maintainer's run of M_shape2, 781 areas, testdata/pairs808/terrain3; NDVI
    sensor dark terms, M_shape -> M_shape2): ETM - OLI -0.099 -> -0.102, ETMd - OLI8 -0.082 -> -0.083, ETMd - OLI9
    -0.070 -> -0.039, ETM - TM +0.020 -> +0.018, placebo 0; the shared ddark -0.02..-0.07 (z -13 in ETMd pairs, the
    placebo -0.034). NIRv ETMd changes sign (-0.003 / -0.007 -> +0.006 / +0.009), NDMI ETMd halves (0.136 / 0.165
    -> 0.065 / 0.083); ETM - OLI stable in all indices. So the ETM+ / TM deep-shade terms are sensor differences;
    for late ETM+ (earlier overpass) and NIRv / NDMI part was time-of-day physics. Per-area estimates with both
    terms are noisy (ETMd dark vs dark2 r 0.29): leaving each area out, its term deviates from the others' prior
    by robust z SD 1.0-1.8 but SD 3-6, and 62-72 % of areas have the mean's sign (NDVI).
  - Implemented (2026-12-13, prior version pairs808-2026-12-13c+terrain781): fit_global_prior.R takes cdark,
    dci and the shared `ddark` (NDVI -0.027, sd 0.054; NIRv -0.022; NDMI +0.040) from M_shape2 (cdark NDVI ETM
    -0.103, ETMd -0.080, TM -0.111); illum_covariates() gives ddark = max(0, 0.3 - cos i) - the same under the
    typical sun (sensor-independent, step 1 with the global prior, applied to all observations); pair_offsets()
    has the shared ddark term (prior from the table) and the few-pairs penalty also on cdark; terrain_terms = TRUE
    by default again.
  - Transfer test (inst/scripts/pairs/pair_terrain.R transfer_pairs() / transfer_summary(); pilot 42 areas,
    testdata/pilot_transfer): fitted on half the pairs, held-out within-pair contrast deep shade minus sunlit,
    NDVI, with / without the deep-shade terms: ETM - OLI (similar lighting, 21 areas) +0.002 +- 0.004 / -0.017 +-
    0.003; ETMd - OLI8 (lit differently, 19) +0.002 +- 0.004 / -0.013 +- 0.005; ETMd - OLI9 (11) +0.013 +- 0.005 /
    +0.005 +- 0.006 (over-corrects); placebo 0.002 / -0.002. Full run on Roihu pending.
  - Simulator (Kilpisjarvi calendar, truth 0) with the shared term: ETMd cdark +0.031 -> +0.012, TM still +0.039
    (the simulator's cast shadows and sun-dependent diffuse share are not a cos i hinge); pole trend artefacts
    unchanged across v1 / v2 / v3 (peak 0.000, mean -0.002 per decade, spring +0.47 d).
  - Full transfer test (maintainer's Roihu run, ~620 areas; area-equal means of the held-out deep-shade minus
    sunlit NDVI contrast, without / with the local deep-shade terms): ETM - OLI same lighting -0.014 / -0.004,
    ETMd - OLI8 lit differently -0.009 / +0.000, ETMd - OLI9 -0.002 / +0.001, ETM - TM +0.004 / +0.003, placebo ~0
    both (RMS 0.056 -> 0.092: extra terms add noise where pairs are few). But the per-area deep-shade terms depend on
    their precision (ETM - OLI NDVI by SE quartile: medians -0.002 / -0.017 / -0.14 / -0.24; inverse-variance mean
    -0.006, random-effects mean -0.10, median -0.02; larger with higher sun and where deep shade is rare). So the
    -0.10 global value is not safe: `sensor_offsets(terrain_terms = "linear")` default (cillum applied, cdark
    stored as cdark_est). inst/scripts/pairs/pair_bins.R (`bin_pairs()`, pair_bins.rds): pixel-level within-pair
    differences (NDVI after the base model, raw red / NIR / NIRv) relative to the pair's sunlit pixels, per pair
    then over pairs, in cos i (fine) x pair sun class, cos i x NIR brightness, cos i x lighting difference, with
    area covariates; to separate heterogeneity, leverage and darkness. Cast shadow not included (no horizon in the
    pair files).
- Joint global sensor model (2026-12-14, maintainer: "a single correction model with all aspects, weighted by
  evidence"; inst/scripts/pairs/fit_global_model.R, inst/scripts/WORKFLOW.md): the precision check showed that the
  per-area fits averaged by DerSimonian-Laird gave imprecise areas as much say as precise ones, and their estimates
  leaned one way (season shape2 ETM -0.004 precision-weighted vs -0.011 RE; haze -0.5..-0.8 vs -1.8; ETMd slope 0.008
  vs 0.039; cdark -0.006 vs -0.10). Now every term but the offset is estimated once from all pairs (within areas:
  area intercepts absorbed; pairs equal weight; biweight; SEs clustered by area); area intercepts (with the pooled
  terms) pooled by a meta-regression on greenness and |latitude| (tau in the prior width). TM = (ETM - OLI) -
  (ETM - TM). Prior sds floored (slope 0.02, curv 0.1, shapes 0.01, haze 0.3) so that many local pairs can still
  move them. NDVI at 0.5: ETM -0.049 (tau 0.010), ETMd -0.043 (0.012, Egger z -8: imprecise areas more negative;
  precision-weighted -0.031), TM -0.078 (0.010); curv +0.21 (U-shaped level dependence); haze -1.6; shape2 -0.014.
  Leave-area-out (10 folds, offsets from the pooled model only), pair RMSE vs the previous table: NDVI ETM 0.0324 ->
  0.0311, ETMd 0.0412 -> 0.0373; NIRv 0.0194 -> 0.0182; NDMI 0.0300 -> 0.0288 (global_model_cv.csv). Darkness
  terms in the cell model (k1 max(0, 0.2 - NIR), k2 max(0, 0.1 - NIR)) improved held-out dark cells also in the
  placebo (L8 - L9 dark bias -0.011 -> +0.004): in cells darkness is confounded with other things, so the darkness
  part comes from the within-pair bins instead.
- Shade-darkness surface (R/shade.R, inst/extdata/sensor_shade_surface.csv, version pairs781-bins-2026-12-14):
  pair_bins ci_x_nir table, NDVI difference relative to the pair's sunlit pixels, pooled with pairs equal weight,
  zero at cos i > 0.7 / NIR 0.2-0.3. ETM - OLI: NIR < 0.05 -0.19 (shade) / -0.02 (sunlit), 0.05-0.1 -0.06 / -0.007,
  0.1-0.15 -0.017 / -0.007, > 0.2 ~0; TM ~1.5 x; placebo flat except noisy NIR < 0.05 cells. Darkness dominates,
  shade adds (consistent with additive band differences acting on NDVI as 1 / brightness; ETM+ red higher). ETMd
  uses ETM's surface. sensor_offsets(shade = "surface") default: the surface is subtracted from the NDVI
  departures (step 1) and pair differences (nir_a / nir_b in sensor_pair_data) before estimation, stored as
  so$shade and added in sensor_correction() by each observation's own B08 and cos i (il$nir; pm_block_data
  always reads B08). terrain_terms default "none" with the surface (cos i would count twice). NDVI only.
- sensor_offsets(max_obs = 8e5): with 2.2 M observations at Kilpisjarvi the session peaked > 6 GB (OOM); at 8e5
  4.1 GB.
- pair_sample.R stop rule: "other" points cannot exist poleward of 60 degrees, so the band quotas never filled and
  sampling ran to max_candidates; now a band counts as filled after `band_tries` (250) candidates.
- Step 5 (2026-12-14 night, testdata/ls/step5/: step5.R, summary.csv; joint prior + shade surface + local pairs,
  detrended priors, year weights, curve clusters; previous outputs in <site>/ruska/v9_before). Memory: fit_trends with
  2 workers x memmax 1.5 OOM-killed at 5 of 9 sites in this 6.4 GB container (1 worker ran); Toolik sensor_offsets
  needed max_obs 4e5. Median pixel NDVI peak trend per decade before -> joint: Kilpisjarvi 0.0065 -> 0.0080, Toolik
  0.0159 -> 0.0168, Pizol 0.0077 -> 0.0088, Svalbard 0.0055 -> 0.0382 (!), Bylot 0.0191 -> 0.0151, Cairngorms 0.0195
  -> 0.0138, Togiak -0.0013 -> -0.0059, Mt Elgon 0.0060 -> 0.0061, Kosciuszko 0.0053 -> 0.0041. Peak-trend /
  greenness correlation Kilpisjarvi 0.64 -> 0.59, Toolik 0.33 -> 0.15. Autumn trend Kilpisjarvi -3.1 -> -1.6 d / decade.
  Peak trend per unit pole-facing slope component (within clusters) before -> joint: Kilpisjarvi +0.0064 -> -0.0027,
  Pizol +0.0134 -> +0.0034, Bylot +0.0267 -> +0.0151, Cairngorms +0.0159 -> -0.0026, Toolik -0.0001 -> -0.0024,
  Svalbard +0.016 both, Mt Elgon -0.016 both (equatorial), Kosciuszko +0.010 -> +0.009: the shade-darkness surface
  removes most of the earlier "pole slopes green more" pattern at the steep sites.
  Svalbard: no local pairs, offsets from the prior (data share 0); trend_diagnostics: ETM still -0.056 below OLI in
  its one shared year after harmonisation, harmonised landscape trend 0.025 vs within-era 0.008-0.014: the global
  prior under-corrects there (earlier continuity estimates -0.08..-0.12 at NDVI 0.5 vs ~-0.03 from the prior at
  Svalbard's low greenness with curv +0.35). High-Arctic sparse sites need the new polar pair sample before their
  trends can be trusted. Kilpisjarvi still flags ETM residual offsets rising with cluster greenness (+0.031 per unit
  peak, z 7.8). Mean shade-surface correction of mid-season kept obs: ETM -0.003..-0.005, TM -0.004..-0.010 NDVI.
- North-south recovery in the terrain simulator (testdata/ls/terrain_sim/run_ns_sim.R, results_ns/summary.csv; ridges
  30 deg, real calendars, production set-up, extra relative greening k x pole x 0.5 per decade, k 0 and 0.1, 2 seeds):
  recovered share of the true pole-vs-equator peak-trend difference Kilpisjarvi 1.01 / 1.01, Pizol 0.90 / 0.79
  (relative amplitude 0.97-0.99 / 0.74-0.85); artefact without a true difference peak -0.004 (Kilpisjarvi) / -0.001..
  -0.002 (Pizol) per unit pole (the simulator's sensors differ by band gains only, so the real-world shade surface is
  itself the artefact there). So a real aspect contrast is recovered to 80-100 %; the correction's own aspect
  footprint is ~10 % of a 0.04 / decade contrast.
- 1999-2026 sensitivity with the joint correction (fit_trends(year_range, pixels = 3000, suffix = "_y99"); median
  peak / mean NDVI trend per decade, full vs 1999-2026 at the same pixels): Kilpisjarvi 0.0083 / 0.0086 and 0.0107 /
  0.0109 (period-robust now), Toolik 0.0167 / 0.0149, 0.0160 / 0.0114; Svalbard 0.038 / 0.027, 0.040 / 0.035; Bylot
  0.0147 / -0.0096, 0.0213 / 0.0121 (as before: the ETM -> OLI switch in 2013-14 is confounded with the recent trend).
- Acquisition timing (2026-12-14, maintainer: "the last truly needed addition"): TM imaged 30-38 min before OLI's
  local time in 1984-1999 (Alaskan paths up to 56-58 min in 1995-99), 7-12 min after 2003; ETM+ 7-11 min before, 46-57
  min in 2020-24 (scene file times vs OLI on the same WRS path, 7 test sites; Zhang & Roy 2016 RSE: ~0.9 h drift of
  Landsat 5, > 10 deg sun zenith). Pair test (inst/scripts/pairs/timing_test.R, 808 areas): within each pair the sun
  elevation difference dsun = A - B (ETMd - OLI median -2.7 deg in 2020 .. -19.5 deg in 2023; other combinations
  within +-2 deg) with one sensor-independent term g1 dsun/10 + g2 dsun/10 (lv - 0.5) for all combinations replaced the
  late-ETM+ drift: leave-area-out pair RMSE ETMd NDVI 0.0391 -> 0.0384, NDMI 0.0395 -> 0.0377, NIRv 0.0204 -> 0.0203,
  other combinations and the placebo unchanged; with both terms the drift shrinks (NDVI 0.0039 -> 0.0031 / yr) and
  predictions get worse than timing alone. g1 / g2 per 10 deg: NDVI -0.0074 / -0.0095, NIRv -0.0006 / +0.0002, NDMI
  -0.0152 / -0.0324 (lower sun, higher NDVI / NDMI, as BRDF; Zhang & Roy). fit_global_model.R estimates g jointly
  over all combinations and removes it from d before the per-combination fits (offsets are then those at OLI's
  timing: ETMd NDVI -0.045, ETM -0.049, TM -0.078); table version pairs808-joint-timing-2026-12-14 with dsun /
  dsun_lev columns, drift 0. In ruska: `sun_typical()` is fitted on the OLI scenes of multi-sensor cubes, so the
  step-1 dsun is the scene's sun elevation minus OLI's typical one for the day; the dsun terms are held at the global
  values (the site's own step-1 estimate, kept as dsun_est / dsun_lev_est, is confounded with season and weather:
  Kilpisjarvi NDVI -0.028 vs -0.0074); the same term is removed from the local pair differences (sensor_pair_data
  dsun) before pair_offsets(); drift no longer estimated (prior sd 0). Kilpisjarvi pair check ETMd - OLI observed
  -0.0333 vs predicted -0.0358 (z 0.45; with the drift -0.0339 / 0.11), ETM - OLI z 2.1 as before.
- NIRv shade-darkness surface (pair_bins d_nirv, raw within-pair differences relative to sunlit pixels): ETM - OLI
  +0.014..+0.019 at NIR < 0.05, +0.011 at 0.05-0.1, +0.007, +0.003, 0, -0.003 above 0.3, nearly independent of cos i
  (a gain: ETM+ NIR a few % lower), ETM - TM -0.003..0, placebo within +-0.001. NDMI needs pair_bins.R rerun (d_ndmi,
  d_swir1 added). Surfaces per index (`so$shade$var`), subtracted from step-1 departures and pair differences.
- Timing form and band consistency (2026-12-14; inst/scripts/pairs/band_consistency.R, testdata/pairs808/bands):
  the timing term is linear in degrees of sun elevation, the same at all latitudes. In-sample a sun-elevation
  interaction is clear (NDVI g4 +0.0037 per 10 deg dsun per 10 deg higher mean sun, z 20: the effect ~2x at sun 20,
  ~0 at 60) and an air-mass form fits too, but neither predicts held-out areas better (ETMd NDVI pair RMSE linear
  0.0384, sun interaction 0.0386, air mass 0.0387; NDMI 0.0377 / 0.0377 / 0.0389; other combinations equal); the
  low-sun ETMd pairs (< 25 deg) stay under-predicted in all forms (bias -0.010..-0.014). Kept linear.
  Bands (log ratio A / B = relative gain; offsets at NDVI 0.5, clean air, OLI's timing; random-effects over areas):
  ETM - OLI red +6.1 % (tau 4.6 %, Egger z -11), NIR -5.9 % (2.9 %, -11), SWIR1 +0.2 % (2.1 %, -4.8), brightness
  (mean of red, NIR, SWIR1) -1.5 % (2.5 %, -9.7), NDVI -0.047 (0.011, +0.5); ETMd - OLI brightness -2.9 % (4.2 %,
  -11), ETM - TM brightness -1.6 % (1.3 %, -2.1); placebo L8 - L9 tau 0.7-1.0 % (the method's floor; NDVI 0.002).
  Per 10 deg sun elevation difference (ETMd pairs, the only ones with a wide range) brightness +4.9 %, red +6.5 %,
  NIR +3.1 %, SWIR1 +7.1 % (lower sun, darker), NDVI -0.008. So brightness carries ~2.5-4 % between-area
  uncertainty, strong precision dependence of the area estimates (Egger), and ~5 % per 10 deg sun sensitivity.
- Relative change (2026-12-14, maintainer: within-landscape patterns across indices, beside the trends; R/relchange.R,
  `relative_change()`, `relchange_diagnostics()`, `relchange_indices()`): per index y_ps = f_p(u_s) + m_s + delta_p(year) +
  e: f_p the pixel's typical curve over its position in the window (P-spline k 8, pooled, robust); m_s scene terms
  (intercept, slope term f_p' for the year's timing, and the sensors' level functions: piecewise linear in the typical
  level, knots at level quantiles, per sensor x third of the window, relative to the most frequent sensor, identified from
  shared years with level functions per season-year x third beside them, which are not removed); delta_p a random walk
  over season-years with Student-t steps (nu 4) and robust years, by a vectorised Kalman / RTS smoother with IRLS; tau
  and eta (year anomaly sd) by t-likelihood from lag 1-3 differences of well-observed years, tau floored at 0.5 x the
  annual noise (the ML is ~0, dominated by stable pixels). No harmonisation: works for BITM (visible brightness), SWM
  ((B02 + B03) / (B08 + B11)), RGR (log(B04 / B03), autumn colour without red-edge bands), all new in .ruska_indices
  (group "diagnostic"). Default window 0.2-0.85 of the season window (colour 0.5-1): at the edges sparse TM years with
  edge scenes all looked like episodes (relative position there depends on the year's timing at the pixel). Outputs
  relchange_<var>.tif: per year _rel (smoothed, centred on the pixel's mean), _se, _n, _anom (year minus path); per
  period (default 5 years) means and changes with z; break_z / _year / _step (largest smoothed step); episode_z /
  _year / _size (largest one-year departure, years with >= 3 effective obs); all centred on the landscape's median pixel
  per layer (the scene terms are robust but a greening patch of 9 % of a synthetic site shifted them by 0.008).
  Synthetic (24 x 24, 2001-2020, TM/ETM/OLI with band gains, greening patch +40 % peak / decade, 40 % of birch defoliated
  in 2012, drought 2009): patch change +0.08..+0.11 NDVI, all |z| > 2; other pixels |z| > 2 0-9 % (type-level drifts of
  +-0.01 are within the type-correlated year noise); defoliated pixels' episodes |z| > 3 in 96-100 %, mostly 2012; the
  drought year is an episode for many pixels (types differ: real relative change). Type shifts at sensor changes were
  checked without gains: the same, so not from the sensor terms. Steps (persistent breaks) are rarely flagged: gradual
  change goes to the period changes, one-year events to episodes. Per-scene level terms ("level") and per-sensor terms
  without the year terms both absorbed the patch's change into the other heath pixels (-0.008); hence "sensor".
  Kilpisjarvi Landsat (22 500 px, 7 indices, 4.9 min on one core): episodes 2004 (7-8 % of pixels, NDVI -0.13, 97 %
  negative, in the greenest clusters 7 / 1: 37 / 15 %, again 2005; matches the timing of the mid-2000s geometrid
  outbreaks in mountain birch, to be confirmed by the maintainer), NDMI 2013-2014 (4 %, birch clusters; first OLI
  years, check) and 2021-2022 (2-3 %); no step spikes at sensor changes; total change correlates with the typical level
  for NIRv / BITM (r 0.35 / 0.45) and with the pole-facing slope component for SWM (r -0.45: visible bands x terrain x
  overpass time, suspect). Kilpisjarvi Sentinel-2 (2015-2026, 9 indices, 5.1 min): NDVI / NDMI episodes 2021-2022
  (3-4 %), steps 2020-2021 NDMI 5 %; colour indices (PSRI, mARI, ARI) almost no significant relative change (their
  year-to-year variation is landscape-wide, which this method removes by design; mARI / ARI eta large).
- Global model refit on 994 areas (2026-12-14 evening; release `pair_cells_extra`: extra_run_1 / extra_run_2, 132 + 135
  areas of which 87 are the same areas in both runs (g2_<id> / g3_<id>, same coordinates, nearly identical pairs;
  run 2's kept), so 180 new areas: testdata/pairs994, merge.R; the 808 set's `db` is raw, the new runs' recentred
  (`db_raw` kept): merged on the raw values). fit_global_prior.R (terrain terms) then fit_global_model.R; versions
  via env RUSKA_PRIOR_VERSION / RUSKA_SHADE_VERSION. (1) The old 808-area table predicts the 180 new areas as well
  as a model fitted on them (leave-area-out within them): pair RMSE NDVI ETM - OLI 0.0269 vs 0.0268, ETMd 0.0290 vs
  0.0279, NIRv 0.0182 / 0.0177, NDMI 0.0301 / 0.0295 (pairs994/ext): the global model transfers to new areas.
  (2) Offsets at NDVI 0.5 and the timing term barely moved (ETM -0.049 -> -0.050, ETMd -0.045, TM -0.078; dsun NDVI
  -0.0074 -> -0.0077 per 10 deg). (3) High Arctic: per-area ETM+ - OLI NDVI -0.044 below 55, -0.045 55-68, -0.055 68-74,
  -0.089 above 74 degrees (34 areas; sparse ones -0.10), which the linear latitude term missed (held-out bias above 70
  degrees -0.009 NDVI, -0.005 NIRv, -0.006..-0.008 NDMI; with a hinge max(0, |lat| - 68) / 10: +-0.002..+0.005).
  Now `offset_hlat` (+ v_hlat, c_*_hlat) in the meta-regression and sensor_priors(): NDVI ETM -0.012, ETMd -0.049, TM
  -0.012 per 10 degrees beyond 68; joint CV slightly better everywhere (ETMd NDVI 0.0357 -> 0.0356). Svalbard (78 N)
  prior at NDVI 0.5: ETM -0.052 -> -0.063, ETMd -0.049 -> -0.094, TM -0.085 -> -0.095 (still above the continuity
  estimates -0.08..-0.12); Bylot ETMd -0.046 -> -0.068; Kilpisjarvi, Toolik, Pizol within 0.003. Table version
  pairs994-joint-timing-hlat-2026-12-14. (4) NDMI shade surface from the new bins (d_ndmi; 180 areas): ETM+ - OLI
  +0.04..+0.08 at NIR < 0.1 relative to bright pixels, little cos i dependence. (5) Timing form rechecked: linear
  kept (ETMd NDVI pair RMSE 0.0371 linear, 0.0373 sun interaction, 0.0374 air mass); low-sun pairs (< 25 deg) only
  1251 -> 1397, still under-predicted by ~0.012. band_consistency.R: RUSKA_TIMING_ONLY=1 and slimmed data (the
  merged cells ran out of memory in 6 GB).
- Night 2026-12-14/15 (maintainer: high-Arctic trends as robust as possible; testdata/ls/step6: step6.R, queue.sh,
  compare.R, summary.R, compare_<site>.csv, summary.csv; previous trend outputs in <site>/ruska/v11_before):
  - Timing form (inst/scripts/pairs/timing_form2.R, 994 areas): low-sun hinge on the timing term, capped sun
    interaction and sun difference x season position all no better on held-out areas. The low-sun misfit (pairs below
    25 deg sun, NDVI ETM+ - OLI -0.020) is also there where both scenes had the same sun: a sensor difference at low
    sun, not timing. NDVI term lowsun x max(0, 30 - sun) / 10 per combination (ETM+ - OLI -0.0095, late ETM+ -0.0065,
    ETM - TM +0.0015, placebo -0.0002): held-out bias below 25 deg -0.020 -> -0.013 (ETMd -0.012 -> -0.008), RMSE all
    0.0303 -> 0.0300; NDMI -0.003 without gain, so NDVI only. In the table (`lowsun`, ETM -0.0096, ETMd -0.0059, TM
    -0.0111), held fixed like the timing term: removed from step-1 departures and pair differences (sun_a / sun_b in
    sensor_pair_data()), added in sensor_correction() by the scene's sun (so$scene_sun).
  - High-Arctic hinge, leave-region-out of per-area fits (areas above 72 / 74 deg held out): NDVI ETM+ - OLI bias
    -0.023 linear -> -0.006 / +0.001 hinge; NIRv / NDMI the hinge overshot (+0.009..+0.017 vs -0.005..-0.007 linear);
    ETM - TM worse with it; late ETM+ has no pairs above 72 deg. So (fit_global_model.R meta_hinge()): free hinge for
    NDVI ETM+ only (-0.0109 per 10 deg beyond 68), shared by late ETM+ and TM; none for NIRv / NDMI. Joint CV NDVI ETM -
    OLI 0.03022 -> 0.03002. Fitted pair differences above 74 deg (32 areas): bias -0.0013 NDVI (sparse areas +0.002).
    Table version pairs994-joint-timing-hlat-lowsun-2026-12-14.
  - Reruns (1 worker, ~50-60 min per site) and trend vs relative change (compare.R: per pixel the trend's deviation
    from the landscape median vs the weighted slope of the yearly relative positions; within-cluster correlation;
    association with typical NDVI and with the pole-facing slope component). NDVI, full period / 1999-2026: pixel r
    Bylot 0.90 / 0.90, Toolik 0.74 / 0.81, Kilpisjarvi 0.54 / 0.75, Svalbard 0.60 / 0.70, Togiak 0.72 / 0.57, Cairngorms
    0.71 / 0.68; within clusters 0.55-0.94; sign agreement of large deviations 91-100 %. Correlation with typical NDVI
    (trend / relative): Kilpisjarvi +0.70 / 0.00 (1999-2026 trend +0.03): the greenness gradient of the full-period
    trend is from the TM era / its correction, not real; Svalbard +0.38 / -0.12, Toolik +0.20 / 0.00 likewise weaker;
    Togiak -0.71 / -0.48, Bylot -0.24 / -0.44, Cairngorms -0.19 / -0.48: negative in both, likely real. Pole-facing
    slope (within clusters, NDVI per decade per unit): Svalbard +0.015 / +0.017, Bylot +0.009 / +0.014 agree; relative
    change +0.001..+0.017 at all sites. Median peak trends (v11 -> now): Svalbard 0.038 -> 0.033 (mean 0.037; ETM
    offsets prior-only, ETM -0.061 + lowsun; residual ETM - OLI in its one shared year still -0.058; within-era trends
    0.008-0.014, n.s.), Bylot 0.015, Toolik 0.017 -> 0.018, Kilpisjarvi 0.0075 -> 0.0078, Togiak -0.006 -> -0.007,
    Cairngorms 0.014 -> 0.012. Svalbard level trends stay flagged (no local pairs, one shared year).
- High-Arctic robustness (2026-12-17 night; maintainer: high-Arctic trends are crucial; scripts and tables in
  /home/claude/checks/arctic):
  - Archive facts: in the 988-area pair set every ETM+ - OLI pair above 72 N is from 2013-2014 (median year span
    2013-2019 below 72 N): Landsat 7 stopped acquiring there after 2014, so the ETM+ - OLI tie of a high-Arctic
    site is the global prior plus at most 2013-14 pairs. Svalbard_sub: the archive (snowman's search, lss.csv)
    holds 103 ETM+ and 199 TM scenes in all (1-2 ETM+ a year 2003-2009); kept 49 / 95 (37 TM pass the geometry
    check); peak-season (middle third) years with >= 20 kept obs: TM 4, ETM+ 10. Bylot (73 N) by contrast has 329
    ETM+ / 492 TM kept: thin early records are a site property (receiving stations / acquisition plans), not
    of latitude alone. Raising snowman's catalogue cloud limit would add < 10 ETM+ scenes at Svalbard.
  - Global prior vs high-Arctic pair areas (ETM - OLI, NDVI, per-area fits at their own median level): residual
    -0.004..-0.007 above 72 N (observed more negative), within 0.003 below. At level 0.5 sparse areas (> 74 N, lv
    0.1-0.3) extrapolate to -0.08..-0.10 with steep negative level slopes, greener high-Arctic areas (lv 0.4-0.6:
    Taimyr, Bylot, Novaya Zemlya) -0.04..-0.08 around the prior: no clear evidence for a different level shape.
    ETM - TM above 72 N +0.018..+0.027 as elsewhere (tau 0.003). The ETM+ - OLI blue difference of the pairs is
    +0.006 below 68 N and at sun > 30 deg, +0.012..+0.015 above 68 N / below 30 deg (TM and placebo flat); in
    clean air (ETM+ opacity <= 0.05) +0.007 everywhere.
  - Sensitivity (landscape peak-season series, Svalbard): +0.01 NDVI in the ETM+ and TM offsets together changes
    the full-period level trend by -0.004 / decade (ETM+ alone -0.0015, TM -0.0023); trend 0.019 (harmonised),
    0.048 (no offsets), 0.020 (prior only); continuity (free offsets, year random effects) 0.030 +- 0.006 with a
    TM offset +0.05 from the one shared year 2006.
  - Data denial (denial.R; Bylot, Toolik, Kilpisjarvi thinned to Svalbard's sampling: ETM+ only to 2013, 10 ETM+
    / 4 TM years, scenes per year as Svalbard; 40 draws; reference = full data with local harmonisation; RMSE of
    the landscape level trend per decade): thinning alone 0.004-0.006; prior offsets 0.0059 / 0.0062 / 0.0071 (bias
    -0.0003 / +0.0040 / -0.0068; OLS SEs 0.005-0.008, |z| > 2 0-10 %); prior + continuity (GLS, offsets N(prior,
    prior sd), year random effects) 0.0099 / 0.0058 / 0.0039; free offsets 0.018 / 0.010 / 0.006. Continuity helps
    where the prior is off (Kilpisjarvi) and hurts where it is right (Bylot): on average no gain, so the default
    sensor_offsets(continuity = "diagnostic") stays. At a Svalbard-like site the level trend carries ~0.006 /
    decade error, half from the thin early years, half from the offsets.
  - Landscape trends (`fit_trends(landscape = TRUE)`, default): per metric the mean of the pixel trends with an SE
    whose shared parts are drawn once for the site (removed cluster trends, one draw for all clusters:
    conservative; landscape prior mean; each sensor offset) plus the pixels' own posterior draws;
    `se_sensor` = sensor offsets alone. trends.rds `landscape`, printed. Svalbard_sub (3000 px): NDVI mean 0.031
    +- 0.0067 (sensor 0.0035), peak 0.030 +- 0.0082 (0.0054), rel. amplitude 0.19 +- 0.06, spring -8.3 +- 3.3 d,
    autumn +13.2 +- 4.6 d; NIRv mean 0.018 +- 0.0021. The non-sensor part (0.0057 for the mean) matches the
    thinning error of the denial experiment.
  - MODIS bridge (inst/scripts/bridge: modis_extract.R on Roihu, modis_bridge.R here; not yet run on real MODIS):
    every Landsat scene against MCD43A4 NBAR of the same day, Landsat kept pixels averaged as reflectance over
    each 500 m cell; offsets = differences of the sensors' mean "Landsat - MODIS" (scenes as units), MODIS
    stability checked by the within-era drifts; also a MODIS-only landscape series 2000-2026 (every 8th day
    June-September) as an independent check of the harmonised level trend. Synthetic plumbing check (MODIS made
    from the cube): ETM+ -0.0227 vs -0.0238, TM -0.0387 vs -0.0401. MODIS C6/C6.1 lifetime calibration stability
    is within ~1 % (Terra and Aqua). At Svalbard_sub only ~5 ETM+ and 4 TM scenes pass strict cover (0.9); with
    real MODIS scene scatter of ~0.01-0.02 that is an SE of ~0.006, against the prior's 0.010.
  - Landscape SE calibration, sampling replays (testdata/ls/replay/run_replay_land.R, results_land/; 20 x 20 px,
    trends + band gains, truth = mean of the pixels' realised trends): Svalbard calendar, 6 seeds: season mean
    RMS z 0.62 (bias -0.002 per decade), but spring RMS z 3.5 and peak 2.9: in 2 of 6 runs (seeds 2, 5) the
    landscape spring trend had the wrong sign (+4.5 vs -4.25, +2.8 vs -2.2 d / decade, z 7.7 / 4.0) and the peak
    trend with it (z 5.8 / 3.6); autumn 1.3. Those runs had 2 and 4 determined springs before 2013 (others 2-3), so
    the full-period timing trend rests on a few early years that happened to be early springs; a leverage-robust
    (HC3 / jackknife) SE of the cluster trend did not widen it. Bylot calendar (24 early determined springs), 6
    seeds: RMS z mean 0.53, peak 0.24, spring 0.41, autumn 0.77. Real sites, determined landscape springs / autumns in the first half of the record: Svalbard_sub
    0 / 2, Togiak 4 / 7, Toolik 5 / 9, Mt Elgon 5 / 4, Kilpisjarvi 11 / 6, Pizol 12 / 17, Cairngorms 13 / 11, Bylot
    and Kosciuszko 19 / 15-19.
  - `fit_trends(min_early_years = 5)`: `timing_support()` counts them; the landscape table gets `early_years` and
    `reliable` (timing metrics: their phase; peak, amplitude, amplitude_rel, peak_doy, season_length: the fewer of
    the two; mean, median, integral, level: always reliable) and a warning names the first year from which >= 75 %
    of the springs are determined (Svalbard_sub 2011) as a year_range for timing. trends.rds `timing_support`.
    So at sparse high-Arctic sites: season-mean / integral level trends over the full record (SE incl. offsets),
    timing trends only over the determined span.
- MODIS bridge on real MCD43A4 (2026-12-18; maintainer's Roihu extraction, `<site>_modis_1.rds`; Toolik's file covers
  the site only in 2025-26, so no bridge there; inst/scripts/bridge/run_bridge.R, bridge_check.R; min_cover 0.8, window
  0.15-0.85): scenes in the bridge Svalbard ETM 17 / TM 5 (2006) / OLIe 52, Bylot ETM 76 / TM 22, Kilpisjarvi ETM 62 /
  TM 21 / ETMd 18 (OLI 84-116). Raw bridge offsets vs OLI (NDVI): Svalbard ETM -0.057 +- 0.010, TM -0.086 +- 0.007,
  OLIe +0.045; Bylot ETM -0.047, TM -0.089; Kilpisjarvi ETM -0.036, ETMd -0.034, TM -0.062. Against the cube's
  harmonisation (offset function + low-sun + timing term at the bridge's cells and scenes; scene medians, biweight,
  site x sensor effects), residual offset bridge - harmonisation, NDVI: Svalbard ETM +0.0004 +- 0.0072, TM -0.005 +-
  0.013 (both prior-only), OLIe +0.003; Bylot ETM +0.004, TM -0.009; Kilpisjarvi ETM +0.001, TM +0.006, ETMd -0.001 (all
  |z| <= 1.4). NIRv: Bylot ETM / TM +0.007 / +0.011 (z 4: pair NIRv offsets under-correct there), others |z| < 2;
  NDMI: Kilpisjarvi ETMd +0.023 (z 3.2), others |z| <= 2.2. Trend of Landsat - MODIS on the same cells and dates per
  decade (NDVI): raw Svalbard +0.043, Bylot +0.035, Kilpisjarvi +0.023 (the uncorrected sensor steps); harmonised +0.0028
  +- 0.0031, +0.0023 +- 0.0028, -0.0002 +- 0.0022; within sensors +0.004..+0.009 (n.s. per site; pooled +0.0065 +-
  0.0027, i.e. MODIS (Terra/Aqua, C6.1) or OLI drifting by <= 0.01 / decade, cause open). So over 2000-2026 the
  harmonised Landsat level trend agrees with MODIS within ~0.003 / decade at all three sites, including Svalbard whose
  ETM / TM offsets come from the global prior alone; pre-1999 (TM0) cannot be checked. MODIS-only landscape NDVI trend
  2000-2026 (middle third of the season window): Svalbard +0.020 +- 0.006, Bylot +0.008, Kilpisjarvi +0.010 / decade
  (other cells, sampling and period than the Landsat landscape trends).
- MODIS check in the package (2026-12-18, maintainer: ruska side now, extraction into snowman later together with MODIS
  snow cover): R/modis.R `modis_check(cube, modis)` (bridge table modis_bridge.rds with the full harmonisation of the
  same pixels as pm_block_data() applies it, averaged per cell: c_<var>; residual offsets by robust regression of the
  per-scene harmonised Landsat - MODIS on sensor, with and without a common drift; trends raw / harmonised / within /
  reference; MODIS-only series; modis_check.rds, print method), `apply_modis_offsets()` (optional, off by default:
  precision combination of the offset with the residual, TM0 moves with TM, max_z guard, sensors_premodis.rds kept,
  refuses twice), site_report() warnings (|z| > 2.5, harmonised drift > 2 SE and > 0.003 / decade, stale check). Test:
  test-modis.R (synthetic ETM+ NIR gain, MODIS from the cube). Real runs (full harmonisation incl. shade surface and
  geometry), NDVI residuals: Svalbard ETM +0.005 +- 0.006, TM +0.006 +- 0.009, OLIe +0.004 +- 0.004; Kilpisjarvi ETM
  +0.002, ETMd +0.002, TM +0.006; Bylot ETM +0.001, TM -0.007 (all |z| <= 1.3); harmonised trend Svalbard +0.0010 +- 0.0027,
  Bylot +0.0025 +- 0.0025, Kilpisjarvi -0.0005 +- 0.0020 / decade. Bylot NIRv now |z| <= 1.3 (the z 4 of the script
  version came from leaving out the NIRv shade surface). NIRv at Svalbard: OLIe +0.0085 (z 4.6), ETM -0.0075 (z -2.7), harmonised NIRv trend +0.0060 +-
  0.0014 / decade (the NIRv OLIe pair-mean offset is too small, or the NIRv shade surface misfits there; open). NDMI TM
  +0.044 (4 scenes, z 4.5). ~1 min per site.
- `clean_ruska(cube, what, dry_run = TRUE, force = FALSE)` (R/clean.R, 2026-12-18; as kinos' clean_kinos()): removes named
  parts only: "intermediate" (codes cache, modis_bridge.rds, priors_holdout.rds, tmp files), "models" (pixelfit.rds,
  fit_<var>.tif), "sensitivity" (suffix runs of fit_trends / relative_change, trend_sensitivity tables), "cube" (per-scene
  stacks + screen.tif / tblue.tif; only while snowman's imagery exists), "imagery" (snowman images with a classification;
  only while the cube's stacks exist, never together with "cube"), "predictors" (Landsat: only once terrain.tif exists).
  Results, baselines, priors, sensors, scene tables are never removed. Kilpisjarvi Landsat subset: cube 238 of 364 MB.
- Output layout (2026-12-21; maintainer: all results in "results", key summary in "summary", keep the permanently
  saved files manageable over hundreds of areas): per site `<base>/<site>/ruska/cube/` (working data: stacks,
  screening, baselines, priors, sensor corrections, smoothing, pixel fits `fit_<v>.tif` / `pixelfit.rds`),
  `ruska/results/` (products: metrics_, uncertainty_, support, drops, events, typical_features, colour, snow, sen_,
  trend_<v>.tif + trends.rds, relchange_<v>.tif + relchange.rds, cluster.tif, class.tif, water.tif; side runs with
  a suffix in `results/sensitivity/`) and `ruska/summary/` (CSV tables with a `site` column, site.json,
  warnings.txt, `diagnostics/`, `figures/` (report plots), `provenance/` (scene tables, screening, clusters, priors,
  sensor corrections as used, ~1 MB)). A cube folder `cube<tag>` gets `results<tag>` / `summary<tag>`; another name
  gets results/ and summary/ inside it. R/paths.R: `ruska_dirs()`, `ruska_file()` (finds a file in results,
  sensitivity, summary, then the cube folder: runs of earlier versions stay readable), internal `out_path()` (creates
  the folder, removes an old copy of the same name from the cube folder), `write_summary_csv()`. R/summary.R:
  `write_site_summary()` (by `site_report(summary = TRUE)`: site.csv / site.json, years, clusters, classes, shifts,
  sensor_offsets (with prior version), sensor_sharpness, landscape_trends + timing_support from trends.rds, convergence,
  haze, MODIS offsets), README.txt in results/ and summary/, `organise_outputs()` (moves an old run's outputs, splits
  old relchange files), `collect_summaries(paths, tables)` (binds the CSVs of many sites). fit_trends() also writes
  summary/landscape_trends.csv and timing_support.csv; relchange_diagnostics() its tables to summary/diagnostics.
  relative_change() writes the per-year layers (`<year>_rel/_se/_n/_anom`) to `relchange_<v>_years.tif`: 88 % of the
  file (Kilpisjarvi Landsat subset 12.9 of 14.7 MB per index), the period / change / break / episode layers stay in
  relchange_<v>.tif. Result rasters DEFLATE + PREDICTOR=3 (~10 % smaller; ZSTD and band interleave no better).
  screen_summary() caches its default result (screen_summary.rds, until the screening changes; it was most of
  site_report()'s 9 min at Rastigaisa); summary/diagnostics/screening_by_month.csv. Bylot subset (1408 scenes): 422 MB in
  all; "archive" keeps 104 MB, with "yearly" 31 MB. `clean_ruska()` parts now also "yearly" (relchange_*_years.tif), "workspace" (the whole cube folder; guarded:
  site_report() summary written, no old outputs left in the cube folder, snowman imagery present, unless force;
  provenance copied first) and "archive" (= workspace + sensitivity: results/ and summary/ remain); "sensitivity" =
  results/sensitivity/ + priors_/sensors_<variant>.rds (+ old suffixed files in the cube folder); the
  trend_sensitivity_*.csv tables stay (summary). Sizes, Kilpisjarvi Landsat subset (22 500 px, 1076 scenes): cube
  folder ~255 MB (stacks and QA 220, screening 14, baselines 17), relchange 110 MB in 7 indices, trends 2 MB per
  index; x20 at a 20 km site. Package workers load the installed ruska: reinstall before running.
- Land-cover mask and post-hoc analyses (2026-12-21; maintainer: built-up land and fields masked from the start; a
  treeline test of greening; which factors explain where greening happens, also for typical values):
  - `water_mask(mask_built = TRUE, mask_fields = TRUE, landcover_buffer = 1)` (also screen_cube() arguments): ESA
    WorldCover 50 / 40 (snowman's predictors/ESALC.tif, raw codes; `landcover_codes()` on the cube grid) with a 1-px
    queen ring (`grow_mask()`) join the water / shore mask; water.tif layers water_share, water_mask (= the union read
    by read_water_mask(), code 20), built_mask, field_mask. An existing screening renews only the mask when water.tif
    has < 4 layers or the mask settings changed (then cluster_pixels() and the rest). site.csv masked_share,
    built_share, field_share. Kilpisjarvi Landsat subset: 114 px built-up (road) incl. the ring, no fields.
  - `site_predictors()` (R/predictors.R; results/predictors.tif, rebuilt when a source is newer): elevation, slope,
    northness / eastness (pixel and hillside, `hill_m` 300), tpi_small / tpi_large (150 m / 1 km, on an aggregated
    grid for wide windows: `smooth_mean()`), twi (D8 accumulation in R, `d8_accumulation()`, unfilled DEM), solar
    (clear-sky direct beam on the slope over the season window relative to flat, no cast shadows), dist_stream
    (upslope area >= 0.1 km2), dist_water, landcover, tree_share (300 m), snowman snow_variables.tif scd / melt / ns
    (as snow_onset), kinos maps/trends_<y1>_<y2>.tif (longest period: kinos_scd_trend, _sdd_trend, _onset_trend),
    dz_treeline. Kilpisjarvi subset: 15 layers in 1 s.
  - `find_treeline()` (R/treeline.R): kinos' model and defaults on the cube grid (no sf); results/treeline.tif
    (dz_treeline = elevation above the unlowered line, tundra) and summary/treeline.csv (with kinos' z_mean where
    kinos/results/treeline.csv exists). The planar tilt (`spatial`) only on sites >= 10 km across: on the 4.5 km
    Kilpisjarvi subset the tilt took the forest's location (x / y coefficients -27 / -43 per 10 km), the line ran
    from -30 to 770 m (z_mean 366); without it 510 m (446-594, forest share by 50 m band 0.19 at 450 m, 0 by 650 m).
    Guard `max_spread_m` 300: a tilted line spreading more is refitted untilted, a line still spreading more fails.
  - `treeline_greening()`: 25 m bands of dz in `range_m` (-300, 400), zones by the fitted 10-90 % width W (far_below,
    near_below, ecotone +-W/2, near_above, far_above; near zones 150 m), precision weights 1 / (SE_local^2 + tau^2)
    (`local_se2()`: SE^2 minus its 2 % quantile, the shared site-level part; `bound_weights()` 0.2-5 x median),
    spatial block bootstrap (1 km blocks, block x band sums `tab2()`, multinomial counts: fast), tests
    above_minus_below, near_above_minus_near_below, ecotone_hump (ecotone vs the line between the far zones),
    peak_dz_m (3-band smoothed profile, bootstrap shares per zone); "not testable" where a zone has < min_px.
    summary/treeline_profile_<response>.csv, treeline_tests_<response>.csv, figures/treeline_<response>.png.
    Kilpisjarvi subset (cube_g2 trends, 25 blocks; far_below empty: the forest belt is ~100 m between the lake and
    the line): NDVI mean trend -0.005 / decade in the ecotone, +0.010..+0.014 above, maximum 210-260 m above the line
    and falling higher up; above - below +0.012 [-0.001, +0.015]; NIRv +0.007 [+0.004, +0.008]; spring -1.9 d /
    decade more above [-2.1, -0.7]; no peak at the treeline.
  - `greening_drivers()` (R/drivers.R): per response mgcv::bam(y ~ landcover + s(x, k = 6) + ... + s(east, north,
    k_spatial)) on `n` 30 000 sampled px, discrete fREML, weights as above (tau^2 from an unweighted fit's
    residuals); `k_spatial` ~ site area / 4 km2 (10-60: at 60 the location smooth reproduced every predictor,
    concurvity ~1); dz_treeline replaces elevation where a treeline was found; kinos trends only for trend-type
    responses; for trend / sen / relchange responses the pixel's typical value of the same index and metric
    (`typical_for()`); `extra` user rasters. Importance: deviance explained lost when a term is dropped (unique) and
    of the term alone; spatial block CV (5 folds of 1 km blocks) of the full model, without location, location only;
    response shapes (partial effects, 2-98 % range, 95 % bands) and words (flat / rising / falling / hump / valley,
    x at the maximum); concurvity. summary/drivers/drivers_<response>_{fit,importance,shapes}.csv,
    figures/drivers_<response>_<name>.png. `analysis_metrics()`, `analysis_responses()` shared with the treeline
    test. mgcv in Suggests. Kilpisjarvi subset (18 300 px, 7 NDVI trend metrics 3 min, typical 43 s): deviance
    explained 0.34-0.63, block-CV R2 mean 0.43, peak 0.30, integral 0.47, amplitude_rel 0.41, season length 0.18;
    strongest unique terms: the typical value (mean trend: hump at typical NDVI 0.52) and dz_treeline (hump at
    +115-125 m); typical peak NDVI R2 0.84 (CV 0.74). Spring / autumn trends: CV R2 -0.02 / 0.08 with location,
    0.18 / 0.12 without (3 of 5 folds negative; 25 blocks are too few to judge, n_blocks reported).
  - Test (test-analyses.R): synthetic Landsat site with a planted ramp DEM, forest below 600 m and a road: the road's
    3 x 7 px masked, the line within 25 m of 600, a planted greening band 0..+100 m found (peak > 0 and < 110 m,
    near-above minus near-below > 0.005), a planted TWI effect ranked first and "rising" (CV R2 > 0.5).
- Annual drop maps (2026-12-21; maintainer: maps of the area of significant NDVI drop per year; the report's drop
  plot came out empty): `annual_drops(cube, var, source = "relchange" | "anomaly" | "abrupt", z = 3, min_drop = 0.03,
  min_obs = 2)` (R/annualdrops.R): per season-year results/drops_<source>_<var>.tif (drop in index units where
  significant, 0 tested, NA untested), summary/drop_area_<source>_<var>.csv (n tested / dropped, share, ha, median
  drop, median z), figures drop_area_* (bars; "n.d." where < 5 % of the maximum tested) and drop_maps_* (12 largest
  years). "relchange": the year's departure from the pixel's smooth path relative to the landscape; relative_change()
  now also writes `<year>_anom_z` (rerun it for older outputs). "anomaly": year metric minus typical over the pixel
  SE of fit_pixels() draws (absolute; landscape-wide years pass in most pixels since the SEs leave out the
  cluster-year part). "abrupt": drops.tif. Synthetic Landsat (30 x 30, 2005-2020, defoliation 2014 day 190 in 28
  testable px): relchange 16 / 28 at min_obs 2 (12 at 3: the robust annual means down-weight one half of a split
  season, effective n 2.6 vs 5.4), anomaly 12 (season-mean drop -0.03 vs relchange -0.13: the timing model reads the
  post-peak drop as an early autumn), abrupt 14; no false pixels in the event year; other years 0.2 % (z 3) / 1.2 %
  (z 2); the simulated 2012 drought is a relative drop of heath and meadow (87-88 %), not birch. Kilpisjarvi Landsat
  subset (relchange 2.1 min for NDVI): 2004 187 ha (12.1 % of tested), 2005 128 ha (10.3 %), 2013 2.3 %, 2021 2.7 %,
  2022 1.2 %, other years < 1 %; TM-era years mostly untested (few effective obs). Abrupt drops in Landsat runs:
  none in any pixel-year at the Kilpisjarvi targets (43 years) and the synthetic Landsat site without events; the
  rule (>= 3 low kept obs after 2 normal ones in one season, no recovery) rarely fits Landsat's sampling, and damage
  before the peak is no abrupt drop by design. The planted Landsat defoliation was found (14 / 37, no false), so
  not a detection bug; the report's drops.png now has a fixed axis and says "no abrupt drops" instead of an empty
  frame (barplot of zeros gave an axis of -1..1).
- Scan-line gaps and partial effects (2026-12-21; maintainer: stripes in the 2004-05 drop maps; trees positive in the
  driver plot although birch forest was the browning hotspot):
  - The stripes were untested pixels (Landsat 7 SLC-off): 2572 (2004) / 5860 (2005) land px with 1.5-2 effective obs,
    just below min_obs 2, all with an anomaly and SE. `annual_drops(spatial = TRUE, radius = 3, min_neighbours = 5)`:
    pixel-years below min_obs (incl. none) are judged with `pool_neighbours()`: own anomaly (measurement variance =
    SE^2 - eta^2) combined with the precision-weighted mean of the well-observed pixels of the same cluster within 3 px;
    prior width = robust spread of (pixel - neighbour mean) among well-observed pixels minus their measurement
    variance, at least the median measurement variance; z = posterior / sqrt(v + eta^2) (year variability stays in
    the test); well-observed pixels keep their own test (no edge smearing). drops_<source>_<var>_basis.tif (0 own, 1
    pooled, 2 neighbours only), area_ha_pooled / n_pooled. Kilpisjarvi Landsat: 2004 187 -> 202 ha, 2005 128 -> 175
    ha; untested left 163 / 459 px (wide gaps > 3 px from data); quiet-year hit rate of pooled pixels 0.15 % = own
    0.15 % (floor a quarter of the median measurement variance: 1.1 %, 7 x; radius 5: 0.21 %).
  - Drivers: tree pixels' raw NDVI mean trend median -0.001 / decade (grass +0.009, moss / lichen +0.008; 55 % of tree
    px had a 2004-05 drop, their trend -0.002 vs +0.001 for other tree px), but the partial land-cover effect of trees
    +0.006 (raw -0.008 vs moss / lichen): forest pixels sit at dz_treeline ~ -15 m (that smooth falls by 0.006-0.009
    just below the line), have high tree_share and one location, so the other terms took the forest's lower trend.
    Not a bug; figures and shapes now show the raw pattern (`marginal_shapes()`: weighted means in 10 quantile bins /
    per class, `kind` "marginal"), panel titles flag concurvity > 0.9 (mgcv "estimate"; "worst" near 1 for nearly
    all terms with the location smooth, kept as concurvity_worst; on the 4.5 km subset dz_treeline 0.98, tree_share
    0.97, solar / northness / slope ~1). Driver tables are merged by response (`merge_rows_csv()`): a later call for
    other metrics had overwritten the earlier rows.
- Full-site script (2026-12-21; maintainer's Roihu test script updated with all steps): inst/scripts/run_full_site.R
  (timed, resumable via timing.csv; snowman static predictors -> locate_landsat -> predictors -> classify; ruska
  build / screen (masks) / clusters / offsets / priors / fit_pixels / typical / snow / trends (+ 1999-2026 on 3000 px)
  / sen / relchange / annual_drops / diagnostics / MODIS / predictors / treeline / drivers / site_report). Run end to
  end on a synthetic 20 x 20 Landsat site: found that find_treeline() failed on its own "no treeline" path (cbind
  with an empty parameter table); fixed, test added.
- Documentation round (2026-12-21): README rewritten for the current workflow (Landsat block as in run_full_site.R,
  output layout and clean_ruska(), masks, geolocation and geometry check, sensor classes / periods / geometry /
  sharpness, MODIS check, landscape trends, annual drop maps, treeline and drivers). Every workflow function's help
  has a `\dontrun` example showing the step and what runs before it (36 pages); `cube` arguments say which step
  must come first where they did not. find_treeline() goes before site_predictors() (predictors.tif is rebuilt when
  treeline.tif is newer, so greening_drivers() picks it up either way). Methods draft (Docs) updated: Copernicus DEM,
  snowman geolocation, land-cover masks, sections 7.1-7.3 (drop maps, treeline, drivers), outputs.
- Climate responses and recovery (2026-12-21; maintainer: snowman -> kinos -> ruska; which climatic factors drive each
  pixel's greenness, lags, climate-explained vs unexplained trends (grazing, people), stability, recovery after browning;
  landscape summaries comparable across ~600 areas). Climate never enters the phenology models; this stage reads their
  outputs. R/kinos.R `read_kinos()`: kinos' `<site>/kinos/weather/{cells,daily.csv.gz}` (landscape series = weighted
  mean of the ERA5-Land cells at their weighted elevation; kinos.rds lapse rate / hydrological start month, else -6.5 /
  Sep) and `results/maps/{sdd,onset}_annual.tif` (days of the hydrological year -> dates), on the cube grid
  (`on_grid()`: crop when aligned, else resample); pixel elevation from site_dem(). R/climfeatures.R
  `climate_features()`: 11 features per pixel and season-year in windows placed by the pixel's own typical phenology
  (metrics typical up / peak / down) and its own melt-out: melt, t_spring (30 d after melt), frost (freezing degree
  days melt+7 -> peak), t_summer, vpd_summer, p_summer (up -> down), sw_summer (up -> peak), t_autumn (down +- 20 d),
  winter_thaw / winter_rain (previous down + 30 d -> melt), t_summer_prev; window means by cumulative sums; threshold
  features by 0.25 degC bins of the lapse offset. Weather is one series per landscape: pixels differ by snow, windows
  and their responses. R/climresponse.R `climate_response()`: per response (spring_shift, autumn_shift, peak, mean of
  fit_pixels(), with SEs; years with >= 2 kept obs): (1) landscape series (pixel anomalies averaged over a 20 000-px
  sample; years with >= 20 % of pixels) regressed on climate + linear trend for the candidates of
  `default_climate_models()` (base + every combination of optional groups: spring melt + t_spring [frost]; autumn
  t_autumn + t_summer [melt]; level melt + t_summer [lag t_summer_prev] [winter thaw + rain] [moisture vpd + p]),
  blocked CV (3-year blocks), skill vs trend-only, one-SE rule (fewest terms within 1 SE of the best), candidates with
  max VIF > 10 not eligible, permutation p (climate years shuffled, selection repeated); (2) pixel WLS (weights 1 /
  (SE^2 + residual variance), iterated; batched normal equations, chol_many) of the selected model + trend; each
  optional group not selected refitted on top (`_added`, `_added_z`: where lags matter); empirical-Bayes shrinkage of
  coefficients and the unexplained trend to the cluster (`eb_shrink()`, tau^2 by moments); (3) the trend term =
  unexplained trend, observed - unexplained = climate-expected (Frisch-Waugh, exact with the same weights); (4) climate
  SD, residual SD beyond measurement, climate share, residual lag-1 autocorrelation. results/climate_<var>.tif,
  summary/climate_{landscape,terms,pixels}_<var>.csv, results/climate.rds. vpd_summer is optional, not base: r 0.77
  with t_summer at Kilpisjarvi, and in the synthetic weather the pair exploded (pixel T sensitivity -0.25 with
  opposite vpd). R/recovery.R `recovery()`: per pixel-event (consecutive relchange drop years of annual_drops()) from
  the yearly relative position (relchange `_rel` + `_anom`, SE weights): pre (5 years), resistance (drop; relative to
  2 x (typical peak - mean)), model-free recovered shares rec_1_2, rec_4_6, rec_9_11, rec_14_16, and an exponential
  curve (tau, completeness, recovered_5, years_to_80; at Kilpisjarvi the curve's tau sat at its 0.5-year bound: fast
  regrowth plus a lasting deficit, which the fixed-horizon shares describe better); censoring by n_post.
  Simulator: `simulate_s2_site(year_effects = )` (landscape spring / autumn shifts and a greenness level, pixel
  level_sens field drawn only then), defoliation `recovery` (years) and `completeness`. Tests (test-climate.R; helper
  `sim_kinos()` writes kinos-like weather where summer T anomaly = level / 0.05 and melt = the simulator's): matrix
  core (sensitivity r 0.87, 95 % coverage 0.95, lag found where planted, unexplained trend found in 97 % of planted
  pixels / 5 % of others, null |z| > 2 4.6 %, null permutation p 1); synthetic site (20 x 20, 2001-2022): spring melt
  1.04 (truth 1), mean ~ t_summer positive, pixel sensitivities vs planted level_sens within type r 0.98 heath / 0.99
  birch / 0.84 meadow / 0.63 barren, unexplained trend vs planted non-climatic greening r 0.90, recovered shares rising.
  Kilpisjarvi Landsat subset (cube_g3; fit_pixels 1 worker 21.5 min; climate_response 43 s incl. 199 permutations,
  recovery 6 s): spring shift ~ melt 0.76 d/d + t_spring -2.3 d/degC (skill 0.72, p 0.005; climate explains -1.15 of
  -1.55 d/decade); autumn weak (skill 0.06, p 0.08; later melt -> later senescence 0.24 d/d); mean NDVI melt -0.0009 /
  day, t_summer +0.0038 / degC (skill 0.23, p 0.02; moisture best but within 1 SE), landscape trend 0.0043 = 0.0039
  climate + 0.0005 unexplained; peak p 0.1. Pixel sensitivity to summer warmth scales with greenness (r 0.95 with
  typical mean); lag t_summer_prev added |z| > 2 in 13-15 % of pixels, p_summer in 21-38 % (positive). Birch cluster 7
  (typical mean 0.70): observed trend ~0 vs climate-expected +0.0043 / decade (unexplained -0.002), largest residual
  SD (0.028), climate share 0.14: the 2004-05 outbreak legacy. Recovery 2004-05 (2876 pixel-events): drop 0.17 NDVI
  (~ the seasonal amplitude), rec 0.72 / 0.80 / 0.70 / 0.69 at 1-2 / 4-6 / 9-11 / 14-16 years (birch clusters 7-8 fast
  regrowth then a lasting relative deficit; clusters 5-6, deeper drops, 0.18 -> 0.53, slower but steady); 2021 event:
  0.80 -> 1.03 within 4-6 years. Not yet: relative (per amplitude) sensitivities, era terms for the sensor
  correction, drivers of sensitivity / recovery (greening_drivers responses), landscape table for collect_summaries
  beyond the CSVs, report figures, block-wise memory use at 20 km sites (kinos snow matrix ~270 MB at 450 000 px x 76
  years).
- Predictor set for the drivers and snow gaps (2026-12-21; maintainer: perfectly concurvious predictors, one snow
  variable, treeline as a zone with elevation in the model, log distances, kinos snow missing in forests, care in the
  climate models too): `site_predictors()` routes flow on the depression-filled DEM (`fill_depressions()`: Planchon &
  Darboux, vectorised, eps 1e-3 m per cell; the unfilled D8 ended paths at every pit and flat, so the stream network
  broke up; Kilpisjarvi subset median distance to a stream 180 -> 153 m, all in 3 s), adds `log_dist_stream`,
  `log_dist_water` (log10 of m + one pixel), `treeline_dist` (log10 |dz| + 1), kinos' mean snow duration `snow_scd`
  (or melt-out day `snow_sdd` from sdd_annual.tif, converted to day of the year; `kinos_snow_mean()`) with forest
  gaps filled by `impute_surface()` (natural splines of elevation, slope, northness, eastness, TPI 150 m / 1 km fitted
  on the open ground, plus the open ground's residuals spread inwards by repeated 3 x 3 means; `topo_covariates()`),
  `snow_imputed`, and fills kinos_scd_trend the same way. `read_kinos(fill_gaps = TRUE)` fills land pixels without
  any snow value (not water / shore / built-up / fields: `snow_land()`) in every yearly map (`fill_snow_gaps()`: pixel
  mean by impute_surface() + each year's anomaly of the nearby open ground by block means on a coarse grid of
  <= 150 cells across, `spread_stack()`); `kinos$snow_imputed`, climate_features()$imputed, layer `snow_imputed` in
  climate_<var>.tif. Kilpisjarvi subset: 1203 px (6.1 % of land, all trees) filled in 5 s; forest melt-out median
  doy 142.5 vs 138.5 for open-ground tree pixels; yearly anomaly of the filled vs open pixels r 0.75. Climate
  responses now cover them (before: no fit, melt NA): spring melt sensitivity 0.70 (open 0.77), summer-T on mean NDVI
  0.0046 (open 0.0043), unexplained mean trend -0.0019 / decade (open +0.0030: the outbreak legacy); landscape models
  unchanged. `greening_drivers()` uses `default_driver_predictors()` in priority order (elevation, [typical], treeline_
  dist, slope, solar (replaces northness, r -0.99), eastness_hill, tpi_large, tpi_small, twi, log_dist_stream,
  log_dist_water, snow_scd / snow_sdd (one), tree_share, kinos_scd_trend for trends, landcover) and
  `screen_predictors()` before fitting: a predictor is left out when one kept predictor reproduces it (R2 of a natural
  spline, df 4, > `max_r2_pair` 0.7) or all kept ones together with land cover do (additive splines, R2 > `max_r2`
  0.9); summary/drivers/drivers_<response>_screening.csv. Kilpisjarvi subset (4.5 km, untilted line): treeline_dist
  dropped as described by elevation (spline R2 0.82), everything else kept (largest pair R2 tpi_large ~ elevation
  0.61-0.65, typical / tree_share joint 0.80). NDVI mean trend: deviance explained 0.61, block-CV R2 0.36 (0.45
  without location); elevation alone 0.39, unique 0.016, rising; typical peak NDVI: CV 0.74. Concurvity "estimate"
  stays high for elevation / slope / tree_share (0.93-0.97) because the location smooth reproduces them; the
  screening R2 is the predictors-only measure. On sites with a tilted or aspect-dependent line treeline_dist can
  stay in.
- Drivers defaults (2026-12-21, maintainer): `greening_drivers(spatial = FALSE)` default (the location smooth lowered
  block-CV skill and took over the predictors' broad patterns); block CV still reports location alone (`block_cv(k_spatial)`).
  No distance to streams at all (a stream threshold by upslope area does not mean the same across climates; TWI carries
  wetness): dist_stream / log_dist_stream and `stream_km2` removed from site_predictors(). Kilpisjarvi subset (cube_g2 NDVI
  trends): mean block-CV R2 0.45 (location alone 0.27), peak 0.43 (0.25), up_doy 0.26 (0.22); unique deviance of
  elevation 0.016 -> 0.076 (rising), typical 0.067 (hump), land cover 0.022, tree share 0.014, TWI 0.001.
- Periods and era maps (2026-12-21, maintainer: results must always say which era they describe; sensor-specific trends
  of the key variables as main maps): period_start / period_end (season-years actually used) in landscape_trends.csv
  (was NA for the full period), trends.rds `period`, drivers fit table (+ figure titles, messages), treeline profile /
  tests (+ figure titles), climate landscape (years used per response) / terms / pixels tables, recovery summary
  (`trend_period_of()`, `response_period()`). Kilpisjarvi runs so far were all full period: drivers and treeline on
  the 1984-2026 trends (t0 2005), climate models 1984-2026 with 37 years used (1985, 1988-1990, 1992, 1998 below
  20 % of pixels). `era_trend_maps()` (called by `fit_era_trends(maps = TRUE)`): results/trend_<var>_eras.tif with
  `<era>_<metric>_trend`, `_trend_se` (mean, integral, peak) and `<era>_first_year` / `_last_year`, and
  summary/era_trends.csv (landscape trends per era with periods); each era is one fit_trends() run.
- Two crashes on the maintainer's sites (2026-12-22): (1) treeline_greening() at an Alpine site: "'vec' must be sorted"
  in findInterval(): with a transition wider than 300 m (W / 2 + near_m > -range_m[1]; find_treeline() allows up to
  400 m) the zone edges were out of order. `treeline_range()` widens range_m so each far zone keeps >= 100 m (message);
  test in test-analyses.R. (2) recovery() in northern Norway: "argument is of length zero": a drop run whose years had no
  own relative position (pixels judged with their neighbours in Landsat 7 scan-line gaps, annual_drops(spatial = TRUE))
  gave which.min() of all-NA = integer(0); such runs are skipped. Also a trough in the last year no longer makes a
  backwards post-period, and NA fits no longer reach if(). Test in test-climate.R.
- Output documentation (2026-12-22): OUTPUTS.md at the repository root (in .Rbuildignore, linked from the README):
  every result file, layer and summary-table column with units and meaning, conventions (season-years, days of year,
  per decade, SEs that leave out shared errors), a question-to-file guide, reading examples and interpretation
  pitfalls. Layer names checked against real runs (synthetic full-script run, test outputs, Alps / Kilpisjarvi
  Sentinel-2 colour metrics); update it with any change of layer or column names.
- Results report (maintainer's PRs #81-83, documented 2026-12-22): `report_results(site)` (R/reportresults.R) reads the
  kinos and ruska result tables and maps of one site (`<site>/kinos/`, `<site>/ruska/summary|results/`, optional
  `<site>/pipeline/timing.csv` and `versions.txt`, or a gathered folder with raster previews in `pipeline/preview/`)
  and writes `<site>/report/report.md`, `report.html` (self-contained, base64 figures) and `figures/`: headlines,
  quality flags (OK / CHECK / PROBLEM / info, thresholds in rr_flags_ruska() / rr_flags_kinos()), site and data, snow
  and its drivers (kinos), greenness trends and eras, browning and recovery, treeline and drivers, weather and the
  greenness trend, appendix, "Not available". Nothing recomputed; missing files skip a section, errors are noted.
  Returns the path with attributes html, flags, missing. Documented in README (Weather, recovery and the results
  report) and OUTPUTS.md 11.6; run_full_site.R copies timing.csv and writes versions.txt to `<site>/pipeline/` and
  runs it last (plus a fit_era_trends() step, `run_eras`).
- Treeline belt in the drivers (2026-12-22, maintainer: distance to the treeline was collinear with elevation; keep
  plain elevation and a binary belt, easy to read within and across areas; solar carries aspect): `site_predictors(
  belt_m = 200, belt_dz = 50)` writes `treeline_belt` (1 within 200 m horizontally of the line, where dz_treeline
  changes sign between 4-neighbours, and within 50 m vertically of it; 0 elsewhere; all 0 when no line crosses the
  window) instead of treeline_dist; older predictors.tif files are rebuilt. `greening_drivers()` puts it in as a
  parametric factor (outside / belt) beside s(elevation): its coefficient is the belt's difference beyond the
  elevation gradient (a step that the k = 6 smooth cannot make). Exempt from the screening; left out when fewer
  than `min_belt` 50 sampled px are in the belt or outside it (sites wholly above or below the line); concurvity =
  R2 of the indicator on splines (ns, df 4) of the kept smooth predictors. Kilpisjarvi 10 km subset (cube_g2 NDVI
  trends, line z_mean 512 m): belt 11.5 % of land (2592 px), concurvity 0.55; partial effect mean -0.0041 (95 %
  -0.0045..-0.0037), peak -0.0060 / decade (raw -0.011 / -0.013), unique deviance 0.010 / 0.014; block-CV R2 mean
  0.45 -> 0.49, peak 0.43 -> 0.46; elevation still rising (unique 0.061 / 0.063).
  Two sides required (maintainer, same day: a belt where the site does not clearly span the line gives weird
  results): `site_predictors(belt_side = 0.1)` makes the belt only where >= 10 % of the land (no water, shores,
  built-up, fields) lies outside the belt below the line and >= 10 % above it (`treeline_sides()`), else all 0
  with a message; `greening_drivers(belt_side = 0.1)` applies the same test to the sample (>= max(min_belt,
  10 % of n) pixels each side outside the belt). The Kilpisjarvi 10 km subset fails it (5 % below, 84 % above:
  the forest is a strip between the lake and the line), so the numbers above describe a belt it no longer gets;
  its drivers models are elevation-only again (block-CV R2 mean 0.45, peak 0.43).
- Drivers predictor set (2026-12-22, maintainer): no `tree_share` (elevation, the treeline belt and the forest
  class carry it; as a separate smooth it took over their effects); two snow variables: `snow_scd` (mean duration)
  and, for trend / Sen / relchange responses, `snow_scd_change` over the response's own years (`response_period()`):
  `snow_scd_change(cube, years)` (R/predictors.R) = least-squares slope (days / decade) of kinos'
  results/maps/scd_annual.tif (hydrological year Y = winter before season-year Y), pixels with >= 80 % of the years,
  NULL when kinos covers < 80 % of the period; kinos' trend maps were not used (fixed periods; sdd / onset trends
  masked where snow is not every year, whereas a snow-free year is just few snow days in the annual SCD); gaps
  (forests) filled by impute_surface() like snow_scd; cached as results/snow_scd_change_<y1>_<y2>.tif; fit table
  snow_change_start / _end. kinos_scd_trend stays in predictors.tif but out of the defaults. impute_surface() now
  fills undefined covariates (image-edge slope / TPI) with the column median, so edge pixels are filled too.
  Kilpisjarvi test data has only sdd_annual.tif, so no real-data check yet.
- Geometry check on mountains (2026-12-22; maintainer's Kilimanjaro report: 546 of 993 scenes rejected; test data
  release `kilimanjaro` of poniitty/kinos-testdata: snowman site of 333 x 333 px, same 993 scenes, + kinos outputs;
  /home/claude/testdata/kili): the raw-NDVI peak test failed well-placed scenes where NDVI is a broad elevation
  gradient (failing scenes had r 0.85-0.94 with the reference but peak ~0.03: 4 px away nearly as good). Now
  `geometry_check(highpass = 3)`: the peak on NDVI minus its 7 x 7 local mean (`block_local_mean()`, NA-aware,
  within the sample blocks) in scene and reference; r_hp in geometry.csv; shift estimates still on raw NDVI.
  Kilimanjaro 10 km: fails 208 -> 30 (Tier 1 178 / 608 -> 3 of tested; 4 real misplacements with peaks
  -0.36..-0.59, 24 cloudy untested Tier 2); Kilpisjarvi cube_g3 scrambled TM Tier 2 still fail 34 / 37 (raw 35 / 37);
  texture r of good scenes 0.6-0.8, scrambled 0.00 (checks/geom/hp.R). shift_cube_layers() was OOM-killed there
  (whole 333-row x 993-scene file held twice at memmax 1): rows now sized for 4 copies; a stopped run leaves
  shift_pending.rds (scenes, shifts, files done), which `finish_pending_shifts()` completes at the next
  geometry_check() (skip the files done, then scenes.csv), and stale *_shift_tmp.tif are removed.
  report_results(): "untested" now counts only scenes that failed for being untested (was every reason with the
  word, incl. passes: "120 of them untested Tier 2" with 37 Tier 2 scenes in all).
- Tropical mountains (2026-12-23; maintainer's Kilimanjaro report: half the scenes failed the geometry check,
  timing nonsense, trends from 1984 on almost no data; release `kilimanjaro` of poniitty/kinos-testdata, 333 x 333
  px, 993 scenes; experiments on its SW quarter `kili_sw` (150 x 150 px, 2840-4600 m, moorland / alpine desert),
  scripts in /home/claude/checks/kili):
  - Water: the Landsat QA_PIXEL water bit (read as SCL 6) marked dark lava, scree and shaded gullies as water
    (Kilimanjaro 1320 "water" px in the sampled rows, 18 % of the window masked; snowman's water probability 0
    and snow probability ~1 % in all of them, NDSI -0.12). `water_mask(water_check = TRUE)` (default, also in
    screen_cube()): snowman's classification decides where it exists; the SCL / QA water class only for
    unclassified observations with a water spectrum (B03 > B11). Kilimanjaro 1320 -> 1, Kilpisjarvi 616 -> 614,
    Toolik 145 -> 144. An existing screening renews only its mask (then clusters and later steps again).
  - Data: kili_sw kept observations per land pixel and calendar year (median) 0-3 in 1984-2012, 6-14 from 2013;
    clear views of the landscape (mean kept obs per pixel) 0-0.9 in 1988-1998. `trend_period()` (R/period.R):
    a season-year is observed with >= 1 clear view in the season window; the period starts at the first observed
    year from which every 10-year run has >= 30 % observed years, ends at the last observed one; no trends at all
    if < 15 years or < 10 observed (fit_trends() then removes old main-run trend files, writes the reason to
    landscape_trends.csv and returns class `ruska_no_trends`; fit_trends(year_range = "all") is the old
    behaviour). fit_era_trends() and sen_trends() keep to it. summary/trend_period.csv. Starts: Kilpisjarvi
    1984, Toolik / Bylot / Pizol 1985, Kosciuszko 1987, Cairngorms 1988 (as before), Mt Elgon 1994, Togiak 1995,
    kili_sw 1999, Svalbard 2000 (2 of 15 years observed in 1985-99). run_full_site.R skips the trend-based steps
    when there are no trends; report_results() shows the period (flag) and the reason.
  - Timing at kili_sw: priors never settle (10-15 d changes per pass, grid starts -56..+52 d); the one-peak typical
    curves are step-like plateaus; typical NDVI amplitude 0.12 vs residual SD 0.05 (Kilpisjarvi Landsat: 0.20 vs
    0.057, so the signal-to-noise alone barely separates them); between-year robust SD of green-up day median
    31 d, p90 132 (seasonal) / 48, 154 (flexible), against 9-13 d (p90) at Kilpisjarvi Landsat and Sentinel-2
    and the South Alps (0 % of pixels above 30 d). `fit_pixels(max_timing_sd = 30)`: a pixel's green-up,
    senescence or peak day (with its shift) whose robust spread between season-years (in season days) exceeds
    30 d is NA in every year and the typical year; fit_trends() leaves out the timing trends of pixels whose
    NDVI timing fit_pixels() left out (`timing_mask_block()`), and the landscape timing rows get NA and a note
    when fewer than 3 in 4 as many pixels have them as have a season-mean trend (`timing_applicability()`;
    Kilpisjarvi Sentinel-2: 99 % of the fitted pixels have typical timing; kili_sw 70 % after the rule).
  - Yearly level metrics carry signal in all modes: share of pixel-year anomaly variance (2013-2025) shared by
    the cluster-year means, seasonal / flexible / stiff year curves (lambda 1e4): mean 0.60 / 0.68 / 0.57, peak
    0.60 / 0.59 / 0.62; median SE of the yearly peak 0.014 / 0.016 / 0.011 (mean 0.008); peak and mean
    anomalies r 0.73-0.78. So the defaults stay (seasonal mode, lambda 100); timing is what fails.
  - Typical curves are one broad wet-season hump (Nov-May) with a dry-season low, not two seasons: 2+ peaks in
    5 % of the flexible fits (forest clusters 14-30 %). No separate bimodal mode is needed for such sites: level
    metrics work in any mode, s1/s2 metrics exist where the typical curve has two seasons.
  - Bug fixed: clusters without timing (flexible mode) got level trend 0 with no error in cluster_trends() and
    no sensor-offset error (both weighted years by timing information, which flexible clusters do not have), and
    the EM set the prior means to 0 when no pixel informed them; an all-flexible kili_sw run gave NDVI mean
    -0.0025 +- 0.0002 / decade vs seasonal +0.016 +- 0.004. Now: level weights from the cluster's kept
    observations, every observed year for the sensor error, prior means kept: flexible +0.0138 +- 0.0020 (the
    flexible SE probably still lacks the cluster-trend part: check before relying on all-flexible sites).
  - Trends kili_sw 1999-2025 (3000 px, seasonal): NDVI mean +0.016 +- 0.004 / decade, peak +0.030 +- 0.009,
    NIRv mean 0.0001 +- 0.0006: NDVI and NIRv disagree; look at the harmonisation (the full-window report had
    residual ETM +0.027, z 4.7) before interpreting.
  - Held-out scenes (tune_smoothing, 2000 px, 60 scenes): NDVI RMSE 0.0425 for every year-curve lambda 1-1e4;
    flexible / seasonal ratios 0.92-1.07 (one small cluster flexible): noise (residual SD 0.04-0.05, 8 kept obs a
    year) dominates and the data support neither timing nor within-year anomaly shapes.
- Priors and local browning; event effects on trends (2026-12-23; maintainer: Andoya ETM+-era browning everywhere,
  more drops in the late ETM+ years; can the priors make the whole landscape brown? can the event part of a trend
  be separated?). Synthetic test (/home/claude/checks/spill: 24 x 24 Landsat, 2003-2020, defoliation of 40 % of
  the birch = 12 % of the site in 2016, recovery 4 years to 60 %): against a control with identical random draws
  (severity 0; a control without the defoliation list draws other noise and showed a spurious -0.003 / decade
  "spill"), the defoliated pixels' mean trend -0.097 / decade, undamaged birch -0.0012, other types -0.0005: the
  priors pass about 1 % of a local event on; landscape autumn shifts in the event years moved by <= 0.4 d. A
  median instead of the mean as the trend-prior centre and rejecting z < -2.5 from the prior timing statistics
  changed nothing (tried, not kept). `event_trends()` (R/eventtrends.R): per pixel the least-squares slope of
  the yearly metric (season mean) over the trend period, equal year weights; event years = drop years of
  annual_drops() (relchange default, or anomaly) + following years until 75 % of the drop is regained (at most
  5); background = slope of (y - cluster-year anomaly) over the other years + the cluster's slope (cluster-year
  values from pixels without events, each centred on its own mean); effect = difference, SE from the slope
  weights and the background scatter; landscape from the landscape-mean series with event years replaced.
  Dropping the event years instead put the background at +0.028 vs +0.011 truth (end-of-period years carry
  their weather). Synthetic: defoliated pixels effect -0.059 vs true -0.075 (r 0.82, 85 % |z| > 2), background
  -0.005 vs 0.011; others effect 0 (0.2 % |z| > 2); landscape -0.0078 +- 0.0017 vs true -0.0102. So about 20 %
  too small: undetected event pixels in the cluster values and extrapolated backgrounds for late events.
  results/event_trends_<v>.tif, summary/event_trends_<v>.csv; in run_full_site.R; test in test-annualdrops.R.
- Follow-up (2026-12-23): `event_trends()` uses vegetated pixels only (class.tif 2-4; static / bare pixels have
  no trend of their own) and builds the landscape series from all fitted pixels (years a pixel lacks filled by its
  own line, left-out years by its background value), not from pixels with every year (at kili_sw almost none, so
  the landscape effect came out 0). kili_sw NDVI mean 1999-2025: 0.0124 = background 0.0159 + events -0.0035 per
  decade (20 % of pixels with an event); synthetic unchanged. `climate_response()` skips a response when fewer
  than `min_pixel_share` 0.75 of the sampled pixels have it or fewer than `min_land_years` 10 years are usable
  (`$skipped`), drops features missing in most usable years (melt without kinos snow maps), defaults
  `year_range` to trend_period(); returns NULL when nothing can be modelled. report_results(): timing checks are
  "info" where the landscape trends say timing is not applicable; the few-observations check counts only the
  trend period's years; the green-up headline shows the note when its trend is NA.
- Duplicated step-1 observations (bug, 2026-12-13 to 2026-12-23; found on the maintainer's question why NDVI and
  NIRv trends disagree at Kilimanjaro): `illum_covariates()` built ddark with pmax(0, matrix), which keeps the
  attributes of its first argument (the scalar), so ddark lost its matrix shape; `sensor_data()` indexed it with a
  (pixel, scene) matrix index, which on a plain vector returns 2 x n values, and data.frame() recycled every
  observation twice (ddark values garbage). In step 1 every pixel x year x 20-day group then had >= 2 rows, so
  single-scene groups (residual ~0) entered the robust scale: at single-path sites (kili_sw, Pizol) s_e fell to
  1e-8, every real observation got weight 0, the sensor terms came out 0 with clustered SE 0, and post() let that 0
  override the priors (kili_sw NDVI ETM offset -0.008 with slope / curv 0 vs prior -0.046; Pizol NDVI ETM -0.010 vs
  -0.048, TM -0.021 vs -0.074). Elsewhere the robust weights were too aggressive. The models' corrections were
  not affected (sensor_correction() multiplies the vector elementwise in matrix order). Fixed: ddark keeps its
  dims, sensor_data() stops on duplicated (cell, scene) rows, and fe_wls() gives terms without information in the
  weighted data an infinite SE (priors decide them). Rerun sensor_offsets(), cluster_priors(), fit_trends() at
  every Landsat site run since 2026-12-13. kili_sw (1999-2025, full fit): step-1 NDVI ETM -0.047 +- 0.006 (= prior);
  NDVI mean trend +0.016 +- 0.0055 -> -0.001 +- 0.0045 / decade, NIRv +0.0013 -> +0.0005 +- 0.0006 (both n.s.;
  relative -0.3 % / +1.5 %); old outputs in ruska/v_before_ddark. Open at kili_sw: (1) trend_diagnostics residual
  NDVI ETM +0.018 (z 2.3) after the fix vs pixel-window step 1 -0.047: the site's ETM offset is uncertain by
  ~0.015-0.02, and the NDVI level trend moves ~0.6 x an ETM offset change (more than se_sensor 0.003 says);
  (2) late ETM+ flew with sun 25-40 deg vs OLI 52-65 (dsun -18..-35, beyond the timing term's calibration) and its
  scenes are darker and more shaded (cos i < 0.3 in 20 % of obs vs 2 %), so the shade-darkness surfaces (keyed on
  each observation's own NIR and cos i) correct ETMd NDVI by -0.042 on average and NIRv by +0.011, in opposite
  directions; direct pairs: NDVI observed +0.009 vs predicted -0.033 (z 4.3), NIRv -0.003 vs +0.002 (z -3.4).
  Idea: evaluate the surfaces at the pixel's intrinsic brightness (baseline NIR, cos i under OLI's typical sun) so
  that illumination-driven darkness stays with the shared dsun / ddark terms.
- Shade lookup by the pixel's own brightness; terrain terms in the pair fit; sun-deficit rule (2026-12-23;
  maintainer agreed; scripts /home/claude/checks/kili/shade). Late Landsat 7 at low latitudes flew with the sun
  18-32 deg lower than OLI (Kilimanjaro 2021-2023; morning sun climbs 12-15 deg / h there, a few deg / h at high
  latitude), so its scenes were darker and more shaded (cos i < 0.3 in 20 % of obs vs 2 %), and the shade-darkness
  surface, keyed on each observation's own NIR and cos i, gave it the sensors' dark-pixel difference (NDVI -0.039 on
  average). (1) `sensor_offsets(shade_key = "intrinsic")` (default; stored as so$key_shade, not "shade_key": so$shade
  would partially match it when the surface is off; older sensors.rds = "observed"): surface looked up by the
  pixel's stage-1 B08 baseline on the day (`baseline_nir()`) and cos i under the typical OLI sun (`il$ci0` from
  illum_covariates()), in step 1, the pair differences (sensor_pair_data() nir0_a/b, ci0_a/b) and
  sensor_correction() (pm_block_data(), sensor_pairs(), the MODIS bridge set il$nir0). Kilimanjaro ETMd NDVI
  surface -0.039 -> -0.012; ETM / TM unchanged (-0.014 / -0.039). (2) pair_offsets() estimates only the sensor
  terrain terms the correction applies (so$terrain_terms set before apply_pair_offsets(); "none" with the surface:
  no cillum / cdark columns): Kilimanjaro's 12 ETMd pairs had taken cdark -0.31 and offset -0.078 where their own
  median was +0.013. Pair check (<= 3 d) ETMd - OLI NDVI observed +0.009 vs predicted -0.033 (z 4.3) -> -0.017
  (z 2.7) with (1) -> -0.002 (z 1.2) with (1) + (2). Other sites, observed vs intrinsic key (both with (2)): Mt
  Elgon ETMd NDVI z 3.0 -> 2.4 (7 pairs; observed +0.008, predicted -0.018 -> -0.013); Kilpisjarvi, Pizol,
  Toolik unchanged to +-0.0005. (3) `screen_args$max_sun_deficit` 15 deg (model_rules()): observations whose sun
  is more than 15 deg below the typical OLI sun of the day get weight 0 in pm_block_data() (Kilimanjaro: 62 % of
  ETMd obs, 2021-2023; Kilpisjarvi ETMd a few deg). Open: (a) NIRv ETMd at equatorial sites reads lower than
  predicted (pairs Kilimanjaro -0.003 vs +0.007, z -7.2; Mt Elgon -0.009 vs +0.002, z -4.5): lower sun darkens
  NIR roughly in proportion (global ETMd pairs: NIRv d = -0.0032 s + 0.051 s x NIRv level, s = dsun / 10; cells with
  dsun < -25 deg -0.0024 vs ~0 near 0), which the additive NIRv timing term (-0.0002 / 10 deg) misses; with (3)
  most of those observations are out of the models. (b) Toolik ETMd NDVI pair check z -3.7 (observed -0.061 vs
  predicted -0.036, 22 pairs) with either key and before today's changes alike (pair fit -0.043 at 0.5; the
  biweighted pixel fit vs the equal-weight pair means differ there).
  Kilimanjaro rerun with all three (sensor_offsets, priors, trends; 1 worker, 1.4 h; previous outputs in
  ruska/v_before_shadekey): landscape trends 1999-2025 per decade NDVI mean -0.0027 +- 0.0042 (was -0.0011 +- 0.0045),
  peak -0.0040 +- 0.0077; NIRv mean +0.0014 +- 0.0005 (z 2.9; was +0.0005 +- 0.0006), NDMI mean +0.0095 +- 0.0044.
  trend_diagnostics: NDVI ETM residual +0.017 (z 2.2) remains (step-1 windows -0.047 vs shared-year cluster medians
  ~-0.030), NIRv ETM +0.0008 (z 1.2): at this site NIRv is the better-supported level index; NDVI ETM offset
  uncertain by ~0.015, about 0.01 / decade of NDVI trend.
- Next: pool offsets over the maintainer's tundra sites (pool_sensor_offsets) and use the pooled priors at
  low-overlap high-Arctic sites; check the sun dependence within sites with many paths; the seasonally varying
  c_s x air mass term can bias timing trends (not in the SE propagation); abrupt shifts only where the data
  clearly show them.

## Stages

0. Data cube from snowman outputs, masks, indices, synthetic site.
1. Robust seasonal baseline per pixel, multiband (`fit_baseline()`, inside `screen_cube()`).
2. Screening (`screen_cube()`, `read_screen()`) and clusters from the baselines (`cluster_pixels()`).
3. Season axis and cluster priors (`season_axis()`, `cluster_priors()`).
4. Pixel models, metrics and support layers (`fit_pixels()`, `pixel_fit()`, `calibrate_pixel_model()`).
5. Anomaly products and validation on real data (PhenoCam, field data). No trend analysis with
   Sentinel-2 (too short; maintainer 2026-12-04): trends come with Landsat, for natural (mostly tundra)
   areas only.

Later: Landsat 1984- with local sensor harmonisation (sensor offsets as functions of NDVI level,
illumination and acquisition geometry, identified from overlap periods). A separate future package
(working name greenman) for the climate-driven semi-mechanistic model.
- Geometry check (2026-12-16; maintainer: a boulder field with typical NDVI 0.17 had a peak trend of -0.022 /
  decade): Landsat Collection 2 Tier 2 TM scenes were scrambled, not shifted (correlation with the landscape's
  NDVI pattern ~0 vs 0.77-0.98 for Tier 1; no shift within 360 m restored it; 156 of 347 TM scenes in the
  Kilpisjarvi subset, 20 % of kept TM obs, 24-36 % in 1984-99). Every pixel got about the landscape mean in them
  (Tier 2 minus Tier 1 TM mid-season NDVI +0.27 at typical peak < 0.25 .. -0.13 above 0.7): the bare-rock trend
  (raw yearly medians -0.018 -> -0.0002 / decade without them) and the greenness gradient of the full-period
  trends. (The earlier "Tier T2 vs T1 effect 0.005" compared means, which hides this.) A smaller part: over bare
  rock ETM+ reads like OLI (+0.004) and TM 0.03 lower, but the correction raised ETM+ by 0.018 and TM by 0.050
  (level function at NDVI 0.17 plus the shade-darkness surface, since rock has NIR 0.12-0.13): -0.013 / decade.
  `geometry_check()` (R/geometry.R; run by `build_cube(geometry = TRUE)`, also on an up-to-date cube without
  geom_ok): blocks of 24 rows spread over the image (~20 000 px, every 2nd column on wide sites), clear NDVI
  (qa_classes class 1) per scene vs the mean of up to 13 OLI Tier 1 scenes within +-15 d (leave-one-out);
  test = correlation at zero shift minus the best of 8 shifts of 4 px (`peak`): a well-placed scene peaks at zero
  also in spring snow or low sun when its correlation is low; fail if peak < 0.05; untested (< 300 clear px)
  Tier 2 scenes fail (`untested = "tier"`). A plain correlation rule failed 69 Tier 1 scenes in May-June /
  September-October. Kilpisjarvi subset (35 s): Tier 1 peaks 0.16-0.42 (5-95 %), 7 of ~430 tested Tier 1 fail
  (low r, cloudy or hazy), TM Tier 2 tested 37: 35 fail, 2 pass (1987-10-02, 1991-06-25); untested Tier 2 all fail.
  geometry.csv; scenes.csv geom_ok; qa_classes(geometry = TRUE) rejects failed scenes, so screen_cube() and all
  later steps must be rerun. Open: the level function / shade surface over bare rock (spectrum, not NDVI level).
  Nine test sites (2026-12-16; 21-76 s each; share of kept observations dropped, old screening codes): TM
  Kilpisjarvi 20.7 %, Cairngorms 12.7, Togiak 8.8, Svalbard 6.6, MtElgon 5.9, Bylot 5.2, Pizol 5.2, Kosciuszko 2.2,
  Toolik 0; ETM+ / OLI <= 1.9 % except Svalbard (ETM+ 5.4, OLI 2.2: untested Tier 2 scenes; 75 of 83 tested OLI
  Tier 2 scenes pass there). Tested TM Tier 2 fail 85 of 118 (Svalbard 9 of 18). Failed scenes are flattened
  towards the landscape mean at every site checked (TM failed minus passed, low / high 20 % typical peak: Kilpisjarvi
  +0.14 / -0.15, Cairngorms +0.27 / -0.05, Pizol +0.33, Bylot +0.08 / -0.05; Svalbard 0 / -0.35, bare landscape).
  Failed Tier 1 1-7 % of tested (Toolik 38 of 516: early-season snowy scenes with few clear pixels, median 385 vs
  13 000 kept, r ~0.1). A stricter rule (also require r < expected - 0.25, or peak < 0) changed little (T1 fails
  Toolik 38 -> 32, Togiak 26 -> 20, Bylot 22 -> 16; Tier 2 fails unchanged), so kept simple.
- Trend products (2026-12-16, maintainer: integrals, robust trends, bare rock, snowbeds): `fit_trends()` now gives
  `integral` (area under the curve over the season window, index x days) and `integral_small` (above the typical
  curve's in-window minimum) as metric trends and typical values; `sparse = c(peak = 0.25, amp = 0.08)` on the
  stage-1 NDVI baseline flags sparse / unvegetated pixels (layer `sparse`; `sparse_action = "mask"` default: only
  typical values kept); `min_season = 40` withholds timing trends where the typical season is shorter (snowbeds).
  `sen_trends()`: Theil-Sen slope per decade (+ rank 95 % interval, Mann-Kendall z, n years) of yearly metrics from
  fit_pixels() (years with < `min_support` 3 kept obs left out; integral = season mean x window days) and of the
  melt-out day from snow.tif. Synthetic (Landsat, 20 x 20, 2001-2020): Sen vs model mean trend r 0.93, medians
  0.042 / 0.041; barren type 88 % flagged sparse, no vegetated pixel. Full Kilpisjarvi (old run): sparse 3.5 % of
  pixels (peak trend -0.002); the browning sits at typical peak 0.25-0.4 (4 %, peak -0.009 / decade, 41 % z < -2;
  short-season snowbeds among them -0.019), which pair checks do not attribute to the correction's low end
  (observed vs model ETM+ - OLI at NDVI 0.1-0.2 0.022 / 0.023 relative to 0.4-0.6) but which is absent in 1999-2026
  (TM era). The quadratic level shape over-predicts at NDVI > 0.8 (pairs 0.015 vs model 0.039 relative to 0.4-0.6).
  Rows sampled with `fit_trends(pixels = )` (sensitivity runs) are evenly spaced rows: other rows NA by design.
- Tier 2 and whole-pixel shifts (2026-12-16, maintainer: keep the Tier 2 scenes that are fine, Arctic sites matter):
  `geometry_check(tier2 = "test")` default: Tier 2 judged by the zero-shift test like Tier 1, untested Tier 2 fail
  (`tier2 = "drop"` drops all). Svalbard: 75 of 83 tested OLI Tier 2 pass and look identical to the OLI Tier 1
  reference; passing Tier 2 hold 15 % of its kept obs (TM 23 %); Kilpisjarvi 205 of 208 tested Tier 2 fail. Failing
  TM Tier 2 at Svalbard (1987-08-04, 1993-07-10) show another landscape. Whole-pixel shifts: the sample now uses
  all columns; per scene the correlation over shifts within +-`max_shift` 2 px, parabola-refined; an accepted
  scene with >= `min_shift_px` 2000 clear sampled px, estimate >= `min_shift` 0.75 px on an axis (inside the
  search), correlation gain >= `min_gain` 0.01 is moved by the rounded shift in every per-scene cube file
  (`shift_cube_layers()`, cells from outside NA); scenes.csv shift_x / shift_y accumulate (columns east, rows
  south: where the content was). No sub-pixel resampling (it blurs every pixel). Estimated shifts (scenes with
  >= 2000 px): Kilpisjarvi Tier 1 median 1-3 m, p90 3-6 m, nothing moved; Svalbard Tier 1 6-9 m (p90 15-20), OLI
  Tier 2 17 m (p90 29); 23 Svalbard scenes moved by 1 px (20 OLI Tier 2, 2 OLI Tier 1, 1 ETM Tier 1; mostly
  north-south), after which their residual estimates are within +-0.25 px and r rose (e.g. 0.837 -> 0.953).
  Report maps of spring shifts clamp values to the colour range (terra blanks values outside `range`).
  `max_shift` is capped at 5 px ((2 x 5 + 1)^2 = 121 positions per scene). Shifted layers stay on the cube grid
  (cells moved in from outside are NA), so every cube file keeps one frame.
- Tier 2 in the global pair set (2026-12-16): pair_extract.R / pair_sample.R did not filter tiers. Pilot (42 areas):
  188 of 4410 sampled pairs (4 %) had a Tier 2 scene (ETM-TM 45, OLI8-OLI9 72); their within-pair NDVI correlation
  median 0.39 vs 0.86 for Tier 1 pairs, slope of the difference on level -0.057 vs -0.007 (misplaced scenes pull
  towards the landscape mean). Per-area medians over areas unchanged without them; single areas move (Kilpisjarvi
  ETM-TM a0 0.042 -> 0.030). Now `tiers = "T1"` in analyse_area(), terrain_area(), pt_prep() (bins) via
  keep_tier_pairs(), and in the candidate selection of pair_extract.R / pair_sample.R. The global prior / model
  (994 areas) needs pair_cells / pair_bins / terrain rebuilt from the raw pair files on Roihu, then a refit.

- Speed (2026-12-17 night; Kilpisjarvi Landsat subset, 22 500 px x 1076 scenes, one worker; all results identical
  unless noted): (1) cube files in row strips (`cube_gdal_options()`: TILED=NO, BLOCKYSIZE=1; same size): the stacks
  are pixel-interleaved, so a tiled file decompressed whole 256 x 256 tiles of every scene for each row block
  (1-row read of 6 bands 2.9 -> 0.15 s, 9 rows + QA 5.6 -> 0.86 s; more on wider sites). `restripe_cube()` converts
  existing cubes (values and file times kept, so caches stay valid; 25 s), also run by build_cube() on an
  up-to-date cube. (2) Screening: the neighbour means were dense (pixel x scene) %*% (scene x scene) products with
  a +-20 d window matrix (72 % of screen_cube()); now sparse (`sparse_window()`, `smm()`; also centre_sensors() only
  for the sensor's own scenes): screen_cube 296 s (tiled) / 256 s (striped) -> 80 s, all 24.2 M codes identical.
  (3) `chol_band_solve_multi()` keeps each band row as an n x nr matrix instead of slicing a 3-d array (2x
  faster); `chol_band_many()` loops only over the band. (4) Trend metrics: `row_median()`, `row_min()` without
  apply(), `rs_()` (.rowSums), draws evaluate the tabulated typical curve (`curve_table()` / `table_eval()`, as
  fit_pixels() draws; estimates still use the spline), `sd3()` for SDs over draws. fit_trends (1500 px, fixed prior
  widths) 122 -> 74 s (estimates identical; SEs within draw noise, median ratio 0.999-1.003); cluster_priors (4000
  px, 12 passes) 103 -> 83 s (striping only). Not done: C++ for the banded solve (now ~25 % of fit_trends: at most
  ~20 % of the total, so not worth a compiled dependency); sensor_pair_data() reads whole files per scene pair
  (pixel-interleaved stacks: reading 2 layers decompresses all), 20 % of sensor_offsets() (199 s) here, grows with
  site size; the EM pilot of fit_trends refits its 2000 px three times.
- Stale steps (2026-12-17): screen_cube() skipped whenever screen.rds existed, so after geometry_check() rejected or
  shifted scenes the old codes (incl. rejected scenes, unshifted pixels) stayed in use. Now it screens again when
  scenes.csv is newer than screen.rds; geometry_check() rewrites scenes.csv only when geom_ok or the shifts change;
  cluster_priors() warns when sensors.rds is older than the screening (not rerun automatically: sensor_offsets()
  may have been run with its own settings, e.g. max_obs).
- Error-source checks (2026-12-17; scripts in /home/claude/checks, outputs results/checks): (1) Kilpisjarvi rerun with the
  geometry check (cube_g2: Tier 2 judged by the test, T1-only local pairs): the greenness gradient of the full-period trends
  is gone (pixel peak trend vs typical peak r 0.60 -> -0.03, mean 0.66 -> -0.13; 1999-2026 -0.03); median peak 0.0078 ->
  0.0095, mean 0.0102 -> 0.0080 / decade; typical peak 0.25-0.4 -0.013 -> -0.002, > 0.7 +0.013 -> +0.002; spring -2.8 ->
  -1.6 d, autumn -1.5 -> -3.0 d / decade. trend_diagnostics() still flags residual offsets vs cluster greenness (TM -0.044,
  ETMd -0.060 per unit peak; z optimistic). (2) Sub-pixel misregistration: per site and sensor, median Tier 1 offsets
  against the OLI reference 0.3-4.6 m (Svalbard 5.5-6.7 m, SE ~3 m). Predicted level-trend bias = -(grad NDVI . offset) x
  change of the sensor's share per decade (the scene reads ground at -shift): |bias| median 0.0002-0.0014, p95 up to
  0.007 (Svalbard) / decade; within-cluster trend deviations follow it with slope 0.7-1.9 (r 0.14-0.16) at Svalbard,
  Bylot, Cairngorms, Kosciuszko (90-deg rotated placebo r <= 0.08); none at Kilpisjarvi, Toolik, Togiak. A per-observation
  term -grad(typ) . v_s (site-sensor median offset) would remove it without resampling. (3) Off-nominal OLI acquisitions at
  Svalbard: paths 23-30 (~18 UTC, sun 18 deg, azimuth ~290) are 34 % of OLI kept obs (from 2014), none for TM / ETM+ and
  none at the other sites; they read +0.043 NDVI (SE 0.002) above the midday paths (same cluster, year, 20-day window);
  level-trend bias ~ +0.004 / decade (share change 0.10 per decade). Treat them as their own sensor class or add an
  acquisition-geometry term. (4) Correction evaluated at the multi-year level: bias = f'(L) x level change x share change,
  -16..+3 % of the trend (largest damping at typical mean < 0.3), mostly < 3 %. (5) Remaining low-sun error (-0.013 below
  25 deg): level-trend bias +0.0016 / decade at Svalbard, <= 0.0007 elsewhere. (6) Partial snow: screening keeps no obs with
  p_snow >= 5 or NDSI > 0; kept obs within 2 px of a snow pixel read -0.014 NDVI (transient, first 30 days of the window,
  18 % of those obs; 5.8 % of all kept obs in 1984-98 vs 2.8-3.7 % later): negligible for trends. (7) ETM+ - TM pairs
  (1999-2011, 845 areas, area FE, clustered SEs): NDVI drift +0.004 / decade (periods within +-0.003), NIRv none, NDMI
  +0.011 / decade (2009-11 +0.012 vs 1999-2001): Landsat 5's NDMI changes over its life; one TM class is fine for NDVI.
  Landsat 4: <= 10 scenes per site. (8) Significance: shares with BH-FDR barely change (they follow the landscape trend);
  a conservative landscape z (median trend / median SE) is 0.9-1.8 for peak at Kilpisjarvi, Cairngorms, Pizol, Kosciuszko
  while 36-53 % of pixels pass |z| > 2; local departures from the landscape median |z| > 2 in 2-46 %. Report a landscape
  test (store the shared SE components). (9) 1991-93 (Pinatubo): no common landscape level anomaly across 5 sites with data
  (-0.067..+0.024 vs year SD 0.04-0.11): untestable with these data. Svalbard subset has no glacier pixels with trends.
- Follow-up (2026-12-17): (a) Evening OLI scenes exist only for OLI / OLI-2 above ~74 N (pair set: 305 OLI8-OLI9 placebo
  pairs at 73.7-80.8 N with |dsun| > 8 deg, 2 ETM-OLI8; none for TM / ETM+ at Svalbard). In those placebo pairs the
  lower-sun scene reads NDVI +0.016..+0.021 (12 deg), slope -0.0117 per 10 deg vs the global timing term -0.0077
  (NIRv -0.0030 vs -0.0006, NDMI -0.0077 vs -0.0152); they entered the joint estimate of the timing term (all
  combinations), harmlessly. Svalbard time series (evening minus midday OLI, same cluster / year / 20-day window):
  flat +0.047, gentle +0.040, steep W (lit in the evening) +0.033, steep S / N +0.050, steep E +0.10 (0.2 % of px);
  by NIR < 0.1 +0.064 .. > 0.3 +0.033: landscape-wide, not a shading effect. sun_typical() is fitted on all OLI scenes,
  so at Svalbard it mixes evening and midday (elevation and azimuth): the timing term then explains ~0.009 of it;
  dcosi is computed against an averaged azimuth. To do: typical sun from nominal-time OLI scenes; evening OLI as its
  own sensor class (offset from the shared OLI years). Local Svalbard offsets were not affected (ETM-OLI share only
  2013; evening scenes from 2014). (b) ETM+ / TM log band ratios by period (vs 1999-2001; area FE, dsun held): red
  -1.1 / -4.9 / -3.5 %, NIR -1.4 / -4.1 / -2.2 %, SWIR1 -2.2 / -5.9 / -4.5 % in 2002-04 / 2005-08 / 2009-11: a hump, not
  a linear drift, in all bands, SWIR1 more than NIR (hence NDMI). Not overpass timing (ETM-TM dsun within +-3 deg and
  in the model): residual of USGS's Landsat 5 lifetime gain model (Chander 2007 revision changed 1984-91 gains by up
  to 15 %; absolute accuracy 7-10 %, Chander 2004). Pre-1999 TM cannot be checked with pairs.
- Sensor classes, Landsat 5 periods, sub-pixel geometry (2026-12-17; maintainer: evening scenes as their own class, implement
  the suggestions, geometry correction on by default):
  - Are the systematic position offsets a sensor or a time effect? Per site x class x era medians (geometry.csv remaining
    shifts vs OLI): mostly stable within a sensor over its eras (a property of the processing), with exceptions: late
    ETM+ (Pizol 2020-26 +6 m east), Bylot ETM+ drifting (3.0, 5.1) -> (1.8, 0.6) m, some TM eras (Cairngorms, Kosciuszko);
    OLI 2013-19 vs 2020-26 within 0.6 m. So one vector per class, with classes that split the eras that differ.
  - `sensor_class(scenes, split_tm = TRUE, split_oli = TRUE)`: "TM0" = TM before 1999 (no pairs; Landsat 5 calibration
    least certain), "OLIe" = OLI scenes > 3 h of local solar time from the median of the site's OLI scenes (>= 10 such;
    scenes$solar_hour from `open_cube()`: UTC time + centre longitude / 15). Svalbard: 237 OLIe of 772 OLI scenes (solar
    ~19.6 h vs 13.2), none at Bylot (73 N) or further south. `sensor_family()` maps classes to instruments.
    `sun_typical()` now fits the typical sun on the "OLI" class only (evening scenes had mixed two overpass times into it).
    relchange uses split_tm = FALSE (TM0 shares no years, its level function would absorb real change). fit_era_trends()
    eras: TM = TM0 + TM, OLI = OLI + OLIe.
  - Landsat 5 by period: `sensor_periods()` (inst/extdata/sensor_period_global.csv, inst/scripts/pairs/fit_tm_periods.R on
    the 994-area pair cells, ETM+ - TM, area fixed effects, level, haze, dsun held, area-clustered SEs). TM delta per period
    1999-2001 / 2002-04 / 2005-08 / 2009-11 (minus the pair-weighted mean, so TM's offset stays their centre): NDVI -0.0006
    / +0.0022 / +0.0014 / -0.0021, NIRv -0.0025 / -0.0003 / +0.0016 / -0.0005, NDMI +0.0091 / +0.0042 / -0.0021 / -0.0031
    (SEs 0.0002-0.0009). TM0: the 1999-2001 value, extra sd = range of the period effects (NDVI 0.0042, NIRv 0.0041, NDMI
    0.0122). Removed from TM departures (step 1) and pair differences, added in sensor_correction() by scene year
    (so$scene_year, so$periods). `early_tm_offsets()`: TM0 = local TM row + delta, offset_sd = sqrt(TM sd^2 + extra^2),
    offset_parent "TM"; sensor_trend_sensitivity() treats TM0's error as TM's plus its own (h_TM += h_TM0, sd_TM0 = extra).
    Priors: `add_class_priors()` (TM0 from TM's prior row; OLIe offset 0 +- 0.03, no level / season / terrain terms a
    priori). The table still includes the ~4 % Tier 2 pairs: refit after the Tier 1 pair-cell rebuild on Roihu.
  - Geometry: `geometry_vectors(cube)`: per class the median remaining shift (estimate - applied whole-pixel shift) of
    accepted Tier 1 scenes with >= 2000 clear sampled px, minus the OLI class median, shrunk by max(0, 1 - se^2 / m^2),
    0 for < 10 scenes. Metres east / south: Kilpisjarvi ETM 0.9 / -2.4, ETMd -0.4 / -1.3, TM 0.5 / -0.6, TM0 1.5 / -0.7;
    Pizol ETMd 5.4 / -2.0, TM 1.2 / 1.1; Bylot ETM 1.8 / 2.0, TM0 2.1 / 4.5; Cairngorms TM0 -1.1 / -3.9; Svalbard OLIe
    8.7 / 12.2 (!), TM0 0 / 10.6. `geometry_correction()` in pm_block_data(): off = -(grad baseline . v) from central
    differences of the neighbours' stage-1 baselines (halo rows; one-sided at edges and NA neighbours), added to the
    sensor correction; `sensor_offsets(geometry = TRUE)` stores so$geom (default). Not applied in the sensor-offset
    estimation itself (the gradient averages out over a landscape).
  - sensors.rds version 7; older versions: sensor_table() adds TM0 as a copy of TM and shade_lookup() falls back to TM,
    so old runs keep their correction for early TM. Tests: test-sensorclasses.R.
  - Reruns (testdata/ls/run_g3.R, compare_g3.R; trends on 3000 sampled px, suffix _s3k, vs the earlier full runs at the
    same pixels). Svalbard (cube_g3: geometry rejection + all of the above, vs the step-6 run): OLIe - OLI from 22 pairs
    NDVI +0.050 at 0.5 (NIRv +0.053, NDMI -0.002); ETM / TM still prior-only (-0.061 / -0.093); median pixel NDVI peak
    trend 0.036 -> 0.027, mean 0.040 -> 0.027 / decade, rel. amplitude 0.21 -> 0.16, spring -11.4 -> -8.1 d (r 0.84 /
    0.65), change landscape-wide, not at edges; still above the within-era trends (0.008-0.014). Kilpisjarvi (cube_g3,
    screening reused, vs cube_g2): offsets ETM -0.042, TM -0.073 (as before), TM0 TM + delta; peak 0.0098 -> 0.0096, mean
    0.0082 -> 0.0083 (r 0.997-0.998), autumn -3.0 -> -2.4 d; median |change| of the peak trend 0.0011 at the 10 % sharpest
    edges vs 0.0004 elsewhere: the geometry term acts where it should and is small at this site.
- Tier 1 refit of the global model (2026-12-17; release `pairs_without_T2` of ruska-testdata: pair cells, bins, terrain
  coef / bins of the main set and the two extra runs, rebuilt on Roihu with tiers = "T1"; merged as before, 87 duplicate
  areas dropped; testdata/pairsT1/merge.R, run_fit.sh): 988 areas (6 lost: only Tier 2 pairs). Every table barely moved:
  offsets at NDVI 0.5 ETM -0.0484, ETMd -0.0442, TM -0.0773 (changes <= 0.0003 in all indices), tau, slopes, curvature,
  shapes, timing (NDVI -0.0077 / 10 deg), low-sun and high-Arctic terms within 0.001; shade surface ETM / ETMd <= 0.001,
  TM <= 0.007; held-out pair RMSE equal; local-term widths +-3-16 %. The Tier 2 pairs (~4 %) were too few and pooled
  with equal pair weights to matter. Installed: sensor_prior_global.csv (pairs988T1-joint-5idx-2026-12-17),
  sensor_shade_surface.csv (pairs988T1-bins-5idx-2026-12-17), sensor_local_terms.csv (pairs988T1-split-2026-12-17; TM
  tau = sqrt(tau_ETM-OLI^2 + tau_ETM-TM^2), s from ETM-TM), sensor_period_global.csv (pairs988T1-tm-periods-2026-12-17:
  NDVI -0.0004 / +0.0022 / +0.0012 / -0.0020, NDMI +0.0087 / +0.0047 / -0.0022 / -0.0029; TM0 extra sd NDVI 0.0042,
  NDMI 0.0117).
- Evening scenes in the high-Arctic raw pairs (Arctic_pairs_raw.zip, 9 areas 72-82 N; inst/scripts/pairs/
  evening_pairs.R, evening_terrain.R): off-nominal OLI scenes are 14-32 % of OLI scenes at 74-80 N (Zackenberg,
  Novaya Zemlya 2, Adventdalen, Ny-Alesund, North Svalbard, NE Greenland), none at 72-73 N (Bylot, Novaya Zemlya 1)
  and none at Villum (81.5 N). They appear only in Landsat 8 - 9 pairs: 76 of 250 Tier 1 placebo pairs there. Tier 1
  evening minus midday NDVI, 42 pairs in 5 areas, sun ~16 vs ~29 deg, azimuth ~283 vs ~197: median +0.022, flat ground
  +0.027, steep slopes better lit in the evening +0.005, worse lit +0.020: a landscape-wide difference, not shading
  (Svalbard time series: +0.05 incl. ~+0.01 from the global timing term). In the global set only 266 Landsat 8 - 9 pairs
  have |sun difference| > 8 deg (vs ~15 600 late-ETM+ pairs), so they hardly move the shared timing term; the pair
  scripts do not flag them. Within-pair NDVI correlation of evening pairs is low (median 0.24 vs 0.37 midday; many such
  pairs have snow or cloud left in "clear" pixels), so OLIe offsets from few local pairs are noisy.
- Global prior for evening Landsat 8 / 9 (OLIe; 2026-12-17; release `pairs_evening`: 64 areas above 74 N sampled with
  pair_sample.R(evening = TRUE), 54 with evening scenes (none above ~81 N: Melville, Lake Hazen, Villum, Komsomolets ...);
  3009 evening - midday pairs, 805 Landsat 8 - 9 placebo pairs; inst/scripts/pairs/fit_evening_prior.R, outputs in
  testdata/pairs_evening/fit). Evening sun 14-24 deg (median 16) vs midday ~35: dsun ~ -18 deg. Pixel filter NDSI < 0.2,
  NIR > 0.03, NDVI > 0.02, blue < 0.15; pair filter within-pair NDVI r >= 0.5 (1068 evening pairs in 47 areas pass; half
  of the evening pairs have r < 0.3: snow / cloud left in "clear" pixels; a first filter on the SD of the pair-mean NDVI
  also threw out legitimately varied landscapes such as Adventdalen, r 0.88, and was dropped). Global timing term removed
  first; joint fit (area intercepts, pooled level shape and haze, haze centred on the median evening blue difference
  -0.004 = blue0 of OLIe), area offsets pooled by meta-regression on greenness and latitude (leave-one-area-out
  weighted RMSE 0.017 constant mean, 0.013 with both, 0.024 for the old 0 prior). NDVI at level 0.5, greenness 0.25,
  78 N: +0.022 (se 0.0024), greenness -0.048 per unit, +0.021 per 5 deg latitude, tau 0.015; level shape slope -0.049,
  curvature -0.28 (net of the timing term about +0.006 at NDVI 0.2, +0.019 at 0.35); NIRv +0.0096 (tau 0.004), NDMI
  +0.008 (tau 0.010). Placebo Landsat 8 - 9 through the same pipeline: NDVI +0.002, NIRv 0.000, NDMI 0.000. Table rows
  OLIe in sensor_prior_global.csv (offset, offset_lv, offset_hlat, their covariances; version pairs54-evening-2026-12-17).
  Svalbard_sub (greenness 0.49): prior NDVI +0.011 +- 0.017 at 0.5; the local estimates are higher (22 local pairs: pair-
  only +0.054 +- 0.028, combined +0.044; windows over shared years: +0.104 +- 0.023, combined +0.043) while the direct
  check (`sensor_pairs()`, 152 evening - midday pairs) observes +0.041 total vs +0.053..+0.057 predicted (z -3.3..-4.5;
  NIRv 0.013 observed vs 0.028 predicted with the local pairs, 0.003 with windows). The raw local pairs scatter by 0.05
  NDVI (median net of timing +0.017). Open: the combined local OLIe offset is more data-led than the reported pair-only
  SE implies; for a class that fully overlaps OLI a robust mean of many direct pairs may be the better local estimator.
- Local evening offset as a pair mean (2026-12-17, maintainer agreed): `evening_offsets()` (R/sensorpairfit.R), called by
  apply_pair_offsets() for OLIe - OLI pairs (other sensors still by pair_offsets()); sensor_pair_data(max_pairs_evening =
  300). Per pixel d minus the prior's level shape and haze term, per pair the median (>= 100 px), over pairs a biweight
  location with biweight-midvariance SE, combined with the global prior by precision; slope / curvature / haze stay at
  the prior's, no season or terrain terms; offset_source "pair-mean". Svalbard_sub (129 pairs): NDVI pair mean +0.036
  +- 0.0036 at 0.5 (prior +0.011 +- 0.017, z 1.5), combined +0.035 (was +0.044 from the 22-pair joint fit); NIRv +0.015
  (was +0.024), NDMI +0.009. Direct check sensor_pairs(): NDVI observed +0.041 vs predicted +0.044 (z -0.7, 152 pairs
  within 3 d) / +0.044 vs +0.043 (z 0.2, 76 pairs within 1 d) (was z -3.3..-4.5); NIRv +0.013 vs +0.010 (z 1.7 / 2.1).
  Svalbard trends (3000 px, priors refitted): NDVI peak 0.027 -> 0.030, mean 0.027 -> 0.030 / decade (r 0.98-0.99), rel.
  amplitude 0.16 -> 0.18, spring -8.1 -> -9.4 d; NIRv peak 0.021 -> 0.025. Svalbard level trends stay above the
  within-era trends (ETM+ / TM offsets prior-only). Test in test-sensorclasses.R.
- Target-area checks and sensor sharpness (2026-12-19; maintainer's polygons snowbed / roadside / riverbed of the
  Kilpisjarvi 20 km run, release `kilpisjarvi_targets` of ruska-testdata: crops of the full cube made with
  inst/scripts/crop_ruska_cube.R (identical model inputs, checked); scripts /home/claude/checks/targets, /sharp):
  - Band-to-band registration (edges of each band vs NIR, same scene; Kilpisjarvi 10 km subset, 300 scenes): median
    offsets 0.06-0.16 px for every sensor class and band; the few apparent shifts (visible bands together vs NIR, SWIR
    on NIR, May-June, flat correlation surfaces) were snow-edge vs vegetation-edge physics, not misregistration.
  - Sharpness: TM and ETM+ blur the landscape more than OLI. Same years 2013-2019: ETM+ saw the road dip shallower
    (-0.21 vs -0.28 NDVI against its surroundings) and the verges darker (-0.09 vs -0.06); per pixel ETM+ - OLI NDVI
    = -0.03 + 0.10..0.14 x Laplacian of the OLI-era NDVI (t 44-55, all three areas, with level terms). As OLI replaces
    ETM+ the verges / stream banks / snowbed margins (next to dark narrow features) appear to green and the narrow
    features to brown. `sensor_sharpness()` (R/sharpness.R; run by sensor_offsets(sharpness = TRUE), default): k per
    sensor class and index = slope of the departure difference of two sensors in the same pixel, season-year and
    20-day bin on the 4-neighbour Laplacian of the stage-1 baseline on the day (`baseline_laplacian()`), biweight,
    SEs clustered by pixel, prior N(0.1, 0.1); ETM, ETMd, OLIe vs OLI, TM vs ETM chained, TM0 as TM; so$sharp;
    pm_block_data() and the MODIS bridge remove k x Laplacian from every observation (`sharpness_correction()`;
    pm_block_data(sharpness = FALSE) for the estimation). Kilpisjarvi 10 km subset: NDVI ETM 0.099, ETMd 0.104, TM
    0.068 (TM - ETM -0.031); NIRv 0.112 / 0.097 / 0.074; NDMI 0.071 / 0.070 / 0.060 (SE ~0.001).
  - Checks: (1) synthetic (simulate_landsat_site(sensor_blur =), TM / ETM+ sigma 0.6 px, OLI 0.4; 30 x 30,
    1999-2022, 2 seeds, blurred vs unblurred run of the same surface): estimated k 0.165-0.18 (above sigma^2 / 2 =
    0.10, the baseline's Laplacian is itself blurred; self-consistent), TM - ETM ~0, no blur |k| < 0.008; trend error
    from the blur at the 20 % sharpest pixels: mean 0.0113 -> 0.0049, peak 0.0143 -> 0.0049, amplitude 0.044 ->
    0.016 per decade, slope of the error on the Laplacian removed 83-86 %; timing: autumn 1.16 -> 0.72 d, spring 1.73
    -> 1.63 d (blur mixes neighbours' timing, not first order). (2) Real, k from the 10 km subset applied to the
    snowbed / riverbed crops (other pixels) and the roadside: ETM+ - OLI dependence on the Laplacian 0.107-0.122 ->
    0.008-0.023 (85-90 % removed). (3) Crop trends (fit_trends, sharpness off / on): level trends move by -0.002..+0.003
    per decade at the sharpest 20 %; their slope on the Laplacian snowbed -0.011 -> 0.000, roadside -0.020 -> -0.008;
    riverbed +0.004 -> +0.012 (the channel greening is not a blur artefact; correcting strengthens it).
  - Snowbeds: near-snow / early-after-melt mid-season obs read 0.06-0.075 NDVI below clean obs of the same pixel-year in
    1984-98 (0.01-0.02 later), 40-60 % of early mid-season obs; leaving them out lowers the full-period trend 0.003-0.004
    / decade. sen_trends() keeps years with >= 3 kept obs: in 1984-98 only 9 % of snowbed pixel-years, so the Sen maps
    of sparse pixels are ~2000-2026 trends. Harmonised data: full period -0.002..-0.007, since 1999 +0.002..+0.006, OLI
    era +0.016..+0.028 / decade. Within pixels a 10 d later melt-out goes with +0.003..+0.007 late-summer NDMI.
  - Roadside: the Sen edge greening is mostly sharpness (OLI - ETM+ verge contrast +0.042 +- 0.006 in the same years);
    the road dip deepened from -0.13 (1985-97) to -0.22..-0.25 from 2000 (TM in 2004-11 as ETM+: a real change).
  - Not yet: sharpness uncertainty in the trend SEs (k SE ~0.001-0.004, small); a global prior from the pair set.
- Copernicus DEM (2026-12-19; snowman and kinos moved from ALOS World 3D to Copernicus GLO-30: predictors/COPDEM.tif,
  ALOSDEM.tif still read by snowman when COPDEM.tif is missing): `site_dem(cube)` returns COPDEM.tif, else ALOSDEM.tif;
  used by `terrain_layers()` (slope / aspect for the illumination terms: cos i, dcosi, ddark, shade surface lookup,
  deep-shade weights) and `terrain_features()` (cluster_pixels(terrain = TRUE)). terrain_layers() recomputes terrain.tif
  when the DEM file is newer than it (message: rerun sensor_offsets() and the later steps); sensor_offsets() calls it
  through sensor_data(). simulate_landsat_site(terrain = ) writes COPDEM.tif; pair_extract.R prefers COPDEM.tif.
- snowman geolocation (2026-12-19; snowman main: `calc_static_predictors()` then `locate_landsat()` before
  `calc_predictors()` / `classify_landsat()`): every TM scene checked against DEM shading, WorldCover lakes and Tier 1
  ETM+ / OLI scenes (FFT search up to a third of the area); "in place" (within 3 px), "relocated" (downloaded again at
  its true place, same file name, classification redone), "unverified" (kept), "no match" (Tier 2 moved to
  imagery/geolocation_rejected/, listed in lss_rejected.csv, removed from lss_final.csv), "no match, Tier 1 kept".
  Kilpisjarvi 387 TM: 196 / 38 / 116 / 36 / 1. ruska side: scenes.csv carries geo_status / geo_dx / geo_dy / geo_z
  (`geo_columns()`) and the image / classification file times (img_mtime, cls_mtime); `build_cube()` rebuilds when a
  file changed (`cube_files_changed()`; old cubes: files newer than meta$created) and refreshes the geo columns of an
  up-to-date cube (`update_geo_columns()`, geometry check rerun). `geometry_check()` is now the fine-tuning on snow-free
  NDVI: max_shift 2 -> 3 (snowman's in-place tolerance), verified Tier 2 scenes ("in place" / "relocated") are kept
  when untested here, scenes snowman found no match for fail when untested; geometry.csv has geo_status and the message
  cross-tabulates it. Test: test-geolocation.R.
- Review of snowman, kinos and ruska together (2026-12-24, branch `review-fixes` in all three; the maintainer asked for
  a check of methods, logic, maths, code, speed and outputs). Changes in ruska:
  - QA_PIXEL of images made by snowman before 2026-12-24 can hold averaged flags (two WRS rows mosaicked with a mean;
    `snowman::repair_landsat_qa()`): `landsat_qa_invalid()` finds the values that Collection 2 never issues (a flag
    that disagrees with its confidence bits, a reserved confidence; 24088 / 24216 are documented and allowed) and
    `landsat_scl()` makes them class 2 (uncertain: the screening decides). Medium cloud confidence (documented for OLI
    since 2020-21; 2 % of summer pixels) is also 2, not 8. `landsat_qa_version` 3: cubes are rebuilt.
  - The straight bands without a class in TM / ETM+ scenes (Kilpisjarvi columns 44-51) were pixels without surface
    temperature (gaps of its emissivity source; 8 % of the pixels there), now filled by snowman: reclassify TM / ETM+.
  - `annual_drops(baseline = "before")` (default): a year is judged by the pixel's level in the years before
    (forward random-walk filter with relative_change()'s tau; `drops_start()`, `drops_update()`), the level held during
    drop years for at most `hold_years` 5. The smooth path through all years follows a lasting drop, so departures
    from it found only passing ones (simulated drop of 7 SE, 43 years: found 99.9 / 99 / 90 / 8 / 0.1 % for recovery
    time constants 0.5 / 1.5 / 3 / 10 years / none; now >= 99.7 % in all; false alarms 0.020 -> 0.026 %). Columns
    n_new / area_new_ha: events that start in the year.
  - `recovery()`: an event spans years without data; low point = lowest of its first three years; `rec_noise` = the
    share of recovery that scatter alone shows after a selected minimum. `event_trends()`: drops not regained within
    max_after years are lasting (own level after the event, step counted to the event's effect; `n_lasting`,
    `share_px_lasting`); simulated effect of lasting drops -0.030..-0.042 per decade: found 0 before, now the same.
  - Autocorrelation of years: `pooled_ac1()` / `ac_inflation()` widen the errors of cluster_trends() (so of the pixel
    and landscape trends), sen_trends() (one value per metric and site) and event_trends()' landscape lines. Kilpisjarvi
    Landsat subset, lag-1 after a linear trend: NDVI level 0.35 (landscape), 0.05-0.56 (clusters), NIRv about 0.2, NDMI
    0.3, spring and autumn shifts about 0. Simulated 95 % intervals (36 years, rho 0.35): 81 % -> 93 %.
  - `trend_diagnostics()` and `aspect_diagnostics()` looked the shade-darkness surface up with the observation's own NIR
    and cos i (the key before 2026-12-23) while the models use the pixel's intrinsic ones: `obs_covariates()` now gives
    both the models' covariates.
  - `greening_drivers()`: bands and p values from a spatial block jackknife (`block_vcov()`); bands for independent
    pixels held the true effect in 17-37 % of simulated cases with spatially correlated residuals, now 83-91 %.
  - Small: the neighbour pooling of annual_drops() used 1.4826 x mad() (mad() holds the factor); static_curves()
    looked for the metrics in the cube folder; site_report()'s spring_info / autumn_info are relative to a
    well-observed year (upper quartile), as cluster_priors() judges it; run_full_site.R can run kinos too.
  - Landscape shifts from the profile of the objective (R/shiftprofile.R; `cluster_priors(max_shift_se = 7)`): the
    linearised passes settle near where they start when the objective is broad or has two minima. Kilpisjarvi Landsat
    (22 500 px), all pixels vs a 5000-px sample: autumn shifts differed by 5.2 d RMS (2019 -17.0 vs +4.0), the
    landscape's autumn trend -2.2 vs -0.3 d / decade; the same sample from three starting points: 2011 +9.5 or -12.3 d;
    springs within 0.6 d by start, 1.0 d by sample. The level curve is not the cause (after profiling it out 40 % of
    the spring and 51 % of the autumn information is left). `shift_profile()`: 3000 px (at least 12 rows), per
    season-year and phase a grid of +-45 d (3 d), level curve solved robustly at each value, scenes as units (weight n /
    (n + 5 % of the sample)), information of a scene = 1 / variance of the scenes' mean standardised residuals (sd 0.31
    here), prior N(line, 20 d): mode, SE, number of modes. Run twice when the passes have settled; its modes replace
    the landscape's shifts (held in the final passes: `prior_solve(fixed = )`), clusters keep their distance
    (`apply_profile()`), one more timing pass for them. Undetermined (line's value, no trend information) when the SE is
    above `shift_limit()`: 7 d, or the real spread of the shifts between years (robust variance around the line minus the
    typical SE^2) where larger. Kilpisjarvi: spring limit 11.4 d, 28 of 29 springs stay (1992: too few scenes); autumn 7 d (the estimated
    autumns spread by less than their errors: no real year-to-year variation detectable), 14 of 26 stay. Now 0.2 d RMS
    between starting points (landscape and clusters). SE vs a scene bootstrap: spring 3.1 / 2.6 d, autumn 5.9 / 5.2 d.
    Pizol (47 N, 4050 px): autumn SE ~4 d, 33 of 36 determined, and no start dependence with the old code either
    (0.1-0.2 d; NDVI mean +0.0090 +- 0.0035, spring -2.5 +- 1.8, autumn +1.1 +- 0.7 d per decade): the problem is the short, dark, snowy autumn of high latitudes. Synthetic sites on Kilpisjarvi's calendar (24 x 24 px,
    1984-2026, scene_noise 0.3, 6 seeds, spring -3 and autumn +2 d / decade): yearly RMSE spring 2.67 -> 2.08 d, autumn
    2.19 -> 1.89 d, coverage of +-1.96 SE 0.98-0.99; RMS error of the landscape's trend 0.64 -> 0.39 and 1.04 -> 0.90 d /
    decade. About 1 min per site. site_report() years.csv: spring_shift_se, autumn_shift_se.
  - The line through the yearly shifts (`timing_line()`; undetermined years take its value): a least-squares line from
    a few recent years was extended over the whole record. Svalbard_sub (36 season-years 1985-2026): original code
    autumn slope +15.6 d / decade from 19 "determined" autumns, so 1985 at -44.5 d (spring +21.6 d); with the profile
    step alone spring 1985 at -19.5 d, from 2019 and 2022-26. Now the slope has the prior N(0, `timing_sd` 20 d /
    length of the record), 4.8 d per decade for 43 years, the scatter of the years counts as at least 4 d, and
    cluster_trends() uses the same prior for the timing trends (`trend_prior_share()`; fewer than 4 known years: no
    trend, SE = prior width; flexible clusters 0 / 0): 1985 at -4.3 / +4.6 d. A prior per decade (5 d) was too
    strong for 16-year records (test-trends: spring -6 of -12 d / decade); over the record's length it is not (four
    16-year sites, RMS error without / with the prior: spring 7.6 / 5.8, autumn 0.4 / 0.8 d, season mean 0.015 / 0.013
    per decade; RMS z 0.3-0.9). Svalbard_sub NDVI season mean 2006-2026: original priors 0.0193 +-
    0.0109, profile alone 0.0127 +- 0.0128, final code 0.0166 +- 0.0077 (MODIS-only series +0.020 +- 0.006).
    Synthetic sites on Svalbard's calendar (24 x 24 px, 6 seeds, 477 dates, 71 of them before 2013; offsets prior
    of production width around the truth 0), RMS error of the landscape trends over trend_period(), per decade,
    original / profile alone / with the slope prior: season mean 0.0163 / 0.0170 / 0.0112, autumn 2.9 / 3.5 / 2.2 d, spring
    2.8 / 3.1 / 3.7 d (SE 6.4 / 8.5 / 4.2), peak 0.019 in all (bias +0.015, z 2: flagged not reliable, rightly).
  - Sensor terms from few shared years (`sensor_estimate()`): `min_overlap_years` 3 now also holds for the level
    slope, curvature and season shape, which were fitted to any shared windows (>= 200 observations). With one
    shared year the clustered SEs of one to three scenes are far too small and override the priors: synthetic
    Svalbard site 3, truth 0: slope -0.15 +- 0.017 with a prior of +-0.02 (-0.55 with the literature prior), trends
    lower by 0.011 (mean) and 0.021 (peak) per decade. Real sites: Svalbard ETM / TM slopes had stayed near the prior
    (-0.02), Kilimanjaro TM NIRv slope "known" to +-0.002 from 2 scenes. Sensors with fewer years also take the
    global prior's season shape (was 0 without shared windows).
  - Fewer pixels for the priors (Kilpisjarvi, final code, against all 22 500 px): 10 000 px give the same yearly NDVI
    levels (RMS difference 0.011, SD between years 0.076), level trend (0.0186 vs 0.0183 per decade, relative
    amplitude) and landscape shifts (0.7 d spring, 0.3 d autumn) in about half the time; 5000 px do not (levels
    0.025, trend 0.037). So not below 10 000 px; the default stays 1e5 (all pixels of a small site).
  - `annual_drops()` table: `n_rise`, `share_rise` = pixels as far above their level by the same rule (an empirical
    false-alarm rate). Kilpisjarvi: rises <= 0.7 % of the pixels in every year (years without 2004-06: 451 px-years
    against 2642 new drops), 2004 0.1 % rises vs 13.6 % drops; the mirrored series give the same.
  - Kilpisjarvi Landsat subset, whole chain before and after (one worker; trends on 4000 px): NDVI season-mean trend
    0.0048 +- 0.0035 -> 0.0055 +- 0.0043 per decade, peak 0.0060 +- 0.0036 -> 0.0070 +- 0.0057; spring -1.4 +- 2.0 ->
    -0.6 +- 1.8 d, autumn -3.2 +- 2.1 (called reliable) -> -0.2 +- 2.2 (not reliable: one determined autumn before 2006);
    drops 2004 201 -> 228 ha, 2005 176 -> 207 (47 new), 2013 42 -> 82, 2021 49 -> 65.
  - Kilimanjaro (110 x 110 px of the SW quarter, 5000 px in the priors): the landscape's shifts have errors of 7-19 d, so
    all but two phases of 38 season-years stay undetermined and the shifts 0: the timing part switches itself off where
    no season comes back, and level trends remain.
- Geolocation from snowman (2026-12-29, branch `geolocation-from-snowman`; the maintainer: snowman's check replaces those of
  kinos and ruska, which stay for backward compatibility; the metre-level offsets of the sensors are crucial and must
  stay). snowman 0.3.0 `locate_landsat()` finds the place of all TM and Tier 2 scenes and of 40 clear snow-free Tier 1
  scenes per later sensor by the fine pattern of the near infrared (minus its 3 x 3 mean, divided by the 9 x 9 spread)
  against the season's mean pattern of 10 clear Landsat 8-9 scenes, all shifts by FFT; displaced scenes are downloaded
  again, whole-pixel offsets moved in the file, missing terrain correction added, old Tier 2 scenes without a place set
  aside in `imagery/geolocation_rejected/`. lss_final.csv: geo_status ("in place", "relocated", "unverified", "not
  checked"), geo_dx / geo_dy (moved back), geo_x / geo_y (offset left, pixels east / south), geo_z (height of the match),
  geo_terrain, geo_version 2.
  - ruska: `geo_columns()` carries them into scenes.csv; `geometry_check(source = "auto")` = `snowman_geometry()` where any
    geo_version >= 2: every scene is used (geom_ok TRUE), geometry.csv has shift_est_x / _y = geo_x / _y, z = geo_z, source
    "snowman". Cubes with whole-pixel shifts of ruska's own check are rebuilt by `build_cube()`. The own check (image
    comparison) stays for sites without geo_version 2, Sentinel-2 and `source = "images"`.
  - `geometry_vectors()` with snowman's offsets: Tier 1 scenes with z >= 12 and snow_fraction <= max(0.2, the 10 % quantile +
    0.1), class medians minus OLI's, shrunk as before. Known sub-pixel shifts of real OLI scenes (Fourier; 5 sites, 0.1-0.4
    px): RMSE 0.010-0.015 px, 93-97 % of the shift; ruska's own correlation of raw NDVI with a parabola 0.03-0.11 px, 71-108 %
    (it feels the broad NDVI pattern). Offsets relative to OLI (m east / south) at Kilpisjarvi: ETM 0.0 / -1.4, ETMd -1.8 /
    -1.2, TM 0.0 / -0.9, TM0 0.0 / -0.5. Independent measurement on snow-free scenes against OLI only (11 sites): the class
    medians on red, green, SWIR1 and NDVI differ from the near infrared's by 0.8-1.0 m RMS (so one vector per sensor holds
    for all indices); snowman's medians differ from it by 0.54 m RMS (all seasons 0.68 m; 32 medians of >= 10 scenes),
    in the high Arctic by 2.5 m (Svalbard, Adventdalen; 3 medians of 10-30 scenes, SE 1.3-2.2 m). Largest offsets: ETMd Pizol
    6.5 / -3.4, Furka 5.0 / -1.4, Kilimanjaro -4.7 / -0.7; OLIe Svalbard 11 / 17 and Adventdalen 13 / 20, where the bands
    disagree by 2-6 m RMS (NDVI and near infrared by 1.9): part of it is the evening light, not position.
  - Of 973 scenes at the Kilpisjarvi 10 km subset ruska's own check fails 12, 10 of them scenes whose place snowman could
    not verify either (cloudy).
  - `sensor_positions()`: the offsets in metres, written to summary/sensor_positions.csv and shown in the results report;
    sensor_offsets() warns when it has no offsets (a message where the site has < 2000 px). Whole chain on the real
    Kilpisjarvi 10 km subset from the scene table of snowman 0.3.0 (cube, screening, offsets, priors on 3300 px, trends on
    2000 px, report): no errors, priors converged in 13 passes.
- Event effects on trends, redefined (2026-12-29, branch `event-legacy`; found while testing Section 7.6 of the methods
  description). The rule "event years = drop years + years until 75 % is regained (at most 5), later years on a level of their
  own only if not regained" booked the legacy of partly regained events to the background. It also mixed units: the
  drop's depth came from the relative-change maps (Kilpisjarvi 2004: -0.16, middle of the season) and was compared with
  the yearly season mean (-0.063), so 40 % regained could pass. Outbreak pixels of 2004-05 without other events (2076 px),
  net of their clusters and relative to 1999-2003: -0.063 in 2004-05, -0.012 in 2006-10, -0.021 in 2011-15, -0.015 since.
  - Now (`event_course()`): all years from the first drop on belong to the event. Course without it = cluster's year values
    (pixels without any event) + own level (undisturbed years before, >= 3) + own slope (these years, and the years > 5
    after the last drop on a level of their own) x w, w = t^2 / (t^2 + se^2), t = spread of the true own slopes in the cluster
    (moments; pixels without events). Effect = sum over the years since of h_t (y_t - course_t), h = weights of the OLS slope;
    background = trend - effect; `legacy` = mean departure after the last drop. Errors: `weights()` propagates the scatter of
    the cluster's undisturbed pixels (`cluster_scatter()`, widened for the lag-1 correlation, 0.22 here) through values, level
    and slope, plus the part of the own slope drawn away.
  - Planted events in 3000 of the 15 013 real Kilpisjarvi series without events (first year 1999 / 2004 / 2013 / 2021; back within
    1-3 years, a quarter, half or all of the loss staying): bias <= 0.0002 per decade, RMSE 0.0016-0.0027, 1.96 SE hold 89-97 %.
    0.0.4 on the same events (drop map depth 2.5 x the yearly one): bias +0.0058 with a quarter staying (true -0.0043),
    +0.0104 with half (true -0.0104), +0.0034 with all; with the depth in the yearly unit +0.0050 / +0.0054 / +0.0002. Using only the
    years before for the own slope: RMSE 0.0029-0.0034; later years only where their level is significantly low: bias 0.0009.
    Landscape effect, 80 draws of 400 px in one cluster: rms z 1.18, 88 % within 1.96 SE (error from the scatter that the
    event pixels share before their events).
  - Six synthetic sites (24 x 24, 2003-2020, no drought, 40 % of the birch defoliated on day 170; truth = difference to the
    same site with severity 0): 2016 with 60 % regained 93 / 98 / 101 % of the effect (old 77 / 92 / 104), 2010 with nothing
    regained 91 / 100 / 93 % (old 67 / 109 / 56); others |z| > 2 in 0-0.4 %; landscape within 0.0011 (SE 0.0003-0.002).
  - Kilpisjarvi NDVI mean 1984-2026: +0.0043 = +0.0056 - 0.0013 (+- 0.0002). First hit in 2004-05: 15 % of the pixels, 70 % of the
    effect, legacy -0.020 / -0.012 (2004 / 2005); first hit in 2013 -0.012, 2021 -0.003.
  - Where nearly the whole cluster was hit (< 10 px or < 5 % without an event) nothing tells the course without the event:
    NA (simulated drought in heath and meadow: spurious -0.015 / -0.045 with the landscape's course instead). For the same
    reason no "anomaly" source: at Kilpisjarvi 71 % of the pixels have such a year, 92-99 % in three clusters.
- Second review of snowman, kinos and ruska together (2026-12-30, branch `review-2026-12-30` in all three; the
  maintainer asked for methods, logic, maths, code, harmonisation, speed, outputs, parsimony, tests and ideas;
  report: Claude Doc "Review of snowman, kinos and ruska (30 Dec 2026)"). Test suites on R 4.5.3 / terra from
  conda-forge with NOT_CRAN: snowman 52 tests, kinos 54, ruska all files, no failures before the changes.
  - kinos (0.0.0.9006): `assess_reliability()` compared plain yearly means over the pixel-years that the images
    bracket; those are other pixels every year, so a simulated model without skill between years reached r 0.94
    (reconstruction) / 0.85 (images alone). Now anomalies from each pixel's own normal (`metric_skill()`): r 0.
    The model r values of the kinos draft (0.91-0.99; images alone 0.97 / 0.86, onset 0.20 / 0.55) are to be
    made again. `ols_trend()` takes the lag-1 autocorrelation as ruska's `pooled_ac1()` does (bias undone, one
    value per landscape; coverage at rho 0.35 and 43 years 91 -> 93 %), Sen interval and MK z widened alike.
    `climate_controls()` gives `r2_adj`.
  - ruska (0.0.5): `climate_response(perm_block = 4)`: block permutation of the climate years (`perm_rows()`);
    simulated false positives at p <= 0.06 without signal: single years 7 % (no autocorrelation), 9 % (0.35 /
    0.3), 15 % (0.5 / 0.5); blocks of four 6 % at 0.5 / 0.5. `read_kinos()` reads melt-out >= 366 (kinos: snow
    survived) as NA. `snow_land()` was exported by a stray tag. `wcross_banded()`, `rr_pm()` removed (unused).
  - Not changed, for the maintainer to decide (see the report): year labels differ in the southern hemisphere
    (kinos hydrological year named by its end, ruska season-year by date minus start day: Kosciuszko winter 2019
    is kinos 2020, the summer after it ruska 2019; `snow_scd_change()` picks kinos layers by ruska's years); one
    pass for fit_pixels() + fit_trends(); `cluster_priors(max_pixels)` 2e4 at large sites; sensor-offset errors
    of TM and ETM+ are correlated (TM is tied through ETM+) but drawn independently in the trend SEs, and the
    level-shape, haze, timing and shade terms are not propagated; trends are linear by construction (report a
    curvature diagnostic); the term families of the sensor correction should be judged by their effect on a
    landscape trend, not on pair RMSE; roxygen2 8.x rewrites NAMESPACE and DESCRIPTION differently from 7.3.1
    (the S3method lines were dropped with `load_source`): the help pages of this branch were made with it and
    NAMESPACE / DESCRIPTION restored by hand.
- Follow-up of the second review (2026-12-30, branch `event-legacy`, version 0.0.6; its changes checked on real runs):
  - `read_kinos()`: with melt-out >= 366 read as NA, a cell with snow in every summer had no value left and was
    filled as a forest gap (100 of 100 cells of a glacier drawn into the Kilpisjarvi maps, melt-out day 130-242). A gap is
    now a cell that kinos has no value for (`mapped`).
  - `climate_response()`: `widen_trend_se()` widens the SE of the unexplained trend by `ac_inflation()` of the pooled
    residual autocorrelation (bias undone), landscape line alike. Kilpisjarvi: 0.13 spring, 0 autumn, 0.48 peak, 0.37
    season mean; pixels with |z| > 2 there 6.8 -> 1.5 % (season mean), 9.9 -> 0.3 % (peak). Simulated 95 % intervals (38
    years, 200 landscapes, rho 0 / 0.37 / 0.5): pixels 94 / 87 / 79 % -> 94 / 95 / 94 %, landscape 96 / 87 / 73 % ->
    96 / 91 / 91 %.
  - `perm_block` checked with another simulation (300 series, 37 years, rho 0.5 in both): p <= 0.05 in 16 % with single
    years, 6 % with blocks of four; at Kilpisjarvi the p values do not change (0.002 / 0.002, 0.024 / 0.014, 0.66 / 0.64,
    0.026 / 0.018).
  - `independent_offset_errors()`: TM = ETM+ plus a part of its own, early TM = TM plus its own. Landscape SE of the season-
    mean NDVI trend 0.00430 -> 0.00431 Kilpisjarvi, 0.00349 -> 0.00341 Pizol, 0.00773 -> 0.00846 Svalbard, 0.00619 -> 0.00626
    Kilimanjaro.
  - `kinos_year_shift()`: 0 in the north, 1 where the growing season starts after kinos' year has begun; `kinos_year` in
    years.csv joins the yearly tables of the two packages.
- Run of all three packages as a test (2026-12-30, branch `three-package-test`, version 0.0.7; the maintainer agreed to the test and
  to moving these notes out of `CLAUDE.md`):
  - `tests/testthat/test-three-packages.R` runs the text of `inst/scripts/run_full_site.R` in an R session of its own, with other
    settings, on a synthetic site of 28 x 28 pixels and 189 images (2004-2019). snowman classifies the simulated images with its bundled
    models; it gets 99.9 % of the snow and of the bare ground right. The focal windows of its predictors need at least 26 pixels. kinos
    gets weather from rasters (`get_weather(source = "rasters")`), 150 pixels and a small model: melt-out bias +1.9 days,
    r 0.89 over pixels and years, trend -5.7 (true -5.9) days per decade. ruska: springs r 0.98 with the simulated ones. 7.6 minutes on two cores.
  - What the first runs brought to light: `fit_trends()` with a pilot row without observations (`trend_block()` gave the 24 trend
    layers instead of the 11 pilot columns); `climate_response()` with weather without humidity; kinos: `map_snow()` when a
    metric has no values in some years, and `run_kinos()` stopped at `climate_controls()` with fewer than 15 image
    years, as at every Sentinel-2 landscape; snowman: forked workers hung after LightGBM had run in the main process.
  - `simulate_landsat_site(terrain = list(dem = <matrix>))` filled the buffer around the matrix with its mean: a site that falls from 900
    to 400 m had a wall of 250 m at its low edge, and a third of it lay in its shadow all year (near infrared 0.02). The edge
    heights now go on.
