# Global sensor-pair sample for the Landsat harmonisation prior

Near-coincident scene pairs of different Landsat sensors (TM, ETM+, ETM+ after its 2020 drift, OLI on
Landsat 8 and 9) at sampled points worldwide, read directly from the Microsoft Planetary Computer
(Collection 2 Level-2). Only the scenes of candidate pairs are read, and only a small chip (5 x 5 km) of
each. The output has the structure of `../pair_extract.R`, so `../pair_analyse.R` runs on it unchanged.

## Order of use (interactive R on Roihu / Puhti)

```r
source("inst/scripts/pairs/pair_sample.R")

# 0. Check access first: times each request type on one point and shows what fails
diagnose_pair_access()

# 1. Points: random land points, characterised by ESA WorldCover class, Copernicus elevation and the number
#    of WRS paths covering them; 200 selected (60 % target domain = open natural land above a rough
#    treeline or poleward of 60 degrees, 40 % elsewhere), spread evenly over |latitude| bands. Points
#    covered by only one path are dropped (no near-coincident pairs of different sensors there). The
#    candidates are written to the csv as they are characterised: stop and rerun at will.
pts <- sample_pair_points(n = 200, file = "pair_points_candidates.csv", workers = 4)
write.csv(pts, "pair_points.csv", row.names = FALSE)

# 2-5. Pairs per point: catalogue search, pair candidates <= 3 days apart, chips of the candidate scenes
#      (bands, QA_PIXEL / QA_RADSAT, atmospheric QA), Copernicus DEM terrain; one <point_id>.rds per
#      point; points already done are skipped.
res <- run_pair_sampling(pts, out_dir = "pairs_global", workers = 4,
                         script = "inst/scripts/pairs/pair_sample.R")

# 6. Analysis as before
source("inst/scripts/pair_analyse.R")
r <- analyse_pairs("pairs_global", workers = 4)
g <- between_areas(r, dir = "pairs_global")
```

## What is stored per point

As `pair_extract.R` (`scenes`, `pairs`, `pix` with `a_` / `b_` band DNs, elevation, slope, aspect),
plus:

- per pixel and scene: `qaer` (OLI `qa_aerosol`, bit flags), `opac` (TM / ETM+ `atmos_opacity`, scale
  0.001), `cqa` (TM / ETM+ `cloud_qa`, bit flags incl. dark dense vegetation), `atran` (atmospheric
  transmittance, scale 1e-4); NA where a sensor has no such asset;
- per pair: sun elevations, `dsun`, `dpath` (view side: path of scene a minus path of b);
- per scene: cloud cover, sun elevation and azimuth, off-nadir angle, tier (from the catalogue).

`file_a` / `file_b` hold acquisition keys (`<satellite>_<path>_<date>`), not file names.

## Notes

- Network access is in `ps_search()`, `ps_read()` and `ps_point_value()` only; GDAL signs the Planetary
  Computer URLs (`/vsicurl?pc_url_signing=yes&pc_collection=...`), as in snowman. Throttled requests are
  retried with growing waits; keep `workers` modest (4) to stay below the rate limits.
- Mountain regions (`mountain_boxes`) feed a second candidate stream (30 % of candidates), used for the
  target domain only: uniform random points almost never fall above the treeline at low latitudes.
- Landsat 5 coverage outside North America is patchy in some regions and years (ground-station
  archives), so TM-ETM+ pairs may be few at many low-latitude points.
- Speed: a remote asset costs ~1.5 s to open, so each scene's assets are read in parallel
  (`options(ps.read_cores = 4)`), QA_PIXEL first and the rest only for pairs with enough clear pixels,
  and the L8-L9 placebo stops at `max_placebo` (15) pairs. Total simultaneous requests = workers x
  read cores; about 24 (6 x 4) is a reasonable start; lower both if the Planetary Computer throttles.
- Point checking fails fast (2 attempts, 2 s wait) and writes each candidate's error into the csv
  (`error`, `seconds` columns); with one worker every candidate prints a progress line. The pair runs
  keep the longer retries (6 attempts), which ride out throttling.
- Tested offline only (local test cubes standing in for the catalogue): the first run on Roihu is the
  test of the network part. Start with a few points, e.g. `run_pair_sampling(pts[1:3, ], ...)`.

## Rerun for SAVI and EVI2 (2026-12-15)

`pair_analyse.R`, `pair_bins.R` and `pair_terrain.R` now also compute SAVI (L = 0.5) and EVI2 (the two-band
EVI, no blue). The global correction for them needs the pair summaries made again from the pixel-level pair
files; nothing has to be downloaded again. In every pair folder (the Allas runs, `pairs_global` and the two
extra runs), with the current scripts:

```r
source("inst/scripts/pair_analyse.R")
r <- analyse_pairs("<folder>", workers = 8)       # pair_cells.rds, pair_area_results.csv (now 5 indices)
source("inst/scripts/pairs/pair_bins.R")
pb <- bin_pairs("<folder>", workers = 8)          # pair_bins.rds (adds d_savi, d_evi2)
# optional, only for the terrain table: source("inst/scripts/pairs/pair_terrain.R"); pair_terrain("<folder>")
```

Then send `pair_cells.rds` and `pair_bins.rds` of each folder. The global model (`fit_global_prior.R`, then
`fit_global_model.R`) picks up every index found in the cells; the low-sun term is fitted for NDVI, SAVI and
EVI2, the high-Arctic hinge for NDVI only until it has been tested for the others. Until then ruska corrects
SAVI and EVI2 with a wide default prior and says so in `sensor_offsets()`.

Done 2026-12-15: the 994-area global model with all five indices (version pairs994-joint-5idx-2026-12-15; NDVI,
NIRv and NDMI unchanged to 1e-5). SAVI / EVI2 ETM+ - OLI at NDVI 0.5 -0.030 / -0.031 (tau 0.0065), TM - OLI -0.042,
low-sun terms fitted, no high-Arctic hinge; held-out-area pair RMSE 0.025 / 0.028 (NDVI 0.030); placebo 0.000.

## How far a site's own pairs move the correction (2026-12-15)

`split_terms.R` splits each area's pairs into halves and measures, per term, the true between-area spread
(covariance of the halves' estimates) and the noise of one pair (their difference). Landsat 8 - 9 gives zero
spread for every term, so the estimator is sound. Real sensor combinations differ between areas in their offset
and also in the greenness slope, curvature and season shape; but one pair is noisy, so a site with 20-40 pairs
moves the offset by ~85 % of its own estimate and the shape terms by ~40-65 %. The table is
`inst/extdata/sensor_local_terms.csv`; `pair_offsets()` uses it. Predicting the other half of each area's pairs,
this beat the global model, offset-only updating and the raw local fit for all five indices and three sensor
combinations, and equalled the global model in the placebo. Haze and illumination terms stay global.

## Evening Landsat 8 / 9 pairs (2026-12-17)

Above ~74 N Landsat 8 and 9 also image in the evening (other paths, sun lower and from the west-northwest); ruska
treats these as their own sensor class "OLIe". To build a global prior for its offset, `sample_point(evening = TRUE)`
classes each area's off-nominal OLI acquisitions as "OLIe" (`evening_class()`: > 3 h of local solar time from the
area's median OLI acquisition, >= 5 of them) and `combos` / `months` restrict the pairs. `evening_areas.csv` lists the
64 areas of the global pair set above 74 N (44 Allas, 20 Planetary Computer; coordinates of the area centres). On Roihu:

```r
source("inst/scripts/pairs/pair_sample.R")
pts <- read.csv("inst/scripts/pairs/evening_areas.csv")
res <- run_pair_sampling(pts, out_dir = "pairs_evening", workers = 6,
                         evening = TRUE, combos = c("OLI8-OLIe", "OLI9-OLIe", "OLI8-OLI9"), months = 6:9,
                         max_pairs = 30, max_placebo = 15, max_days = 3)
table(res$status)
```

Each area writes pairs_evening/<area>.rds (same structure as before; scenes have `solar_hour`, classes OLI8 / OLI9 /
OLIe). Areas without evening scenes return "no evening scenes". Send the folder (or a zip of the .rds files).
