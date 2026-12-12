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
