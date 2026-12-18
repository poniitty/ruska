# MODIS bridge for the Landsat sensor offsets (high-Arctic sites)

Above about 72 degrees Landsat 7 stopped acquiring after 2014 (in the 988-area pair set every ETM+ - OLI
pair above 72 N is from 2013-2014), so the ETM+ - OLI offset of a high-Arctic site rests on the global
pair prior and a few regional pairs. MODIS observed continuously from 2000 (Terra) and 2002 (Aqua), so
every Landsat scene can be compared with MODIS of the same day; the difference of two sensors' mean
"Landsat - MODIS" is their offset at that site, with the scene as the unit of replication. TM is bridged
too for 2000-2011.

* `modis_extract.R` (Roihu, needs the network): MCD43A4 NBAR (and optionally MOD09GA / MYD09GA) chips over
  a snowman site on its Landsat dates plus every 8th day of June-September (for a MODIS-only trend of the
  site). One `<site>_modis.rds` per site, a few MB.
* In ruska (package functions, since 2026-12-18): `modis_check(cube, "<site>_modis.rds")` compares every Landsat
  scene with MODIS of the same day over the 500 m cells, with the cube's full harmonisation averaged over the same
  pixels, and gives residual offsets per sensor (bridge - harmonisation), the trend of harmonised Landsat - MODIS
  and the MODIS-only landscape trend (modis_check.rds; `site_report()` shows it). `apply_modis_offsets(cube)`
  optionally adds the residuals to sensors.rds as evidence (by precision; then rerun the priors and trends).
* `modis_bridge.R`, `bridge_check.R`, `run_bridge.R`: the first script versions of the same (kept for reference).
  Extraction will move to snowman.

## Roihu

```r
source("modis_extract.R")
diagnose_modis()        # prints the asset names of one item of each collection and reads one chip
run_modis_sites(base = "/path/to/snowman/sites", sites = c("Svalbard", "Bylot", "Toolik", "Kilpisjarvi"),
                out_dir = "modis_bridge", products = "nbar", workers = 8)
```

About 1 h per site in the first run (12 files per date, 1000-1500 dates, 8 workers, all months). Now 7 files per
date (5 bands, quality of red and NIR), May-October only (`months`; southern sites: change it and
`regular_months`), fewer HTTP requests per file and 16 workers by default (the reads wait on the network, not the
CPU): expected roughly 10-20 min per site.

Resumable (a finished site is skipped, a site in progress continues from its .part.rds). If
`diagnose_modis()` shows other asset names than `Nadir_Reflectance_Band1` / `BRDF_Albedo_Band_Mandatory_Quality_Band1`
(NBAR) or `sur_refl_b01_1`, `state_1km_1`, `SensorZenith_1` (daily), change `me_nbar_assets()` /
`me_daily_band()` / `me_daily_extra` at the top of the script. For southern-hemisphere sites set
`regular_months` (default 6:9).

## Synthetic check (here)

On the Svalbard subset with MODIS made from the cube itself (all-pixel means; NIR scaled per sensor) the
bridge recovered ETM+ -0.0227 vs -0.0238 expected and TM -0.0387 vs -0.0401 (scene SE 0.001).
