# ruska 0.0.7 (2026-12-30)

* **A test of the whole workflow** (`tests/testthat/test-three-packages.R`): it makes a small synthetic area with known snow and
  seasons and runs `inst/scripts/run_full_site.R` on it, from snowman's classification through kinos to the joint report. All
  steps have to finish, and the snow, the melt-out dates with their trend and the early and late springs have to be the simulated ones.
  It needs snowman 0.4.0 and kinos 0.0.0.9008 or later and takes about seven minutes on two cores.
* `fit_trends()` stopped with "number of columns of matrices must match" when one of the rows used to estimate the prior widths had
  no usable observation, such as a row of open water.
* `climate_response()` works with weather without humidity, as kinos has it from daily rasters. It stopped with "need at
  least two non-NA values to interpolate".
* `simulate_landsat_site()`: around an elevation matrix the heights of its edges go on. The surroundings had been filled with the mean
  height, which stood as a wall next to low edges and shaded them.
* The notes on the development are now in `dev/history.md`. `CLAUDE.md` holds only what has to be known to work on the package.

# ruska 0.0.6 (2026-12-30)

* **`event_trends()` counts the whole effect of a browning event.** Up to now a pixel counted as recovered once three
  quarters of its loss were back, and the rest went to the background trend. In a long record this rest is most of the
  effect: an event in the middle hardly bends a linear trend, but a lasting step there does. Now all years from the first
  drop on are compared with the course that the pixel would have had without the event: that of its cluster's
  undisturbed pixels, plus its own level and slope from before. The drop, the regrowth and the loss that stays all
  count for the event; the new layer `legacy` shows what has stayed.
  - Kilpisjarvi, NDVI 1984-2026: the events lower the landscape's trend from +0.0056 to +0.0043 per decade (-0.0013 +- 0.0002;
    before: -0.0002 +- 0.0006), mostly through the birch hit in 2004-05.
  - Checked with known events: planted in 3000 real pixel series of nine kinds they are found without bias (at most
    0.0002 per decade; before up to 0.010), and the standard errors hold. On six synthetic sites 91-101 % of the effect is
    found (before 56-109 %).
  - The function is simpler: the argument `recovered` is gone, `max_after` only says which years after a drop do not
    inform a pixel's slope, and `n_lasting` / `share_px_lasting` are replaced by `legacy` / `share_px_legacy`.
  - Bad years of the whole landscape (`source = "anomaly"`) have no undisturbed pixels to compare with. The call now gives
    a message and no result. In `run_full_site.R` it had overwritten the result for the local events; it is no longer made.
* `climate_response()`: the standard error of the trend that the weather does not explain allows for runs of good and
  bad years, as the errors of all other trends do. In simulated pixels with the autocorrelation of Kilpisjarvi's
  season-mean NDVI (0.37) its 95 % intervals held the truth in 87 %, now in 95 %. At Kilpisjarvi the share of pixels with
  a significant unexplained trend falls from 6.8 to 1.5 % (season mean) and from 9.9 to 0.3 % (peak).
* `read_kinos()`: ground whose snow survives every summer stays without a melt-out date. With the change in 0.0.5 it was
  taken for a forest that kinos leaves out, and got melt-out dates from the ground around it.
* `fit_trends()`: the offset of Landsat 5 rests on that of Landsat 7, so the two share an error. The standard errors of
  the landscape's level trends take this into account (Svalbard +9 %, three other sites within 2 %).
* `snow_scd_change()` matches kinos' years with the season-years by date. South of the equator it had used the winter of
  the year before. The yearly table `years.csv` has a new column `kinos_year` for joining it with kinos' yearly tables.

# ruska 0.0.5 (2026-12-30)

* `climate_response()` permutes the climate years in blocks of consecutive years (`perm_block`, default 4) for its
  permutation p. Greenness and weather both come in runs of years, so single years are not exchangeable: without any
  climate signal and with a lag-1 autocorrelation of 0.5 in both, single-year permutations gave p <= 0.06 in 15 % of
  simulated cases, blocks of four in 6 %. The p values of earlier runs are somewhat too small where the years are
  autocorrelated (NDVI levels at Kilpisjarvi: 0.35).
* `read_kinos()` reads a melt-out of 366 or more (kinos' code for snow that survived the summer) as no melt-out. It
  was taken as a melt-out in early autumn of the next season.
* `snow_land()` is no longer exported (an internal helper that a misplaced tag had exported).
* Two unused internal functions removed.

# ruska 0.0.4 (2026-12-29)

* `report_results()` shows the tables and the figure of kinos' `snow_drivers()`: which properties of the landscape go with
  more or less change in melt-out, snow cover and snow onset. It still read the table of `change_controls()`, which
  kinos no longer writes, and left this part out without a word. Sites made with an older kinos keep the old table.
* `report_results()` works at sites where kinos leaves out melt-out and snow onset because the snow comes and goes
  (tropical mountains): it stopped with an error there. The report says what is left out and why, and the checks of
  melt-out are not applied.

# ruska 0.0.3 (2026-12-29)

* **snowman checks the geolocation.** Where `snowman::locate_landsat()` of version 0.3.0 or later has checked the
  scenes, `build_cube()` takes its result over from the scene table instead of comparing the images again. All
  scenes that snowman has kept are used. ruska's own `geometry_check()` stays for sites made with older versions
  of snowman and for Sentinel-2, and on request (`geometry_check(source = "images")`).
* **The offsets of a few metres between the sensors** stay part of the sensor correction. `geometry_vectors()`
  now takes them from snowman, which is more exact: it found known shifts of real scenes to 0.010-0.015 pixels
  (0.3-0.5 m), ruska's own estimate to 0.03-0.11 pixels, and at most sites only 70-90 % of the shift. Scenes with
  little snow are used, because under snow the pattern is mostly the shading of the terrain, which moves with the
  sun. The new table `sensor_positions.csv` and the results report show the offsets in metres, and
  `sensor_offsets()` warns when it has none to correct for.
* **Existing sites**: run `snowman::locate_landsat()` and `snowman::classify_landsat()` again, then ruska from
  `build_cube()` on. The cube is rebuilt by itself where images have changed, and also where it holds whole-pixel
  shifts of ruska's own check, which snowman now makes in the images.

# ruska 0.0.2 (2026-12-24)

Results of a review of the methods and the code, together with snowman and kinos. The tests behind each
change are in `dev/history.md` (entry of 2026-12-24).

## Changes that alter results: rerun existing Landsat sites

* **Input from snowman.** Quality flags that Landsat never issues (averages of two mosaicked scenes, made
  by snowman before 2026-12-24) are no longer read as cloud, snow or water: the screening judges those
  pixels. Run `snowman::repair_landsat_qa()` and classify the TM and ETM+ scenes again first; the cube is
  then rebuilt by itself.
* **Autumn and spring shifts of the landscape.** `cluster_priors()` now takes them from the objective
  itself, evaluated over a grid of shifts, once its passes have settled. The passes alone could end at
  different autumn shifts for the same year, depending on the pixels used or the starting values (at
  Kilpisjarvi by 5 days on average and by 21 days in 2019). On synthetic sites the yearly errors fell from
  2.7 to 2.1 days in spring and from 2.2 to 1.9 days in autumn. Every shift has a standard error
  (`priors$shift_se`; `spring_shift_se` and `autumn_shift_se` in `years.csv`). A shift known to worse than
  7 days (`max_shift_se`; or than the years really differ, where that is more) counts as undetermined and
  does not enter the timing trends: at Kilpisjarvi 12 of 26 autumns and 1 of 29 springs. In the Alps
  (Pizol) almost all autumns are well determined.
* **Years with an unknown shift** take the value of a line through the known years. The slope of this line, and
  the timing trends of `fit_trends()`, now have a weak prior: a change of 20 days over the whole record
  (`timing_sd`). A few recent years could carry the line far back before: at Svalbard the autumns of the 1980s
  came out 45 days early, and the greenness levels of those years had to make up for it. On six synthetic
  sites with Svalbard's image dates the error of the season-mean trend fell from 0.016 to 0.011 NDVI per
  decade.
* **Sensor correction with little overlap.** How a sensor's offset depends on greenness and season is taken
  from the site only where the sensor shares at least three years with the others, as the offset itself
  already was; elsewhere from the global prior. Before, a single shared scene could set these terms (on one of
  the six synthetic sites this moved the trends by 0.01-0.02 NDVI per decade).
* **Browning events.** `annual_drops()` judges a year by the pixel's level in the years before it. Before,
  it used the smooth path through all years, which follows a drop that lasts, so only drops with a quick
  recovery were found. The table also has the events that began in each year (`n_new`, `area_new_ha`) and
  the rises by the same rule (`n_rise`, `share_rise`), which show the rate of false alarms.
* **Recovery and event trends.** `recovery()` follows events across years without data and gives the share
  of the recovery that chance alone would show (`rec_noise`). `event_trends()` counts the step of a drop
  that is not regained to the events' effect; before, the background trend absorbed it.
* **Errors of trends.** Good and bad years come in runs. The standard errors of `fit_trends()`,
  `sen_trends()` and `event_trends()` now allow for the correlation of neighbouring years, estimated per
  site and index.
* **Drivers.** The bands and p values of `greening_drivers()` come from spatial blocks. Bands for
  independent pixels held the true effect in 17-37 % of simulated cases, the new ones in 83-91 %.
* **Diagnostics.** `trend_diagnostics()` and `aspect_diagnostics()` now judge the same sensor correction as
  the one the models apply.

## Smaller changes

* `report_results()` also writes its checks as `quality_flags.csv`, which `collect_summaries()` binds over
  sites.
* `run_full_site.R` repairs the quality flags and can run kinos (`run_kinos_too`).
* `extract_points()` finds the metrics of static pixels again.
