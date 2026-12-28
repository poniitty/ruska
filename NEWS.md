# ruska 0.0.2 (2026-12-24)

Results of a review of the methods and the code, together with snowman and kinos. The tests behind each
change are in `CLAUDE.md` (last entry).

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
