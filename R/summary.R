# Summary folder, provenance, README files, migration of old runs and collection over sites (2026-12-21).
# See R/paths.R for the layout.

# Internal: the files of the cube folder that describe how the results were made (scene lists, screening,
# clusters, priors, sensor corrections, smoothing, pixel-fit settings; ~1 MB in all, independent of the
# site's size): copied to summary/provenance/ by site_report() and before clean_ruska() removes the cube
provenance_files <- function() {
  c("cube.rds", "scenes.csv", "screen_scenes.csv", "screen.rds", "geometry.csv", "clusters.rds", "priors.rds",
    "sensors.rds", "smoothing.rds", "diagnosis.rds", "pixelfit.rds", "modis_check.rds", "codes.rds")
}

# Internal: copy the provenance files to summary/provenance/ (only those newer than the copies)
save_provenance <- function(cube) {
  cube <- open_cube(cube)
  src <- file.path(cube$dir, provenance_files())
  src <- src[file.exists(src)]
  if (!length(src)) return(invisible(character(0)))
  dst <- file.path(ruska_dirs(cube)$provenance, basename(src))
  dir.create(dirname(dst[1]), recursive = TRUE, showWarnings = FALSE)
  newer <- !file.exists(dst) | file.mtime(src) > file.mtime(dst)
  if (any(newer)) file.copy(src[newer], dst[newer], overwrite = TRUE, copy.date = TRUE)
  invisible(dst)
}

# Internal: the summary tables of a site from a site_report() object and the files that exist
write_site_summary <- function(cube, rep) {
  dd <- ruska_dirs(cube)
  site <- cube$meta$site_name
  so_full <- if (file.exists(file.path(cube$dir, "sensors.rds"))) readRDS(file.path(cube$dir, "sensors.rds"))
  so <- if (is.data.frame(so_full$coef)) so_full$coef
  pr <- if (file.exists(file.path(cube$dir, "priors.rds"))) readRDS(file.path(cube$dir, "priors.rds"))
  # site.csv: one row of key facts (bound over sites by collect_summaries())
  ctr <- tryCatch({
    e <- cube$meta$extent
    v <- terra::vect(cbind(mean(e[1:2]), mean(e[3:4])), crs = cube$meta$crs)
    terra::geom(terra::project(v, "EPSG:4326"))[1, c("x", "y")]
  }, error = function(e) c(x = NA, y = NA))
  sens <- rep$site$sensors
  cls <- rep$classes
  sh <- function(name) if (!is.null(cls)) cls$share[cls$name == name] else NA
  prior_version <- if (!is.null(so_full$priors$version)) paste(unique(so_full$priors$version), collapse = ";") else NA
  row <- data.frame(
    platform = if (is.null(cube$meta$platform)) "sentinel2" else cube$meta$platform,
    lon = round(ctr[["x"]], 5), lat = round(ctr[["y"]], 5),
    rows = cube$meta$nrow, cols = cube$meta$ncol, resolution = cube$meta$res[1],
    epsg = tryCatch(terra::crs(terra::rast(crs = cube$meta$crs), describe = TRUE)$code, error = function(e) NA),
    scenes = rep$site$scenes, first_date = format(rep$site$dates[1]), last_date = format(rep$site$dates[2]),
    sensors = if (length(sens)) paste(paste0(names(sens), ":", as.vector(sens)), collapse = ";") else NA,
    season_start_doy = if (!is.null(rep$site$season)) rep$site$season$start_doy else NA,
    window_start_doy = if (!is.null(rep$site$season)) rep$site$season$window_doy[1] else NA,
    window_end_doy = if (!is.null(rep$site$season)) rep$site$season$window_doy[2] else NA,
    unobserved_days = if (!is.null(rep$site$season)) rep$site$season$gap_days else NA,
    masked_share = if (is.null(rep$site$water_share)) NA else rep$site$water_share,
    built_share = if (is.null(rep$site$built_share)) NA else rep$site$built_share,
    field_share = if (is.null(rep$site$field_share)) NA else rep$site$field_share,
    static_share = sh("static"), weak_share = sh("weak season"), flexible_share = sh("flexible"),
    whole_scene_flag_share = if (is.null(rep$site$whole_scene_share)) NA else rep$site$whole_scene_share,
    pass_masks = if (!is.null(rep$screening)) rep$screening[["pass_masks"]] else NA,
    kept_of_passed = if (!is.null(rep$screening)) rep$screening[["kept_of_passed"]] else NA,
    clusters = if (!is.null(pr)) pr$n_clusters else NA,
    priors_converged = if (!is.null(pr$converged)) isTRUE(pr$converged) else NA,
    priors_passes = if (!is.null(pr$passes)) pr$passes else NA,
    sensor_prior_version = prior_version,
    warnings = length(rep$warnings),
    ruska_version = as.character(utils::packageVersion("ruska")),
    created = format(Sys.time(), "%Y-%m-%d %H:%M"), stringsAsFactors = FALSE)
  write_summary_csv(cube, row, "site.csv")
  writeLines(to_json(c(list(site = site, created = format(Sys.time()), ruska_version = row$ruska_version,
                            folders = list(results = basename(dd$results), summary = basename(dd$summary))),
                       rep$site[setdiff(names(rep$site), "dir")],
                       list(screening = as.list(rep$screening), sensor_prior_version = prior_version,
                            warnings = as.list(rep$warnings)))),
             out_path(cube, "site.json", "summary"))
  write_summary_csv(cube, rep$years, "years.csv")
  write_summary_csv(cube, rep$clusters, "clusters.csv")
  write_summary_csv(cube, rep$classes, "classes.csv")
  write_summary_csv(cube, rep$shifts, "shifts.csv")
  write_summary_csv(cube, rep$convergence, "convergence.csv", "diagnostics")
  sm <- file.path(cube$dir, "screen_summary.rds")
  if (file.exists(sm)) {
    ss <- readRDS(sm)$by_month
    write_summary_csv(cube, data.frame(month = rownames(ss), unclass(ss), check.names = FALSE), "screening_by_month.csv",
                      "diagnostics")
  }
  write_summary_csv(cube, rep$haze, "haze_episodes.csv", "diagnostics")
  if (!is.null(rep$modis$offsets)) write_summary_csv(cube, rep$modis$offsets, "modis_offsets.csv", "diagnostics")
  writeLines(if (length(rep$warnings)) rep$warnings else "(none)", out_path(cube, "warnings.txt", "summary"))
  # the sensor correction used (Landsat)
  if (!is.null(so)) {
    keep <- intersect(c("var", "sensor", "reference", "offset", "offset_sd", "slope", "curv", "shape1", "shape2",
                        "offset_source", "n_pairs", "pair_offset", "pair_offset_se", "prior_offset", "prior_sd",
                        "prior_z", "data_share", "shared_years", "lowsun", "cillum", "cdark", "haze"), names(so))
    tab <- so[, keep, drop = FALSE]
    tab$prior_version <- prior_version
    write_summary_csv(cube, tab, "sensor_offsets.csv")
  }
  if (!is.null(so_full$sharp)) write_summary_csv(cube, so_full$sharp, "sensor_sharpness.csv")
  if (!is.null(so_full$geom)) write_summary_csv(cube, sensor_positions(so_full$geom, cube$meta$res), "sensor_positions.csv")
  # landscape trends (rewritten from trends.rds, so that runs before this layout get them too)
  tf <- ruska_file(cube, "trends.rds")
  if (file.exists(tf)) {
    tr <- readRDS(tf)
    if (!is.null(tr$landscape)) {
      lt <- tr$landscape
      per <- trend_period_of(tr)
      lt$period_start <- per[1]
      lt$period_end <- per[2]
      write_summary_csv(cube, lt, "landscape_trends.csv")
    }
    if (!is.null(tr$timing_support)) write_summary_csv(cube, timing_support_table(tr$timing_support), "timing_support.csv")
  }
  save_provenance(cube)
  write_readmes(cube)
  invisible(dd$summary)
}

# Internal: README.txt of results/ and summary/, for whoever opens the folders years later
write_readmes <- function(cube) {
  dd <- ruska_dirs(cube)
  site <- cube$meta$site_name
  hdr <- c(paste0("ruska outputs of site ", site, " (ruska ", utils::packageVersion("ruska"), ", ",
                  format(Sys.Date()), ")."),
           "Per-pixel GeoTIFFs share the grid of the cube; layer names say what each layer is.", "")
  res <- c(hdr,
    "metrics_<index>.tif      per season-year and typical metrics (mean, peak, timing, colour) [Sentinel-2]",
    "uncertainty_<index>.tif  their standard errors from posterior draws",
    "support.tif              kept observations per pixel and season-year (read with every anomaly)",
    "drops.tif, events.tif    abrupt drops (defoliation, frost) and NDMI steps (fire, harvest)",
    "drops_<source>_<index>.tif  annual_drops(): per season-year the significant drop (index units), 0 none",
    "recovery_<index>.tif     recovery(): size, resistance and recovery of the drop events",
    "event_trends_<index>.tif event_trends(): trend = background + effect of the drop events",
    "climate_<variable>.tif   climate_response(): sensitivities, climate-expected and unexplained trends",
    "trend_<index>.tif        trends per decade with SEs, typical values at the reference year [Landsat]",
    "trends.rds               settings, prior widths, cluster trends, landscape trend table",
    "relchange_<index>.tif    relative change within the landscape: periods, changes, breaks, episodes",
    "relchange_<index>_years.tif  the same per season-year (large; removable with clean_ruska(what = \"yearly\"))",
    "relchange.rds            settings and per-year step shares of relative change",
    "sen_<index>.tif          Theil-Sen trends of yearly metrics; sen_melt.tif of the melt-out day",
    "snow.tif                 melt-out and snow-on days per season-year",
    "typical_features.tif     typical curves and metrics (predictors for vegetation models)",
    "colour.tif               autumn colour balance (red / yellow) per season-year",
    "cluster.tif, class.tif   clusters of similar pixels; classes 0 water, 1 static, 2 weak, 3 seasonal, 4 flexible",
    "water.tif                water share and masks: water and shores, built-up land and fields (left out)",
    "predictors.tif           environmental predictors (topography, wetness, water, land cover, snow, treeline)",
    "treeline.tif             elevation above the treeline (m) and tundra above it",
    "sensitivity/             side runs (a suffix in the name): removable with clean_ruska(what = \"sensitivity\")")
  sm <- c(hdr,
    "Every CSV has a 'site' column: collect_summaries() binds them over sites.",
    "site.csv, site.json      key facts: grid, scenes, sensors, season window, shares, versions",
    "years.csv                per season-year: scenes, support, landscape shifts and levels, anomalies, SEs",
    "landscape_trends.csv     landscape trend per index and metric, SE incl. shared errors and sensor offsets",
    "timing_support.csv       determined landscape timing in the first / second half of the trend period",
    "sensor_offsets.csv       the sensor harmonisation used (offsets vs OLI, sources, prior version)",
    "sensor_sharpness.csv     the sharpness coefficients of the sensors",
    "sensor_positions.csv     the position of the sensors' images relative to Landsat 8-9 (metres)",
    "clusters.csv, classes.csv, shifts.csv, colour_summary.csv, trend_sensitivity_*.csv",
    "warnings.txt             the report's plain-language warnings",
    "treeline.csv             the elevational treeline; treeline_profile_* / treeline_tests_*: greening across it",
    "drivers/                 greening_drivers(): model fit, variable importance and response shapes",
    "drop_area_<source>_<index>.csv  annual_drops(): area and share of significant drops per season-year",
    "recovery_*.csv, event_trends_*.csv, climate_*.csv  recovery, events' part in the trends, weather sensitivity",
    "diagnostics/             trend, aspect, relative-change and MODIS diagnostics, convergence, haze",
    "figures/                 report plots",
    "provenance/              scene tables, screening, clusters, priors and sensor corrections as used",
    "                         (R objects: readRDS())")
  if (dir.exists(dd$results)) writeLines(res, file.path(dd$results, "README.txt"))
  if (dir.exists(dd$summary)) writeLines(sm, file.path(dd$summary, "README.txt"))
  invisible(NULL)
}

#' Move the outputs of an older run into the results and summary folders
#'
#' Versions before 2026-12-21 wrote everything into the cube folder. `organise_outputs()` moves the
#' products to `results/` (side runs with a suffix to `results/sensitivity/`), the tables, `diagnostics/`
#' and `report/` to `summary/`, and splits each `relchange_<index>.tif` into the period / change layers
#' and the per-year layers (`relchange_<index>_years.tif`). Readers find old files in the cube folder
#' anyway, so this is needed only to clean up or archive an old run. Run [site_report()] afterwards to
#' write the summary tables.
#'
#' @param cube A cube (or its directory).
#' @param dry_run If `TRUE` (default), only lists the moves.
#' @return A table of the moves (`from`, `to`), invisibly.
#' @examples
#' \dontrun{
#' organise_outputs(cube)                    # dry run: what would move
#' organise_outputs(cube, dry_run = FALSE)
#' }
#' @export
organise_outputs <- function(cube, dry_run = TRUE) {
  cube <- open_cube(cube)
  d <- cube$dir
  dd <- ruska_dirs(cube)
  fl <- list.files(d)
  ix <- "[a-z0-9]+"
  to <- character(0)
  add <- function(files, where) to[files] <<- file.path(dd[[where]], files)
  add(grep(paste0("^(metrics|uncertainty|sen)_", ix, "\\.tif$|^(support|drops|events|snow|colour|typical_features|",
                  "cluster|class|water|sen_melt)\\.tif$|^(trends|relchange)\\.rds$|^(trend|relchange)_", ix, "\\.tif$"),
           fl, value = TRUE), "results")
  add(grep(paste0("^(trend|relchange)_", ix, "_.+\\.tif$|^(trends|relchange)_.+\\.rds$"), fl, value = TRUE), "sensitivity")
  add(grep("^(colour_summary|trend_sensitivity_.*)\\.csv$", fl, value = TRUE), "summary")
  for (sub_dir in c("diagnostics", "report")) {
    sf <- list.files(file.path(d, sub_dir))
    if (length(sf)) to[file.path(sub_dir, sf)] <- file.path(dd[[if (sub_dir == "report") "figures" else "diagnostics"]], sf)
  }
  # relchange rasters that still hold their per-year layers are split, not moved
  rc <- grepl("^relchange_.*\\.tif$", names(to)) & !grepl("_years\\.tif$", names(to))
  moves <- data.frame(from = file.path(d, names(to)), to = unname(to), split = rc, stringsAsFactors = FALSE)
  if (!nrow(moves)) {
    message(cube$meta$site_name, ": nothing to move")
    return(invisible(moves))
  }
  mb <- sum(file.size(moves$from), na.rm = TRUE) / 1e6
  if (dry_run) {
    message(sprintf("%s: %d file(s), %.0f MB would move to %s and %s (%d relative-change file(s) split; dry_run = FALSE moves them)",
                    cube$meta$site_name, nrow(moves), mb, dd$results, dd$summary, sum(moves$split)))
    return(invisible(moves))
  }
  for (i in seq_len(nrow(moves))) {
    dir.create(dirname(moves$to[i]), recursive = TRUE, showWarnings = FALSE)
    if (moves$split[i]) {
      r <- terra::rast(moves$from[i])
      v <- sub("^relchange_", "", sub("\\.tif$", "", basename(moves$from[i])))
      nm <- names(r)
      yr <- grepl(relchange_year_pattern(), nm)
      for (part in c("main", "years")) {
        cols <- if (part == "main") which(!yr) else which(yr)
        if (!length(cols)) next
        f <- file.path(dirname(moves$to[i]), paste0("relchange_", v, if (part == "years") "_years", ".tif"))
        terra::writeRaster(r[[cols]], f, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
      }
      rm(r)
      unlink(c(moves$from[i], paste0(moves$from[i], ".aux.xml")))
    } else {
      ok <- file.rename(moves$from[i], moves$to[i])
      if (!ok && file.copy(moves$from[i], moves$to[i], overwrite = TRUE, copy.date = TRUE)) unlink(moves$from[i])
      if (file.exists(paste0(moves$from[i], ".aux.xml"))) unlink(paste0(moves$from[i], ".aux.xml"))
    }
  }
  for (sub_dir in c("diagnostics", "report")) {
    p <- file.path(d, sub_dir)
    if (dir.exists(p) && !length(list.files(p, all.files = TRUE, no.. = TRUE))) unlink(p, recursive = TRUE)
  }
  write_readmes(cube)
  message(sprintf("%s: moved %d file(s), %.0f MB (%d relative-change file(s) split); run site_report() for the summary tables",
                  cube$meta$site_name, nrow(moves), mb, sum(moves$split)))
  invisible(moves)
}

#' Collect the summary tables of many sites
#'
#' Reads the CSV tables of the `summary/` folders of many sites (written by [site_report()],
#' [fit_trends()], [sensor_offsets()] via the report, [trend_diagnostics()] and others) and binds each kind
#' over the sites, so that e.g. the landscape trends of hundreds of areas become one table.
#'
#' @param paths Summary folders, cube folders or `ruska` folders of the sites (e.g.
#'   `Sys.glob(file.path(base_dir, "*", "ruska", "summary"))`).
#' @param tables Names of the tables to read (e.g. `c("site", "landscape_trends")`; tables in subfolders
#'   as `"diagnostics/trend_eras_ndvi"`); default all.
#' @return A named list of data frames, one per table, each with a `site` column; `quality_flags` holds the
#'   checks of [report_results()] (status ok, check, fail or info per site and check), with which sites can be
#'   left out or weighted by rule.
#' @examples
#' \dontrun{
#' s <- collect_summaries(Sys.glob("/scratch/project/LS/*/ruska/summary"), c("site", "landscape_trends"))
#' subset(s$landscape_trends, var == "ndvi" & metric == "mean")
#' }
#' @export
collect_summaries <- function(paths, tables = NULL) {
  sdirs <- vapply(paths, function(p) {
    if (file.exists(file.path(p, "site.csv")) || basename(p) == "summary" || grepl("^summary", basename(p))) return(p)
    if (file.exists(file.path(p, "cube", "cube.rds"))) return(ruska_dirs(file.path(p, "cube"))$summary)
    ruska_dirs(p)$summary
  }, "")
  sdirs <- sdirs[dir.exists(sdirs)]
  if (!length(sdirs)) stop("No summary folders found", call. = FALSE)
  rel <- lapply(sdirs, function(d) {
    f <- list.files(d, "\\.csv$", recursive = TRUE)
    f[!grepl("^provenance/", f)]
  })
  names_all <- sort(unique(sub("\\.csv$", "", unlist(rel))))
  if (!is.null(tables)) names_all <- intersect(names_all, tables)
  out <- lapply(names_all, function(tb) {
    parts <- lapply(seq_along(sdirs), function(i) {
      f <- file.path(sdirs[i], paste0(tb, ".csv"))
      if (!file.exists(f)) return(NULL)
      x <- utils::read.csv(f, stringsAsFactors = FALSE)
      if (!"site" %in% names(x)) {
        sc <- file.path(sdirs[i], "site.csv")
        x$site <- if (file.exists(sc)) utils::read.csv(sc, stringsAsFactors = FALSE)$site[1] else
          basename(dirname(dirname(sdirs[i])))
        x <- x[, c("site", setdiff(names(x), "site"))]
      }
      x
    })
    rbind_fill(parts[!vapply(parts, is.null, logical(1))])
  })
  names(out) <- names_all
  # the quality flags of report_results(), in <site>/report/ (outside the ruska folder)
  qf <- file.path(dirname(dirname(sdirs)), "report", "quality_flags.csv")
  qf <- qf[file.exists(qf)]
  if (length(qf) && (is.null(tables) || "quality_flags" %in% tables))
    out$quality_flags <- rbind_fill(lapply(qf, utils::read.csv, stringsAsFactors = FALSE))
  out
}

# Internal: rbind of data frames with different columns (missing ones NA)
rbind_fill <- function(lst) {
  if (!length(lst)) return(NULL)
  cols <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(x) {
    for (cc in setdiff(cols, names(x))) x[[cc]] <- NA
    x[, cols, drop = FALSE]
  }))
}
