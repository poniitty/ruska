#' Remove data of a site that are no longer needed
#'
#' Nothing in ruska deletes data by itself: when everything that needs the data is done (ruska, but also
#' kinos or other work on the same snowman folder), `clean_ruska()` removes the parts you name. A site
#' has three folders ([ruska_dirs()]): the cube folder (working data), `results/` (per-pixel products) and
#' `summary/` (small tables, figures, diagnostics, provenance). Results and summary are meant to be kept;
#' the cube folder can go once the work is done.
#'
#' What can be removed:
#' * `"intermediate"`: caches and working files that the steps rebuild when they need them (`codes.tif`,
#'   `codes.rds`, `modis_bridge.rds`, `priors_holdout.rds`, `screen_summary.rds`, temporary files).
#' * `"models"`: the stored pixel fits (`pixelfit.rds`, `fit_<index>.tif`). Needed by [pixel_fit()],
#'   [extract_points()] and the haze check of [site_report()]; [fit_pixels()] remakes them.
#' * `"sensitivity"`: side runs with a suffix (`results/sensitivity/`: [fit_trends()] and
#'   [relative_change()] with a `suffix`, [trend_sensitivity()]) and their priors and sensor files in the
#'   cube folder (`priors_<variant>.rds`, `sensors_<variant>.rds`). Their comparison tables
#'   (`summary/trend_sensitivity_*.csv`) are kept.
#' * `"yearly"`: the per season-year layers of relative change (`relchange_<index>_years.tif`, about 90 %
#'   of its size); the period means, changes, breaks and episodes stay in `relchange_<index>.tif`.
#' * `"cube"`: the per-scene stacks (reflectance bands, SCL, snowman probabilities and distances) and the
#'   per-scene screening layers (`screen.tif`, `tblue.tif`, `codes.tif`). This is most of the space. Every
#'   step that reads observations needs them: [cluster_priors()], [fit_pixels()], [fit_trends()],
#'   [relative_change()], [sensor_offsets()], [extract_points()], [modis_check()], [snow_dates()].
#'   [build_cube()] and [screen_cube()] remake them from the snowman files, so they are removed only
#'   while snowman's imagery is still there (or with `force = TRUE`).
#' * `"workspace"`: the whole cube folder (the parts above plus the baselines, priors, sensor corrections
#'   and settings). Afterwards only `results/` and `summary/` remain: maps and tables can be read, nothing
#'   can be refitted without rebuilding the cube. The files that describe how the results were made
#'   (scene tables, screening, clusters, priors, sensor corrections; ~1 MB) are first copied to
#'   `summary/provenance/`. Needs the summary written by [site_report()] and no outputs of earlier
#'   versions left in the cube folder ([organise_outputs()]), and snowman's imagery for a rebuild (or
#'   `force = TRUE`).
#' * `"imagery"`: snowman's raw images (`imagery/*.tif`) whose classification exists. Needed to rebuild
#'   the cube, by kinos (e.g. its geolocation check), by `snowman::calc_predictors()` and a
#'   reclassification. Removed only while the cube's stacks are there (or with `force = TRUE`), so that
#'   one copy of the observations always remains.
#' * `"predictors"`: snowman's predictor rasters (`predictors/`). Needed for a reclassification, for
#'   [cluster_pixels()] with `terrain = TRUE` and for a new `terrain.tif`; removed only once `terrain.tif`
#'   exists in a Landsat cube (or with `force = TRUE`).
#' * `"archive"`: shorthand for `c("workspace", "sensitivity")`: what stays is the permanent record,
#'   `results/` and `summary/`.
#'
#' Sizes, Kilpisjarvi Landsat subset (150 x 150 px, 1076 scenes; scale by the pixels for other sites, a
#' 20 km site has 20 x as many): cube folder ~255 MB (stacks and quality layers 220, screening layers 14,
#' baselines 17), relative change 110 MB in 7 indices (per-year layers ~95), trends 2 MB per index,
#' summary ~1 MB.
#'
#' @param cube A cube (or its directory).
#' @param what One or more of `"intermediate"`, `"models"`, `"sensitivity"`, `"yearly"`, `"cube"`,
#'   `"workspace"`, `"imagery"`, `"predictors"`, `"archive"`.
#' @param dry_run If `TRUE` (default), only lists what would be removed and how much space it takes.
#' @param force Remove the cube or workspace without snowman's imagery or without a summary, the imagery
#'   without the cube's stacks, or the predictors without `terrain.tif`.
#' @return A table of the files (or folders), their part and sizes (MB), invisibly; with
#'   `dry_run = FALSE` they are removed.
#' @examples
#' \dontrun{
#' clean_ruska(cube, c("intermediate", "sensitivity"))                  # what would go, and how much
#' clean_ruska(cube, c("intermediate", "sensitivity"), dry_run = FALSE) # remove it
#' clean_ruska(cube, "archive", dry_run = FALSE)  # keep only results/ and summary/
#' }
#' @export
clean_ruska <- function(cube, what = "intermediate", dry_run = TRUE, force = FALSE) {
  cube <- open_cube(cube)
  opts <- c("intermediate", "models", "sensitivity", "yearly", "cube", "workspace", "imagery", "predictors", "archive")
  bad <- setdiff(what, opts)
  if (length(bad)) stop("Unknown part(s): ", paste(bad, collapse = ", "), ". Choose from ",
                        paste(opts, collapse = ", "), call. = FALSE)
  if ("archive" %in% what) what <- unique(c(setdiff(what, "archive"), "workspace", "sensitivity"))
  d <- cube$dir
  dd <- ruska_dirs(cube)
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  fp <- function(...) file.path(d, ...)
  lf <- function(pattern, dir = d) list.files(dir, pattern = pattern, full.names = TRUE)
  img_exists <- length(list.files(file.path(site_dir, "imagery"), pattern = "\\.tif$")) > 0
  parts <- list()

  if ("intermediate" %in% what) {
    parts$intermediate <- c(fp(c("codes.tif", "codes.rds", "modis_bridge.rds", "priors_holdout.rds", "screen_summary.rds", "tmp_dist")),
                            lf("_shift_tmp\\.tif$"))
  }
  if ("models" %in% what) {
    parts$models <- c(fp("pixelfit.rds"), lf("^fit_[A-Za-z0-9]+\\.tif$"))
  }
  if ("sensitivity" %in% what) {
    # side runs of earlier versions, in the cube folder
    tr <- list.files(d, pattern = "^trends_.+\\.rds$")
    sfx <- sub("^trends(_.+)\\.rds$", "\\1", tr)
    rc <- list.files(d, pattern = "^relchange_.+\\.rds$")
    rsfx <- sub("^relchange(_.+)\\.rds$", "\\1", rc)
    esc <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
    tif_of <- function(prefix, s) unlist(lapply(s, function(x) lf(paste0("^", prefix, "_[A-Za-z0-9]+", esc(x), "(_years)?\\.tif$"))))
    parts$sensitivity <- c(dd$sensitivity, fp(tr), tif_of("trend", sfx), fp(rc), tif_of("relchange", rsfx),
                           lf("^sensors_(global|terrain)\\.rds$"), lf("^priors_(global|terrain)\\.rds$"))
  }
  if ("yearly" %in% what) {
    parts$yearly <- c(lf("^relchange_.+_years\\.tif$", dd$results), lf("^relchange_.+_years\\.tif$", dd$sensitivity))
    old <- lf("^relchange_[A-Za-z0-9]+\\.tif$")
    if (length(old))
      message("Relative-change files of an earlier version in the cube folder hold their per-year layers: ",
              "organise_outputs(cube, dry_run = FALSE) splits them first")
  }
  if (any(c("cube", "workspace") %in% what) && !img_exists && !force)
    stop("snowman's imagery of ", cube$meta$site_name, " is gone, so the cube could not be rebuilt: ",
         "keep it (or force = TRUE)", call. = FALSE)
  if ("cube" %in% what) {
    vars <- cube$meta$variables
    if (is.null(vars)) vars <- c(cube$meta$settings$bands, "SCL", "p_cloud", "p_snow", "p_water", "dist_cloud", "dist_snow")
    parts$cube <- c(fp(paste0(vars, ".tif")), fp(c("screen.tif", "tblue.tif", "codes.tif", "codes.rds")))
  }
  if ("workspace" %in% what) {
    if (!force) {
      left <- suppressMessages(organise_outputs(cube, dry_run = TRUE))
      if (nrow(left))
        stop(nrow(left), " output(s) of an earlier version are still in the cube folder (e.g. ", basename(left$from[1]),
             "): organise_outputs(cube, dry_run = FALSE) moves them to results/ and summary/ first", call. = FALSE)
      if (!file.exists(file.path(dd$summary, "site.csv")))
        stop("No summary yet: run site_report(cube) first, so that the site's tables and provenance are kept ",
             "(or force = TRUE)", call. = FALSE)
    }
    parts$workspace <- d
  }
  if ("imagery" %in% what) {
    stacks <- fp(paste0(c(cube$meta$settings$bands, "SCL"), ".tif"))
    if ((any(c("cube", "workspace") %in% what) || !all(file.exists(stacks))) && !force)
      stop("The cube's stacks would then be the only copy of the observations, and they are ",
           if (any(c("cube", "workspace") %in% what)) "also being removed" else "missing", ": keep the imagery (or force = TRUE)",
           call. = FALSE)
    img <- list.files(file.path(site_dir, "imagery"), pattern = "\\.tif$", full.names = TRUE)
    parts$imagery <- img[file.exists(file.path(site_dir, "classifications", basename(img)))]
  }
  if ("predictors" %in% what) {
    if (identical(cube$meta$platform, "landsat") && !file.exists(fp("terrain.tif")) && !force)
      stop("terrain.tif is made from the DEM in predictors (COPDEM.tif / ALOSDEM.tif): run sensor_offsets() (or terrain_layers()) first ",
           "(or force = TRUE)", call. = FALSE)
    parts$predictors <- file.path(site_dir, "predictors")
  }

  out <- do.call(rbind, lapply(names(parts), function(p) {
    x <- unique(parts[[p]])
    x <- x[file.exists(x)]
    if (!length(x)) return(NULL)
    data.frame(part = p, path = x, stringsAsFactors = FALSE)
  }))
  if (is.null(out)) out <- data.frame(part = character(0), path = character(0), mb = numeric(0))
  out <- out[!duplicated(out$path), , drop = FALSE]
  # the workspace (the whole cube folder) holds the other cube-folder parts: count them once
  if ("workspace" %in% out$part) {
    inside <- out$part != "workspace" & startsWith(normalizePath(out$path, mustWork = FALSE),
                                                    paste0(normalizePath(d), .Platform$file.sep))
    out <- out[!inside, , drop = FALSE]
  }
  if (nrow(out)) {
    out$mb <- round(vapply(out$path, function(p) {
      f <- if (dir.exists(p)) list.files(p, recursive = TRUE, full.names = TRUE, all.files = TRUE) else p
      sum(file.size(f), na.rm = TRUE) / 1e6
    }, numeric(1)), 1)
  }
  rownames(out) <- NULL
  site <- cube$meta$site_name
  if (!nrow(out)) {
    message(site, ": nothing to remove")
    return(invisible(out))
  }
  by_part <- tapply(out$mb, out$part, sum)
  detail <- paste(sprintf("%s %.0f MB", names(by_part), by_part), collapse = ", ")
  if (dry_run) {
    message(sprintf("%s: %d file(s)/folder(s), %.0f MB would be removed (%s; dry_run = FALSE removes them)",
                    site, nrow(out), sum(out$mb), detail))
    return(invisible(out))
  }
  if ("workspace" %in% out$part) save_provenance(cube)
  unlink(out$path, recursive = TRUE)
  message(sprintf("%s: removed %d file(s)/folder(s), %.0f MB (%s)", site, nrow(out), sum(out$mb), detail))
  invisible(out)
}
