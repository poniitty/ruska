#' Remove data of a cube that are no longer needed
#'
#' Nothing in ruska deletes data by itself: when everything that needs the data is done (ruska, but also
#' kinos or other work on the same snowman folder), `clean_ruska()` removes the parts you name.
#'
#' What can be removed:
#' * `"intermediate"`: caches and working files that the steps rebuild when they need them (`codes.tif`,
#'   `codes.rds`, `modis_bridge.rds`, `priors_holdout.rds`, temporary files).
#' * `"models"`: the stored pixel fits (`pixelfit.rds`, `fit_<index>.tif`). Needed by [pixel_fit()],
#'   [extract_points()] and the haze check of [site_report()]; [fit_pixels()] remakes them.
#' * `"sensitivity"`: side runs of [fit_trends()] with a `suffix` (`trends_<suffix>.rds`,
#'   `trend_<index>_<suffix>.tif`), of [relative_change()] with a suffix, and the tables of
#'   [trend_sensitivity()] (`trend_sensitivity_*.csv`, `sensors_global.rds`).
#' * `"cube"`: the per-scene stacks (reflectance bands, SCL, snowman probabilities and distances) and the
#'   per-scene screening layers (`screen.tif`, `tblue.tif`, `codes.tif`). This is most of the space. Every
#'   step that reads observations needs them: [cluster_priors()], [fit_pixels()], [fit_trends()],
#'   [relative_change()], [sensor_offsets()], [extract_points()], [modis_check()], [snow_dates()].
#'   [build_cube()] and [screen_cube()] remake them from the snowman files, so they are removed only
#'   while snowman's imagery is still there (or with `force = TRUE`).
#' * `"imagery"`: snowman's raw images (`imagery/*.tif`) whose classification exists. Needed to rebuild
#'   the cube, by kinos (e.g. its geolocation check), by `snowman::calc_predictors()` and a
#'   reclassification. Removed only while the cube's stacks are there (or with `force = TRUE`), so that
#'   one copy of the observations always remains.
#' * `"predictors"`: snowman's predictor rasters (`predictors/`). Needed for a reclassification, for
#'   [cluster_pixels()] with `terrain = TRUE` and for a new `terrain.tif`; removed only once `terrain.tif`
#'   exists in a Landsat cube (or with `force = TRUE`).
#'
#' The scene table, `cube.rds`, the screening summary (`screen.rds`, `screen_scenes.csv`), the stage-1
#' baselines, clusters, priors, sensor corrections, the geometry check, the MODIS check and all results
#' (metrics, uncertainties, trends, relative change, typical features, snow dates, diagnostics, reports)
#' are never removed. Without the `"cube"` part the results can be read and mapped but not refitted.
#'
#' @param cube A cube (or its directory).
#' @param what One or more of `"intermediate"`, `"models"`, `"sensitivity"`, `"cube"`, `"imagery"`,
#'   `"predictors"`.
#' @param dry_run If `TRUE` (default), only lists what would be removed and how much space it takes.
#' @param force Remove the cube without snowman's imagery, the imagery without the cube's stacks, or the
#'   predictors without `terrain.tif`.
#' @return A table of the files (or folders), their part and sizes (MB), invisibly; with
#'   `dry_run = FALSE` they are removed.
#' @examples
#' \dontrun{
#' clean_ruska(cube, c("intermediate", "sensitivity"))                  # what would go, and how much
#' clean_ruska(cube, c("intermediate", "sensitivity"), dry_run = FALSE) # remove it
#' }
#' @export
clean_ruska <- function(cube, what = "intermediate", dry_run = TRUE, force = FALSE) {
  cube <- open_cube(cube)
  opts <- c("intermediate", "models", "sensitivity", "cube", "imagery", "predictors")
  bad <- setdiff(what, opts)
  if (length(bad)) stop("Unknown part(s): ", paste(bad, collapse = ", "), ". Choose from ",
                        paste(opts, collapse = ", "), call. = FALSE)
  d <- cube$dir
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  fp <- function(...) file.path(d, ...)
  lf <- function(pattern) list.files(d, pattern = pattern, full.names = TRUE)
  parts <- list()

  if ("intermediate" %in% what) {
    parts$intermediate <- c(fp(c("codes.tif", "codes.rds", "modis_bridge.rds", "priors_holdout.rds", "tmp_dist")),
                            lf("_shift_tmp\\.tif$"))
  }
  if ("models" %in% what) {
    parts$models <- c(fp("pixelfit.rds"), lf("^fit_[A-Za-z0-9]+\\.tif$"))
  }
  if ("sensitivity" %in% what) {
    tr <- list.files(d, pattern = "^trends_.+\\.rds$")
    sfx <- sub("^trends(_.+)\\.rds$", "\\1", tr)
    rc <- list.files(d, pattern = "^relchange_.+\\.rds$")
    rsfx <- sub("^relchange(_.+)\\.rds$", "\\1", rc)
    esc <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
    tif_of <- function(prefix, s) unlist(lapply(s, function(x) lf(paste0("^", prefix, "_[A-Za-z0-9]+", esc(x), "\\.tif$"))))
    parts$sensitivity <- c(fp(tr), tif_of("trend", sfx), fp(rc), tif_of("relchange", rsfx),
                           lf("^trend_sensitivity_.*\\.csv$"), fp("sensors_global.rds"))
  }
  if ("cube" %in% what) {
    img <- list.files(file.path(site_dir, "imagery"), pattern = "\\.tif$")
    if (!length(img) && !force)
      stop("snowman's imagery of ", cube$meta$site_name, " is gone, so the cube could not be rebuilt: ",
           "keep it (or force = TRUE)", call. = FALSE)
    vars <- cube$meta$variables
    if (is.null(vars)) vars <- c(cube$meta$settings$bands, "SCL", "p_cloud", "p_snow", "p_water", "dist_cloud", "dist_snow")
    parts$cube <- c(fp(paste0(vars, ".tif")), fp(c("screen.tif", "tblue.tif", "codes.tif", "codes.rds")))
  }
  if ("imagery" %in% what) {
    stacks <- fp(paste0(c(cube$meta$settings$bands, "SCL"), ".tif"))
    if (("cube" %in% what || !all(file.exists(stacks))) && !force)
      stop("The cube's stacks would then be the only copy of the observations, and they are ",
           if ("cube" %in% what) "also being removed" else "missing", ": keep the imagery (or force = TRUE)",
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
  unlink(out$path, recursive = TRUE)
  message(sprintf("%s: removed %d file(s)/folder(s), %.0f MB (%s)", site, nrow(out), sum(out$mb), detail))
  invisible(out)
}
