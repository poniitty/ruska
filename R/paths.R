# Where ruska keeps what (2026-12-21). Per site, next to the cube folder:
#
#   <base>/<site>/ruska/cube/      working data: per-scene stacks, screening, baselines, model state
#                                  (priors, sensor corrections, smoothing, pixel fits). Rebuildable from
#                                  snowman's files; clean_ruska() removes it when the work is done.
#   <base>/<site>/ruska/results/   per-pixel products (GeoTIFFs) and the small files that describe them
#                    results/sensitivity/   side runs (a suffix): removable
#   <base>/<site>/ruska/summary/   small tables (CSV, one row per site / year / metric, with a site
#                                  column), site.json, report figures, diagnostics, provenance
#
# A cube folder named cube<tag> (e.g. cube_g3) gets results<tag> and summary<tag>; any other folder name
# gets results/ and summary/ inside it. Readers look in the new places first and then in the cube folder,
# where earlier versions wrote everything, so old runs stay readable; organise_outputs() moves them.

#' Folders of a site's ruska outputs
#'
#' ruska keeps three folders per site: the cube folder (`ruska/cube`: the working data, rebuildable from
#' snowman's files), `ruska/results` (per-pixel products: maps of metrics, trends, relative change,
#' clusters and classes) and `ruska/summary` (small tables that summarise the site, one file per kind,
#' each with a `site` column so that [collect_summaries()] can bind them over many sites; report figures,
#' diagnostics and provenance). After the work, [clean_ruska()] can remove the cube folder and leave
#' results and summary as the permanent record.
#'
#' A cube folder named `cube<tag>` (e.g. `cube_g3`) has `results<tag>` and `summary<tag>` beside it.
#'
#' @param cube A `ruska_cube` or its directory.
#' @return A named list of paths: `cube`, `results`, `sensitivity` (side runs, inside results), `summary`,
#'   `diagnostics`, `figures` and `provenance` (inside summary).
#' @examples
#' \dontrun{
#' ruska_dirs(cube)$results
#' terra::rast(ruska_file(cube, "trend_ndvi.tif"))
#' }
#' @export
ruska_dirs <- function(cube) {
  d <- if (inherits(cube, "ruska_cube")) cube$dir else if (is.list(cube) && !is.null(cube$dir)) cube$dir else cube
  d <- sub("/+$", "", d)
  b <- basename(d)
  if (grepl("^cube", b)) {
    tag <- sub("^cube", "", b)
    res <- file.path(dirname(d), paste0("results", tag))
    sm <- file.path(dirname(d), paste0("summary", tag))
  } else {
    res <- file.path(d, "results")
    sm <- file.path(d, "summary")
  }
  list(cube = d, results = res, sensitivity = file.path(res, "sensitivity"), summary = sm,
       diagnostics = file.path(sm, "diagnostics"), figures = file.path(sm, "figures"),
       provenance = file.path(sm, "provenance"))
}

#' Path of an output file of a site
#'
#' Finds an output file by its name: in `results/`, `results/sensitivity/`, `summary/` (and its
#' `diagnostics/` and `figures/`) and then the cube folder, where versions before 2026-12-21 wrote
#' everything. A file that exists nowhere gets the path where ruska writes it.
#'
#' @param cube A `ruska_cube` or its directory.
#' @param name File name, e.g. `"trend_ndvi.tif"`, `"metrics_ndvi.tif"`, `"landscape_trends.csv"`.
#' @return The path.
#' @examples
#' \dontrun{
#' terra::rast(ruska_file(cube, "trend_ndvi.tif"))
#' }
#' @export
ruska_file <- function(cube, name) {
  dd <- ruska_dirs(cube)
  cand <- file.path(c(dd$results, dd$sensitivity, dd$summary, dd$diagnostics, dd$figures, dd$cube,
                      file.path(dd$cube, "diagnostics"), file.path(dd$cube, "report")), name)
  hit <- cand[file.exists(cand)]
  if (length(hit)) return(hit[1])
  where <- output_kind(name)
  file.path(dd[[where]], name)
}

# Internal: the folder an output of this name is written to (by name, for ruska_file() of a missing
# file; writers pass their folder explicitly)
output_kind <- function(name) {
  if (grepl(paste0("^(metrics|uncertainty|trend|relchange|sen)_.*\\.tif$|^(support|drops|events|snow|colour|",
                   "typical_features|cluster|class|water)\\.tif$|^(trends|relchange).*\\.rds$"), name)) {
    "results"
  } else if (grepl("\\.(csv|json|txt)$", name) && !name %in% c("scenes.csv", "screen_scenes.csv", "geometry.csv")) {
    "summary"
  } else {
    "cube"
  }
}

# Internal: path to write an output to: creates the folder and removes a copy of the same name that an
# earlier version left in the cube folder (or its diagnostics / report folder), so that one copy remains
out_path <- function(cube, name, where = c("results", "sensitivity", "summary", "diagnostics", "figures",
                                            "provenance")) {
  where <- match.arg(where)
  dd <- ruska_dirs(cube)
  dir.create(dd[[where]], recursive = TRUE, showWarnings = FALSE)
  old <- file.path(c(dd$cube, file.path(dd$cube, "diagnostics"), file.path(dd$cube, "report")), name)
  old <- old[file.exists(old)]
  if (length(old)) unlink(c(old, paste0(old, ".aux.xml")))
  file.path(dd[[where]], name)
}

# Internal: results or results/sensitivity, by the run's suffix
result_where <- function(suffix) if (is.null(suffix) || !nzchar(suffix)) "results" else "sensitivity"

# Internal: GDAL options of result rasters (lossless; the floating-point predictor saves ~10 %)
result_gdal <- function() c("COMPRESS=DEFLATE", "PREDICTOR=3")

# Internal: a data frame as CSV in summary/ (or one of its subfolders), with the site name as first column
write_summary_csv <- function(cube, x, name, where = "summary") {
  if (is.null(x) || !NROW(x)) return(invisible(NULL))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  site <- if (inherits(cube, "ruska_cube")) cube$meta$site_name else basename(dirname(dirname(ruska_dirs(cube)$cube)))
  x <- cbind(site = rep(site, nrow(x)), x[, setdiff(names(x), "site"), drop = FALSE], stringsAsFactors = FALSE)
  f <- out_path(cube, name, where)
  utils::write.csv(x, f, row.names = FALSE)
  invisible(f)
}
