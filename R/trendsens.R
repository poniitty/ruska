#' Sensitivity of the trends to the sensor harmonisation
#'
#' Refits the cluster priors and the trends with another harmonisation on a sample of pixels and compares
#' the trends with those of the main run at the same pixels. `variant = "global"` replaces every sensor's
#' offset function (offset, level slope and curvature, season shape, drift) by the global pair-based prior
#' of the site ([sensor_priors()]), i.e. no local evidence; illumination terms are kept. The difference
#' shows how much the local evidence moved the trends; where it is large compared with the trends' standard
#' errors, the local correction decides the result and should be checked (pairs, `prior_z`).
#' `variant = "terrain"` applies the sensor-specific terrain terms that [sensor_offsets()] estimated but does
#' not apply by default (`cillum_est`, `cdark_est`: the sensor difference per unit cos i and in deep shade,
#' cos i < 0.3), so it bounds what the terrain part of the correction does to slope contrasts; with a
#' terrain layer the output also gives the difference per unit pole-facing slope component (`pole_diff`).
#'
#' Cost: the priors on `prior_pixels` pixels and the trend fit (with its pilot) on `pixels` pixels, about
#' 15-25 % of a full run at the defaults on a 150 x 150 px site. Nothing of the main run is overwritten
#' (sensors_<variant>.rds, priors_<variant>.rds, trend_<var>_<variant>.tif, trends_<variant>.rds).
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [fit_trends()].
#' @param variant "global" (the global prior's offset functions) or "terrain" (sensor-specific terrain terms on).
#' @param pixels Pixels of the trend fit (evenly spaced rows; default 3000).
#' @param prior_pixels Pixels of the cluster priors (default 2e4).
#' @param workers,memmax Parallel workers and memory per worker (GB).
#' @param ... Passed to [cluster_priors()] (use the main run's settings, e.g. `general`).
#' @return A data frame per index and metric: median main and variant trend, median difference, its
#'   p10 / p90, correlation, and the median main trend SE (also saved as summary/trend_sensitivity_<variant>.csv).
#' @examples
#' \dontrun{
#' fit_trends(cube)
#' trend_sensitivity(cube, "global", workers = 1)
#' }
#' @export
trend_sensitivity <- function(cube, variant = "global", pixels = 3000, prior_pixels = 2e4, workers = 1,
                              memmax = 2, ...) {
  cube <- open_cube(cube)
  variant <- match.arg(variant, c("global", "terrain"))
  tr <- ruska_file(cube, "trends.rds")
  if (!file.exists(tr)) stop("Run fit_trends() first", call. = FALSE)
  main <- readRDS(tr)
  so <- sensor_table(cube)
  if (is.null(so)) stop("No sensor harmonisation (sensors.rds)", call. = FALSE)
  pri <- if (!is.null(so$priors)) so$priors else sensor_priors(cube)
  cc <- so$coef
  if (variant == "global") {
    for (i in seq_len(nrow(cc))) {
      p <- pri[pri$var == cc$var[i] & pri$sensor == cc$sensor[i], , drop = FALSE]
      if (!nrow(p)) next
      for (nm in c("offset", "slope", "curv", "shape1", "shape2", "drift")) {
        if (!is.null(p[[nm]]) && is.finite(p[[nm]][1])) cc[i, nm] <- p[[nm]][1]
      }
    }
  } else {
    if (!isTRUE(so$terrain)) stop("The harmonisation has no terrain terms (terrain.tif)", call. = FALSE)
    for (nm in c("cillum", "cdark")) {
      est <- cc[[paste0(nm, "_est")]]
      if (is.null(est)) est <- cc[[nm]]
      cc[[nm]] <- ifelse(is.finite(est), est, 0)
    }
    so$terrain_terms <- "all"
  }
  so$coef <- cc
  so$variant <- variant
  sf <- paste0("sensors_", variant, ".rds")
  saveRDS(so, file.path(cube$dir, sf))
  cube$sensor_file <- sf
  sfx <- paste0("_", variant)
  t_start <- Sys.time()
  cluster_priors(cube, vars = main$vars, max_pixels = prior_pixels, workers = workers, memmax = memmax,
                 file = paste0("priors", sfx, ".rds"), ...)
  fit_trends(cube, vars = main$vars, t0 = main$t0, year_range = main$year_range, pixels = pixels,
             pilot_pixels = max(500, round(pixels / 2)), em_steps = 2, workers = workers, memmax = memmax,
             priors_file = paste0("priors", sfx, ".rds"), suffix = sfx)
  rows <- readRDS(ruska_file(cube, paste0("trends", sfx, ".rds")))$rows
  out <- list()
  tf <- file.path(cube$dir, "terrain.tif")
  pole_all <- NULL
  if (file.exists(tf)) {
    te <- terra::values(terra::rast(tf))
    lat <- site_covariates(cube)[["lat"]]
    asp <- if (lat >= 0) te[, 2] else te[, 2] + pi
    pole_all <- sin(te[, 1]) * cos(asp)
  }
  for (v in main$vars) {
    a <- terra::rast(ruska_file(cube, paste0("trend_", v, ".tif")))
    b <- terra::rast(ruska_file(cube, paste0("trend_", v, sfx, ".tif")))
    cells <- unlist(lapply(rows, function(r) (r - 1) * cube$meta$ncol + seq_len(cube$meta$ncol)))
    va <- a[cells]
    vb <- b[cells]
    for (m in c("mean_trend", "peak_trend", "amplitude_trend", "up_doy_trend", "down_doy_trend")) {
      if (!(m %in% names(va))) next
      x <- va[[m]]
      y <- vb[[m]]
      ok <- is.finite(x) & is.finite(y)
      if (sum(ok) < 10) next
      dlt <- y[ok] - x[ok]
      se <- va[[paste0(m, "_se")]][ok]
      pd <- NA_real_
      if (!is.null(pole_all)) {
        pl <- pole_all[cells][ok]
        cl <- terra::values(terra::rast(ruska_file(cube, "cluster.tif")), mat = FALSE)[cells][ok]
        k <- is.finite(pl) & is.finite(cl)
        if (sum(k) > 50 && stats::sd(pl[k]) > 0.05) {
          f <- stats::lm(dlt[k] ~ factor(cl[k]) + pl[k])
          pd <- unname(stats::coef(f)[length(stats::coef(f))])
        }
      }
      out[[length(out) + 1]] <- data.frame(var = v, metric = m, n = sum(ok), main = stats::median(x[ok]),
        variant = stats::median(y[ok]), diff = stats::median(dlt), diff_p10 = unname(stats::quantile(dlt, 0.1)),
        diff_p90 = unname(stats::quantile(dlt, 0.9)), r = stats::cor(x[ok], y[ok]),
        main_se = stats::median(se, na.rm = TRUE), diff_over_se = stats::median(abs(dlt) / se, na.rm = TRUE),
        pole_diff = pd)
    }
  }
  out <- do.call(rbind, out)
  write_summary_csv(cube, out, paste0("trend_sensitivity_", variant, ".csv"))
  message("Sensitivity run (", variant, ") took ", format_minutes(as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  out
}
