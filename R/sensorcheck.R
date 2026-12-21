#' Robustness checks of the sensor offsets
#'
#' How much of an estimated sensor offset could the data produce by chance, and how well do the reported
#' offset standard deviations describe that? The observation table of [sensor_offsets()] is read once and
#' the estimation repeated under four kinds of perturbation:
#'
#' - `placebo_satellite`: two satellites of one sensor class with the same instrument design and processing
#'   (Landsat 8 and 9, Landsat 4 and 5) are treated as different sensors, using only that class's
#'   observations. The true offset is about 0, and it is identified by shared years, as ETM+ vs OLI is at
#'   well-overlapping sites.
#' - `placebo_era`: within one sensor class with at least `min_years` season-years, the observations before
#'   a split year are relabelled as a placebo sensor, using only that class's observations, so the placebo
#'   offset is identified only by the continuity of the cluster trends (no shared years), as TM and ETM+
#'   are at Svalbard. Every split year with at least 3 years on each side is tried. The true offset is 0
#'   unless the landscape really changed abruptly at the split; the spread of the placebo offsets against
#'   their reported standard deviations (z) shows how honest those are.
#' - `split`: the estimation is repeated on random halves of the scenes and on random halves of the
#'   season-years. Half the data should give about sqrt(2) times the full standard deviation, so
#'   sd(half 1 - half 2) / 2 estimates the full-data standard error empirically; the year halves include
#'   the between-year variation that the scene halves share.
#' - `season`: offsets estimated separately (constant within each) in the early, middle and late third of
#'   the season window, next to the median sun elevation of the sensor's observations there and the
#'   predictions of full-data models with season-position shape terms, air-mass (sun) shape terms and a
#'   constant offset; `season_fit` gives the RMS of the standardised differences per shape (about 1 when the
#'   shape describes the seasonal dependence). Sun elevation and phenological stage change together
#'   through the season, so the check tells how much seasonal dependence there is, not its cause.
#'
#' @param cube A cube (see [open_cube()]) or its directory, after [screen_cube()] and [cluster_pixels()].
#' @param vars Indices (default "ndvi"; each estimation takes 5-20 s per index).
#' @param tests Which checks to run (default all four).
#' @param n_rows Rows read for the observation table (default 40, as in [sensor_offsets()]).
#' @param n_split Number of random half splits of each kind (default 10).
#' @param min_years Smallest number of season-years of a sensor class for the era placebo (default 8).
#' @param seed Random seed for the splits.
#' @param reference,priors,rw_scale,shape As in [sensor_offsets()].
#' @param step2 "shared" (default: scene effects and landscape-year anomalies shared by the clusters) or
#'   "independent" (the earlier step 2, for comparison).
#' @param dd Optional observation table from an earlier call (`attr(result, "data")`), to skip reading.
#' @return A list of class ruska_sensor_check with data frames `full` (the offsets of the full data),
#'   `placebo_satellite`, `placebo_era` (with z = offset / offset_sd), `split` (empirical vs reported
#'   standard deviations) and `season`, and `summary` (one line per check and index). Nothing is written
#'   to the cube.
#' @examples
#' \dontrun{
#' sensor_offsets(cube)
#' rob <- sensor_robustness(cube)
#' }
#' @export
sensor_robustness <- function(cube, vars = "ndvi", tests = c("placebo_satellite", "placebo_era", "split", "season"),
                              n_rows = 40, n_split = 10, min_years = 8, seed = 1, reference = "OLI",
                              priors = NULL, rw_scale = 1, shape = c("season", "sun", "none"),
                              step2 = c("shared", "independent"), dd = NULL) {
  step2 <- match.arg(step2)
  shape <- match.arg(shape)
  cube <- open_cube(cube)
  if (is.null(priors)) priors <- sensor_priors(cube)
  tests <- match.arg(tests, several.ok = TRUE)
  set.seed(seed)
  t_start <- Sys.time()
  if (is.null(dd)) dd <- sensor_data(cube, vars, n_rows)
  d <- dd$d
  vars <- dd$vars
  est <- function(dsub, ref = reference, shp = shape, full = FALSE) {
    x <- dd
    x$d <- dsub
    r <- tryCatch(sensor_estimate(x, reference = ref, priors = priors, rw_scale = rw_scale, shape = shp, step2 = step2,
                                      continuity = "update"),
                  error = function(e) NULL)
    if (full) r else r$coef
  }
  pick <- c("var", "sensor", "offset", "offset_sd", "shape1", "shape2", "overlap_offset", "data_share",
            "shared_scenes", "shared_years")
  full <- est(d)[, pick]
  out <- list(full = full)
  smry <- list()
  if ("placebo_satellite" %in% tests) {
    pl <- list()
    for (cls in unique(d$sensor)) {
      z <- d[d$sensor == cls, , drop = FALSE]
      sats <- sort(table(z$satid), decreasing = TRUE)
      if (length(sats) < 2 || sats[2] < 1000) next
      z$sensor <- ifelse(z$satid == names(sats)[1], "ref", paste0("placebo_", names(sats)[2]))
      r <- est(z, ref = "ref")
      if (is.null(r)) next
      pl[[cls]] <- data.frame(class = cls, r[, c("var", "sensor", "offset", "offset_sd", "overlap_offset",
                                                 "shared_scenes", "shared_years")], z = r$offset / r$offset_sd)
    }
    out$placebo_satellite <- if (length(pl)) do.call(rbind, pl) else NULL
    if (length(pl)) {
      for (i in seq_len(nrow(out$placebo_satellite))) {
        p <- out$placebo_satellite[i, ]
        smry[[length(smry) + 1]] <- data.frame(check = paste("placebo satellite", p$sensor), var = p$var,
                                               n = 1, mean_offset = p$offset, sd_offset = NA,
                                               mean_reported_sd = p$offset_sd, sd_z = NA, max_abs_z = abs(p$z))
      }
    }
  }
  if ("placebo_era" %in% tests) {
    pe <- list()
    for (cls in unique(d$sensor)) {
      z <- d[d$sensor == cls, , drop = FALSE]
      yrs <- sort(unique(z$year))
      if (length(yrs) < min_years) next
      for (ys in yrs[4:(length(yrs) - 2)]) {
        zz <- z
        zz$sensor <- ifelse(zz$year < ys, "placebo", "ref")
        r <- est(zz, ref = "ref")
        if (is.null(r)) next
        pe[[length(pe) + 1]] <- data.frame(class = cls, split_year = ys, r[, c("var", "offset", "offset_sd")],
                                           z = r$offset / r$offset_sd)
      }
    }
    pe <- if (length(pe)) do.call(rbind, pe) else NULL
    out$placebo_era <- pe
    if (!is.null(pe)) {
      for (key in unique(paste(pe$class, pe$var))) {
        p <- pe[paste(pe$class, pe$var) == key, ]
        smry[[length(smry) + 1]] <- data.frame(check = paste("placebo era", p$class[1]), var = p$var[1],
                                               n = nrow(p), mean_offset = mean(p$offset), sd_offset = stats::sd(p$offset),
                                               mean_reported_sd = mean(p$offset_sd), sd_z = stats::sd(p$z),
                                               max_abs_z = max(abs(p$z)))
      }
    }
  }
  if ("split" %in% tests) {
    sp <- list()
    for (kind in c("scenes", "years")) {
      for (i in seq_len(n_split)) {
        half <- if (kind == "scenes") {
          sc <- unique(d[c("scene", "sensor")])
          h <- unlist(lapply(split(sc$scene, sc$sensor), function(x) x[sample.int(length(x)) <= length(x) / 2]))
          d$scene %in% h
        } else {
          yrs <- unique(d$year)
          d$year %in% yrs[sample.int(length(yrs)) <= length(yrs) / 2]
        }
        a <- est(d[half, , drop = FALSE])
        b <- est(d[!half, , drop = FALSE])
        if (is.null(a) || is.null(b)) next
        m <- merge(a[c("var", "sensor", "offset")], b[c("var", "sensor", "offset")], by = c("var", "sensor"))
        sp[[length(sp) + 1]] <- data.frame(kind = kind, rep = i, var = m$var, sensor = m$sensor,
                                           diff = m$offset.x - m$offset.y)
      }
    }
    sp <- do.call(rbind, sp)
    if (!is.null(sp)) {
      tab <- stats::aggregate(diff ~ kind + var + sensor, sp, function(x) stats::sd(x) / 2)
      names(tab)[names(tab) == "diff"] <- "empirical_sd"
      tab <- merge(tab, full[c("var", "sensor", "offset", "offset_sd")], by = c("var", "sensor"))
      tab$ratio <- tab$empirical_sd / tab$offset_sd
      out$split <- tab
      for (i in seq_len(nrow(tab))) {
        smry[[length(smry) + 1]] <- data.frame(check = paste("split", tab$kind[i], tab$sensor[i]), var = tab$var[i],
                                               n = n_split, mean_offset = tab$offset[i], sd_offset = tab$empirical_sd[i],
                                               mean_reported_sd = tab$offset_sd[i], sd_z = tab$ratio[i], max_abs_z = NA)
      }
    }
  }
  if ("season" %in% tests) {
    br <- stats::quantile(d$s, c(0, 1 / 3, 2 / 3, 1))
    third <- cut(d$s, br, include.lowest = TRUE, labels = c("early", "middle", "late"))
    # full-data predictions with each kind of shape term
    fulls <- lapply(c(season = "season", sun = "sun", constant = "none"), function(sp) est(d, shp = sp, full = TRUE))
    se <- list()
    for (th in levels(third)) {
      z <- d[third == th, , drop = FALSE]
      r <- est(z, shp = "none")
      if (is.null(r)) next
      for (i in seq_len(nrow(r))) {
        zi <- z$sensor == r$sensor[i]
        pred <- vapply(fulls, function(fo) {
          if (is.null(fo)) return(NA_real_)
          f <- fo$coef[fo$coef$var == r$var[i] & fo$coef$sensor == r$sensor[i], ]
          if (!nrow(f)) return(NA_real_)
          sh <- shape_covariates(fo, list(sec = z$sec[zi] + fo$site_sec), z$scene[zi])
          f$offset + f$shape1 * mean(sh$x1) + f$shape2 * mean(sh$x2)
        }, numeric(1))
        se[[length(se) + 1]] <- data.frame(third = th, var = r$var[i], sensor = r$sensor[i],
                                           season_days = paste(round(range(z$s)), collapse = "-"),
                                           sun = stats::median(z$sun[zi]), offset = r$offset[i], offset_sd = r$offset_sd[i],
                                           pred_season = pred[["season"]], pred_sun = pred[["sun"]],
                                           pred_constant = pred[["constant"]], shared_years = r$shared_years[i])
      }
    }
    se <- if (length(se)) do.call(rbind, se) else NULL
    out$season <- se
    if (!is.null(se)) {
      # how well each shape predicts the thirds (in units of the thirds' standard deviations)
      fitq <- function(p) sqrt(mean(((se$offset - p) / se$offset_sd)^2, na.rm = TRUE))
      out$season_fit <- data.frame(shape = c("season", "sun", "constant"),
                                   rms_z = c(fitq(se$pred_season), fitq(se$pred_sun), fitq(se$pred_constant)))
    }
  }
  out$summary <- if (length(smry)) do.call(rbind, smry) else NULL
  out$minutes <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  class(out) <- "ruska_sensor_check"
  attr(out, "data") <- dd
  out
}

#' @export
print.ruska_sensor_check <- function(x, ...) {
  r4 <- function(df) {
    if (is.null(df)) return(invisible(NULL))
    num <- vapply(df, is.numeric, logical(1))
    df[num] <- lapply(df[num], function(v) signif(v, 3))
    print(df, row.names = FALSE)
  }
  cat("Sensor offsets, full data:\n"); r4(x$full)
  if (!is.null(x$placebo_satellite)) { cat("\nPlacebo satellites (true offset ~0, overlap-identified):\n"); r4(x$placebo_satellite) }
  if (!is.null(x$placebo_era)) {
    cat("\nPlacebo eras (true offset 0, identified by trend continuity only):\n")
    r4(stats::aggregate(cbind(offset, offset_sd, z) ~ class + var, x$placebo_era,
                        function(v) c(mean = mean(v), sd = stats::sd(v), max_abs = max(abs(v)))))
  }
  if (!is.null(x$split)) { cat("\nSplit halves (empirical vs reported SD; ratio > 1: reported SD too small):\n"); r4(x$split) }
  if (!is.null(x$season)) {
    cat("\nBy third of the season (constant offsets) vs the full models' predictions:\n"); r4(x$season)
    cat("\nRMS of (third - prediction) / SD by shape term (about 1: the shape describes the season):\n"); r4(x$season_fit)
  }
  cat(sprintf("\n(%.1f min)\n", x$minutes))
  invisible(x)
}

#' Widen the sensor-offset uncertainties by the robustness checks
#'
#' The placebo-era check of [sensor_robustness()] shows how far apart offsets identified only by trend
#' continuity land when the true offset is 0. Where their spread exceeds the reported standard deviations
#' (RMS of offset / sd > 1), the reported standard deviations are too small; this multiplies the
#' standard deviations in sensors.rds by that factor (per sensor and index, from the placebo eras within
#' the sensor's own class, ETMd from ETM's, otherwise from all classes of the index; at least 1; the
#' offsets themselves are not changed), so that [fit_trends()] carries the wider
#' uncertainty into the trend standard errors. Run [fit_trends()] again afterwards (the cluster priors
#' need no rerun).
#'
#' @param cube A cube with sensors.rds.
#' @param check The result of [sensor_robustness()] on the same cube (with the placebo_era check).
#' @param max_factor Largest factor (default 5).
#' @return The factors per sensor and index (invisibly); sensors.rds is rewritten with `offset_sd`
#'   widened, the factors in `coef$inflation` and the reported values in `offset_sd_reported`.
#' @export
sensor_inflate <- function(cube, check, max_factor = 5) {
  cube <- open_cube(cube)
  f <- file.path(cube$dir, "sensors.rds")
  so <- readRDS(f)
  pe <- check$placebo_era
  if (is.null(pe) || !nrow(pe)) stop("The check has no placebo-era results", call. = FALSE)
  rms <- function(z) min(max_factor, max(1, sqrt(mean(z^2, na.rm = TRUE))))
  fac_var <- vapply(split(pe$z, pe$var), rms, numeric(1))
  fac_cls <- vapply(split(pe$z, paste(pe$class, pe$var)), rms, numeric(1))
  if (is.null(so$offset_sd_reported)) so$offset_sd_reported <- so$coef$offset_sd
  key <- paste(so$coef$sensor, so$coef$var)
  # the sensor's own era where it has one (ETMd: the ETM era), else all eras of the index
  key[!key %in% names(fac_cls)] <- sub("^ETMd", "ETM", key[!key %in% names(fac_cls)])
  fac <- ifelse(key %in% names(fac_cls), fac_cls[key], ifelse(so$coef$var %in% names(fac_var), fac_var[so$coef$var], 1))
  so$coef$offset_sd <- so$offset_sd_reported * fac
  so$coef$inflation <- fac
  saveRDS(so, f)
  message("Offset SDs widened by ", paste(so$coef$sensor, so$coef$var, round(fac, 2), sep = " ", collapse = ", "))
  invisible(stats::setNames(fac, paste(so$coef$sensor, so$coef$var)))
}
