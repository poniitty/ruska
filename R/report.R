#' Quality report of a site
#'
#' Summarises a processed site in a few tables, plots and plain-language warnings, so that a new site
#' can be checked before its phenology is used: how much data each season-year has, what the screening
#' removed, whether the cluster shifts converged and which phases the data could not determine, what
#' the clusters look like, how the season-years differ, and where abrupt drops were found.
#'
#' Works with what has been run so far: the scene and screening tables need [screen_cube()], the
#' cluster and prior tables [cluster_pixels()] and [cluster_priors()], the year tables and most plots
#' [fit_pixels()].
#'
#' Warnings are raised for: landscape shifts still changing by more than 1 day (cluster shifts by more
#' than 3 days) in the last pass;
#' undetermined spring or autumn phases; landscape shifts beyond 20 days; season-years whose median
#' pixel has fewer than `min_support` kept observations (their anomalies rest largely on the priors);
#' season-years in which more than 1 % of the pixels have an abrupt drop (possible insect outbreak,
#' frost damage or disturbance); small clusters (< 1 % of the pixels); many whole-scene flags; a
#' short unobserved period (the start of the season-years is then less clear); possible haze episodes
#' ([scene_check()]); and, with uncertainty
#' layers ([fit_pixels()]), season-years whose spring or autumn timing rests mainly on the cluster
#' priors (median data share < 0.3).
#'
#' @param cube A processed `ruska_cube` (see [open_cube()]) or its directory.
#' @param dir Directory for the plots (default `summary/figures`, see [ruska_dirs()]); NULL for no plots.
#' @param var Variable of the year tables and maps (default "ndvi").
#' @param screening Also count the screening outcomes over the whole cube with [screen_summary()]
#'   (reads the whole screening layer; default TRUE).
#' @param min_support Season-years whose median pixel has fewer kept observations in the season window
#'   are flagged as data-poor (default 5).
#' @param sample Number of pixels sampled (regular grid) for the landscape medians (default 1e5).
#' @param summary Write the summary folder (default TRUE): `site.csv` / `site.json` (key facts, versions),
#'   `years.csv`, `clusters.csv`, `classes.csv`, `shifts.csv`, `warnings.txt`, the sensor correction used
#'   (`sensor_offsets.csv`, `sensor_sharpness.csv`, `sensor_positions.csv`), the landscape trends (`landscape_trends.csv`,
#'   `timing_support.csv`), diagnostics (convergence, haze, MODIS) and `provenance/` (scene tables,
#'   screening, clusters, priors and sensor corrections as used, ~1 MB). Every CSV has a `site` column, so
#'   [collect_summaries()] binds them over sites.
#' @param haze Look for haze episodes with [scene_check()] (about 20 s; table `haze`, columns
#'   `haze_scenes`, `haze_share` of `years`, a warning per episode).
#' @return A `ruska_report` (list): `site` (key facts), `years` (one row per season-year), `clusters`
#'   (one row per cluster), `classes` (shares of water, static, weak, seasonal and flexible pixels), `shifts` (cluster shifts per season-year), `convergence` (largest change of the
#'   landscape's spring and autumn shifts and of any cluster's shift in every pass), `screening` (outcome shares) and `warnings`. Printing it shows the key facts
#'   and the warnings; the plots are written to `dir`.
#' @examples
#' \dontrun{
#' fit_pixels(cube)                          # or fit_trends() for Landsat
#' site_report(cube)                         # summary/, figures/, warnings
#' }
#' @seealso [report_results()] for one readable report of the kinos and ruska results of a site.
#' @export
site_report <- function(cube, dir = ruska_dirs(cube)$figures, var = "ndvi", screening = TRUE,
                        min_support = 5, sample = 1e5, haze = TRUE, summary = TRUE) {
  cube <- open_cube(cube)
  fdir <- cube$dir
  has <- function(f) file.exists(ruska_file(cube, f))
  warn <- character(0)
  add_warn <- function(...) warn <<- c(warn, paste0(...))
  sc <- cube$scenes
  out <- list(site = list(dir = fdir, size = c(rows = cube$meta$nrow, cols = cube$meta$ncol),
                          resolution = cube$meta$res[1], scenes = nrow(sc),
                          dates = range(sc$date), sensors = table(sc$satid)))

  # --- scenes and season-years -------------------------------------------------------------------
  if (!has("screen_scenes.csv")) {
    out$warnings <- "The cube has not been screened yet: run screen_cube()"
    class(out) <- "ruska_report"
    return(out)
  }
  ssc <- utils::read.csv(ruska_file(cube, "screen_scenes.csv"))
  axis <- season_axis(cube)
  gap <- report_gap(sc$doy, ssc$n_kept)
  out$site$season <- list(start_doy = axis$start_doy, window_doy = season_doy(axis$window, axis$start_doy),
                          window_days = diff(axis$window) + 1, gap_days = gap)
  if (gap < 60) {
    add_warn("The longest period without kept observations is only ", gap, " days: the start of the ",
             "season-years (day ", axis$start_doy, ") is less clear than at sites with a snowy or dark winter")
  }
  yrs <- axis$years
  ny <- length(yrs)
  sy <- axis$season_year
  inwin <- axis$s >= axis$window[1] & axis$s <= axis$window[2]
  # whole-scene flags as in read_screen() (with the priors' screening arguments, if any)
  sa <- if (has("priors.rds")) readRDS(ruska_file(cube, "priors.rds"))$settings$screen_args else list()
  s_share <- if (is.null(sa$scene_share)) 0.8 else sa$scene_share
  s_blue <- if (is.null(sa$scene_blue)) 2 else sa$scene_blue
  evaluated <- ssc$n_eval >= max(50, 0.02 * cube$meta$nrow * cube$meta$ncol)
  whole <- evaluated & ((!is.na(s_share) & !is.na(ssc$flag_share) & ssc$flag_share > s_share) |
                          (!is.na(s_blue) & !is.na(ssc$mean_tblue) & ssc$mean_tblue > s_blue))
  fy <- factor(sy, levels = yrs)
  years <- data.frame(season_year = yrs,
                      # kinos' number of the hydrological year with the snow before this season, to join the two tables
                      kinos_year = yrs + kinos_year_shift(cube, file.path(cube$meta$base_dir, cube$meta$site_name)),
                      scenes = as.vector(table(fy)),
                      scenes_used = as.vector(tapply(ssc$n_kept > 0 & !whole, fy, sum)),
                      scenes_in_window = as.vector(tapply(ssc$n_kept > 0 & !whole & inwin, fy, sum)),
                      whole_scene_flags = as.vector(tapply(whole, fy, sum)))
  if (!is.null(sc$cloud_fraction)) {
    years$cloud_fraction <- round(as.vector(tapply(sc$cloud_fraction, fy, mean, na.rm = TRUE)), 2)
  }
  fl <- sum(whole) / max(1, sum(evaluated))
  out$site$whole_scene_share <- round(fl, 3)
  if (fl > 0.2) {
    add_warn(round(100 * fl), " % of the screened scenes were flagged as a whole (contamination nearly ",
             "everywhere): check the masks and the thresholds of read_screen()")
  }

  # --- screening outcomes ------------------------------------------------------------------------
  if (screening) {
    sm <- screen_summary(cube)
    ov <- sm$overall
    out$screening <- round(c(pass_masks = 1 - ov[["qa_rejected"]] / sum(ov),
                             kept_of_passed = ov[["kept"]] / sum(ov[names(ov) != "qa_rejected"]),
                             pixel_tests_of_passed = sum(ov[c("bright", "dark", "other", "overcorrected", "snow_mixed")]) /
                               sum(ov[names(ov) != "qa_rejected"]),
                             area_flags_of_passed = sum(ov[c("local_share", "local_blue", "whole_scene")]) /
                               sum(ov[names(ov) != "qa_rejected"]),
                             water_of_passed = sum(ov[names(ov) == "water"]) / sum(ov[names(ov) != "qa_rejected"])), 3)
  }

  if (has("water.tif")) {
    wr <- terra::rast(ruska_file(cube, "water.tif"))
    wm <- terra::global(wr[[2]], "mean", na.rm = TRUE)[1, 1]
    out$site$water_share <- round(wm, 3)
    if (terra::nlyr(wr) >= 4) {
      out$site$built_share <- round(terra::global(wr[[3]], "mean", na.rm = TRUE)[1, 1], 3)
      out$site$field_share <- round(terra::global(wr[[4]], "mean", na.rm = TRUE)[1, 1], 3)
    }
  }

  # --- clusters ------------------------------------------------------------------------------------
  pts <- NULL
  if (has("cluster.tif")) {
    clr <- terra::rast(ruska_file(cube, "cluster.tif"))
    pts <- terra::spatSample(clr, min(sample, terra::ncell(clr)), method = "regular", cells = TRUE)
    names(pts) <- c("cell", "cluster")
    tab <- table(factor(pts$cluster, levels = sort(unique(stats::na.omit(pts$cluster)))))
    clusters <- data.frame(cluster = as.integer(names(tab)), share = round(as.vector(tab) / nrow(pts), 3))
    small <- clusters$cluster[clusters$share < 0.01]
    if (length(small)) {
      add_warn("Cluster(s) ", paste(small, collapse = ", "), " hold less than 1 % of the pixels; their priors ",
               "rest on few pixels (consider fewer clusters in cluster_pixels())")
    }
    out$clusters <- clusters
  }
  if (has("class.tif")) {
    cv <- terra::values(terra::rast(ruska_file(cube, "class.tif"), lyrs = 1))[, 1]
    cv <- cv[!is.na(cv)]
    lab <- c("water", "static", "weak season", "seasonal", "flexible")
    tab <- table(factor(cv, levels = 0:4, labels = lab))
    out$classes <- data.frame(class = 0:4, name = lab, share = round(as.vector(tab) / max(1, length(cv)), 3))
    if (out$classes$share[2] > 0.3) {
      add_warn(round(100 * out$classes$share[2]), " % of the pixels are static (bare ground: no timing or colour ",
               "metrics, only mean and peak); if vegetation is classed static, lower static_peak in cluster_pixels()")
    }
  }

  # --- priors --------------------------------------------------------------------------------------
  priors <- if (has("priors.rds")) readRDS(ruska_file(cube, "priors.rds")) else NULL
  if (!is.null(priors) && !is.null(priors$timing)) {
    tv <- priors$settings$timing_vars[1]
    D <- priors$timing[[tv]]
    det <- priors$determined[[tv]]
    info <- priors$info[[tv]]
    # relative to a well-observed year, as cluster_priors(min_info = ) judges whether a phase is determined
    rel <- sweep(info, c(1, 3), apply(info, c(1, 3), function(x) if (any(x > 0)) stats::quantile(x[x > 0], 0.75) else NA), "/")
    years$spring_shift <- round(D[1, , 1], 1)
    years$autumn_shift <- round(D[1, , 2], 1)
    years$spring_info <- round(rel[1, , 1], 2)
    years$autumn_info <- round(rel[1, , 2], 2)
    years$spring_determined <- det[1, , 1]
    years$autumn_determined <- det[1, , 2]
    if (!is.null(priors$shift_se)) {
      years$spring_shift_se <- round(priors$shift_se[, 1], 1)
      years$autumn_shift_se <- round(priors$shift_se[, 2], 1)
    }
    if (dim(D)[3] >= 4) {
      years$spring_rate <- round(D[1, , 3], 3)
      years$autumn_rate <- round(D[1, , 4], 3)
    }
    if (dim(D)[1] > 1) {
      years$spring_cluster_sd <- round(apply(D[-1, , 1, drop = FALSE], 2, stats::sd), 1)
      years$autumn_cluster_sd <- round(apply(D[-1, , 2, drop = FALSE], 2, stats::sd), 1)
    }
    sh <- expand.grid(cluster = seq_len(dim(D)[1]) - 1, season_year = yrs, phase = c("spring", "autumn"))
    sh$shift <- round(as.vector(D[, , 1:2]), 1)
    sh$determined <- as.vector(det[, , 1:2])
    if (dim(D)[3] >= 4) sh$rate <- round(as.vector(D[, , 3:4]), 3)
    out$shifts <- sh
    if (length(priors$history)) {
      # largest change of a shift in every pass: landscape spring and autumn (determined phases) and any
      # cluster
      conv <- t(vapply(seq_along(priors$history), function(p) {
        cur <- priors$history[[p]][[tv]]
        prev <- if (p > 1) priors$history[[p - 1]][[tv]] else 0 * cur
        dd <- abs(cur - prev)
        c(landscape_spring = max(dd[1, det[1, , 1], 1], 0), landscape_autumn = max(dd[1, det[1, , 2], 2], 0),
          clusters = max(dd[-1, , 1:2, drop = FALSE], 0))
      }, numeric(3)))
      out$convergence <- data.frame(pass = seq_len(nrow(conv)), round(conv, 2))
      if (nrow(conv) > 1) {
        last <- priors$history[[nrow(conv)]][[tv]] - priors$history[[nrow(conv) - 1]][[tv]]
        l12 <- last[1, , 1:2]
        mv <- which(abs(l12) > 1 & det[1, , 1:2], arr.ind = TRUE)
        if (length(mv)) {
          add_warn("Landscape shifts were still changing in the last pass: ",
                   paste0(c("spring", "autumn")[mv[, 2]], " ", yrs[mv[, 1]], " (", sprintf("%+.1f", l12[mv]),
                          " d)", collapse = ", "),
                   if (isFALSE(priors$converged)) paste0("; the passes stopped at the limit (", priors$passes,
                                                         "): raise cluster_priors(passes = )") else "")
        }
        cm <- apply(abs(last[-1, , 1:2, drop = FALSE]), 1, max)
        if (any(cm > 3)) {
          add_warn("Shifts of cluster(s) ", paste(which(cm > 3), collapse = ", "), " changed by up to ",
                   round(max(cm), 1), " days in the last pass (small or data-poor clusters converge slowly)")
        }
      }
    }
    und <- c(if (any(!det[1, , 1])) paste("spring", yrs[!det[1, , 1]]),
             if (any(!det[1, , 2])) paste("autumn", yrs[!det[1, , 2]]))
    if (length(und)) {
      add_warn("Undetermined phases (too little data",
               if (!is.null(priors$shift_limit)) paste0(", or a shift known to worse than ", round(priors$shift_limit[1]),
                                                        " days in spring or ", round(priors$shift_limit[2]), " in autumn"),
               "; no shift is estimated): ", paste(und, collapse = ", "))
    }
    big <- which(abs(D[1, , 1:2]) > 20 & det[1, , 1:2], arr.ind = TRUE)
    if (length(big)) {
      add_warn("Large landscape shifts (> 20 days): ",
               paste0(c("spring", "autumn")[big[, 2]], " ", yrs[big[, 1]], " (", round(D[1, , 1:2][big], 1), " d)",
                      collapse = ", "), "; check the data of these phases (pixel_fit())")
    }
    # landscape level anomaly of the report variable: mean of its level curve over the season window
    if (var %in% priors$vars) {
      sg <- seq(axis$window[1], axis$window[2], by = 2)
      years$level <- round(vapply(yrs, function(y) mean(prior_at(priors, var, rep(y, length(sg)), sg)[1, ]),
                                  numeric(1)), 3)
    }
  }

  # --- pixel models --------------------------------------------------------------------------------
  mfile <- paste0("metrics_", var, ".tif")
  if (has("support.tif")) {
    sup <- terra::rast(ruska_file(cube, "support.tif"))
    if (is.null(pts)) {
      pts <- terra::spatSample(sup[[1]], min(sample, terra::ncell(sup)), method = "regular", cells = TRUE)[, 1, drop = FALSE]
      names(pts) <- "cell"
    }
    sv <- as.matrix(terra::extract(sup, pts$cell))
    # pixels without a cluster (water, shores, no data) have no model: leave them out of the shares
    if (has("cluster.tif")) {
      clv <- terra::extract(terra::rast(ruska_file(cube, "cluster.tif")), pts$cell)[, 1]
      sv[!is.finite(clv) | clv < 1, ] <- NA
    }
    years$support_median <- as.vector(apply(sv, 2, stats::median, na.rm = TRUE))
    years$support_low <- round(as.vector(colMeans(sv < min_support, na.rm = TRUE)), 3)
    poor <- yrs[years$support_median < min_support]
    if (length(poor)) {
      add_warn("Data-poor season-years (median pixel < ", min_support, " kept observations in the season window): ",
               paste(poor, collapse = ", "), "; their pixel curves rest largely on the cluster priors: ",
               "use support.tif with any anomaly")
    }
    if (!is.null(out$clusters) && !is.null(pts$cluster)) {
      out$clusters$support <- as.vector(tapply(rowMeans(as.matrix(sv), na.rm = TRUE),
                                               factor(pts$cluster, levels = out$clusters$cluster), stats::median))
    }
  }
  if (has(mfile)) {
    mr <- terra::rast(ruska_file(cube, mfile))
    nm <- names(mr)
    typ <- grep("^typical_", nm, value = TRUE)
    mets <- sub("^typical_", "", typ)
    mv <- terra::extract(mr, pts$cell)
    for (m in intersect(c("peak", "peak_doy", "up_doy", "down_doy", "mean", "amp"), mets)) {
      an <- vapply(yrs, function(y) {
        l <- paste0(y, "_", m)
        if (!l %in% nm) return(NA_real_)
        stats::median(mv[[l]] - mv[[paste0("typical_", m)]], na.rm = TRUE)
      }, numeric(1))
      years[[paste0(m, "_anomaly")]] <- round(an, if (grepl("doy", m)) 1 else 3)
    }
    if (!is.null(out$clusters) && !is.null(pts$cluster)) {
      f <- factor(pts$cluster, levels = out$clusters$cluster)
      for (m in intersect(c("peak", "peak_doy", "up_doy", "down_doy"), mets)) {
        out$clusters[[paste0("typical_", m)]] <- round(as.vector(tapply(mv[[paste0("typical_", m)]], f, stats::median,
                                                                        na.rm = TRUE)), if (grepl("doy", m)) 0 else 3)
      }
    }
  }
  ufile <- paste0("uncertainty_", var, ".tif")
  if (has(ufile)) {
    ur <- terra::rast(ruska_file(cube, ufile))
    uv <- terra::extract(ur, pts$cell)
    # timing shares only over pixels with timing (seasonal clusters)
    g0 <- if (!is.null(priors) && !is.null(priors$general) && !is.null(pts$cluster)) pts$cluster %in% which(priors$general) else
      rep(FALSE, nrow(uv))
    for (q in c("spring_share", "autumn_share", "level_share", "up_doy_se", "down_doy_se", "peak_se")) {
      sel <- if (q %in% c("spring_share", "autumn_share")) !g0 else rep(TRUE, nrow(uv))
      val <- vapply(yrs, function(y) {
        l <- paste0(y, "_", q)
        if (l %in% names(ur) && any(sel)) stats::median(uv[[l]][sel], na.rm = TRUE) else NA_real_
      }, numeric(1))
      if (any(is.finite(val))) years[[q]] <- round(val, if (grepl("share", q) || q == "peak_se") 3 else 1)
    }
    for (ph in c("spring", "autumn")) {
      sh <- years[[paste0(ph, "_share")]]
      low <- yrs[is.finite(sh) & sh < 0.3]
      if (length(low) && length(low) == sum(is.finite(sh))) {
        add_warn(tools::toTitleCase(ph), " timing rests mainly on the cluster priors in every season-year ",
                 "(median data share ", paste(range(round(sh[is.finite(sh)], 2)), collapse = "-"),
                 "; common for short northern autumns): use the cluster-level ", ph, " shifts; pixel-level ",
                 ph, " shift anomalies are weak")
      } else if (length(low)) {
        add_warn(tools::toTitleCase(ph), " timing of ", paste(low, collapse = ", "), " rests mainly on the cluster ",
                 "priors (median data share < 0.3): few ", ph, " observations, so pixel-level ", ph,
                 " anomalies there are weak")
      }
    }
  }
  if (has("drops.tif")) {
    dr <- terra::rast(ruska_file(cube, "drops.tif"))
    dv <- terra::extract(dr, pts$cell)
    years$drop_share <- round(vapply(yrs, function(y) mean(dv[[paste0(y, "_drop_n")]] > 0, na.rm = TRUE), numeric(1)), 4)
    years$drop_size <- round(vapply(yrs, function(y) stats::median(dv[[paste0(y, "_drop_size")]], na.rm = TRUE),
                                    numeric(1)), 3)
    years$drop_doy <- round(vapply(yrs, function(y) stats::median(dv[[paste0(y, "_drop_doy")]], na.rm = TRUE),
                                   numeric(1)))
    hi <- which(years$drop_share > 0.01)
    if (length(hi)) {
      add_warn("Abrupt drops in more than 1 % of the pixels (possible insect outbreak, frost damage or disturbance): ",
               paste0(yrs[hi], " (", round(100 * years$drop_share[hi], 1), " %, median start day ",
                      years$drop_doy[hi], ")", collapse = ", "), "; see drops.tif")
    }
  }
  if (has("events.tif")) {
    er <- terra::rast(ruska_file(cube, "events.tif"))
    ev <- terra::extract(er, pts$cell)
    years$step_share <- round(vapply(yrs, function(y) mean(ev[[paste0(y, "_step_n")]] > 0, na.rm = TRUE), numeric(1)), 3)
    years$step_doy <- round(vapply(yrs, function(y) stats::median(ev[[paste0(y, "_step_doy")]], na.rm = TRUE),
                                   numeric(1)))
    if (paste0(yrs[1], "_step_type") %in% names(er)) {
      years$step_dark <- round(vapply(yrs, function(y) {
        t <- ev[[paste0(y, "_step_type")]]
        if (any(!is.na(t))) mean(t == 1, na.rm = TRUE) else NA_real_
      }, numeric(1)), 2)
    }
    hi <- which(years$step_share > 0.05)
    if (length(hi)) {
      dk <- if (!is.null(years$step_dark)) paste0(", ", round(100 * years$step_dark[hi]), " % darkening (fire-like)") else ""
      add_warn("Abrupt surface changes (fire scars, harvests, heavy grazing, clear-cuts) in more than 5 % of the ",
               "pixels: ", paste0(yrs[hi], " (", round(100 * years$step_share[hi]), " %, median day ",
                                  years$step_doy[hi], dk, ")", collapse = ", "), "; see events.tif")
    }
  }
  # modes: which clusters were fitted flexibly, and why
  gen <- if (!is.null(priors)) priors$general else NULL
  if (!is.null(out$clusters)) {
    out$clusters$mode <- if (is.null(gen)) "seasonal" else ifelse(gen[out$clusters$cluster], "flexible", "seasonal")
    dgf <- ruska_file(cube, "diagnosis.rds")
    if (file.exists(dgf)) {
      dg <- readRDS(dgf)$clusters
      m <- match(out$clusters$cluster, dg$cluster)
      out$clusters$diag_snr <- round(dg$snr[m], 1)
      out$clusters$diag_multi <- round(dg$multi[m], 2)
      out$clusters$diag_steps <- round(dg$steps[m], 2)
    }
    smf <- ruska_file(cube, "smoothing.rds")
    if (file.exists(smf)) {
      sm <- readRDS(smf)
      out$smoothing <- list(lambda = sm$lambda, general_weight = sm$general_weight, modes = sm$modes)
      if (!is.null(sm$modes)) {
        m <- match(out$clusters$cluster, sm$modes$cluster)
        out$clusters$flex_ratio <- round(sm$modes$ratio[m], 2)
        disagree <- !is.na(m) & sm$modes$mode[m] != out$clusters$mode
        if (any(disagree)) {
          add_warn("The fitted modes differ from those suggested by held-out error (tune_smoothing) in cluster(s) ",
                   paste(out$clusters$cluster[disagree], collapse = ", "),
                   ": rerun cluster_priors(general = \"fit\"), tune_smoothing() and fit_pixels()")
        }
      }
    }
    if (!is.null(gen) && any(gen)) {
      share_flex <- sum(out$clusters$share[out$clusters$mode == "flexible"]) / sum(out$clusters$share)
      out$site$flexible_share <- share_flex
      if (share_flex > 0.7 && isFALSE(priors$converged)) {
        add_warn("Only ", round(100 * (1 - share_flex)), " % of the pixels are in seasonal clusters, which alone ",
                 "inform the landscape's timing, and the timing did not settle: consider fitting the whole site ",
                 "flexibly (cluster_priors(general = 1:", length(gen), "))")
      }
    }
  }
  # --- haze episodes: runs of scenes below the fitted curves across the landscape ------------------
  if (haze && has("pixelfit.rds") && has(paste0("metrics_", var, ".tif"))) {
    hz <- scene_check(cube, var = var)
    out$haze <- hz$episodes
    if (!is.null(years) && nrow(years)) {
      years$haze_scenes <- vapply(years$season_year, function(y) sum(hz$episodes$scenes[hz$episodes$season_year == y]), 0)
      years$haze_share <- vapply(years$season_year, function(y) sum(hz$episodes$obs_share[hz$episodes$season_year == y]), 0)
    }
    for (i in seq_len(nrow(hz$episodes))) {
      e <- hz$episodes[i, ]
      add_warn("Possible haze episode ", format(e$start), if (e$end > e$start) paste0(" to ", format(e$end)), " (",
               e$scenes, " scenes, ", round(100 * e$obs_share), " % of the season-year's observations): kept ",
               var, " sits ", round(-e$z, 1), " residual SDs below the fitted curves across the landscape; ",
               "anomalies of season-year ", e$season_year, " around these dates may be biased low")
    }
  }
  # --- MODIS check of the Landsat harmonisation (modis_check()) ------------------------------------
  if (has("modis_check.rds")) {
    mchk <- readRDS(ruska_file(cube, "modis_check.rds"))
    out$modis <- mchk[c("offsets", "trends")]
    out$modis$series <- lapply(mchk$series, function(s) c(trend = s$trend, se = s$trend_se))
    sf <- ruska_file(cube, "sensors.rds")
    if (file.exists(sf) && file.mtime(sf) > mchk$settings$sensors_time + 1)
      add_warn("modis_check.rds is older than sensors.rds: rerun modis_check()")
    o <- mchk$offsets
    for (i in which(is.finite(o$z) & abs(o$z) > 2.5))
      add_warn("MODIS check: ", o$var[i], " ", o$sensor[i], " offset differs from the harmonisation by ",
               round(o$residual[i], 4), " (z ", round(o$z[i], 1), ", ", o$n_scenes[i], " scenes)")
    tr <- mchk$trends
    for (i in which(is.finite(tr$harmonised) & abs(tr$harmonised) > 2 * tr$harmonised_se & abs(tr$harmonised) > 0.003))
      add_warn("MODIS check: harmonised Landsat - MODIS ", tr$var[i], " drifts by ", round(tr$harmonised[i], 4),
               " per decade (", tr$years[i], "): level trends of that period carry this error")
  }
  out$years <- years
  out$warnings <- warn
  class(out) <- "ruska_report"
  if (!is.null(dir)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    out$plots <- report_plots(cube, out, priors, dir, var)
  }
  if (isTRUE(summary)) write_site_summary(cube, out)
  out
}

# Internal: longest run (days) of 5-day bins of the year without kept observations (< 1 % of the most
# observed bin), as in season_axis()
report_gap <- function(doy, n_kept, bin = 5) {
  nb <- ceiling(366 / bin)
  b <- pmin(nb, floor((doy - 1) / bin) + 1)
  cnt <- as.numeric(tapply(n_kept, factor(b, levels = seq_len(nb)), sum))
  cnt[is.na(cnt)] <- 0
  has <- cnt > 0.01 * max(cnt)
  run <- best <- 0
  for (i in c(seq_len(nb), seq_len(nb))) {
    run <- if (has[i]) 0 else min(run + 1, nb)
    best <- max(best, run)
  }
  best * bin
}

#' @export
print.ruska_report <- function(x, ...) {
  cat("ruska site report:", x$site$dir, "\n")
  cat(" ", x$site$size[["rows"]], "x", x$site$size[["cols"]], "pixels at", x$site$resolution, "m;",
      x$site$scenes, "scenes", format(x$site$dates[1]), "to", format(x$site$dates[2]), "\n")
  if (!is.null(x$site$season)) {
    s <- x$site$season
    cat("  season-years start on day", s$start_doy, "(unobserved period", s$gap_days, "days); season window days",
        s$window_doy[1], "-", s$window_doy[2], "\n")
  }
  if (!is.null(x$site$water_share) && x$site$water_share > 0) {
    cat("  masked (water and shore mixels", if (!is.null(x$site$built_share)) ", built-up land and fields with a ring", "): ",
        round(100 * x$site$water_share, 1), " % of the pixels\n", sep = "")
  }
  if (!is.null(x$screening)) {
    cat("  screening: ", round(100 * x$screening[["pass_masks"]]), " % of pixel-dates pass the masks, of which ",
        round(100 * x$screening[["kept_of_passed"]]), " % are kept\n", sep = "")
  }
  if (!is.null(x$clusters) && "mode" %in% names(x$clusters)) {
    fl <- x$clusters$cluster[x$clusters$mode == "flexible"]
    cat("  modes: ", if (length(fl)) paste0("flexible in cluster(s) ", paste(fl, collapse = ", "),
                                              ", seasonal in the others") else "all clusters seasonal", "\n", sep = "")
  }
  if (!is.null(x$years)) {
    cols <- intersect(c("season_year", "scenes_in_window", "support_median", "spring_shift", "autumn_shift",
                        "spring_rate", "autumn_rate", "spring_share", "autumn_share", "level", "peak_anomaly", "drop_share",
                        "step_share"), names(x$years))
    cat("\n")
    print(x$years[, cols], row.names = FALSE)
  }
  cat("\n")
  if (length(x$warnings)) {
    cat("Warnings:\n")
    for (w in x$warnings) cat(strwrap(w, width = 100, indent = 2, exdent = 4, initial = "- "), sep = "\n")
  } else {
    cat("No warnings.\n")
  }
  if (!is.null(x$plots)) cat("\nPlots:", paste(basename(x$plots), collapse = ", "), "in", dirname(x$plots[1]), "\n")
  invisible(x)
}

# Internal: plots of the site report (base graphics, PNG)
report_plots <- function(cube, rep, priors, dir, var) {
  files <- character(0)
  y <- rep$years
  fdir <- cube$dir
  png <- function(name, w = 1600, h = 1000) {
    f <- file.path(dir, name)
    grDevices::png(f, width = w, height = h, res = 150)
    files <<- c(files, f)
  }
  # 1. data and shifts per season-year
  png("years.png", 1600, 1400)
  op <- graphics::par(mfrow = c(3, 1), mar = c(3, 4.5, 2, 1), las = 1)
  if (!is.null(y$support_median)) {
    graphics::barplot(y$support_median, names.arg = y$season_year, col = "grey70", border = NA,
                      ylab = "kept obs / pixel", main = "Data support in the season window (median pixel)")
    graphics::abline(h = 5, lty = 2)
  } else {
    graphics::barplot(y$scenes_in_window, names.arg = y$season_year, col = "grey70", border = NA,
                      ylab = "scenes", main = "Scenes with kept observations in the season window")
  }
  if (!is.null(rep$shifts)) {
    for (ph in c("spring", "autumn")) {
      s <- rep$shifts[rep$shifts$phase == ph, ]
      rng <- range(c(s$shift, 0), na.rm = TRUE)
      graphics::plot(NA, xlim = range(y$season_year), ylim = rng, xlab = "", ylab = "shift (days)",
                     main = paste0(tools::toTitleCase(ph), " shifts: landscape (black) and clusters (grey); ",
                                   "open = undetermined"))
      graphics::abline(h = 0, col = "grey80")
      for (cl in setdiff(unique(s$cluster), 0)) {
        q <- s[s$cluster == cl, ]
        graphics::lines(q$season_year, q$shift, col = "grey60")
      }
      q <- s[s$cluster == 0, ]
      graphics::lines(q$season_year, q$shift, lwd = 2)
      graphics::points(q$season_year, q$shift, pch = ifelse(q$determined, 19, 1), cex = 1.3)
    }
  }
  graphics::par(op)
  grDevices::dev.off()
  # 2. drops per season-year
  if (!is.null(y$drop_share)) {
    png("drops.png", 1600, 800)
    op <- graphics::par(mar = c(3, 4.5, 2, 1), las = 1)
    sh <- 100 * y$drop_share
    sh[!is.finite(sh)] <- 0
    graphics::barplot(sh, names.arg = y$season_year, col = "firebrick", border = NA, ylim = c(0, max(1.2, 1.1 * sh)),
                      ylab = "% of pixels", main = "Pixels with an abrupt drop (1 % = warning level)")
    graphics::abline(h = 1, lty = 2)
    # all zero: say so (an empty frame looked like a failed plot)
    if (!any(sh > 0)) {
      graphics::mtext("no abrupt drops in any season-year (in the sampled pixels)", side = 3, line = -3, cex = 1.4,
                      col = "grey30")
    }
    graphics::par(op)
    grDevices::dev.off()
    worst <- which.max(y$drop_share)
    if (length(worst) && y$drop_share[worst] > 0.001) {
      dr <- terra::rast(ruska_file(cube, "drops.tif"))
      png(paste0("drops_", y$season_year[worst], ".png"), 1400, 1200)
      terra::plot(dr[[paste0(y$season_year[worst], "_drop_size")]],
                  main = paste("Drop size (", var, " units),", y$season_year[worst]))
      grDevices::dev.off()
    }
  }
  # 3. maps: clusters and typical curve metrics
  mfile <- ruska_file(cube, paste0("metrics_", var, ".tif"))
  if (file.exists(ruska_file(cube, "cluster.tif"))) {
    png("maps.png", 1800, 1600)
    op <- graphics::par(mfrow = c(2, 2))
    terra::plot(terra::rast(ruska_file(cube, "cluster.tif")), type = "classes", main = "Clusters")
    if (file.exists(mfile)) {
      mr <- terra::rast(mfile)
      for (m in intersect(c("typical_peak", "typical_up_doy"), names(mr))) {
        terra::plot(mr[[m]], main = paste(var, sub("typical_", "typical ", m)))
      }
    }
    if (file.exists(ruska_file(cube, "support.tif"))) {
      terra::plot(terra::app(terra::rast(ruska_file(cube, "support.tif")), mean), main = "Mean kept obs / season-year")
    }
    graphics::par(op)
    grDevices::dev.off()
  }
  # 4. spring shift maps per season-year
  if (file.exists(mfile)) {
    mr <- terra::rast(mfile)
    l <- grep("_spring_shift$", names(mr), value = TRUE)
    if (length(l)) {
      nc <- ceiling(sqrt(length(l)))
      png(paste0("spring_shift_maps.png"), 2000, 2000 * ceiling(length(l) / nc) / nc)
      lim <- max(abs(terra::global(mr[[l]], "range", na.rm = TRUE)), 1, na.rm = TRUE)
      lim <- min(lim, 30)
      pal <- grDevices::hcl.colors(21, "Blue-Red 3")
      ttl <- sub("_spring_shift", "", l)
      if (!is.null(y$spring_determined)) {
        und <- ttl %in% as.character(y$season_year[!y$spring_determined])
        ttl[und] <- paste(ttl[und], "(undetermined)")
      }
      terra::plot(terra::clamp(mr[[l]], -lim, lim, values = TRUE), range = c(-lim, lim), col = pal, main = ttl, nc = nc,
                  mar = c(1, 1, 1.5, 3))
      grDevices::dev.off()
    }
  }
  files
}
