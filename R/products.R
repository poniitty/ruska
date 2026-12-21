#' Typical seasonal patterns per pixel, for vegetation models
#'
#' Writes one multi-layer raster of the pixels' typical phenology, for use as predictors in landscape
#' models of vegetation classes or parameters. For each index:
#' * the typical curve at fixed season days (`<var>_d<doy>`, every `step` days over the season window):
#'   the pixel's normal year, registered for the timing differences between years (not the blurred
#'   average of shifted years);
#' * the typical metrics (`<var>_typ_<metric>`, as in `metrics_<var>.tif`);
#' * the between-year standard deviation of selected annual metrics over the season-years with at least
#'   `min_support` kept observations (`<var>_sd_<metric>`; days of year as season days, so that a season
#'   crossing New Year is no problem);
#' * the pixel's sensitivities from the timing model: `<var>_tau` (how strongly its timing follows its
#'   cluster's early and late years) and `<var>_b` (how strongly its level follows the cluster's good and
#'   poor years);
#' and once `n_years`, the number of season-years with enough support, `class` (0 water, 1 static, 2 weak
#' season, 3 seasonal, 4 flexible; see [cluster_pixels()]; static pixels have the stage-1 baseline as
#' their typical curve, and no timing or colour features), and, when [snow_dates()] has
#' been run, the pixel's median melt-out day, its between-year SD and the number of years behind them
#' (`melt_median`, `melt_sd`, `melt_n`): snow regime is a strong predictor of tundra vegetation.
#'
#' Reads the outputs of [fit_pixels()] only (no fitting): minutes per site.
#'
#' @param cube A `ruska_cube` with pixel models.
#' @param vars Indices (default: all fitted).
#' @param step Spacing (days) of the curve values.
#' @param sd_metrics Annual metrics whose between-year SD is written (those present per index).
#' @param min_support Least kept observations in a season-year for it to count in the SDs.
#' @param file Output file name in the results folder ([ruska_dirs()]).
#' @param rows Rows per chunk.
#' @return The written `SpatRaster` (invisibly).
#' @examples
#' \dontrun{
#' fit_pixels(cube, workers = 8)
#' snow_dates(cube)                          # optional: melt-out layers
#' tf <- typical_features(cube)
#' }
#' @export
typical_features <- function(cube, vars = NULL, step = 10,
                             sd_metrics = c("mean", "peak", "up_doy", "down_doy", "spring_shift", "autumn_shift",
                                            "amp", "amp_rel", "peak_doy"),
                             min_support = 5, file = "typical_features.tif", rows = 50) {
  st <- pixel_fit_state(cube)
  cube <- st$cube
  axis <- st$priors$axis
  ss <- st$ss
  timing <- isTRUE(st$pf$timing)
  if (is.null(vars)) vars <- names(st$fit)
  f <- function(n) ruska_file(cube, n)
  sgf <- seq(axis$window[1], axis$window[2], by = step)
  doyf <- season_doy(sgf, axis$start_doy)
  Xf <- cyclic_basis(doyf, ss$k)
  years <- axis$years
  sup <- terra::rast(f("support.tif"))
  mets <- lapply(vars, function(v) terra::rast(f(paste0("metrics_", v, ".tif"))))
  names(mets) <- vars
  # layer plan per variable
  plan <- lapply(vars, function(v) {
    nm <- names(mets[[v]])
    typ <- sub("^typical_", "", grep("^typical_", nm, value = TRUE))
    ym <- unique(sub("^[0-9]{4}_", "", grep("^[0-9]{4}_", nm, value = TRUE)))
    list(typ = typ, sdm = intersect(sd_metrics, ym), sens = if (timing) c("tau", "b") else "b")
  })
  names(plan) <- vars
  snf <- f("snow.tif")
  snow <- if (file.exists(snf)) terra::rast(snf)[[c("melt_median", "melt_sd", "melt_n")]]
  lnames <- c(unlist(lapply(vars, function(v) {
    c(paste0(v, "_d", doyf), paste0(v, "_typ_", plan[[v]]$typ), paste0(v, "_sd_", plan[[v]]$sdm),
      paste0(v, "_", plan[[v]]$sens))
  })), "n_years", "class", if (!is.null(snow)) names(snow))
  clsr <- if (file.exists(f("class.tif"))) terra::rast(f("class.tif"), lyrs = 1)
  tmpl <- st$baseline
  out <- terra::rast(tmpl, nlyrs = length(lnames))
  names(out) <- lnames
  of <- out_path(cube, file)
  terra::writeStart(out, of, overwrite = TRUE, datatype = "FLT4S",
                    gdal = c(result_gdal(), "INTERLEAVE=BAND"))
  on.exit(try(terra::writeStop(out), silent = TRUE), add = TRUE)
  nr <- nrow(tmpl)
  terra::readStart(tmpl)
  for (fr in st$fit) terra::readStart(fr)
  for (m in mets) terra::readStart(m)
  terra::readStart(sup)
  if (!is.null(snow)) terra::readStart(snow)
  on.exit({
    if (!is.null(snow)) try(terra::readStop(snow), silent = TRUE)
    try(terra::readStop(tmpl), silent = TRUE)
    for (fr in st$fit) try(terra::readStop(fr), silent = TRUE)
    for (m in mets) try(terra::readStop(m), silent = TRUE)
    try(terra::readStop(sup), silent = TRUE)
  }, add = TRUE)
  for (r0 in seq(1, nr, by = rows)) {
    nrr <- min(rows, nr - r0 + 1)
    rv <- function(x) {
      m <- terra::readValues(x, r0, nrr, mat = TRUE)
      colnames(m) <- names(x)
      m
    }
    sp <- rv(sup)
    okyr <- sp >= min_support
    okyr[is.na(okyr)] <- FALSE
    bv <- rv(tmpl)
    cls <- if (!is.null(clsr)) terra::values(clsr, row = r0, nrows = nrr, mat = FALSE) else rep(NA, nrow(bv))
    static <- !is.na(cls) & cls == 1L
    blk <- list()
    for (v in vars) {
      fv <- rv(st$fit[[v]])
      cf <- if (timing) fv[, paste0("t", sprintf("%02d", seq_len(ss$k))), drop = FALSE] else
        bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      # static pixels (bare ground) are not modelled: their typical curve is the stage-1 baseline (not
      # for the colour indices, which describe leaves)
      if (timing && any(static) && !is_colour_index(v))
        cf[static, ] <- bv[static, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      cv <- cf %*% t(Xf)
      mv <- rv(mets[[v]])
      tm <- mv[, paste0("typical_", plan[[v]]$typ), drop = FALSE]
      sdv <- vapply(plan[[v]]$sdm, function(m) {
        x <- mv[, paste0(years, "_", m), drop = FALSE]
        if (grepl("_doy$", m)) x <- ((x - axis$start_doy) %% 365) + 1
        x[!okyr] <- NA
        n <- rowSums(!is.na(x))
        s <- sqrt(rowSums((x - rowMeans(x, na.rm = TRUE))^2, na.rm = TRUE) / pmax(n - 1, 1))
        s[n < 3] <- NA
        s
      }, numeric(nrow(mv)))
      if (!is.matrix(sdv)) sdv <- matrix(sdv, nrow(mv))
      sens <- fv[, plan[[v]]$sens, drop = FALSE]
      blk[[v]] <- cbind(cv, tm, sdv, sens)
    }
    vals <- cbind(do.call(cbind, blk), n_years = rowSums(okyr), class = cls, if (!is.null(snow)) rv(snow))
    terra::writeValues(out, vals, r0, nrr)
  }
  terra::writeStop(out)
  message("Typical features written: ", of, " (", length(lnames), " layers)")
  invisible(terra::rast(of))
}

#' Autumn colour across the landscape: red / yellow balance and summaries per season-year
#'
#' From the colour metrics of [fit_pixels()] (PSRI for yellowing, mARI for reddening), writes per pixel
#' and season-year the red / yellow balance and returns landscape and cluster summaries of the colour
#' onset, intensity and balance. Intended for regions with autumn colours (boreal, temperate, polar,
#' alpine); elsewhere the intensities are small and the onsets mostly NA.
#'
#' Intensity is `amp_norm` (the colour amplitude per unit of the pixel's typical seasonal NDVI amplitude,
#' comparable between sparse, mixed and dense canopies; `amp` for fits made before it existed). The
#' balance is `log2((red / red_median) / (yellow / yellow_median))`, with the landscape medians of the
#' typical intensities (so that years can be compared) and a small offset (10 % of each median) against
#' division by almost no colour: 0 is the landscape's usual mix, +1 twice as red relative to yellow.
#' Its standard error follows from the intensities' SEs (where [fit_pixels()] made draws).
#'
#' A pixel-year's colour estimate counts as reliable when its peak was observed (`peak_gap` <= `max_gap`
#' days from the modelled colour peak to a kept observation; fits made before `peak_gap` existed are
#' taken as reliable) and the colour has an onset date. With [snow_dates()] run first, a colour season is
#' cut short by snow when snow-on (its estimate, or the first snowy observation) came before the later of
#' the two colour peaks or within `snow_days` after it: the intensity may then be truncated.
#'
#' @param cube A `ruska_cube` with pixel models (timing mode, colour indices fitted).
#' @param red,yellow The reddening and yellowing indices.
#' @param max_gap Days: largest distance from the colour peak to an observation for a reliable estimate.
#' @param snow_days Days after the colour peak within which snow-on still counts as cutting it short.
#' @param file Output raster in the results folder (per season-year `<year>_balance`, `<year>_balance_se`,
#'   `<year>_reliable`, `<year>_snow_cut`, and `typical_balance`).
#' @return A data frame (invisibly also written as colour_summary.csv in the summary folder): per season-year
#'   and cluster (0 = landscape) the pixels, the share with a reliable estimate, the share cut short by
#'   snow, and over the reliable pixels the median and quartiles of the onsets (yellow and red `up_doy`),
#'   intensities and balance, and the median SEs.
#' @examples
#' \dontrun{
#' fit_pixels(cube, n_draws = 10)           # Sentinel-2 with PSRI and mARI
#' snow_dates(cube)                          # optional: snow cutting the colour season
#' colour_summary(cube)
#' }
#' @export
colour_summary <- function(cube, red = "mari", yellow = "psri", max_gap = 10, snow_days = 7, file = "colour.tif") {
  cube <- open_cube(cube)
  f <- function(n) ruska_file(cube, n)
  for (v in c(red, yellow)) if (!file.exists(f(paste0("metrics_", v, ".tif")))) stop("No metrics for ", v, call. = FALSE)
  axis <- readRDS(f("priors.rds"))$axis
  years <- axis$years
  rd <- function(v, kind = "metrics") {
    fn <- f(paste0(kind, "_", v, ".tif"))
    if (!file.exists(fn)) return(NULL)
    m <- terra::values(terra::rast(fn))
    m
  }
  mr <- rd(red); my <- rd(yellow)
  ur <- rd(red, "uncertainty"); uy <- rd(yellow, "uncertainty")
  inten <- function(m, key) {
    nm <- paste0(key, "_amp_norm")
    if (nm %in% colnames(m)) m[, nm] else m[, paste0(key, "_amp")]
  }
  inten_se <- function(u, key) {
    if (is.null(u)) return(NULL)
    nm <- paste0(key, "_amp_norm_se")
    if (nm %in% colnames(u)) u[, nm] else if (paste0(key, "_amp_se") %in% colnames(u)) u[, paste0(key, "_amp_se")]
  }
  # landscape medians: of the typical intensities for the typical balance, of all season-years'
  # intensities for the yearly balance (the typical curves are smoother, their colour peaks lower)
  yr_r <- unlist(lapply(years, function(y) inten(mr, as.character(y))))
  yr_y <- unlist(lapply(years, function(y) inten(my, as.character(y))))
  bal <- function(ir, iy, med_r, med_y) {
    log2(((pmax(ir, 0) + 0.1 * med_r) / (1.1 * med_r)) / ((pmax(iy, 0) + 0.1 * med_y) / (1.1 * med_y)))
  }
  med_r <- stats::median(yr_r, na.rm = TRUE)
  med_y <- stats::median(yr_y, na.rm = TRUE)
  sn <- if (file.exists(f("snow.tif"))) terra::values(terra::rast(f("snow.tif")))
  cl <- if (file.exists(f("cluster.tif"))) terra::values(terra::rast(f("cluster.tif")))[, 1] else rep(NA, nrow(mr))
  sday <- function(doy) ((doy - axis$start_doy) %% 365) + 1
  lay <- list(typical_balance = bal(inten(mr, "typical"), inten(my, "typical"),
                                    stats::median(inten(mr, "typical"), na.rm = TRUE),
                                    stats::median(inten(my, "typical"), na.rm = TRUE)))
  rows <- list()
  for (yr in years) {
    k <- as.character(yr)
    ir <- inten(mr, k); iy <- inten(my, k)
    b <- bal(ir, iy, med_r, med_y)
    sr <- inten_se(ur, k); sy <- inten_se(uy, k)
    bse <- if (!is.null(sr) && !is.null(sy)) {
      sqrt((sr / (pmax(ir, 0) + 0.1 * med_r))^2 + (sy / (pmax(iy, 0) + 0.1 * med_y))^2) / log(2)
    } else rep(NA_real_, length(b))
    gap_ok <- function(m) {
      g <- paste0(k, "_peak_gap")
      if (g %in% colnames(m)) !is.na(m[, g]) & m[, g] <= max_gap else rep(TRUE, nrow(m))
    }
    rel_r <- gap_ok(mr) & !is.na(mr[, paste0(k, "_up_doy")])
    rel_y <- gap_ok(my) & !is.na(my[, paste0(k, "_up_doy")])
    cut <- rep(NA, length(b))
    if (!is.null(sn) && paste0(k, "_snowon_lo") %in% colnames(sn)) {
      # snow came before the colours had peaked (or within `snow_days` after the later peak): the
      # intensity may be truncated
      so <- sn[, paste0(k, "_snowon_doy")]
      so[is.na(so)] <- sn[is.na(so), paste0(k, "_snowon_hi")]
      sof <- sn[, paste0(k, "_snowon_flag")]
      pkd <- pmax(sday(my[, paste0(k, "_peak_doy")]), sday(mr[, paste0(k, "_peak_doy")]), na.rm = TRUE)
      cut <- ifelse(sof %in% c(0, 1) & !is.na(pkd), sday(so) <= pkd + snow_days, FALSE)
    }
    lay[[paste0(k, "_balance")]] <- b
    lay[[paste0(k, "_balance_se")]] <- bse
    lay[[paste0(k, "_reliable")]] <- as.numeric(rel_r & rel_y)
    lay[[paste0(k, "_snow_cut")]] <- as.numeric(cut)
    for (g in c(0, sort(unique(stats::na.omit(cl))))) {
      sel <- if (g == 0) !is.na(b) else !is.na(b) & cl %in% g
      if (!any(sel)) next
      ok <- sel & rel_r & rel_y
      q <- function(x) if (any(ok & !is.na(x))) unname(stats::quantile(x[ok], c(0.25, 0.5, 0.75), na.rm = TRUE)) else rep(NA, 3)
      od <- function(m, nm) { x <- m[, paste0(k, "_", nm)]; d <- sday(x); q(d) }
      ue <- function(u, nm) if (!is.null(u) && paste0(k, "_", nm) %in% colnames(u)) stats::median(u[ok, paste0(k, "_", nm)], na.rm = TRUE) else NA
      onr <- od(mr, "up_doy"); ony <- od(my, "up_doy")
      rows[[length(rows) + 1]] <- data.frame(
        season_year = yr, cluster = g, pixels = sum(sel), reliable = mean(ok[sel]),
        snow_cut = if (all(is.na(cut))) NA else mean(cut[sel], na.rm = TRUE),
        yellow_onset = season_doy(ony[2], axis$start_doy), yellow_onset_iqr = ony[3] - ony[1],
        red_onset = season_doy(onr[2], axis$start_doy), red_onset_iqr = onr[3] - onr[1],
        yellow_intensity = q(iy)[2], red_intensity = q(ir)[2],
        balance = q(b)[2], balance_iqr = q(b)[3] - q(b)[1],
        yellow_onset_se = ue(uy, "up_doy_se"), red_onset_se = ue(ur, "up_doy_se"),
        yellow_intensity_se = stats::median(sy[ok], na.rm = TRUE), red_intensity_se = stats::median(sr[ok], na.rm = TRUE),
        balance_se = stats::median(bse[ok], na.rm = TRUE))
    }
  }
  tmpl <- terra::rast(f("SCL.tif"), lyrs = 1)
  out <- terra::rast(tmpl, nlyrs = length(lay))
  names(out) <- names(lay)
  terra::values(out) <- do.call(cbind, lay)
  terra::writeRaster(out, out_path(cube, file), overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  res <- do.call(rbind, rows)
  rownames(res) <- NULL
  write_summary_csv(cube, res, "colour_summary.csv")
  res
}
