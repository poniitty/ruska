# Post-hoc analyses of where greening happens (2026-12-21): per-pixel responses (trends, typical values,
# relative change, Sen slopes) against the environmental predictors of site_predictors(), by GAMs on a
# spatially thinned pixel sample, with the trends' uncertainty as weights.

#' Metrics used by the post-hoc analyses
#'
#' @param response `"trend"`, `"typical"`, `"relchange"` or `"sen"`.
#' @return Default metric names for that response.
#' @export
analysis_metrics <- function(response = c("trend", "typical", "relchange", "sen")) {
  switch(match.arg(response),
         trend = c("mean", "peak", "integral", "amplitude_rel", "spring_shift", "autumn_shift", "season_length"),
         typical = c("mean", "peak", "integral", "amplitude", "up_doy", "down_doy", "season_length"),
         relchange = "change_total",
         sen = c("mean", "peak", "integral", "up_doy", "down_doy"))
}

# Internal: per-pixel responses and their SEs (all cells, cell order) from the result rasters
analysis_responses <- function(cube, response = "trend", vars = "ndvi", metrics = NULL) {
  if (is.null(metrics)) metrics <- analysis_metrics(response)
  vals <- list(); ses <- list(); nm <- character(0); units <- character(0)
  per <- response_period(cube, response)
  for (v in vars) {
    f <- switch(response, trend = paste0("trend_", v, ".tif"), relchange = paste0("relchange_", v, ".tif"),
                sen = paste0("sen_", v, ".tif"),
                typical = if (file.exists(ruska_file(cube, paste0("trend_", v, ".tif")))) paste0("trend_", v, ".tif") else
                  paste0("metrics_", v, ".tif"))
    p <- ruska_file(cube, f)
    if (!file.exists(p)) {
      message("No ", f, ": ", v, " left out")
      next
    }
    r <- terra::rast(p)
    ln <- names(r)
    for (m in metrics) {
      lay <- switch(response, trend = paste0(m, "_trend"), typical = paste0("typical_", m), relchange = m,
                    sen = paste0(m, "_sen"))
      if (!lay %in% ln) next
      y <- terra::values(r[[lay]], mat = FALSE)
      se <- switch(response,
                   trend = if (paste0(lay, "_se") %in% ln) terra::values(r[[paste0(lay, "_se")]], mat = FALSE) else NA * y,
                   relchange = if (paste0(lay, "_z") %in% ln) abs(y / terra::values(r[[paste0(lay, "_z")]], mat = FALSE)) else NA * y,
                   sen = if (all(paste0(m, c("_sen_lo", "_sen_hi")) %in% ln))
                     (terra::values(r[[paste0(m, "_sen_hi")]], mat = FALSE) - terra::values(r[[paste0(m, "_sen_lo")]], mat = FALSE)) / 3.92 else NA * y,
                   typical = NA * y)
      se[!is.finite(se) | se <= 0] <- NA
      nm <- c(nm, paste0(v, "_", m))
      units <- c(units, response_units(v, m, response))
      vals[[length(vals) + 1]] <- y
      ses[[length(ses) + 1]] <- se
    }
  }
  if (!length(nm)) stop("No ", response, " layers found for ", paste(vars, collapse = ", "), ": run the step that makes them",
                        call. = FALSE)
  list(names = nm, values = vals, se = ses, units = units, response = response, period = per)
}

# Internal: the season-years a trend run describes (trends.rds `period`, else its year_range, else the season
# axis of its priors)
trend_period_of <- function(tr, cube = NULL) {
  if (length(tr$period) == 2) return(as.integer(tr$period))
  if (length(tr$year_range) == 2) return(as.integer(tr$year_range))
  if (!is.null(cube)) {
    pf <- ruska_file(cube, "priors.rds")
    if (file.exists(pf)) return(as.integer(range(readRDS(pf)$axis$years)))
  }
  c(NA_integer_, NA_integer_)
}

# Internal: the season-years behind a response of greening_drivers() / treeline_greening(): trends and relative
# change from their own runs, Sen slopes and typical values from the season-years of the pixel fits
response_period <- function(cube, response = "trend") {
  if (response %in% c("trend", "typical")) {
    tf <- ruska_file(cube, "trends.rds")
    if (file.exists(tf)) return(trend_period_of(readRDS(tf), cube))
  }
  if (response == "relchange") {
    rf <- ruska_file(cube, "relchange.rds")
    if (file.exists(rf)) return(as.integer(range(readRDS(rf)$years)))
  }
  pf <- ruska_file(cube, "priors.rds")
  if (file.exists(pf)) return(as.integer(range(readRDS(pf)$axis$years)))
  c(NA_integer_, NA_integer_)
}

# Internal: units of a response, for tables and figures
response_units <- function(v, m, response) {
  days <- grepl("shift|doy|length", m)
  base <- if (days) "days" else if (m == "integral") paste(toupper(v), "x days") else if (grepl("rel", m)) "relative" else toupper(v)
  switch(response, trend = paste(base, "per decade"), sen = paste(base, "per decade"),
         relchange = paste(toupper(v), "change"), typical = base)
}

#' Which environmental factors explain where greening happens
#'
#' Post-hoc models of per-pixel greening (trends of [fit_trends()], or their typical values, relative
#' change, Sen slopes) against the environment of each pixel ([site_predictors()]; the default set
#' [default_driver_predictors()] has one predictor per aspect: elevation, the treeline belt where the site
#' clearly spans a treeline, slope, solar radiation, east-west orientation, topographic position, wetness,
#' distance to water (log), snow-cover duration, land cover, and for trend-type responses the change of
#' snow-cover duration over the same years ([snow_scd_change()]) and the pixel's typical greenness). Predictors that the ones before
#' them already describe are left out first ([screen_predictors()]), so that every effect in the model can
#' be estimated from variation of its own. One generalised additive model per response (mgcv::bam):
#'
#' `y = intercept + landcover [+ treeline_belt] + s(x1) + ... + s(xp) [+ s(easting, northing)] + e`
#'
#' The treeline belt (`treeline_belt` of [site_predictors()]: within 200 m horizontally and 50 m vertically of
#' the line) is a 0 / 1 term beside the smooth of elevation: its coefficient is how much greening in the belt
#' differs from what elevation (and the other predictors) give there. It is kept out of the screening (on a
#' small site with a flat line it is nearly an elevation band, so the screening would drop it; judge it by its
#' standard error and its concurvity instead). It is used only where the analysed area clearly has both sides
#' of the treeline: at least `min_belt` sampled pixels in the belt, and at least `belt_side` of the sample (and
#' `min_belt` pixels) outside the belt below the line and as much above it. A site wholly or nearly wholly
#' above or below the line, or one whose line runs only round a forest patch or across a corner of the window,
#' has no belt term (and [site_predictors()] makes no belt where the site's land fails the same test).
#'
#' on a random sample of `n` pixels. Uncertainty: each pixel is weighted by its precision, 1 / (SE^2 +
#' tau^2), with tau^2 the spread of the true values around the model (estimated from the residuals) and
#' SE^2 without the part shared by all pixels (the sensor offsets and landscape trends in the SEs of
#' fit_trends(), taken as the 2 % quantile of the squared SEs), so poorly observed pixels count less;
#' the weights are bounded to 0.2-5 times their median, so that a few pixels cannot decide the fit. Spatial autocorrelation: the optional smooth of the coordinates
#' (`spatial`) takes up location effects that the predictors do not explain (predictor effects are then
#' those within the landscape, net of broad spatial patterns), and skill is judged by spatial block
#' cross-validation (`folds` folds of square blocks of `block_m`), which unlike the in-sample R2 is not
#' inflated by neighbouring pixels (with few blocks, e.g. 25 on a 5 km site, it is noisy; `n_blocks`). The bands and p values
#' come from the same blocks (a block jackknife): under the usual assumption of independent pixels, bands that should
#' hold the true effect in 95 % of cases held it in 17-37 % in simulations with residuals correlated over 120-480 m; with the
#' blocks in 83-91 %. Where residual patterns are wider than the blocks, bands are still too narrow: use a larger `block_m`.
#'
#' Reported per response: model fit (n, deviance explained, adjusted R2, block-CV R2 of the full model,
#' of the predictors without the location smooth and of the location smooth alone), variable importance
#' (deviance explained lost when the term is dropped, i.e. its unique contribution, and that of the term
#' alone), response shapes (partial effects with 95 % bands over the 2-98 % range of each predictor, and
#' a short description: rising, falling, hump, valley) and concurvity (mgcv's estimate, and the worst case).
#'
#' Partial effects are conditional on the other predictors. Where predictors overlap (land cover, elevation,
#' the treeline belt and location often describe the same forest belt) a partial
#' effect can even have the opposite sign of the raw pattern: at the Kilpisjarvi Landsat subset tree pixels
#' had the lowest raw NDVI mean trend (median -0.001 per decade vs +0.008 for grass and moss / lichen), but
#' a positive partial effect, because the treeline and tree-cover terms of that model version already took the forest's lower trend. So the
#' figures and the `shapes` table (`kind` "marginal") also give the raw pattern: weighted means of the
#' response in bins of each predictor (per class for land cover). Read a partial effect as "with the
#' others held fixed", and the importance (unique deviance) of overlapping terms as small by construction.
#'
#' @param cube A cube (or its directory) after the step that made the responses ([fit_trends()], [fit_pixels()], [sen_trends()] or [relative_change()]). [site_predictors()] runs when its file is missing or stale; run [find_treeline()] first to have the treeline belt.
#' @param response `"trend"` (default), `"typical"`, `"relchange"` or `"sen"`.
#' @param vars Indices (e.g. `c("ndvi", "nirv")`).
#' @param metrics Metrics (default [analysis_metrics()]).
#' @param predictors Predictor names in priority order (default [default_driver_predictors()]: one per aspect
#'   of the environment, on the scale on which it is expected to act; the treeline belt where a treeline was
#'   found; for trend-type responses also the pixel's typical value of the same index and metric). Those that
#'   the ones before them already describe are left out ([screen_predictors()]).
#' @param extra Named list of extra predictor rasters (SpatRaster or file), resampled to the cube grid
#'   (e.g. grazing pressure, geology, soil).
#' @param n Pixels sampled.
#' @param k Basis size of each smooth.
#' @param spatial Add the location smooth s(easting, northing) (default FALSE: in spatial block
#'   cross-validation it lowered the skill at Kilpisjarvi, and it takes over the predictors' broad patterns;
#'   the CV still reports the location smooth alone, so its share can be judged).
#' @param k_spatial Basis size of the location smooth (default: about one per 4 km2 of the site, 10-60, so
#'   that it takes up broad patterns, not the local ones that the predictors describe).
#' @param block_m,folds Spatial block cross-validation.
#' @param importance Refit without each term (unique importance) and with each term alone.
#' @param min_share Land-cover classes with fewer pixels are pooled as "other".
#' @param min_belt Fewest sampled pixels in the treeline belt for the belt term.
#' @param belt_side Smallest share of the sampled pixels below the line, and above it, outside the belt for the
#'   belt term (at least `min_belt` pixels each): the term is used only where the analysed area clearly has
#'   both sides of the treeline.
#' @param plot Write the response shapes to `summary/figures/`.
#' @param screen,max_r2_pair,max_r2 Leave out predictors that the ones before them already describe
#'   ([screen_predictors()]; table `drivers_<response>_screening.csv`).
#' @param seed Random seed.
#' @return A list: `fit`, `importance`, `shapes` (`kind` "partial" or "marginal"), `screening`, `models` (the mgcv fits),
#'   invisibly; the tables also in `summary/drivers/` (`drivers_<response>_fit.csv`, `_importance.csv`,
#'   `_shapes.csv`; rows of other responses from earlier calls are kept).
#' @examples
#' \dontrun{
#' fit_trends(cube); find_treeline(cube)
#' dr <- greening_drivers(cube, response = "trend", vars = "ndvi")
#' dr$importance
#' }
#' @export
greening_drivers <- function(cube, response = c("trend", "typical", "relchange", "sen"), vars = "ndvi",
                             metrics = NULL, predictors = NULL, extra = NULL, n = 30000, k = 6, spatial = FALSE,
                             k_spatial = NULL, block_m = 1000, folds = 5, importance = TRUE, min_share = 0.01,
                             screen = TRUE, max_r2_pair = 0.7, max_r2 = 0.9, min_belt = 50, belt_side = 0.1, plot = TRUE, seed = 1) {
  if (!requireNamespace("mgcv", quietly = TRUE)) stop("greening_drivers() needs the mgcv package", call. = FALSE)
  response <- match.arg(response)
  cube <- open_cube(cube)
  pr <- site_predictors(cube)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  P <- as.data.frame(terra::values(pr))
  if (length(extra)) {
    for (nm in names(extra)) {
      r <- extra[[nm]]
      if (is.character(r)) r <- terra::rast(r)
      r <- r[[1]]
      if (!terra::compareGeom(r, tmpl, stopOnError = FALSE)) r <- terra::project(r, tmpl, method = "bilinear")
      P[[nm]] <- terra::values(r, mat = FALSE)
    }
  }
  xy <- terra::xyFromCell(tmpl, seq_len(terra::ncell(tmpl)))
  resp <- analysis_responses(cube, response, vars, metrics)
  # snow-cover change over the same years as the response (trend-type responses, with kinos' yearly maps)
  snow_years <- c(NA_integer_, NA_integer_)
  if (response %in% c("trend", "sen", "relchange") && all(is.finite(resp$period))) {
    sc <- snow_scd_change(cube, resp$period)
    if (!is.null(sc)) {
      P$snow_scd_change <- terra::values(sc[["snow_scd_change"]], mat = FALSE)
      snow_years <- attr(sc, "years")
    }
  }
  if (is.null(k_spatial)) {
    e <- cube$meta$extent
    k_spatial <- as.integer(min(60, max(10, round((e[2] - e[1]) * (e[4] - e[3]) / 4e6))))
  }
  masked <- read_water_mask(cube, 1, cube$meta$nrow)
  if (is.null(masked)) masked <- rep(FALSE, nrow(P))
  has_tl <- "treeline_belt" %in% names(P) && file.exists(ruska_file(cube, "treeline.csv")) &&
    isTRUE(as.logical(utils::read.csv(ruska_file(cube, "treeline.csv"))$detected[1]))
  if (is.null(predictors)) {
    predictors <- default_driver_predictors(trend = response %in% c("trend", "sen", "relchange"))
    if (!has_tl) predictors <- setdiff(predictors, "treeline_belt")
    # one snow variable: kinos' (or snowman's) snow-cover duration, else the mean melt-out day
    if ("snow_scd" %in% names(P)) predictors <- setdiff(predictors, "snow_sdd")
    predictors <- c(intersect(predictors, names(P)), names(extra))
  }
  # the pixel's typical value of the same index and metric (where greenness starts from)
  typ <- if (response %in% c("trend", "sen", "relchange")) typical_for(cube, resp) else NULL
  set.seed(seed)
  blocks <- paste(floor(xy[, 1] / block_m), floor(xy[, 2] / block_m))
  out_fit <- list(); out_imp <- list(); out_sh <- list(); models <- list(); out_scr <- list()
  for (j in seq_along(resp$names)) {
    rn <- resp$names[j]
    y <- resp$values[[j]]; se <- resp$se[[j]]
    X <- P[, intersect(predictors, names(P)), drop = FALSE]
    if (!is.null(typ) && !is.null(typ[[rn]])) X$typical <- typ[[rn]]
    ok <- is.finite(y) & !masked
    cont <- setdiff(names(X), c("landcover", "treeline_belt"))
    # predictors missing for most pixels or (nearly) constant are left out
    keep <- vapply(cont, function(v) {
      x <- X[[v]][ok]
      mean(is.finite(x)) >= 0.8 && length(unique(stats::na.omit(signif(x, 4)))) >= 10
    }, logical(1))
    cont <- cont[keep]
    # priority: elevation, then the pixel's typical value, then the order of `predictors`
    cont <- unique(c(intersect("elevation", cont), intersect("typical", cont), cont))
    ok <- ok & stats::complete.cases(X[, cont, drop = FALSE])
    if ("landcover" %in% names(X)) ok <- ok & !is.na(X$landcover)
    if ("treeline_belt" %in% names(X)) ok <- ok & !is.na(X$treeline_belt)
    idx <- which(ok)
    if (length(idx) < 500) {
      message(rn, ": only ", length(idx), " pixels with data: left out")
      next
    }
    if (length(idx) > n) idx <- sort(sample(idx, n))
    D <- X[idx, cont, drop = FALSE]
    D$y <- y[idx]
    D$se <- se[idx]
    D$east <- (xy[idx, 1] - mean(xy[idx, 1])) / 1000
    D$north <- (xy[idx, 2] - mean(xy[idx, 2])) / 1000
    D$block <- blocks[idx]
    use_lc <- "landcover" %in% names(X)
    if (use_lc) {
      lc <- landcover_label(X$landcover[idx])
      tb <- table(lc) / length(lc)
      lc[lc %in% names(tb)[tb < min_share]] <- "other"
      if (length(unique(lc)) < 2) use_lc <- FALSE else D$landcover <- stats::relevel(factor(lc), ref = names(which.max(table(lc))))
    }
    # the treeline belt: a 0 / 1 term beside the smooth of elevation, kept out of the screening
    use_belt <- "treeline_belt" %in% names(X)
    if (use_belt) {
      nb <- sum(X$treeline_belt[idx] == 1)
      # both sides of the line must be clearly present in the sample too (outside the belt)
      zs <- if ("dz_treeline" %in% names(P)) P$dz_treeline[idx] else rep(NA_real_, length(idx))
      out_b <- X$treeline_belt[idx] == 0
      nbl <- sum(out_b & zs < 0, na.rm = TRUE); nab <- sum(out_b & zs >= 0, na.rm = TRUE)
      if (nb < min_belt || min(nbl, nab) < max(min_belt, belt_side * length(idx))) {
        message(rn, sprintf(": treeline belt term left out (sampled pixels: %d in the belt, %d below and %d above the line outside it)",
                            nb, nbl, nab))
        use_belt <- FALSE
      } else D$treeline_belt <- factor(ifelse(X$treeline_belt[idx] == 1, "belt", "outside"), levels = c("outside", "belt"))
    }
    facs <- c(if (use_lc) "landcover", if (use_belt) "treeline_belt")
    # predictors that the ones before them (in priority order, with land cover) already describe are left out
    scr <- screen_predictors(D, cont, factor_var = if (use_lc) "landcover", max_r2_pair = max_r2_pair,
                             max_r2 = max_r2, enabled = screen)
    out_scr[[rn]] <- cbind(response = rn, scr)
    cont <- scr$term[scr$kept]
    terms <- c(facs, paste0("s(", cont, ", k = ", k, ")"),
               if (spatial) paste0("s(east, north, k = ", k_spatial, ")"))
    labels <- c(facs, cont, if (spatial) "location")
    form <- function(tt) stats::as.formula(paste("y ~", if (length(tt)) paste(tt, collapse = " + ") else "1"))
    # precision weights: 1 / (SE^2 + tau^2), tau^2 from an unweighted fit's residuals
    has_se <- mean(is.finite(D$se)) > 0.5
    if (has_se) {
      D$se[!is.finite(D$se)] <- stats::median(D$se, na.rm = TRUE)
      D$se <- sqrt(local_se2(D$se))
    }
    fit_w <- function(tt, data, w) mgcv::bam(form(tt), data = data, weights = w, method = "fREML",
                                             discrete = any(grepl("^s\\(", tt)))
    w <- rep(1, nrow(D)); tau2 <- NA
    if (has_se) {
      m0 <- fit_w(terms, D, w)
      tau2 <- max(stats::var(stats::residuals(m0)) - mean(D$se^2), 0.05 * stats::var(stats::residuals(m0)))
      w <- bound_weights(1 / (D$se^2 + tau2))
    }
    D$w <- w
    m <- fit_w(terms, D, D$w)
    sm <- summary(m)
    dev_full <- sm$dev.expl
    # importance: unique (dropped) and alone
    # neighbouring pixels are alike: covariance of the coefficients from whole blocks, for the bands and p values
    bv <- block_vcov(m, D$w, D$block)
    imp <- NULL
    if (importance) {
      imp <- do.call(rbind, lapply(seq_along(terms), function(i) {
        drop <- tryCatch(summary(fit_w(terms[-i], D, D$w))$dev.expl, error = function(e) NA)
        alone <- tryCatch(summary(fit_w(terms[i], D, D$w))$dev.expl, error = function(e) NA)
        data.frame(response = rn, term = labels[i], unique_dev = dev_full - drop, alone_dev = alone)
      }))
    } else {
      imp <- data.frame(response = rn, term = labels, unique_dev = NA, alone_dev = NA)
    }
    st <- term_table(if (is.null(bv)) sm else block_summary(m, bv), labels, facs)
    imp <- merge(imp, st, by = "term", all.x = TRUE, sort = FALSE)
    # concurvity: mgcv's "estimate" (how much of the term the other terms can reproduce; the "worst"
    # measure is near 1 for almost every term once the location smooth is in, kept as concurvity_worst)
    cm <- tryCatch(mgcv::concurvity(m, full = TRUE), error = function(e) NULL)
    if (!is.null(cm)) {
      cn <- sub("^s\\((.*)\\)$", "\\1", colnames(cm)); cn[cn == "east,north"] <- "location"
      imp$concurvity <- unname(cm["estimate", match(imp$term, cn)])
      imp$concurvity_worst <- unname(cm["worst", match(imp$term, cn)])
    }
    # the belt's concurvity (mgcv gives one value for all parametric terms): R2 of the belt indicator from
    # splines of the smooth terms' predictors, i.e. how far it is just a band of elevation and the rest
    if (use_belt) {
      zb <- as.numeric(D$treeline_belt == "belt")
      sp <- vapply(cont, function(v) if (length(unique(D[[v]])) > 6) paste0("splines::ns(", v, ", 4)") else v, "")
      r2b <- tryCatch(summary(stats::lm(stats::as.formula(paste("zb ~", paste(sp, collapse = " + "))),
                                        data = cbind(zb = zb, D)))$r.squared, error = function(e) NA)
      if (!"concurvity" %in% names(imp)) imp$concurvity <- NA
      imp$concurvity[imp$term == "treeline_belt"] <- r2b
    }
    imp$unique_share <- imp$unique_dev / sum(pmax(imp$unique_dev, 0), na.rm = TRUE)
    imp <- imp[order(-imp$unique_dev), ]
    # spatial block cross-validation
    cv <- block_cv(D, terms, labels, spatial, folds, fit_w, k_spatial)
    fit_row <- data.frame(response = rn, response_type = response, period_start = resp$period[1],
                          period_end = resp$period[2], units = resp$units[j], n = nrow(D), k_spatial = if (spatial) k_spatial else NA,
                          n_available = sum(ok), n_blocks = length(unique(D$block)), dev_expl = dev_full, r2_adj = sm$r.sq, cv_r2 = cv["full"],
                          cv_r2_no_location = cv["no_location"], cv_r2_location_only = cv["location_only"],
                          weighted = has_se, tau = sqrt(tau2), mean_se = if (has_se) mean(D$se) else NA,
                          predictors = paste(c(facs, cont), collapse = ";"),
                          snow_change_start = if ("snow_scd_change" %in% cont) snow_years[1] else NA,
                          snow_change_end = if ("snow_scd_change" %in% cont) snow_years[2] else NA, row.names = NULL)
    shapes <- response_shapes(m, D, cont, facs, bv)
    shapes <- cbind(response = rn, kind = "partial", shapes)
    # the raw (marginal) pattern beside each partial effect: with collinear predictors (land cover, treeline belt,
    # elevation above the treeline, location) a partial effect can have the opposite sign of the raw pattern
    mg <- marginal_shapes(D, cont, facs)
    if (!is.null(mg)) shapes <- rbind(shapes, cbind(response = rn, kind = "marginal", mg))
    out_fit[[rn]] <- fit_row; out_imp[[rn]] <- imp; out_sh[[rn]] <- shapes; models[[rn]] <- m
    top <- head(imp$term[imp$term != "location"], 3)
    message(sprintf("%s (%d-%d): n %d, deviance explained %.2f, block-CV R2 %.2f (without location %.2f); strongest: %s",
                    rn, resp$period[1], resp$period[2], nrow(D), dev_full, cv["full"], cv["no_location"], paste(top, collapse = ", ")))
  }
  fit <- do.call(rbind, out_fit); imp <- do.call(rbind, out_imp); sh <- do.call(rbind, out_sh)
  scr <- do.call(rbind, out_scr)
  if (is.null(fit)) return(invisible(NULL))
  rownames(fit) <- rownames(imp) <- rownames(sh) <- rownames(scr) <- NULL
  desc <- shape_description(sh[sh$kind == "partial", ])
  imp <- merge(imp, desc, by = c("response", "term"), all.x = TRUE, sort = FALSE)
  imp <- imp[order(imp$response, -imp$unique_dev), ]
  dd <- file.path(ruska_dirs(cube)$summary, "drivers")
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
  # tables are merged by response, so that a later call for other metrics or indices keeps the earlier rows
  for (x in list(list(fit, "fit"), list(imp, "importance"), list(sh, "shapes"), list(scr, "screening"))) {
    f <- file.path(dd, paste0("drivers_", response, "_", x[[2]], ".csv"))
    merge_rows_csv(f, cbind(site = cube$meta$site_name, x[[1]]), key = "response")
  }
  if (plot) drivers_plot(cube, sh, imp, fit, response)
  invisible(list(fit = fit, importance = imp, shapes = sh, screening = scr, models = models))
}

#' Default predictors of greening_drivers(), in priority order
#'
#' One predictor per aspect of the environment, each on the scale on which its effect is expected to work:
#'
#' | predictor | what it stands for |
#' |---|---|
#' | `elevation` | elevation (m): temperature, exposure, everything that changes with height |
#' | `treeline_belt` | 0 / 1: within 200 m horizontally and 50 m vertically of the treeline (where one was found in the window); a parametric term beside the smooth of elevation, so its coefficient is the belt's own difference |
#' | `slope` | steepness (degrees): soil depth, disturbance, drainage |
#' | `solar` | clear-sky direct radiation on the slope over the season relative to flat ground: the energy side of aspect (it replaces northness, r ~0.99 with it) |
#' | `eastness_hill` | east-west orientation of the hillside (300 m): morning vs afternoon sun, prevailing winds |
#' | `tpi_large`, `tpi_small` | topographic position at 1 km (valley vs ridge) and 150 m (hollows, knolls; snow and wind exposure) |
#' | `twi` | topographic wetness (depression-filled DEM) |
#' | `log_dist_water` | log10 distance (m, plus one pixel) to lakes and ponds: an effect that fades within tens of metres (no distance to streams: a stream threshold does not mean the same in every climate; TWI carries wetness) |
#' | `snow_scd` | mean snow-cover duration (kinos, forests filled from the open ground nearby; else snowman), or the mean melt-out day (`snow_sdd`) |
#' | `snow_scd_change` | (trend-type responses) change of kinos' snow-cover duration over the same years as the response ([snow_scd_change()]: least-squares trend of the yearly maps, days per decade; forests filled from the open ground nearby) |
#'
#' Tree cover around a pixel is not among them: elevation, the treeline belt and the forest class of land
#' cover describe it, and as a separate smooth it took over their effects.
#'
#' plus land cover (a factor) and, for trend-type responses, the pixel's typical value of the same index
#' and metric (placed right after elevation). [screen_predictors()] then leaves out those that the earlier
#' ones already describe.
#' @param trend Include the snow-cover change (for trend-type responses).
#' @return Character vector.
#' @examples
#' default_driver_predictors()
#' @export
default_driver_predictors <- function(trend = TRUE) {
  c("elevation", "treeline_belt", "slope", "solar", "eastness_hill", "tpi_large", "tpi_small", "twi",
    "log_dist_water", "snow_scd", "snow_sdd", if (trend) "snow_scd_change", "landcover")
}

#' Leave out predictors that others already describe
#'
#' Goes through the predictors in priority order and keeps one only where it varies independently of the
#' ones kept before it: (1) no single kept predictor reproduces it (R2 of a natural spline of that predictor,
#' `df` 4, at most `max_r2_pair`; nonlinear, so that e.g. the distance to a flat treeline, a V-shaped
#' function of elevation, counts as reproduced), and (2) the kept ones together, as an additive spline model
#' (with land cover), do not reproduce it (R2 at most `max_r2`, i.e. a generalised variance inflation factor
#' of at most 1 / (1 - max_r2)). Run inside [greening_drivers()]; the table goes to
#' `summary/drivers/drivers_<response>_screening.csv`.
#' @param D Data frame with the predictors.
#' @param vars Continuous predictors in priority order.
#' @param factor_var Name of a factor in `D` kept before them all (land cover), or NULL.
#' @param max_r2_pair,max_r2 Thresholds (see above).
#' @param df Spline degrees of freedom.
#' @param n Pixels used (a sample).
#' @param enabled FALSE keeps all (the table is still made).
#' @return Data frame: term, kept, r2_pair (largest), pair_with, r2_joint, reason.
#' @examples
#' \dontrun{
#' dr <- greening_drivers(cube); dr$screening
#' }
#' @export
screen_predictors <- function(D, vars, factor_var = NULL, max_r2_pair = 0.7, max_r2 = 0.9, df = 4, n = 5000,
                              enabled = TRUE) {
  idx <- seq_len(nrow(D))
  if (length(idx) > n) idx <- sort(sample(idx, n))
  Z <- D[idx, c(vars, factor_var), drop = FALSE]
  r2 <- function(y, terms) {
    if (!length(terms)) return(0)
    f <- stats::as.formula(paste("y ~", paste(terms, collapse = " + ")))
    m <- stats::lm(f, data = cbind(y = y, Z))
    max(0, summary(m)$r.squared)
  }
  sp <- function(v) if (length(unique(Z[[v]])) > df + 2) paste0("splines::ns(", v, ", ", df, ")") else v
  kept <- character(0)
  rows <- vector("list", length(vars))
  for (i in seq_along(vars)) {
    v <- vars[i]
    y <- Z[[v]]
    pr <- vapply(kept, function(a) r2(y, sp(a)), numeric(1))
    jt <- r2(y, c(vapply(kept, sp, ""), factor_var))
    best <- if (length(pr)) which.max(pr) else NA
    reason <- if (!is.na(best) && pr[best] > max_r2_pair) paste0("described by ", kept[best]) else
      if (jt > max_r2) "described by the predictors before it together" else ""
    keep <- !enabled || reason == ""
    if (keep) kept <- c(kept, v)
    rows[[i]] <- data.frame(term = v, kept = keep, r2_pair = if (is.na(best)) NA else unname(pr[best]),
                            pair_with = if (is.na(best)) NA else kept[best], r2_joint = jt,
                            reason = if (keep && reason != "") paste(reason, "(kept: screen off)") else reason)
  }
  do.call(rbind, rows)
}

# Internal: squared SEs without the part that all pixels share (the sensor offsets and landscape trends in
# the SEs of fit_trends(): equal for every pixel, so they say nothing about which pixel is better known),
# taken as the 2 % quantile of the squared SEs
local_se2 <- function(se) {
  s2 <- se^2
  pmax(s2 - stats::quantile(s2, 0.02, na.rm = TRUE), 0)
}

# Internal: precision weights bounded to 0.2-5 x their median (a few pixels with tiny SEs must not decide
# the fit), scaled to mean 1
bound_weights <- function(w, ratio = 5) {
  m <- stats::median(w, na.rm = TRUE)
  w <- pmin(pmax(w, m / ratio), m * ratio)
  w / mean(w)
}

# Internal: WorldCover codes as labels
landcover_label <- function(code) {
  lab <- c(`10` = "tree", `20` = "shrub", `30` = "grass", `40` = "cropland", `50` = "built", `60` = "bare",
           `70` = "snow_ice", `80` = "water", `90` = "wetland", `95` = "mangrove", `100` = "moss_lichen")
  out <- unname(lab[as.character(code)])
  out[is.na(out)] <- "other"
  out
}

# Internal: the typical value matching each trend-type response (same index and metric), by name
typical_for <- function(cube, resp) {
  out <- list()
  for (rn in resp$names) {
    v <- sub("_.*$", "", rn); m <- sub("^[^_]+_", "", rn)
    mt <- switch(m, spring_shift = "up_doy", autumn_shift = "down_doy", amplitude_rel = "amplitude",
                 change_total = "mean", m)
    f <- ruska_file(cube, paste0("trend_", v, ".tif"))
    if (!file.exists(f)) f <- ruska_file(cube, paste0("metrics_", v, ".tif"))
    if (resp$response == "relchange") f <- ruska_file(cube, paste0("relchange_", v, ".tif"))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    lay <- paste0("typical_", mt)
    if (!lay %in% names(r)) lay <- "typical_mean"
    if (lay %in% names(r)) out[[rn]] <- terra::values(r[[lay]], mat = FALSE)
  }
  out
}

# Internal: edf, F / chi2 and p of each term (smooths), and the land-cover test
term_table <- function(sm, labels, facs = character(0)) {
  st <- as.data.frame(sm$s.table)
  nm <- sub("^s\\((.*)\\)$", "\\1", rownames(st)); nm[nm == "east,north"] <- "location"
  out <- data.frame(term = nm, edf = st$edf, stat = st[, 3], p = st[, 4])
  for (f in facs) if (!is.null(sm$pTerms.table) && f %in% rownames(sm$pTerms.table)) {
    pt <- sm$pTerms.table[f, ]
    out <- rbind(out, data.frame(term = f, edf = pt[["df"]], stat = pt[[2]], p = pt[[3]]))
  }
  out
}

# Internal: R2 of out-of-fold predictions by spatial blocks (weighted), for the full model, the model
# without the location smooth and the location smooth alone
block_cv <- function(D, terms, labels, spatial, folds, fit_w, k_spatial = 10) {
  ub <- unique(D$block)
  if (length(ub) < folds * 2) return(c(full = NA, no_location = NA, location_only = NA))
  fb <- sample(rep_len(seq_len(folds), length(ub)))
  fold <- fb[match(D$block, ub)]
  sets <- list(full = terms, no_location = terms[labels != "location"],
               location_only = paste0("s(east, north, k = ", k_spatial, ")"))
  vapply(names(sets), function(s) {
    tt <- sets[[s]]
    if (is.null(tt) || !length(tt)) return(NA_real_)
    pred <- rep(NA_real_, nrow(D))
    for (f in seq_len(folds)) {
      tr <- fold != f
      mm <- tryCatch(fit_w(tt, D[tr, ], D$w[tr]), error = function(e) NULL)
      if (is.null(mm)) next
      te <- D[!tr, ]
      for (f in intersect(c("landcover", "treeline_belt"), names(te))) te[[f]][!te[[f]] %in% levels(droplevels(D[[f]][tr]))] <- NA
      pred[!tr] <- tryCatch(stats::predict(mm, te), error = function(e) NA)
    }
    k <- is.finite(pred)
    1 - sum(D$w[k] * (D$y[k] - pred[k])^2) / sum(D$w[k] * (D$y[k] - stats::weighted.mean(D$y[k], D$w[k]))^2)
  }, numeric(1))
}

# Internal: partial effects of each smooth over the 2-98 % range of its predictor (others at their
# medians), with 95 % bands; land-cover effects against the reference class
response_shapes <- function(m, D, cont, facs = character(0), bv = NULL) {
  base <- as.data.frame(lapply(D[, c(cont, "east", "north"), drop = FALSE], stats::median))
  for (f in facs) base[[f]] <- factor(levels(D[[f]])[1], levels(D[[f]]))
  q <- if (is.null(bv)) 1.96 else stats::qt(0.975, bv$n_blocks - 1)
  # SE of a term: that of the block covariance, but never below mgcv's for independent pixels
  term_se <- function(nd, se, j) {
    if (is.null(bv) || !length(j)) return(se)
    X <- stats::predict(m, nd, type = "lpmatrix")[, j, drop = FALSE]
    pmax(se, sqrt(pmax(rowSums((X %*% bv$V[j, j, drop = FALSE]) * X), 0)))
  }
  out <- list()
  for (v in cont) {
    g <- seq(stats::quantile(D[[v]], 0.02), stats::quantile(D[[v]], 0.98), length.out = 50)
    nd <- base[rep(1, length(g)), , drop = FALSE]
    nd[[v]] <- g
    pt <- stats::predict(m, nd, type = "terms", se.fit = TRUE)
    col <- paste0("s(", v, ")")
    if (!col %in% colnames(pt$fit)) next
    sm <- m$smooth[[which(vapply(m$smooth, function(x) identical(x$term, v), logical(1)))[1]]]
    se <- term_se(nd, pt$se.fit[, col], sm$first.para:sm$last.para)
    out[[v]] <- data.frame(term = v, x = g, effect = pt$fit[, col], lo = pt$fit[, col] - q * se,
                           hi = pt$fit[, col] + q * se, level = NA_character_)
  }
  for (f in facs) {
    lv <- levels(D[[f]])
    nd <- base[rep(1, length(lv)), , drop = FALSE]
    nd[[f]] <- factor(lv, lv)
    pt <- stats::predict(m, nd, type = "terms", se.fit = TRUE)
    if (f %in% colnames(pt$fit)) {
      se <- term_se(nd, pt$se.fit[, f], which(names(stats::coef(m)) %in% paste0(f, lv)))
      out[[f]] <- data.frame(term = f, x = NA, effect = pt$fit[, f], lo = pt$fit[, f] - q * se,
                             hi = pt$fit[, f] + q * se, level = lv)
    }
  }
  do.call(rbind, out)
}

# Internal: covariance of the coefficients of a weighted additive model (Gaussian, mgcv) whose residuals
# are alike within spatial blocks: the block jackknife (coefficients without each block in turn, exact
# without refitting for given smoothing parameters), plus the smoothing bias as in mgcv's Bayesian
# covariance (Vp - Ve). With independent pixels assumed, 95 % bands of partial effects held the simulated
# truth in only 17-37 % of cases (residuals correlated over 120-480 m, 10 000 pixels, 48 blocks of 1 km);
# with this covariance in 83-91 %. NULL with fewer than 5 blocks.
block_vcov <- function(m, w, block) {
  ix <- split(seq_along(block), block)
  G <- length(ix)
  B <- m$Vp / m$sig2                                # inverse of the penalised system X'WX + S
  P <- tryCatch(solve(B), error = function(e) NULL)
  if (G < 5 || is.null(P)) return(NULL)
  X <- stats::predict(m, type = "lpmatrix")
  r <- as.numeric(m$y - m$fitted.values)
  d <- vapply(ix, function(i) {
    Xw <- X[i, , drop = FALSE] * w[i]
    u <- crossprod(Xw, r[i])
    # (a class found in one block only cannot be estimated without it: first-order change instead)
    tryCatch(solve(P - crossprod(Xw, X[i, , drop = FALSE]), u, tol = 1e-10), error = function(e) B %*% u)[, 1]
  }, numeric(ncol(X)))
  list(V = tcrossprod(d) * (G - 1) / G + (m$Vp - m$Ve), n_blocks = G)
}

# Internal: mgcv's summary with the block covariance (tests of the terms)
block_summary <- function(m, bv) {
  m$Vp <- m$Ve <- bv$V
  summary(m)
}

# Internal: raw pattern of the response along each predictor: weighted means in 10 quantile bins (classes for
# land cover), centred as the partial effects are (smooths on the weighted mean, land cover on the reference
# class), with 95 % bands from the weighted SD
marginal_shapes <- function(D, cont, facs = character(0), bins = 10) {
  wm <- function(y, w) sum(w * y) / sum(w)
  mu <- wm(D$y, D$w)
  one <- function(g) {
    out <- lapply(split(seq_len(nrow(D)), g, drop = TRUE), function(i) {
      m <- wm(D$y[i], D$w[i])
      ne <- sum(D$w[i])^2 / sum(D$w[i]^2)
      se <- sqrt(sum(D$w[i] * (D$y[i] - m)^2) / sum(D$w[i]) / max(ne - 1, 1))
      # pixels of a block are alike: the SE of the mean from the blocks' sums
      b <- rowsum(D$w[i] * (D$y[i] - m), D$block[i])[, 1]
      if (length(b) > 1) se <- max(se, sqrt(sum(b^2) * length(b) / (length(b) - 1)) / sum(D$w[i]))
      c(m = m, se = se, n = length(i))
    })
    do.call(rbind, out)
  }
  res <- list()
  for (v in cont) {
    br <- unique(stats::quantile(D[[v]], seq(0, 1, length.out = bins + 1)))
    if (length(br) < 3) next
    g <- cut(D[[v]], br, include.lowest = TRUE)
    st <- one(g)
    xm <- tapply(D[[v]], g, stats::median)
    res[[v]] <- data.frame(term = v, x = as.numeric(xm[rownames(st)]), effect = st[, "m"] - mu,
                           lo = st[, "m"] - mu - 1.96 * st[, "se"], hi = st[, "m"] - mu + 1.96 * st[, "se"],
                           level = NA_character_)
  }
  for (f in facs) {
    st <- one(D[[f]])
    ref <- st[levels(D[[f]])[1], "m"]
    lv <- intersect(levels(D[[f]]), rownames(st))
    res[[f]] <- data.frame(term = f, x = NA, effect = st[lv, "m"] - ref,
                           lo = st[lv, "m"] - ref - 1.96 * st[lv, "se"], hi = st[lv, "m"] - ref + 1.96 * st[lv, "se"],
                           level = lv)
  }
  if (!length(res)) return(NULL)
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out
}

# Internal: write a summary table, replacing only the rows of the keys it holds (other responses of earlier
# calls stay); columns of either version are kept
merge_rows_csv <- function(f, x, key = "response") {
  if (file.exists(f)) {
    old <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(old) && key %in% names(old)) {
      old <- old[!old[[key]] %in% x[[key]], , drop = FALSE]
      if (nrow(old)) {
        cols <- union(names(x), names(old))
        for (cn in setdiff(cols, names(old))) old[[cn]] <- NA
        for (cn in setdiff(cols, names(x))) x[[cn]] <- NA
        x <- rbind(old[, cols], x[, cols])
      }
    }
  }
  utils::write.csv(x, f, row.names = FALSE)
  invisible(f)
}

# Internal: shape of each smooth in words: flat (band includes 0 everywhere), rising, falling, hump,
# valley, with the predictor value at the maximum
shape_description <- function(sh) {
  sh <- sh[is.na(sh$level), ]
  if (!nrow(sh)) return(data.frame(response = character(0), term = character(0), shape = character(0),
                                   effect_range = numeric(0), x_at_max = numeric(0)))
  do.call(rbind, lapply(split(sh, list(sh$response, sh$term), drop = TRUE), function(s) {
    e <- s$effect
    sig <- any(s$lo > 0 | s$hi < 0)
    imax <- which.max(e); imin <- which.min(e); nn <- length(e)
    inner <- function(i) i > 0.1 * nn && i < 0.9 * nn
    shape <- if (!sig) "flat" else if (inner(imax) && e[imax] - max(e[1], e[nn]) > 0.25 * diff(range(e))) "hump" else
      if (inner(imin) && min(e[1], e[nn]) - e[imin] > 0.25 * diff(range(e))) "valley" else
        if (e[nn] > e[1]) "rising" else "falling"
    data.frame(response = s$response[1], term = s$term[1], shape = shape, effect_range = diff(range(e)),
               x_at_max = s$x[imax])
  }))
}

# Internal: response-shape figures, one PNG per response (terms by unique importance)
drivers_plot <- function(cube, sh, imp, fit, response) {
  fd <- ruska_dirs(cube)$figures
  dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  for (rn in unique(sh$response)) {
    im <- imp[imp$response == rn & imp$term != "location", ]
    terms <- im$term[order(-im$unique_dev)]
    terms <- terms[terms %in% sh$term[sh$response == rn]]
    if (!length(terms)) next
    nc <- min(4, length(terms)); nr <- ceiling(length(terms) / nc)
    f <- file.path(fd, paste0("drivers_", response, "_", rn, ".png"))
    grDevices::png(f, width = 3.2 * nc, height = 2.8 * nr + 0.4, units = "in", res = 150)
    graphics::par(mfrow = c(nr, nc), mar = c(3.8, 3.8, 2.2, 0.8), mgp = c(2.2, 0.6, 0), oma = c(0.8, 0, 1.6, 0))
    s0 <- sh[sh$response == rn, ]
    if (is.null(s0$kind)) s0$kind <- "partial"
    # axis range from the partial bands and the raw means (a raw interval of a small class would squash
    # every panel; intervals beyond it are clipped)
    yl <- range(c(s0$lo[s0$kind == "partial"], s0$hi[s0$kind == "partial"], s0$effect[s0$kind == "marginal"]),
                na.rm = TRUE)
    grey <- "grey45"
    for (t in terms) {
      s <- s0[s0$term == t & s0$kind == "partial", ]
      g <- s0[s0$term == t & s0$kind == "marginal", ]
      u <- im$unique_dev[im$term == t]
      cc <- if ("concurvity" %in% names(im)) im$concurvity[im$term == t] else NA
      main <- sprintf("%s (%.1f %%)%s", t, 100 * u, if (isTRUE(cc > 0.9)) sprintf(", concurvity %.2f", cc) else "")
      if (all(!is.na(s$level))) {
        x <- seq_len(nrow(s))
        graphics::plot(x, s$effect, ylim = yl, xlim = c(0.6, length(x) + 0.4), xaxt = "n", pch = 19, xlab = "",
                       ylab = "effect", main = main, cex.main = 0.9, font.main = 1, col = "#1565C0")
        graphics::segments(x, s$lo, x, s$hi, col = "#1565C0")
        if (nrow(g)) {
          xg <- match(g$level, s$level) + 0.2
          graphics::points(xg, g$effect, pch = 1, col = grey)
          graphics::segments(xg, g$lo, xg, g$hi, col = grey)
        }
        graphics::axis(1, at = x, labels = s$level, las = 2, cex.axis = 0.7)
      } else {
        graphics::plot(s$x, s$effect, type = "n", ylim = yl, xlab = t, ylab = "effect", main = main,
                       cex.main = 0.9, font.main = 1)
        graphics::polygon(c(s$x, rev(s$x)), c(s$lo, rev(s$hi)), col = grDevices::adjustcolor("#1565C0", 0.25), border = NA)
        if (nrow(g)) {
          graphics::segments(g$x, g$lo, g$x, g$hi, col = grey)
          graphics::points(g$x, g$effect, pch = 1, col = grey, cex = 0.8)
        }
        graphics::lines(s$x, s$effect, col = "#1565C0", lwd = 2)
      }
      graphics::abline(h = 0, col = "grey60")
    }
    fr <- fit[fit$response == rn, ]
    graphics::mtext(sprintf("%s %s %d-%d: deviance explained %.2f, block-CV R2 %.2f (%s)", rn, response, fr$period_start,
                            fr$period_end, fr$dev_expl, fr$cv_r2, fr$units), outer = TRUE, cex = 0.85)
    graphics::mtext(paste("blue: partial effect (other predictors held fixed); grey circles: raw weighted means",
                          "(bins of the predictor; land cover against the reference class)"),
                    side = 1, outer = TRUE, cex = 0.6, line = -0.4, col = "grey30")
    grDevices::dev.off()
  }
  invisible(NULL)
}
