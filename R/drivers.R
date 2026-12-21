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
  list(names = nm, values = vals, se = ses, units = units, response = response)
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
#' change, Sen slopes) against the environment of each pixel ([site_predictors()]: topography, wetness,
#' streams and water, land cover and tree cover around, solar radiation, snow from snowman and snow trends
#' from kinos where they exist, elevation above the treeline where one was found, and for trends the
#' pixel's typical greenness). One generalised additive model per response (mgcv::bam):
#'
#' `y = intercept + landcover + s(x1) + ... + s(xp) [+ s(easting, northing)] + e`
#'
#' on a random sample of `n` pixels. Uncertainty: each pixel is weighted by its precision, 1 / (SE^2 +
#' tau^2), with tau^2 the spread of the true values around the model (estimated from the residuals) and
#' SE^2 without the part shared by all pixels (the sensor offsets and landscape trends in the SEs of
#' fit_trends(), taken as the 2 % quantile of the squared SEs), so poorly observed pixels count less;
#' the weights are bounded to 0.2-5 times their median, so that a few pixels cannot decide the fit. Spatial autocorrelation: the optional smooth of the coordinates
#' (`spatial`) takes up location effects that the predictors do not explain (predictor effects are then
#' those within the landscape, net of broad spatial patterns), and skill is judged by spatial block
#' cross-validation (`folds` folds of square blocks of `block_m`), which unlike the in-sample R2 is not
#' inflated by neighbouring pixels (with few blocks, e.g. 25 on a 5 km site, it is noisy; `n_blocks`). The p values of mgcv assume independent pixels and are optimistic.
#'
#' Reported per response: model fit (n, deviance explained, adjusted R2, block-CV R2 of the full model,
#' of the predictors without the location smooth and of the location smooth alone), variable importance
#' (deviance explained lost when the term is dropped, i.e. its unique contribution, and that of the term
#' alone), response shapes (partial effects with 95 % bands over the 2-98 % range of each predictor, and
#' a short description: rising, falling, hump, valley) and concurvity (mgcv's estimate, and the worst case).
#'
#' Partial effects are conditional on the other predictors. Where predictors overlap (land cover, tree
#' cover around, elevation above the treeline and location often describe the same forest belt) a partial
#' effect can even have the opposite sign of the raw pattern: at the Kilpisjarvi Landsat subset tree pixels
#' had the lowest raw NDVI mean trend (median -0.001 per decade vs +0.008 for grass and moss / lichen), but
#' a positive partial effect, because the treeline term already took the forest's lower trend. So the
#' figures and the `shapes` table (`kind` "marginal") also give the raw pattern: weighted means of the
#' response in bins of each predictor (per class for land cover). Read a partial effect as "with the
#' others held fixed", and the importance (unique deviance) of overlapping terms as small by construction.
#'
#' @param cube A cube (or its directory) after the step that made the responses ([fit_trends()], [fit_pixels()], [sen_trends()] or [relative_change()]). [site_predictors()] runs when its file is missing or stale; run [find_treeline()] first to have `dz_treeline`.
#' @param response `"trend"` (default), `"typical"`, `"relchange"` or `"sen"`.
#' @param vars Indices (e.g. `c("ndvi", "nirv")`).
#' @param metrics Metrics (default [analysis_metrics()]).
#' @param predictors Predictor names (default: all of [site_predictors()] that vary, with
#'   `dz_treeline` replacing `elevation` where a treeline was found, and the pixel's typical value of the
#'   same index and metric for trend-type responses).
#' @param extra Named list of extra predictor rasters (SpatRaster or file), resampled to the cube grid
#'   (e.g. grazing pressure, geology, soil).
#' @param n Pixels sampled.
#' @param k Basis size of each smooth.
#' @param spatial Add the location smooth s(easting, northing).
#' @param k_spatial Basis size of the location smooth (default: about one per 4 km2 of the site, 10-60, so
#'   that it takes up broad patterns, not the local ones that the predictors describe).
#' @param block_m,folds Spatial block cross-validation.
#' @param importance Refit without each term (unique importance) and with each term alone.
#' @param min_share Land-cover classes with fewer pixels are pooled as "other".
#' @param plot Write the response shapes to `summary/figures/`.
#' @param seed Random seed.
#' @return A list: `fit`, `importance`, `shapes` (`kind` "partial" or "marginal"), `models` (the mgcv fits),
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
                             metrics = NULL, predictors = NULL, extra = NULL, n = 30000, k = 6, spatial = TRUE,
                             k_spatial = NULL, block_m = 1000, folds = 5, importance = TRUE, min_share = 0.01,
                             plot = TRUE, seed = 1) {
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
  if (is.null(k_spatial)) {
    e <- cube$meta$extent
    k_spatial <- as.integer(min(60, max(10, round((e[2] - e[1]) * (e[4] - e[3]) / 4e6))))
  }
  masked <- read_water_mask(cube, 1, cube$meta$nrow)
  if (is.null(masked)) masked <- rep(FALSE, nrow(P))
  has_tl <- "dz_treeline" %in% names(P) && file.exists(ruska_file(cube, "treeline.csv")) &&
    isTRUE(as.logical(utils::read.csv(ruska_file(cube, "treeline.csv"))$detected[1]))
  if (is.null(predictors)) {
    predictors <- setdiff(names(P), c("landcover", if (has_tl) "elevation" else "dz_treeline"))
    if (response != "trend") predictors <- setdiff(predictors, grep("^kinos_", predictors, value = TRUE))
    predictors <- c(predictors, if ("landcover" %in% names(P)) "landcover", names(extra))
    predictors <- unique(predictors)
  }
  # the pixel's typical value of the same index and metric (where greenness starts from)
  typ <- if (response %in% c("trend", "sen", "relchange")) typical_for(cube, resp) else NULL
  set.seed(seed)
  blocks <- paste(floor(xy[, 1] / block_m), floor(xy[, 2] / block_m))
  out_fit <- list(); out_imp <- list(); out_sh <- list(); models <- list()
  for (j in seq_along(resp$names)) {
    rn <- resp$names[j]
    y <- resp$values[[j]]; se <- resp$se[[j]]
    X <- P[, intersect(predictors, names(P)), drop = FALSE]
    if (!is.null(typ) && !is.null(typ[[rn]])) X$typical <- typ[[rn]]
    ok <- is.finite(y) & !masked
    cont <- setdiff(names(X), "landcover")
    # predictors missing for most pixels or (nearly) constant are left out
    keep <- vapply(cont, function(v) {
      x <- X[[v]][ok]
      mean(is.finite(x)) >= 0.8 && length(unique(stats::na.omit(signif(x, 4)))) >= 10
    }, logical(1))
    cont <- cont[keep]
    ok <- ok & stats::complete.cases(X[, cont, drop = FALSE])
    if ("landcover" %in% names(X)) ok <- ok & !is.na(X$landcover)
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
    terms <- c(if (use_lc) "landcover", paste0("s(", cont, ", k = ", k, ")"),
               if (spatial) paste0("s(east, north, k = ", k_spatial, ")"))
    labels <- c(if (use_lc) "landcover", cont, if (spatial) "location")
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
    st <- term_table(sm, labels, use_lc)
    imp <- merge(imp, st, by = "term", all.x = TRUE, sort = FALSE)
    # concurvity: mgcv's "estimate" (how much of the term the other terms can reproduce; the "worst"
    # measure is near 1 for almost every term once the location smooth is in, kept as concurvity_worst)
    cm <- tryCatch(mgcv::concurvity(m, full = TRUE), error = function(e) NULL)
    if (!is.null(cm)) {
      cn <- sub("^s\\((.*)\\)$", "\\1", colnames(cm)); cn[cn == "east,north"] <- "location"
      imp$concurvity <- unname(cm["estimate", match(imp$term, cn)])
      imp$concurvity_worst <- unname(cm["worst", match(imp$term, cn)])
    }
    imp$unique_share <- imp$unique_dev / sum(pmax(imp$unique_dev, 0), na.rm = TRUE)
    imp <- imp[order(-imp$unique_dev), ]
    # spatial block cross-validation
    cv <- block_cv(D, terms, labels, spatial, folds, fit_w)
    fit_row <- data.frame(response = rn, response_type = response, units = resp$units[j], n = nrow(D), k_spatial = if (spatial) k_spatial else NA,
                          n_available = sum(ok), n_blocks = length(unique(D$block)), dev_expl = dev_full, r2_adj = sm$r.sq, cv_r2 = cv["full"],
                          cv_r2_no_location = cv["no_location"], cv_r2_location_only = cv["location_only"],
                          weighted = has_se, tau = sqrt(tau2), mean_se = if (has_se) mean(D$se) else NA,
                          predictors = paste(c(if (use_lc) "landcover", cont), collapse = ";"), row.names = NULL)
    shapes <- response_shapes(m, D, cont, use_lc)
    shapes <- cbind(response = rn, kind = "partial", shapes)
    # the raw (marginal) pattern beside each partial effect: with collinear predictors (land cover, tree cover,
    # elevation above the treeline, location) a partial effect can have the opposite sign of the raw pattern
    mg <- marginal_shapes(D, cont, use_lc)
    if (!is.null(mg)) shapes <- rbind(shapes, cbind(response = rn, kind = "marginal", mg))
    out_fit[[rn]] <- fit_row; out_imp[[rn]] <- imp; out_sh[[rn]] <- shapes; models[[rn]] <- m
    top <- head(imp$term[imp$term != "location"], 3)
    message(sprintf("%s: n %d, deviance explained %.2f, block-CV R2 %.2f (without location %.2f); strongest: %s",
                    rn, nrow(D), dev_full, cv["full"], cv["no_location"], paste(top, collapse = ", ")))
  }
  fit <- do.call(rbind, out_fit); imp <- do.call(rbind, out_imp); sh <- do.call(rbind, out_sh)
  if (is.null(fit)) return(invisible(NULL))
  rownames(fit) <- rownames(imp) <- rownames(sh) <- NULL
  desc <- shape_description(sh[sh$kind == "partial", ])
  imp <- merge(imp, desc, by = c("response", "term"), all.x = TRUE, sort = FALSE)
  imp <- imp[order(imp$response, -imp$unique_dev), ]
  dd <- file.path(ruska_dirs(cube)$summary, "drivers")
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
  # tables are merged by response, so that a later call for other metrics or indices keeps the earlier rows
  for (x in list(list(fit, "fit"), list(imp, "importance"), list(sh, "shapes"))) {
    f <- file.path(dd, paste0("drivers_", response, "_", x[[2]], ".csv"))
    merge_rows_csv(f, cbind(site = cube$meta$site_name, x[[1]]), key = "response")
  }
  if (plot) drivers_plot(cube, sh, imp, fit, response)
  invisible(list(fit = fit, importance = imp, shapes = sh, models = models))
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
term_table <- function(sm, labels, use_lc) {
  st <- as.data.frame(sm$s.table)
  nm <- sub("^s\\((.*)\\)$", "\\1", rownames(st)); nm[nm == "east,north"] <- "location"
  out <- data.frame(term = nm, edf = st$edf, stat = st[, 3], p = st[, 4])
  if (use_lc && !is.null(sm$pTerms.table) && "landcover" %in% rownames(sm$pTerms.table)) {
    pt <- sm$pTerms.table["landcover", ]
    out <- rbind(out, data.frame(term = "landcover", edf = pt[["df"]], stat = pt[[2]], p = pt[[3]]))
  }
  out
}

# Internal: R2 of out-of-fold predictions by spatial blocks (weighted), for the full model, the model
# without the location smooth and the location smooth alone
block_cv <- function(D, terms, labels, spatial, folds, fit_w) {
  ub <- unique(D$block)
  if (length(ub) < folds * 2) return(c(full = NA, no_location = NA, location_only = NA))
  fb <- sample(rep_len(seq_len(folds), length(ub)))
  fold <- fb[match(D$block, ub)]
  sets <- list(full = terms, no_location = terms[labels != "location"],
               location_only = if (spatial) terms[labels == "location"] else NULL)
  vapply(names(sets), function(s) {
    tt <- sets[[s]]
    if (is.null(tt) || !length(tt)) return(NA_real_)
    pred <- rep(NA_real_, nrow(D))
    for (f in seq_len(folds)) {
      tr <- fold != f
      mm <- tryCatch(fit_w(tt, D[tr, ], D$w[tr]), error = function(e) NULL)
      if (is.null(mm)) next
      te <- D[!tr, ]
      if ("landcover" %in% names(te)) te$landcover[!te$landcover %in% levels(droplevels(D$landcover[tr]))] <- NA
      pred[!tr] <- tryCatch(stats::predict(mm, te), error = function(e) NA)
    }
    k <- is.finite(pred)
    1 - sum(D$w[k] * (D$y[k] - pred[k])^2) / sum(D$w[k] * (D$y[k] - stats::weighted.mean(D$y[k], D$w[k]))^2)
  }, numeric(1))
}

# Internal: partial effects of each smooth over the 2-98 % range of its predictor (others at their
# medians), with 95 % bands; land-cover effects against the reference class
response_shapes <- function(m, D, cont, use_lc) {
  base <- as.data.frame(lapply(D[, c(cont, "east", "north"), drop = FALSE], stats::median))
  if (use_lc) base$landcover <- factor(levels(D$landcover)[1], levels(D$landcover))
  out <- list()
  for (v in cont) {
    g <- seq(stats::quantile(D[[v]], 0.02), stats::quantile(D[[v]], 0.98), length.out = 50)
    nd <- base[rep(1, length(g)), , drop = FALSE]
    nd[[v]] <- g
    pt <- stats::predict(m, nd, type = "terms", se.fit = TRUE)
    col <- paste0("s(", v, ")")
    if (!col %in% colnames(pt$fit)) next
    out[[v]] <- data.frame(term = v, x = g, effect = pt$fit[, col], lo = pt$fit[, col] - 1.96 * pt$se.fit[, col],
                           hi = pt$fit[, col] + 1.96 * pt$se.fit[, col], level = NA_character_)
  }
  if (use_lc) {
    lv <- levels(D$landcover)
    nd <- base[rep(1, length(lv)), , drop = FALSE]
    nd$landcover <- factor(lv, lv)
    pt <- stats::predict(m, nd, type = "terms", se.fit = TRUE)
    if ("landcover" %in% colnames(pt$fit)) {
      out$landcover <- data.frame(term = "landcover", x = NA, effect = pt$fit[, "landcover"],
                                  lo = pt$fit[, "landcover"] - 1.96 * pt$se.fit[, "landcover"],
                                  hi = pt$fit[, "landcover"] + 1.96 * pt$se.fit[, "landcover"], level = lv)
    }
  }
  do.call(rbind, out)
}

# Internal: raw pattern of the response along each predictor: weighted means in 10 quantile bins (classes for
# land cover), centred as the partial effects are (smooths on the weighted mean, land cover on the reference
# class), with 95 % bands from the weighted SD
marginal_shapes <- function(D, cont, use_lc, bins = 10) {
  wm <- function(y, w) sum(w * y) / sum(w)
  mu <- wm(D$y, D$w)
  one <- function(g) {
    out <- lapply(split(seq_len(nrow(D)), g, drop = TRUE), function(i) {
      m <- wm(D$y[i], D$w[i])
      ne <- sum(D$w[i])^2 / sum(D$w[i]^2)
      se <- sqrt(sum(D$w[i] * (D$y[i] - m)^2) / sum(D$w[i]) / max(ne - 1, 1))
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
  if (use_lc) {
    st <- one(D$landcover)
    ref <- st[levels(D$landcover)[1], "m"]
    lv <- intersect(levels(D$landcover), rownames(st))
    res$landcover <- data.frame(term = "landcover", x = NA, effect = st[lv, "m"] - ref,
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
  sh <- sh[sh$term != "landcover", ]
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
      if (t == "landcover") {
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
    graphics::mtext(sprintf("%s %s: deviance explained %.2f, block-CV R2 %.2f (%s)", rn, response, fr$dev_expl, fr$cv_r2,
                            fr$units), outer = TRUE, cex = 0.85)
    graphics::mtext(paste("blue: partial effect (other predictors held fixed); grey circles: raw weighted means",
                          "(bins of the predictor; land cover against the reference class)"),
                    side = 1, outer = TRUE, cex = 0.6, line = -0.4, col = "grey30")
    grDevices::dev.off()
  }
  invisible(NULL)
}
