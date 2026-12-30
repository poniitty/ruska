# Climate response of greenness: sensitivities, climate-explained and unexplained trends, stability.

#' Candidate climate models of each response
#'
#' Each response has a base set of climate variables, chosen beforehand for what drives it in seasonal
#' (tundra, alpine) vegetation, and optional groups (time lags, winter conditions) that are tested by
#' cross-validation at landscape level. The candidates are the base set with every combination of the
#' groups. Features are those of [climate_features()].
#'
#' * `spring_shift` (green-up timing): melt-out and the warmth after it; optional frost after melt-out.
#' * `autumn_shift` (senescence timing): autumn and summer warmth; optional melt-out (a long season ends
#'   earlier).
#' * `peak`, `mean` (greenness level): melt-out and summer warmth; optional the previous summer's warmth
#'   (buds and shoots form a year ahead), winter conditions (thaws and rain on snow, which damage evergreen
#'   shrubs) and summer moisture (vapour pressure deficit and precipitation). Moisture is optional rather
#'   than in the base set because vapour pressure deficit follows temperature closely (r 0.77 at
#'   Kilpisjarvi): together they are estimated only where cross-validation shows that moisture adds.
#'
#' @return A named list (per response) of lists: `base` (features) and optional named groups.
#' @examples
#' str(default_climate_models())
#' @export
default_climate_models <- function() {
  level <- list(base = c("melt", "t_summer"), lag = "t_summer_prev", winter = c("winter_thaw", "winter_rain"),
                moisture = c("vpd_summer", "p_summer"))
  list(spring_shift = list(base = c("melt", "t_spring"), frost = "frost"),
       autumn_shift = list(base = c("t_autumn", "t_summer"), melt = "melt"),
       peak = level, mean = level)
}

#' Climate response of every pixel: sensitivity, attribution and stability
#'
#' Relates each pixel's yearly greenness (the season-year metrics of [fit_pixels()], with their standard
#' errors) to climate (kinos' weather and snow, [climate_features()]), after the phenology has been fitted
#' without any climate input. Per response (green-up and senescence timing, peak and season-mean greenness):
#'
#' 1. **Which climate variables matter, at landscape level.** The landscape's yearly anomalies (pixel
#'    anomalies averaged over a sample of pixels) are regressed on the landscape's climate anomalies and a
#'    linear trend, for every candidate model ([default_climate_models()]). Models are compared by
#'    cross-validation over blocks of `cv_block` consecutive years, as skill over a trend-only model; the
#'    model with the fewest terms within one standard error of the best skill is selected (with 25-40
#'    years the best skill alone picks chance terms). A permutation test (climate years shuffled in blocks of
#'    `perm_block` years, the whole selection repeated) gives the chance of the best skill without any climate signal.
#'    `max_vif` flags candidates whose terms are collinear.
#' 2. **Pixel sensitivities.** Every pixel gets a weighted regression of its yearly values on the
#'    climate variables of the selected model and a linear trend: weights 1 / (standard error^2 + residual
#'    variance of the pixel), the residual variance estimated iteratively. Each optional group that was not
#'    selected (e.g. the lag) is tested on top of it, so that its maps show where it matters even where the
#'    landscape as a whole does not need it (`_added`, `_added_z`). Coefficients are shrunk towards their cluster's mean by empirical
#'    Bayes (the spread between pixels beyond their standard errors), so noisy pixels are not mistaken for
#'    sensitive ones; raw z-values are kept.
#' 3. **Attribution of the trend.** Sensitivities come from the year-to-year variation around the trend
#'    (the trend term is in the model), so the observed trend splits exactly into a climate-expected part
#'    (sensitivity x the trend of each climate variable) and an unexplained part (the trend term).
#'    "Unexplained" means not explained by the year-to-year climate sensitivity: grazing, people, disturbance,
#'    but also slow vegetation change that lags climate by decades, and any error of the sensor correction.
#'    It is therefore not the same as "non-climatic": errors in the climate variables (melt-out dates,
#'    reanalysis weather) also pull the sensitivities, and with them the climate-expected part, towards
#'    zero, and the sensitivity to a warm year need not equal the response to decades of warming.
#'    The standard error of the unexplained trend allows for runs of good and bad years that the weather does not
#'    explain (lag-1 autocorrelation of the residuals).
#' 4. **Stability.** Per pixel the standard deviation of the climate-driven part, the residual standard
#'    deviation beyond measurement error (erratic variation), the climate share of the year-to-year variance
#'    and the lag-1 autocorrelation of the residuals (slow return to the typical state).
#'
#' The climate series is one per landscape (plus each pixel's snow and windows), so pixels differ in how
#' they respond to a shared forcing; with 25-40 years a model can carry only a few terms, which is why the
#' variables are fixed beforehand and selection happens at landscape level only.
#'
#' @param cube A cube (or its directory) after [fit_pixels()] (with `n_draws > 0` for standard errors) and
#'   kinos' weather and snow maps for the site.
#' @param var Index (default NDVI).
#' @param responses Responses (season-year metrics of [fit_pixels()]).
#' @param models Candidate models per response ([default_climate_models()]).
#' @param kinos The result of [read_kinos()] (read when NULL).
#' @param year_range First and last season-year; `NULL` (default) the period of [trend_period()] (all years if none
#'   qualifies), `"all"` every season-year.
#' @param min_support Kept observations a pixel-year needs to enter (`<year>_n` of support.tif).
#' @param min_years Years a pixel needs beyond the number of coefficients.
#' @param min_share Years enter the landscape model when at least this share of the sampled pixels has data.
#' @param min_pixel_share,min_land_years A response is modelled only when at least this share of the sampled
#'   pixels has it (with `min_years` years) and the landscape series has at least this many usable years
#'   (defaults 0.75, as for the landscape timing trends, and 10): e.g. timing that fit_pixels() left out
#'   where the season does not repeat.
#' @param sample Pixels sampled for the landscape models.
#' @param cv_block Length of the blocks of consecutive years left out in cross-validation.
#' @param n_perm Permutations of the climate years.
#' @param perm_block Years are permuted in blocks of this many consecutive years (default 4; 1: single years).
#'   Good and bad years come in runs in the greenness and in the weather, so single years are not
#'   exchangeable: with a lag-1 autocorrelation of 0.5 in both and no climate signal, single-year
#'   permutations gave p <= 0.06 in 15 % of simulated cases, blocks of 4 in 6 %.
#' @param max_vif Candidates whose terms have a larger variance inflation factor (collinear climate
#'   variables) cannot be selected.
#' @param rows_per_block Rows of the cube per block of pixel fits.
#' @param seed Random seed (sample and permutations).
#' @param suffix Appended to the output names.
#' @return A list (also `results/climate.rds`): `landscape` (per response and candidate model: terms,
#'   cross-validated skill, permutation p, coefficients with standard errors from the landscape series,
#'   observed, climate-expected and unexplained landscape trends), `clusters` (shrinkage means and spreads),
#'   `pixels` (pixel summaries per response), `features`. Rasters `results/climate_<var>.tif`: per response
#'   `<response>_<feature>` (shrunk sensitivity per unit of the feature), `_se`, `_z` (raw), `_std` (effect
#'   of a one-standard-deviation year), `<response>_trend_obs`, `_trend_climate`, `_trend_unexplained`
#'   (per decade) and `_trend_unexplained_se`, `_climate_sd`, `_resid_sd`, `_climate_share`, `_resid_ac1`,
#'   `_n_years`; for terms of groups not selected `<response>_<feature>_added` and `_added_z`; `snow_imputed`
#'   (1 where kinos had no snow and [read_kinos()] filled it: melt-out there is the open ground's nearby, so
#'   read their snow sensitivities with that in mind). Tables
#'   `summary/climate_landscape_<var>.csv` (all candidates, `selected`), `summary/climate_terms_<var>.csv`
#'   (pixel medians and shares with |z| > 2, `in_model` FALSE for added terms) and
#'   `summary/climate_pixels_<var>.csv` (pixel medians of the trend split and stability).
#' @examples
#' \dontrun{
#' fit_pixels(cube, n_draws = 10)          # yearly metrics with standard errors
#' cr <- climate_response(cube)            # needs kinos' weather and snow maps of the site
#' cr$landscape[cr$landscape$selected, ]
#' }
#' @export
climate_response <- function(cube, var = "ndvi", responses = c("spring_shift", "autumn_shift", "peak", "mean"),
                             models = default_climate_models(), kinos = NULL, year_range = NULL,
                             min_support = 2, min_years = 8, min_share = 0.2, min_pixel_share = 0.75, min_land_years = 10,
                             sample = 20000, cv_block = 3,
                             n_perm = 99, max_vif = 10, rows_per_block = 40, seed = 1, suffix = "", perm_block = 4) {
  cube <- open_cube(cube)
  if (is.null(kinos)) kinos <- read_kinos(cube)
  responses <- intersect(responses, names(models))
  mr <- terra::rast(ruska_file(cube, paste0("metrics_", var, ".tif")))
  uf <- ruska_file(cube, paste0("uncertainty_", var, ".tif"))
  ur <- if (file.exists(uf)) terra::rast(uf) else NULL
  if (is.null(ur)) warning("no uncertainty_", var, ".tif (fit_pixels(n_draws = 0)): all pixel-years weighted alike")
  sr <- terra::rast(ruska_file(cube, "support.tif"))
  axis <- season_axis(cube)
  years <- axis$years
  if (identical(year_range, "all")) {
    year_range <- NULL
  } else if (is.null(year_range)) {
    # the years with enough data, as for the trends (trend_period()); all years if no period qualifies
    tp <- trend_period(cube)
    if (tp$ok) year_range <- c(tp$start, tp$end)
  }
  if (!is.null(year_range)) years <- years[years >= year_range[1] & years <= year_range[2]]
  years <- years[paste0(years, "_", responses[1]) %in% names(mr)]
  wl <- terra::values(terra::rast(ruska_file(cube, "water.tif"))[["water_mask"]])[, 1]
  cl <- terra::values(terra::rast(ruska_file(cube, "cluster.tif")))[, 1]
  nr <- terra::nrow(mr); nc <- terra::ncol(mr)
  land <- which((is.na(wl) | wl == 0) & !is.na(cl) & cl > 0)
  set.seed(seed)
  samp <- if (length(land) > sample) sort(sample(land, sample)) else land

  readY <- function(cells, resp) {
    rows <- range((cells - 1) %/% nc + 1)
    take <- function(r, nm) {
      ok <- nm %in% names(r)
      out <- matrix(NA_real_, length(cells), length(nm))
      if (any(ok)) {
        v <- terra::values(r[[nm[ok]]], row = rows[1], nrows = diff(rows) + 1)
        out[, ok] <- v[cells - (rows[1] - 1) * nc, , drop = FALSE]
      }
      out
    }
    Y <- take(mr, paste0(years, "_", resp))
    S <- if (!is.null(ur)) take(ur, paste0(years, "_", resp, "_se")) else matrix(0, length(cells), length(years))
    N <- take(sr, paste0(years, "_n"))
    Y[is.na(N) | N < min_support] <- NA
    S[!is.finite(S)] <- NA
    list(Y = Y, S = S)
  }

  # ---- 1. landscape models from a sample of pixels
  message("Climate features of ", length(samp), " sampled pixels")
  cf <- climate_features(cube, kinos, var = var, cells = samp, years = years)
  t10 <- (years - mean(years)) / 10
  landscape <- list(); cv_store <- list(); skipped <- list()
  for (resp in responses) {
    D <- readY(samp, resp)
    ok_px <- rowSums(!is.na(D$Y)) >= min_years
    Ya <- D$Y[ok_px, , drop = FALSE]
    Ya <- Ya - rowMeans(Ya, na.rm = TRUE)
    share <- colMeans(!is.na(D$Y[ok_px, , drop = FALSE]))
    y_land <- colMeans(Ya, na.rm = TRUE)
    terms_all <- unique(unlist(models[[resp]]))
    Xl <- sapply(terms_all, function(f) {
      x <- cf$X[ok_px, , f, drop = FALSE][, , 1]
      x <- x - rowMeans(x, na.rm = TRUE)
      colMeans(x, na.rm = TRUE)
    })
    # features missing in most years are left out of this response's models: no snow maps (kinos without
    # them, or no seasonal snow at all: tropical mountains), so melt-out and winter features do not exist
    yr_ok <- share >= min_share & is.finite(y_land)
    usable <- if (any(yr_ok)) colMeans(is.finite(Xl[yr_ok, , drop = FALSE])) >= 0.5 else rep(TRUE, ncol(Xl))
    if (!all(usable)) {
      drop_f <- colnames(Xl)[!usable]
      mg <- lapply(models[[resp]], function(g) setdiff(g, drop_f))
      mg <- mg[names(mg) == "base" | lengths(mg) > 0]
      if (!length(mg$base) && length(mg) > 1) {           # the first optional group becomes the base
        mg$base <- mg[[2]]; mg[[2]] <- NULL
      }
      message(sprintf("%s: left out features without data in most years: %s", resp, paste(drop_f, collapse = ", ")))
      models[[resp]] <- mg
      Xl <- Xl[, usable, drop = FALSE]
    }
    if (!length(models[[resp]]$base)) {
      message("No climate model for ", resp, ": no climate feature with data")
      skipped[[resp]] <- data.frame(response = resp, share_pixels = mean(ok_px), n_years = 0)
      next
    }
    keep <- share >= min_share & is.finite(y_land) & stats::complete.cases(Xl)
    # a response that most pixels lack (timing where the season does not repeat from year to year:
    # fit_pixels(max_timing_sd); tropical mountains) or with too few landscape years gets no model
    if (mean(ok_px) < min_pixel_share || sum(keep) < min_land_years) {
      message(sprintf("No climate model for %s: %.0f %% of the sampled pixels have it, %d years usable",
                      resp, 100 * mean(ok_px), sum(keep)))
      skipped[[resp]] <- data.frame(response = resp, share_pixels = mean(ok_px), n_years = sum(keep))
      next
    }
    cands <- candidate_sets(models[[resp]])
    res <- landscape_select(y_land[keep], Xl[keep, , drop = FALSE], t10[keep], years[keep], cands, cv_block, max_vif)
    perm <- perm_skill(y_land[keep], Xl[keep, , drop = FALSE], t10[keep], years[keep], cands, cv_block,
                       n_perm, seed, perm_block)
    res$table <- cbind(response = resp, period_start = min(years[keep]), period_end = max(years[keep]),
                       res$table, n_years = sum(keep),
                       perm_p = (1 + sum(perm >= max(res$skill))) / (1 + length(perm)))
    landscape[[resp]] <- res
    cv_store[[resp]] <- data.frame(year = years, y = y_land, share = share, used = keep, Xl)
  }
  responses <- names(landscape)
  if (!length(responses)) {
    message("No climate models: no response has enough pixels and years")
    return(invisible(NULL))
  }
  land_tab <- do.call(rbind, lapply(landscape, function(r) r$table))
  rownames(land_tab) <- NULL

  # ---- 2-4. pixel fits by blocks of rows
  out <- list()
  for (resp in responses) out[[resp]] <- list()
  blocks <- split(seq_len(nr), ceiling(seq_len(nr) / rows_per_block))
  message("Pixel climate models: ", length(blocks), " blocks")
  for (b in seq_along(blocks)) {
    rr <- blocks[[b]]
    cells <- intersect((min(rr) - 1) * nc + seq_len(length(rr) * nc), land)
    if (!length(cells)) next
    cfb <- climate_features(cube, kinos, var = var, cells = cells, years = years)
    for (resp in responses) {
      D <- readY(cells, resp)
      sel <- landscape[[resp]]$table
      terms <- strsplit(sel$terms[sel$selected], " + ", fixed = TRUE)[[1]]
      fit <- pixel_climate_fit(D$Y, D$S, cfb$X[, , terms, drop = FALSE], t10, min_years)
      fit$cells <- cells
      # optional groups not selected at landscape level: tested on top of the selected model
      for (g in setdiff(names(models[[resp]]), "base")) {
        gt <- setdiff(models[[resp]][[g]], terms)
        if (!length(gt)) next
        fg <- pixel_climate_fit(D$Y, D$S, cfb$X[, , c(terms, gt), drop = FALSE], t10, min_years)
        fit$extra_beta <- cbind(fit$extra_beta, fg$beta[, gt, drop = FALSE])
        fit$extra_se <- cbind(fit$extra_se, fg$se[, gt, drop = FALSE])
      }
      out[[resp]][[b]] <- fit
    }
  }

  # shrinkage towards cluster means, rasters, summaries
  rf <- result_where(suffix)
  lay <- list(); clus <- list(); pix <- list(); terms_tab <- list()
  for (resp in responses) {
    F <- widen_trend_se(combine_fits(out[[resp]]))
    terms <- colnames(F$beta)
    clv <- cl[F$cells]
    sh <- eb_shrink(cbind(F$beta, trend_unexplained = F$c), cbind(F$se, trend_unexplained = F$c_se), clv)
    clus[[resp]] <- cbind(response = resp, sh$hyper)
    add <- function(nm, v) { x <- rep(NA_real_, nr * nc); x[F$cells] <- v; lay[[paste0(resp, "_", nm)]] <<- x }
    for (k in seq_along(terms)) {
      add(terms[k], sh$post[, k]); add(paste0(terms[k], "_se"), sh$post_se[, k])
      add(paste0(terms[k], "_z"), F$beta[, k] / F$se[, k]); add(paste0(terms[k], "_std"), sh$post[, k] * F$xsd[, k])
    }
    add("trend_obs", F$b_obs); add("trend_climate", F$b_obs - F$c)
    add("trend_unexplained", sh$post[, "trend_unexplained"]); add("trend_unexplained_se", sh$post_se[, "trend_unexplained"])
    add("climate_sd", F$climate_sd); add("resid_sd", F$resid_sd); add("climate_share", F$climate_share)
    add("resid_ac1", F$ac1); add("n_years", F$n)
    if (!is.null(F$extra_beta)) for (k in colnames(F$extra_beta)) {
      add(paste0(k, "_added"), F$extra_beta[, k]); add(paste0(k, "_added_z"), F$extra_beta[, k] / F$extra_se[, k])
    }
    ok <- is.finite(F$c)
    pix[[resp]] <- data.frame(response = resp, n_pixels = sum(ok),
      trend_obs = stats::median(F$b_obs[ok]), trend_climate = stats::median((F$b_obs - F$c)[ok]),
      trend_unexplained = stats::median(sh$post[ok, "trend_unexplained"]),
      share_unexplained_z2 = mean(abs(F$c[ok] / F$c_se[ok]) > 2, na.rm = TRUE),
      climate_share = stats::median(F$climate_share[ok], na.rm = TRUE),
      resid_sd = stats::median(F$resid_sd[ok], na.rm = TRUE), resid_ac1 = stats::median(F$ac1[ok], na.rm = TRUE))
    terms_tab[[resp]] <- data.frame(response = resp, term = terms,
      pixel_median = apply(sh$post[ok, terms, drop = FALSE], 2, stats::median),
      pixel_p10 = apply(sh$post[ok, terms, drop = FALSE], 2, stats::quantile, 0.1, names = FALSE),
      pixel_p90 = apply(sh$post[ok, terms, drop = FALSE], 2, stats::quantile, 0.9, names = FALSE),
      share_z2 = colMeans(abs(F$beta[ok, , drop = FALSE] / F$se[ok, , drop = FALSE]) > 2, na.rm = TRUE),
      std_median = apply(sh$post[ok, terms, drop = FALSE] * F$xsd[ok, , drop = FALSE], 2, stats::median, na.rm = TRUE),
      in_model = TRUE, row.names = NULL)
    if (!is.null(F$extra_beta)) {
      zx <- F$extra_beta[ok, , drop = FALSE] / F$extra_se[ok, , drop = FALSE]
      terms_tab[[resp]] <- rbind(terms_tab[[resp]], data.frame(response = resp, term = colnames(F$extra_beta),
        pixel_median = apply(F$extra_beta[ok, , drop = FALSE], 2, stats::median, na.rm = TRUE),
        pixel_p10 = apply(F$extra_beta[ok, , drop = FALSE], 2, stats::quantile, 0.1, na.rm = TRUE, names = FALSE),
        pixel_p90 = apply(F$extra_beta[ok, , drop = FALSE], 2, stats::quantile, 0.9, na.rm = TRUE, names = FALSE),
        share_z2 = colMeans(abs(zx) > 2, na.rm = TRUE), std_median = NA, in_model = FALSE, row.names = NULL))
    }
  }
  tmpl <- cube_template(cube)
  # pixels whose snow kinos left out (forests) and read_kinos() filled from the open ground nearby
  if (length(kinos$snow_imputed) == nr * nc) lay[["snow_imputed"]] <- ifelse(is.na(lay[[1]]), NA, as.numeric(kinos$snow_imputed))
  R <- terra::rast(tmpl, nlyrs = length(lay)); names(R) <- names(lay)
  terra::values(R) <- do.call(cbind, lay)
  terra::writeRaster(R, out_path(cube, paste0("climate_", var, suffix, ".tif"), rf), overwrite = TRUE,
                     gdal = result_gdal())
  terms_tab <- do.call(rbind, terms_tab); pix <- do.call(rbind, pix)
  # the season-years the pixel models could use (each pixel: its own years with data within them)
  terms_tab <- cbind(terms_tab[, 1, drop = FALSE], period_start = min(years), period_end = max(years), terms_tab[, -1, drop = FALSE])
  pix <- cbind(pix[, 1, drop = FALSE], period_start = min(years), period_end = max(years), pix[, -1, drop = FALSE])
  write_summary_csv(cube, land_tab, paste0("climate_landscape_", var, suffix, ".csv"))
  write_summary_csv(cube, terms_tab, paste0("climate_terms_", var, suffix, ".csv"))
  write_summary_csv(cube, pix, paste0("climate_pixels_", var, suffix, ".csv"))
  res <- list(landscape = land_tab, series = cv_store, terms = terms_tab, pixels = pix,
              skipped = if (length(skipped)) do.call(rbind, skipped),
              clusters = do.call(rbind, clus), features = cf$features, var = var, years = years,
              models = models, created = Sys.time())
  class(res) <- "ruska_climate"
  saveRDS(res, out_path(cube, paste0("climate", suffix, ".rds"), rf))
  invisible(res)
}

#' @export
print.ruska_climate <- function(x, ...) {
  cat("Climate response of", x$var, "over", min(x$years), "-", max(x$years), "\n")
  s <- x$landscape[x$landscape$selected, c("response", "model", "cv_skill", "perm_p")]
  print(s, row.names = FALSE)
  print(x$pixels, row.names = FALSE, digits = 3)
  invisible(x)
}

# Internal: base plus every combination of the optional groups
candidate_sets <- function(m) {
  g <- setdiff(names(m), "base")
  out <- list(base = m$base)
  if (length(g)) for (k in seq_along(g)) {
    cmb <- utils::combn(g, k, simplify = FALSE)
    for (cc in cmb) out[[paste(c("base", cc), collapse = "+")]] <- c(m$base, unlist(m[cc]))
  }
  out
}

# Internal: blocked cross-validated MSE of y ~ 1 + t + X (X may have no columns); with errors = TRUE the
# held-out errors per year
cv_mse <- function(y, X, t, years, block, errors = FALSE) {
  grp <- (years - min(years)) %/% block
  e <- rep(NA_real_, length(y))
  for (g in unique(grp)) {
    te <- grp == g; tr <- !te
    D <- cbind(1, t, X)
    if (sum(tr) <= ncol(D) + 2) next
    b <- tryCatch(qr.coef(qr(D[tr, , drop = FALSE]), y[tr]), error = function(e) NULL)
    if (is.null(b)) next
    b[is.na(b)] <- 0
    e[te] <- y[te] - D[te, , drop = FALSE] %*% b
  }
  if (errors) return(e)
  mean(e^2, na.rm = TRUE)
}

# Internal: compare candidate models of the landscape series
landscape_select <- function(y, X, t, years, cands, block, max_vif = 10) {
  m0 <- cv_mse(y, X[, 0, drop = FALSE], t, years, block)
  E <- vapply(cands, function(v) cv_mse(y, X[, v, drop = FALSE], t, years, block, errors = TRUE)^2,
              numeric(length(y)))
  if (!is.matrix(E)) E <- matrix(E, nrow = length(y), dimnames = list(NULL, names(cands)))
  tab <- do.call(rbind, lapply(names(cands), function(nm) {
    v <- cands[[nm]]
    m <- mean(E[, nm], na.rm = TRUE)
    fit <- stats::lm(y ~ t + X[, v, drop = FALSE])
    co <- summary(fit)$coefficients
    # the years left unexplained come in runs: the error of the trend term allows for it (widen_trend_se())
    e <- rep(NA_real_, diff(range(years)) + 1); e[years - min(years) + 1] <- stats::residuals(fit)
    wide <- ac_inflation(pooled_ac1(matrix(e, 1)))
    b <- co[-(1:2), 1]; se <- co[-(1:2), 2]
    # trend split: the trend term is the unexplained part, the rest climate-expected
    b_obs <- stats::coef(stats::lm(y ~ t))[2]
    vif <- if (length(v) > 1) max(diag(solve(stats::cor(X[, v, drop = FALSE])))) else 1
    data.frame(model = nm, terms = paste(v, collapse = " + "), cv_skill = 1 - m / m0, max_vif = vif,
               r2 = summary(fit)$r.squared, trend_obs = b_obs, trend_unexplained = co[2, 1],
               trend_unexplained_se = co[2, 2] * wide, trend_climate = b_obs - co[2, 1],
               coefs = paste(sprintf("%s %.3g (%.2g)", v, b, se), collapse = "; "), stringsAsFactors = FALSE)
  }))
  # candidates with collinear terms (variance inflation above max_vif) cannot be selected;
  # one-standard-error rule: the model with the fewest terms whose skill is within one standard error
  # (of the year-wise difference in squared errors) of the best
  best <- which.max(ifelse(tab$max_vif <= max_vif, tab$cv_skill, -Inf))
  d <- E - E[, best]
  se <- apply(d, 2, function(z) stats::sd(z, na.rm = TRUE) / sqrt(sum(!is.na(z)))) / m0
  tab$skill_se <- se
  nterm <- lengths(cands)
  ok <- tab$cv_skill >= tab$cv_skill[best] - se & tab$max_vif <= max_vif
  if (!any(ok)) ok <- tab$max_vif <= max_vif | seq_len(nrow(tab)) == 1
  pick <- which(ok)[order(nterm[ok], -tab$cv_skill[ok])][1]
  tab$selected <- seq_len(nrow(tab)) == pick
  list(table = tab, skill = tab$cv_skill)
}

# Internal: cross-validated skill of the best candidate with climate years permuted (selection repeated).
# The years are permuted in blocks of perm_block consecutive years (perm_rows()): greenness and weather both
# come in runs of years, and single years shuffled freely are then not exchangeable (simulated, 37 years, no
# climate signal, lag-1 autocorrelation 0.5 in both: p <= 0.06 in 15 % of the cases with single years, in
# 6 % with blocks of 4; with 0.35 and 0.3: 9 %; without autocorrelation 7 %).
perm_skill <- function(y, X, t, years, cands, block, n_perm, seed, perm_block = 4) {
  if (n_perm < 1) return(numeric(0))
  set.seed(seed + 1)
  m0 <- cv_mse(y, X[, 0, drop = FALSE], t, years, block)
  vapply(seq_len(n_perm), function(i) {
    Xp <- X[perm_rows(nrow(X), perm_block), , drop = FALSE]
    max(vapply(cands, function(v) 1 - cv_mse(y, Xp[, v, drop = FALSE], t, years, block) / m0, 0))
  }, 0)
}

# Internal: a permutation of n consecutive years that keeps runs of `block` years together: the series is
# turned round by a random number of years (so the blocks start anywhere) and its blocks are shuffled;
# block <= 1: single years
perm_rows <- function(n, block = 4) {
  if (n < 2) return(seq_len(n))
  if (is.null(block) || block <= 1 || n < 3 * block) return(sample.int(n))
  i <- ((seq_len(n) + sample.int(n, 1) - 2) %% n) + 1
  st <- seq(1, n, by = block)
  i[unlist(lapply(st[sample.int(length(st))], function(a) a:min(a + block - 1, n)))]
}

# Internal: weighted regression of every pixel's yearly values on climate and a trend.
# Y, S: cells x years (values, standard errors); X: cells x years x features; t: years (decades).
pixel_climate_fit <- function(Y, S, X, t, min_years, iter = 2) {
  n <- nrow(Y); ny <- ncol(Y); K <- dim(X)[3]; p <- K + 2
  ok <- !is.na(Y)
  for (k in seq_len(K)) ok <- ok & !is.na(X[, , k])
  S2 <- S^2; S2[!is.finite(S2)] <- 0
  nobs <- rowSums(ok)
  good <- nobs >= p + min_years
  # centre the features per pixel over the years used
  Xc <- X
  xsd <- matrix(NA_real_, n, K, dimnames = list(NULL, dimnames(X)[[3]]))
  for (k in seq_len(K)) {
    x <- X[, , k]; x[!ok] <- NA
    mu <- rowMeans(x, na.rm = TRUE)
    Xc[, , k] <- x - mu
    xsd[, k] <- sqrt(rowSums(Xc[, , k]^2, na.rm = TRUE) / pmax(nobs - 1, 1))
  }
  tc <- matrix(t, n, ny, byrow = TRUE); tc[!ok] <- NA
  tc <- tc - rowMeans(tc, na.rm = TRUE)
  design <- function(j) cbind(1, tc[, j], matrix(Xc[, j, ], n, K))
  s2 <- rep(NA_real_, n)
  beta <- matrix(NA_real_, n, p)
  for (it in seq_len(iter + 1)) {
    W <- if (it == 1) matrix(1, n, ny) else 1 / (S2 + s2)
    W[!ok] <- 0
    M <- array(0, c(n, p, p)); r <- matrix(0, n, p)
    for (j in seq_len(ny)) {
      Dj <- design(j); Dj[!is.finite(Dj)] <- 0
      wj <- W[, j]; yj <- ifelse(ok[, j], Y[, j], 0)
      for (a in seq_len(p)) {
        r[, a] <- r[, a] + wj * Dj[, a] * yj
        for (b in seq_len(a)) M[, a, b] <- M[, a, b] + wj * Dj[, a] * Dj[, b]
      }
    }
    for (a in seq_len(p)) for (b in seq_len(a)) M[, b, a] <- M[, a, b]
    for (a in seq_len(p)) M[, a, a] <- M[, a, a] * (1 + 1e-9) + 1e-12
    L <- chol_many(M)
    beta <- chol_solve_many(L, r)
    # residual variance beyond the measurement error
    res <- matrix(NA_real_, n, ny)
    for (j in seq_len(ny)) { Dj <- design(j); res[, j] <- Y[, j] - rowSums(Dj * beta) }
    res[!ok] <- NA
    ms <- rowSums(res^2, na.rm = TRUE) / pmax(nobs - p, 1)
    s2 <- pmax(ms - rowMeans(ifelse(ok, S2, NA), na.rm = TRUE), 0.1 * ms, 1e-10)
  }
  # covariance of the estimates: (D'WD)^-1, scaled by the weighted residual variance relative to 1
  Vinv <- array(NA_real_, c(n, p, p))
  for (a in seq_len(p)) { e <- matrix(0, n, p); e[, a] <- 1; Vinv[, , a] <- chol_solve_many(L, e) }
  wres <- rowSums(W * res^2, na.rm = TRUE) / pmax(nobs - p, 1)
  scale <- pmax(wres, 1)
  se <- sqrt(sapply(seq_len(p), function(a) Vinv[, a, a]) * scale)
  # observed trend (same weights) and the climate-driven part of the yearly values
  sw <- rowSums(W); swt <- rowSums(W * ifelse(ok, tc, 0)); swtt <- rowSums(W * ifelse(ok, tc^2, 0))
  swy <- rowSums(W * ifelse(ok, Y, 0)); swty <- rowSums(W * ifelse(ok, tc * Y, 0))
  b_obs <- (sw * swty - swt * swy) / (sw * swtt - swt^2)
  fcl <- matrix(0, n, ny)
  for (k in seq_len(K)) fcl <- fcl + Xc[, , k] * beta[, k + 2]
  fcl[!ok] <- NA
  climate_sd <- apply(fcl, 1, stats::sd, na.rm = TRUE)
  resid_sd <- sqrt(s2)
  ac1 <- rowSums(res[, -1, drop = FALSE] * res[, -ny, drop = FALSE], na.rm = TRUE) /
    rowSums(ifelse(is.na(res[, -1]) | is.na(res[, -ny]), NA, res[, -ny]^2), na.rm = TRUE)
  nm <- dimnames(X)[[3]]
  bet <- beta[, -(1:2), drop = FALSE]; bse <- se[, -(1:2), drop = FALSE]
  colnames(bet) <- colnames(bse) <- nm
  bad <- !good
  bet[bad, ] <- NA; bse[bad, ] <- NA
  list(beta = bet, se = bse, c = ifelse(good, beta[, 2] * 1, NA), c_se = ifelse(good, se[, 2], NA),
       b_obs = ifelse(good, b_obs, NA), climate_sd = ifelse(good, climate_sd, NA),
       resid_sd = ifelse(good, resid_sd, NA),
       climate_share = ifelse(good, climate_sd^2 / (climate_sd^2 + s2), NA),
       ac1 = ifelse(good, ac1, NA), n = nobs, xsd = xsd)
}

# Internal: standard errors of the trend that the weather leaves unexplained. Good and bad years come in runs that
# the weather does not explain either (Kilpisjarvi, NDVI season mean: autocorrelation of the residuals 0.37), and
# errors for independent years are then too small. One value for the landscape's pixels, which share their years:
# the mean of their lag-1 autocorrelations with its small-sample bias undone, as in pooled_ac1().
widen_trend_se <- function(F, max_rho = 0.7) {
  ok <- is.finite(F$ac1) & is.finite(F$c_se) & F$n > 0
  F$rho <- 0
  if (!any(ok)) return(F)
  r <- stats::weighted.mean(F$ac1[ok], F$n[ok])
  F$rho <- min(max(r + (2 + 4 * r) / mean(F$n[ok]), 0), max_rho)
  F$c_se <- F$c_se * ac_inflation(F$rho)
  F
}

# Internal: bind the block fits
combine_fits <- function(L) {
  L <- L[!vapply(L, is.null, TRUE)]
  out <- list()
  for (nm in names(L[[1]])) {
    v <- lapply(L, `[[`, nm)
    out[[nm]] <- if (is.matrix(v[[1]])) do.call(rbind, v) else unlist(v)
  }
  out
}

# Internal: empirical Bayes shrinkage of coefficients towards their cluster's precision-weighted mean.
# B, SE: cells x terms; cl: cluster of each cell. The spread between pixels beyond their standard
# errors (method of moments) sets how far a pixel may move from its cluster.
eb_shrink <- function(B, SE, cl) {
  post <- B; post_se <- SE
  hyper <- list()
  for (g in sort(unique(cl[!is.na(cl)]))) {
    i <- which(cl == g)
    for (k in seq_len(ncol(B))) {
      b <- B[i, k]; s2 <- SE[i, k]^2
      ok <- is.finite(b) & is.finite(s2) & s2 > 0
      if (sum(ok) < 5) next
      w <- 1 / s2[ok]
      mu <- sum(w * b[ok]) / sum(w)
      tau2 <- max(0, stats::var(b[ok]) - stats::median(s2[ok]))
      if (tau2 > 0) {
        post[i[ok], k] <- (b[ok] / s2[ok] + mu / tau2) / (1 / s2[ok] + 1 / tau2)
        post_se[i[ok], k] <- sqrt(1 / (1 / s2[ok] + 1 / tau2))
      } else {
        post[i[ok], k] <- mu; post_se[i[ok], k] <- sqrt(1 / sum(w))
      }
      hyper[[length(hyper) + 1]] <- data.frame(cluster = g, term = colnames(B)[k], mean = mu, sd_between = sqrt(tau2),
                                               median_se = sqrt(stats::median(s2[ok])), n = sum(ok))
    }
  }
  list(post = post, post_se = post_se, hyper = do.call(rbind, hyper))
}
