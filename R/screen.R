# ==========================================================================
# Stage 2: screening of contaminated observations
#
# Contamination that SCL and the snowman classifier miss (thin cloud, haze,
# cloud shadow, dark wet surfaces at melt) shows as an observation that departs
# from the pixel's baseline AND from its neighbours in time. A real anomaly
# (e.g. a drought summer) departs from the baseline too, but persists over
# weeks, so the neighbouring observations depart in the same way. The tests
# therefore use the transient residual: the standardised residual minus the
# weighted mean residual of the trusted observations within +-window days.
#
# Tests (in units of the pixel's robust residual scale):
#   bright: blue up (haze, thin cloud), with NDVI down or blue up strongly
#   dark:   NIR and SWIR down together (shadow)
#   other:  combined transient departure of blue, NIR, SWIR and NDVI (only where the observation has
#           trusted neighbours in time; an isolated observation, e.g. the first one after
#           snowmelt, is rejected only on a contamination signature)
#   overcorrected: blue at or near zero (Sen2Cor clips negative surface reflectance to the minimum),
#           or blue transiently far below the baseline: atmospheric over-correction, which also
#           darkens red and inflates NDVI (seen at Kilpisjarvi: blue 0.0001, NDVI 0.8 in May)
# Uncertain observations (SCL shadow / cirrus / dark area, cloud buffer) must
# pass stricter thresholds (times uncertain_factor) to be kept.
# Bright observations next to snow are coded snow-mixed (sub-pixel snow), not
# atmospheric contamination.
# Local flags (applied when reading, read_screen()): an observation is also
# rejected when most observations around it in the same scene show a
# contamination signature. Thin cloud and its shadow are spatially coherent and
# rarely cover a whole site, so the clean part of a partly cloudy scene is kept.
# ==========================================================================

# Variables whose residuals the tests use
screen_bands <- c("B02", "B08", "B11")

# Codes of the screening layer
screen_codes <- c(rejected_qa = 0L, clear = 1L, uncertain_kept = 2L, bright = 11L, dark = 12L,
                  other = 13L, local = 14L, overcorrected = 15L, snow_mixed = 16L, water = 20L)
# Codes counted as contamination signatures in the local and scene statistics
signature_codes <- c(11L, 12L, 15L)

#' Screen the observations of a cube
#'
#' Stage 2 of the workflow. For every pixel, fits robust seasonal baselines of the screening bands
#' and the indices ([fit_baseline()]), then tests every observation that passed [qa_classes()] for
#' transient departures from the baseline: brightening of blue (haze, thin cloud), darkening of NIR and
#' SWIR (shadow) and a combined departure. Uncertain observations (SCL shadow, cirrus, dark area, cloud
#' buffer) are kept only if they pass stricter thresholds. Scenes where most observations fail are
#' flagged as a whole.
#'
#' Writes into the cube directory (the water mask into the results folder, [ruska_dirs()]):
#' \itemize{
#'   \item `screen.tif`: one layer per scene with the code of every observation: 0 rejected by
#'   [qa_classes()], 1 clear and kept, 2 uncertain and kept, 11 rejected as bright (haze, thin cloud),
#'   12 dark (shadow), 13 other departure, 15 atmospheric over-correction (blue at or near zero, or far
#'   below the baseline), 16 snow-mixed (bright next to snow: sub-pixel snow). Local flags are applied
#'   by [read_screen()] (code 14).
#'   \item `baseline.tif`: per pixel, the baseline coefficients of every variable (`<var>_c01` ...),
#'   their robust residual scales (`<var>_scale`), the numbers of clear and kept observations
#'   (`n_clear`, `n_kept`) and the unobserved season (`gap_start`, `gap_end`, days of year).
#'   \item `screen_scenes.csv` (scene statistics and flags) and `screen.rds` (settings).
#' }
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param indices Indices fitted besides the screening bands B02, B08 and B11 (default
#'   [default_indices()]; NDVI is always included, as the tests use it).
#' @param k,lambda,kappa Baseline basis size and penalties (see [fit_baseline()]).
#' @param window Half-width (days) of the window of neighbouring observations for the transient
#'   residual (default 20).
#' @param k_bright,k_dark,k_other Thresholds of the tests, in robust residual scales (defaults 3, 3, 4).
#' @param uncertain_factor Factor (< 1) applied to the thresholds for uncertain observations
#'   (default 0.6).
#' @param min_blue Observations with blue (B02) reflectance below this are rejected as atmospheric
#'   over-correction (default 0.005; land surfaces have blue reflectance of about 0.01 or more).
#' @param keep_steps Keep persistent land-surface changes (fire scars, harvests) that the transient
#'   tests flag as dark: an observation is kept when the next two or more observations within
#'   `step_window` days stay at least half as dark in NIR and its NDMI is lower than in the trusted
#'   observations of the preceding `step_window` days (default `TRUE`).
#' @param step_window Days before and after an observation used by `keep_steps` (default 30).
#' @param snow_edge Bright observations within this distance (pixels) of snow are coded snow-mixed
#'   (16) rather than bright (11), and do not count as atmospheric contamination (default 3).
#' @param scene_max_flag,scene_blue Thresholds of the site-wide scene statistics in
#'   `screen_scenes.csv` (share of contamination signatures, mean transient blue residual of the kept
#'   observations). They are for information: the flags applied are local ([read_screen()]).
#' @param qa_args List of arguments for [qa_classes()].
#' @param sensor_centre For multi-sensor cubes (Landsat): remove each sensor class's median departure from
#'   OLI from the residuals before the transient tests (default TRUE), so that a sensor difference is not
#'   read as transient darkening or brightening and the screening does not select the observations that
#'   look most like the reference sensor.
#' @param passes Passes of the transient tests (default 2): flagged observations are left out of the
#'   neighbour means of the next pass, so that a run of contaminated scenes (multi-day haze) does not hide
#'   itself. 1 gives the single pass of earlier versions.
#' @param mask_built,mask_fields,landcover_buffer Leave out built-up land and fields (ESA WorldCover) with a
#'   ring of pixels around them; see [water_mask()].
#' @param water_check Let snowman's classification decide which observations are water; see
#'   [water_mask()].
#' @param water_max,water_buffer Water pixels: pixels classed as water in at least `water_max` of their
#'   clear snow-free observations, and the pixels within `water_buffer` pixels of them (shore mixels),
#'   are left out of all later stages (see [water_mask()]).
#' @param memmax Approximate memory (GB) per worker, which sets the block size (default 2): about 350
#'   bytes per pixel and scene (measured with 600-1000 scenes: 10 000 pixels x 1027 scenes took 3.3 GB).
#' @param max_cells Pixels per block, overriding `memmax`.
#' @param workers Number of parallel workers (blocks).
#' @param force Screen again even if the screening exists.
#' @return The cube, invisibly.
#' @examples
#' \dontrun{
#' cube <- build_cube("kilpisjarvi", base_dir)
#' screen_cube(cube, workers = 8, memmax = 3)   # baselines, screening, water/built/field masks
#' screen_summary(cube)
#' }
#' @export
screen_cube <- function(cube, indices = default_indices(cube), k = 36, lambda = 0.03, kappa = 3, window = 20,
                        k_bright = 3, k_dark = 3, k_other = 4, uncertain_factor = 0.6, min_blue = 0.005,
                        snow_edge = 3, scene_max_flag = 0.5, scene_blue = 1, qa_args = list(), water_max = 0.5,
                        water_buffer = 1, mask_built = TRUE, mask_fields = TRUE, landcover_buffer = 1, water_check = TRUE, passes = 2, keep_steps = TRUE, step_window = 30, sensor_centre = TRUE, memmax = 2, max_cells = NULL, workers = 1, force = FALSE) {
  cube <- open_cube(cube)
  sf <- file.path(cube$dir, "screen.rds")
  if (!force && file.exists(sf)) {
    # the scene table changes when the cube is rebuilt or geometry_check() rejects or shifts scenes: the
    # screening of the old table would keep rejected scenes and describe unshifted pixels
    if (file.mtime(file.path(cube$dir, "scenes.csv")) <= file.mtime(sf)) {
      message("Screening exists (force = TRUE screens again): ", cube$dir)
      # masks made before built-up land and fields were masked (or with other mask settings): only the mask
      # is made again (seconds); the codes cache and every later step then see the new mask
      wf <- ruska_file(cube, "water.tif")
      old <- readRDS(sf)
      same <- identical(old$mask_built, mask_built) && identical(old$mask_fields, mask_fields) &&
        identical(old$landcover_buffer, landcover_buffer) && identical(isTRUE(old$water_check), water_check)
      if (!file.exists(wf) || terra::nlyr(terra::rast(wf)) < 4 || !same) {
        water_mask(cube, water_max = water_max, buffer = water_buffer, mask_built = mask_built,
                   mask_fields = mask_fields, landcover_buffer = landcover_buffer, water_check = water_check)
        old[c("mask_built", "mask_fields", "landcover_buffer", "water_check")] <- list(mask_built, mask_fields, landcover_buffer,
                                                                                       water_check)
        saveRDS(old, sf)
        message("Mask renewed: rerun cluster_pixels() and the later steps")
      }
      return(invisible(cube))
    }
    message("The cube's scenes changed after the screening: screening again")
  }
  indices <- unique(c("ndvi", indices))
  fit_vars <- c(screen_bands, indices)
  bands <- unique(c(screen_bands, "B03", index_bands(indices)))
  miss <- setdiff(bands, cube$meta$settings$bands)
  if (length(miss)) stop("Bands missing from the cube: ", paste(miss, collapse = ", "), call. = FALSE)
  settings <- list(indices = indices, fit_vars = fit_vars, k = k, lambda = lambda, kappa = kappa, window = window,
                   k_bright = k_bright, k_dark = k_dark, k_other = k_other,
                   uncertain_factor = uncertain_factor, min_blue = min_blue, snow_edge = snow_edge,
                   scene_max_flag = scene_max_flag, mask_built = mask_built, mask_fields = mask_fields,
                   landcover_buffer = landcover_buffer, water_check = water_check,
                   scene_blue = scene_blue, qa_args = qa_args, period = 365.25, passes = passes,
                   keep_steps = keep_steps, step_window = step_window, sensor_centre = sensor_centre)

  ns <- nrow(cube$scenes)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  wopt <- cube_gdal_options()
  scr <- terra::rast(tmpl, nlyrs = ns)
  names(scr) <- cube$scenes$key
  terra::writeStart(scr, file.path(cube$dir, "screen.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 255, gdal = wopt)
  # transient blue residual of every screened observation (for the local blue flag of read_screen())
  tbl <- terra::rast(tmpl, nlyrs = ns)
  names(tbl) <- cube$scenes$key
  terra::writeStart(tbl, file.path(cube$dir, "tblue.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 0, gdal = wopt)
  bnames <- c(as.vector(t(outer(fit_vars, sprintf("_c%02d", seq_len(k)), paste0))),
              paste0(fit_vars, "_scale"), "n_clear", "n_kept", "gap_start", "gap_end")
  bas <- terra::rast(tmpl, nlyrs = length(bnames))
  names(bas) <- bnames
  terra::writeStart(bas, file.path(cube$dir, "baseline.tif"), overwrite = TRUE, datatype = "FLT4S",
                    gdal = wopt)

  memmax <- check_memmax(memmax, workers)
  if (is.null(max_cells)) max_cells <- max(cube$meta$ncol, floor((memmax - 0.3) * 1e9 / (350 * ns)))
  blocks <- cube_blocks(cube, max_cells)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  stats <- data.frame(n_eval = numeric(ns), n_flag = numeric(ns), n_kept = numeric(ns),
                      sum_tblue = numeric(ns))
  nw <- max(1, future::nbrOfWorkers())
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  message("Screening: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows, ", nw, " at a time")
  t_start <- Sys.time()
  for (bt in batches) {
    par_w <- future::nbrOfWorkers() > 1
    res <- future.apply::future_lapply(bt, function(b) {
      if (par_w) worker_setup()
      screen_block(cube, blocks$row[b], blocks$nrows[b], bands = bands, indices = indices,
                   settings = settings)
    }, future.seed = TRUE)
    for (i in seq_along(bt)) {
      b <- bt[i]
      r <- res[[i]]
      terra::writeValues(scr, matrix(as.integer(r$codes), nrow(r$codes)), blocks$row[b], blocks$nrows[b])
      tv <- matrix(as.integer(r$tblue), nrow(r$tblue))
      tv[tv == 0L] <- NA
      terra::writeValues(tbl, tv, blocks$row[b], blocks$nrows[b])
      bv <- cbind(do.call(cbind, r$coef), r$scale, r$n_clear, r$n_kept, r$gap_start, r$gap_end)
      terra::writeValues(bas, bv, blocks$row[b], blocks$nrows[b])
      stats <- stats + r$stats
    }
    rm(res)
    progress_message("  ", max(bt), " of ", nrow(blocks), " blocks", t_start = t_start, frac = max(bt) / nrow(blocks))
  }
  terra::writeStop(scr)
  terra::writeStop(tbl)
  terra::writeStop(bas)

  sc <- data.frame(layer = seq_len(ns), key = cube$scenes$key, date = cube$scenes$date, doy = cube$scenes$doy,
                   n_eval = stats$n_eval, n_kept = stats$n_kept,
                   flag_share = ifelse(stats$n_eval > 0, stats$n_flag / stats$n_eval, NA),
                   mean_tblue = ifelse(stats$n_kept > 0, stats$sum_tblue / stats$n_kept, NA))
  enough <- sc$n_eval >= max(50, 0.02 * terra::ncell(tmpl))
  sc$scene_flag <- enough & ((!is.na(sc$flag_share) & sc$flag_share > scene_max_flag) |
                               (!is.na(sc$mean_tblue) & sc$mean_tblue > scene_blue))
  utils::write.csv(sc, file.path(cube$dir, "screen_scenes.csv"), row.names = FALSE)
  water_mask(cube, water_max = water_max, buffer = water_buffer, mask_built = mask_built, mask_fields = mask_fields,
             landcover_buffer = landcover_buffer, water_check = water_check)
  saveRDS(c(settings, list(created = Sys.time())), file.path(cube$dir, "screen.rds"))
  message("Screening written: ", ns, " scenes")
  invisible(cube)
}

# Internal: screening of one block of rows
screen_block <- function(cube, row, nrows, bands, indices, settings) {
  blk <- read_cube(cube, row = row, nrows = nrows, bands = bands)
  cls <- do.call(qa_classes, c(list(blk), settings$qa_args))
  npix <- nrow(cls)
  ns <- ncol(cls)
  fit_vars <- settings$fit_vars
  k <- settings$k
  codes <- matrix(as.raw(0), npix, ns)
  tblue <- matrix(as.raw(0), npix, ns)
  stats <- data.frame(n_eval = numeric(ns), n_flag = numeric(ns), n_kept = numeric(ns), sum_tblue = numeric(ns))
  empty <- list(codes = codes, tblue = tblue, coef = lapply(fit_vars, function(v) matrix(NA_real_, npix, k)),
                scale = matrix(NA_real_, npix, length(fit_vars)), n_clear = rowSums(cls == 1L),
                n_kept = numeric(npix), gap_start = rep(NA_real_, npix), gap_end = rep(NA_real_, npix),
                stats = stats)
  cols <- which(colSums(cls > 0L) > 0)
  if (length(cols) < 5) return(empty)

  # only the scenes with observations in this block
  cls_c <- cls[, cols, drop = FALSE]
  near_snow <- blk$qa$dist_snow[, cols, drop = FALSE] <= settings$snow_edge
  refl <- lapply(blk$refl, function(m) m[, cols, drop = FALSE])
  rm(blk)
  Y <- c(refl[screen_bands], calc_indices(refl, indices))
  rm(refl)
  doy <- cube$scenes$doy[cols]
  dates <- as.numeric(cube$scenes$date[cols])
  # blue at the floor: atmospheric over-correction, kept out of the baselines
  low_blue <- !is.na(Y$B02) & Y$B02 < settings$min_blue
  w0 <- matrix(as.numeric(cls_c == 1L & !low_blue), npix, length(cols))
  fit <- fit_baseline(Y, w0, doy, screen_vars = c(screen_bands, "ndvi"), k = k, lambda = settings$lambda,
                      kappa = settings$kappa)

  # transient standardised residuals. Neighbours that a pass flags are left out of the next pass's
  # neighbour means: in a run of contaminated scenes (multi-day haze at Varanger, 13-17 August 2020) the
  # contaminated observations are each other's neighbours, which hides their departures
  X <- cyclic_basis(doy, k)
  N <- abs(outer(dates, dates, "-")) <= settings$window
  diag(N) <- FALSE
  N <- sparse_window(N)
  wn <- fit$w * (cls_c == 1L)
  zs <- list()
  for (v in c(screen_bands, "ndvi")) zs[[v]] <- (Y[[v]] - fit$coef[[v]] %*% t(X)) / fit$scale[, v]
  if (!isFALSE(settings$sensor_centre) && !is.null(cube$scenes$sensor) && length(unique(cube$scenes$sensor)) > 1)
    zs <- centre_sensors(zs, sensor_class(cube$scenes)[cols], dates, wn, settings$window)
  f <- ifelse(cls_c == 2L, settings$uncertain_factor, 1)
  passes <- if (is.null(settings$passes)) 2 else settings$passes
  flag_prev <- NULL
  for (pass in seq_len(passes)) {
    wp <- if (is.null(flag_prev)) wn else wn * !flag_prev
    den <- smm(wp, N)
    tres <- list()
    for (v in c(screen_bands, "ndvi")) {
      z0 <- zs[[v]]
      z0[is.na(z0)] <- 0
      zn <- smm(wp * z0, N) / den
      zn[!is.finite(zn)] <- 0
      tres[[v]] <- zs[[v]] - zn
    }
    tb <- tres$B02
    bright <- tb > settings$k_bright * f & (tres$ndvi < 0 | tb > 2 * settings$k_bright * f)
    dark <- tres$B08 < -settings$k_dark * f & tres$B11 < -settings$k_dark * f
    # blue far below the baseline is over-correction only if NIR and SWIR are not darkened too: a
    # shadow lowers all bands and is coded dark
    overcorr <- low_blue | (tb < -settings$k_bright * f & !(dark %in% TRUE))
    # the combined departure only where there are trusted neighbours in time: the first observations
    # after snowmelt have none and would be judged against the pooled baseline alone, which mixes early
    # and late years
    supported <- den >= 1.5
    dcomb <- sqrt((tres$B02^2 + tres$B08^2 + tres$B11^2 + tres$ndvi^2) / 4)
    other <- dcomb > settings$k_other * f & supported
    bright[is.na(bright)] <- FALSE
    dark[is.na(dark)] <- FALSE
    other[is.na(other)] <- FALSE
    overcorr[is.na(overcorr)] <- FALSE
    if (!is.null(flag_prev)) {
      # flags of earlier passes stay (an observation's own departure only grows when contaminated
      # neighbours leave its neighbour mean)
      other[flag_prev & !(bright | dark | other | overcorr)] <- TRUE
    }
    flag_prev <- bright | dark | other | overcorr
  }
  ev <- cls_c > 0L
  # land-surface steps (fire scars, harvests): a darkening that persists in the following observations
  # and lowers NIR more than SWIR (NDMI down, unlike a shadow, which darkens both) is a change of the
  # surface, not of the atmosphere, and is kept. At GoldenGate and Lesotho 62-78 % of the first
  # observations after a burn were coded dark before this rule
  if (isTRUE(settings$keep_steps)) {
    flagged <- (dark | other | overcorr) & !bright & ev
    if (any(flagged)) {
      sw <- if (is.null(settings$step_window)) 30 else settings$step_window
      dd <- outer(dates, dates, "-")                       # [i, j] = date_i - date_j
      aft <- sparse_window(dd > 0 & dd <= sw)
      bef <- sparse_window(dd < 0 & dd >= -sw)
      vo <- ev * 1
      n_aft <- smm(vo, aft)
      persist <- n_aft >= 2
      # the following observations stay at least half as dark in NIR (a scar fades as it regrows; a
      # shadow or a cloud edge does not repeat)
      z0 <- zs$B08
      okz <- is.finite(z0)
      z0[!okz] <- 0
      za <- smm(vo * okz * z0, aft) / smm(vo * okz, aft)
      persist <- persist & is.finite(za) & zs$B08 < 0 & za < 0.5 * zs$B08
      ndmi <- (Y$B08 - Y$B11) / (Y$B08 + Y$B11)
      okn <- is.finite(ndmi)
      wb <- wn * okn
      n0 <- ndmi
      n0[!okn] <- 0
      nb <- smm(wb * n0, bef) / smm(wb, bef)
      step <- flagged & persist & is.finite(nb) & (ndmi - nb) < -0.05
      step[is.na(step)] <- FALSE
      dark[step] <- FALSE
      other[step] <- FALSE
      overcorr[step] <- FALSE
    }
  }
  cc <- matrix(0L, npix, length(cols))
  cc[ev] <- cls_c[ev]
  cc[ev & other] <- 13L
  cc[ev & dark] <- 12L
  cc[ev & bright] <- 11L
  cc[ev & overcorr] <- 15L
  cc[ev & bright & near_snow] <- 16L          # sub-pixel snow, not atmosphere
  codes[, cols] <- as.raw(cc)
  tblue[, cols] <- encode_tblue(ifelse(ev, tb, NA))

  kept <- cc %in% c(1L, 2L)
  dim(kept) <- dim(cc)
  stats$n_eval[cols] <- colSums(ev)
  sig <- cc %in% signature_codes                       # contamination signatures only
  dim(sig) <- dim(cc)
  stats$n_flag[cols] <- colSums(sig)
  stats$n_kept[cols] <- colSums(kept)
  tbc <- pmin(pmax(tb, -5), 5)
  tbc[!kept | is.na(tbc)] <- 0
  stats$sum_tblue[cols] <- colSums(tbc)
  list(codes = codes, tblue = tblue, coef = fit$coef, scale = fit$scale, n_clear = rowSums(cls == 1L),
       n_kept = rowSums(kept), gap_start = fit$gap_start, gap_end = fit$gap_end, stats = stats)
}

# Internal: remove each sensor class's mean departure from the reference sensor (OLI) from the standardised
# residuals before the transient tests. Otherwise a sensor whose NIR is lower (ETM+ x 0.94) looks
# transiently dark among OLI neighbours, its darkest observations are flagged, and the kept ones are biased
# towards the reference: in a sampling-replay simulation this attenuated the estimated sensor offsets by
# 5-10 % (and so left a false greening of peak NDVI). Shifts per band = median of (residual - mean residual
# of the reference-class neighbours within the window) in this block; classes without reference
# neighbours (TM) are compared with all already-centred other classes. Fewer than 50 comparisons: no shift.
centre_sensors <- function(zs, sens, dates, wn, window, ref = "OLI") {
  if (!ref %in% sens) return(zs)
  N <- abs(outer(dates, dates, "-")) <= window
  diag(N) <- FALSE
  done <- sens == ref
  todo <- setdiff(unique(sens), ref)
  # classes with reference neighbours first (ETM, ETMd), then the rest against all centred classes
  ord <- todo[order(sapply(todo, function(s) -sum(N[sens == s, sens == ref])))]
  for (s in ord) {
    js <- which(sens == s)
    nb <- done
    if (!any(N[js, nb, drop = FALSE])) next
    Nn <- N[js, , drop = FALSE]
    Nn[, !nb] <- FALSE
    Ns <- sparse_window(t(Nn))           # scenes x js: the neighbours of the sensor's scenes only
    for (v in names(zs)) {
      z0 <- zs[[v]]
      ok <- is.finite(z0) & wn > 0
      z0[!ok] <- 0
      wv <- wn * ok
      den <- smm(wv, Ns)
      mn <- smm(wv * z0, Ns) / den
      d <- zs[[v]][, js, drop = FALSE] - mn
      keep <- is.finite(d) & den >= 1 & wn[, js, drop = FALSE] > 0
      if (sum(keep) < 50) next
      zs[[v]][, js] <- zs[[v]][, js] - stats::median(d[keep])
    }
    done <- done | sens == s
  }
  zs
}

# Internal: transient blue residuals stored as bytes (steps of 0.05, range -6.35 to 6.35; 0 = none)
encode_tblue <- function(t) {
  v <- round(pmin(pmax(t, -6.35), 6.35) * 20) + 128
  v[is.na(v)] <- 0
  as.raw(v)
}
decode_tblue <- function(v) ifelse(v == 0 | is.na(v), NA_real_, (v - 128) / 20)

#' Read the screening of a block
#'
#' Reads the codes written by [screen_cube()] for whole rows of the cube and applies the local flags:
#' a kept observation is rejected (code 14) when, in the same scene, most of the screened observations
#' within `radius` show a contamination signature (bright, dark or over-corrected; snow-mixed and other
#' departures are not counted). Thin cloud, haze and cloud shadow are spatially coherent, so this
#' removes the observations between the flagged ones that pass the tests by chance, while the clean
#' part of a partly cloudy scene is kept. Neighbourhoods with fewer than `min_eval` screened
#' observations (e.g. surrounded by masked cloud or snow) are not flagged.
#'
#' A kept observation is also rejected when the kept observations around it are brighter in blue than
#' their baselines on average (mean transient blue residual above `local_blue`, in robust residual
#' scales). Single pixels with a blue residual of 1 are noise, but a shift of 1 over hundreds of
#' pixels is faint haze or light scattered from nearby clouds, which raises blue and distorts the
#' indices; at Kilpisjarvi it grew with the cloud cover of the scene.
#'
#' Scenes contaminated nearly everywhere are flagged as a whole: when the share of contamination
#' signatures among all screened observations of the scene exceeds `scene_share`, or the mean transient
#' blue residual of its kept observations exceeds `scene_blue`.
#'
#' The rows around the block (up to `radius`) are read too, so blocks give the same result as reading
#' the whole cube.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param row,nrows Rows to read (default: all).
#' @param local Apply the local flags (default TRUE).
#' @param radius Half-width of the square neighbourhood in metres (default 300).
#' @param max_share Largest accepted share of contamination signatures in the neighbourhood
#'   (default 0.5).
#' @param min_eval Smallest number of screened observations in the neighbourhood for a flag
#'   (default 30).
#' @param local_blue Largest accepted mean transient blue residual of the kept observations in the
#'   neighbourhood (default 1); NA disables. Needs the file `tblue.tif` written by [screen_cube()]
#'   (screenings made before it was added are not blue-flagged; re-run `screen_cube()`).
#' @param scene_share,scene_blue Thresholds for flagging whole scenes (defaults 0.8 and 2); NA disables.
#' @param cache Use the cache of final codes written by [cache_screen()] when it exists, is newer than
#'   the screening and the water mask, and was made with the same arguments (default `TRUE`).
#' @param detail Give the area flags separate codes instead of 14: 17 local share of contamination
#'   signatures, 18 local blue, 19 whole scene (for diagnostics, see [screen_summary()]).
#' @return A pixel x scene integer matrix of codes: 0 rejected by the quality layers, 1 clear and kept,
#'   2 uncertain and kept, 11 bright (haze, thin cloud), 12 dark (shadow), 13 other departure, 14
#'   rejected by the local or whole-scene flag, 15 atmospheric over-correction, 16 snow-mixed, 20 water
#'   pixel or shore mixel ([water_mask()]). Observations with codes
#'   1 and 2 are the ones to use.
#' @export
read_screen <- function(cube, row = 1, nrows = NULL, local = TRUE, radius = 300, max_share = 0.5,
                        min_eval = 30, local_blue = 1, scene_share = 0.8, scene_blue = 2, detail = FALSE,
                        cache = TRUE) {
  cube <- open_cube(cube)
  f <- file.path(cube$dir, "screen.tif")
  if (!file.exists(f)) stop("No screening in ", cube$dir, ". Run screen_cube() first.", call. = FALSE)
  if (cache && !detail) {
    args <- list(local = local, radius = radius, max_share = max_share, min_eval = min_eval,
                 local_blue = local_blue, scene_share = scene_share, scene_blue = scene_blue)
    cc <- screen_cache_valid(cube, args)
    if (!is.null(cc)) {
      if (is.null(nrows)) nrows <- cube$meta$nrow - row + 1
      m <- terra::values(terra::rast(cc), row = row, nrows = nrows, mat = TRUE)
      dimnames(m) <- NULL
      storage.mode(m) <- "integer"
      return(m)
    }
  }
  nr_all <- cube$meta$nrow
  nc <- cube$meta$ncol
  if (is.null(nrows)) nrows <- nr_all - row + 1
  r_px <- if (local) max(1, round(radius / cube$meta$res[1])) else 0
  r0 <- max(1, row - r_px)
  r1 <- min(nr_all, row + nrows - 1 + r_px)
  m <- terra::values(terra::rast(f), row = r0, nrows = r1 - r0 + 1, mat = TRUE)
  dimnames(m) <- NULL
  m[is.na(m)] <- 0L
  storage.mode(m) <- "integer"
  nh <- r1 - r0 + 1
  keep_rows <- (row - r0) + seq_len(nrows)                 # rows of the block within the read rows
  keep_cells <- as.vector(t(outer((keep_rows - 1) * nc, seq_len(nc), "+")))
  code_share <- if (detail) 17L else 14L
  code_blue <- if (detail) 18L else 14L
  code_scene <- if (detail) 19L else 14L
  if (local) {
    # in chunks of scenes, so that the moving-window arrays stay small (about 8 MB each) however many
    # rows are read
    ns <- ncol(m)
    ftb <- file.path(cube$dir, "tblue.tif")
    use_blue <- !is.na(local_blue) && file.exists(ftb)
    chunk <- max(1, floor(1e6 / (nc * nh)))
    for (j0 in seq(1, ns, by = chunk)) {
      js <- j0:min(ns, j0 + chunk - 1)
      mj <- m[, js, drop = FALSE]
      dd <- c(nc, nh, length(js))                         # cells are in row order: [col, row, scene]
      kept <- mj == 1L | mj == 2L
      # flags only for the block's rows (the halo rows are read for the windows only)
      s_ev <- box_sum3(array(mj > 0L, dd), r_px, keep_rows)
      s_sig <- box_sum3(array(mj %in% signature_codes, dd), r_px, keep_rows)
      f_share <- s_ev >= min_eval & s_sig > max_share * s_ev
      rm(s_ev, s_sig)
      dim(f_share) <- c(length(keep_cells), length(js))
      f_blue <- FALSE
      if (use_blue) {
        tb <- decode_tblue(terra::values(terra::rast(ftb, lyrs = js), row = r0, nrows = nh, mat = TRUE))
        tb[!kept | is.na(tb)] <- 0
        s_k <- box_sum3(array(kept, dd), r_px, keep_rows)
        s_tb <- box_sum3(array(tb, dd), r_px, keep_rows)
        f_blue <- s_k >= min_eval & s_tb > local_blue * s_k
        dim(f_blue) <- c(length(keep_cells), length(js))
        rm(tb, s_k, s_tb)
      }
      mk <- mj[keep_cells, , drop = FALSE]
      kk <- kept[keep_cells, , drop = FALSE]
      mk[kk & f_blue] <- code_blue
      mk[kk & f_share] <- code_share
      m[keep_cells, js] <- mk
    }
  }
  m <- m[keep_cells, , drop = FALSE]
  # scenes contaminated nearly everywhere
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  whole <- (!is.na(scene_share) & !is.na(sc$flag_share) & sc$flag_share > scene_share) |
    (!is.na(scene_blue) & !is.na(sc$mean_tblue) & sc$mean_tblue > scene_blue)
  whole <- whole & sc$n_eval >= max(50, 0.02 * cube$meta$nrow * nc)
  if (any(whole)) {
    sub <- m[, whole, drop = FALSE]
    sub[sub == 1L | sub == 2L] <- code_scene
    m[, whole] <- sub
  }
  # water pixels and shore mixels (water_mask()): nothing is kept
  wm <- read_water_mask(cube, row, nrows)
  if (!is.null(wm) && any(wm)) m[wm, ] <- 20L
  m
}

#' Water pixels
#'
#' Marks pixels that are water most of the time, and the shore pixels next to them, so that they are
#' left out of the phenology: for every pixel the share of its clear, snow-free observations (Sen2Cor
#' classes vegetation, bare soil and water) that are classed as water (Sen2Cor class 6, or snowman water
#' probability >= 50 %). Pixels with a share of at least `water_max`, and the pixels within `buffer`
#' pixels of them (shore mixels, whose signal mixes vegetation and water), get no kept observations in
#' [read_screen()] (code 20), no cluster and no metrics. Wet mires and dark dense vegetation, which
#' Sen2Cor sometimes calls water, stay well below the default threshold (Varangerbotn: shares up to 0.2
#' with peak NDVI 0.7-0.8). [screen_cube()] runs it; on a cube screened before it existed, run it once.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param water_max Share of clear observations classed as water from which a pixel is water (default 0.5).
#' @param mask_built,mask_fields Also leave out built-up land (ESA WorldCover class 50: buildings, roads,
#'   quarries) and fields (class 40, cropland), from snowman's `predictors/ESALC.tif` (default TRUE): their
#'   change is not that of the vegetation.
#' @param landcover_buffer Ring of pixels around built-up land and fields that is left out too (default 1:
#'   mixed pixels).
#' @param buffer Shore pixels left out around water pixels, in pixels (default 1).
#' @param water_check Let snowman's classification decide (default TRUE): an observation that snowman
#'   classified is water when its water probability is >= 50 %; the Sen2Cor / Landsat QA water class counts
#'   only for observations without a classification, and then only if the observation reflects more green
#'   than short-wave infrared (MNDWI > 0), as water does. The Landsat QA water bit marks dark lava and
#'   shaded scree as water (Kilimanjaro: 1320 "water" pixels with it, 1 with snowman's classes;
#'   Kilpisjarvi 616 / 614, Toolik 145 / 144). FALSE: either source counts (before 2026-12-23).
#' @param max_cells Pixels read at a time (default 20000).
#' @return A two-layer SpatRaster (`water_share`, `water_mask`), also written to `water.tif` in the
#'   results folder ([ruska_dirs()]).
#' @examples
#' \dontrun{
#' # renew only the masks of an existing screening, then redo the clusters and later steps
#' water_mask(cube, mask_built = TRUE, mask_fields = TRUE)
#' cluster_pixels(cube, n_clusters = 8)
#' }
#' @export
water_mask <- function(cube, water_max = 0.5, buffer = 1, mask_built = TRUE, mask_fields = TRUE,
                       landcover_buffer = 1, water_check = TRUE, max_cells = 20000) {
  cube <- open_cube(cube)
  d <- cube$dir
  scl <- terra::rast(file.path(d, "SCL.tif"))
  fpw <- file.path(d, "p_water.tif")
  pw <- if (file.exists(fpw)) terra::rast(fpw) else NULL
  bands <- cube$meta$settings$bands
  water_check <- water_check && all(c("B03", "B11") %in% bands)
  blocks <- cube_blocks(cube, max_cells)
  share <- numeric(cube$meta$nrow * cube$meta$ncol)
  for (b in seq_len(nrow(blocks))) {
    s <- terra::values(scl, row = blocks$row[b], nrows = blocks$nrows[b], mat = TRUE)
    valid <- !is.na(s) & s %in% c(4, 5, 6)
    p <- if (!is.null(pw)) terra::values(pw, row = blocks$row[b], nrows = blocks$nrows[b], mat = TRUE) else NA
    if (water_check) {
      # snowman's classification decides where it exists; the Sen2Cor / Landsat QA water class only for
      # observations without it, and only with a water spectrum (more green than short-wave infrared,
      # MNDWI > 0). The Landsat QA water bit marks dark lava and shaded scree as water (Kilimanjaro: 1320
      # "water" pixels, snowman 1; Kilpisjarvi 616 / 614, Toolik 145 / 144)
      rf <- read_cube(cube, blocks$row[b], blocks$nrows[b], bands = c("B03", "B11"), qa = FALSE)$refl
      if (length(p) == 1) p <- matrix(NA_real_, nrow(s), ncol(s))
      wat <- valid & ifelse(is.na(p), !is.na(s) & s == 6 & rf$B03 > rf$B11, !is.na(p) & p >= 50)
      wat[is.na(wat)] <- FALSE
    } else {
      wat <- valid & s == 6
      if (!is.null(pw)) wat <- wat | (valid & !is.na(p) & p >= 50)
    }
    cells <- blocks$first_cell[b] + seq_len(blocks$ncells[b]) - 1
    share[cells] <- rowSums(wat) / pmax(rowSums(valid), 1)
  }
  out <- terra::rast(scl, nlyrs = 4)
  names(out) <- c("water_share", "water_mask", "built_mask", "field_mask")
  nr <- cube$meta$nrow; nc <- cube$meta$ncol
  # built-up land and fields (ESA WorldCover 50 and 40, snowman's predictors/ESALC.tif) with a ring of
  # `landcover_buffer` pixels: roads, buildings, gravel pits and cultivated land change for other reasons
  # than the vegetation, and their edges are mixed pixels
  lc <- if (mask_built || mask_fields) landcover_codes(cube) else NULL
  mw <- grow_mask(matrix(share >= water_max, nr, nc, byrow = TRUE), buffer)
  mb <- mf <- matrix(FALSE, nr, nc)
  if (!is.null(lc) && (mask_built || mask_fields)) {
    L <- matrix(lc, nr, nc, byrow = TRUE)
    if (mask_built) mb <- grow_mask(!is.na(L) & L == 50, landcover_buffer)
    if (mask_fields) mf <- grow_mask(!is.na(L) & L == 40, landcover_buffer)
  } else if (mask_built || mask_fields) {
    message("No ESA WorldCover land cover (predictors/ESALC.tif): built-up land and fields are not masked")
  }
  m <- mw | mb | mf
  terra::values(out) <- cbind(share, as.vector(t(m)) * 1, as.vector(t(mb)) * 1, as.vector(t(mf)) * 1)
  wf <- out_path(cube, "water.tif")
  terra::writeRaster(out, wf, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  n <- length(share)
  message(sprintf("Masked: water %d px and shores %d px%s%s; %.1f %% of the pixels left out", sum(share >= water_max),
                  sum(mw) - sum(share >= water_max),
                  if (mask_built && !is.null(lc)) sprintf(", built-up land %d px (with a %d-px ring)", sum(mb & !mw), landcover_buffer) else "",
                  if (mask_fields && !is.null(lc)) sprintf(", fields %d px", sum(mf & !mw & !mb)) else "", 100 * sum(m) / n))
  invisible(terra::rast(wf))
}

# Internal: grow a logical matrix by `buffer` pixels (queen neighbourhood)
grow_mask <- function(m, buffer = 1) {
  if (buffer <= 0 || !any(m)) return(m)
  nr <- nrow(m); nc <- ncol(m)
  for (i in seq_len(buffer)) {
    h <- m
    if (nr > 1) {
      h[-1, ] <- h[-1, ] | m[-nr, ]
      h[-nr, ] <- h[-nr, ] | m[-1, ]
    }
    h2 <- h
    if (nc > 1) {
      h2[, -1] <- h2[, -1] | h[, -nc]
      h2[, -nc] <- h2[, -nc] | h[, -1]
    }
    m <- h2
  }
  m
}

# Internal: ESA WorldCover codes (10 tree, 20 shrub, 30 grass, 40 cropland, 50 built-up, 60 bare, 70 snow
# and ice, 80 water, 90 herbaceous wetland, 95 mangroves, 100 moss and lichen) on the cube grid, in cell
# order, from snowman's predictors/ESALC.tif; NULL without it
landcover_codes <- function(cube) {
  f <- file.path(cube$meta$base_dir, cube$meta$site_name, "predictors", "ESALC.tif")
  if (!file.exists(f)) return(NULL)
  r <- terra::rast(f)[[1]]
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE)) r <- terra::project(r, tmpl, method = "near")
  v <- terra::values(r, mat = FALSE)
  v[!is.na(v) & v < 10] <- v[!is.na(v) & v < 10] * 10      # a layer stored as code / 10 (snow_variables.tif)
  v
}

# Internal: water mask (TRUE = left out) of whole rows of the cube, NULL without water.tif
read_water_mask <- function(cube, row, nrows) {
  f <- ruska_file(cube, "water.tif")
  if (!file.exists(f)) return(NULL)
  v <- terra::values(terra::rast(f, lyrs = 2), row = row, nrows = nrows, mat = FALSE)
  !is.na(v) & v > 0
}

# Internal: moving-window sums over a [col, row, scene] array: square windows of half-width r in the
# first two dimensions, truncated at the edges (integral images, so the cost does not depend on r)
box_sum3 <- function(a, r, rows = NULL) {
  d <- dim(a)
  if (is.null(rows)) rows <- seq_len(d[2])
  storage.mode(a) <- "double"
  # window sums over the second dimension at the requested rows only, from cumulative sums (loops over
  # one dimension, each step vectorised over the other two: much faster than apply(cumsum))
  if (d[2] > 1) for (j in 2:d[2]) a[, j, ] <- a[, j - 1, ] + a[, j, ]
  lo <- rows - r - 1
  S <- a[, pmin(d[2], rows + r), , drop = FALSE]
  sub <- which(lo >= 1)
  if (length(sub)) S[, sub, ] <- S[, sub, , drop = FALSE] - a[, lo[sub], , drop = FALSE]
  rm(a)
  # then over the first dimension, on the smaller array
  if (d[1] > 1) for (i in 2:d[1]) S[i, , ] <- S[i - 1, , ] + S[i, , ]
  lo <- seq_len(d[1]) - r - 1
  out <- S[pmin(d[1], seq_len(d[1]) + r), , , drop = FALSE]
  sub <- which(lo >= 1)
  if (length(sub)) out[sub, , ] <- out[sub, , , drop = FALSE] - S[lo[sub], , , drop = FALSE]
  out
}

#' Cluster pixels by their seasonal course
#'
#' Groups pixels with similar baselines (stage 1 of [screen_cube()]): the baseline curves of the chosen
#' variables are evaluated on a grid of days covering the season with observations, standardised per
#' variable, and clustered with k-means on a sample of pixels; every pixel is then assigned to the
#' nearest cluster centre. The clusters come from the imagery alone (no climate or land cover data),
#' and serve as the landscape-level priors of the pixel models.
#'
#' Before clustering, every pixel gets a class, written to `class.tif` (0 water, 1 static, 2 weak
#' season, 3 seasonal; [fit_pixels()] marks the pixels of flexible clusters 4). Static pixels (bare rock,
#' scree, glacier, bare soil) have a typical (stage-1) NDVI peak below `static_peak` in the season
#' window, or a seasonal NDVI amplitude below `static_amp` with a peak below 0.25. They get no cluster,
#' take no part in the cluster priors and are not modelled dynamically: [fit_pixels()] gives them each
#' season-year's mean and peak from their typical curve and the year's median departure, and no timing
#' or colour metrics, so the level maps stay complete while noisy curves of bare ground (often in deep
#' shadow) do not produce timing values. The rule uses absolute NDVI values, not a signal-to-noise
#' ratio of the stage-1 fit, whose residual scale is inflated by the blurred baselines (at Kilpisjarvi a
#' ratio of 3 would have marked 18 % of vegetated pixels static). Weak season (evergreen, sparse
#' vegetation): relative amplitude (peak - minimum) / peak below `weak_rel`; it is the same rule as
#' `fit_pixels(min_rel_amp = )`, which leaves out their peak and end dates.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory, after [screen_cube()].
#' @param n_clusters Number of clusters (default 12).
#' @param min_share Clusters holding a smaller share of the clustered pixels are merged into their nearest
#'   neighbours (default 0.02), so that the number of clusters can be smaller than `n_clusters`. A cluster of
#'   0.5 % of a 20 km site (Kilpisjarvi, 16 clusters) carried priors from very few pixels in the sparse TM
#'   years: its yearly shifts oscillated by up to 20 days and kept the priors from settling.
#' @param vars Variables whose baselines describe the pixels (default those of NDVI, NDMI, PSRI and mARI that were
#'   fitted in [screen_cube()]; Landsat: NDVI and NDMI).
#' @param n_doy Number of days in the grid (default 12).
#' @param min_kept Pixels with fewer kept observations get no cluster (default 20).
#' @param n_sample Number of pixels for the k-means fit (default 20000).
#' @param seed Random seed.
#' @param static_peak,static_amp NDVI thresholds of the static class (see Details).
#' @param weak_rel Relative NDVI amplitude below which a pixel's season is weak.
#' @param features "curve" (default): the baseline curves themselves, so clusters differ mostly in
#'   greenness. "shape": each curve scaled to 0-1 between its minimum and maximum (the seasonal course:
#'   timing of green-up and senescence, moisture course) plus the relative NDVI amplitude, so that the
#'   clusters group pixels that share timing behaviour rather than greenness. For long-term trends the
#'   clusters carry the year-to-year anomalies only (see [fit_trends()]); shape and terrain describe those
#'   (snow regime, exposure) better than the greenness level.
#' @param terrain Add elevation, slope and northness (from snowman's DEM, [site_dem()]) as features
#'   (default FALSE); together they weigh as much as one curve.
#' @return A SpatRaster with the cluster of every pixel, also written to `cluster.tif` in the results
#'   folder ([ruska_dirs()]; the centres and the grid of days in `clusters.rds` in the cube folder).
#' @examples
#' \dontrun{
#' screen_cube(cube, workers = 8)          # needs the baselines and screening
#' cluster_pixels(cube, n_clusters = 8)
#' # Landsat trends: clusters by curve shape and terrain instead of greenness
#' cluster_pixels(cube, n_clusters = 8, features = "shape", terrain = TRUE)
#' }
#' @export
cluster_pixels <- function(cube, n_clusters = 12, vars = NULL, n_doy = 12,
                           min_kept = 20, n_sample = 20000, seed = 1, static_peak = 0.15, static_amp = 0.04,
                           weak_rel = 0.2, features = c("curve", "shape"), terrain = FALSE, min_share = 0.02) {
  features <- match.arg(features)
  cube <- open_cube(cube)
  ss <- read_screening(cube)
  if (is.null(vars)) vars <- intersect(c("ndvi", "ndmi", "psri", "mari"), ss$fit_vars)
  miss <- setdiff(vars, ss$fit_vars)
  if (length(miss)) stop("Not fitted in the screening: ", paste(miss, collapse = ", "), call. = FALSE)
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  kept_doy <- rep(sc$doy, round(sc$n_kept / max(1, max(sc$n_kept)) * 1000))
  rng <- stats::quantile(kept_doy, c(0.05, 0.95), names = FALSE)
  grid <- seq(rng[1], rng[2], length.out = n_doy)
  bas <- terra::rast(file.path(cube$dir, "baseline.tif"))
  k <- ss$k
  axis <- season_axis(cube)
  doy_w <- season_doy(seq(axis$window[1], axis$window[2], by = 2), axis$start_doy)
  ter <- if (terrain) terrain_features(cube) else NULL
  if (terrain && is.null(ter)) warning("No DEM found: clusters without terrain", call. = FALSE)
  feat_block <- function(row, nrows) {
    v <- terra::values(bas, row = row, nrows = nrows, mat = TRUE)
    f <- do.call(cbind, lapply(vars, function(x) {
      cv <- predict_baseline(v[, paste0(x, sprintf("_c%02d", seq_len(k))), drop = FALSE], grid)
      if (features == "shape") {
        # the curve's shape: scaled to 0-1 between its minimum and maximum, so that pixels with the
        # same seasonal course but another greenness fall together
        lo <- apply(cv, 1, min)
        cv <- (cv - lo) / pmax(apply(cv, 1, max) - lo, 0.02)
      }
      cv
    }))
    if (features == "shape") {
      nd <- predict_baseline(v[, paste0("ndvi", sprintf("_c%02d", seq_len(k))), drop = FALSE], grid)
      pk_g <- apply(nd, 1, max)
      f <- cbind(f, rel_amp = (pk_g - apply(nd, 1, min)) / pmax(pk_g, 0.05))
    }
    if (!is.null(ter)) {
      cells <- (row - 1) * cube$meta$ncol + seq_len(nrows * cube$meta$ncol)
      f <- cbind(f, ter[cells, , drop = FALSE])
    }
    wm <- read_water_mask(cube, row, nrows)
    # class: from the typical NDVI curve in the season window
    cv <- predict_baseline(v[, paste0("ndvi", sprintf("_c%02d", seq_len(k))), drop = FALSE], doy_w)
    pk <- apply(cv, 1, max)
    amp <- pk - apply(cv, 1, min)
    cls <- ifelse(pk < static_peak | (amp < static_amp & pk < 0.25), 1L,
                  ifelse(amp / pk < weak_rel, 2L, 3L))
    if (!is.null(wm)) cls[wm] <- 0L
    ok <- !is.na(v[, "n_kept"]) & v[, "n_kept"] >= min_kept & stats::complete.cases(f) & cls %in% 2:3
    if (!is.null(wm)) ok <- ok & !wm
    list(f = f, ok = ok, cls = cls)
  }
  blocks <- cube_blocks(cube, 50000)
  # pass 1: a random sample of pixels
  set.seed(seed)
  n_total <- cube$meta$nrow * cube$meta$ncol
  pick <- sort(sample.int(n_total, min(n_total, n_sample * 2)))
  samp <- list()
  for (b in seq_len(nrow(blocks))) {
    fb <- feat_block(blocks$row[b], blocks$nrows[b])
    cells <- blocks$first_cell[b] + seq_len(blocks$ncells[b]) - 1
    sel <- which(cells %in% pick & fb$ok)
    if (length(sel)) samp[[length(samp) + 1]] <- fb$f[sel, , drop = FALSE]
  }
  samp <- do.call(rbind, samp)
  if (is.null(samp) || nrow(samp) < n_clusters * 5) stop("Too few pixels with enough kept observations", call. = FALSE)
  if (nrow(samp) > n_sample) samp <- samp[sample.int(nrow(samp), n_sample), , drop = FALSE]
  # feature groups: each variable's curve (standardised as a whole), and, singly standardised, the
  # relative amplitude and the terrain columns; every group gets the weight of one curve (columns scaled
  # by sqrt(n_doy / group size))
  vi <- rep(seq_along(vars), each = n_doy)
  n_extra <- ncol(samp) - length(vi)
  if (n_extra > 0) vi <- c(vi, length(vars) + seq_len(n_extra))
  mu <- tapply(as.vector(samp), rep(vi, each = nrow(samp)), mean)
  sdv <- tapply(as.vector(samp), rep(vi, each = nrow(samp)), stats::sd)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  gw <- rep(1, length(vi))
  if (n_extra > 0) {
    grp <- c(rep("curve", length(vars) * n_doy), if (features == "shape") "amp", if (!is.null(ter)) rep("terrain", ncol(ter)))
    for (g in c("amp", "terrain")) if (any(grp == g)) gw[grp == g] <- sqrt(n_doy / sum(grp == g))
  }
  stdz <- function(f) sweep(sweep(sweep(f, 2, mu[vi], "-"), 2, sdv[vi], "/"), 2, gw, "*")
  xs <- stdz(samp)
  km <- stats::kmeans(xs, centers = n_clusters, nstart = 10, iter.max = 100)
  # tiny clusters merged into their neighbours: the smallest centre dropped, its pixels reassigned, centres
  # recomputed, until every cluster holds at least min_share of the sample
  cen <- km$centers
  repeat {
    d <- sapply(seq_len(nrow(cen)), function(j) rowSums(sweep(xs, 2, cen[j, ], "-")^2))
    a <- max.col(-matrix(d, ncol = nrow(cen)), ties.method = "first")
    sz <- tabulate(a, nrow(cen))
    if (nrow(cen) <= 2 || min(sz) >= min_share * nrow(xs)) break
    cen <- cen[-which.min(sz), , drop = FALSE]
    d <- sapply(seq_len(nrow(cen)), function(j) rowSums(sweep(xs, 2, cen[j, ], "-")^2))
    a <- max.col(-matrix(d, ncol = nrow(cen)), ties.method = "first")
    cen <- do.call(rbind, lapply(seq_len(nrow(cen)), function(j) colMeans(xs[a == j, , drop = FALSE])))
  }
  if (nrow(cen) < n_clusters)
    message("Clusters below ", 100 * min_share, " % of the pixels merged into their neighbours: ", n_clusters,
            " -> ", nrow(cen), " clusters")
  km$centers <- cen
  km$size <- sz
  n_clusters <- nrow(cen)
  # pass 2: every pixel to the nearest centre
  out <- terra::rast(bas, nlyrs = 1)
  names(out) <- "cluster"
  terra::writeStart(out, out_path(cube, "cluster.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 255)
  cout <- terra::rast(bas, nlyrs = 2)
  names(cout) <- c("class", "class_stage1")
  terra::writeStart(cout, out_path(cube, "class.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 255)
  for (b in seq_len(nrow(blocks))) {
    fb <- feat_block(blocks$row[b], blocks$nrows[b])
    terra::writeValues(cout, cbind(fb$cls, fb$cls), blocks$row[b], blocks$nrows[b])
    cl <- rep(NA_integer_, nrow(fb$f))
    if (any(fb$ok)) {
      x <- stdz(fb$f[fb$ok, , drop = FALSE])
      d <- sapply(seq_len(n_clusters), function(j) rowSums(sweep(x, 2, km$centers[j, ], "-")^2))
      cl[fb$ok] <- max.col(-matrix(d, ncol = n_clusters), ties.method = "first")
    }
    terra::writeValues(out, cl, blocks$row[b], blocks$nrows[b])
  }
  terra::writeStop(out)
  terra::writeStop(cout)
  saveRDS(list(centers = km$centers, grid = grid, vars = vars, mean = mu, sd = sdv, size = km$size,
               features = features, terrain = !is.null(ter),
               class_settings = list(static_peak = static_peak, static_amp = static_amp, weak_rel = weak_rel)),
          file.path(cube$dir, "clusters.rds"))
  invisible(terra::rast(ruska_file(cube, "cluster.tif")))
}

#' Summarise the screening of a cube
#'
#' Counts, block by block, what happens to the observations: how many pass the quality layers, how
#' many each screening test rejects and how many the area flags of [read_screen()] remove (local share
#' of contamination signatures, local blue, whole scene), overall and by month. Memory use stays small,
#' as the cube is read in blocks.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param ... Arguments passed to [read_screen()] (thresholds of the area flags).
#' @param max_cells Pixels per block (default 50000).
#' @return A list: `overall`, a named vector of counts, and `by_month`, a matrix of counts by month
#'   (rows) and outcome (columns). Outcomes: `qa_rejected`, `bright`, `dark`, `other`, `overcorrected`,
#'   `snow_mixed`, `local_share`, `local_blue`, `whole_scene`, `kept`.
#' @export
screen_summary <- function(cube, ..., max_cells = 50000) {
  cube <- open_cube(cube)
  # with the default arguments the result is kept (screen_summary.rds in the cube folder) until the screening
  # or the water mask change: it reads every observation (a 20 km Landsat site: several minutes)
  cf <- file.path(cube$dir, "screen_summary.rds")
  deps <- c(file.path(cube$dir, c("screen.tif", "screen_scenes.csv", "tblue.tif")), ruska_file(cube, "water.tif"))
  deps <- deps[file.exists(deps)]
  use_cache <- !...length()
  if (use_cache && file.exists(cf) && (!length(deps) || all(file.mtime(deps) <= file.mtime(cf)))) return(readRDS(cf))
  lab <- c(`0` = "qa_rejected", `11` = "bright", `12` = "dark", `13` = "other", `15` = "overcorrected",
           `16` = "snow_mixed", `17` = "local_share", `18` = "local_blue", `19` = "whole_scene",
           `20` = "water", `1` = "kept", `2` = "kept")
  outcomes <- unique(unname(lab))
  month <- as.integer(format(cube$scenes$date, "%m"))
  tab <- matrix(0, 12, length(outcomes), dimnames = list(month = month.abb, outcome = outcomes))
  for (b in seq_len(nrow(bl <- cube_blocks(cube, max_cells)))) {
    m <- read_screen(cube, row = bl$row[b], nrows = bl$nrows[b], detail = TRUE, ...)
    o <- lab[as.character(m)]
    t <- table(factor(rep(month, each = nrow(m)), levels = 1:12), factor(o, levels = outcomes))
    tab <- tab + unclass(t)
  }
  out <- list(overall = colSums(tab), by_month = tab)
  if (use_cache) saveRDS(out, cf)
  out
}

# Internal: the screening settings of a cube, with a clear message when the screening has not finished
read_screening <- function(cube) {
  f <- file.path(cube$dir, "screen.rds")
  if (!file.exists(f)) {
    stop("The cube has no finished screening (", f, " is missing): run screen_cube() first. It writes ",
         "screen.rds as its last step, so a run that stopped early (e.g. out of memory: lower memmax or use ",
         "fewer workers) leaves none.", call. = FALSE)
  }
  readRDS(f)
}

#' Cache the final screening codes
#'
#' Writes the codes that [read_screen()] returns (local and whole-scene area flags and the water mask
#' applied) for the whole cube to `codes.tif`, so that the cluster priors (which read every block in every
#' pass) and the pixel models read them instead of recomputing the 300 m moving windows: per block of
#' 6 rows x 150 columns x 1027 scenes, 4.5 s for the windows. [cluster_priors()] writes the cache when it
#' is missing or outdated; [read_screen()] uses it only while it is newer than screen.tif and
#' water.tif and was made with the same arguments.
#'
#' @param cube A screened `ruska_cube`.
#' @param screen_args List of arguments for [read_screen()] (default: its defaults).
#' @param rows Rows per block (default 50).
#' @return The path of codes.tif, invisibly.
#' @export
cache_screen <- function(cube, screen_args = list(), rows = 50) {
  cube <- open_cube(cube)
  args <- utils::modifyList(list(local = TRUE, radius = 300, max_share = 0.5, min_eval = 30, local_blue = 1,
                                 scene_share = 0.8, scene_blue = 2), screen_args)
  f <- file.path(cube$dir, "codes.tif")
  nr <- cube$meta$nrow
  tmpl <- terra::rast(file.path(cube$dir, "screen.tif"))
  out <- terra::rast(tmpl)
  if (file.exists(f)) unlink(f)
  terra::writeStart(out, f, datatype = "INT1U", overwrite = TRUE,
                    gdal = c("COMPRESS=DEFLATE", "INTERLEAVE=PIXEL", "TILED=NO", "BLOCKYSIZE=1"))
  for (r in seq(1, nr, by = rows)) {
    n <- min(rows, nr - r + 1)
    m <- do.call(read_screen, c(list(cube, row = r, nrows = n, cache = FALSE), args))
    terra::writeValues(out, m, r, n)
  }
  terra::writeStop(out)
  saveRDS(list(args = args, created = Sys.time()), file.path(cube$dir, "codes.rds"))
  invisible(f)
}

# Internal: path of codes.tif if it can stand in for read_screen() with these arguments, else NULL
screen_cache_valid <- function(cube, args) {
  f <- file.path(cube$dir, "codes.tif")
  meta <- file.path(cube$dir, "codes.rds")
  if (!file.exists(f) || !file.exists(meta)) return(NULL)
  info <- readRDS(meta)
  if (!identical(info$args[names(args)], args)) return(NULL)
  t0 <- file.mtime(f)
  for (g in c("screen.tif", "water.tif", "screen_scenes.csv")) {
    gf <- ruska_file(cube, g)
    if (file.exists(gf) && file.mtime(gf) > t0) return(NULL)
  }
  f
}

# Internal: a scenes x scenes window indicator as a sparse matrix. Each scene has only a few neighbours
# within the window, so dense products (pixel x scene) %*% (scene x scene) spent most of the screening time
# multiplying zeros (Kilpisjarvi Landsat subset, 1076 scenes: 72 % of screen_cube())
sparse_window <- function(M) Matrix::Matrix(M * 1, sparse = TRUE)

# Internal: dense matrix times sparse matrix, returned as a base matrix
smm <- function(x, S) as.matrix(x %*% S)
