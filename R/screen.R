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
# Scene level: a scene where most observations fail, or blue is raised on
# average, is flagged as a whole.
# ==========================================================================

# Variables whose residuals the tests use
screen_bands <- c("B02", "B08", "B11")

# Codes of the screening layer
screen_codes <- c(rejected_qa = 0L, clear = 1L, uncertain_kept = 2L, bright = 11L, dark = 12L,
                  other = 13L, scene = 14L, overcorrected = 15L)

#' Screen the observations of a cube
#'
#' Stage 2 of the workflow. For every pixel, fits robust seasonal baselines of the screening bands
#' and the indices ([fit_baseline()]), then tests every observation that passed [qa_classes()] for
#' transient departures from the baseline: brightening of blue (haze, thin cloud), darkening of NIR and
#' SWIR (shadow) and a combined departure. Uncertain observations (SCL shadow, cirrus, dark area, cloud
#' buffer) are kept only if they pass stricter thresholds. Scenes where most observations fail are
#' flagged as a whole.
#'
#' Writes into the cube directory:
#' \itemize{
#'   \item `screen.tif`: one layer per scene with the code of every observation: 0 rejected by
#'   [qa_classes()], 1 clear and kept, 2 uncertain and kept, 11 rejected as bright (haze, thin cloud),
#'   12 dark (shadow), 13 other departure, 15 atmospheric over-correction (blue at or near zero, or far
#'   below the baseline). Scene-level flags are applied by [read_screen()] (code 14).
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
#' @param scene_max_flag Scenes where a larger share of the observations shows a contamination
#'   signature (bright, dark, over-corrected) are flagged as a whole (default 0.5).
#' @param scene_blue Scenes whose mean transient blue residual of the kept observations exceeds this
#'   are flagged as a whole (default 1).
#' @param qa_args List of arguments for [qa_classes()].
#' @param max_cells Approximate number of pixels per block (default 10000; memory use per worker is
#'   roughly `max_cells` x scenes x 200 bytes).
#' @param workers Number of parallel workers (blocks).
#' @param force Screen again even if the screening exists.
#' @return The cube, invisibly.
#' @export
screen_cube <- function(cube, indices = default_indices(), k = 36, lambda = 0.03, kappa = 3, window = 20,
                        k_bright = 3, k_dark = 3, k_other = 4, uncertain_factor = 0.6, min_blue = 0.005,
                        scene_max_flag = 0.5, scene_blue = 1, qa_args = list(), max_cells = 10000,
                        workers = 1, force = FALSE) {
  cube <- open_cube(cube)
  if (!force && file.exists(file.path(cube$dir, "screen.rds"))) {
    message("Screening exists (force = TRUE screens again): ", cube$dir)
    return(invisible(cube))
  }
  indices <- unique(c("ndvi", indices))
  fit_vars <- c(screen_bands, indices)
  bands <- unique(c(screen_bands, "B03", index_bands(indices)))
  miss <- setdiff(bands, cube$meta$settings$bands)
  if (length(miss)) stop("Bands missing from the cube: ", paste(miss, collapse = ", "), call. = FALSE)
  settings <- list(indices = indices, fit_vars = fit_vars, k = k, lambda = lambda, kappa = kappa, window = window,
                   k_bright = k_bright, k_dark = k_dark, k_other = k_other,
                   uncertain_factor = uncertain_factor, min_blue = min_blue, scene_max_flag = scene_max_flag,
                   scene_blue = scene_blue, qa_args = qa_args, period = 365.25)

  ns <- nrow(cube$scenes)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  wopt <- cube_gdal_options()
  scr <- terra::rast(tmpl, nlyrs = ns)
  names(scr) <- cube$scenes$key
  terra::writeStart(scr, file.path(cube$dir, "screen.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 255, gdal = wopt)
  bnames <- c(as.vector(t(outer(fit_vars, sprintf("_c%02d", seq_len(k)), paste0))),
              paste0(fit_vars, "_scale"), "n_clear", "n_kept", "gap_start", "gap_end")
  bas <- terra::rast(tmpl, nlyrs = length(bnames))
  names(bas) <- bnames
  terra::writeStart(bas, file.path(cube$dir, "baseline.tif"), overwrite = TRUE, datatype = "FLT4S",
                    gdal = wopt)

  blocks <- cube_blocks(cube, max_cells)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  stats <- data.frame(n_eval = numeric(ns), n_flag = numeric(ns), n_kept = numeric(ns),
                      sum_tblue = numeric(ns))
  nw <- max(1, future::nbrOfWorkers())
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  for (bt in batches) {
    res <- future.apply::future_lapply(bt, function(b) {
      screen_block(cube, blocks$row[b], blocks$nrows[b], bands = bands, indices = indices,
                   settings = settings)
    }, future.seed = TRUE)
    for (i in seq_along(bt)) {
      b <- bt[i]
      r <- res[[i]]
      terra::writeValues(scr, matrix(as.integer(r$codes), nrow(r$codes)), blocks$row[b], blocks$nrows[b])
      bv <- cbind(do.call(cbind, r$coef), r$scale, r$n_clear, r$n_kept, r$gap_start, r$gap_end)
      terra::writeValues(bas, bv, blocks$row[b], blocks$nrows[b])
      stats <- stats + r$stats
    }
    rm(res)
  }
  terra::writeStop(scr)
  terra::writeStop(bas)

  sc <- data.frame(layer = seq_len(ns), key = cube$scenes$key, date = cube$scenes$date, doy = cube$scenes$doy,
                   n_eval = stats$n_eval, n_kept = stats$n_kept,
                   flag_share = ifelse(stats$n_eval > 0, stats$n_flag / stats$n_eval, NA),
                   mean_tblue = ifelse(stats$n_kept > 0, stats$sum_tblue / stats$n_kept, NA))
  enough <- sc$n_eval >= max(50, 0.02 * terra::ncell(tmpl))
  sc$scene_flag <- enough & ((!is.na(sc$flag_share) & sc$flag_share > scene_max_flag) |
                               (!is.na(sc$mean_tblue) & sc$mean_tblue > scene_blue))
  utils::write.csv(sc, file.path(cube$dir, "screen_scenes.csv"), row.names = FALSE)
  saveRDS(c(settings, list(created = Sys.time())), file.path(cube$dir, "screen.rds"))
  message("Screening written: ", sum(sc$scene_flag), " of ", ns, " scenes flagged as a whole")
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
  stats <- data.frame(n_eval = numeric(ns), n_flag = numeric(ns), n_kept = numeric(ns), sum_tblue = numeric(ns))
  empty <- list(codes = codes, coef = lapply(fit_vars, function(v) matrix(NA_real_, npix, k)),
                scale = matrix(NA_real_, npix, length(fit_vars)), n_clear = rowSums(cls == 1L),
                n_kept = numeric(npix), gap_start = rep(NA_real_, npix), gap_end = rep(NA_real_, npix),
                stats = stats)
  cols <- which(colSums(cls > 0L) > 0)
  if (length(cols) < 5) return(empty)

  # only the scenes with observations in this block
  cls_c <- cls[, cols, drop = FALSE]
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

  # transient standardised residuals
  X <- cyclic_basis(doy, k)
  N <- abs(outer(dates, dates, "-")) <= settings$window
  diag(N) <- FALSE
  wn <- fit$w * (cls_c == 1L)
  den <- wn %*% N
  tres <- list()
  for (v in c(screen_bands, "ndvi")) {
    z <- (Y[[v]] - fit$coef[[v]] %*% t(X)) / fit$scale[, v]
    z0 <- z
    z0[is.na(z0)] <- 0
    zn <- ((wn * z0) %*% N) / den
    zn[!is.finite(zn)] <- 0
    tres[[v]] <- z - zn
  }
  f <- ifelse(cls_c == 2L, settings$uncertain_factor, 1)
  tb <- tres$B02
  bright <- tb > settings$k_bright * f & (tres$ndvi < 0 | tb > 2 * settings$k_bright * f)
  dark <- tres$B08 < -settings$k_dark * f & tres$B11 < -settings$k_dark * f
  overcorr <- low_blue | tb < -settings$k_bright * f
  # the combined departure only where there are trusted neighbours in time: the first observations after
  # snowmelt have none and would be judged against the pooled baseline alone, which mixes early and
  # late years
  supported <- den >= 1.5
  dcomb <- sqrt((tres$B02^2 + tres$B08^2 + tres$B11^2 + tres$ndvi^2) / 4)
  other <- dcomb > settings$k_other * f & supported
  ev <- cls_c > 0L
  bright[is.na(bright)] <- FALSE
  dark[is.na(dark)] <- FALSE
  other[is.na(other)] <- FALSE
  overcorr[is.na(overcorr)] <- FALSE
  cc <- matrix(0L, npix, length(cols))
  cc[ev] <- cls_c[ev]
  cc[ev & other] <- 13L
  cc[ev & dark] <- 12L
  cc[ev & bright] <- 11L
  cc[ev & overcorr] <- 15L
  codes[, cols] <- as.raw(cc)

  kept <- cc %in% c(1L, 2L)
  dim(kept) <- dim(cc)
  stats$n_eval[cols] <- colSums(ev)
  sig <- cc %in% c(11L, 12L, 15L)                       # contamination signatures only
  dim(sig) <- dim(cc)
  stats$n_flag[cols] <- colSums(sig)
  stats$n_kept[cols] <- colSums(kept)
  tbc <- pmin(pmax(tb, -5), 5)
  tbc[!kept | is.na(tbc)] <- 0
  stats$sum_tblue[cols] <- colSums(tbc)
  list(codes = codes, coef = fit$coef, scale = fit$scale, n_clear = rowSums(cls == 1L),
       n_kept = rowSums(kept), gap_start = fit$gap_start, gap_end = fit$gap_end, stats = stats)
}

#' Read the screening of a block
#'
#' Reads the codes written by [screen_cube()] for whole rows of the cube, with the scene-level flags
#' applied (kept observations of flagged scenes get code 14).
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param row,nrows Rows to read (default: all).
#' @return A pixel x scene integer matrix of codes: 0 rejected by the quality layers, 1 clear and kept,
#'   2 uncertain and kept, 11 bright (haze, thin cloud), 12 dark (shadow), 13 other departure, 14
#'   scene flagged as a whole, 15 atmospheric over-correction. Observations with codes 1 and 2 are the
#'   ones to use.
#' @export
read_screen <- function(cube, row = 1, nrows = NULL) {
  cube <- open_cube(cube)
  f <- file.path(cube$dir, "screen.tif")
  if (!file.exists(f)) stop("No screening in ", cube$dir, ". Run screen_cube() first.", call. = FALSE)
  if (is.null(nrows)) nrows <- cube$meta$nrow - row + 1
  m <- terra::values(terra::rast(f), row = row, nrows = nrows, mat = TRUE)
  dimnames(m) <- NULL
  m[is.na(m)] <- 0L
  storage.mode(m) <- "integer"
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  fl <- which(sc$scene_flag)
  if (length(fl)) {
    sub <- m[, fl, drop = FALSE]
    sub[sub %in% c(1L, 2L)] <- 14L
    m[, fl] <- sub
  }
  m
}

#' Cluster pixels by their seasonal course
#'
#' Groups pixels with similar baselines (stage 1 of [screen_cube()]): the baseline curves of the chosen
#' variables are evaluated on a grid of days covering the season with observations, standardised per
#' variable, and clustered with k-means on a sample of pixels; every pixel is then assigned to the
#' nearest cluster centre. The clusters come from the imagery alone (no climate or land cover data),
#' and serve as the landscape-level priors of the pixel models.
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory.
#' @param n_clusters Number of clusters (default 12).
#' @param vars Variables whose baselines describe the pixels (default NDVI, NDMI, PSRI, mARI; must
#'   have been fitted in [screen_cube()]).
#' @param n_doy Number of days in the grid (default 12).
#' @param min_kept Pixels with fewer kept observations get no cluster (default 20).
#' @param n_sample Number of pixels for the k-means fit (default 20000).
#' @param seed Random seed.
#' @return A SpatRaster with the cluster of every pixel, also written to `cluster.tif` in the cube
#'   directory (the centres and the grid of days in `clusters.rds`).
#' @export
cluster_pixels <- function(cube, n_clusters = 12, vars = c("ndvi", "ndmi", "psri", "mari"), n_doy = 12,
                           min_kept = 20, n_sample = 20000, seed = 1) {
  cube <- open_cube(cube)
  ss <- readRDS(file.path(cube$dir, "screen.rds"))
  miss <- setdiff(vars, ss$fit_vars)
  if (length(miss)) stop("Not fitted in the screening: ", paste(miss, collapse = ", "), call. = FALSE)
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  kept_doy <- rep(sc$doy, round(sc$n_kept / max(1, max(sc$n_kept)) * 1000))
  rng <- stats::quantile(kept_doy, c(0.05, 0.95), names = FALSE)
  grid <- seq(rng[1], rng[2], length.out = n_doy)
  bas <- terra::rast(file.path(cube$dir, "baseline.tif"))
  k <- ss$k
  feat_block <- function(row, nrows) {
    v <- terra::values(bas, row = row, nrows = nrows, mat = TRUE)
    f <- do.call(cbind, lapply(vars, function(x) {
      predict_baseline(v[, paste0(x, sprintf("_c%02d", seq_len(k))), drop = FALSE], grid)
    }))
    list(f = f, ok = !is.na(v[, "n_kept"]) & v[, "n_kept"] >= min_kept & stats::complete.cases(f))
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
  vi <- rep(seq_along(vars), each = n_doy)
  mu <- tapply(as.vector(samp), rep(vi, each = nrow(samp)), mean)
  sdv <- tapply(as.vector(samp), rep(vi, each = nrow(samp)), stats::sd)
  stdz <- function(f) sweep(sweep(f, 2, mu[vi], "-"), 2, sdv[vi], "/")
  km <- stats::kmeans(stdz(samp), centers = n_clusters, nstart = 10, iter.max = 100)
  # pass 2: every pixel to the nearest centre
  out <- terra::rast(bas, nlyrs = 1)
  names(out) <- "cluster"
  terra::writeStart(out, file.path(cube$dir, "cluster.tif"), overwrite = TRUE, datatype = "INT1U",
                    NAflag = 255)
  for (b in seq_len(nrow(blocks))) {
    fb <- feat_block(blocks$row[b], blocks$nrows[b])
    cl <- rep(NA_integer_, nrow(fb$f))
    if (any(fb$ok)) {
      x <- stdz(fb$f[fb$ok, , drop = FALSE])
      d <- sapply(seq_len(n_clusters), function(j) rowSums(sweep(x, 2, km$centers[j, ], "-")^2))
      cl[fb$ok] <- max.col(-matrix(d, ncol = n_clusters), ties.method = "first")
    }
    terra::writeValues(out, cl, blocks$row[b], blocks$nrows[b])
  }
  terra::writeStop(out)
  saveRDS(list(centers = km$centers, grid = grid, vars = vars, mean = mu, sd = sdv, size = km$size),
          file.path(cube$dir, "clusters.rds"))
  invisible(terra::rast(file.path(cube$dir, "cluster.tif")))
}
