# ==========================================================================
# Stages 3-4: cluster priors and pixel models
#
# For every pixel and variable:
#
#   y(t) = base(doy) + b * A_c(t) + g_y(s) + e
#
#   base   the pixel's typical seasonal curve (stage 1 baseline)
#   A_c    the anomaly of the pixel's cluster in season-year y (stage 3): how
#          the year departed from typical for pixels of the same kind
#   b      the pixel's sensitivity to its cluster's anomalies (shrunk to 1)
#   g_y    the pixel's own anomaly in season-year y, beyond b * A_c: a smooth
#          curve over the season, shrunk to zero
#
# In a well-observed year the pixel follows its own data; in a data-poor year
# g_y shrinks towards zero and the pixel follows its typical curve plus its
# cluster's anomaly. The data support of every pixel-year is reported with
# the metrics, because cloudiness correlates with weather and the prior
# dominates where data are few.
#
# Season-years start in the middle of the landscape's longest gap without
# kept observations (mid-winter in snowy landscapes), so no season is cut in
# two, in either hemisphere. s is the day within the season-year.
#
# Everything is fitted on standardised residuals (y - base) / scale, with the
# pixel's robust residual scale from stage 1, so the penalties are in units of
# observation precision. Observations kept as uncertain by the screening get
# lower weight (uncertain_weight).
# ==========================================================================

#' Season-years of a screened cube
#'
#' Defines the season-years of a landscape so that no growing season is cut in two (in either
#' hemisphere). Where the year has a long period without kept observations (at least `min_gap` days of
#' 5-day bins with less than 1 % of the busiest bin; the snowy or polar-night winter), each season-year
#' starts in its middle. Elsewhere (observations all year: tropics, drylands, Mediterranean climates)
#' it starts on the day of the landscape's lowest greenness: the minimum of the median stage-1 NDVI
#' baseline over the pixels (the gap rule alone would put the start at the cloudiest time of the year,
#' which in the tropics is the green peak). A season-year is labelled with the calendar year in which
#' it starts.
#'
#' @param cube A screened `ruska_cube` (see [screen_cube()]).
#' @param min_gap Shortest period without observations (days) that defines the start (default 30).
#' @return A list: `start_doy` (day of year on which season-years start), `rule` ("gap" or
#'   "greenness"), `season_year` and `s` (the season-year and the day within it, 1-366, of every
#'   scene), `window` (days within the season-year covering 96 % of the kept observations of the
#'   landscape, used for the metrics) and `years`.
#' @examples
#' \dontrun{
#' ax <- season_axis(cube)                   # after screen_cube()
#' }
#' @export
season_axis <- function(cube, min_gap = 30) {
  cube <- open_cube(cube)
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  doy <- cube$scenes$doy
  bin <- 5
  nb <- ceiling(366 / bin)
  b <- pmin(nb, floor((doy - 1) / bin) + 1)
  cnt <- as.numeric(tapply(sc$n_kept, factor(b, levels = seq_len(nb)), sum))
  cnt[is.na(cnt)] <- 0
  has <- cnt > 0.01 * max(cnt)
  run <- best <- best_end <- 0
  for (i in c(seq_len(nb), seq_len(nb))) {
    run <- if (has[i]) 0 else min(run + 1, nb)
    if (run > best) {
      best <- run
      best_end <- i
    }
  }
  start_doy <- NA
  rule <- "gap"
  if (best * bin >= min_gap) {
    centre <- best_end - (best - 1) / 2
    start_doy <- ((centre - 1) %% nb) * bin + bin / 2 + 1
  } else {
    start_doy <- greenness_minimum(cube)
    rule <- "greenness"
    if (is.na(start_doy)) {
      start_doy <- (which.min(cnt) - 1) * bin + bin / 2 + 1
      rule <- "fewest observations"
    }
  }
  start_doy <- ((round(start_doy) - 1) %% 365) + 1
  shifted <- cube$scenes$date - (start_doy - 1)
  sy <- as.integer(format(shifted, "%Y"))
  s <- as.integer(format(shifted, "%j"))
  w <- sc$n_kept
  ss <- rep(s, round(w / max(1, max(w)) * 2000))
  window <- if (length(ss)) round(stats::quantile(ss, c(0.02, 0.98), names = FALSE)) else c(1, 366)
  list(start_doy = start_doy, rule = rule, season_year = sy, s = s, window = window,
       years = sort(unique(sy[w > 0])))
}

# Internal: day of year of the landscape's lowest greenness, the minimum of the median stage-1 NDVI
# baseline over (up to 20 000 evenly spaced) pixels; NA without an NDVI baseline
greenness_minimum <- function(cube, max_cells = 20000) {
  f <- file.path(cube$dir, "baseline.tif")
  if (!file.exists(f)) return(NA)
  r <- terra::rast(f)
  cn <- grep("^ndvi_c[0-9]+$", names(r), value = TRUE)
  if (!length(cn)) return(NA)
  n <- terra::ncell(r)
  cells <- unique(round(seq(1, n, length.out = min(n, max_cells))))
  cf <- as.matrix(terra::extract(r[[cn]], cells))
  cf <- cf[stats::complete.cases(cf), , drop = FALSE]
  if (!nrow(cf)) return(NA)
  med <- apply(cf %*% t(cyclic_basis(1:365, ncol(cf))), 2, stats::median)
  which.min(med)
}

# Internal: day of year of days s within season-years starting on start_doy
season_doy <- function(s, start_doy) ((s + start_doy - 2) %% 365) + 1

#' B-spline basis within a season-year
#'
#' Cubic B-splines with `k` basis functions over days 1-366 of a season-year (not cyclic: each
#' season-year has its own curve).
#'
#' @param s Day within the season-year.
#' @param k Number of basis functions (default 48, knot spacing about 8 days: needed to follow shifts
#'   of a few days in a steep green-up).
#' @return A matrix with `length(s)` rows and `k` columns.
#' @export
year_basis <- function(s, k = 48) {
  if (!length(s)) return(matrix(0, 0, k))
  h <- 367 / (k - 3)
  knots <- seq(-3 * h, 367 + 3 * h, length.out = k + 4)
  splines::splineDesign(knots, s, ord = 4, outer.ok = TRUE)
}

# Internal: penalty of the season-year curves: second differences (smoothness) and a ridge (shrinkage
# to zero, i.e. towards the prior)
year_penalty <- function(k, lambda, mu) {
  D <- diff(diag(k), differences = 2)
  lambda * crossprod(D) + mu * diag(k)
}

# Internal: the season-year penalty of every variable. `lambda` and `mu` are single values or named
# vectors, e.g. c(100, psri = 10): the unnamed element is the default of the variables not named. Returns
# one matrix when all variables share it, else a list by variable.
year_penalties <- function(k, lambda, mu, vars) {
  val <- function(x, v) {
    if (is.null(names(x))) return(x[[1]])
    if (v %in% names(x)) return(x[[v]])
    u <- x[names(x) == ""]
    if (!length(u)) stop("No default (unnamed) value in c(", paste(names(x), x, sep = " = ", collapse = ", "),
                         ") for ", v, call. = FALSE)
    u[[1]]
  }
  pens <- lapply(vars, function(v) year_penalty(k, val(lambda, v), val(mu, v)))
  names(pens) <- vars
  if (all(vapply(pens, identical, logical(1), pens[[1]]))) pens[[1]] else pens
}

# Internal: distinct penalties of the variables (pen: one matrix or a list by variable), so that the
# factors of the season-year systems are computed once per distinct penalty
pen_groups <- function(pen, vars) {
  pens <- if (is.list(pen)) pen[vars] else rep(list(pen), length(vars))
  names(pens) <- vars
  upen <- list()
  group <- integer(length(vars))
  for (i in seq_along(vars)) {
    m <- which(vapply(upen, identical, logical(1), pens[[i]]))
    if (!length(m)) {
      upen <- c(upen, list(pens[[i]]))
      m <- length(upen)
    }
    group[i] <- m
  }
  names(group) <- vars
  list(pens = pens, upen = upen, group = group)
}

# Internal: X'WX of every pixel for a banded basis (cubic B-splines overlap with 3 neighbours), as
# rows of length k^2
wcross_banded <- function(W, X, band = 3) {
  k <- ncol(X)
  pr <- expand.grid(i = seq_len(k), d = 0:band)
  pr$j <- pr$i + pr$d
  pr <- pr[pr$j <= k, ]
  Zs <- Matrix::Matrix(X[, pr$i, drop = FALSE] * X[, pr$j, drop = FALSE], sparse = TRUE)
  Gb <- as.matrix(W %*% Zs)
  G <- matrix(0, nrow(W), k * k)
  G[, (pr$j - 1) * k + pr$i] <- Gb
  G[, (pr$i - 1) * k + pr$j] <- Gb
  G
}

# Internal: band storage [n, k, bw + 1] (element [, i, d + 1] = A[i, i - d]) of the banded systems of
# the season-year curves: X'WX (from wcross_banded's products) plus the penalty
band_system <- function(W, X, pen, bw = 3, ridge = NULL) {
  k <- ncol(X)
  n <- nrow(W)
  B <- array(0, c(n, k, bw + 1))
  pr <- expand.grid(i = seq_len(k), d = 0:bw)
  pr$j <- pr$i + pr$d
  pr <- pr[pr$j <= k, ]
  Zs <- Matrix::Matrix(X[, pr$i, drop = FALSE] * X[, pr$j, drop = FALSE], sparse = TRUE)
  Gb <- as.matrix(W %*% Zs)
  for (m in seq_len(nrow(pr))) {
    # element (j, i) of the lower triangle, j = i + d
    B[, pr$j[m], pr$d[m] + 1] <- Gb[, m] + pen[pr$j[m], pr$i[m]]
  }
  # an extra per-pixel ridge (shrinkage towards the priors) on the diagonal
  if (!is.null(ridge) && any(ridge != 0)) B[, , 1] <- B[, , 1] + ridge
  B
}

# Internal: batched banded Cholesky factorisation (band storage as in band_system)
chol_band_many <- function(B) {
  d <- dim(B)
  k <- d[2]
  bw <- d[3] - 1
  L <- array(0, d)
  for (j in seq_len(k)) {
    s <- B[, j, 1]
    for (m in seq_len(min(bw, j - 1))) s <- s - L[, j, m + 1]^2
    L[, j, 1] <- sqrt(pmax(s, 1e-10))
    for (dd in seq_len(min(bw, k - j))) {
      i <- j + dd
      v <- B[, i, dd + 1]
      # sum over columns c < j that are within the band of both rows i and j
      for (c0 in seq.int(max(1, i - bw), length.out = max(0, j - max(1, i - bw)))) {
        v <- v - L[, i, i - c0 + 1] * L[, j, j - c0 + 1]
      }
      L[, i, dd + 1] <- v / L[, j, 1]
    }
  }
  L
}

# Internal: solves the banded systems given their factors; b: matrix [n, k]
chol_band_solve <- function(L, b) {
  if (is.list(b)) return(chol_band_solve_multi(L, b))
  d <- dim(L)
  k <- d[2]
  bw <- d[3] - 1
  y <- matrix(0, d[1], k)
  for (i in seq_len(k)) {
    s <- b[, i]
    for (m in seq_len(min(bw, i - 1))) s <- s - L[, i, m + 1] * y[, i - m]
    y[, i] <- s / L[, i, 1]
  }
  x <- matrix(0, d[1], k)
  for (i in k:1) {
    s <- y[, i]
    for (m in seq_len(min(bw, k - i))) s <- s - L[, i + m, m + 1] * x[, i + m]
    x[, i] <- s / L[, i, 1]
  }
  x
}

# Internal: several right-hand sides at once (list of pixel x k matrices), with one pass over the factor
chol_band_solve_multi <- function(L, b) {
  d <- dim(L)
  n <- d[1]
  k <- d[2]
  bw <- d[3] - 1
  nr <- length(b)
  # each band row of the right-hand sides as one n x nr matrix (contiguous), instead of slices of a
  # 3-d array: 2x faster, identical results (2026-12-17)
  Bm <- matrix(unlist(b, use.names = FALSE), n * k, nr)
  Ld <- lapply(seq_len(bw + 1), function(m) matrix(L[, , m], n, k))
  y <- vector("list", k)
  for (i in seq_len(k)) {
    s <- Bm[(i - 1) * n + seq_len(n), , drop = FALSE]
    for (m in seq_len(min(bw, i - 1))) s <- s - Ld[[m + 1]][, i] * y[[i - m]]
    y[[i]] <- s / Ld[[1]][, i]
  }
  for (i in k:1) {
    s <- y[[i]]
    for (m in seq_len(min(bw, k - i))) s <- s - Ld[[m + 1]][, i + m] * y[[i + m]]
    y[[i]] <- s / Ld[[1]][, i]
  }
  Y <- do.call(cbind, y)
  lapply(seq_len(nr), function(r) Y[, (seq_len(k) - 1) * nr + r, drop = FALSE])
}

# Internal: the data of a block for stages 3-4: observation weights from the screening, standardised
# residuals from the baselines (z, NA as 0 with weight 0), residual scales, baseline coefficients and
# clusters. Built one variable at a time to keep memory low.
#
# Low-sun colour artefact: with the sun low (late autumn in the north), Sen2Cor often leaves blue above
# red (B02 > B04) where the surface is not snowy (NDSI < 0) and NDVI is normal; PSRI ((red - blue) / B06)
# then falls 2-3 residual scales below the pixel's baseline (Varanger, sun < 18 deg: a third of the kept
# late-season observations), and the curves of the colour indices dive at the end of the season. Such
# observations get weight 0 for every index (`screen_args$low_sun_blue`, sun elevation in degrees,
# default 20; 0 to switch off). In summer, blue above red is common over dense canopy (red ~0.02) and
# harmless, hence the sun condition.
#
# Dark observations (deep terrain shadow, mostly over bare ground) are dropped too: the indices are ratios,
# and with reflectances near 0.01 they jump about (mARI divides by green and red-edge reflectance).
# Sunlit vegetation is never that dark in the near infrared. `screen_args$dark_nir` (default 0.03): B08
# below it drops the observation; `screen_args$dark_vis` (default 0.01): for the colour indices, also
# B03, B05 (mARI, ARI) or B06 (PSRI) below it. 0 switches either off.
#
# Large sun deficits (multi-sensor Landsat cubes): an observation taken with the sun more than
# `screen_args$max_sun_deficit` degrees (default 15; 0 off) below the reference sensor's typical sun of the day
# gets weight 0. Only late Landsat 7 reaches that, at low latitudes (Kilimanjaro 2021-2023: 18-32 degrees,
# 62 % of its observations; Kilpisjarvi a few degrees), where the sun-angle terms of the correction are
# extrapolated far beyond the global pairs (pairs: NDVI +0.008..+0.009 observed vs -0.013..-0.017 predicted at
# Kilimanjaro and Mt Elgon); Landsat 8 and 9 cover those years.
model_rule_names <- c("low_sun_blue", "dark_nir", "dark_vis", "shade_ci", "shade_weight", "max_sun_deficit")

# Internal: the settings of the model-stage observation rules (low sun, darkness) from screen_args
model_rules <- function(screen_args) {
  g <- function(n, d) if (is.null(screen_args[[n]])) d else screen_args[[n]]
  list(low_sun_blue = g("low_sun_blue", 20), dark_nir = g("dark_nir", 0.03), dark_vis = g("dark_vis", 0.01),
       shade_ci = g("shade_ci", 0.2), shade_weight = g("shade_weight", 0.5),
       max_sun_deficit = g("max_sun_deficit", 15))
}

# Internal: the bands the model-stage observation rules need for these variables
rule_bands <- function(rules, vars) {
  b <- character(0)
  if (rules$low_sun_blue > 0) b <- c(b, "B02", "B04")
  if (rules$dark_nir > 0) b <- c(b, "B08")
  if (rules$dark_vis > 0) {
    if (any(c("mari", "ari") %in% vars)) b <- c(b, "B03", "B05")
    if ("psri" %in% vars) b <- c(b, "B06")
  }
  unique(b)
}

# Internal: observations dropped by the model-stage rules (pixel x scene logical); refl: list of band
# matrices (reflectance), sun: sun elevation per scene (columns)
rule_drop <- function(refl, sun, rules, vars) {
  npix <- nrow(refl[[1]])
  drop <- matrix(FALSE, npix, ncol(refl[[1]]))
  lt <- function(b, x) !is.na(refl[[b]]) & refl[[b]] < x
  if (rules$low_sun_blue > 0) {
    low <- matrix(!is.na(sun) & sun < rules$low_sun_blue, npix, length(sun), byrow = TRUE)
    drop <- drop | (low & !is.na(refl$B02) & !is.na(refl$B04) & refl$B02 > refl$B04)
  }
  if (rules$dark_nir > 0) drop <- drop | lt("B08", rules$dark_nir)
  if (rules$dark_vis > 0) {
    if (any(c("mari", "ari") %in% vars)) drop <- drop | lt("B03", rules$dark_vis) | lt("B05", rules$dark_vis)
    if ("psri" %in% vars) drop <- drop | lt("B06", rules$dark_vis)
  }
  drop
}

pm_block_data <- function(cube, row, nrows, vars, ss, uncertain_weight, screen_args = list(), sharpness = TRUE) {
  rules <- model_rules(screen_args)
  screen_args <- screen_args[setdiff(names(screen_args), model_rule_names)]
  codes <- do.call(read_screen, c(list(cube, row = row, nrows = nrows), screen_args))
  npix <- nrow(codes)
  ns <- ncol(codes)
  w <- matrix(0, npix, ns)
  w[codes == 1L] <- 1
  w[codes == 2L] <- uncertain_weight
  rm(codes)
  cols <- which(colSums(w) > 0)
  bv <- terra::values(terra::rast(file.path(cube$dir, "baseline.tif")), row = row, nrows = nrows, mat = TRUE)
  cl_file <- ruska_file(cube, "cluster.tif")
  cl <- if (file.exists(cl_file)) {
    terra::values(terra::rast(cl_file), row = row, nrows = nrows, mat = FALSE)
  } else rep(NA, npix)
  cl[is.na(cl)] <- 0
  cls_file <- ruska_file(cube, "class.tif")
  cls <- if (file.exists(cls_file)) {
    terra::values(terra::rast(cls_file, lyrs = 1), row = row, nrows = nrows, mat = FALSE)
  } else rep(3L, npix)
  static <- !is.na(cls) & cls == 1L
  out <- list(cols = cols, npix = npix, cl = as.integer(cl), bv = bv, static = static)
  if (length(cols) == 0) return(out)
  w <- w[, cols, drop = FALSE]
  rb <- union(union(index_bands(vars), rule_bands(rules, vars)), "B08")
  refl <- read_cube(cube, row = row, nrows = nrows, bands = rb, qa = FALSE)$refl
  if (length(cols) < ns) for (b in names(refl)) refl[[b]] <- refl[[b]][, cols, drop = FALSE]
  w[rule_drop(refl, cube$scenes$sun_elevation[cols], rules, vars)] <- 0
  nir_obs <- refl$B08
  refl <- refl[intersect(names(refl), index_bands(vars))]
  ind <- calc_indices(refl, vars)
  rm(refl)
  Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
  scale <- matrix(NA_real_, npix, length(vars), dimnames = list(NULL, vars))
  for (v in vars) scale[, v] <- bv[, paste0(v, "_scale")]
  w[!apply(is.finite(scale), 1, all), ] <- 0
  z <- list()
  for (v in vars) {
    cf <- bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
    z[[v]] <- (ind[[v]] - cf %*% t(Xb)) / scale[, v]
    ind[[v]] <- NA
    w[!is.finite(z[[v]])] <- 0
    }
  rm(ind)
  # sensor harmonisation (multi-sensor cubes with sensors.rds): the estimated offset of each observation's
  # sensor at its greenness level and sun elevation, and the illumination terms, are removed, so that all
  # observations are on the reference sensor's scale under the season's typical illumination
  so <- sensor_table(cube)
  if (!is.null(so)) {
    lev <- bv[, paste0("ndvi", sprintf("_c%02d", seq_len(ss$k))), drop = FALSE] %*% t(Xb)
    sens <- sensor_class(cube$scenes)[cols]
    il <- illum_covariates(cube, row, nrows, cols)
    if (!isTRUE(so$terrain)) il$dcosi <- il$ci <- il$ci0 <- il$ddark <- NULL
    il$nir <- nir_obs
    il$nir0 <- baseline_nir(bv, cube$scenes$doy[cols], ss$k)   # the pixels' own NIR on the day (shade_key "intrinsic")
    for (v in vars) {
      off <- sensor_correction(so, v, sens, lev, il, cols)
      # systematic sub-pixel position offsets of the sensor classes (geometry_vectors()): the misregistration
      # error -grad(baseline) . v of each observation, from the neighbours' baselines (no resampling)
      go <- geometry_correction(cube, so$geom, v, sens, Xb, row, nrows, ss$k)
      if (!is.null(go)) off <- if (is.null(off)) go else off + go
      # sensor sharpness (sensor_sharpness()): the older sensors' wider point-spread function adds
      # k x Laplacian(baseline) at sharp features
      sh <- if (sharpness) sharpness_correction(cube, so$sharp, v, sens, Xb, row, nrows, ss$k) else NULL
      if (!is.null(sh)) off <- if (is.null(off)) sh else off + sh
      if (!is.null(off)) z[[v]] <- z[[v]] - off / scale[, v]
    }
    # deep shade (sun incidence on the slope cos i < shade_ci): pair differences are ~40 % noisier there and
    # carry the largest sensor correction (781-area pairs), so these observations count less
    if (!is.null(il$ci) && rules$shade_weight < 1) {
      dark <- is.finite(il$ci) & il$ci < rules$shade_ci
      w[dark] <- w[dark] * rules$shade_weight
    }
    # large sun deficits against the reference sensor's typical sun (late Landsat 7 at low latitudes): left out
    if (!is.null(rules$max_sun_deficit) && rules$max_sun_deficit > 0 && !is.null(il$dsun)) {
      far <- which(is.finite(il$dsun) & il$dsun < -rules$max_sun_deficit)
      if (length(far)) w[, far] <- 0
    }
    rm(lev, il)
  }
  rm(nir_obs)
  for (v in vars) z[[v]][w == 0] <- 0
  # static pixels (class 1: bare ground) take no part in the models; their observations are kept aside
  # for the level metrics of fit_pixels()
  if (any(static)) {
    out$static_obs <- list(w = w[static, , drop = FALSE], z = lapply(z, function(m) m[static, , drop = FALSE]))
    w[static, ] <- 0
    for (v in vars) z[[v]][static, ] <- 0
  }
  c(out, list(w = w, z = z, scale = scale))
}

# Internal: a function returning the standardised prior anomalies of a variable for the pixels of a
# block (pixel x scene, NA as 0)
pm_prior_fun <- function(d, priors, cols) {
  function(v) {
    P <- prior_obs(priors, v, cols)[d$cl + 1, , drop = FALSE] / d$scale[, v]
    P[!is.finite(P)] <- 0
    P
  }
}

# Internal: blocks of rows for stages 3-4, sized so that a worker process needs about memmax GB. Per
# pixel, measured on a 501-pixel-wide synthetic site: about `per_scene` bytes per scene of the cube (the
# block data, the residual matrices and their temporaries) plus `per_year` bytes per season-year (the
# banded factors and the season-year coefficients); 12 bytes per pixel-scene for reading the screening
# codes, which include a halo of rows for the local area flags; and about 0.5 GB fixed (R, packages, the
# GDAL cache, the moving-window chunks of read_screen()). max_cells, if given, overrides.
pm_blocks <- function(cube, memmax, per_scene, per_year = 0, n_years = 1, screen_args = list(),
                      max_cells = NULL) {
  if (!is.null(max_cells)) return(cube_blocks(cube, max_cells))
  nc <- cube$meta$ncol
  ns <- nrow(cube$scenes)
  local <- if (is.null(screen_args$local)) TRUE else screen_args$local
  radius <- if (is.null(screen_args$radius)) 300 else screen_args$radius
  h <- if (local) max(1, round(radius / cube$meta$res[1])) else 0
  avail <- memmax * 1e9 - 0.5e9 - 12 * 2 * h * nc * ns
  rows <- floor(avail / (nc * (ns * (per_scene + 12) + per_year * n_years)))
  if (rows < 1) {
    warning("memmax = ", memmax, " GB is too small for one row of ", nc, " pixels and ", ns,
            " scenes; using single rows", call. = FALSE)
    rows <- 1
  }
  cube_blocks(cube, rows * nc)
}

# Internal: limit GDAL's block cache (by default 5 % of the RAM that GDAL sees, in every process: on a
# large node much more than a job's share); returns the old size (MB)
limit_gdal_cache <- function(mb = 256) {
  old <- terra::gdalCache()
  terra::gdalCache(mb)
  invisible(old)
}

#' Cluster priors: the anomalies of every cluster in every season-year
#'
#' Stage 3 of the workflow. For every cluster of [cluster_pixels()] (and for the whole landscape, as
#' cluster 0, used for pixels without a cluster), describes how every season-year departed from the
#' pixels' typical curves (stage 1):
#'
#' * a timing shift (`timing = TRUE`): days by which the season came later (positive) or earlier
#'   (negative), separately in spring and in autumn. Each pixel's typical curve is shifted at its own
#'   phenological time (spring before the pixel's NDVI peak, autumn after it), so a late-melting snowbed
#'   and a ridge of the same cluster both get the shift on their own green-up;
#' * a level anomaly: a smooth curve over the season-year (e.g. lower greenness in a drought summer).
#'
#' The shifts enter through the slopes of the typical curves and are estimated in a few linearised
#' passes over the data; the observations are weighted by their pixels' residual precision and their
#' departures clipped at 3 residual scales. These curves and shifts are what pixels borrow in data-poor
#' years ([fit_pixels()]).
#'
#' Years in which a cluster has fewer than 3 scenes with at least `min_n` observations get the
#' landscape's values for that year.
#'
#' @param cube A screened and clustered `ruska_cube`.
#' @param vars Variables (must have been fitted in [screen_cube()]; default [default_indices()]).
#' @param k Basis size of the pixels' own season-year curves in [fit_pixels()] (see [year_basis()]).
#' @param k_level Basis size of the clusters' level anomaly curves (default 24, knots about 17 days apart):
#'   level anomalies are broad (a greener or browner summer), and a finer basis let them add wiggles
#'   to every pixel's curves.
#' @param lambda,mu Smoothness and shrinkage of the level anomaly curves (relative to the amount of
#'   data). Larger `lambda` leaves more of the changes on the green-up and senescence limbs to the
#'   timing shifts; smaller `lambda` lets the level curves follow changes that are not shifts (at
#'   Kilpisjarvi lambda 0.3 predicted held-out observations 2 % better than 3 but gave 25 % smaller
#'   shifts). Default 3: smooth level anomalies, timing in the shifts.
#' @param timing Estimate timing shifts (default TRUE).
#' @param timing_sd Prior standard deviation (days) of the shifts (default 20; weak). It also holds for the
#'   change of the shifts from the first to the last year: the line of `prior_trend` and the timing trends of
#'   [fit_trends()] have the prior N(0, `timing_sd` / length of the record) for their slope (4.8 days per decade
#'   for 1984-2026). With many determined years it hardly matters (a trend known to +-1.5 days per decade
#'   keeps 91 % of its size). Where only a few recent years are determined, it keeps their line from being
#'   extended over the whole record: at Svalbard the autumns of the 1980s came out 45 days early.
#' @param timing_vars Variables from which the cluster shifts are estimated (default NDVI); the other
#'   variables use the shifts of the first of them (timing is a property of the vegetation, and noisy
#'   indices such as mARI determine it poorly). In [fit_pixels()], every variable still gets its own
#'   sensitivity and pixel-level shifts.
#' @param rates Experimental (default FALSE): also estimate the speed of green-up and senescence of every
#'   cluster and season-year: a spring (autumn) rate r stretches the pixel's green-up (senescence)
#'   around its half-way day, adding r * (days from the half-way day) to the shift, so the limb lasts
#'   1 / (1 - r) times as long (0.1: about 10 % slower, -0.1: about 10 % faster); the shifts then time
#'   the half-way days. The half-way days come from the pixels' stage-1 NDVI baselines, and the pixels
#'   follow their cluster's rates, scaled by their timing sensitivity `tau` ([fit_pixels()]). On a
#'   synthetic site whose years differ in speed the spring rates were recovered at about half their
#'   size and the metrics improved slightly; on one without such differences spurious rates of +-0.15
#'   appeared; at Kilpisjarvi the rates (up to +-0.45) had not converged after 6 passes and the spring
#'   shifts agreed less with snowmelt (r 0.72 against 0.84). Use with care.
#' @param rate_sd Weak prior standard deviation of the rates (default 0.3).
#' @param max_rate_step Largest change of a rate in one pass (default 0.1).
#' @param timing_scenes Weight of "no shift" as the prior of the landscape's shifts, in scenes' worth of
#'   its average timing information (default 1).
#' @param prior_trend Centre of the landscape's shifts (default NULL: TRUE for records of 15 season-years or
#'   more, e.g. Landsat). TRUE: a straight line over the season-years, refitted in every pass to the
#'   determined landscape shifts (equal weights), instead of no shift; undetermined landscape shifts take
#'   the line's value. Shrinking data-poor years towards no shift flattens long-term timing trends (in a
#'   sampling-replay simulation on Toolik's Landsat calendar, spring and autumn trends came out at 60 % and
#'   40 % of the truth).
#' @param cluster_scenes Weight of the landscape's shift of the season-year as the prior of a cluster's
#'   shift, in scenes' worth of the cluster's average timing information (default 3): data-poor
#'   cluster-years stay near the landscape.
#' @param min_info A season-year's spring (autumn) shift counts as determined when its information (the
#'   summed squared slopes of the typical curves at its observations, scene means) is at least this
#'   share of a well-observed season-year's (upper quartile of the years with information; default 0.2). Undetermined shifts (e.g. the spring of a
#'   season-year whose data start in summer) get the landscape's shift, or none for the landscape, and
#'   are left out when the shifts are centred.
#' @param typ_unimodal Variables whose typical curves must rise to a single peak within the season window
#'   and fall after it (default the greenness indices NDVI, NIRv and CIre): a penalty on wrong-signed
#'   coefficient differences removes wiggles on the summer plateau while keeping the limbs sharp.
#' @param typ_valley Variables whose typical curves fall to a summer minimum, rise to one autumn maximum
#'   (in the later half of the season window) and fall after it (default the autumn colour indices PSRI
#'   and mARI): removes summer bumps while keeping the autumn colour peak sharp.
#' @param typ_lambda Smoothness of the typical curves (default: as in the screening).
#' @param general Clusters fitted in the flexible ("general") mode (any curve shape): `NULL` (none, the
#'   default), `"fit"` (the clusters where the flexible alternative predicted held-out scenes better, from
#'   `tune_smoothing(compare_modes = TRUE)`; recommended), `"diagnosis"` (the clusters that
#'   [diagnose_site()] marked flexible, from diagnosis.rds), `"weak"` (clusters in which most pixels are
#'   weakly seasonal: class 2 of class.tif, relative NDVI amplitude below 0.2) or cluster
#'   numbers. Their pixels get no timing shifts (cluster and own shifts 0), typical curves without a shape
#'   constraint and with smoothness `typ_lambda_general`, and additive level anomalies; the other
#'   clusters (natural mode) are fitted as before, and the landscape's shifts come from them alone.
#' @param typ_lambda_general Smoothness of the typical curves of general-mode pixels (default 1: on
#'   held-out scenes at Ampelonas, Serengeti and Saguaro within 0-3 % of the best value, 0.3, with about 3
#'   turning points per year instead of 5-6; the screening's 0.03 gave 9-11).
#' @param typ_robust Biweight constant for robust weights in the typical curves (NA for none).
#' @param level_amplitude Variables whose level anomaly scales the pixel's seasonal amplitude (the
#'   typical curve above its winter level) instead of adding to it (default the greenness and moisture
#'   indices; with timing only): a greener or browner summer then follows each pixel's own curve,
#'   vanishes outside the season and adds no wiggles. The level curves are then relative changes of the
#'   amplitude (0.1 = 10 % greener).
#' @param robust_level From the second pass on, down-weight observations far from the previous pass's
#'   cluster level (biweight on the pixel's robust residual scale), so that damaged patches (e.g.
#'   defoliated birch, a minority of their cluster) do not pull the level of the whole cluster, while
#'   cluster-wide anomalies such as a drought still move it (default TRUE).
#' @param scene_offsets Experimental (default FALSE): estimate a small common error of every scene and
#'   cluster (a scene-wide artefact of the atmospheric correction, haze or illumination that the
#'   screening lets through) from the transient part of the scenes' mean departures from the fit (a
#'   scene's departure minus that of the cluster's scenes within +-10 days), and subtract it in the pixel
#'   models, so that it neither bends the pixels' own curves nor counts as data about their year; the
#'   curves and metrics contain no offsets. At Kilpisjarvi it changed the prediction error of held-out
#'   scenes by +3 % (NDVI) and -2 % (mARI), on a synthetic site with simulated artefacts by nothing.
#' @param init Timing arrays of earlier priors (`priors$timing`) to start the shifts from instead of the
#'   grid search (used by [tune_smoothing()] for its held-out copy).
#' @param file File name of the priors in the cube folder (default priors.rds, which the later stages read).
#' @param exclude_scenes Scenes (row numbers of the cube's scene table) to leave out, for validation with
#'   whole held-out scenes (see [holdout_scenes()] and [calibrate_pixel_model()]).
#' @param max_shift_se Largest standard error (days, default 7) of a landscape shift that counts as
#'   determined; where the shifts really differ by more than that between season-years, their spread between
#'   years is the limit. When the passes have settled, the objective is evaluated on a sample of 3000 pixels over a
#'   grid of shifts (+-45 days) for every season-year and phase, with the level curve solved at each value and
#'   the scenes as the independent units. Its best value becomes the landscape's shift, and its spread the
#'   standard error (`priors$shift_se`). The passes alone stay near where they began when the objective is
#'   broad or has two minima, which is common in autumn: at Kilpisjarvi (Landsat) two pixel samples gave
#'   autumn shifts that differed by 5 days (RMS; 21 days in 2019), and the profile's differ by 0.4 days.
#'   `Inf` switches this off.
#' @param max_step Largest change (days) of a shift in one pass, so that the linearisation stays valid.
#' @param init_range Before the first pass, the spring and autumn shifts of every cluster and
#'   season-year are searched on a grid of +-`init_range` days (steps of 3 d) against the stage-1
#'   baselines, so that large shifts (rain-driven green-up in savannas varies by more than a month) do
#'   not have to be reached in capped linearised steps. 0 starts from zero shifts.
#' @param passes Largest number of linearised passes for the shifts (default 12). Each pass refits the
#'   pixels' typical curves on observations aligned by the current shifts (curve registration), so that
#'   the typical curve has the shape of one season rather than the blurred mean of shifted seasons. The
#'   passes stop when no determined shift changes by more than `tol` days, followed by two final passes
#'   that also fit the non-timing variables (and keep updating the shifts, without extrapolation).
#' @param tol Convergence tolerance (days) of the shifts (default 1).
#' @param width Width (days) of the transition between spring and autumn around a pixel's peak.
#' @param min_n Smallest (weighted) number of observations of a cluster in a scene for the scene to
#'   be used.
#' @param max_pixels Use evenly spaced blocks of rows covering about this many pixels (default 1e5;
#'   NULL for all): cluster averages need far fewer pixels than the landscape has.
#' @param uncertain_weight Weight of observations kept as uncertain by the screening (default 0.5).
#' @param screen_args List of arguments for [read_screen()] (area-flag thresholds), and
#'   `low_sun_blue`: sun elevation (degrees, default 20; 0 switches it off) below which observations with
#'   blue above red (B02 > B04) are dropped. With a low sun Sen2Cor often leaves blue too high over
#'   snow-free ground; PSRI then falls 2-3 residual scales below normal (Varanger, late autumn) and the
#'   colour curves dive at the end of the season. `dark_nir` (default 0.03) and `dark_vis` (default
#'   0.01): observations darker than this in the near infrared (B08), or for the colour indices in the
#'   bands they divide by (B03, B05, B06), are dropped (deep terrain shadow, where ratio indices are
#'   unstable); 0 switches either off. `shade_ci` (default 0.2) and `shade_weight` (default 0.5): in
#'   multi-sensor cubes with terrain, observations whose sun incidence on the slope (cos i) is below
#'   shade_ci get their weight multiplied by shade_weight (deep shade: noisier, largest sensor
#'   correction); 1 switches it off. `max_sun_deficit` (default 15, degrees; 0 off): in multi-sensor cubes,
#'   observations whose sun was more than this below the reference sensor's typical sun of the day get
#'   weight 0 (late Landsat 7 at low latitudes, beyond the range where the correction's sun terms hold).
#' @param memmax Approximate memory (GB) per worker, which sets the number of rows per block (default 2).
#' @param max_cells Pixels per block, overriding `memmax`.
#' @param workers Number of parallel workers.
#' @return The priors (invisibly), also saved as `priors.rds` in the cube directory: `coef` (level
#'   curves: cluster x season-year x basis coefficients per variable), `timing` (shifts in days: cluster
#'   x season-year x timing parameter per variable; cluster 0 first: spring shift, autumn shift and, with
#'   rates, spring and autumn rate), `determined` (which shifts the data determine), `shift_se` and
#'   `shift_modes` (season-year x phase: standard error of the landscape's shifts in days and number of
#'   separate minima of the objective), `shift_limit` (largest standard error that counts as determined, per
#'   phase), with scene offsets `offset` (cluster x scene, in the units of the
#'   level curves) and `scene_var` (scene error variance per cluster), and the settings.
#' @examples
#' \dontrun{
#' cluster_pixels(cube, n_clusters = 8)
#' # Landsat: sensor_offsets(cube) first (run here if sensors.rds is missing)
#' pr <- cluster_priors(cube, workers = 8, memmax = 3)
#' pr$converged
#' }
#' @export
cluster_priors <- function(cube, vars = default_indices(cube), k = 48, k_level = 24, lambda = 3, mu = 0.01,
                           timing = TRUE,
                           timing_vars = "ndvi", timing_sd = 20, rates = FALSE, rate_sd = 0.3, timing_scenes = 1,
                           cluster_scenes = 3, prior_trend = NULL,
                           min_info = 0.2, max_shift_se = 7, max_step = 10, init_range = 60, max_rate_step = 0.1,
                           passes = 12, tol = 1, width = 10,
                           typ_unimodal = c("ndvi", "nirv", "savi", "evi2", "cire"), typ_valley = c("psri", "mari", "ari"),
                           typ_lambda = NULL, typ_robust = 4, general = NULL, typ_lambda_general = 1,
                           level_amplitude = c("ndvi", "nirv", "savi", "evi2", "ndmi", "cire"), robust_level = TRUE,
                           scene_offsets = FALSE, exclude_scenes = NULL,
                           min_n = 20, max_pixels = 1e5,
                           uncertain_weight = 0.5, screen_args = list(), memmax = 2, max_cells = NULL,
                           workers = 1, init = NULL, file = "priors.rds") {
  cube <- open_cube(cube)
  ss <- read_screening(cube)
  # multi-sensor cubes (Landsat): the sensor offsets are estimated first if missing, and every stage-3/4
  # model then sees harmonised observations (pm_block_data())
  if (length(unique(cube$scenes$sensor)) > 1 && !file.exists(file.path(cube$dir, "sensors.rds"))) {
    message("Estimating sensor offsets (sensor_offsets())")
    so <- sensor_offsets(cube, vars = intersect(vars, ss$fit_vars))
  } else if (length(unique(cube$scenes$sensor)) > 1 &&
             file.mtime(file.path(cube$dir, "sensors.rds")) < file.mtime(file.path(cube$dir, "screen.rds"))) {
    # not rerun automatically: sensor_offsets() may have been run with its own settings (e.g. max_obs)
    warning("sensors.rds is older than the screening (rescreened after geometry_check()?): rerun ",
            "sensor_offsets() so that the offsets come from the current observations", call. = FALSE)
  }
  miss <- setdiff(vars, ss$fit_vars)
  if (length(miss)) stop("Not fitted in the screening: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!file.exists(file.path(cube$dir, "clusters.rds"))) stop("Run cluster_pixels() first", call. = FALSE)
  ncl <- nrow(readRDS(file.path(cube$dir, "clusters.rds"))$centers)
  axis <- season_axis(cube)
  ny <- length(axis$years)
  memmax <- check_memmax(memmax, workers)
  blocks <- pm_blocks(cube, memmax, if (timing) 400 else 130, screen_args = screen_args, max_cells = max_cells)
  npix_all <- cube$meta$nrow * cube$meta$ncol
  if (!is.null(max_pixels) && npix_all > max_pixels) {
    # cluster averages do not need every pixel: evenly spaced blocks of rows covering about max_pixels
    nb <- max(1, round(nrow(blocks) * max_pixels / npix_all))
    blocks <- blocks[unique(round(seq(1, nrow(blocks), length.out = nb))), , drop = FALSE]
  }
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  par <- future::nbrOfWorkers() > 1
  if (!timing) passes <- 1
  passes <- max(passes, if (timing) 3 else 1)
  message("Cluster priors: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows (",
          sum(blocks$nrows) * cube$meta$ncol, " pixels), ",
          if (passes > 1) paste0("up to ", passes, " passes (until the shifts change by < ", tol, " d)") else "1 pass")
  # timing parameters: spring and autumn shifts (days), with rates also spring and autumn rates
  nt <- if (timing && rates) 4 else 2
  D <- lapply(vars, function(v) array(0, c(ncl + 1, ny, nt)))
  names(D) <- vars
  cap <- c(max_step, max_step, max_rate_step, max_rate_step)[seq_len(nt)]
  history <- list()
  prev_coef <- NULL
  prev_off <- NULL
  if (is.null(prior_trend)) prior_trend <- ny >= 15
  # centre of the landscape's shifts: none, or the line through the determined shifts of the last pass
  m_land <- lapply(vars, function(v) matrix(0, ny, nt))
  names(m_land) <- vars
  # weak prior of its slope: a change of timing_sd days over the whole record
  trend_sd <- timing_sd / max(diff(range(axis$years)) / 10, 0.1)
  line_fit <- function(y, ok) timing_line(y, ok, axis$years, trend_sd)
  # scene noise variance per variable and cluster (0 in the first pass of a variable: plain weights)
  svar <- lapply(vars, function(v) rep(0, ncl + 1))
  names(svar) <- vars
  offsets <- NULL
  timing_vars <- intersect(timing_vars, vars)
  if (timing && !length(timing_vars)) timing_vars <- vars[1]
  # the typical curves, refitted on aligned observations: one smooth season (shape-constrained for the
  # greenness indices, robust), not the noise
  amplitude <- if (timing) intersect(level_amplitude, vars) else character(0)
  # final screening codes cached once instead of recomputed in every pass
  sa_def <- utils::modifyList(list(local = TRUE, radius = 300, max_share = 0.5, min_eval = 30, local_blue = 1,
                                   scene_share = 0.8, scene_blue = 2),
                              screen_args[setdiff(names(screen_args), model_rule_names)])
  if (is.null(screen_cache_valid(cube, sa_def))) {
    message("  caching the screening codes")
    cache_screen(cube, screen_args[setdiff(names(screen_args), model_rule_names)])
  }
  gen <- general_clusters(cube, general, ncl)
  if (any(gen)) message("  flexible mode in clusters ", paste(which(gen), collapse = ", "))
  typ <- list(lambda = if (is.null(typ_lambda)) ss$lambda else typ_lambda, lambda_general = typ_lambda_general,
              kappa = ss$kappa,
              shape = list(unimodal = intersect(typ_unimodal, vars), valley = intersect(typ_valley, vars),
                           start_doy = axis$start_doy,
                           window = axis$window),
              robust = typ_robust)
  t_start <- Sys.time()
  if (timing && !is.null(init)) {
    # starting shifts from earlier priors (e.g. the production priors, for held-out copies)
    for (v in vars) {
      a <- init[[v]]
      if (is.null(a)) a <- init[[1]]
      if (identical(dim(a)[1:2], dim(D[[v]])[1:2])) D[[v]][, , seq_len(min(nt, dim(a)[3]))] <- a[, , seq_len(min(nt, dim(a)[3]))]
    }
    message("  starting shifts from the given priors")
  } else if (timing && init_range > 0 && !all(gen)) {
    # starting shifts from a grid search (rough, against the stage-1 baselines, which the passes then
    # replace by the registered typical curves)
    grid <- seq(-init_range, init_range, by = 3)
    v0 <- timing_vars[1]
    gp <- future.apply::future_lapply(seq_len(nrow(blocks)), function(b) {
      if (par) worker_setup()
      prior_block_grid(cube, blocks$row[b], blocks$nrows[b], v0, ss, axis, ncl, grid, width,
                       uncertain_weight, screen_args, exclude_scenes, gen = gen)
    }, future.seed = TRUE)
    G <- Reduce(`+`, lapply(gp, `[[`, "sse"))
    Wg <- Reduce(`+`, lapply(gp, `[[`, "w"))
    D0 <- init_shifts(G, Wg, grid, min_weight = 0.2)
    D0[c(FALSE, gen), , ] <- 0
    for (v in vars) D[[v]][, , 1:2] <- D0
    message("  starting shifts (grid search): landscape spring ", paste(round(D0[1, , 1]), collapse = " "),
            "; autumn ", paste(round(D0[1, , 2]), collapse = " "), " d")
  }
  # passes with the timing variables until the shifts settle (or passes - 2 are used), then two final
  # passes with all variables; without timing one pass
  final_left <- if (timing) NA else 1
  pass <- 0
  converged <- !timing
  # certainty of the landscape's shifts (shift_profile()), once the passes have settled
  prof <- NULL
  unsure <- matrix(FALSE, ny, nt)
  repeat {
    pass <- pass + 1
    final <- !is.na(final_left)
    # the shifts need only the timing variables; the others' level curves only the final passes
    pv <- if (timing && !final) timing_vars else vars
    parts <- future.apply::future_lapply(seq_len(nrow(blocks)), function(b) {
      if (par) worker_setup()
      prior_block_stats(cube, blocks$row[b], blocks$nrows[b], pv, ss, axis, ncl, D, timing, width,
                        uncertain_weight, screen_args, typ, amplitude, exclude_scenes,
                        prev = prev_coef, k_level = k_level, prev_off = prev_off, gen = gen)
    }, future.seed = TRUE)
    st <- lapply(pv, function(v) {
      nm <- names(parts[[1]][[v]])
      out <- lapply(nm, function(q) Reduce(`+`, lapply(parts, function(p) p[[v]][[q]])))
      names(out) <- nm
      out
    })
    names(st) <- pv
    rm(parts)
    est <- lapply(vars, function(v) {
      if (!v %in% pv) return(list())
      # after the profile the landscape's shifts stay at its values
      fixed <- if (is.null(prof)) NULL else ifelse(unsure, NA, matrix(D[[v]][1, , ], ny, nt))
      prior_solve(st[[v]], axis, ncl, k_level, lambda, mu, timing && v %in% timing_vars, timing_sd, min_n,
                  cluster_scenes, timing_scenes, nt = nt, rate_sd = rate_sd, m_land = m_land[[v]], fixed = fixed)
    })
    names(est) <- vars
    if (scene_offsets) {
      # scene noise from this pass's scene departures, used in the next; the offsets of the latest pass
      if (is.null(offsets)) offsets <- list()
      for (v in pv) {
        so <- scene_transient(est[[v]], as.numeric(cube$scenes$date), min_n)
        offsets[[v]] <- so$offset
        svar[[v]] <- so$var
      }
      if (robust_level) prev_off <- offsets
    }
    if (robust_level) {
      if (is.null(prev_coef)) prev_coef <- list()
      for (v in pv) prev_coef[[v]] <- est[[v]]$coef
    }
    if (timing) {
      for (v in timing_vars) {
        Dv <- est[[v]]$D
        # shifts the data cannot determine (e.g. the spring of a season-year whose data start in summer):
        # those of the landscape, or none for the landscape itself
        info <- est[[v]]$info
        bad <- array(FALSE, dim(info))
        # relative to a well-observed year (upper quartile of the years with information), not the median:
        # in sparse records (Landsat 1984-2000 at Svalbard) most years have almost none, the median is
        # near 0, and years with 2-5 % of a recent year's information counted as determined; their shifts
        # then sat on the prior trend line and the trend read the line back as data
        for (i in seq_len(ncl + 1)) for (h in seq_len(nt)) {
          ih <- info[i, , h]
          ref <- if (any(ih > 0)) stats::quantile(ih[ih > 0], 0.75, names = FALSE) else Inf
          bad[i, , h] <- !(ih >= min_info * ref & ih > 0)
        }
        # shifts that the profile of the objective does not fix (max_shift_se)
        for (h in seq_len(nt)) bad[, unsure[, h], h] <- TRUE
        # a rate needs its phase's shift
        if (nt >= 4) {
          bad[, , 3] <- bad[, , 3] | bad[, , 1]
          bad[, , 4] <- bad[, , 4] | bad[, , 2]
        }
        for (h in seq_len(nt)) {
          Dv[1, bad[1, , h], h] <- m_land[[v]][bad[1, , h], h]
          for (i in seq_len(ncl) + 1) Dv[i, bad[i, , h], h] <- Dv[1, bad[i, , h], h]
        }
        # relative to the pixels' typical timing: centred over the determined season-years
        for (i in seq_len(ncl + 1)) for (h in seq_len(nt)) {
          ok <- !bad[i, , h]
          if (any(ok)) {
            mc <- mean(Dv[i, ok, h])
            if (prior_trend) Dv[i, , h] <- Dv[i, , h] - mc else Dv[i, ok, h] <- Dv[i, ok, h] - mc
            if (i == 1 && prior_trend) m_land[[v]][, h] <- m_land[[v]][, h] - mc
          }
        }
        for (h in seq_len(nt)) for (i in seq_len(ncl) + 1) Dv[i, bad[i, , h], h] <- Dv[1, bad[i, , h], h]
        est[[v]]$D <- Dv
        est[[v]]$determined <- !bad
      }
      for (v in setdiff(vars, timing_vars)) {
        est[[v]]$D <- est[[timing_vars[1]]]$D
        est[[v]]$determined <- est[[timing_vars[1]]]$determined
      }
      for (v in timing_vars) {
        step <- est[[v]]$D - D[[v]]
        capa <- array(rep(cap, each = (ncl + 1) * ny), dim(step))
        step <- pmax(pmin(step, capa), -capa)
        if (pass >= 3) {
          prev <- history[[pass - 1]][[v]] - (if (pass > 1 && !is.null(history[[pass - 2]])) history[[pass - 2]][[v]] else 0)
          # elements whose steps flip sign: damped
          osc <- step * prev < 0
          step[osc] <- step[osc] / 2
          # the registration converges linearly (each step a roughly constant fraction of the previous
          # one): every third pass, jump to the extrapolated limit, with one ratio for the landscape
          if (pass %% 3 == 0 && !final && is.null(prof)) {
            info <- est[[v]]$info
            rel <- sweep(info, c(1, 3), apply(info, c(1, 3), stats::median), "/")
            ok <- !osc & prev != 0 & is.finite(rel) & rel >= 0.5
            r <- if (any(ok)) sum(step[ok] * prev[ok]) / sum(prev[ok]^2) else 0
            r <- min(max(r, 0), 0.75)
            if (r > 0.3) step[ok] <- step[ok] + pmax(pmin(step[ok] * r / (1 - r), capa[ok] / 2), -capa[ok] / 2)
          }
        }
        est[[v]]$D <- D[[v]] + step
        # general-mode clusters have no timing
        if (any(gen)) {
          est[[v]]$D[c(FALSE, gen), , ] <- 0
          est[[v]]$determined[c(FALSE, gen), , ] <- FALSE
        }
      }
      for (v in setdiff(vars, timing_vars)) est[[v]]$D <- est[[timing_vars[1]]]$D
      if (!is.null(prof)) {
        # share of the data in the profile's shifts (their prior: the line, sd timing_sd)
        for (v in timing_vars) for (h in 1:2) {
          ok <- !unsure[, h]
          est[[v]]$lam[1, ok, h] <- 1 - pmin(prof$se[ok, h] / timing_sd, 1)^2
        }
      }
      chg <- max(sapply(timing_vars, function(v) {
        dd <- abs((est[[v]]$D - D[[v]])[, , 1:2, drop = FALSE])
        dd[!est[[v]]$determined[, , 1:2, drop = FALSE]] <- 0
        max(dd)
      }))
      chg_r <- if (nt >= 4) max(sapply(timing_vars, function(v) max(abs((est[[v]]$D - D[[v]])[, , 3:4])))) else NA
      history[[pass]] <- lapply(est, `[[`, "D")
      for (v in vars) D[[v]] <- est[[v]]$D
      if (prior_trend) {
        # the line through the landscape shifts with their shrinkage towards the previous line undone
        # (each season-year's estimate = lam x data + (1 - lam) x line), so that the line is not flattened
        # by the shrunk data-poor years and converges in one pass instead of slowly
        for (v in timing_vars) for (h in 1:2) {
          lam_h <- est[[v]]$lam[1, , h]
          ok <- est[[v]]$determined[1, , h] & lam_h >= 0.25
          raw <- m_land[[v]][, h] + (D[[v]][1, , h] - m_land[[v]][, h]) / pmax(lam_h, 0.25)
          m_land[[v]][, h] <- line_fit(raw, ok)
        }
        for (v in setdiff(vars, timing_vars)) m_land[[v]] <- m_land[[timing_vars[1]]]
      }
      message("  pass ", pass, if (final) " (final)", ": largest change of a cluster shift ", round(chg, 1), " days",
              if (nt >= 4) paste0(", of a rate ", round(chg_r, 3)), " (",
              format_minutes(as.numeric(Sys.time() - t_start, units = "mins")), ")")
      if (!final && chg < tol) converged <- TRUE
      if (!final && !is.null(prof)) {
        final_left <- 3
      } else if (!final && (converged || pass >= passes - 2)) {
        if (nt == 2 && is.finite(max_shift_se) && !all(gen)) {
          # the landscape's shifts from the objective itself, twice (the first round re-aligns the typical
          # curves of the second), then one more timing pass for the clusters; shifts that the objective does
          # not fix are left undetermined
          v0 <- timing_vars[1]
          det0 <- matrix(est[[v0]]$determined[1, , ], ny, nt)
          for (it in 1:2) {
            prof <- shift_profile(cube, v0, ss, axis, D[[v0]], typ, v0 %in% amplitude, k_level, lambda, mu, gen,
                                  uncertain_weight, screen_args, exclude_scenes, width, centre = m_land[[v0]],
                                  prior_sd = timing_sd)
            lim <- shift_limit(prof$best, prof$se, max_shift_se, if (prior_trend) line_fit)
            unsure <- !(is.finite(prof$se) & prof$se <= rep(lim, each = ny))
            up <- apply_profile(D[[v0]], prof$best, det0 & !unsure, if (prior_trend) line_fit)
            if (any(gen)) up$D[c(FALSE, gen), , ] <- 0
            for (v in vars) {
              D[[v]] <- up$D
              m_land[[v]] <- up$line
            }
          }
          history[[pass]] <- D
          message("  landscape shifts from the profile of the objective: ", sum(det0[, 1] & !unsure[, 1]), " of ",
                  sum(det0[, 1]), " springs known to within ", round(lim[1], 1), " days, ", sum(det0[, 2] & !unsure[, 2]),
                  " of ", sum(det0[, 2]), " autumns to within ", round(lim[2], 1), " days (",
                  format_minutes(as.numeric(Sys.time() - t_start, units = "mins")), ")")
        } else {
          final_left <- 3
        }
      }
    }
    if (!is.na(final_left)) {
      final_left <- final_left - 1
      if (final_left == 0) break
    }
  }
  if (timing && !converged) {
    message("  the shifts had not settled to < ", tol, " d in ", passes - 2, " passes; see site_report()")
  }
  priors <- list(axis = axis, k = k, k_level = k_level, vars = vars, n_clusters = ncl, amplitude = amplitude,
                 coef = lapply(est, `[[`, "coef"), timing = if (timing) D else NULL,
                 offset = offsets, scene_var = if (scene_offsets) svar else NULL,
                 determined = if (timing) lapply(est, `[[`, "determined") else NULL,
                 info = if (timing) lapply(est, `[[`, "info") else NULL,
                 lam = if (timing) lapply(est, `[[`, "lam") else NULL,
                 shift_se = prof$se, shift_limit = if (!is.null(prof)) stats::setNames(lim, c("spring", "autumn")),
                 shift_modes = prof$modes, scene_sd = prof$scene_sd, history = history,
                 converged = converged, passes = pass, general = gen,
                 N = lapply(st, `[[`, "N"),
                 settings = list(lambda = lambda, mu = mu, timing = timing, timing_sd = timing_sd, timing_vars = timing_vars,
                                 rates = timing && rates, rate_sd = rate_sd, max_rate_step = max_rate_step,
                                 typ = typ, exclude_scenes = exclude_scenes, scene_offsets = scene_offsets,
                                 timing_scenes = timing_scenes, prior_trend = prior_trend, trend_sd = trend_sd,
                                 cluster_scenes = cluster_scenes, min_info = min_info, max_shift_se = max_shift_se,
                                 max_step = max_step, init_range = init_range,
                                 passes = passes, tol = tol,
                                 width = width, min_n = min_n, uncertain_weight = uncertain_weight,
                                 screen_args = screen_args), created = Sys.time())
  saveRDS(priors, file.path(cube$dir, file))
  message("Cluster priors written (", file, "): ", ncl, " clusters, ", ny, " season-years")
  invisible(priors)
}

# Internal: cluster x scene sums of one block for the priors, under the current shifts D: N (weights),
# W (precision weights), R (precision-weighted working residuals) and, with timing, the products with the
# two timing columns (spring, autumn)
prior_block_stats <- function(cube, row, nrows, vars, ss, axis, ncl, D, timing, width, uncertain_weight,
                              screen_args, typ, amplitude = character(0), exclude = NULL, clip = 6,
                              prev = NULL, k_level = NULL, robust_c = 4, prev_off = NULL, gen = NULL) {
  ns <- nrow(cube$scenes)
  d <- pm_block_data(cube, row, nrows, vars, ss, uncertain_weight, screen_args)
  if (length(exclude) && length(d$cols)) d$w[, d$cols %in% exclude] <- 0
  # timing parameters: spring and autumn shifts, with rates also the spring and autumn stretch
  nt <- if (timing) dim(D[[vars[1]]])[3] else 0
  q_names <- c("N", "P", "W", "R", if (timing) timing_stat_names(nt))
  out <- lapply(vars, function(v) {
    o <- lapply(q_names, function(q) matrix(0, ncl + 1, ns))
    names(o) <- q_names
    o
  })
  names(out) <- vars
  if (length(d$cols) == 0) return(out)
  cols <- d$cols
  M <- matrix(0, d$npix, ncl + 1)
  M[, 1] <- 1
  inc <- d$cl > 0
  M[cbind(which(inc), d$cl[inc] + 1)] <- 1
  doy <- cube$scenes$doy[cols]
  yi <- match(axis$season_year[cols], axis$years)
  gpx <- if (is.null(gen) || !any(gen)) rep(FALSE, d$npix) else c(FALSE, gen)[d$cl + 1]
  if (timing) {
    hs <- spring_weight(pixel_peak(season_coef(d$bv, ss), axis), axis$s[cols], width)
    Xb <- cyclic_basis(doy, ss$k)
    s0 <- if (nt >= 4) pixel_limbs(season_coef(d$bv, ss), axis) else NULL
    rt <- if (nt >= 4) rate_terms(s0, axis$s[cols]) else NULL
  }
  for (v in vars) {
    sc <- d$scale[, v]
    pw <- d$w / sc^2
    pw[!is.finite(pw)] <- 0
    e0 <- d$z[[v]]                                  # standardised departure from the shifted curve
    if (timing) {
      cf <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
      cl1 <- rep(d$cl + 1, length(cols))
      y1 <- rep(yi, each = d$npix)
      D0 <- cluster_shift(D[[v]], cl1, y1, hs, axis$s[cols], s0)
      Ad <- matrix(doy, d$npix, length(cols), byrow = TRUE) - D0     # aligned days
      base0 <- cf %*% t(Xb)
      # typical curve refitted on the aligned observations (curve registration), one smooth season
      yv <- d$z[[v]] * sc + base0
      yv[d$w == 0] <- NA
      cf <- refit_typical(stats::setNames(list(yv), v), d$w, stats::setNames(list(Ad), v), ss$k,
                          typical_lambda(typ, gpx), typ$kappa, shape = typ$shape, robust = typ$robust,
                          free = gpx)[[v]]
      rm(yv)
      ev <- cyclic_eval(cf, Ad)
      e0 <- e0 + (base0 - ev$val) / sc
      rm(Ad, base0)
    }
    # the level anomaly's regressor: 1 (additive), or the typical curve above its winter level
    # (amplitude: a greener or browner summer scales the pixel's own seasonal amplitude)
    u <- if (timing && v %in% amplitude) level_factor(TRUE, ev$val, cf, gpx) else 1
    e0[!is.finite(e0)] <- 0
    rw <- pmax(pmin(e0, clip), -clip) * sc          # clipped, back in index units
    if (timing) {
      rw <- rw - D0 * ev$der
      # regressors of the timing parameters: minus the slope times the shift each parameter adds
      tc <- list(-hs * ev$der, -(1 - hs) * ev$der)
      if (nt >= 4) tc <- c(tc, list(-ev$der * rt[[1]], -ev$der * rt[[2]]))
      # general-mode pixels inform no timing (neither their cluster's nor the landscape's)
      if (any(gpx)) tc <- lapply(tc, function(m) { m[gpx, ] <- 0; m })
      rm(ev, D0)
    }
    if (!is.null(prev) && !is.null(prev[[v]])) {
      # robust level: observations far from the previous pass's cluster level (relative to their
      # pixel's robust scale) are down-weighted, so that a patch of damaged pixels (a minority of the
      # cluster) does not pull the level of the whole cluster, while a cluster-wide anomaly (drought)
      # moves it
      Xl <- year_basis(axis$s[cols], k_level)
      lev <- matrix(0, d$npix, length(cols))
      for (y in unique(yi[!is.na(yi)])) {
        jj <- which(yi == y)
        lev[, jj] <- (matrix(prev[[v]][, y, ], ncl + 1) %*% t(Xl[jj, , drop = FALSE]))[d$cl + 1, , drop = FALSE]
      }
      if (!is.null(prev_off[[v]])) lev <- lev + prev_off[[v]][d$cl + 1, cols, drop = FALSE]
      rr <- e0 - lev * u / sc
      rr[!is.finite(rr)] <- 0
      rs <- robust_row_scale(rr, d$w > 0)
      pw <- pw * biweight(rr / rs, robust_c)
      rm(lev, rr)
    }
    o <- out[[v]]
    o$N[, cols] <- crossprod(M, d$w)
    o$P[, cols] <- crossprod(M, pw)
    o$W[, cols] <- crossprod(M, pw * u * u)
    o$R[, cols] <- crossprod(M, pw * u * rw)
    if (timing) {
      for (a in seq_len(nt)) {
        o[[paste0("T", a)]][, cols] <- crossprod(M, pw * u * tc[[a]])
        o[[paste0("T", a, "R")]][, cols] <- crossprod(M, pw * tc[[a]] * rw)
        for (b in a:nt) o[[paste0("T", a, b)]][, cols] <- crossprod(M, pw * tc[[a]] * tc[[b]])
      }
      rm(tc)
    }
    out[[v]] <- o
  }
  out
}

# Internal: for a grid of shifts, the clipped weighted squared departures of a block's observations from
# their pixel's stage-1 baseline shifted by each value, summed per cluster (row 1 = landscape),
# season-year and phase (spring, autumn; observations weighted by the pixel's spring weight)
prior_block_grid <- function(cube, row, nrows, v, ss, axis, ncl, grid, width, uncertain_weight,
                             screen_args, exclude = NULL, clip = 3, gen = NULL) {
  ny <- length(axis$years)
  ng <- length(grid)
  sse <- array(0, c(ncl + 1, ny, 2, ng))
  wt <- array(0, c(ncl + 1, ny, 2))
  d <- pm_block_data(cube, row, nrows, v, ss, uncertain_weight, screen_args)
  if (length(exclude) && length(d$cols)) d$w[, d$cols %in% exclude] <- 0
  if (length(d$cols) == 0) return(list(sse = sse, w = wt))
  cols <- d$cols
  M <- matrix(0, d$npix, ncl + 1)
  M[, 1] <- 1
  inc <- d$cl > 0
  M[cbind(which(inc), d$cl[inc] + 1)] <- 1
  doy <- matrix(cube$scenes$doy[cols], d$npix, length(cols), byrow = TRUE)
  yi <- match(axis$season_year[cols], axis$years)
  in_win <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
  hs <- spring_weight(pixel_peak(season_coef(d$bv, ss), axis), axis$s[cols], width)
  cf <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
  sc <- d$scale[, v]
  tab <- curve_table(cf)
  base0 <- table_eval(tab, doy)
  yv <- d$z[[v]] * sc + base0
  w <- d$w
  w[, !in_win] <- 0
  w[!is.finite(yv)] <- 0
  if (!is.null(gen) && any(gen)) w[c(FALSE, gen)[d$cl + 1], ] <- 0
  ph <- list(w * hs, w * (1 - hs))
  for (y in seq_len(ny)) {
    jj <- which(yi == y)
    if (!length(jj)) next
    for (p in 1:2) wt[, y, p] <- colSums(M * rowSums(ph[[p]][, jj, drop = FALSE]))
  }
  for (g in seq_len(ng)) {
    e <- (yv - table_eval(tab, doy - grid[g])) / sc
    e2 <- pmin(e^2, clip^2)
    e2[!is.finite(e2)] <- 0
    for (y in seq_len(ny)) {
      jj <- which(yi == y)
      if (!length(jj)) next
      for (p in 1:2) sse[, y, p, g] <- colSums(M * rowSums(ph[[p]][, jj, drop = FALSE] * e2[, jj, drop = FALSE]))
    }
  }
  list(sse = sse, w = wt)
}

# Internal: starting shifts from the grid sums: the minimum per cluster, season-year and phase (refined
# by a parabola through its neighbours), the landscape's value where a cluster-year phase has less than
# min_weight of the median weight, centred over the well-observed season-years
init_shifts <- function(G, Wg, grid, min_weight = 0.2) {
  dm <- dim(G)
  D <- array(0, dm[1:3])
  ok <- array(FALSE, dm[1:3])
  for (p in 1:2) {
    medw <- stats::median(Wg[1, , p][Wg[1, , p] > 0])
    if (!is.finite(medw)) next
    for (i in seq_len(dm[1])) for (y in seq_len(dm[2])) {
      if (!(Wg[i, y, p] > min_weight * medw)) next
      f <- G[i, y, p, ]
      k <- which.min(f)
      x <- grid[k]
      if (k > 1 && k < length(grid)) {
        den <- f[k - 1] - 2 * f[k] + f[k + 1]
        if (den > 0) x <- x + (grid[2] - grid[1]) * (f[k - 1] - f[k + 1]) / (2 * den)
      }
      D[i, y, p] <- x
      ok[i, y, p] <- TRUE
    }
    for (i in seq_len(dm[1])) {
      okw <- ok[i, , p] & ok[1, , p]
      if (any(okw)) D[i, okw, p] <- D[i, okw, p] - mean(D[i, okw, p])
      if (i > 1) D[i, !ok[i, , p], p] <- D[1, !ok[i, , p], p]
    }
  }
  D
}

# Internal: names of the cluster x scene sums of the nt timing parameters: Ta (with the level regressor),
# Tab (a <= b, cross-products) and TaR (with the working residual)
timing_stat_names <- function(nt) {
  ab <- unlist(lapply(seq_len(nt), function(a) paste0("T", a, a:nt)))
  c(paste0("T", seq_len(nt)), ab, paste0("T", seq_len(nt), "R"))
}

# Internal: level curves and shifts of every cluster and season-year from the summed statistics
prior_solve <- function(st, axis, ncl, k, lambda, mu, timing, timing_sd, min_n, cluster_scenes = 3,
                        timing_scenes = 1, nt = 2, rate_sd = 0.3, m_land = NULL, fixed = NULL) {
  ny <- length(axis$years)
  ns <- ncol(st$N)
  if (!timing) nt <- 2
  cf <- array(0, c(ncl + 1, ny, k))
  D <- array(0, c(ncl + 1, ny, nt))
  info <- array(0, c(ncl + 1, ny, nt))
  lam <- array(0, c(ncl + 1, ny, nt))
  res <- matrix(NA_real_, ncl + 1, ns)
  pen <- year_penalty(k, lambda, mu)
  # weak absolute priors: shifts (days) and rates (fraction of the limb's duration)
  sd0 <- c(timing_sd, timing_sd, rate_sd, rate_sd)[seq_len(nt)]
  Tsum <- function(i, j, a) sum(st[[a]][i, j])
  Tn <- function(a, b) paste0("T", min(a, b), max(a, b))
  for (c0 in c(0, seq_len(ncl))) {
    i <- c0 + 1
    for (yi in seq_len(ny)) {
      j <- which(axis$season_year == axis$years[yi] & st$N[i, ] >= min_n & st$W[i, ] > 1e-12)
      if (length(j) < 3) {
        if (c0 > 0) {
          cf[i, yi, ] <- cf[1, yi, ]
          D[i, yi, ] <- D[1, yi, ]
        }
        next
      }
      X <- year_basis(axis$s[j], k)
      sw <- st$W[i, j]
      # penalty relative to the mean weight of a scene, as for a curve through scene means
      A <- crossprod(X * sw, X) + sum(sw) / k * pen
      rhs <- crossprod(X, st$R[i, j])
      if (timing) {
        Tm <- vapply(seq_len(nt), function(a) st[[paste0("T", a)]][i, j], numeric(length(j)))
        Tm <- matrix(Tm, length(j))
        Att <- matrix(0, nt, nt)
        for (a in seq_len(nt)) for (b in seq_len(nt)) Att[a, b] <- Tsum(i, j, Tn(a, b))
        # priors in scenes' worth of the cluster's average timing information (precision-weighted sums
        # over thousands of correlated pixels overstate the information, so a prior in days would vanish):
        # the landscape around no shift (`timing_scenes`), a cluster around the landscape's shift of the
        # season-year (`cluster_scenes`), so that data-poor years stay near no shift or the landscape
        use <- which(st$N[i, ] >= min_n & st$W[i, ] > 0)
        per_scene <- vapply(seq_len(nt), function(a) Tsum(i, use, Tn(a, a)), numeric(1)) / max(1, length(use))
        if (c0 == 0) {
          pD <- timing_scenes * per_scene + 1 / sd0^2
          m0 <- if (is.null(m_land)) rep(0, nt) else m_land[yi, seq_len(nt)]
        } else {
          pD <- cluster_scenes * per_scene + 1 / sd0^2
          m0 <- D[1, yi, ]
        }
        lam[i, yi, ] <- diag(Att) / (diag(Att) + pD)
        if (c0 == 0 && !is.null(fixed)) {
          # shifts of the landscape held at given values (season-year x parameter, NA = estimated)
          fx <- is.finite(fixed[yi, ])
          pD[fx] <- 1e6 * (diag(Att)[fx] + pD[fx])
          m0[fx] <- fixed[yi, fx]
        }
        Att <- Att + diag(pD, nt)
        A <- rbind(cbind(A, crossprod(X, Tm)), cbind(crossprod(Tm, X), Att))
        rhs <- c(rhs, vapply(seq_len(nt), function(a) Tsum(i, j, paste0("T", a, "R")), numeric(1)) + pD * m0)
      }
      sol <- solve(A, rhs)
      cf[i, yi, ] <- sol[seq_len(k)]
      # mean departure of every scene from the fit, in level units (for the scene noise and offsets)
      fitted <- st$W[i, j] * drop(X %*% sol[seq_len(k)])
      if (timing) fitted <- fitted + drop(Tm %*% sol[k + seq_len(nt)])
      res[i, j] <- (st$R[i, j] - fitted) / st$W[i, j]
      if (timing) {
        D[i, yi, ] <- sol[k + seq_len(nt)]
        # information on the timing parameters: summed scene means of the squared regressors
        # (independent of how many pixels a scene has, which would make thousands of correlated pixels
        # look independent)
        pj <- if (is.null(st$P)) sw else st$P[i, j]
        info[i, yi, ] <- vapply(seq_len(nt), function(a) sum(st[[Tn(a, a)]][i, j] / pj), numeric(1))
      }
    }
  }
  list(coef = cf, D = D, info = info, lam = lam, res = res, W = st$W, N = st$N)
}

# Internal: scene offsets from the transient part of the scenes' mean departures from the fit: a
# scene's departure minus the mean departure of the cluster's other scenes within +-`window` days. A
# scene-wide artefact is independent from scene to scene, whereas a misfit of the smooth level curve or
# the shifts persists over neighbouring scenes and is left out. Per cluster the artefact variance s2
# comes from the transients by the method of moments (their median square / 0.455 minus their sampling
# variance, divided by 1 + 1/m for the m neighbours); the offset is the best prediction of the scene's
# artefact, transient * s2 / Var(transient). Scenes without a transient get the landscape's offset (or
# none). Returns `offset` (cluster x scene, level units) and `var` (s2 per cluster).
scene_transient <- function(est, t, min_n, window = 10) {
  nr <- nrow(est$res)
  ns <- ncol(est$res)
  off <- matrix(NA_real_, nr, ns)
  s2 <- numeric(nr)
  for (i in seq_len(nr)) {
    ok <- which(is.finite(est$res[i, ]) & est$N[i, ] >= min_n & est$W[i, ] > 0)
    if (length(ok) < 10) next
    r <- est$res[i, ok]
    sv <- 1 / est$W[i, ok]
    tt <- t[ok]
    tr <- vt <- m <- rep(NA_real_, length(ok))
    for (a in seq_along(ok)) {
      nb <- which(abs(tt - tt[a]) <= window)
      nb <- nb[nb != a]
      if (length(nb) < 2) next
      tr[a] <- r[a] - mean(r[nb])
      vt[a] <- sv[a] + sum(sv[nb]) / length(nb)^2
      m[a] <- length(nb)
    }
    g <- is.finite(tr)
    if (sum(g) < 10) next
    s2[i] <- max(0, (stats::median(tr[g]^2) / 0.455 - stats::median(vt[g])) / (1 + 1 / stats::median(m[g])))
    off[i, ok[g]] <- tr[g] * s2[i] / (s2[i] * (1 + 1 / m[g]) + vt[g])
  }
  off[1, is.na(off[1, ])] <- 0
  for (i in seq_len(nr)[-1]) off[i, is.na(off[i, ])] <- off[1, is.na(off[i, ])]
  list(offset = off, var = s2)
}

# Internal: the winter level of typical curves (coefficients, pixel x k): their minimum over the year
curve_floor <- function(cf) {
  g <- seq(1, 365, by = 3)
  apply(cf %*% t(cyclic_basis(g, ncol(cf))), 1, min)
}

# Internal: prior anomalies of every cluster (rows, cluster 0 first) at the observations of the cube's
# scenes `cols`: the smooth level curves plus the scene offsets (scene-wide artefacts), if any. The
# metrics use the smooth curves only (prior_at()).
prior_obs <- function(priors, v, cols) {
  ax <- priors$axis
  A <- prior_at(priors, v, ax$season_year[cols], ax$s[cols])
  if (!is.null(priors$offset[[v]])) A <- A + priors$offset[[v]][, cols, drop = FALSE]
  A
}

# Internal: prior anomalies of every cluster (rows, cluster 0 first) at given scenes or days
prior_at <- function(priors, v, season_year, s, fade = priors$fade) {
  yi <- match(season_year, priors$axis$years)
  kl <- if (is.null(priors$k_level)) priors$k else priors$k_level
  ev <- function(yi, s) {
    X <- year_basis(s, kl)
    out <- matrix(0, priors$n_clusters + 1, length(s))
    for (y in unique(yi[!is.na(yi)])) {
      j <- which(yi == y)
      out[, j] <- matrix(priors$coef[[v]][, y, ], priors$n_clusters + 1) %*% t(X[j, , drop = FALSE])
    }
    out
  }
  out <- ev(yi, s)
  if (!is.null(fade) && fade > 0) {
    # continuous curves (no winter gap): within `fade` days of a season-year boundary the level curves of
    # the two season-years are blended (half and half at the boundary), so that they join
    ax <- priors$axis
    ny <- length(ax$years)
    len <- vapply(ax$years, function(y) season_dates(ax, y + 1, 1) - season_dates(ax, y, 1), 0)
    L <- len[yi]
    w_next <- ifelse(!is.na(yi) & yi < ny, pmax(0, 0.5 * (1 - (L - s + 0.5) / fade)), 0)
    w_prev <- ifelse(!is.na(yi) & yi > 1, pmax(0, 0.5 * (1 - (s - 0.5) / fade)), 0)
    jn <- which(w_next > 0)
    jp <- which(w_prev > 0)
    if (length(jn)) {
      an <- ev(yi[jn] + 1, s[jn] - L[jn])
      out[, jn] <- sweep(out[, jn, drop = FALSE], 2, 1 - w_next[jn], "*") + sweep(an, 2, w_next[jn], "*")
    }
    if (length(jp)) {
      ap <- ev(yi[jp] - 1, s[jp] + len[yi[jp] - 1])
      out[, jp] <- sweep(out[, jp, drop = FALSE], 2, 1 - w_prev[jp], "*") + sweep(ap, 2, w_prev[jp], "*")
    }
  }
  out
}

# Internal: the core fit of a block, one variable at a time and one season-year at a time, so that only
# a few pixel x scene matrices are in memory at once. z: list (variable) of pixel x scene matrices of
# standardised residuals (NA as 0); Pfun(v): the standardised prior anomalies of variable v (pixel x
# scene, NA as 0); W: weights; Xy, jy: basis and scene columns of every season-year. Returns b (pixel x
# variable), g (list variable -> list year -> pixel x k), the final weights and, with keep_pred, the
# predictions b * P + own anomaly (list variable -> pixel x scene).
pm_fit_core <- function(z, Pfun, W, Xy, jy, pen, rho, niter = 3, robust = TRUE, keep_pred = FALSE) {
  vars <- names(z)
  npix <- nrow(W)
  ny <- length(Xy)
  W0 <- W
  passes <- if (robust) 2 else 1
  pg <- pen_groups(pen, vars)
  for (pass in seq_len(passes)) {
    last <- pass == passes
    Lg <- lapply(pg$upen, function(pn) lapply(seq_len(ny), function(y) {
      if (!length(jy[[y]])) return(NULL)
      chol_band_many(band_system(W[, jy[[y]], drop = FALSE], Xy[[y]], pn))
    }))
    b <- matrix(1, npix, length(vars), dimnames = list(NULL, vars))
    g <- lapply(vars, function(v) vector("list", ny))
    names(g) <- vars
    pred <- NULL
    if (last && keep_pred) {
      pred <- lapply(vars, function(v) matrix(0, npix, ncol(W)))
      names(pred) <- vars
    }
    e2 <- if (!last) matrix(0, npix, ncol(W)) else NULL
    for (v in vars) {
      L <- Lg[[pg$group[[v]]]]
      P <- Pfun(v)
      for (it in seq_len(niter)) {
        num <- den <- 0
        for (y in seq_len(ny)) {
          j <- jy[[y]]
          if (!length(j)) next
          Wj <- W[, j, drop = FALSE]
          Pj <- P[, j, drop = FALSE]
          zj <- z[[v]][, j, drop = FALSE]
          g[[v]][[y]] <- chol_band_solve(L[[y]], (Wj * (zj - b[, v] * Pj)) %*% Xy[[y]])
          WP <- Wj * Pj
          num <- num + rowSums(WP * (zj - g[[v]][[y]] %*% t(Xy[[y]])))
          den <- den + rowSums(WP * Pj)
        }
        b[, v] <- (num + rho) / (den + rho)
      }
      if (!last || keep_pred) {
        for (y in seq_len(ny)) {
          j <- jy[[y]]
          if (!length(j)) next
          pj <- b[, v] * P[, j, drop = FALSE] + g[[v]][[y]] %*% t(Xy[[y]])
          if (!last) e2[, j] <- e2[, j] + (z[[v]][, j, drop = FALSE] - pj)^2
          if (!is.null(pred)) pred[[v]][, j] <- pj
        }
      }
      rm(P)
    }
    if (!last) {
      W <- W0 * biweight(sqrt(e2 / length(vars)), 4)
      rm(e2)
    }
  }
  list(b = b, g = g, w = W, pred = pred)
}

# Internal: metrics of curves (pixel x day matrix on the days sg of the season-year): mean, peak,
# timing of the peak (middle of the days within 10 % of the amplitude from it), and the days when the curve first rises above and last falls below half-way
# between its value at the window edge and the peak
curve_metrics <- function(cv, sg, start_doy) {
  n <- nrow(cv)
  ng <- ncol(cv)
  ok <- stats::complete.cases(cv)
  out <- matrix(NA_real_, n, 5, dimnames = list(NULL, c("mean", "peak", "peak_doy", "up_doy", "down_doy")))
  if (!any(ok)) return(out)
  x <- cv[ok, , drop = FALSE]
  m <- nrow(x)
  pk <- max.col(x, ties.method = "first")
  peak <- x[cbind(seq_len(m), pk)]
  # timing of the peak: the middle of the days within 10 % of the amplitude from the peak (stable on
  # flat-topped curves, where the single highest day is arbitrary)
  amp <- peak - pmin(x[, 1], x[, ng])
  near <- x >= peak - 0.1 * amp
  pk_mid <- round(rowSums(near * matrix(seq_len(ng), m, ng, byrow = TRUE)) / pmax(rowSums(near), 1))
  thr_up <- x[, 1] + 0.5 * (peak - x[, 1])
  thr_dn <- x[, ng] + 0.5 * (peak - x[, ng])
  idx <- matrix(seq_len(ng), m, ng, byrow = TRUE)
  above_up <- x >= thr_up & idx <= pk
  above_dn <- x >= thr_dn & idx >= pk
  up <- max.col(above_up, ties.method = "first")
  dn <- ng + 1 - max.col(above_dn[, ng:1, drop = FALSE], ties.method = "first")
  out[ok, "mean"] <- rowMeans(x)
  out[ok, "peak"] <- peak
  out[ok, "peak_doy"] <- season_doy(sg[pk_mid], start_doy)
  out[ok, "up_doy"] <- season_doy(sg[up], start_doy)
  out[ok, "down_doy"] <- season_doy(sg[dn], start_doy)
  out
}

#' Fit the pixel models
#'
#' Stage 4 of the workflow. With timing shifts (the default when the priors have them), every pixel
#' and variable is modelled as
#' `y = typ(doy - shift) + b * A_c(s) + g_y(s) + e`, where
#' `shift = tau * D_c + own spring shift * h + own autumn shift * (1 - h)`:
#'
#' * `typ` is the pixel's typical curve, refitted on observations aligned by their shifts (curve
#'   registration), so it has the shape of one season;
#' * `D_c` is the timing of the pixel's cluster in the season-year ([cluster_priors()]): its spring and
#'   autumn shifts and, with rates, the stretching of the pixel's green-up and senescence around their
#'   half-way days (slower or faster limbs); `tau` is the pixel's sensitivity to it (shrunk to 1), and
#'   the own shifts (days; shrunk to 0 with prior standard deviation `own_sd`) apply before (`h` = 1)
#'   and after (`h` = 0) the pixel's peak;
#' * `A_c` is the cluster's level anomaly, `b` the pixel's sensitivity to it (shrunk to 1), and `g_y`
#'   the pixel's own remaining anomaly, a smooth curve shrunk towards zero.
#'
#' The shifts act through the slope of the pixel's own typical curve, so a cluster-wide early spring
#' moves every pixel's green-up at that pixel's own time. The model is linearised around the current
#' shifts (two Gauss-Newton steps) and fitted with the screening's weights (uncertain observations
#' down-weighted) and one robust reweighting, after which the typical curves are refitted. Without
#' timing (`timing = FALSE`, with priors from `cluster_priors(timing = FALSE)`), the model is the
#' additive `y = base(doy) + b * A_c(t) + g_y(s) + e` on the stage-1 baselines.
#'
#' From the fitted curves, metrics of every season-year are computed over the landscape's season
#' window (see [season_axis()]): the season mean, the peak and its day, and the days on which the curve
#' rises above and falls below half-way between its value at the window edge and the peak; with timing
#' also the spring and autumn shifts (days, positive = later than typical). The same metrics of the
#' typical curve, and the number of kept observations of every pixel-year in the window (data support),
#' are written too. Anomalies are year metrics minus typical metrics.
#'
#' For the autumn colour indices (PSRI, mARI) the metrics describe the colour season relative to the
#' pixel's own mid-summer (the day of its NDVI peak in that season-year): `summer` (the index then),
#' `peak` and `peak_doy` (its maximum after the NDVI peak), `amp` (peak - summer: colour intensity),
#' `amp_rel` (amp / summer: relative to the pixel's own summer level, comparable across canopy densities
#' for mARI, whose NIR factor follows them; see also the index "ari"), `up_doy` and `down_doy` (first and last day above half the intensity; `down_doy` NA when
#' the colour has not faded by the end of the season window) and `days` (their difference).
#'
#' Writes into the results folder ([ruska_dirs()]), for every variable: `metrics_<var>.tif` (layers `typical_mean`,
#' `typical_peak`, `typical_peak_doy`, `typical_up_doy`, `typical_down_doy`, then the same for every
#' season-year, e.g. `2021_peak`, and with timing `2021_spring_shift`, `2021_autumn_shift`) and
#' `fit_<var>.tif` (in the cube folder: model state for [pixel_fit()]; `b`, with timing `tau` and the
#' typical-curve coefficients `t01`..., and per season-year the own shifts `dsp`, `dau` and the
#' coefficients of `g_y`); and `support.tif` (kept
#' observations per pixel-year in the window, e.g. `2021_n`); with drop detection `drops.tif` (per
#' season-year the day of year a drop starts, its mean departure from the fit in index units and its
#' number of low observations, e.g. `2021_drop_doy`, `2021_drop_size`, `2021_drop_n`; NA / 0 without a
#' drop); and with timing and `n_draws > 0` `uncertainty_<var>.tif`, per season-year the standard error
#' of every metric (e.g. `2021_peak_se`, `2021_up_doy_se`, `2021_spring_shift_se`) and the data shares
#' `2021_spring_share`, `2021_autumn_share` and `2021_level_share`.
#'
#' Uncertainty: the pixel's own shifts and own level curve of a season-year are drawn `n_draws` times
#' from their posterior (as in penalised regression generally: the residual variance of the pixel's fit
#' times the inverse of the penalised system, so that the posterior mean is the fitted estimate), the
#' year curve is rebuilt from every draw and its metrics recomputed; the standard deviation over the
#' draws is the metric's standard error. It is conditional on the typical curve, the
#' sensitivities and the cluster priors, so it describes how well the pixel's own data pin down that
#' season-year relative to its typical year and its cluster; the standard error of an anomaly (year
#' minus typical) is about that of the year metric, as the typical curve rests on all years. A data share
#' is 1 - posterior variance / prior variance of the own spring shift, own autumn shift or the season
#' mean of the own level curve: near 0 the season-year of the pixel rests on its cluster's prior, near 1
#' on its own observations. In a season-year without data a shift's standard error is `own_sd` times the
#' pixel's residual scale (relative to its stage-1 scale, typically 0.5-0.8).
#'
#' @param cube A screened, clustered `ruska_cube` with cluster priors.
#' @param vars Variables (default: those of the priors).
#' @param lambda,mu Smoothness and shrinkage (towards the prior) of the pixels' own season-year curves
#'   `g_y`, in units of observation precision (see [calibrate_pixel_model()]): single values, or named
#'   vectors by variable whose unnamed element is the default of the others, e.g.
#'   `c(100, psri = 3)`. `lambda = NULL` (default) takes the values chosen by [tune_smoothing()] for the
#'   site, if it was run, and otherwise `c(100, psri = 3, mari = 10, ari = 10)`. These defaults let the colour indices follow their sharp autumn peaks and
#'   spring declines: with 100 for every index (the earlier default) the PSRI curves of Varanger stayed
#'   below well-observed autumn peaks (held-out scenes: PSRI RMSE 0.0399 at 100, 0.0387 at 3; mARI 0.601
#'   at 100, 0.603 at 10). NDVI predicted held-out scenes about equally well at 30 (0.0418 vs 0.0419), but
#'   its round-1 fit then absorbed part of abrupt drops (synthetic defoliation detected in 117 instead of
#'   159 of 166 pixels), so greenness indices keep 100. The default `mu` 0.1
#'   keeps local anomalies: with 1 (the earlier default) a synthetic early-season damage of 40 % of a
#'   heath cluster (true peak anomaly -0.17) came out at -0.05, with 0.3 at -0.10 and with 0.1 at -0.14,
#'   while undamaged pixels barely changed (peak anomaly error 0.0028, 0.0031, 0.0034); held-out
#'   Kilpisjarvi scenes were predicted about equally well (NDVI best at 0.1, mARI at 1).
#' @param rho Shrinkage of the sensitivity `b` towards 1.
#' @param timing Model timing shifts (default: if the priors have them).
#' @param rho_tau Shrinkage of the timing sensitivity `tau` towards 1.
#' @param own_sd Prior standard deviation (days) of the pixels' own shifts around `tau * D_c`.
#' @param colour_canopy,colour_canopy_vars For the colour indices in `colour_canopy_vars` (default PSRI),
#'   the autumn peak is searched only on days when the NDVI year curve is still at least `colour_canopy`
#'   (0.25) of the way from its post-peak minimum to its peak: after leaf fall, litter and ground keep
#'   PSRI high, and a later "peak" would be litter rather than yellow leaves. (Not for mARI: tundra heath
#'   keeps its red leaves, and reddening itself lowers NDVI.)
#' @param colour_rel_vars Colour indices with `amp_rel` (amp / summer level; default mARI and ARI, whose
#'   NIR factor follows canopy density); NA for the others (PSRI's small summer level makes it unstable).
#'   All colour indices get `amp_norm`, amp per unit of the pixel's typical seasonal NDVI amplitude, and
#'   per season-year `peak_gap` (days from the modelled colour peak to the nearest kept observation; a
#'   large gap means the peak was not observed and the intensity is likely underestimated) and `aut_n`
#'   (kept observations after the NDVI peak).
#' @param min_rel_amp Where the relative seasonal amplitude of the pixel's stage-1 NDVI baseline in the
#'   season window, (max - min) / max, is below this (default 0.2; 0 disables), the peak day and the end
#'   of the season (peak_doy, down_doy, also per growing season, and their SEs) of the greenness and
#'   moisture indices are NA: evergreen canopies and other weakly seasonal pixels, whose summer plateau
#'   puts the peak anywhere (Oulanka conifers: an illumination-driven October plateau +0.016 NDVI).
#'   The ratio is written as `typical_ndvi_rel_amp`. Share of pixels below 0.2 (stage-1 baselines):
#'   Oulanka 35 %, Ambanizana 50 %, Kilpisjarvi and Utsjoki 1 %, Varangerbotn, GreenMountain, Serengeti 0.
#' @param max_timing_sd Timing must repeat from year to year (default 30 days): where the robust spread
#'   between season-years (1.4826 x MAD over at least 5 years, in days of the season) of a pixel's
#'   green-up day, senescence day or peak day exceeds this, that metric (with its shift, for green-up and
#'   senescence) is left out in every season-year and in the typical year. Such pixels have no single
#'   season whose timing varies: the half-way and peak days jump between parts of a flat or noisy year
#'   (Kilimanjaro moorland, seasonal amplitude 0.12 NDVI against a residual SD of 0.05: median spread
#'   31 days, 90th percentile 132). At Arctic and alpine sites the spread is far below it (Kilpisjarvi
#'   Landsat and Sentinel-2, South Alps: 90th percentiles 13-15 days; no pixel affected). Greenness and
#'   moisture indices; 0 turns it off.
#' @param min_snr,max_se,min_obs Plausibility rules for the timing metrics (days of year, shifts; seasonal
#'   model): NA where the typical seasonal amplitude is below `min_snr` times the pixel's robust residual
#'   scale (default 3: no season to time); per season-year where the metric's standard error exceeds
#'   `max_se` days (default 10, with `n_draws` > 0); optionally where the half of the season it
#'   describes has fewer than `min_obs` kept observations (green-up and spring shift before the
#'   season-year's NDVI peak, end of season and autumn shift after it, colour timing after it; default
#'   0, off: at 3 it removed 16-29 % of the Kilpisjarvi and 61 % of the South Alps green-up dates, values
#'   with standard errors of about 2 days that rest on the cluster priors rather than outliers; the data
#'   share layers describe that dependence). At sites with a dormant winter, the timing of sparse pixels
#'   (typical NDVI peak < 0.3) whose typical NDVI peak falls in the last third of the season window is
#'   left out too (an autumn artefact at the edge of bare ground, not a season). Level metrics (mean,
#'   peak, amplitudes) are kept, and the curves themselves are unchanged. Static pixels (class 1 of
#'   [cluster_pixels()], bare ground) get only each season-year's mean and peak (typical curve plus the
#'   year's median departure, with standard errors from the departures' spread).
#' @param colour_min Colour timing metrics (peak day, onset, end, duration) of the autumn colour indices are
#'   reported only where the colour intensity exceeds this many residual scales of the index (default
#'   0.5); the intensity (`amp`) is reported everywhere.
#' @param n_draws Posterior draws per pixel-year for the standard errors of the metrics (default 20; 0
#'   for none; timing model only).
#' @param drop_exclude Leave the observations of a detected drop out of the season-year curves, so that
#'   the curves and metrics describe the undamaged phenology (default FALSE: the curves follow the
#'   realised dynamics, damage included, and the drop is only recorded in `drops.tif`; its observations
#'   are also exempt from the robust down-weighting, which would otherwise treat them as outliers).
#' @param drop_boost In a pixel-year with a drop (and `drop_exclude = FALSE`), the data get this many
#'   times their weight against the smoothness and shrinkage of the pixel's own curve, so that the curve
#'   follows the abrupt drop instead of smearing it over weeks (default 10). Synthetic defoliation just
#'   after the NDVI peak (true season mean 0.442, peak 0.711): boost 1 gave 0.452 / 0.608, boost 10
#'   0.442 / 0.683.
#' @param events Find abrupt surface changes (fire scars, harvests, clear-cuts, heavy grazing) as steps
#'   down in each pixel's NDMI departures from its stage-1 baseline that NIR shares and that persist in
#'   the next two observations, and write them per season-year to `events.tif` (`step_doy`,
#'   `step_size` in NDMI units, `step_n`, `step_type`: 1 darkening = red falls or stays, as on a fresh
#'   fire scar; 2 brightening = red rises by more than 10 %, as after harvest, mowing, heavy grazing or a
#'   clear-cut). Only flagged: the curves follow the observations either way.
#'   GoldenGate (grassland with fires every 1-4 years): burn years with steps in 37-76 % of the pixels,
#'   other years 0-2 %; Ampelonas (cropland): 40-75 % every year.
#' @param continuous Fit each pixel's own curve as one continuous curve over the whole series instead of one
#'   per season-year, so that the curves join at the season-year boundaries (timing model). Default: where
#'   the year has no winter gap in the observations (`season_axis()` rule "greenness"); with a winter gap the
#'   season-years stay separate (plant activity is shut down; nothing to join).
#' @param general_weight Weight of the data of general-mode pixels (see `cluster_priors(general = )`)
#'   against the smoothness of their season-year curves (dividing their lambda; their shrinkage mu towards
#'   the typical curve and the priors keeps its strength, so that curves return to them in data gaps): a
#'   number or a named vector by variable; from [tune_smoothing()] when it has been run, else 10.
#' @param drop_recover A run of low observations after which the index recovers within this many days
#'   (two kept observations back near the level before the run) is not a drop but contamination that
#'   slipped through the screening (default 20; 0 to switch off).
#' @param drop_var,drop_k,drop_min,drop_pre Abrupt drops (with timing and `robust`): after the first
#'   fitting round, a run of at least `drop_min` kept observations of `drop_var` (default NDVI) more than
#'   `drop_k` robust residual scales of the pixel's fit below it, after at least `drop_pre` normal observations in the same
#'   season-year, is flagged (e.g. defoliation or frost damage) and written to `drops.tif`; the curves
#'   follow it unless `drop_exclude`. NULL `drop_var` for none. In the general (additive) model
#'   (`timing = FALSE`), drops are searched in every variable of `drop_var` (e.g. `c("ndvi", "ndmi")`
#'   for fire scars and harvests) without the condition on normal greenness before the drop, and are
#'   only flagged.
#' @param uncertain_weight Weight of observations kept as uncertain (default: as in the priors).
#' @param robust One robust reweighting (default TRUE).
#' @param step Spacing (days) of the daily grid for the metrics.
#' @param screen_args List of arguments for [read_screen()] (default: as in the priors).
#' @param memmax Approximate memory (GB) per worker, which sets the number of rows per block (default 2).
#'   The main R session needs a few GB more for the results of a batch of blocks, so with `w`
#'   workers plan for about `w * memmax + 4` GB in total.
#' @param max_cells Pixels per block, overriding `memmax`.
#' @param workers Number of parallel workers.
#' @section Speed:
#'   The progress lines report per block the time in the worker, the share of it that the worker spent
#'   on the CPU, the time spent reading and the time spent writing (also saved as `block_times` in
#'   pixelfit.rds). A CPU share near 100 % means the work itself sets the pace (fewer `n_draws` helps,
#'   about 1.5x the fit without draws at 20). A low share means the workers waited: on a shared
#'   interactive node other jobs take the cores (fewer workers do not help; a partition with dedicated
#'   cores does), or a slow disk (a long reading time; a cube on node-local disk helps).
#' @return The cube, invisibly.
#' @examples
#' \dontrun{
#' cluster_priors(cube, workers = 8)
#' fit_pixels(cube, workers = 8, memmax = 3, n_draws = 10)
#' m <- terra::rast(ruska_file(cube, "metrics_ndvi.tif"))
#' }
#' @export
fit_pixels <- function(cube, vars = NULL, lambda = NULL, mu = 0.1, rho = 10, timing = NULL, rho_tau = 10,
                       own_sd = 5, drop_var = "ndvi", drop_k = 3.5, drop_min = 3, drop_pre = 2, drop_recover = 20,
                       drop_exclude = FALSE, drop_boost = 10, events = TRUE, general_weight = NULL, continuous = NULL,
                       colour_min = 0.5, colour_canopy = 0.25, colour_canopy_vars = "psri",
                       colour_rel_vars = c("mari", "ari"), min_rel_amp = 0.2, min_snr = 3, max_se = 10, min_obs = 0, max_timing_sd = 30,
                       n_draws = 20, uncertain_weight = NULL, robust = TRUE, step = 2, screen_args = NULL,
                       memmax = 2, max_cells = NULL, workers = 1) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, "priors.rds")
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  priors <- readRDS(pf)
  ss <- read_screening(cube)
  if (is.null(vars)) vars <- priors$vars
  miss <- setdiff(vars, priors$vars)
  if (length(miss)) stop("No priors for: ", paste(miss, collapse = ", "), call. = FALSE)
  if (is.null(uncertain_weight)) uncertain_weight <- priors$settings$uncertain_weight
  if (is.null(screen_args)) screen_args <- priors$settings$screen_args
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  if (is.null(lambda)) {
    sf <- file.path(cube$dir, "smoothing.rds")
    if (file.exists(sf)) {
      tuned <- readRDS(sf)$lambda
      lambda <- c(100, psri = 3, mari = 10, ari = 10)
      lambda[names(tuned)] <- tuned
      message("Smoothness from tune_smoothing(): ", paste(names(tuned), tuned, sep = " ", collapse = ", "))
    } else {
      lambda <- c(100, psri = 3, mari = 10, ari = 10)
    }
  }
  pen <- year_penalties(k, lambda, mu, vars)
  if (is.null(general_weight)) {
    sf <- file.path(cube$dir, "smoothing.rds")
    gw <- if (file.exists(sf)) readRDS(sf)$general_weight else NULL
    general_weight <- if (is.null(gw)) 10 else gw
  }
  if (any(priors$general)) message("Flexible clusters ", paste(which(priors$general), collapse = ", "),
                                   ": data weight ", paste(names(general_weight), round(general_weight, 1),
                                                           collapse = " "))
  sg <- seq(axis$window[1], axis$window[2], by = step)
  if (is.null(timing)) timing <- !is.null(priors$timing)
  continuous <- timing && (if (is.null(continuous)) identical(priors$axis$rule, "greenness") else isTRUE(continuous))
  if (continuous) priors$fade <- 20
  if (timing && is.null(priors$timing)) stop("The priors have no timing shifts: run cluster_priors(timing = TRUE)",
                                            call. = FALSE)
  if (!timing && !is.null(priors$timing)) {
    warning("The priors were estimated with timing shifts, which the additive model does not use; for the ",
            "additive model run cluster_priors(timing = FALSE) first", call. = FALSE)
  }

  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  # striped, not tiled: blocks of rows then complete whole strips instead of keeping partly written
  # tiles of hundreds of layers in memory
  wopt <- setdiff(cube_gdal_options(), "TILED=YES")
  metric_names <- function(v) metric_layer_names(v, years, timing)
  fnames <- if (timing) {
    c("b", "tau", sprintf("t%02d", seq_len(ss$k)),
      as.vector(t(outer(years, c("dsp", "dau", sprintf("g%02d", seq_len(k))), paste, sep = "_"))))
  } else {
    c("b", as.vector(t(outer(years, sprintf("g%02d", seq_len(k)), paste, sep = "_"))))
  }
  # products to results/, the pixel models (fit_<v>.tif: model state for pixel_fit()) to the cube folder
  open_out <- function(name, lyr, where = "results") {
    r <- terra::rast(tmpl, nlyrs = length(lyr))
    names(r) <- lyr
    f <- if (where == "cube") file.path(cube$dir, name) else out_path(cube, name, where)
    terra::writeStart(r, f, overwrite = TRUE, datatype = "FLT4S", gdal = wopt)
    r
  }
  out_m <- lapply(vars, function(v) open_out(paste0("metrics_", v, ".tif"), metric_names(v)))
  out_f <- lapply(vars, function(v) open_out(paste0("fit_", v, ".tif"), fnames, "cube"))
  names(out_m) <- names(out_f) <- vars
  out_s <- open_out("support.tif", paste0(years, "_n"))
  if (!timing) n_draws <- 0
  out_u <- if (n_draws > 0) {
    o <- lapply(vars, function(v) {
      open_out(paste0("uncertainty_", v, ".tif"), as.vector(t(outer(years, uncertainty_names(v), paste, sep = "_"))))
    })
    stats::setNames(o, vars)
  }
  # abrupt drops (defoliation, frost; in the general mode also fire scars and harvests): with timing in
  # the first drop variable, in the general (additive) model in each of them (union)
  drop_var <- intersect(drop_var, vars)
  if (timing) drop_var <- drop_var[1]
  detect <- robust && length(drop_var) > 0 && !anyNA(drop_var)
  out_d <- if (detect) {
    open_out("drops.tif", as.vector(t(outer(years, c("drop_doy", "drop_size", "drop_n"), paste, sep = "_"))))
  }
  events <- isTRUE(events) && "ndmi" %in% ss$fit_vars
  out_e <- if (events) {
    open_out("events.tif", as.vector(t(outer(years, c("step_doy", "step_size", "step_n", "step_type"), paste, sep = "_"))))
  }

  settings <- list(vars = vars, lambda = lambda, mu = mu, rho = rho, timing = timing, rho_tau = rho_tau,
                   own_sd = own_sd, width = if (is.null(priors$settings$width)) 10 else priors$settings$width,
                   drop_var = if (detect) drop_var else NULL, drop_k = drop_k, drop_min = drop_min,
                   drop_pre = drop_pre, drop_recover = drop_recover, drop_exclude = drop_exclude, drop_boost = drop_boost,
                   colour_min = colour_min, colour_canopy = colour_canopy, colour_canopy_vars = colour_canopy_vars,
                   colour_rel_vars = colour_rel_vars, min_rel_amp = min_rel_amp, min_snr = min_snr, max_se = max_se,
                   min_obs = min_obs, max_timing_sd = max_timing_sd, n_draws = n_draws, general_weight = general_weight,
                   continuous = continuous,
                   uncertain_weight = uncertain_weight, robust = robust, step = step, screen_args = screen_args)
  memmax <- check_memmax(memmax, workers)
  blocks <- pm_blocks(cube, memmax, if (timing) 420 else 170, 5000, ny, screen_args, max_cells)
  if (is.null(max_cells)) {
    # the main session receives the results of a whole batch of blocks (one per worker) before
    # writing them: their size does not depend on the number of scenes, so sites with few scenes get
    # big blocks and big batches (Alps, 611 scenes: 14-row blocks; the session ran out of memory)
    n_out <- sum(vapply(vars, function(v) {
      length(metric_names(v)) + length(fnames) +
        if (n_draws > 0) ny * length(uncertainty_names(v)) else 0
    }, numeric(1))) + ny * 8
    nw0 <- max(1, min(workers, max(length(job_cpus()), tryCatch(as.integer(parallelly::availableCores()), error = function(e) 1L))))
    cap <- floor(memmax * 1e9 / (nw0 * n_out * 8 * 2.5))
    if (max(blocks$nrows) * cube$meta$ncol > cap) blocks <- cube_blocks(cube, max(cube$meta$ncol, cap))
  }
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  nw <- max(1, future::nbrOfWorkers())
  par <- nw > 1
  message("Pixel models: ", nrow(blocks), " blocks of up to ", max(blocks$nrows), " rows, ", nw,
          " at a time")
  batches <- split(seq_len(nrow(blocks)), ceiling(seq_len(nrow(blocks)) / nw))
  t_start <- Sys.time()
  timing_log <- NULL
  for (bi in seq_along(batches)) {
    bt <- batches[[bi]]
    res <- future.apply::future_lapply(bt, function(b) {
      if (par) worker_setup()
      t0 <- proc.time()
      r <- if (timing) {
        fit_block_timing(cube, blocks$row[b], blocks$nrows[b], vars, ss, priors, settings, pen, sg)
      } else {
        fit_block(cube, blocks$row[b], blocks$nrows[b], vars, ss, priors, settings, pen, sg)
      }
      if (events) r$events <- block_steps(cube, blocks$row[b], blocks$nrows[b], ss, axis, settings)
      tm <- proc.time() - t0
      # time use of the block: elapsed, CPU of this process, reading the cube and screening codes
      r$time <- c(elapsed = tm[["elapsed"]], cpu = tm[["user.self"]] + tm[["sys.self"]],
                  read = if (is.null(r$read_s)) NA_real_ else r$read_s)
      r
    }, future.seed = TRUE)
    tw <- proc.time()[["elapsed"]]
    bt_time <- do.call(rbind, lapply(res, function(x) x$time))
    for (i in seq_along(bt)) {
      b <- bt[i]
      # water pixels and shore mixels (water_mask()) get no metrics
      wm <- read_water_mask(cube, blocks$row[b], blocks$nrows[b])
      if (!is.null(wm) && any(wm)) {
        for (v in vars) {
          res[[i]]$metrics[[v]][wm, ] <- NA
          res[[i]]$coef[[v]][wm, ] <- NA
          if (n_draws > 0) res[[i]]$uncertainty[[v]][wm, ] <- NA
        }
        if (detect) res[[i]]$drops[wm, ] <- NA
      }
      for (v in vars) {
        terra::writeValues(out_m[[v]], res[[i]]$metrics[[v]], blocks$row[b], blocks$nrows[b])
        terra::writeValues(out_f[[v]], res[[i]]$coef[[v]], blocks$row[b], blocks$nrows[b])
        if (n_draws > 0) terra::writeValues(out_u[[v]], res[[i]]$uncertainty[[v]], blocks$row[b], blocks$nrows[b])
      }
      terra::writeValues(out_s, res[[i]]$support, blocks$row[b], blocks$nrows[b])
      if (detect) terra::writeValues(out_d, res[[i]]$drops, blocks$row[b], blocks$nrows[b])
      if (events) {
        ev <- res[[i]]$events
        if (!is.null(wm) && any(wm)) ev[wm, ] <- NA
        terra::writeValues(out_e, ev, blocks$row[b], blocks$nrows[b])
      }
    }
    rm(res)
    tw <- proc.time()[["elapsed"]] - tw
    timing_log <- rbind(timing_log, cbind(bt_time, write = tw / length(bt)))
    progress_message("  ", max(bt), " of ", nrow(blocks), " blocks", t_start = t_start, frac = max(bt) / nrow(blocks))
    if (bi == 1 || bi == length(batches)) message(block_time_note(timing_log))
  }
  for (v in vars) {
    terra::writeStop(out_m[[v]])
    terra::writeStop(out_f[[v]])
    if (n_draws > 0) terra::writeStop(out_u[[v]])
  }
  terra::writeStop(out_s)
  if (detect) terra::writeStop(out_d)
  if (events) terra::writeStop(out_e)
  update_class_flexible(cube, priors)
  saveRDS(c(settings, list(created = Sys.time(), block_times = timing_log)), file.path(cube$dir, "pixelfit.rds"))
  message("Pixel models written: ", length(vars), " variables, ", ny, " season-years")
  invisible(cube)
}

# Internal: pixel models of one block
fit_block <- function(cube, row, nrows, vars, ss, priors, settings, pen, sg) {
  axis <- priors$axis
  k <- priors$k
  years <- axis$years
  ny <- length(years)
  d <- pm_block_data(cube, row, nrows, vars, ss, settings$uncertain_weight, settings$screen_args)
  npix <- d$npix
  doy_g <- season_doy(sg, axis$start_doy)
  Xg <- year_basis(sg, k)
  Xbg <- cyclic_basis(doy_g, ss$k)
  metrics <- coef <- list()
  support <- matrix(0, npix, ny)
  fit <- NULL
  if (length(d$cols)) {
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    detect <- !is.null(settings$drop_var) && length(settings$drop_var) > 0
    fit <- pm_fit_core(d$z, pm_prior_fun(d, priors, cols), d$w, Xy, jy, pen, settings$rho,
                       robust = settings$robust, keep_pred = detect)
    if (detect) {
      # abrupt drops in the general model: no condition on normal greenness before the drop (harvests
      # come at the peak, fires in the dry season), only the recovery rule against hazy runs
      Xbo <- cyclic_basis(cube$scenes$doy[cols], ss$k)
      dl <- list()
      for (v in settings$drop_var) {
        cfv <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
        e <- d$z[[v]] - fit$pred[[v]]
        val <- d$z[[v]] * d$scale[, v] + cfv %*% t(Xbo)
        e[d$w == 0] <- 0
        dl[[v]] <- detect_drops(e, d$w > 0, d$scale[, v], axis, cols, jy, k = settings$drop_k,
                                min_n = settings$drop_min, pre = settings$drop_pre, high = NULL, val = val,
                                recover = settings$drop_recover)
      }
      drops <- merge_drops(dl)
      rm(Xbo, dl)
    }
    fit$pred <- NULL
    d$z <- NULL
    inwin <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
    for (y in seq_len(ny)) support[, y] <- rowSums(d$w[, jy[[y]][inwin[jy[[y]]]], drop = FALSE] > 0)
  }
  rel <- ndvi_rel_amp(d$bv, ss, axis, sg)
  for (v in vars) {
    cf <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
    base_g <- cf %*% t(Xbg)
    sc <- d$bv[, paste0(v, "_scale")]
    spl <- season_split(base_g)
    met <- function(cv) cbind(curve_metrics(cv, sg, axis$start_doy), peak_metrics(cv, sg, axis$start_doy, spl))
    mv <- cbind(met(base_g), ndvi_rel_amp = rel)
    gv <- matrix(NA_real_, npix, ny * k)
    bv <- rep(NA_real_, npix)
    for (y in seq_len(ny)) {
      cv <- base_g
      if (!is.null(fit) && !is.null(fit$g[[v]][[y]])) {
        Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
        cv <- base_g + fit$b[, v] * Ag + sc * (fit$g[[v]][[y]] %*% t(Xg))
        gv[, (y - 1) * k + seq_len(k)] <- fit$g[[v]][[y]]
      } else if (!is.null(fit)) {
        Ag <- prior_at(priors, v, rep(years[y], length(sg)), sg)[d$cl + 1, , drop = FALSE]
        cv <- base_g + fit$b[, v] * Ag
      }
      mv <- cbind(mv, met(cv))
    }
    if (!is.null(fit)) bv <- fit$b[, v]
    metrics[[v]] <- mask_low_season(mv, rel, settings$min_rel_amp)
    coef[[v]] <- cbind(bv, gv)
  }
  if (any(d$static)) {
    stm <- static_metrics(d, ss, axis, sg, vars, years, if (length(d$cols)) jy else NULL, timing = FALSE)
    for (v in vars) {
      metrics[[v]][d$static, ] <- stm$metrics[[v]]
      coef[[v]][d$static, ] <- NA
    }
    support[d$static, ] <- stm$support
  }
  out <- list(metrics = metrics, coef = coef, support = support)
  if (!is.null(settings$drop_var) && length(settings$drop_var)) {
    if (!exists("drops", inherits = FALSE)) drops <- list(doy = matrix(NA_real_, npix, ny),
                                                          size = matrix(NA_real_, npix, ny), n = matrix(0, npix, ny))
    out$drops <- drops_matrix(drops, ny)
  }
  out
}

# Internal: drops found in several variables merged per pixel-year: the earliest start; the size and
# number of low observations of the first variable (in the order given) that has a drop
merge_drops <- function(dl) {
  out <- dl[[1]]
  if (length(dl) > 1) for (x in dl[-1]) {
    add <- is.na(out$doy) & !is.na(x$doy)
    out$doy[add] <- x$doy[add]
    out$size[add] <- x$size[add]
    out$n[add] <- x$n[add]
    both <- !is.na(out$doy) & !is.na(x$doy) & x$doy < out$doy
    out$doy[both] <- x$doy[both]
  }
  out
}

# Internal: per season-year drop_doy, drop_size, drop_n as one pixel x (3 * years) matrix, as written
# to drops.tif
drops_matrix <- function(dd, ny) {
  m <- matrix(NA_real_, nrow(dd$doy), 3 * ny)
  for (y in seq_len(ny)) m[, (y - 1) * 3 + 1:3] <- cbind(dd$doy[, y], dd$size[, y], dd$n[, y])
  m
}

# Internal: relative seasonal amplitude of each pixel's stage-1 NDVI baseline in the season window,
# (max - min) / max: low for evergreen canopies and other weakly seasonal pixels (see fit_pixels(min_rel_amp))
ndvi_rel_amp <- function(bv, ss, axis, sg) {
  cn <- paste0("ndvi", sprintf("_c%02d", seq_len(ss$k)))
  if (!all(cn %in% colnames(bv))) return(rep(NA_real_, nrow(bv)))
  cv <- bv[, cn, drop = FALSE] %*% t(cyclic_basis(season_doy(sg, axis$start_doy), ss$k))
  mx <- apply(cv, 1, max)
  (mx - apply(cv, 1, min)) / mx
}

# Internal: class.tif with the pixels of flexible clusters (priors$general) marked 4 (seasonal and weak
# ones that are flexible; static and water stay); back to 3 / 2 where a cluster is no longer flexible
update_class_flexible <- function(cube, priors) {
  cf <- ruska_file(cube, "class.tif")
  if (!file.exists(cf) || !file.exists(ruska_file(cube, "cluster.tif"))) return(invisible(NULL))
  r <- terra::rast(cf)
  if (terra::nlyr(r) < 2) return(invisible(NULL))
  base <- terra::values(r[[2]])[, 1]
  cl <- terra::values(terra::rast(ruska_file(cube, "cluster.tif")))[, 1]
  flex <- general_pixels(priors, ifelse(is.na(cl), 0L, cl))
  cls <- base
  cls[flex & !is.na(base) & base %in% 2:3] <- 4L
  out <- c(terra::setValues(r[[1]], cls), r[[2]] * 1)
  names(out) <- c("class", "class_stage1")
  tmp <- tempfile(fileext = ".tif")
  terra::writeRaster(out, tmp, datatype = "INT1U", NAflag = 255, overwrite = TRUE)
  file.copy(tmp, out_path(cube, "class.tif"), overwrite = TRUE)
  invisible(NULL)
}

# Internal: names of the layers of metrics_<v>.tif (typical metrics, then per season-year)
metric_layer_names <- function(v, years, timing = TRUE) {
  col <- timing && is_colour_index(v)
  mets <- if (col) {
    colour_metric_names()
  } else {
    c("mean", "peak", "peak_doy", "up_doy", "down_doy", colnames(peak_metrics(matrix(0, 0, 1), 1, 1)))
  }
  ymets <- c(mets, if (timing) c("spring_shift", "autumn_shift"), if (col) c("peak_gap", "aut_n"))
  c(paste0("typical_", mets), if (!col) "typical_ndvi_rel_amp",
    as.vector(t(outer(years, ymets, paste, sep = "_"))))
}

# Internal: peak day and end of season (and their SEs) set NA where the relative amplitude is low
mask_low_season <- function(m, rel, min_rel_amp, names = colnames(m)) {
  if (is.null(min_rel_amp) || !(min_rel_amp > 0) || is.null(m)) return(m)
  low <- !is.na(rel) & rel < min_rel_amp
  cols <- grepl("(^|_)(peak_doy|down_doy)(_se)?$", names)
  if (any(low) && any(cols)) m[low, cols] <- NA
  m
}

# Internal: the prominent peaks of one curve x (grid values), highest first: local maxima over +-half
# grid points whose prominence, the drop to the lowest point between them and a higher peak or the
# window edge, is at least min_prom of the curve's amplitude (the highest point always counts).
curve_peaks <- function(x, min_prom = 0.25, half = 7) {
  ng <- length(x)
  amp <- max(x) - min(x)
  if (anyNA(x) || !(amp > 0)) return(integer(0))
  pad <- c(rep(-Inf, half), x, rep(-Inf, half))
  mx <- x
  for (o in seq_len(half)) mx <- pmax(mx, pad[half + seq_len(ng) - o], pad[half + seq_len(ng) + o])
  cand <- which(x >= mx)
  cand <- cand[!duplicated(x[cand])]
  prom <- vapply(cand, function(j) {
    hi <- which(x > x[j])
    lft <- hi[hi < j]
    rgt <- hi[hi > j]
    lmin <- min(x[(if (length(lft)) max(lft) else 1):j])
    rmin <- min(x[j:(if (length(rgt)) min(rgt) else ng)])
    x[j] - max(lmin, rmin)
  }, 0)
  pk <- cand[prom >= min_prom * amp | x[cand] == max(x)]
  pk[order(-x[pk])]
}

# Internal: where to split each pixel's season-year into two growing seasons: the grid index of the
# lowest point between the two highest peaks of its typical curve, with peaks at a lower prominence
# (min_prom 0.1) than for single years, because the typical curve averages years in which the seasons
# come at different times (Serengeti: the dip between the short and long rains is 10-15 % of the
# amplitude in the typical curves, while single years show it clearly or merge the seasons). NA: one
# season.
season_split <- function(tv, min_prom = 0.1) {
  vapply(seq_len(nrow(tv)), function(i) {
    pk <- curve_peaks(tv[i, ], min_prom)
    if (length(pk) < 2) return(NA_real_)
    r <- sort(pk[1:2])
    r[1] - 1 + which.min(tv[i, r[1]:r[2]])
  }, 0)
}

# Internal: peaks and growing seasons of curves on the season grid, for curves of any shape: the number
# of prominent peaks (curve_peaks()); per growing season s1 and s2 (in time order) its mean, peak, peak
# day and half-way days (up: first day after the season's minimum before its peak where the curve
# reaches half-way from that minimum to the peak; down: last day before the minimum after the peak above
# half-way); and the trough between the seasons and its day. The seasons are the two parts of the
# season-year split at `split` (grid index per curve, from the pixel's typical curve, season_split()), so
# that a season keeps its calendar meaning in years where the rains merge into one long season or one of
# them fails (Serengeti, between-year SD of the half-way days: 20 / 10 d for the end of the first and the
# start of the second season, against 55 / 26 d when seasons were the peaks found in each year). Without
# a split (NA: one season), s1 is the whole window, s2 NA, and the trough is the lowest point between the
# year's two highest peaks (or the window minimum).
peak_metrics <- function(cv, sg, start_doy, split = NULL, min_prom = 0.25, half = 7) {
  n <- nrow(cv)
  ng <- ncol(cv)
  if (is.null(split)) split <- rep(NA_real_, n)
  cn <- c("n_peaks", paste0(rep(c("s1_", "s2_"), each = 5), c("mean", "peak", "peak_doy", "up_doy", "down_doy")),
          "trough", "trough_doy")
  out <- matrix(NA_real_, n, length(cn), dimnames = list(NULL, cn))
  sdoy <- function(j) season_doy(sg[j], start_doy)
  part <- function(x, ix) {
    xs <- x[ix]
    j <- which.max(xs)
    lm <- which.min(xs[1:j])
    rm <- j - 1 + which.min(xs[j:length(xs)])
    up <- lm - 1 + which(xs[lm:j] >= (xs[lm] + xs[j]) / 2)[1]
    dn <- j - 1 + utils::tail(which(xs[j:rm] >= (xs[rm] + xs[j]) / 2), 1)
    c(mean(xs), xs[j], sdoy(ix[j]), sdoy(ix[up]), sdoy(ix[dn]))
  }
  for (i in seq_len(n)) {
    x <- cv[i, ]
    pk <- curve_peaks(x, min_prom, half)
    if (!length(pk)) next
    out[i, 1] <- length(pk)
    sp <- split[i]
    if (!is.na(sp) && sp > 1 && sp < ng) {
      p1 <- part(x, seq_len(sp))
      p2 <- part(x, sp:ng)
      out[i, 2:11] <- c(p1, p2)
      a <- which.max(x[seq_len(sp)])
      b <- sp - 1 + which.max(x[sp:ng])
      tj <- a - 1 + which.min(x[a:b])
    } else {
      out[i, 2:6] <- part(x, seq_len(ng))
      if (length(pk) >= 2) {
        r <- sort(pk[1:2])
        tj <- r[1] - 1 + which.min(x[r[1]:r[2]])
      } else tj <- which.min(x)
    }
    out[i, "trough"] <- x[tj]
    out[i, "trough_doy"] <- sdoy(tj)
  }
  out
}

#' Fitted curves of one pixel
#'
#' Reconstructs the fitted curves of one pixel from the stored pixel models, for plotting: the curve
#' of every season-year, the typical curve and the observations with their screening codes.
#'
#' @param cube A `ruska_cube` with pixel models ([fit_pixels()]).
#' @param cell Cell number of the pixel (or `x`, `y`).
#' @param x,y Coordinates of the pixel.
#' @param var Variable or variables (default "ndvi"; with several, `curves` gets a column `var`).
#' @param step Spacing (days) of the curves.
#' @param state,series Internal (shared reads and no observation series, see [extract_points()]).
#' @return A list: `curves` (data frame: season-year, date, day of year, fitted value, typical value,
#'   the typical curve shifted by the season-year's timing (`shifted`; with timing, otherwise the typical
#'   curve), shifted by the cluster's timing only (`shifted_shared`, i.e. tau times the cluster shifts,
#'   without the pixel's own shifts), the level-prior part `b * A_c` (`prior`), the pixel's own level
#'   curve (`own`), the spring and autumn shifts in days, and with drop
#'   detection the day and size of a drop in that season-year) and `obs` (the pixel series of [pixel_series()] with `season_year`).
#' @examples
#' \dontrun{
#' fit_pixels(cube)
#' pf <- pixel_fit(cube, x = 456000, y = 7660000, var = "ndvi")
#' }
#' @export
pixel_fit <- function(cube, cell = NULL, x = NULL, y = NULL, var = "ndvi", step = 1, state = NULL, series = TRUE) {
  st <- if (is.null(state)) pixel_fit_state(cube) else state
  cube <- st$cube
  priors <- st$priors
  ss <- st$ss
  axis <- priors$axis
  k <- priors$k
  pf <- st$pf
  timing <- isTRUE(pf$timing)
  obs <- NULL
  if (series) {
    obs <- pixel_series(cube, x = x, y = y, cell = cell, indices = priors$vars)
    cell <- obs$cell[1]
  } else if (is.null(cell)) cell <- terra::cellFromXY(st$baseline, cbind(x, y))
  # pre-read rows of all requested cells (extract_points()), else read now
  pre <- function(nm, r) {
    i <- if (!is.null(st$pre)) match(cell, st$pre$cells) else NA
    if (!is.na(i)) st$pre[[nm]][i, , drop = FALSE] else terra::extract(r, cell)
  }
  bv <- pre("baseline", st$baseline)
  cl <- if (!is.null(st$cluster)) unlist(pre("cluster", st$cluster)) else NA
  cl <- ifelse(is.na(cl), 0L, as.integer(cl))
  sg <- seq(axis$window[1], axis$window[2], by = step)
  doy_g <- season_doy(sg, axis$start_doy)
  if (timing) {
    hs <- spring_weight(pixel_peak(season_coef(as.matrix(bv), ss), axis), sg, pf$width)
    s0 <- if (dim(priors$timing[[var[1]]])[3] >= 4) pixel_limbs(season_coef(as.matrix(bv), ss), axis) else NULL
  }
  cont <- timing && isTRUE(pf$continuous)
  if (cont) priors$fade <- 20
  out <- list()
  for (v in var) {
    fr <- st$fit[[v]]
    if (is.null(fr)) fr <- terra::rast(file.path(cube$dir, paste0("fit_", v, ".tif")))
    fv <- unlist(pre(paste0("fit_", v), fr))
    cf <- as.matrix(bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k)))])
    sc <- bv[[paste0(v, "_scale")]]
    if (timing) cf <- matrix(fv[paste0("t", sprintf("%02d", seq_len(ss$k)))], 1)
    base_g <- as.vector(cf %*% t(cyclic_basis(doy_g, ss$k)))
    # continuous own curve: its coefficients fill the g slots of the season-years in order
    gc <- NULL
    if (cont) {
      gn <- as.vector(t(outer(axis$years, sprintf("_g%02d", seq_len(k)), paste0)))
      gc <- fv[gn]
      nk <- ncol(series_basis(0, series_range(axis), k))
      gc <- gc[seq_len(nk)]
    }
    curves <- list()
    for (yi in seq_along(axis$years)) {
      yr <- axis$years[yi]
      A <- prior_at(priors, v, rep(yr, length(sg)), sg)[cl + 1, ]
      pri <- fv["b"] * A
      if (timing) {
        g <- fv[paste0(yr, "_g", sprintf("%02d", seq_len(k)))]
        own_sp <- ifelse(is.na(fv[paste0(yr, "_dsp")]), 0, fv[paste0(yr, "_dsp")])
        own_au <- ifelse(is.na(fv[paste0(yr, "_dau")]), 0, fv[paste0(yr, "_dau")])
        d_sp <- fv["tau"] * priors$timing[[v]][cl + 1, yi, 1] + own_sp
        d_au <- fv["tau"] * priors$timing[[v]][cl + 1, yi, 2] + own_au
        sh_c <- fv["tau"] * cluster_shift(priors$timing[[v]], rep(cl + 1, length(sg)), rep(yi, length(sg)), hs, sg, s0)
        sh <- sh_c + own_sp * hs + own_au * (1 - hs)
        shifted <- as.vector(cyclic_eval(cf, matrix(doy_g - as.vector(sh), 1), deriv = FALSE)$val)
        shifted_c <- as.vector(cyclic_eval(cf, matrix(doy_g - as.vector(sh_c), 1), deriv = FALSE)$val)
        if (v %in% priors$amplitude && !general_pixels(priors, cl)) pri <- pri * (shifted - curve_floor(cf))
      } else {
        g <- fv[1 + (yi - 1) * k + seq_len(k)]
        shifted <- shifted_c <- base_g
        d_sp <- d_au <- NA_real_
      }
      own <- if (!is.null(gc)) {
        as.vector(series_basis(season_dates(axis, yr, sg), series_range(axis), k) %*% ifelse(is.na(gc), 0, gc)) * sc
      } else if (all(is.na(g))) 0 else as.vector(year_basis(sg, k) %*% g) * sc
      curves[[yi]] <- data.frame(season_year = yr, date = as.Date(season_dates(axis, yr, sg), origin = "1970-01-01"), doy = doy_g,
                                 fitted = shifted + pri + own, typical = base_g, shifted = shifted,
                                 shifted_shared = shifted_c, prior = pri, own = own,
                                 spring_shift = unname(d_sp), autumn_shift = unname(d_au))
    }
    curves <- do.call(rbind, curves)
    if (timing && !is.null(st$drops)) {
      dv <- unlist(pre("drops", st$drops))
      curves$drop_doy <- unname(dv[paste0(curves$season_year, "_drop_doy")])
      curves$drop_size <- unname(dv[paste0(curves$season_year, "_drop_size")])
    }
    if (length(var) > 1) curves <- cbind(var = v, curves)
    out[[v]] <- curves
  }
  if (!is.null(obs)) obs$season_year <- axis$season_year
  list(curves = do.call(rbind, c(unname(out), make.row.names = FALSE)), obs = obs)
}

# Internal: what pixel_fit() reads once per cube (so that many pixels can share it).
pixel_fit_state <- function(cube) {
  cube <- open_cube(cube)
  f <- function(n) ruska_file(cube, n)
  if (!file.exists(f("pixelfit.rds"))) stop("Run fit_pixels() first", call. = FALSE)
  priors <- readRDS(f("priors.rds"))
  pf <- readRDS(f("pixelfit.rds"))
  vars <- intersect(priors$vars, sub("^fit_(.*)\\.tif$", "\\1", list.files(cube$dir, "^fit_.*\\.tif$")))
  list(cube = cube, priors = priors, ss = read_screening(cube), pf = pf,
       baseline = terra::rast(f("baseline.tif")),
       cluster = if (file.exists(f("cluster.tif"))) terra::rast(f("cluster.tif")),
       drops = if (file.exists(f("drops.tif"))) terra::rast(f("drops.tif")),
       fit = stats::setNames(lapply(vars, function(v) terra::rast(f(paste0("fit_", v, ".tif")))), vars))
}

#' Tune the smoothness of the pixel models on held-out scenes
#'
#' Chooses the smoothness `lambda` of the pixels' own season-year curves for every variable from the data
#' of the site: on evenly spaced blocks of rows, whole scenes are held out, the timing pixel models are
#' fitted as [fit_pixels()] fits them (robust weights, drops) with each candidate `lambda`, and the
#' held-out observations are predicted. Per variable the stiffest candidate whose held-out RMSE is within
#' `tol` of the best is taken: smooth curves unless the data clearly ask for more detail. The rows of
#' `rmse` for the `fixed` variables show their errors at their fixed value. The result is
#' saved as smoothing.rds and used by [fit_pixels()] when its `lambda` is left NULL.
#'
#' The noise and seasonal shapes of the indices differ between sites, so smoothness tuned at one site
#' need not suit another: held-out PSRI RMSE fell from 0.0365 (lambda 300) to 0.0359 (1) at Varanger, but
#' rose from 0.0284 (300) to 0.0304 (1) at Kilpisjarvi.
#'
#' @param cube A `ruska_cube` with cluster priors (with timing).
#' @param vars Variables (default: those of the priors).
#' @param lambda Candidate values.
#' @param compare_modes Compare, per cluster now in the seasonal mode, the held-out error of its seasonal
#'   fits with that of the flexible alternative (no timing, no shape constraint, data-led curves), and
#'   suggest the flexible mode where it predicts better by more than `mode_margin` (default 0.03; mean of
#'   the RMSE ratios over the variables). Saved as `modes` in smoothing.rds, used by
#'   `cluster_priors(general = "fit")`. Costs 5 more fits of the sampled pixels (the tuning does 6).
#' @param mode_margin See `compare_modes`.
#' @param tol_general Tolerance for the general-mode pixels (default 0.02: their curves can follow very
#'   fast changes, and the most flexible value that predicts best also wiggles through data gaps;
#'   Ampelonas: NDVI lambda 0.1 best, 0.3 within 1 %).
#' @param lambda_general Extra, more flexible candidates for the pixels of general-mode clusters (see
#'   `cluster_priors(general = )`), whose NDVI choice sets their data weight in [fit_pixels()]
#'   (`general_weight` = NDVI's lambda for the natural pixels / theirs; saved in smoothing.rds).
#' @param mu Shrinkage of the own curves (as in [fit_pixels()]).
#' @param scenes Scenes to hold out. Default: those the priors left out (`cluster_priors(exclude_scenes =
#'   )`); otherwise `share` of the season's scenes ([holdout_scenes()]), for which the priors are refitted
#'   when `honest`. The cluster level curves are smooth (knots about 17 days apart), so this leak is
#'   small and the same for every candidate, but the errors are then a little optimistic.
#' @param share Share of scenes held out when `scenes` is NULL and the priors left none out.
#' @param n_pixels About this many pixels are used, in blocks of `block_rows` rows.
#' @param block_rows Rows per block.
#' @param fixed Variables kept at a given `lambda` (default NDVI at 100): NDVI's round-1 fit is also the
#'   basis of drop detection, and a more flexible NDVI curve absorbs part of abrupt drops (synthetic
#'   defoliation detected in 117 instead of 159 of 166 pixels at 30); its held-out error is flat over
#'   lambda at the test sites (Varanger 0.0434-0.0437, Kilpisjarvi 0.0328-0.0333 over 1-300).
#' @param tol Relative tolerance: the largest `lambda` within `tol` (default 0.005) of the smallest
#'   held-out RMSE is chosen. Held-out errors are dominated by scene noise and change by only a few per
#'   cent over the candidates, so a larger tolerance picks the stiffest candidate almost everywhere.
#' @param save Save the result as smoothing.rds in the cube folder.
#' @param honest Refit the cluster priors without the held-out scenes (with the settings of the production
#'   priors, starting from their shifts, on about `honest_pixels` pixels; saved as priors_holdout.rds and
#'   reused), so that the held-out errors are honest; otherwise the priors have seen those scenes and the
#'   errors are slightly optimistic, more so for the seasonal mode (its level priors) than for the flexible
#'   alternative (level priors 0), which tilts the mode comparison towards seasonal. Costs one shorter run
#'   of [cluster_priors()].
#' @param honest_pixels Pixels for the held-out priors.
#' @param workers Parallel workers (one block each).
#' @param seed Random seed for the held-out scenes.
#' @return A list: `lambda` (chosen value per variable), `rmse` (held-out RMSE, candidates x variables),
#'   `n` (held-out observations per variable), `scenes`, `honest` (whether the priors left those scenes
#'   out), `settings`; invisibly when saved.
#' @examples
#' \dontrun{
#' cluster_priors(cube, workers = 4)
#' sm <- tune_smoothing(cube, workers = 4)   # lambda per index, mode per cluster
#' cluster_priors(cube, general = "fit")     # refit if some clusters went flexible
#' fit_pixels(cube)                          # uses smoothing.rds
#' }
#' @export
tune_smoothing <- function(cube, vars = NULL, lambda = c(1, 3, 10, 30, 100, 300), lambda_general = c(0.03, 0.1, 0.3),
                           tol_general = 0.02, compare_modes = TRUE, mode_margin = 0.03, mu = 0.1,
                           fixed = c(ndvi = 100),
                           scenes = NULL, share = 0.1, n_pixels = 4000, block_rows = 6, tol = 0.005, save = TRUE,
                           honest = TRUE, honest_pixels = 3e4, workers = 1, seed = 1) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, "priors.rds")
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  priors <- readRDS(pf)
  if (is.null(priors$timing)) stop("tune_smoothing() needs priors with timing shifts", call. = FALSE)
  ss <- read_screening(cube)
  if (is.null(vars)) vars <- priors$vars
  axis <- priors$axis
  k <- priors$k
  own <- is.null(scenes) && length(priors$settings$exclude_scenes) > 0
  if (is.null(scenes)) {
    scenes <- if (own) priors$settings$exclude_scenes else holdout_scenes(cube, share, seed)
  }
  if (!own && honest) {
    # priors refitted without the held-out scenes, so that no part of the model has seen them (kept as
    # priors_holdout.rds and reused while newer than priors.rds and made for the same scenes)
    hf <- file.path(cube$dir, "priors_holdout.rds")
    hp <- if (file.exists(hf) && file.mtime(hf) > file.mtime(pf)) readRDS(hf) else NULL
    if (is.null(hp) || !identical(sort(hp$settings$exclude_scenes), sort(scenes))) {
      message("Refitting the cluster priors without the ", length(scenes), " held-out scenes")
      hp <- holdout_priors(cube, priors, scenes, honest_pixels, workers)
    }
    priors <- hp
    own <- TRUE
  }
  honest <- own
  lambda <- sort(unique(lambda))
  lambda_g <- sort(unique(c(lambda_general, lambda)))
  nb <- max(1, min(floor(cube$meta$nrow / block_rows), ceiling(n_pixels / (block_rows * cube$meta$ncol))))
  starts <- unique(round(seq(1, cube$meta$nrow - block_rows + 1, length.out = nb + 2)[-c(1, nb + 2)]))
  if (!length(starts)) starts <- 1
  dset <- list(var = "ndvi", k = 3.5, min_n = 3, pre = 2, recover = 20, exclude = FALSE, boost = 10)
  if (!"ndvi" %in% vars) dset <- NULL
  width <- if (is.null(priors$settings$width)) 10 else priors$settings$width
  message("Tuning smoothness: ", length(starts), " blocks of ", block_rows, " rows, ", length(scenes),
          " held-out scenes", if (!honest) " (seen by the priors)", ", lambda ", paste(lambda, collapse = "/"))
  old_cache <- limit_gdal_cache()
  on.exit(terra::gdalCache(old_cache), add = TRUE)
  restore <- set_workers(workers)
  on.exit(restore(), add = TRUE)
  par <- future::nbrOfWorkers() > 1
  # the flexible alternative for every pixel (mode comparison): no timing, no shape constraint, level
  # priors set to 0 (their curves follow the data)
  ncl <- if (!is.null(priors$general)) length(priors$general) else priors$n_clusters
  priors_f <- priors
  priors_f$general <- rep(TRUE, ncl)
  priors_f$coef <- lapply(priors$coef, function(a) a * 0)
  lambda_c <- sort(unique(c(lambda_general, 1, 10)))
  parts <- future.apply::future_lapply(starts, function(r0) {
    if (par) worker_setup()
    nr <- min(block_rows, cube$meta$nrow - r0 + 1)
    d <- pm_block_data(cube, r0, nr, vars, ss, priors$settings$uncertain_weight, priors$settings$screen_args)
    sse <- matrix(0, length(lambda), length(vars), dimnames = list(NULL, vars))
    sse_g <- matrix(0, length(lambda_g), length(vars), dimnames = list(NULL, vars))
    n <- n_g <- stats::setNames(numeric(length(vars)), vars)
    empty <- list(sse = sse, n = n, sse_g = sse_g, n_g = n_g)
    if (!length(d$cols)) return(empty)
    gpx <- general_pixels(priors, d$cl)
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(axis$years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
    inwin <- axis$s[cols] >= axis$window[1] & axis$s[cols] <= axis$window[2]
    hcol <- cols %in% scenes
    ho <- d$w > 0 & matrix(hcol & inwin, d$npix, length(cols), byrow = TRUE)
    yfull <- lapply(vars, function(v) {
      d$z[[v]] * d$scale[, v] + d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE] %*% t(Xb)
    })
    names(yfull) <- vars
    dh <- d
    dh$w[, hcol] <- 0
    hn <- ho & !gpx
    hg <- ho & gpx
    fit_at <- function(lam, pr = priors) {
      pm_fit_timing(dh, pr, axis, ss, cube$scenes$doy, Xy, jy, year_penalties(k, lam, mu, vars), 10,
                    typ = priors$settings$typ, rho_tau = 10, own_sd = 5, robust = TRUE, width = width,
                    keep_pred = TRUE, drops = dset)
    }
    cmp <- compare_modes && any(!gpx)
    byc <- function(e2) {
      r <- rowSums(e2, na.rm = TRUE)
      vapply(seq_len(ncl), function(c0) sum(r[d$cl == c0 & !gpx]), 0)
    }
    cs <- if (cmp) array(0, c(length(lambda), length(vars), ncl)) else NULL
    if (any(!gpx)) for (li in seq_along(lambda)) {
      fit <- fit_at(c(lambda[li], fixed[intersect(names(fixed), vars)]))
      for (v in vars) sse[li, v] <- sum(((yfull[[v]] - fit$pred[[v]])[hn])^2, na.rm = TRUE)
      if (cmp) for (vi in seq_along(vars)) cs[li, vi, ] <- byc(((yfull[[vars[vi]]] - fit$pred[[vars[vi]]])^2) * hn)
    }
    if (any(gpx)) {
      # general-mode pixels: every variable on the candidate (no fixed values; the weight of their data
      # follows from NDVI's choice), down to more flexible values
      for (li in seq_along(lambda_g)) {
        fg <- fit_at(lambda_g[li])
        for (v in vars) sse_g[li, v] <- sum(((yfull[[v]] - fg$pred[[v]])[hg])^2, na.rm = TRUE)
      }
    }
    for (v in vars) {
      n[v] <- sum(hn & is.finite(yfull[[v]]))
      n_g[v] <- sum(hg & is.finite(yfull[[v]]))
    }
    # mode comparison per cluster: held-out sums of the seasonal fits (natural lambda candidates) and of
    # the flexible alternative (lambda_c), for the pixels now in the seasonal mode
    cf <- cn <- NULL
    if (cmp) {
      cf <- array(0, c(length(lambda_c), length(vars), ncl))
      cn <- matrix(0, length(vars), ncl)
      for (li in seq_along(lambda_c)) {
        fit <- fit_at(lambda_c[li], priors_f)
        for (vi in seq_along(vars)) cf[li, vi, ] <- byc(((yfull[[vars[vi]]] - fit$pred[[vars[vi]]])^2) * hn)
      }
      for (vi in seq_along(vars)) cn[vi, ] <- byc((hn & is.finite(yfull[[vars[vi]]])) * 1)
    }
    list(sse = sse, n = n, sse_g = sse_g, n_g = n_g, cs = cs, cf = cf, cn = cn)
  }, future.seed = TRUE)
  sse <- Reduce(`+`, lapply(parts, `[[`, "sse"))
  n <- Reduce(`+`, lapply(parts, `[[`, "n"))
  rmse <- sqrt(sweep(sse, 2, pmax(n, 1), "/"))
  rownames(rmse) <- lambda
  chosen <- vapply(vars, function(v) {
    if (v %in% names(fixed)) return(unname(fixed[[v]]))
    ok <- rmse[, v] <= min(rmse[, v]) * (1 + tol)
    max(lambda[ok])
  }, numeric(1))
  # general-mode clusters: their data weight = NDVI's natural lambda / the lambda their NDVI held-out
  # scenes want (so that the observations lead where the landscape varies most)
  general_weight <- NULL
  rmse_g <- NULL
  n_g <- Reduce(`+`, lapply(parts, `[[`, "n_g"))
  if (any(n_g > 0)) {
    sse_g <- Reduce(`+`, lapply(parts, `[[`, "sse_g"))
    rmse_g <- sqrt(sweep(sse_g, 2, pmax(n_g, 1), "/"))
    rownames(rmse_g) <- lambda_g
    lam_g <- vapply(vars, function(v) {
      okg <- rmse_g[, v] <= min(rmse_g[, v]) * (1 + tol_general)
      max(lambda_g[okg])
    }, numeric(1))
    if (all(n == 0)) {
      # no natural-mode pixels: the general choice is the lambda itself
      chosen <- lam_g
      general_weight <- stats::setNames(rep(1, length(vars)), vars)
    } else {
      # per variable: natural lambda / general lambda (the data weight of general-mode pixels)
      general_weight <- pmax(1, chosen / lam_g)
    }
    message("Flexible clusters: lambda ", paste(vars, lam_g, sep = " ", collapse = ", "),
            "; data weight ", paste(vars, round(general_weight, 1), sep = " ", collapse = ", "))
  }
  # mode per cluster from held-out error: flexible where it predicts better than the seasonal fit by more
  # than mode_margin (mean over the variables of the RMSE ratio, each at its chosen smoothness)
  modes <- NULL
  if (compare_modes && any(!vapply(parts, function(x) is.null(x$cs), TRUE))) {
    pp <- parts[!vapply(parts, function(x) is.null(x$cs), TRUE)]
    cs <- Reduce(`+`, lapply(pp, `[[`, "cs"))
    cf <- Reduce(`+`, lapply(pp, `[[`, "cf"))
    cn <- Reduce(`+`, lapply(pp, `[[`, "cn"))
    modes <- do.call(rbind, lapply(seq_len(ncl), function(c0) {
      if (all(cn[, c0] == 0)) return(NULL)
      # each mode at its best smoothness for this cluster (NDVI's fixed value is a separate choice)
      rs <- vapply(seq_along(vars), function(vi) sqrt(min(cs[, vi, c0]) / max(cn[vi, c0], 1)), 0)
      rf_all <- sqrt(sweep(cf[, , c0, drop = FALSE][, , 1], 2, pmax(cn[, c0], 1), "/"))
      rf <- apply(rf_all, 2, min)
      lf <- vapply(seq_along(vars), function(vi) {
        ok <- rf_all[, vi] <= min(rf_all[, vi]) * (1 + tol_general)
        max(lambda_c[ok])
      }, 0)
      ratio <- rf / rs
      data.frame(cluster = c0, held_out = sum(cn[, c0]), ratio = exp(mean(log(ratio))),
                 ratio_ndvi = if ("ndvi" %in% vars) ratio[vars == "ndvi"] else NA,
                 mode = if (exp(mean(log(ratio))) < 1 - mode_margin) "flexible" else "seasonal",
                 t(stats::setNames(lf, paste0("lambda_", vars))))
    }))
    if (!is.null(modes) && any(modes$mode == "flexible")) {
      lf <- apply(modes[modes$mode == "flexible", paste0("lambda_", vars), drop = FALSE], 2, stats::median)
      gw_fit <- pmax(1, chosen / lf)
      names(gw_fit) <- vars
      if (is.null(general_weight)) general_weight <- gw_fit
    }
    message("Modes from held-out error (flexible / seasonal RMSE): ",
            paste(modes$cluster, sprintf("%.2f", modes$ratio), modes$mode, sep = " ", collapse = "; "))
  }
  out <- list(lambda = chosen, rmse = rmse, n = n, general_weight = general_weight, rmse_general = rmse_g,
              modes = modes, mode_sums = if (!is.null(modes)) list(seasonal = cs, flexible = cf, n = cn,
                                                                   lambda = lambda, lambda_flexible = lambda_c),
              n_general = n_g, scenes = scenes, honest = honest,
              settings = list(mu = mu, tol = tol, fixed = fixed, n_pixels = n_pixels, block_rows = block_rows,
                              rows = starts),
              created = Sys.time())
  message("Chosen lambda: ", paste(vars, chosen, sep = " ", collapse = ", "))
  if (save) {
    saveRDS(out, file.path(cube$dir, "smoothing.rds"))
    return(invisible(out))
  }
  out
}

#' Scenes to hold out for validation
#'
#' Draws a share of the scenes that have kept observations within the season window, for
#' `cluster_priors(exclude_scenes = )` and [calibrate_pixel_model()].
#'
#' @param cube A screened `ruska_cube`.
#' @param share Share of the season's scenes (default 0.1).
#' @param seed Random seed.
#' @return Row numbers of the cube's scene table.
#' @export
holdout_scenes <- function(cube, share = 0.1, seed = 1) {
  cube <- open_cube(cube)
  ax <- season_axis(cube)
  sc <- utils::read.csv(file.path(cube$dir, "screen_scenes.csv"))
  cand <- which(sc$n_kept > 0 & ax$s >= ax$window[1] & ax$s <= ax$window[2])
  set.seed(seed)
  sort(cand[sample.int(length(cand), max(1, round(share * length(cand))))])
}

#' Calibrate the smoothness and shrinkage of the pixel models
#'
#' Chooses `lambda` and `mu` of [fit_pixels()] by cross-validation: on a sample of rows, a share of the
#' kept observations is held out, the pixel models are fitted with every combination of the candidate
#' values, and the held-out observations are predicted. Small `mu` lets pixels follow their own data;
#' large `mu` pulls them towards their typical curve plus their cluster's anomaly.
#'
#' @param cube A `ruska_cube` with cluster priors.
#' @param vars Variables to evaluate (default "ndvi").
#' @param lambda,mu Candidate values.
#' @param n_rows Number of randomly chosen rows (default 10).
#' @param holdout Share of kept observations held out at random (default 0.1), unless `scenes` is given.
#' @param scenes Scenes to hold out whole (default: those the priors left out, `exclude_scenes` of
#'   [cluster_priors()]). Random held-out observations sit in scenes the model has seen, so level curves
#'   that follow scene-wide artefacts (haze, illumination) look predictive; whole held-out scenes, with
#'   priors estimated without them, test what matters for gaps in the data.
#' @param rho Shrinkage of `b` (as in [fit_pixels()]).
#' @param timing Use the model with timing shifts (default: if the priors have them).
#' @param own_sd Prior standard deviation (days) of the pixels' own shifts (as in [fit_pixels()]).
#' @param seed Random seed.
#' @return A data frame with one row per combination and the root mean square error of the held-out
#'   observations (in index units, per variable and averaged over variables after scaling by each
#'   variable's median residual scale), sorted from best to worst.
#' @export
calibrate_pixel_model <- function(cube, vars = "ndvi", lambda = c(10, 30, 100, 300), mu = c(0.1, 0.3, 1, 3),
                                  n_rows = 10, holdout = 0.1, scenes = NULL, rho = 10, timing = NULL, own_sd = 5,
                                  seed = 1) {
  cube <- open_cube(cube)
  priors <- readRDS(file.path(cube$dir, "priors.rds"))
  if (is.null(scenes)) scenes <- priors$settings$exclude_scenes
  if (is.null(timing)) timing <- !is.null(priors$timing)
  ss <- read_screening(cube)
  axis <- priors$axis
  k <- priors$k
  set.seed(seed)
  rows <- sort(sample.int(cube$meta$nrow, min(n_rows, cube$meta$nrow)))
  grid <- expand.grid(lambda = lambda, mu = mu)
  sse <- matrix(0, nrow(grid), length(vars), dimnames = list(NULL, vars))
  nobs <- numeric(length(vars))
  scl <- matrix(NA_real_, 0, length(vars))
  for (r in rows) {
    d <- pm_block_data(cube, r, 1, vars, ss, priors$settings$uncertain_weight, priors$settings$screen_args)
    if (!length(d$cols)) next
    cols <- d$cols
    sy <- axis$season_year[cols]
    jy <- lapply(axis$years, function(y) which(sy == y))
    Xy <- lapply(jy, function(j) year_basis(axis$s[cols][j], k))
    Pfun <- pm_prior_fun(d, priors, cols)
    ho <- if (length(scenes)) {
      d$w > 0 & matrix(cols %in% scenes, nrow(d$w), length(cols), byrow = TRUE)
    } else {
      d$w > 0 & matrix(stats::runif(length(d$w)) < holdout, nrow(d$w))
    }
    wt <- d$w
    wt[ho] <- 0
    scl <- rbind(scl, d$scale)
    if (!timing) {
      # the stage-1 baselines were fitted with the held-out observations: refit them without, so that
      # the held-out errors are honest (the timing model refits its typical curves itself)
      Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
      A0 <- matrix(cube$scenes$doy[cols], d$npix, length(cols), byrow = TRUE)
      zh <- list()
      for (v in vars) {
        cf1 <- d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE]
        yv <- d$z[[v]] * d$scale[, v] + cf1 %*% t(Xb)
        yt <- yv
        yt[wt == 0] <- NA
        cfh <- refit_typical(list(v = yt), wt, list(v = A0), ss$k, ss$lambda, ss$kappa)$v
        zh[[v]] <- (yv - cfh %*% t(Xb)) / d$scale[, v]
        zh[[v]][d$w == 0] <- 0
      }
    }
    if (timing) {
      dh <- d
      dh$w <- wt
      Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
      yfull <- lapply(vars, function(v) {
        d$z[[v]] * d$scale[, v] + d$bv[, paste0(v, sprintf("_c%02d", seq_len(ss$k))), drop = FALSE] %*% t(Xb)
      })
      names(yfull) <- vars
    }
    for (gi in seq_len(nrow(grid))) {
      pen <- year_penalty(k, grid$lambda[gi], grid$mu[gi])
      if (timing) {
        fit <- pm_fit_timing(dh, priors, axis, ss, cube$scenes$doy, Xy, jy, pen, rho, typ = priors$settings$typ,
                             own_sd = own_sd,
                             robust = FALSE, width = priors$settings$width, keep_pred = TRUE)
        for (v in vars) sse[gi, v] <- sse[gi, v] + sum((yfull[[v]] - fit$pred[[v]])[ho]^2, na.rm = TRUE)
      } else {
        fit <- pm_fit_core(zh, Pfun, wt, Xy, jy, pen, rho, robust = FALSE, keep_pred = TRUE)
        for (v in vars) {
          e <- (zh[[v]] - fit$pred[[v]]) * d$scale[, v]
          sse[gi, v] <- sse[gi, v] + sum(e[ho]^2, na.rm = TRUE)
        }
      }
    }
    for (v in seq_along(vars)) nobs[v] <- nobs[v] + sum(ho)
  }
  rmse <- sqrt(sweep(sse, 2, pmax(nobs, 1), "/"))
  med <- apply(scl, 2, stats::median, na.rm = TRUE)
  out <- cbind(grid, rmse, rel = rowMeans(sweep(rmse, 2, med, "/")))
  out[order(out$rel), , drop = FALSE]
}

# Internal: progress of a long loop with the time elapsed and an estimate of the time left
progress_message <- function(..., t_start, frac) {
  el <- as.numeric(Sys.time() - t_start, units = "mins")
  left <- if (frac > 0 && frac < 1) paste0(", about ", format_minutes(el / frac - el), " left") else ""
  message(..., " done (", format_minutes(el), left, ")")
}

# Internal: the cluster priors refitted without the given scenes, with the production priors' settings,
# starting from their shifts (for honest tuning, tune_smoothing())
holdout_priors <- function(cube, priors, scenes, max_pixels, workers) {
  st <- priors$settings
  gen <- priors$general
  gcl <- if (is.logical(gen) && any(gen)) which(gen) else NULL
  args <- list(cube, vars = priors$vars, k = priors$k, k_level = priors$k_level, lambda = st$lambda, mu = st$mu,
               timing = TRUE, timing_vars = st$timing_vars, timing_sd = st$timing_sd, rates = isTRUE(st$rates),
               rate_sd = st$rate_sd, timing_scenes = st$timing_scenes, cluster_scenes = st$cluster_scenes,
               min_info = st$min_info, max_step = st$max_step, max_rate_step = st$max_rate_step,
               passes = st$passes, tol = st$tol, width = st$width,
               typ_unimodal = st$typ$shape$unimodal, typ_valley = st$typ$shape$valley, typ_lambda = st$typ$lambda,
               typ_robust = st$typ$robust, general = gcl, typ_lambda_general = st$typ$lambda_general,
               level_amplitude = priors$amplitude, scene_offsets = isTRUE(st$scene_offsets),
               exclude_scenes = scenes, min_n = st$min_n, max_pixels = max_pixels,
               uncertain_weight = st$uncertain_weight, screen_args = st$screen_args, workers = workers,
               init = priors$timing, file = "priors_holdout.rds")
  args <- args[!vapply(args, is.null, TRUE)]
  suppressMessages(do.call(cluster_priors, args))
}

format_minutes <- function(m) {
  if (m < 1) return(paste0(round(m * 60), " s"))
  if (m < 90) return(paste0(round(m), " min"))
  paste0(round(m / 60, 1), " h")
}

# Internal: logical per cluster (1..ncl): fitted in the general mode
general_clusters <- function(cube, general, ncl) {
  gen <- rep(FALSE, ncl)
  if (is.null(general)) return(gen)
  if (identical(general, "fit")) {
    f <- file.path(cube$dir, "smoothing.rds")
    m <- if (file.exists(f)) readRDS(f)$modes else NULL
    if (is.null(m)) stop("general = \"fit\" needs tune_smoothing(compare_modes = TRUE) first", call. = FALSE)
    general <- m$cluster[m$mode == "flexible"]
  } else if (identical(general, "diagnosis")) {
    f <- file.path(cube$dir, "diagnosis.rds")
    if (!file.exists(f)) stop("general = \"diagnosis\" needs diagnose_site() first", call. = FALSE)
    dg <- readRDS(f)$clusters
    general <- dg$cluster[dg$mode %in% c("flexible", "general")]
  } else if (identical(general, "weak")) {
    # clusters in which most pixels are weakly seasonal (class 2 of class.tif: relative NDVI amplitude
    # below 0.2): no timing for the whole cluster
    cf <- ruska_file(cube, "class.tif")
    kf <- ruska_file(cube, "cluster.tif")
    if (!file.exists(cf) || !file.exists(kf)) stop("general = \"weak\" needs cluster_pixels() first", call. = FALSE)
    cls <- terra::values(terra::rast(cf)[[1]])[, 1]
    clu <- terra::values(terra::rast(kf)[[1]])[, 1]
    ok <- !is.na(clu) & clu >= 1 & cls %in% c(2, 3)
    shr <- tapply(cls[ok] == 2, clu[ok], mean)
    general <- as.integer(names(shr)[shr > 0.5])
    if (length(general)) message("Weakly seasonal clusters (flexible mode): ", paste(general, collapse = ", "))
  }
  general <- as.integer(general)
  gen[general[general >= 1 & general <= ncl]] <- TRUE
  gen
}

# Internal: one line on where the time of the blocks so far went (per block, medians): elapsed in the
# worker, the share of it that the worker's process spent on the CPU, reading the cube and screening
# codes, and writing the outputs in the main process. A low CPU share means the workers waited: for
# the disk (reading) or for CPU time on a shared node (other jobs, threads).
block_time_note <- function(tl) {
  if (is.null(tl) || !nrow(tl)) return("")
  md <- function(x) stats::median(x, na.rm = TRUE)
  el <- md(tl[, "elapsed"])
  cpu <- md(tl[, "cpu"] / pmax(tl[, "elapsed"], 1e-6))
  msg <- sprintf("  per block: %.1f min in the worker (CPU %.0f %% of it, reading %.1f min), writing %.1f min",
                 el / 60, 100 * cpu, md(tl[, "read"]) / 60, md(tl[, "write"]) / 60)
  if (is.finite(cpu) && cpu < 0.7)
    msg <- paste0(msg, "\n  note: the workers got only ", round(100 * cpu), " % of a CPU each: the node is ",
                  "busy (other jobs) or the disk is slow; see ?fit_pixels (Speed)")
  msg
}
