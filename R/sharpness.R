# Sensor sharpness (2026-12-19). Landsat 5 TM and Landsat 7 ETM+ see the landscape more blurred than Landsat 8/9
# OLI: in the same years (2013-2019, Kilpisjarvi road, riverbed and snowbed crops) the ETM+ - OLI NDVI difference
# of a pixel rose with the curvature (4-neighbour Laplacian) of the local NDVI pattern by 0.10-0.14 per unit,
# and ETM+ saw a one-pixel road shallower (-0.21 vs -0.28 against its surroundings) and its verges darker
# (-0.09 vs -0.06). To first order a wider point-spread function adds k x Laplacian(f) to a field f (a Gaussian
# of standard deviation sigma pixels: k = sigma^2 / 2), so a sensor's observation of a pixel is that of the
# reference sensor plus k_s x Laplacian. The harmonisation removes k_s x Laplacian(pixel's stage-1 baseline on
# the observation's day) from every observation, as it removes the misregistration term of
# geometry_correction(): pixels next to dark or bright narrow features (verges, stream banks, snowbed margins)
# then no longer change with the share of each sensor in the record. Detail the older sensors never resolved is
# not restored; features one pixel wide stay less certain.

# Internal: the 4-neighbour Laplacian of a variable's stage-1 baseline on given days, for a block of rows
# (pixel x day matrix, index units). Neighbours outside the image or without a baseline are left out and the
# sum rescaled to four neighbours; pixels with fewer than two neighbours get 0.
baseline_laplacian <- function(cube, v, Xb, row, nrows, k) {
  r <- terra::rast(file.path(cube$dir, "baseline.tif"))
  nr <- terra::nrow(r); nc <- terra::ncol(r)
  r0 <- max(1, row - 1); r1 <- min(nr, row + nrows)
  nm <- paste0(v, sprintf("_c%02d", seq_len(k)))
  cf <- terra::values(r[[nm]], row = r0, nrows = r1 - r0 + 1, mat = TRUE)
  nh <- r1 - r0 + 1
  ok <- is.finite(rowSums(cf))
  cf[!ok, ] <- 0
  ii <- rep(row:(row + nrows - 1) - r0 + 1, each = nc)
  jj <- rep(seq_len(nc), nrows)
  c0 <- (ii - 1) * nc + jj
  acc <- matrix(0, length(ii), k)
  cnt <- numeric(length(ii))
  for (d in list(c(-1, 0), c(1, 0), c(0, -1), c(0, 1))) {
    ia <- ii + d[1]; ja <- jj + d[2]
    inside <- ia >= 1 & ia <= nh & ja >= 1 & ja <= nc
    j <- which(inside)
    cn <- (ia[j] - 1) * nc + ja[j]
    j <- j[ok[cn]]
    cn <- (ia[j] - 1) * nc + ja[j]
    acc[j, ] <- acc[j, ] + cf[cn, , drop = FALSE] - cf[c0[j], , drop = FALSE]
    cnt[j] <- cnt[j] + 1
  }
  use <- cnt >= 2 & ok[c0]
  acc[use, ] <- acc[use, , drop = FALSE] * (4 / cnt[use])
  acc[!use, ] <- 0
  acc %*% t(Xb)
}

# Internal: the expected sharpness difference k_s x Laplacian(baseline) of each observation of a block
# (pixel x observation; NULL when nothing applies). sharp: data frame var, sensor, k (sensors.rds $sharp)
sharpness_correction <- function(cube, sharp, v, sens, Xb, row, nrows, k) {
  if (is.null(sharp) || !nrow(sharp)) return(NULL)
  sv <- sharp[sharp$var == v, , drop = FALSE]
  ks <- sv$k[match(sens, sv$sensor)]
  ks[!is.finite(ks)] <- 0
  if (all(ks == 0)) return(NULL)
  L <- baseline_laplacian(cube, v, Xb, row, nrows, k)
  L * matrix(ks, nrow(L), length(ks), byrow = TRUE)
}

#' Estimate the sensors' sharpness differences
#'
#' Landsat 5 TM and Landsat 7 ETM+ see the landscape more blurred than Landsat 8/9 OLI. To first order this
#' adds k x (Laplacian of the local pattern) to an observation, so that pixels next to dark or bright narrow
#' features (verges, stream banks, snowbed margins, shores) read differently by sensor and appear to green or
#' brown as the share of each sensor changes. This function estimates k per sensor class and index relative
#' to the reference sensor, from observations of the same pixel, season-year and `window`-day bin by two
#' sensors (the departures from the stage-1 baseline after the rest of the harmonisation): ETM+, late ETM+ and
#' evening OLI against OLI; TM against ETM+ (TM + ETM+'s k); early TM (TM0) takes TM's k. The Laplacian is that
#' of the pixel's stage-1 baseline on the observation's day (4 neighbours). Estimates are combined with a
#' normal prior (`prior_mean`, `prior_sd`), robust (biweight), with standard errors clustered by pixel. The
#' result is stored in sensors.rds (`$sharp`), and the models remove k x Laplacian from every observation
#' ([pm_block_data()], MODIS check). Called by [sensor_offsets()] (`sharpness = TRUE`); run it alone to add
#' the term to an existing harmonisation, then rerun [cluster_priors()] and the fits.
#'
#' @param cube A ruska cube (or its directory) with sensors.rds.
#' @param vars Indices (default: those of sensors.rds).
#' @param n_rows Rows read for the estimation, spread over the image (default 60).
#' @param window Days of the bins within which sensors are compared (default 20).
#' @param prior_mean,prior_sd Prior of k (index units per unit Laplacian) for TM / ETM+ / late ETM+ relative to
#'   OLI (default 0.1, 0.1; Kilpisjarvi 2013-2019: 0.10-0.14 for NDVI); evening OLI gets mean 0.
#' @param min_groups Fewest bins with both sensors for an estimate (default 200); fewer: the prior.
#' @param save Write the result into sensors.rds (default TRUE).
#' @return A data frame: var, sensor, k, k_se, k_data (the data-only estimate), its SE, groups, source.
#' @export
sensor_sharpness <- function(cube, vars = NULL, n_rows = 60, window = 20, prior_mean = 0.1, prior_sd = 0.1,
                             min_groups = 200, save = TRUE) {
  cube <- open_cube(cube)
  sf <- file.path(cube$dir, if (is.null(cube$sensor_file)) "sensors.rds" else cube$sensor_file)
  if (!file.exists(sf)) stop("No sensors.rds: run sensor_offsets() first", call. = FALSE)
  so <- readRDS(sf)
  if (is.null(vars)) vars <- intersect(unique(so$coef$var), c("ndvi", "nirv", "ndmi", "nbr", "evi2", "savi"))
  ss <- read_screening(cube)
  vars <- intersect(vars, ss$fit_vars)
  pf <- file.path(cube$dir, "pixelfit.rds")
  pri <- file.path(cube$dir, "priors.rds")
  sa <- if (file.exists(pf)) readRDS(pf)$screen_args else if (file.exists(pri)) readRDS(pri)$settings$screen_args else NULL
  if (is.null(sa)) sa <- list()
  sens_all <- sensor_class(cube$scenes)
  nr <- cube$meta$nrow
  rows <- unique(round(seq(1, nr, length.out = min(nr, n_rows))))
  bin <- floor(cube$scenes$doy / window)
  sy <- if (file.exists(pri)) readRDS(pri)$axis$season_year else cube$scenes$year
  acc <- list()
  for (r in rows) {
    d <- pm_block_data(cube, r, 1, vars, ss, 0.5, sa, sharpness = FALSE)
    if (!length(d$cols)) next
    cols <- d$cols
    Xb <- cyclic_basis(cube$scenes$doy[cols], ss$k)
    idx <- which(d$w > 0, arr.ind = TRUE)
    if (!nrow(idx)) next
    for (v in vars) {
      L <- baseline_laplacian(cube, v, Xb, r, 1, ss$k)
      dep <- d$z[[v]] * d$scale[, v]
      pix <- (r - 1) * cube$meta$ncol + idx[, 1]
      acc[[length(acc) + 1]] <- data.frame(var = v, pix = pix,
                                           key = pix * 1e5 + sy[cols[idx[, 2]]] * 20 + bin[cols[idx[, 2]]],
                                           sensor = sens_all[cols[idx[, 2]]], dep = dep[idx], L = L[idx],
                                           stringsAsFactors = FALSE)
    }
  }
  if (!length(acc)) stop("No observations for the sharpness estimation", call. = FALSE)
  dd <- do.call(rbind, acc)
  dd <- dd[is.finite(dd$dep) & is.finite(dd$L), , drop = FALSE]
  ref <- so$reference
  if (is.null(ref)) ref <- "OLI"
  # pairs of sensor classes compared directly, and how each class is tied to the reference
  comps <- list(ETM = ref, ETMd = ref, OLIe = ref, TM = "ETM")
  est1 <- function(q, a, b) {
    q <- q[q$sensor %in% c(a, b), , drop = FALSE]
    if (!nrow(q)) return(NULL)
    # per bin and sensor: means of the departures and Laplacians, and counts
    sum_by <- function(qq) {
      u <- unique(qq$key)
      f <- match(qq$key, u)
      n <- tabulate(f, length(u))
      data.frame(key = u, pix = qq$pix[match(u, qq$key)], dep = rowsum(qq$dep, f, reorder = TRUE)[, 1] / n,
                 L = rowsum(qq$L, f, reorder = TRUE)[, 1] / n, n = n)
    }
    ga <- sum_by(q[q$sensor == a, , drop = FALSE]); gb <- sum_by(q[q$sensor == b, , drop = FALSE])
    m <- match(ga$key, gb$key)
    ok <- !is.na(m)
    if (sum(ok) < min_groups) return(list(n = sum(ok)))
    y <- ga$dep[ok] - gb$dep[m[ok]]
    x <- (ga$L[ok] + gb$L[m[ok]]) / 2
    w <- ga$n[ok] * gb$n[m[ok]] / (ga$n[ok] + gb$n[m[ok]])
    cl <- ga$pix[ok]
    X <- cbind(1, x)
    rw <- rep(1, length(y))
    for (it in 1:6) {
      ww <- w * rw
      b <- solve(crossprod(X, X * ww), crossprod(X, y * ww))
      e <- as.vector(y - X %*% b)
      s <- stats::mad(e[ww > 0])
      if (!is.finite(s) || s <= 0) break
      u <- e / (4.685 * s)
      rw <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    }
    ww <- w * rw
    A <- solve(crossprod(X, X * ww))
    sc <- rowsum(X * (ww * e), cl)
    V <- A %*% crossprod(sc) %*% A
    list(k = b[2], se = sqrt(V[2, 2]), n = sum(ok))
  }
  out <- list()
  for (v in vars) {
    q <- dd[dd$var == v, , drop = FALSE]
    res <- list()
    for (s in names(comps)) {
      e <- est1(q, s, comps[[s]])
      pm <- if (s == "OLIe") 0 else prior_mean
      if (s == "TM") pm <- 0                      # TM relative to ETM+: the same scanner design
      if (is.null(e) || is.null(e$k)) {
        res[[s]] <- data.frame(var = v, sensor = s, k_rel = pm, k_rel_se = prior_sd, k_data = NA, k_data_se = NA,
                               groups = if (is.null(e)) 0 else e$n, source = "prior")
        next
      }
      wd <- 1 / e$se^2; wp <- 1 / prior_sd^2
      res[[s]] <- data.frame(var = v, sensor = s, k_rel = (e$k * wd + pm * wp) / (wd + wp),
                             k_rel_se = sqrt(1 / (wd + wp)), k_data = e$k, k_data_se = e$se, groups = e$n,
                             source = "overlap")
    }
    r <- do.call(rbind, res)
    # chained to the reference: TM = ETM + (TM - ETM); TM0 as TM
    r$k <- r$k_rel; r$k_se <- r$k_rel_se
    j <- r$sensor == "TM"; je <- r$sensor == "ETM"
    r$k[j] <- r$k_rel[j] + r$k_rel[je]
    r$k_se[j] <- sqrt(r$k_rel_se[j]^2 + r$k_rel_se[je]^2)
    t0 <- r[j, , drop = FALSE]; t0$sensor <- "TM0"; t0$source <- "as TM"
    out[[v]] <- rbind(r, t0)
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out <- out[out$sensor %in% unique(sens_all), , drop = FALSE]
  if (save) {
    so$sharp <- out
    saveRDS(so, sf)
  }
  out
}
