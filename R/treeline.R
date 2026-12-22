# Elevational treeline and greening around it (2026-12-21). The treeline model is that of kinos'
# find_treeline() (same defaults), fitted on the cube grid, so that ruska does not depend on kinos.

#' Find the elevational treeline of a site
#'
#' Fits where forest gives way to tundra with elevation, as kinos' `find_treeline()` does: the share of
#' ESA WorldCover tree cover (class 10) among the land pixels (water, snow and ice and masked pixels left
#' out) is modelled as `m * plogis(a + b z + c_n northness + c_e eastness [+ c_x x + c_y y])`, from the
#' 50 m elevation band with the most forest upwards, with the aspect of the hillside (DEM smoothed over
#' `smooth_m`) and a gentle planar tilt across the site (`spatial`). The line is where the share falls to
#' `level` of the lowland share (the middle of the forest-tundra transition). It is accepted only when the
#' transition is clear (lowland forest share >= `min_forest`, 10-90 % width <= `max_width_m`, forest share
#' beyond the transition <= `max_forest_above`, tundra >= `min_tundra_share` of the land).
#'
#' Writes `results/treeline.tif` (`dz_treeline`: elevation above the line in metres, negative below;
#' `tundra`: 1 above the line lowered by `margin_m`, 0 below) and `summary/treeline.csv` (parameters,
#' the line on flat ground and on north / south / east / west-facing slopes, checks; with kinos' line
#' for comparison where kinos has found one for the same site).
#'
#' @param cube A cube (or its directory) with snowman's predictors (DEM and `ESALC.tif`). Run it before [site_predictors()] (or rerun that), so that the predictors include `dz_treeline`.
#' @param level,margin_m,smooth_m,min_forest,max_width_m,max_forest_above,min_tundra_share,max_cells
#'   As in kinos (defaults 0.5, 25, 300, 0.15, 400, 0.05, 0.1, 1e5).
#' @param spatial Let the line tilt across the site (default: on sites at least 10 km across; on a
#'   subset of a few km the tilt follows where the forest happens to be).
#' @param max_spread_m Largest spread of the line over the land (5-95 %): a tilted fit that spreads more is
#'   refitted without the tilt; a line that still spreads more is not accepted.
#' @return A list: `detected`, `reason`, `params`, `dz` (SpatRaster or NULL), invisibly.
#' @examples
#' \dontrun{
#' tl <- find_treeline(cube)
#' site_predictors(cube)                     # now with dz_treeline
#' tl$params
#' }
#' @export
find_treeline <- function(cube, level = 0.5, margin_m = 25, smooth_m = 300, spatial = NULL, min_forest = 0.15,
                          max_width_m = 400, max_forest_above = 0.05, min_tundra_share = 0.1, max_spread_m = 300,
                          max_cells = 1e5) {
  cube <- open_cube(cube)
  e <- cube$meta$extent
  if (is.null(spatial)) spatial <- min(e[2] - e[1], e[4] - e[3]) >= 10000
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  dem_f <- site_dem(cube)
  lc <- landcover_codes(cube)
  tl_f <- out_path_peek(cube, "treeline.tif")
  out <- list(detected = FALSE, reason = "", params = NULL, dz = NULL)
  fail <- function(reason, params = data.frame()) {
    p <- data.frame(detected = FALSE, reason = reason)
    if (NROW(params)) p <- cbind(p, params)
    p <- treeline_kinos_columns(p, site_dir)
    write_summary_csv(cube, p, "treeline.csv")
    if (file.exists(tl_f)) unlink(tl_f)
    message(cube$meta$site_name, ": no clear elevational treeline (", reason, ")")
    out$reason <- reason
    out$params <- p
    invisible(out)
  }
  if (is.null(dem_f) || is.null(lc)) return(fail("no DEM or land cover (snowman's predictors/)"))
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  elev <- terra::rast(dem_f)[[1]]
  if (!terra::compareGeom(elev, tmpl, stopOnError = FALSE)) elev <- terra::project(elev, tmpl, method = "bilinear")
  masked <- read_water_mask(cube, 1, cube$meta$nrow)
  if (is.null(masked)) masked <- rep(FALSE, terra::ncell(tmpl))
  r <- terra::res(elev)[1]
  k <- max(3, 2 * round(smooth_m / r / 2) + 1)
  es <- terra::focal(elev, w = k, fun = "mean", na.rm = TRUE)
  ter <- terra::terrain(es, v = c("slope", "aspect"), unit = "radians")
  ter <- terra::ifel(is.na(ter), 0, ter)
  z <- terra::values(elev, mat = FALSE)
  V <- data.frame(z = z, f = lc == 10, land = is.finite(z) & !is.na(lc) & !lc %in% c(70, 80) & !masked,
                  n = terra::values(cos(ter$aspect) * sin(ter$slope), mat = FALSE),
                  e = terra::values(sin(ter$aspect) * sin(ter$slope), mat = FALSE))
  xy <- terra::xyFromCell(elev, seq_len(terra::ncell(elev)))
  V$x <- (xy[, 1] - mean(xy[, 1])) / 10000
  V$y <- (xy[, 2] - mean(xy[, 2])) / 10000
  L <- V[V$land %in% TRUE, ]
  if (nrow(L) < 1000) return(fail("too few land pixels"))
  bnd <- floor(L$z / 50)
  bs <- tapply(L$f, bnd, mean); bn <- tapply(L$f, bnd, length)
  big <- bn >= max(200, 0.01 * nrow(L))
  if (!any(big)) return(fail("no elevation band with enough land"))
  m <- max(bs[big], 0)
  z_peak <- 50 * as.numeric(names(bs)[big][which.max(bs[big])])
  if (m < min_forest) return(fail(sprintf("lowland forest share %.2f < %.2f", m, min_forest), data.frame(lowland_share = m)))
  m <- min(m, 0.999)
  set.seed(1)
  Lf <- L[L$z >= z_peak, ]
  S <- Lf[sample.int(nrow(Lf), min(nrow(Lf), max_cells)), ]
  z0 <- stats::median(S$z)
  X <- cbind(1, (S$z - z0) / 100, S$n, S$e, if (isTRUE(spatial)) cbind(S$x, S$y))
  eta <- stats::qlogis(level)
  fit_line <- function(X) {
    b0 <- suppressWarnings(stats::coef(stats::glm.fit(X, S$f, family = stats::binomial())))
    b0[is.na(b0)] <- 0
    stats::optim(b0, function(b) {
      p <- m * stats::plogis(as.vector(X %*% b))
      p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
      -sum(ifelse(S$f, log(p), log(1 - p)))
    }, method = "BFGS", control = list(maxit = 500))$par
  }
  b <- fit_line(X)
  line_z <- function(D) z0 + 100 * (eta - b[1] - b[3] * D$n - b[4] * D$e -
                                      (if (isTRUE(spatial)) b[5] * D$x + b[6] * D$y else 0)) / b[2]
  # a tilt across a small site can follow where the forest happens to be rather than a tilting line:
  # without it if the line then spreads over more than max_spread_m (5-95 % over the land)
  if (isTRUE(spatial) && b[2] < 0 && diff(stats::quantile(line_z(L), c(0.05, 0.95))) > max_spread_m) {
    message(cube$meta$site_name, ": the tilted treeline spreads over more than ", max_spread_m, " m: fitted without the tilt")
    spatial <- FALSE
    X <- X[, 1:4]
    b <- fit_line(X)
  }
  if (b[2] >= 0) return(fail("forest does not decrease with elevation", data.frame(lowland_share = m)))
  width <- 100 * 2 * stats::qlogis(0.9) / abs(b[2])
  L$zl <- line_z(L)
  if (diff(stats::quantile(L$zl, c(0.05, 0.95))) > max_spread_m)
    return(fail(sprintf("the line spreads over %.0f m > %.0f m", diff(stats::quantile(L$zl, c(0.05, 0.95))), max_spread_m),
                data.frame(lowland_share = m)))
  above <- L$z >= L$zl - margin_m
  forest_above <- if (any(above)) mean(L$f[above]) else NA_real_
  beyond <- L$z >= L$zl + width / 2
  forest_beyond <- if (sum(beyond) >= 100) mean(L$f[beyond]) else NA_real_
  tundra_share <- mean(above)
  D0 <- data.frame(n = c(0, 0.25, -0.25, 0, 0), e = c(0, 0, 0, 0.25, -0.25), x = 0, y = 0)
  zl0 <- line_z(D0)
  params <- data.frame(lowland_share = m, fit_from_m = z_peak, a = b[1], b_elev_per_100m = b[2], b_northness = b[3],
                       b_eastness = b[4], b_x_per_10km = if (isTRUE(spatial)) b[5] else NA, spatial = isTRUE(spatial),
                       b_y_per_10km = if (isTRUE(spatial)) b[6] else NA, z_ref = z0, width_m = width, level = level,
                       margin_m = margin_m, z_mean = mean(L$zl), z_flat = zl0[1], z_north = zl0[2], z_south = zl0[3],
                       z_east = zl0[4], z_west = zl0[5], forest_share_above = forest_above,
                       forest_share_beyond = forest_beyond, tundra_share = tundra_share, n_land_px = nrow(L),
                       row.names = NULL)
  if (width > max_width_m) return(fail(sprintf("transition %.0f m wide > %.0f m", width, max_width_m), params))
  if (!is.finite(forest_beyond) || forest_beyond > max_forest_above)
    return(fail(sprintf("forest share beyond the transition %.2f > %.2f", forest_beyond, max_forest_above), params))
  if (tundra_share < min_tundra_share) return(fail(sprintf("tundra share %.2f < %.2f", tundra_share, min_tundra_share), params))
  if (tundra_share > 0.995) return(fail("no forest belt below the line", params))
  dz <- ifelse(is.finite(V$z), V$z - line_z(V), NA)
  rr <- terra::rast(tmpl, nlyrs = 2)
  names(rr) <- c("dz_treeline", "tundra")
  terra::values(rr) <- cbind(dz, ifelse(V$land %in% TRUE, as.numeric(dz >= -margin_m), NA))
  terra::writeRaster(rr, out_path(cube, "treeline.tif"), overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  params <- treeline_kinos_columns(cbind(data.frame(detected = TRUE, reason = ""), params), site_dir)
  write_summary_csv(cube, params, "treeline.csv")
  message(sprintf("%s: treeline at %.0f m on average (north-facing %.0f, south-facing %.0f m; transition %.0f m wide); tundra %.0f %% of the land%s",
                  cube$meta$site_name, params$z_mean, params$z_north, params$z_south, width, 100 * tundra_share,
                  if (is.finite(params$kinos_z_mean)) sprintf(" (kinos: %.0f m)", params$kinos_z_mean) else ""))
  out$detected <- TRUE
  out$params <- params
  out$dz <- terra::rast(out_path_peek(cube, "treeline.tif"))
  invisible(out)
}

# Internal: kinos' treeline of the same site for comparison (its results/treeline.csv), as columns
treeline_kinos_columns <- function(p, site_dir) {
  f <- file.path(site_dir, "kinos", "results", "treeline.csv")
  p$kinos_detected <- NA
  p$kinos_z_mean <- NA_real_
  if (file.exists(f)) {
    k <- tryCatch(utils::read.csv(f), error = function(e) NULL)
    if (!is.null(k) && nrow(k)) {
      p$kinos_detected <- isTRUE(as.logical(k$detected[1]))
      if ("z_mean" %in% names(k)) p$kinos_z_mean <- k$z_mean[1]
    }
  }
  p
}

#' Greening around the treeline
#'
#' Tests whether greening (or another per-pixel trend, typical value or change) differs between the
#' forest below and the tundra above the elevational treeline, and whether it peaks at the treeline or
#' just above or below it, as a treeline advance or a filling-in of the forest-tundra ecotone would
#' make it. The pixels are binned by their elevation above the line ([find_treeline()], run here if
#' needed) and compared in zones whose width follows the fitted transition (W, its 10-90 % width):
#' `far_below` (below -W/2 - `near_m`), `near_below`, `ecotone` (-W/2 to +W/2), `near_above`
#' (up to +W/2 + `near_m`) and `far_above`, within `range_m`.
#'
#' Pixels are weighted by their precision, 1 / (SE^2 + tau^2) (tau^2: the spread of the true values
#' beyond the SEs, by moments), so uncertain trends count less. The parts of the SEs shared by the
#' whole site (sensor offsets, landscape trends) shift every zone alike and cancel in the contrasts; they
#' are taken out of the weights (as the 2 % quantile of the squared SEs).
#' Pixels are not independent (spatial autocorrelation, shared clusters), so the confidence intervals
#' come from a spatial block bootstrap: square blocks of `block_m` resampled with replacement.
#'
#' Tests (per response): `above_minus_below` (the tundra above the transition vs the forest below it),
#' `near_above_minus_near_below`, `ecotone_hump` (the ecotone against the straight line between the
#' far zones at its elevation: > 0 = a peak at the treeline beyond the elevation gradient), and the
#' elevation of the peak of the profile (25 m bands smoothed over three bands) with the bootstrap shares
#' of peaks in each zone.
#'
#' @param cube A cube (or its directory).
#' @param response `"trend"` (fit_trends(), per decade), `"typical"` (typical values), `"relchange"`
#'   (relative_change(): total change) or `"sen"` (sen_trends()).
#' @param vars Indices.
#' @param metrics Metrics (default: those of [analysis_metrics()] present).
#' @param band_m,range_m Bands of elevation above the line (m) and the range used; widened where the
#'   transition is so wide that the far zones would have less than 100 m (W / 2 + `near_m` + 100).
#' @param near_m Width of the near zones (m).
#' @param block_m,n_boot Bootstrap blocks (m) and replicates.
#' @param min_px Bands with fewer pixels are left out of the peak search.
#' @param plot Write profile figures to `summary/figures/`.
#' @return A list: `profile`, `tests`, `treeline`, invisibly; also `summary/treeline_profile.csv` and
#'   `summary/treeline_tests.csv`.
#' @examples
#' \dontrun{
#' fit_trends(cube); find_treeline(cube); site_predictors(cube)
#' tg <- treeline_greening(cube, response = "trend", vars = "ndvi")
#' tg$tests
#' }
#' @export
treeline_greening <- function(cube, response = c("trend", "typical", "relchange", "sen"), vars = "ndvi",
                              metrics = NULL, band_m = 25, range_m = c(-300, 400), near_m = 150, block_m = 1000,
                              n_boot = 999, min_px = 30, plot = TRUE) {
  response <- match.arg(response)
  cube <- open_cube(cube)
  tl_f <- ruska_file(cube, "treeline.tif")
  tlc <- ruska_file(cube, "treeline.csv")
  if (!file.exists(tl_f) || !file.exists(tlc)) find_treeline(cube)
  par <- if (file.exists(tlc)) utils::read.csv(tlc) else NULL
  if (is.null(par) || !isTRUE(as.logical(par$detected[1]))) {
    message(cube$meta$site_name, ": no treeline (", if (!is.null(par)) par$reason[1] else "", "): nothing to test")
    return(invisible(NULL))
  }
  W <- par$width_m[1]
  dz <- terra::values(terra::rast(ruska_file(cube, "treeline.tif"))[["dz_treeline"]], mat = FALSE)
  resp <- analysis_responses(cube, response, vars, metrics)
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  xy <- terra::xyFromCell(tmpl, seq_len(terra::ncell(tmpl)))
  blk <- paste(floor(xy[, 1] / block_m), floor(xy[, 2] / block_m))
  # a wide transition (W / 2 + near_m beyond range_m: alpine lines up to 400 m wide) widens the range, so that the
  # zone edges stay in order and the far zones keep at least `far_min_m` of their own
  zr <- treeline_range(W, range_m, near_m)
  if (any(zr != range_m)) message(sprintf("Treeline transition %.0f m wide: range widened to %.0f..%.0f m", W, zr[1], zr[2]))
  range_m <- zr
  edges <- c(range_m[1], -W / 2 - near_m, -W / 2, W / 2, W / 2 + near_m, range_m[2])
  zones <- c("far_below", "near_below", "ecotone", "near_above", "far_above")
  set.seed(1)
  P <- list(); Tt <- list()
  for (j in seq_along(resp$names)) {
    y <- resp$values[[j]]; se <- resp$se[[j]]
    ok <- is.finite(y) & is.finite(dz) & dz >= range_m[1] & dz <= range_m[2]
    if (sum(ok) < 200) next
    yy <- y[ok]; d <- dz[ok]
    s2 <- if (all(is.na(se[ok]))) rep(0, sum(ok)) else se[ok]^2
    s2[!is.finite(s2)] <- stats::median(s2, na.rm = TRUE)
    s2 <- local_se2(sqrt(s2))
    tau2 <- max(0, stats::var(yy) - mean(s2), 0.01 * stats::var(yy))
    w <- bound_weights(1 / (s2 + tau2))
    b <- as.integer(factor(blk[ok]))
    nb <- max(b)
    band <- floor(d / band_m)
    bl <- sort(unique(band))
    bi <- match(band, bl)
    zi <- findInterval(d, edges, rightmost.closed = TRUE)
    zi[zi < 1 | zi > 5] <- NA
    S_wy <- tab2(b, bi, w * yy, nb, length(bl)); S_w <- tab2(b, bi, w, nb, length(bl)); S_n <- tab2(b, bi, 1, nb, length(bl))
    Z_wy <- tab2(b, zi, w * yy, nb, 5); Z_w <- tab2(b, zi, w, nb, 5); Z_wd <- tab2(b, zi, w * d, nb, 5)
    C <- rbind(rep(1, nb), t(stats::rmultinom(n_boot, nb, rep(1 / nb, nb))))
    band_mean <- (C %*% S_wy) / (C %*% S_w)
    zone_mean <- (C %*% Z_wy) / (C %*% Z_w)
    zone_dz <- (C %*% Z_wd) / (C %*% Z_w)
    n_band <- colSums(S_n)
    use <- n_band >= min_px
    mid <- (bl + 0.5) * band_m
    # peak of the profile: three-band weighted running mean of the bands with enough pixels
    peak <- apply(band_mean, 1, function(m) {
      m[!use] <- NA
      sm <- stats::filter(ifelse(is.na(m), 0, m), c(1, 2, 1), sides = 2) /
        stats::filter(as.numeric(!is.na(m)), c(1, 2, 1), sides = 2)
      sm[!use] <- NA
      if (all(is.na(sm))) NA else mid[which.max(sm)]
    })
    hump <- zone_mean[, 3] - (zone_mean[, 1] + (zone_mean[, 5] - zone_mean[, 1]) *
                                (zone_dz[, 3] - zone_dz[, 1]) / (zone_dz[, 5] - zone_dz[, 1]))
    above <- (C %*% rowSums(Z_wy[, 4:5, drop = FALSE])) / (C %*% rowSums(Z_w[, 4:5, drop = FALSE]))
    below <- (C %*% rowSums(Z_wy[, 1:2, drop = FALSE])) / (C %*% rowSums(Z_w[, 1:2, drop = FALSE]))
    n_zone <- colSums(tab2(b, zi, 1, nb, 5))
    stats_of <- function(v, test, note = "", need = NULL) {
      if (!is.null(need) && any(n_zone[need] < min_px)) {
        v <- rep(NA_real_, length(v))
        note <- paste0("not testable: fewer than ", min_px, " pixels in ", paste(zones[need][n_zone[need] < min_px], collapse = ", "))
      }
      bt <- v[-1]; bt <- bt[is.finite(bt)]
      data.frame(response = resp$names[j], test = test, estimate = v[1],
                 lo = stats::quantile(bt, 0.025, names = FALSE), hi = stats::quantile(bt, 0.975, names = FALSE),
                 p = if (length(bt)) min(1, 2 * min(mean(bt <= 0), mean(bt >= 0))) else NA, note = note)
    }
    pk <- peak[-1]
    zone_of_peak <- zones[findInterval(pk, edges, rightmost.closed = TRUE)]
    shares <- table(factor(zone_of_peak, zones)) / max(1, sum(!is.na(zone_of_peak)))
    tt <- rbind(stats_of(as.vector(above - below), "above_minus_below", need = NULL),
                stats_of(zone_mean[, 4] - zone_mean[, 2], "near_above_minus_near_below", need = c(2, 4)),
                stats_of(hump, "ecotone_hump", "ecotone vs the line between the far zones", need = c(1, 3, 5)),
                data.frame(response = resp$names[j], test = "peak_dz_m", estimate = peak[1],
                           lo = stats::quantile(pk, 0.025, na.rm = TRUE, names = FALSE),
                           hi = stats::quantile(pk, 0.975, na.rm = TRUE, names = FALSE), p = NA,
                           note = paste(sprintf("%s %.2f", names(shares), as.vector(shares)), collapse = "; ")))
    tt$n_px <- sum(ok); tt$n_blocks <- nb; tt$units <- resp$units[j]
    for (z in seq_along(zones)) {
      tt <- rbind(tt, cbind(stats_of(zone_mean[, z], paste0("mean_", zones[z]), need = z), n_px = sum(zi == z, na.rm = TRUE),
                            n_blocks = nb, units = resp$units[j]))
    }
    Tt[[j]] <- tt
    q <- apply(band_mean[-1, , drop = FALSE], 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
    P[[j]] <- data.frame(response = resp$names[j], dz_lo = bl * band_m, dz_hi = (bl + 1) * band_m, dz_mid = mid,
                         n_px = n_band, mean = band_mean[1, ], lo = q[1, ], hi = q[2, ], used = use,
                         zone = zones[pmin(5, pmax(1, findInterval(mid, edges, rightmost.closed = TRUE)))])
  }
  prof <- do.call(rbind, P); tests <- do.call(rbind, Tt)
  if (is.null(tests)) {
    message("No response with enough pixels around the treeline")
    return(invisible(NULL))
  }
  # the season-years behind the responses (trend or relative-change run)
  add_period <- function(d) cbind(d[, 1, drop = FALSE], period_start = resp$period[1], period_end = resp$period[2],
                                  d[, -1, drop = FALSE])
  prof <- add_period(prof); tests <- add_period(tests)
  rownames(prof) <- rownames(tests) <- NULL
  tests$response_type <- response
  prof$response_type <- response
  write_summary_csv(cube, prof, paste0("treeline_profile_", response, ".csv"))
  write_summary_csv(cube, tests, paste0("treeline_tests_", response, ".csv"))
  if (plot) treeline_plot(cube, prof, tests, par, response, edges)
  for (r in unique(tests$response)) {
    t1 <- tests[tests$response == r, ]
    g <- function(k) t1[t1$test == k, ]
    h <- g("ecotone_hump")
    message(sprintf("%s: above - below %+.4f [%+.4f, %+.4f]; ecotone hump %s; peak at %+.0f m (%+.0f..%+.0f) above the line",
                    r, g("above_minus_below")$estimate, g("above_minus_below")$lo, g("above_minus_below")$hi,
                    if (is.finite(h$estimate)) sprintf("%+.4f [%+.4f, %+.4f]", h$estimate, h$lo, h$hi) else h$note,
                    g("peak_dz_m")$estimate, g("peak_dz_m")$lo, g("peak_dz_m")$hi))
  }
  invisible(list(profile = prof, tests = tests, treeline = par))
}

# Internal: block x group sums (groups NA left out)
tab2 <- function(b, g, v, nb, ng) {
  v <- rep_len(v, length(b))
  ok <- !is.na(g) & is.finite(v)
  M <- matrix(0, nb, ng)
  if (any(ok)) {
    s <- rowsum(v[ok], (b[ok] - 1) * ng + g[ok])
    idx <- as.integer(rownames(s))
    M[cbind((idx - 1) %/% ng + 1, (idx - 1) %% ng + 1)] <- s[, 1]
  }
  M
}

# Internal: profile figures of treeline_greening(), one PNG per index
treeline_plot <- function(cube, prof, tests, par, response, edges) {
  dir.create(ruska_dirs(cube)$figures, recursive = TRUE, showWarnings = FALSE)
  rs <- unique(prof$response)
  nc <- min(3, length(rs)); nr <- ceiling(length(rs) / nc)
  f <- file.path(ruska_dirs(cube)$figures, paste0("treeline_", response, ".png"))
  grDevices::png(f, width = 4 * nc, height = 3.4 * nr, units = "in", res = 150)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(nr, nc), mar = c(4, 4.5, 2.5, 1), mgp = c(2.4, 0.7, 0))
  for (r in rs) {
    p <- prof[prof$response == r & prof$used & is.finite(prof$mean), ]
    if (nrow(p) < 2) next
    yl <- range(c(p$mean, p$lo, p$hi), finite = TRUE)
    graphics::plot(p$dz_mid, p$mean, type = "n", ylim = yl, xlab = "Elevation above the treeline (m)",
                   ylab = tests$units[tests$response == r][1], main = paste0(r, " (", tests$period_start[1], "-", tests$period_end[1], ")"), cex.main = 0.95, font.main = 1)
    graphics::rect(edges[3], yl[1] - diff(yl), edges[4], yl[2] + diff(yl), col = "grey92", border = NA)
    graphics::polygon(c(p$dz_mid, rev(p$dz_mid)), c(p$lo, rev(p$hi)), col = grDevices::adjustcolor("#2E7D32", 0.25), border = NA)
    graphics::lines(p$dz_mid, p$mean, col = "#2E7D32", lwd = 2)
    graphics::abline(v = 0, lty = 2, col = "grey40")
    if (response %in% c("trend", "relchange", "sen")) graphics::abline(h = 0, col = "grey60")
    pk <- tests[tests$response == r & tests$test == "peak_dz_m", ]
    if (nrow(pk) && is.finite(pk$estimate)) graphics::points(pk$estimate, p$mean[which.min(abs(p$dz_mid - pk$estimate))], pch = 19)
    graphics::box()
  }
  invisible(f)
}

# Internal: range of heights around the treeline (m) wide enough for the five zones of treeline_greening():
# each far zone keeps at least far_min_m beyond the near zones (default range_m -300..400 m)
treeline_range <- function(W, range_m, near_m, far_min_m = 100) {
  c(min(range_m[1], -W / 2 - near_m - far_min_m), max(range_m[2], W / 2 + near_m + far_min_m))
}
