#' Pool sensor offsets across sites into priors
#'
#' The Collection 2 sensor offsets differ between sites, mostly with the sun: at low sun the two
#' atmospheric corrections (LEDAPS for Landsat 4-7, LaSRC for Landsat 8-9) diverge (Pizol, sun ~48 deg:
#' ETM+ NDVI 0.016 below OLI; Kilpisjarvi, ~38 deg: 0.030; Svalbard, ~26 deg: 0.075). Sites whose sensors
#' overlap in many years estimate their offsets well; sites with little overlap (the high Arctic, where
#' Landsat 7 was rarely acquired after 2013) lean on their priors. This function pools the estimates of
#' several sites into priors that depend on the site's typical sun: per index and sensor a meta-regression
#' offset_i = alpha + beta x site_sec_i + u_i (u_i ~ N(0, tau^2), tau by the method of moments, at least
#' `min_tau`; each site's offset weighted by 1 / (sd_i^2 + tau^2)), and precision-weighted means with
#' between-site spread for the level slopes and sun terms. Pass the result to
#' `sensor_offsets(priors = )` of a site with little overlap.
#'
#' @param cubes Cubes (or their directories) with sensors.rds from [sensor_offsets()].
#' @param min_tau Smallest between-site standard deviation of the offsets (default 0.005).
#' @param shape Only sites estimated with these shape terms are pooled (default "season").
#' @param min_share Sites whose offset rests less than this on their own data are left out (default 0.8).
#' @return A data frame of priors (as [sensor_priors()], with offset_site_sec and the covariance terms
#'   v_aa, v_ab, v_bb of alpha and beta), with attribute `sites` (the pooled estimates).
#' @export
pool_sensor_offsets <- function(cubes, min_tau = 0.005, min_share = 0.8, shape = "season") {
  rows <- list()
  for (cb in cubes) {
    cube <- open_cube(cb)
    so <- sensor_table(cube)
    if (is.null(so) || is.null(so$coef$offset_sd)) next
    x <- site_sec(cube)
    cc <- so$coef
    if (!identical(so$shape, shape)) next
    cc$site <- basename(dirname(dirname(cube$dir)))
    cc$site_sec <- x
    rows[[length(rows) + 1]] <- cc
  }
  if (!length(rows)) stop("No cube with sensor offsets (sensors.rds)", call. = FALSE)
  d <- do.call(rbind, rows)
  d <- d[d$data_share >= min_share, , drop = FALSE]
  wmean <- function(est, se) {
    w <- 1 / se^2
    m <- sum(w * est) / sum(w)
    q <- sum(w * (est - m)^2)
    tau2 <- if (length(est) > 1) max(0, (q - (length(est) - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
    w2 <- 1 / (se^2 + tau2)
    c(mean = sum(w2 * est) / sum(w2), sd = sqrt(tau2 + 1 / sum(w2)))
  }
  out <- list()
  for (key in unique(paste(d$var, d$sensor))) {
    z <- d[paste(d$var, d$sensor) == key, , drop = FALSE]
    n <- nrow(z)
    tau2 <- min_tau^2
    X <- cbind(1, z$site_sec)
    fit <- function(t2) {
      w <- 1 / (z$offset_sd^2 + t2)
      if (n >= 3) {
        A <- crossprod(X * w, X)
        V <- solve(A)
        co <- V %*% crossprod(X * w, z$offset)
      } else {
        V <- matrix(c(1 / sum(w), 0, 0, 0), 2)
        co <- c(sum(w * z$offset) / sum(w), 0)
      }
      list(co = drop(co), V = V, e = z$offset - drop(X %*% co), w = w)
    }
    f <- fit(0)
    if (n > 3) {
      q <- sum(f$w * f$e^2)
      tau2 <- max(min_tau^2, (q - (n - 2)) / sum(f$w))
    } else if (n == 3) {
      tau2 <- max(min_tau^2, mean(f$e^2) * 3)
    } else if (n == 2) {
      tau2 <- max(min_tau^2, stats::var(z$offset))
    }
    f <- fit(tau2)
    sl <- wmean(z$slope, pmax(z$slope_sd, 1e-4))
    se <- wmean(z$shape1, pmax(z$shape1_sd, 1e-4))
    se2 <- wmean(z$shape2, pmax(z$shape2_sd, 1e-4))
    out[[key]] <- data.frame(var = z$var[1], sensor = z$sensor[1], offset = f$co[1], offset_sd = sqrt(tau2),
                             offset_site_sec = f$co[2], v_aa = f$V[1, 1], v_ab = f$V[1, 2], v_bb = f$V[2, 2],
                             slope = sl[["mean"]], slope_sd = max(sl[["sd"]], 0.01),
                             shape1 = se[["mean"]], shape1_sd = max(se[["sd"]], 0.005),
                             shape2 = se2[["mean"]], shape2_sd = max(se2[["sd"]], 0.005), n_sites = n, row.names = NULL)
  }
  pr <- do.call(rbind, out)
  pr <- rbind(pr, data.frame(var = "default", sensor = "default", offset = 0, offset_sd = 0.03, offset_site_sec = 0,
                             v_aa = 0, v_ab = 0, v_bb = 0, slope = 0, slope_sd = 0.1, shape1 = 0, shape1_sd = 0.03,
                             shape2 = 0, shape2_sd = 0.03, n_sites = 0))
  attr(pr, "sites") <- d[c("site", "var", "sensor", "offset", "offset_sd", "site_sec", "data_share")]
  pr
}

# Internal: the site's typical air mass, 1 / sin(sun elevation) - 1 / sin(35 deg), as the median over the
# kept in-season observations (screening counts per scene)
site_sec <- function(cube) {
  sc <- cube$scenes
  ax <- season_axis(cube)
  f <- file.path(cube$dir, "screen_scenes.csv")
  nk <- if (file.exists(f)) utils::read.csv(f)$n_kept else rep(1, nrow(sc))
  nk[!is.finite(nk)] <- 0
  nk[!(ax$s >= ax$window[1] & ax$s <= ax$window[2])] <- 0
  sec <- 1 / sin(pmax(sc$sun_elevation, 3) * pi / 180) - 1 / sin(35 * pi / 180)
  o <- order(sec)
  cw <- cumsum(nk[o]) / max(sum(nk), 1)
  sec[o][which(cw >= 0.5)[1]]
}
