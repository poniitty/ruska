#' Index time series and season metrics at points
#'
#' For each point (e.g. field plots or PhenoCam sites in a GeoPackage), takes the pixel the point falls
#' in and returns the fitted daily curve of every variable in every season-year, the kept observations
#' and, optionally, the season metrics of [fit_pixels()] with their standard errors.
#'
#' The curves cover each season-year's window (`axis$window` of the priors); outside it (the unobserved
#' winter at gap sites) there are no rows. Uncertainty of a curve value is summarised simply, from the
#' pixel's own data:
#' * `resid_sd`: robust residual SD of the pixel's kept observations around its fitted curves (MAD over
#'   all years, index units): the typical scatter of a single observation;
#' * `n_eff`: triangular-weighted number of kept observations within `window` days of the date in the
#'   same season-year (1 at the date, falling to 0 at `window` days);
#' * `days_to_obs`: days to the nearest kept observation of that season-year;
#' * `se`: `resid_sd / sqrt(max(n_eff, 1))`, a rough local standard error of the curve value. It ignores
#'   the priors (which narrow it in data gaps) and errors shared by a cluster-year (which widen it), so
#'   treat it as a ranking of data support; the posterior SEs of the metrics (`n_draws` in [fit_pixels()])
#'   are the model-based ones.
#'
#' @param cube A `ruska_cube` with pixel models ([fit_pixels()]).
#' @param points Points: a path to a vector file (e.g. GeoPackage; see `layer`), a `SpatVector` or an `sf`
#'   object. Reprojected to the cube's coordinate system. Polygons are reduced to their centroids.
#' @param layer Layer of the file (default: the first).
#' @param id Name of the attribute column that identifies the points (default: the row number, `point`).
#' @param vars Variables (default: all fitted ones).
#' @param step Spacing (days) of the curves.
#' @param window Half-width (days) for `n_eff`.
#' @param metrics Also return the season metrics (and their SEs and the support, where present).
#' @param obs Also return the kept observations.
#' @return A list of data frames: `curves` (id, var, season_year, date, doy, value, typical (the pixel's
#'   typical curve), spring_shift, autumn_shift, resid_sd, n_eff, days_to_obs, se), `obs` (id, var,
#'   date, season_year, value, fitted, resid_sd, screening code, transient blue of the screening), `metrics` (id, var, season_year (NA for the
#'   typical curve), metric, value, se, support), and `points` (id, cell, x, y in the cube's system;
#'   cell NA outside the cube). Points outside the cube or on unfitted pixels (water, no data) get no curves.
#' @export
extract_points <- function(cube, points, layer = NULL, id = NULL, vars = NULL, step = 1, window = 15,
                           metrics = TRUE, obs = TRUE) {
  st <- pixel_fit_state(cube)
  cube <- st$cube
  if (is.null(vars)) vars <- names(st$fit)
  miss <- setdiff(vars, names(st$fit))
  if (length(miss)) stop("Not fitted: ", paste(miss, collapse = ", "), call. = FALSE)
  pts <- if (is.character(points)) {
    if (is.null(layer)) terra::vect(points) else terra::vect(points, layer = layer)
  } else if (inherits(points, "SpatVector")) points else terra::vect(points)
  if (terra::geomtype(pts) != "points") pts <- terra::centroids(pts)
  tmpl <- st$baseline
  pts <- terra::project(pts, terra::crs(tmpl))
  xy <- terra::crds(pts)
  ids <- if (is.null(id)) seq_len(nrow(xy)) else {
    if (!id %in% names(pts)) stop("No column ", id, " in the points", call. = FALSE)
    pts[[id, drop = TRUE]]
  }
  idn <- if (is.null(id)) "point" else id
  cells <- terra::cellFromXY(tmpl, xy)
  ptab <- data.frame(id = ids, cell = cells, x = xy[, 1], y = xy[, 2])
  names(ptab)[1] <- idn
  if (anyNA(cells)) warning(sum(is.na(cells)), " point(s) outside the cube", call. = FALSE)
  axis <- st$priors$axis
  cv_all <- ob_all <- list()
  ok <- which(!is.na(cells))
  po <- if (length(ok)) point_obs(st, cells[ok], vars)
  if (length(ok)) {
    cc <- cells[ok]
    st$pre <- list(cells = cc, baseline = terra::extract(st$baseline, cc))
    if (!is.null(st$cluster)) st$pre$cluster <- terra::extract(st$cluster, cc)
    if (!is.null(st$drops)) st$pre$drops <- terra::extract(st$drops, cc)
    for (v in vars) st$pre[[paste0("fit_", v)]] <- terra::extract(st$fit[[v]], cc)
  }
  for (ii in seq_along(ok)) {
    i <- ok[ii]
    cv <- pixel_fit(cube, cell = cells[i], var = vars, step = step, state = st, series = FALSE)$curves
    if (is.null(cv$var)) cv <- cbind(var = vars, cv)
    if (all(is.na(cv$fitted))) next
    o <- po[[ii]]
    kept <- o$used
    for (v in vars) {
      c1 <- cv[cv$var == v, ]
      t1 <- as.numeric(c1$date)
      ko <- kept & is.finite(o[[v]])
      od <- as.numeric(o$date[ko])
      fit_o <- stats::approx(t1, c1$fitted, od)$y      # NA outside the windows (and across winter gaps)
      fit_o[!(o$season_year[ko] %in% c1$season_year)] <- NA
      e <- o[[v]][ko] - fit_o
      rsd <- stats::mad(e, na.rm = TRUE)
      inw <- !is.na(fit_o)
      od <- od[inw]
      oy <- o$season_year[ko][inw]
      neff <- dto <- numeric(nrow(c1))
      for (yr in unique(c1$season_year)) {
        r <- which(c1$season_year == yr)
        oo <- od[oy == yr]
        if (!length(oo)) {
          neff[r] <- 0
          dto[r] <- NA
          next
        }
        d <- abs(outer(t1[r], oo, "-"))
        dim(d) <- c(length(r), length(oo))
        neff[r] <- rowSums(matrix(pmax(0, 1 - d / window), nrow(d)))
        dto[r] <- apply(d, 1, min)
      }
      cv_all[[length(cv_all) + 1]] <- data.frame(
        id = ids[i], var = v, season_year = c1$season_year, date = c1$date, doy = c1$doy,
        value = c1$fitted, typical = c1$typical, spring_shift = c1$spring_shift, autumn_shift = c1$autumn_shift,
        resid_sd = rsd, n_eff = neff, days_to_obs = dto, se = rsd / sqrt(pmax(neff, 1)))
      if (obs && any(ko)) {
        ob_all[[length(ob_all) + 1]] <- data.frame(
          id = ids[i], var = v, date = o$date[ko], season_year = o$season_year[ko], value = o[[v]][ko],
          fitted = fit_o, resid_sd = rsd, screen = o$screen[ko], tblue = o$tblue[ko])
      }
    }
  }
  bind <- function(l) {
    d <- do.call(rbind, c(l, make.row.names = FALSE))
    if (!is.null(d)) names(d)[1] <- idn
    d
  }
  res <- list(curves = bind(cv_all), obs = if (obs) bind(ob_all), points = ptab)
  if (metrics && length(ok)) res$metrics <- point_metrics(cube, cells[ok], ids[ok], idn, vars)
  res
}

# Internal: season metrics, their SEs and the support at the given cells, long format.
point_metrics <- function(cube, cells, ids, idn, vars) {
  f <- function(n) file.path(cube$dir, n)
  sup <- if (file.exists(f("support.tif"))) terra::extract(terra::rast(f("support.tif")), cells)
  out <- list()
  for (v in vars) {
    mf <- f(paste0("metrics_", v, ".tif"))
    if (!file.exists(mf)) next
    m <- terra::extract(terra::rast(mf), cells)
    uf <- f(paste0("uncertainty_", v, ".tif"))
    u <- if (file.exists(uf)) terra::extract(terra::rast(uf), cells)
    nm <- names(m)
    yr <- suppressWarnings(as.integer(sub("^([0-9]{4})_.*$", "\\1", nm)))
    met <- ifelse(is.na(yr), sub("^typical_", "", nm), sub("^[0-9]{4}_", "", nm))
    for (j in seq_along(nm)) {
      se <- if (!is.null(u) && paste0(nm[j], "_se") %in% names(u)) u[[paste0(nm[j], "_se")]] else NA_real_
      sp <- if (!is.na(yr[j]) && !is.null(sup) && paste0(yr[j], "_n") %in% names(sup)) sup[[paste0(yr[j], "_n")]] else NA_real_
      out[[length(out) + 1]] <- data.frame(id = ids, var = v, season_year = yr[j], metric = met[j],
                                           value = m[[j]], se = se, support = sp)
    }
  }
  d <- do.call(rbind, c(out, make.row.names = FALSE))
  if (!is.null(d)) {
    names(d)[1] <- idn
    d <- d[order(d[[1]], d$var, d$season_year, na.last = FALSE), ]
    rownames(d) <- NULL
  }
  d
}

# Internal: the observations of the given cells as the pixel models used them: indices from the bands
# they need, the cached final screening codes (written if missing or stale), kept = codes 1 and 2, minus
# the low-sun blue > red observations (see pm_block_data()). Reads only the tiles holding the points.
point_obs <- function(st, cells, vars) {
  cube <- st$cube
  sa <- st$pf$screen_args
  if (is.null(sa)) sa <- st$priors$settings$screen_args
  if (is.null(sa)) sa <- list()
  lsb <- if (is.null(sa$low_sun_blue)) 20 else sa$low_sun_blue
  sa$low_sun_blue <- NULL
  args <- utils::modifyList(list(local = TRUE, radius = 300, max_share = 0.5, min_eval = 30, local_blue = 1,
                                 scene_share = 0.8, scene_blue = 2), sa)
  cf <- screen_cache_valid(cube, args)
  if (is.null(cf)) {
    message("Caching the screening codes")
    cf <- cache_screen(cube, sa)
  }
  ext <- function(f) {
    m <- as.matrix(terra::extract(terra::rast(f), cells))
    dimnames(m) <- NULL
    m
  }
  codes <- ext(cf)
  off <- cube$scenes$offset
  rb <- union(index_bands(vars), c("B02", "B04"))
  refl <- stats::setNames(lapply(rb, function(b) {
    pmax(sweep(ext(file.path(cube$dir, paste0(b, ".tif"))), 2, off, "-"), 1) / 10000
  }), rb)
  used <- codes == 1L | codes == 2L
  used[is.na(used)] <- FALSE
  if (lsb > 0) {
    sun <- cube$scenes$sun_elevation
    low <- matrix(!is.na(sun) & sun < lsb, length(cells), length(sun), byrow = TRUE)
    used[low & !is.na(refl$B02) & !is.na(refl$B04) & refl$B02 > refl$B04] <- FALSE
  }
  ind <- calc_indices(refl[index_bands(vars)], vars)
  sy <- st$priors$axis$season_year
  tbf <- file.path(cube$dir, "tblue.tif")
  tb <- if (file.exists(tbf)) {
    m <- ext(tbf)
    matrix(decode_tblue(m), nrow(m))
  } else matrix(NA_real_, length(cells), nrow(cube$scenes))
  lapply(seq_along(cells), function(i) {
    d <- data.frame(date = cube$scenes$date, season_year = sy, screen = codes[i, ], used = used[i, ],
                    tblue = tb[i, ])
    for (v in vars) d[[v]] <- ind[[v]][i, ]
    d
  })
}

#' Scenes that sit below the fitted curves across the landscape
#'
#' Multi-day haze or thin-cloud episodes can pass the screening when whole runs of scenes are affected
#' (neighbouring dates are hazy too) and the per-observation departures stay under the thresholds; they
#' then pull the season-year curves down a little (Varangerbotn, 13-17 Aug 2020: kept NDVI 1.6-2.1
#' baseline scales low across the landscape, blue only +0.4-0.7). This check takes a regular sample of
#' pixels, compares every kept observation with the pixel's fitted curve (residual / the pixel's robust
#' residual SD) and flags scenes whose median standardised residual is below `z`. Real abrupt damage
#' (defoliation, fire) does not show here, because the curves follow it; haze is transient. Flagged scenes
#' within `gap` days of each other form an episode (at least `min_scenes`). Metric anomalies late in the season of a year with an
#' episode should be read with care (a slight early-senescence / low-level bias).
#'
#' @param cube A `ruska_cube` with pixel models.
#' @param n_pixels Pixels in the regular sample.
#' @param var Variable (default NDVI).
#' @param z Threshold of the scene's median standardised residual (default -2; at Varangerbotn 5 % of
#'   the scenes were below -2.4, the August 2020 haze scenes at -4 to -5).
#' @param min_obs Least sampled kept observations for a scene to be judged.
#' @param gap Days between flagged scenes that join them into one episode.
#' @param min_scenes Least flagged scenes in an episode (single low scenes are common and weigh little
#'   against the robust, smooth curves).
#' @return A list: `scenes` (date, season_year, n, median standardised residual `z`, median transient
#'   blue `tblue`, `flag`) and `episodes` (season_year, start, end, number of flagged scenes, mean z,
#'   share of the season-year's sampled kept observations in them).
#' @export
scene_check <- function(cube, n_pixels = 300, var = "ndvi", z = -2, min_obs = 20, gap = 7, min_scenes = 2) {
  cube <- open_cube(cube)
  mr <- terra::rast(file.path(cube$dir, paste0("metrics_", var, ".tif")), lyrs = 1)
  cells <- terra::spatSample(mr, min(n_pixels, terra::ncell(mr)), method = "regular", cells = TRUE,
                             na.rm = TRUE)[, 1]
  pts <- terra::vect(terra::xyFromCell(mr, cells), crs = terra::crs(mr))
  ex <- suppressWarnings(extract_points(cube, pts, vars = var, metrics = FALSE, obs = TRUE))
  o <- ex$obs[is.finite(ex$obs$fitted) & ex$obs$resid_sd > 0, ]
  o$z <- (o$value - o$fitted) / o$resid_sd
  sc <- do.call(rbind, lapply(split(o, o$date), function(d) {
    data.frame(date = d$date[1], season_year = d$season_year[1], n = nrow(d), z = stats::median(d$z),
               tblue = stats::median(d$tblue, na.rm = TRUE))
  }))
  sc$flag <- sc$n >= min_obs & sc$z < z
  rownames(sc) <- NULL
  f <- sc[sc$flag, ]
  ep <- if (nrow(f)) {
    grp <- cumsum(c(TRUE, diff(as.numeric(f$date)) > gap))
    nyr <- tapply(sc$n, sc$season_year, sum)
    e <- do.call(rbind, lapply(split(f, grp), function(d) {
      data.frame(season_year = d$season_year[1], start = min(d$date), end = max(d$date), scenes = nrow(d),
                 z = mean(d$z), obs_share = sum(d$n) / nyr[[as.character(d$season_year[1])]])
    }))
    e[e$scenes >= min_scenes, , drop = FALSE]
  } else NULL
  if (is.null(ep) || !nrow(ep)) ep <- data.frame(season_year = integer(0), start = as.Date(character(0)),
                                                 end = as.Date(character(0)), scenes = integer(0),
                                                 z = numeric(0), obs_share = numeric(0))
  rownames(ep) <- NULL
  list(scenes = sc, episodes = ep)
}
