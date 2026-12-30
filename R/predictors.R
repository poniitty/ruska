# Environmental predictors of a site for the post-hoc analyses (2026-12-21): topography, hydrology, land
# cover, solar radiation, snow (snowman, kinos) and the treeline, on the cube grid, in results/predictors.tif.

#' Environmental predictors of a site
#'
#' Builds the predictor layers that [greening_drivers()] and [treeline_greening()] use, on the cube grid,
#' from snowman's files and, where they exist, kinos' results:
#' * topography from the DEM (`predictors/COPDEM.tif`, else `ALOSDEM.tif`): `elevation` (m), `slope`
#'   (degrees), `northness`, `eastness` (sine of the slope times cosine / sine of the aspect: 0 on flat
#'   ground, +-1 on vertical faces), `northness_hill`, `eastness_hill` (the same of the hillside, the DEM
#'   smoothed over `hill_m`), `tpi_small`, `tpi_large` (elevation minus the mean within `tpi_m` metres:
#'   hollows negative, ridges positive), `twi` (topographic wetness index, ln(a / tan slope) with the D8
#'   upslope area per unit contour width a), `solar` (clear-sky direct radiation on the slope over the
#'   season window relative to flat ground, without cast shadows). No distance to streams: a stream
#'   threshold (upslope area) does not mean the same in every climate, so wetness is left to TWI.
#'   Flow is routed by D8 (each cell to its steepest lower neighbour) on the DEM with its depressions filled
#'   (Planchon & Darboux 2002), so that pits and flats of the 30 m DEM do not end the flow paths;
#' * water and land cover: `dist_water` (m to water: ruska's water pixels or ESA WorldCover water) and
#'   `log_dist_water` (log10 of it plus one pixel: an effect of water fades within tens of metres),
#'   `landcover` (WorldCover code: 10 tree, 20 shrub, 30 grass, 60 bare, 70 snow and ice, 90 wetland,
#'   100 moss and lichen ...), `tree_share` (share of tree cover within `share_m` metres);
#' * snow: `snow_scd`, `snow_melt`, `snow_onset` (multi-year snow-cover days, melt-out and onset day from
#'   snowman's `snow_variables.tif`, where `snowman::calc_snow_variables()` has been run), and kinos' snow
#'   trends per decade (`kinos_scd_trend`, `kinos_sdd_trend`, `kinos_onset_trend`, from the longest period
#'   of `<site>/kinos/results/maps/trends_*.tif`) where kinos has been run in the same site folder;
#'   `snow_scd` (kinos' mean snow-cover duration over the cube's years, days) or, without kinos' duration
#'   maps, `snow_sdd` (mean melt-out day of the year). kinos leaves out forests (and built-up land, water),
#'   so their snow values and kinos' SCD trend are filled from a regression on elevation, solar radiation
#'   and topographic position plus the residuals of the nearby open ground (`snow_imputed` = 1 where filled):
#'   the snow such a pixel would have without its canopy, not a measurement under it;
#' * `dz_treeline` (m above the elevational treeline) and `treeline_belt` (1 within `belt_m` horizontally of
#'   the line and within `belt_dz` vertically of it, else 0) where [find_treeline()] found one. The line is
#'   where `dz_treeline` changes sign between neighbouring pixels. The belt is made only where the site
#'   clearly has both sides of the line: at least `belt_side` of its land (not water, shores, built-up land or
#'   fields) outside the belt below the line and as much above it; otherwise `treeline_belt` is 0 everywhere
#'   (a site wholly or nearly wholly above or below the line, or one whose "line" is a small forest patch or
#'   a corner of the window), and [greening_drivers()] leaves the term out.
#'
#' @param cube A cube (or its directory).
#' @param hill_m,tpi_m,share_m Scales (m): hillside aspect, topographic position (two scales), tree share.
#' @param belt_m,belt_dz Treeline belt: horizontal distance to the line (m) and vertical distance to its
#'   elevation (m) at most.
#' @param belt_side Smallest share of the site's land on each side of the line, outside the belt, for a
#'   belt to be made.
#' @param force Build again even if `results/predictors.tif` is newer than its sources.
#' @return The SpatRaster (also `results/predictors.tif`), invisibly.
#' @examples
#' \dontrun{
#' # snowman's predictors/ (COPDEM.tif, ESALC.tif) must exist
#' p <- site_predictors(cube)
#' }
#' @export
site_predictors <- function(cube, hill_m = 300, tpi_m = c(150, 1000), share_m = 300,
                            belt_m = 200, belt_dz = 50, belt_side = 0.1, force = FALSE) {
  cube <- open_cube(cube)
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  out_f <- out_path_peek(cube, "predictors.tif")
  srcs <- predictor_sources(cube)
  if (!force && file.exists(out_f) && all(file.mtime(srcs[file.exists(srcs)]) <= file.mtime(out_f))) {
    old <- terra::rast(out_f)
    # predictors of older versions (treeline_dist, no belt) are rebuilt
    if (!file.exists(ruska_file(cube, "treeline.tif")) || "treeline_belt" %in% names(old)) return(invisible(old))
  }
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  on_grid <- function(r, method) {
    if (terra::compareGeom(r, tmpl, stopOnError = FALSE)) return(r)
    terra::project(r, tmpl, method = method)
  }
  L <- list()
  dem_f <- site_dem(cube)
  res <- terra::res(tmpl)[1]
  if (!is.null(dem_f)) {
    dem <- on_grid(terra::rast(dem_f)[[1]], "bilinear")
    names(dem) <- "elevation"
    ter <- terra::terrain(dem, v = c("slope", "aspect"), unit = "radians")
    L$elevation <- dem
    L$slope <- ter$slope * 180 / pi
    L$northness <- sin(ter$slope) * cos(ter$aspect)
    L$eastness <- sin(ter$slope) * sin(ter$aspect)
    hs <- smooth_mean(dem, hill_m)
    th <- terra::terrain(hs, v = c("slope", "aspect"), unit = "radians")
    L$northness_hill <- sin(th$slope) * cos(th$aspect)
    L$eastness_hill <- sin(th$slope) * sin(th$aspect)
    L$tpi_small <- dem - smooth_mean(dem, tpi_m[1])
    L$tpi_large <- dem - smooth_mean(dem, tpi_m[2])
    # flow routing on the depression-filled DEM (Planchon & Darboux 2002): without filling, every pit and
    # flat of the 30 m DEM ends a flow path, so TWI is low in valley bottoms. No distance to streams: a stream
    # threshold (upslope area) does not mean the same in every climate, so wetness is left to TWI
    demf <- fill_depressions(dem)
    acc <- d8_accumulation(demf)                        # upslope cells incl. the cell itself
    a <- acc * res                                      # upslope area per unit contour width (m)
    L$twi <- log(a / terra::clamp(tan(ter$slope), lower = 0.001))
    L$solar <- solar_index(cube, ter$slope, ter$aspect)
  } else {
    message("No DEM in ", file.path(site_dir, "predictors"), ": no topographic predictors")
  }
  lc <- landcover_codes(cube)
  wf <- ruska_file(cube, "water.tif")
  wat <- if (file.exists(wf)) terra::values(terra::rast(wf, lyrs = 1), mat = FALSE) >= 0.5 else rep(FALSE, terra::ncell(tmpl))
  if (!is.null(lc)) wat <- wat | (!is.na(lc) & lc == 80)
  if (any(wat %in% TRUE)) {
    w <- terra::rast(tmpl, vals = ifelse(wat %in% TRUE, 1, NA))
    L$dist_water <- terra::distance(w)
    L$log_dist_water <- log10(L$dist_water + res)
  }
  if (!is.null(lc)) {
    L$landcover <- terra::rast(tmpl, vals = lc)
    tr <- terra::rast(tmpl, vals = ifelse(is.na(lc), NA, as.numeric(lc == 10)))
    L$tree_share <- smooth_mean(tr, share_m)
  }
  # snow: snowman's multi-year snow variables, kinos' snow trends
  sv_f <- file.path(site_dir, "snow_variables.tif")
  if (file.exists(sv_f)) {
    sv <- terra::rast(sv_f)
    for (nm in intersect(c("scd", "melt", "ns"), names(sv))) {
      L[[paste0("snow_", c(scd = "scd", melt = "melt", ns = "onset")[[nm]])]] <- on_grid(sv[[nm]], "bilinear")
    }
  }
  kf <- kinos_trend_file(site_dir)
  if (!is.null(kf)) {
    kr <- terra::rast(kf)
    for (nm in intersect(c("scd_trend", "sdd_trend", "onset_trend"), names(kr))) {
      L[[paste0("kinos_", nm)]] <- on_grid(kr[[nm]], "bilinear")
    }
  }
  # one snow variable for the models: kinos' mean snow-cover duration (or mean melt-out day) over the years,
  # else snowman's; kinos leaves forests out, so its gaps on land are filled from the terrain and the
  # nearby open ground (impute_surface()); `snow_imputed` marks the filled pixels
  land <- !wat %in% TRUE
  if (!is.null(lc)) land <- land & !(lc %in% c(50, 40))
  topo <- if (!is.null(dem_f)) topo_covariates(dem) else NULL
  ks <- kinos_snow_mean(cube, site_dir, tmpl)
  if (!is.null(ks)) {
    v <- terra::values(ks, mat = FALSE)
    gap <- land & !is.finite(v)
    if (any(gap) && !is.null(topo)) v <- impute_surface(v, topo, terra::nrow(tmpl), terra::ncol(tmpl), land)
    L[[names(ks)]] <- terra::rast(tmpl, vals = ifelse(land, v, NA))
    L$snow_imputed <- terra::rast(tmpl, vals = ifelse(land, as.numeric(gap), NA))
  }
  if (!is.null(L$kinos_scd_trend) && !is.null(topo)) {
    v <- terra::values(L$kinos_scd_trend, mat = FALSE)
    if (any(land & !is.finite(v))) L$kinos_scd_trend <- terra::rast(tmpl, vals = ifelse(land,
      impute_surface(v, topo, terra::nrow(tmpl), terra::ncol(tmpl), land), NA))
  }
  tl <- ruska_file(cube, "treeline.tif")
  if (file.exists(tl)) {
    L$dz_treeline <- terra::rast(tl)[["dz_treeline"]]
    # the treeline as a belt (0 / 1), with elevation itself a separate predictor: a function of elevation
    # alone (such as the distance to a flat line) cannot be told apart from elevation
    L$treeline_belt <- treeline_belt(L$dz_treeline, belt_m, belt_dz)
    # only where the site clearly has both sides of the line: otherwise a "belt" along a forest patch or a
    # corner of the window would stand for something else at every site
    sides <- treeline_sides(L$dz_treeline, L$treeline_belt, land)
    if (min(sides) < belt_side) {
      message(sprintf("Treeline: %.0f %% of the land below and %.0f %% above the line outside the belt (< %.0f %%): no belt",
                      100 * sides[["below"]], 100 * sides[["above"]], 100 * belt_side))
      b <- terra::values(L$treeline_belt, mat = FALSE)
      L$treeline_belt <- terra::rast(tmpl, vals = ifelse(is.na(b), NA, 0))
    }
  }
  if (!length(L)) stop("No predictors could be made for ", cube$meta$site_name, call. = FALSE)
  for (nm in names(L)) names(L[[nm]]) <- nm
  out <- terra::rast(unname(L))
  f <- out_path(cube, "predictors.tif")
  terra::writeRaster(out, f, overwrite = TRUE, datatype = "FLT4S", gdal = result_gdal())
  message("Predictors written (", terra::nlyr(out), " layers: ", paste(names(out), collapse = ", "), ")")
  invisible(terra::rast(f))
}

# Internal: shares of the land (logical vector in cell order) below and above the line, outside the belt.
treeline_sides <- function(dz, belt, land = NULL) {
  z <- terra::values(dz, mat = FALSE); b <- terra::values(belt, mat = FALSE)
  ok <- is.finite(z) & !is.na(b)
  if (!is.null(land)) ok <- ok & land
  n <- sum(ok)
  if (!n) return(c(below = 0, above = 0))
  c(below = sum(ok & b == 0 & z < 0) / n, above = sum(ok & b == 0 & z >= 0) / n)
}

# Internal: treeline belt, 1 where the pixel is within belt_m (m, horizontally) of the line and within belt_dz
# (m) of its elevation, 0 elsewhere, NA where dz is NA. Line cells: dz changes sign towards a 4-neighbour.
treeline_belt <- function(dz, belt_m = 200, belt_dz = 50) {
  z <- terra::as.matrix(dz, wide = TRUE)
  nr <- nrow(z); nc <- ncol(z)
  pos <- z >= 0
  line <- matrix(FALSE, nr, nc)
  if (nr > 1) {
    d <- pos[-1, , drop = FALSE] != pos[-nr, , drop = FALSE]; d[is.na(d)] <- FALSE
    line[-1, ] <- line[-1, ] | d; line[-nr, ] <- line[-nr, ] | d
  }
  if (nc > 1) {
    d <- pos[, -1, drop = FALSE] != pos[, -nc, drop = FALSE]; d[is.na(d)] <- FALSE
    line[, -1] <- line[, -1] | d; line[, -nc] <- line[, -nc] | d
  }
  out <- terra::rast(dz)
  if (!any(line)) {
    terra::values(out) <- ifelse(is.na(as.vector(t(z))), NA, 0)
    return(out)
  }
  ln <- terra::rast(dz)
  terra::values(ln) <- ifelse(as.vector(t(line)), 1, NA)
  dist <- terra::values(terra::distance(ln), mat = FALSE)
  zz <- as.vector(t(z))
  terra::values(out) <- ifelse(is.na(zz), NA, as.numeric(dist <= belt_m & abs(zz) <= belt_dz))
  out
}

# Internal: where a results file is written, without creating the folder or removing an old copy
out_path_peek <- function(cube, name) file.path(ruska_dirs(cube)$results, name)

# Internal: files the predictors are made from (rebuilt when one is newer)
predictor_sources <- function(cube) {
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  c(site_dem(cube), file.path(site_dir, "predictors", "ESALC.tif"), file.path(site_dir, "snow_variables.tif"),
    kinos_trend_file(site_dir), ruska_file(cube, "water.tif"), ruska_file(cube, "treeline.tif"),
    file.path(site_dir, "kinos", "results", "maps", c("scd_annual.tif", "sdd_annual.tif")))
}

# Internal: kinos' mean snow-cover duration (days; scd_annual.tif) or, without it, mean melt-out day of the
# year (sdd_annual.tif, days of the hydrological year converted to day of the calendar year) over the years
# of the cube, on the cube grid; NULL without kinos maps
kinos_snow_mean <- function(cube, site_dir, tmpl) {
  md <- file.path(site_dir, "kinos", "results", "maps")
  yrs <- unique(as.integer(format(cube$scenes$date, "%Y")))
  for (m in c("scd", "sdd")) {
    f <- file.path(md, paste0(m, "_annual.tif"))
    if (!file.exists(f)) next
    r <- terra::rast(f)
    k <- names(r) %in% as.character(yrs)
    if (!any(k)) k <- rep(TRUE, terra::nlyr(r))
    r <- on_grid(terra::mean(r[[which(k)]], na.rm = TRUE), tmpl, method = "bilinear")
    if (m == "sdd") {
      start_doy <- as.integer(format(as.Date(sprintf("2001-%02d-01", kinos_start_month(site_dir))), "%j"))
      r <- ((r + start_doy - 2) %% 365) + 1
    }
    names(r) <- paste0("snow_", m)
    return(r)
  }
  NULL
}

# Internal: first month of kinos' hydrological year (September where kinos.rds does not say)
kinos_start_month <- function(site_dir) {
  f <- file.path(site_dir, "kinos", "kinos.rds")
  x <- if (length(f) && file.exists(f)) tryCatch(readRDS(f)$detected$season$hydro_start_month, error = function(e) NULL)
  if (length(x) && !is.na(x)) as.integer(x) else 9L
}

# Internal: the number of the hydrological year in which a season-year's growing season starts, minus the season-year's
# own number. kinos names a hydrological year by the year it ends in, ruska a season-year by the year it starts in:
# 0 in the north, 1 where the growing season starts after kinos' year has begun (the southern spring). 0 without a
# season axis (cube not screened yet).
kinos_year_shift <- function(cube, site_dir) {
  pf <- file.path(cube$dir, "priors.rds")
  ax <- if (file.exists(pf)) readRDS(pf)$axis
  if (is.null(ax$window) && file.exists(file.path(cube$dir, "screen_scenes.csv"))) ax <- season_axis(cube)
  if (length(ax$window) != 2 || !all(is.finite(c(ax$start_doy, ax$window)))) return(0L)
  start_month <- kinos_start_month(site_dir)
  d <- as.Date("2001-01-01") + ax$start_doy + ax$window[1] - 2
  as.integer(format(d, "%Y")) - 2001L + as.integer(start_month > 1 && as.integer(format(d, "%m")) >= start_month)
}

# Internal: terrain covariates for gap filling of snow (cells x 6): elevation, slope, northness, eastness,
# topographic position at 150 m and 1 km
topo_covariates <- function(dem) {
  ter <- terra::terrain(dem, v = c("slope", "aspect"), unit = "radians")
  cbind(elevation = terra::values(dem, mat = FALSE), slope = terra::values(ter$slope, mat = FALSE),
        northness = terra::values(sin(ter$slope) * cos(ter$aspect), mat = FALSE),
        eastness = terra::values(sin(ter$slope) * sin(ter$aspect), mat = FALSE),
        tpi_small = terra::values(dem - smooth_mean(dem, 150), mat = FALSE),
        tpi_large = terra::values(dem - smooth_mean(dem, 1000), mat = FALSE))
}

# Internal: spread values of the known cells of a stack (cells x layers) into the gap cells, on a grid
# coarsened by `fact` (block means of the known cells, empty blocks filled by repeated means of their
# filled neighbours, all layers at once); a gap cell takes its block's value. For yearly snow anomalies,
# which are smooth in space.
spread_stack <- function(A, nr, nc, known, gap, fact = NULL) {
  A <- as.matrix(A)
  if (is.null(fact)) fact <- max(1L, ceiling(max(nr, nc) / 150))
  rr <- (seq_len(nr * nc) - 1L) %/% nc; cc <- (seq_len(nr * nc) - 1L) %% nc
  br <- rr %/% fact; bc <- cc %/% fact
  nbr <- max(br) + 1L; nbc <- max(bc) + 1L
  blk <- br * nbc + bc + 1L
  nb <- nbr * nbc
  B <- matrix(NA_real_, nb, ncol(A))
  for (j in seq_len(ncol(A))) {
    ok <- known & is.finite(A[, j])
    if (!any(ok)) next
    s <- rowsum(A[ok, j], blk[ok]); m <- rowsum(rep(1, sum(ok)), blk[ok])
    B[as.integer(rownames(s)), j] <- s / m
  }
  need <- unique(blk[gap])
  rb <- (seq_len(nb) - 1L) %/% nbc; cb <- (seq_len(nb) - 1L) %% nbc
  nbrs <- lapply(list(c(-1, -1), c(-1, 0), c(-1, 1), c(0, -1), c(0, 1), c(1, -1), c(1, 0), c(1, 1)), function(d) {
    r2 <- rb + d[1]; c2 <- cb + d[2]
    ifelse(r2 >= 0 & r2 < nbr & c2 >= 0 & c2 < nbc, r2 * nbc + c2 + 1L, NA_integer_)
  })
  for (it in seq_len(nbr + nbc)) {
    todo <- need[rowSums(is.na(B[need, , drop = FALSE])) > 0]
    if (!length(todo)) break
    S <- matrix(0, length(todo), ncol(B)); N <- S
    for (ix in nbrs) {
      v <- B[ix[todo], , drop = FALSE]
      ok <- !is.na(v)
      S[ok] <- S[ok] + v[ok]; N[ok] <- N[ok] + 1
    }
    cur <- B[todo, , drop = FALSE]
    fill <- is.na(cur) & N > 0
    if (!any(fill)) break
    cur[fill] <- S[fill] / N[fill]
    B[todo, ] <- cur
  }
  out <- A
  out[gap, ] <- B[blk[gap], , drop = FALSE]
  out
}

# Internal: fill gaps of a surface on land: a regression on terrain covariates (natural splines of each),
# fitted where the surface is known, plus the residuals of the known cells spread into the gaps by
# repeated focal means (nearby open ground decides the local level). v: values (cells); X: covariates
# (cells x k); land: cells to fill. Returns v with the gaps filled.
impute_surface <- function(v, X, nr, nc, land, df = 3, max_iter = 200) {
  # covariates undefined at the image edge (slope, topographic position): the column median, so that
  # edge pixels are filled too (mostly by their neighbours' residuals)
  X <- as.matrix(X)
  for (j in seq_len(ncol(X))) {
    bad <- !is.finite(X[, j])
    if (any(bad) && any(!bad)) X[bad, j] <- stats::median(X[!bad, j])
  }
  known <- is.finite(v) & stats::complete.cases(X)
  gap <- land & !is.finite(v) & stats::complete.cases(X)
  if (!any(gap) || sum(known) < 50) return(v)
  Xs <- as.data.frame(X); names(Xs) <- paste0("x", seq_len(ncol(Xs)))
  ok_cols <- vapply(Xs, function(z) stats::sd(z[known]) > 0, TRUE)
  Xs <- Xs[, ok_cols, drop = FALSE]
  form <- stats::as.formula(paste("v ~", paste0("splines::ns(", names(Xs), ", ", df, ")", collapse = " + ")))
  smp <- which(known); if (length(smp) > 50000) smp <- sample(smp, 50000)
  fit <- stats::lm(form, data = cbind(v = v[smp], Xs[smp, , drop = FALSE]))
  pr <- rep(NA_real_, length(v))
  idx <- which(known | gap)
  pr[idx] <- stats::predict(fit, newdata = Xs[idx, , drop = FALSE])
  res <- ifelse(known, v - pr, NA)
  # spread the residuals into the gaps: mean of the known 3 x 3 neighbours, repeated (rings grow inwards)
  R <- matrix(res, nr, nc, byrow = TRUE)
  todo <- matrix(gap, nr, nc, byrow = TRUE)
  it <- 0
  while (any(todo & is.na(R)) && it < max_iter) {
    it <- it + 1
    S <- matrix(0, nr, nc); N <- matrix(0, nr, nc)
    for (dr in -1:1) for (dc in -1:1) {
      if (dr == 0 && dc == 0) next
      rs <- max(1, 1 + dr):min(nr, nr + dr); cs <- max(1, 1 + dc):min(nc, nc + dc)
      sh <- R[rs - dr, cs - dc, drop = FALSE]
      ok <- !is.na(sh)
      S[rs, cs][ok] <- S[rs, cs][ok] + sh[ok]; N[rs, cs][ok] <- N[rs, cs][ok] + 1
    }
    newv <- todo & is.na(R) & N > 0
    R[newv] <- S[newv] / N[newv]
  }
  r_fill <- as.vector(t(R))
  out <- v
  out[gap] <- pr[gap] + ifelse(is.na(r_fill[gap]), 0, r_fill[gap])
  out
}

# Internal: depression filling (Planchon & Darboux 2002) with a small gradient across flats, vectorised
# over the grid: W = max(z, min(W, min over the 8 neighbours of W + eps)), from W = z on the edge (and next
# to NA cells, where water leaves) and W = Inf inside, until nothing changes. Every cell then drains to
# the edge.
fill_depressions <- function(dem, eps = 1e-3, max_iter = 5000) {
  nr <- terra::nrow(dem); nc <- terra::ncol(dem)
  Z <- matrix(terra::values(dem, mat = FALSE), nr, nc, byrow = TRUE)
  na <- is.na(Z)
  W <- matrix(Inf, nr, nc)
  edge <- row(Z) == 1 | row(Z) == nr | col(Z) == 1 | col(Z) == nc
  nbna <- matrix(FALSE, nr, nc)
  for (dr in -1:1) for (dc in -1:1) {
    rs <- max(1, 1 + dr):min(nr, nr + dr); cs <- max(1, 1 + dc):min(nc, nc + dc)
    nbna[rs, cs] <- nbna[rs, cs] | na[rs - dr, cs - dc]
  }
  out <- (edge | nbna) & !na
  W[out] <- Z[out]
  W[na] <- NA
  for (it in seq_len(max_iter)) {
    M <- matrix(Inf, nr, nc)
    for (dr in -1:1) for (dc in -1:1) {
      if (dr == 0 && dc == 0) next
      rs <- max(1, 1 + dr):min(nr, nr + dr); cs <- max(1, 1 + dc):min(nc, nc + dc)
      sh <- W[rs - dr, cs - dc, drop = FALSE]
      sh[is.na(sh)] <- Inf
      M[rs, cs] <- pmin(M[rs, cs], sh + eps * sqrt(dr^2 + dc^2))
    }
    Wn <- pmax(Z, pmin(W, M))
    Wn[na] <- NA
    if (isTRUE(all.equal(Wn, W, tolerance = 0)) || identical(Wn, W)) break
    W <- Wn
  }
  terra::rast(dem, vals = as.vector(t(W)))
}

# Internal: kinos' snow trend map of the longest period (<site>/kinos/results/maps/trends_<y1>_<y2>.tif)
kinos_trend_file <- function(site_dir) {
  f <- list.files(file.path(site_dir, "kinos", "results", "maps"), pattern = "^trends_[0-9]{4}_[0-9]{4}\\.tif$",
                  full.names = TRUE)
  if (!length(f)) return(NULL)
  y <- regmatches(basename(f), regexpr("[0-9]{4}_[0-9]{4}", basename(f)))
  len <- vapply(strsplit(y, "_"), function(p) diff(as.numeric(p)), numeric(1))
  f[which.max(len)]
}

# Internal: mean within a circle of radius r_m (m), on a coarser grid where the window would be large
smooth_mean <- function(r, r_m) {
  res <- terra::res(r)[1]
  r_m <- min(r_m, 0.5 * res * min(terra::nrow(r), terra::ncol(r)))     # a site smaller than the window
  fact <- max(1L, floor(r_m / (4 * res)))
  a <- if (fact > 1) terra::aggregate(r, fact, mean, na.rm = TRUE) else r
  w <- terra::focalMat(a, r_m, type = "circle")
  w[w > 0] <- 1
  s <- terra::focal(a, w, fun = "mean", na.rm = TRUE)
  if (fact > 1) s <- terra::resample(s, r, method = "bilinear")
  s
}

# Internal: D8 flow accumulation (number of upslope cells incl. the cell itself); pits and flats end paths
d8_accumulation <- function(dem) {
  nr <- terra::nrow(dem); nc <- terra::ncol(dem)
  z <- terra::values(dem, mat = FALSE)
  n <- length(z)
  ok <- which(is.finite(z))
  # steepest downslope neighbour of every cell (distance-weighted drop)
  rr <- (seq_len(n) - 1L) %/% nc + 1L; cc <- (seq_len(n) - 1L) %% nc + 1L
  best <- rep(NA_integer_, n); bdrop <- rep(0, n)
  for (dr in -1:1) for (dc in -1:1) {
    if (dr == 0 && dc == 0) next
    r2 <- rr + dr; c2 <- cc + dc
    inside <- r2 >= 1 & r2 <= nr & c2 >= 1 & c2 <= nc
    j <- ifelse(inside, (r2 - 1L) * nc + c2, NA_integer_)
    drop <- (z - z[j]) / sqrt(dr^2 + dc^2)
    better <- !is.na(drop) & drop > bdrop
    best[better] <- j[better]; bdrop[better] <- drop[better]
  }
  acc <- rep(1, n)
  ord <- ok[order(z[ok], decreasing = TRUE)]
  to <- best[ord]
  for (i in seq_along(ord)) {
    t <- to[i]
    if (!is.na(t)) acc[t] <- acc[t] + acc[ord[i]]
  }
  acc[!is.finite(z)] <- NA
  terra::rast(dem, vals = acc)
}

# Internal: clear-sky direct beam on the slope relative to flat ground, summed over the season window
# (every 7th day, every 30 min of daylight), without cast shadows
solar_index <- function(cube, slope, aspect) {
  e <- cube$meta$extent
  ctr <- terra::project(terra::vect(cbind(mean(e[1:2]), mean(e[3:4])), crs = cube$meta$crs), "EPSG:4326")
  lat <- terra::geom(ctr)[1, "y"] * pi / 180
  doys <- season_window_doys(cube)
  s <- terra::values(slope, mat = FALSE); a <- terra::values(aspect, mat = FALSE)
  num <- numeric(length(s)); den <- 0
  days <- if (doys[2] >= doys[1]) seq(doys[1], doys[2], by = 7) else
    ((seq(doys[1], doys[2] + 365, by = 7) - 1) %% 365) + 1
  for (d in days) {
    decl <- 23.44 * pi / 180 * sin(2 * pi * (284 + d) / 365)
    for (h in seq(-11.75, 11.75, by = 0.5)) {
      ha <- h * 15 * pi / 180
      sin_el <- sin(lat) * sin(decl) + cos(lat) * cos(decl) * cos(ha)
      if (sin_el <= 0.05) next
      el <- asin(sin_el)
      az <- atan2(-cos(decl) * sin(ha), cos(lat) * sin(decl) - sin(lat) * cos(decl) * cos(ha))
      az <- (az + 2 * pi) %% (2 * pi)
      cosi <- pmax(0, sin_el * cos(s) + cos(el) * sin(s) * cos(az - a))
      tr <- 0.75^(1 / sin_el)                          # clear-sky transmittance by air mass
      num <- num + tr * cosi; den <- den + tr * sin_el
    }
  }
  terra::rast(slope, vals = ifelse(is.finite(s), num / den, NA))
}

# Internal: the season window of the site as days of the year (priors), else June-August; may wrap
# over the year's end (then the second day is smaller)
season_window_doys <- function(cube) {
  pf <- file.path(cube$dir, "priors.rds")
  if (file.exists(pf)) {
    ax <- readRDS(pf)$axis
    if (!is.null(ax$window) && all(is.finite(ax$window))) return(round(season_doy(ax$window, ax$start_doy)))
  }
  c(152, 243)
}

#' Change of snow-cover duration over a period, from kinos' yearly maps
#'
#' The least-squares trend (days per decade) of kinos' snow-cover duration (`scd`, the expected number of
#' snow-covered days in a hydrological year; `kinos/results/maps/scd_annual.tif`) over the given years, so
#' that it describes the same period as a greenness trend. Each season-year is matched with the hydrological year in
#' which its growing season starts, i.e. with the snow before it (the two have the same number in the north;
#' south of the equator kinos' number, the year it ends in, is one higher). Computed from the
#' yearly maps rather than taken from kinos' trend maps: those cover fixed periods, and kinos leaves the
#' melt-out trend out where the snow does not form or melt every year, whereas a year without snow is simply
#' few snow days here, so every pixel kinos mapped has a change. Pixels kinos did not map (forests; water,
#' built-up land and fields are masked anyway) are filled like the mean snow-cover duration of
#' [site_predictors()]: a regression on the terrain plus the residuals of the nearby open ground.
#'
#' @param cube A cube (or its directory).
#' @param years First and last year of the period (season-years of the greenness trend).
#' @param min_cover Smallest share of the period's years that kinos' maps (and each pixel) must have.
#' @return A SpatRaster with `snow_scd_change` (days per decade) and `snow_change_imputed` (1 where filled),
#'   attribute `years` (the years used), or NULL without kinos' maps or with too few of the period's years.
#'   Also written to `results/snow_scd_change_<first>_<last>.tif`.
#' @examples
#' \dontrun{
#' # kinos must have been run in the same site folder (results/maps/scd_annual.tif)
#' sc <- snow_scd_change(cube, c(1999, 2026))
#' }
#' @export
snow_scd_change <- function(cube, years, min_cover = 0.8) {
  cube <- open_cube(cube)
  site_dir <- file.path(cube$meta$base_dir, cube$meta$site_name)
  f <- file.path(site_dir, "kinos", "results", "maps", "scd_annual.tif")
  if (!file.exists(f) || length(years) != 2 || any(!is.finite(years))) return(NULL)
  want <- seq(as.integer(years[1]), as.integer(years[2]))
  shift <- kinos_year_shift(cube, site_dir)                     # kinos' year number minus ruska's
  out_f <- out_path_peek(cube, sprintf("snow_scd_change_%d_%d.tif", years[1], years[2]))
  srcs <- c(f, site_dem(cube), ruska_file(cube, "water.tif"))
  srcs <- srcs[!is.na(srcs) & file.exists(srcs)]
  r <- terra::rast(f)
  use <- intersect(want, suppressWarnings(as.integer(names(r))) - shift)
  if (length(use) < max(5, min_cover * length(want))) {
    message(sprintf("kinos snow maps cover %d of the %d years %d-%d: no snow-cover change", length(use),
                    length(want), years[1], years[2]))
    return(NULL)
  }
  if (file.exists(out_f) && all(file.mtime(srcs) <= file.mtime(out_f))) {
    out <- terra::rast(out_f)
    attr(out, "years") <- range(use)
    return(out)
  }
  tmpl <- terra::rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
  M <- terra::values(on_grid(r[[as.character(use + shift)]], tmpl, method = "bilinear"))
  # least-squares slope per pixel over its own years (days per decade)
  ok <- is.finite(M)
  M[!ok] <- 0
  tt <- matrix(use - mean(use), nrow(M), length(use), byrow = TRUE) * ok
  n <- rowSums(ok); st <- rowSums(tt); sy <- rowSums(M)
  sty <- rowSums(tt * M); stt <- rowSums(tt * tt)
  den <- n * stt - st^2
  v <- ifelse(n >= min_cover * length(use) & den > 0, 10 * (n * sty - st * sy) / den, NA)
  # land: not masked (water, shores, built-up, fields), with a DEM value
  masked <- read_water_mask(cube, 1, cube$meta$nrow)
  if (is.null(masked)) masked <- rep(FALSE, length(v))
  dem_f <- site_dem(cube)
  topo <- NULL
  if (!is.null(dem_f)) {
    dem <- on_grid(terra::rast(dem_f)[[1]], tmpl, method = "bilinear")
    topo <- topo_covariates(dem)
  }
  land <- !masked
  if (!is.null(topo)) land <- land & is.finite(topo[, 1])
  gap <- land & !is.finite(v)
  if (any(gap) && !is.null(topo)) v <- impute_surface(v, topo, terra::nrow(tmpl), terra::ncol(tmpl), land)
  out <- c(terra::rast(tmpl, vals = ifelse(land, v, NA)), terra::rast(tmpl, vals = ifelse(land, as.numeric(gap), NA)))
  names(out) <- c("snow_scd_change", "snow_change_imputed")
  of <- out_path(cube, basename(out_f))
  terra::writeRaster(out, of, overwrite = TRUE, gdal = result_gdal())
  out <- terra::rast(of)
  attr(out, "years") <- range(use)
  message(sprintf("Snow-cover change %d-%d (%d years): median %.1f days per decade; %d land pixels filled",
                  min(use), max(use), length(use), stats::median(v[land], na.rm = TRUE), sum(gap)))
  out
}
