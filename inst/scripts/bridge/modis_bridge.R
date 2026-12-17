# modis_bridge.R: Landsat sensor offsets of a site through MODIS as a transfer standard.
#
# Each Landsat scene of a ruska cube is compared with MODIS of the same day (modis_extract.R): Landsat kept
# 30 m pixels (screening codes) are averaged as reflectance over each 500 m MODIS cell they cover (cells
# at least `min_cover` covered by kept pixels), and the index of the averaged reflectance is compared with the
# index of MODIS. Per scene the median difference over cells is one observation of "sensor - MODIS"; the
# difference of two sensors' means is their offset, with the scene as the unit of replication. The common
# MODIS terms (its own bandpass, its NBAR geometry, the season position of a 16-day NBAR) cancel between the
# sensors as long as they are the same in both eras; MODIS's own stability over 2000-2026 is checked by the
# trend of "sensor - MODIS" within each era.
#
# Usage (where the cube is):
#   source("modis_bridge.R")
#   bt <- bridge_table(cube_dir, "Svalbard_sub_modis.rds")          # long table, one row per scene x MODIS cell
#   bo <- bridge_offsets(bt)                                         # offsets vs OLI, era drifts, by level
#   bridge_compare(bo, cube_dir)                                     # against the cube's sensors.rds

suppressPackageStartupMessages({
  library(terra)
})

# NDVI-type indices from reflectance columns
bridge_index <- function(red, nir, swir1 = NULL, v = "ndvi") {
  switch(v,
         ndvi = (nir - red) / (nir + red),
         nirv = nir * (nir - red) / (nir + red),
         ndmi = (nir - swir1) / (nir + swir1))
}

bridge_table <- function(cube, modis, product = "nbar", kept = 1L, min_cover = 0.9, rows_per_block = 15,
                         quality_max = 1L, start = as.Date("2000-02-24")) {
  cube <- ruska::open_cube(cube)
  if (is.character(modis)) modis <- readRDS(modis)
  P <- modis[[product]]
  if (is.null(P)) stop("No ", product, " in the MODIS file")
  g <- modis$grid
  tg <- rast(ext(g$ext), nrows = g$nrow, ncols = g$ncol, crs = g$crs)
  tmpl <- rast(file.path(cube$dir, "B04.tif"), lyrs = 1)
  xy <- xyFromCell(tmpl, seq_len(ncell(tmpl)))
  xs <- project(xy, from = crs(tmpl), to = g$crs)
  mcell <- cellFromXY(tg, xs)
  foot <- tabulate(mcell, ncell(tg))
  full <- stats::quantile(foot[foot > 0], 0.9)          # interior footprint (30 m pixels per MODIS cell)
  sc <- cube$scenes
  cls <- ruska:::sensor_class(sc)
  if (product == "nbar") {
    key <- format(as.Date(sc$date))
    use <- which(key %in% P$keys & as.Date(sc$date) >= start)
    pk <- match(key[use], P$keys)
  } else stop("product 'daily' is not handled yet")
  if (!length(use)) stop("No Landsat scene on a MODIS date")
  bands <- c("B02", "B03", "B04", "B08", "B11")
  nm <- ncell(tg)
  S <- lapply(bands, function(b) matrix(0, nm, length(use)))
  names(S) <- bands
  N <- matrix(0, nm, length(use))
  nr <- cube$meta$nrow
  for (r0 in seq(1, nr, by = rows_per_block)) {
    n <- min(rows_per_block, nr - r0 + 1)
    blk <- ruska::read_cube(cube, row = r0, nrows = n, bands = bands, qa = FALSE)
    codes <- ruska::read_screen(cube, row = r0, nrows = n)[, use, drop = FALSE]
    mc <- mcell[blk$cells]
    for (j in seq_along(use)) {
      k <- which(codes[, j] %in% kept & !is.na(mc))
      if (!length(k)) next
      cnt <- tabulate(mc[k], nm)
      N[, j] <- N[, j] + cnt
      for (b in bands) {
        s <- rowsum(blk$refl[[b]][k, use[j]], mc[k], reorder = FALSE)
        ii <- as.integer(rownames(s))
        S[[b]][ii, j] <- S[[b]][ii, j] + s[, 1]
      }
    }
  }
  cover <- N / full
  ok <- which(cover >= min_cover & foot >= 0.95 * full, arr.ind = TRUE)
  if (!nrow(ok)) stop("No MODIS cell covered by kept Landsat pixels")
  L <- vapply(bands, function(b) S[[b]][ok] / N[ok], numeric(nrow(ok)))
  if (!is.matrix(L)) L <- matrix(L, nrow = 1, dimnames = list(NULL, bands))
  vals <- P$values
  lay <- dimnames(vals)[[3]]
  mget <- function(nm) {
    if (!nm %in% lay) return(rep(NA_real_, nrow(ok)))
    vals[cbind(pk[ok[, 2]], ok[, 1], match(nm, lay))]
  }
  refl <- function(nm) { v <- mget(nm); v[v == 32767 | v < -100] <- NA; v / 10000 }
  q <- pmax(mget("q_red"), mget("q_nir"))
  out <- data.frame(scene = use[ok[, 2]], date = as.Date(sc$date[use[ok[, 2]]]), year = sc$year[use[ok[, 2]]],
                    doy = sc$doy[use[ok[, 2]]], sensor = cls[use[ok[, 2]]], satid = sc$satid[use[ok[, 2]]],
                    sun = sc$sun_elevation[use[ok[, 2]]], mcell = ok[, 1], cover = cover[ok],
                    l_blue = L[, "B02"], l_green = L[, "B03"], l_red = L[, "B04"], l_nir = L[, "B08"], l_swir1 = L[, "B11"],
                    m_blue = refl("nbar_blue"), m_green = refl("nbar_green"), m_red = refl("nbar_red"),
                    m_nir = refl("nbar_nir"), m_swir1 = refl("nbar_swir1"), q = q)
  out <- out[is.finite(out$m_red) & is.finite(out$m_nir) & !is.na(out$q) & out$q <= quality_max, ]
  # snow-free, cloud-free MODIS (NBAR mixes 16 days: snow in it shows as NDSI > 0)
  ndsi_m <- (out$m_green - out$m_swir1) / (out$m_green + out$m_swir1)
  out <- out[is.finite(ndsi_m) & ndsi_m < 0 & out$m_blue < 0.15, ]
  ax <- ruska:::season_axis(cube)
  s <- ax$s[out$scene]
  out$s <- s
  out$wpos <- (s - ax$window[1]) / diff(ax$window)
  attr(out, "site") <- cube$meta$site_name
  out
}

# robust location and SE (biweight; scenes are the units)
bw_mean <- function(x, c = 6, iter = 10) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) return(c(est = if (n) mean(x) else NA, se = NA, n = n))
  m <- stats::median(x)
  s <- stats::mad(x)
  if (s == 0) s <- stats::sd(x)
  for (i in seq_len(iter)) {
    u <- (x - m) / (c * s)
    w <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    m <- sum(w * x) / sum(w)
  }
  u <- (x - m) / (9 * stats::mad(x))
  a <- abs(u) < 1
  bv <- n * sum(((x - m)^2 * (1 - u^2)^4)[a]) / (sum(((1 - u^2) * (1 - 5 * u^2))[a]))^2
  c(est = m, se = sqrt(bv / n), n = n)
}

bridge_offsets <- function(bt, vars = c("ndvi", "nirv", "ndmi"), ref = "OLI", window = c(0.15, 0.85),
                           min_cells = 5, level_bins = c(0, 0.3, 0.45, 0.6, 1)) {
  bt <- bt[bt$wpos >= window[1] & bt$wpos <= window[2], ]
  out <- list()
  for (v in vars) {
    dl <- bridge_index(bt$l_red, bt$l_nir, bt$l_swir1, v)
    dm <- bridge_index(bt$m_red, bt$m_nir, bt$m_swir1, v)
    lev <- bridge_index(bt$m_red, bt$m_nir, v = "ndvi")
    d <- data.frame(scene = bt$scene, sensor = bt$sensor, year = bt$year, wpos = bt$wpos, d = dl - dm, lev = lev)
    d <- d[is.finite(d$d), ]
    # season position: a common smooth (sensors share it); residual per scene
    f <- stats::lm(d ~ poly(wpos, 2), d[d$sensor == ref, ])
    d$r <- d$d - stats::predict(f, d)
    ps <- stats::aggregate(cbind(r, lev, year) ~ scene + sensor, d, stats::median)
    ps$n <- stats::aggregate(r ~ scene + sensor, d, length)$r
    ps <- ps[ps$n >= min_cells, ]
    m_ref <- bw_mean(ps$r[ps$sensor == ref])
    for (s in sort(unique(ps$sensor))) {
      x <- ps[ps$sensor == s, ]
      m <- bw_mean(x$r)
      drift <- if (length(unique(x$year)) >= 4) {
        co <- summary(stats::lm(r ~ I((year - 2010) / 10), x))$coef
        co[2, 1:2]
      } else c(NA, NA)
      # by level class of the MODIS cell (per scene medians within the class)
      lv <- cut(d$lev[d$sensor == s], level_bins)
      bl <- tapply(seq_along(lv), lv, function(ix) {
        z <- d[d$sensor == s, ][ix, ]
        pz <- stats::aggregate(r ~ scene, z, stats::median)
        bw_mean(pz$r)[["est"]]
      })
      out[[length(out) + 1]] <- data.frame(var = v, sensor = s, n_scenes = m[["n"]], years = paste(range(x$year), collapse = "-"),
        minus_modis = m[["est"]], se = m[["se"]], offset = m[["est"]] - m_ref[["est"]],
        offset_se = sqrt(m[["se"]]^2 + m_ref[["se"]]^2), drift = drift[1], drift_se = drift[2],
        level = stats::median(x$lev), t(stats::setNames(as.numeric(bl) - m_ref[["est"]], paste0("lv_", levels(lv)))),
        check.names = FALSE)
    }
  }
  do.call(rbind, out)
}

# the cube's harmonisation at the bridge's cells and scenes, averaged per sensor (offset function, low-sun
# term and level), against the bridge offsets
bridge_compare <- function(bo, cube, bt) {
  cube <- ruska::open_cube(cube)
  so <- ruska:::sensor_table(cube)
  res <- list()
  for (v in unique(bo$var)) {
    cc <- so$coef[so$coef$var == v, ]
    for (s in intersect(bo$sensor[bo$var == v], cc$sensor)) {
      r <- cc[cc$sensor == s, ][1, ]
      z <- bt[bt$sensor == s, ]
      lv <- pmin(pmax(bridge_index(z$m_red, z$m_nir), 0), 0.9) - 0.5
      p <- r$offset + r$slope * lv + (if (is.finite(r$curv)) r$curv else 0) * lv^2 +
        (if (!is.null(r$lowsun) && is.finite(r$lowsun)) r$lowsun * pmax(0, 30 - z$sun) / 10 else 0)
      res[[length(res) + 1]] <- data.frame(var = v, sensor = s, harmonisation = mean(p),
                                           source = if (is.null(r$offset_source)) NA else r$offset_source,
                                           bridge = bo$offset[bo$var == v & bo$sensor == s],
                                           bridge_se = bo$offset_se[bo$var == v & bo$sensor == s])
    }
  }
  out <- do.call(rbind, res)
  out$z <- (out$bridge - out$harmonisation) / out$bridge_se
  out
}

# MODIS-only series of the site: NBAR NDVI (or another index) per date, median over the site's cells (cells
# whose 30 m footprint lies inside the cube; quality <= quality_max, snow-free), averaged per season-year over
# the part `season` of the cube's season window. An independent check of the harmonised Landsat level trend
# over 2000-2026 (MODIS needs no sensor harmonisation; its own stability is about 1 % over the mission).
modis_series <- function(modis, cube, v = "ndvi", season = c(1, 2) / 3, quality_max = 1L) {
  cube <- ruska::open_cube(cube)
  if (is.character(modis)) modis <- readRDS(modis)
  P <- modis$nbar
  g <- modis$grid
  tg <- rast(ext(g$ext), nrows = g$nrow, ncols = g$ncol, crs = g$crs)
  tmpl <- rast(file.path(cube$dir, "B04.tif"), lyrs = 1)
  xs <- project(xyFromCell(tmpl, seq_len(ncell(tmpl))), from = crs(tmpl), to = g$crs)
  foot <- tabulate(cellFromXY(tg, xs), ncell(tg))
  inside <- which(foot >= 0.95 * stats::quantile(foot[foot > 0], 0.9))
  lay <- dimnames(P$values)[[3]]
  gv <- function(nm) { x <- P$values[, inside, match(nm, lay), drop = FALSE][, , 1]; x[x == 32767] <- NA; x / 10000 }
  red <- gv("nbar_red"); nir <- gv("nbar_nir"); sw <- gv("nbar_swir1"); gr <- gv("nbar_green")
  q <- pmax(P$values[, inside, match("q_red", lay)], P$values[, inside, match("q_nir", lay)])
  x <- bridge_index(red, nir, sw, v)
  ndsi <- (gr - sw) / (gr + sw)
  x[!(q <= quality_max) | !(ndsi < 0)] <- NA
  d <- as.Date(P$keys)
  ax <- ruska:::season_axis(cube)
  shifted <- d - (ax$start_doy - 1)
  s <- as.integer(format(shifted, "%j"))
  sy <- as.integer(format(shifted, "%Y"))
  lim <- ax$window[1] + diff(ax$window) * season
  k <- s >= lim[1] & s <= lim[2]
  per_date <- data.frame(date = d, season_year = sy, s = s, value = apply(x, 1, stats::median, na.rm = TRUE),
                         n = rowSums(is.finite(x)))[k, ]
  per_date <- per_date[per_date$n >= 0.5 * length(inside), ]
  yr <- stats::aggregate(value ~ season_year, per_date, mean)
  yr$n_dates <- stats::aggregate(value ~ season_year, per_date, length)$value
  f <- summary(stats::lm(value ~ I((season_year - 2010) / 10), yr))$coef
  list(dates = per_date, years = yr, trend = f[2, 1], trend_se = f[2, 2], cells = length(inside))
}
