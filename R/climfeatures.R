# Climate features per pixel and season-year, in windows placed by each pixel's own phenology.

#' Climate features of every pixel and season-year
#'
#' Builds a small, fixed set of climate variables per pixel and season-year from kinos' daily weather and
#' snow maps ([read_kinos()]). Every window is placed by the pixel's own phenology (its typical green-up,
#' peak and senescence days from [fit_pixels()] or [fit_trends()], and its own snow disappearance that
#' year), so a snowbed's "spring" is the snowbed's spring and the variables mean the same at every pixel
#' and in every landscape. The weather is one landscape series (a few ERA5-Land cells); temperature is
#' moved to each pixel's elevation with kinos' lapse rate, which matters only for the threshold
#' variables (thaw, rain, frost). Year-to-year variation is therefore shared by all pixels except through
#' snow and the phenology windows.
#'
#' | Feature | Window | Unit |
#' |---|---|---|
#' | `melt` | snow disappearance (kinos), as a day of the season-year | day |
#' | `t_spring` | mean air temperature over the 30 days after melt-out | degC |
#' | `frost` | freezing degree days from 7 days after melt-out to the typical peak | degC d |
#' | `t_summer` | mean air temperature from the typical green-up to the typical senescence day | degC |
#' | `vpd_summer` | mean vapour pressure deficit over the same window | kPa |
#' | `p_summer` | precipitation over the same window | mm |
#' | `sw_summer` | mean shortwave radiation from the typical green-up to the peak | W m-2 |
#' | `t_autumn` | mean air temperature within 20 days of the typical senescence day | degC |
#' | `winter_thaw` | thawing degree days in the preceding winter (30 days after the previous typical senescence to melt-out) | degC d |
#' | `winter_rain` | precipitation at above 0.5 degC in the same winter | mm |
#' | `t_summer_prev` | `t_summer` of the previous season-year | degC |
#'
#' kinos leaves forests out of its snow maps; [read_kinos()] fills them from the terrain and the nearby open
#' ground (`imputed` in the result marks those pixels), so their melt-out is an estimate of the open ground's
#' around them. Where kinos still has no melt-out for a pixel-year (water, a snow-free year), the pixel's
#' median melt-out over the years is used for the windows and `melt` is NA.
#'
#' @param cube A cube (or its directory) after [fit_pixels()].
#' @param kinos The result of [read_kinos()] (read when NULL).
#' @param var Index whose typical phenology places the windows (default NDVI).
#' @param cells Cells (pixel numbers of the cube grid) to compute; default all.
#' @param years Season-years; default those of the season axis.
#' @param bin Temperature offset bins (degC) for the threshold features.
#' @return A list: `X` (array cells x years x features), `cells`, `years`, `features` (a data frame of the
#'   features with their windows and units), `typical` (up, peak, down days), `imputed` (logical per cell: snow
#'   filled by [read_kinos()]).
#' @examples
#' \dontrun{
#' fit_pixels(cube, n_draws = 10)
#' cf <- climate_features(cube)
#' apply(cf$X, 3, mean, na.rm = TRUE)
#' }
#' @export
climate_features <- function(cube, kinos = NULL, var = "ndvi", cells = NULL, years = NULL, bin = 0.25) {
  cube <- open_cube(cube)
  if (is.null(kinos)) kinos <- read_kinos(cube)
  axis <- season_axis(cube)
  if (is.null(years)) years <- axis$years
  mf <- ruska_file(cube, paste0("metrics_", var, ".tif"))
  if (!file.exists(mf)) stop("metrics_", var, ".tif not found: run fit_pixels() first")
  mr <- terra::rast(mf)
  if (is.null(cells)) cells <- seq_len(terra::ncell(mr))
  typ <- terra::values(mr[[paste0("typical_", c("up_doy", "peak_doy", "down_doy"))]])[cells, , drop = FALSE]
  n <- length(cells); ny <- length(years)
  sday <- function(doy) ((doy - axis$start_doy) %% 365) + 1
  up <- sday(typ[, 1]); pk <- sday(typ[, 2]); dn <- sday(typ[, 3])
  # pixels without a typical phenology (static, water): the landscape's median windows
  for (z in list("up", "pk", "dn")) {
    v <- get(z); v[!is.finite(v)] <- stats::median(v, na.rm = TRUE); assign(z, v)
  }
  if (all(!is.finite(up))) stop("no typical phenology in metrics_", var, ".tif")
  s0 <- as.numeric(as.Date(sprintf("%d-01-01", years))) + axis$start_doy - 1   # day 1 of each season-year

  W <- kinos$daily
  d0 <- as.numeric(W$date[1]); nd <- nrow(W)
  idx <- function(day) pmin(pmax(round(day - d0) + 1, 1), nd)
  inside <- function(day) day >= d0 & day <= d0 + nd - 1
  cs <- function(x) c(0, cumsum(x))
  wmean <- function(C, a, b) { a <- idx(a); b <- idx(b); b <- pmax(b, a); (C[b + 1] - C[a]) / (b - a + 1) }
  wsum <- function(C, a, b) { a <- idx(a); b <- idx(b); b <- pmax(b, a); C[b + 1] - C[a] }
  CT <- cs(W$T); CP <- cs(W$P)
  CV <- if (!is.null(W$VPD)) cs(W$VPD) else NULL
  CS <- if (!is.null(W$SW)) cs(W$SW) else NULL

  # melt-out per cell and season-year (dates as numbers), from kinos' hydrological years
  melt <- matrix(NA_real_, n, ny)
  if (!is.null(kinos$snow$sdd)) {
    S <- kinos$snow$sdd[cells, , drop = FALSE]
    for (j in seq_len(ncol(S))) {
      dt <- S[, j]
      sy <- as.integer(format(as.Date(dt - (axis$start_doy - 1), origin = "1970-01-01"), "%Y"))
      k <- match(sy, years)
      ok <- !is.na(k) & !is.na(dt)
      melt[cbind(which(ok), k[ok])] <- dt[ok]
    }
  }
  meltday <- melt - rep(s0, each = n) + 1                      # day of the season-year
  med <- apply(meltday, 1, stats::median, na.rm = TRUE)
  med[!is.finite(med)] <- pmax(1, up[!is.finite(med)] - 20)
  mday <- ifelse(is.na(meltday), med, meltday)
  mabs <- mday + rep(s0, each = n) - 1                           # melt-out (or its median) as a date

  delta <- kinos$lapse_rate * (kinos$elev[cells] - kinos$z_ref)
  delta[!is.finite(delta)] <- 0

  feats <- c("melt", "t_spring", "frost", "t_summer", "vpd_summer", "p_summer", "sw_summer", "t_autumn",
             "winter_thaw", "winter_rain", "t_summer_prev")
  X <- array(NA_real_, c(n, ny, length(feats)), dimnames = list(NULL, years, feats))
  upd <- function(j) s0[j] + up - 1; pkd <- function(j) s0[j] + pk - 1; dnd <- function(j) s0[j] + dn - 1
  for (j in seq_len(ny)) {
    X[, j, "melt"] <- meltday[, j]
    X[, j, "t_spring"] <- wmean(CT, mabs[, j], mabs[, j] + 29) + delta
    X[, j, "t_summer"] <- wmean(CT, upd(j), dnd(j)) + delta
    if (!is.null(CV)) X[, j, "vpd_summer"] <- wmean(CV, upd(j), dnd(j))
    X[, j, "p_summer"] <- wsum(CP, upd(j), dnd(j))
    if (!is.null(CS)) X[, j, "sw_summer"] <- wmean(CS, upd(j), pkd(j))
    X[, j, "t_autumn"] <- wmean(CT, dnd(j) - 20, dnd(j) + 20) + delta
    # windows outside the weather record
    out <- !inside(upd(j)) | !inside(dnd(j) + 20)
    X[out, j, c("t_summer", "vpd_summer", "p_summer", "sw_summer", "t_autumn")] <- NA
    X[!inside(mabs[, j]) | !inside(mabs[, j] + 29), j, "t_spring"] <- NA
  }
  # threshold features by bins of the elevation offset
  bins <- round(delta / bin) * bin
  for (b in unique(bins)) {
    ii <- which(bins == b)
    Tb <- W$T + b
    Cth <- cs(pmax(Tb, 0)); Cfr <- cs(pmax(-Tb, 0)); Crn <- cs(ifelse(Tb > 0.5, W$P, 0))
    for (j in seq_len(ny)) {
      a <- mabs[ii, j] + 7; e <- s0[j] + pk[ii] - 1
      fr <- wsum(Cfr, a, e); fr[!inside(a) | !inside(e) | e < a] <- NA
      X[ii, j, "frost"] <- pmax(fr, 0)
      ws <- (s0[j] - 365) + dn[ii] - 1 + 30                       # 30 days after the previous senescence
      we <- mabs[ii, j] - 1
      ok <- inside(ws) & inside(we) & we > ws
      X[ii, j, "winter_thaw"] <- ifelse(ok, wsum(Cth, ws, we), NA)
      X[ii, j, "winter_rain"] <- ifelse(ok, wsum(Crn, ws, we), NA)
    }
  }
  X[, -1, "t_summer_prev"] <- X[, -ny, "t_summer"]
  if (ny > 1 && years[1] - 1 >= as.integer(format(W$date[1], "%Y"))) {
    s0p <- s0[1] - 365
    a <- s0p + up - 1; e <- s0p + dn - 1
    X[, 1, "t_summer_prev"] <- ifelse(inside(a) & inside(e), wmean(CT, a, e) + delta, NA)
  }
  info <- data.frame(
    feature = feats,
    window = c("kinos snow disappearance", "30 d after melt-out", "melt-out + 7 d to typical peak",
               "typical green-up to senescence", "typical green-up to senescence", "typical green-up to senescence",
               "typical green-up to peak", "typical senescence +- 20 d",
               "previous senescence + 30 d to melt-out", "previous senescence + 30 d to melt-out",
               "previous season-year's t_summer"),
    unit = c("day", "degC", "degC d", "degC", "kPa", "mm", "W m-2", "degC", "degC d", "mm", "degC"))
  imp <- if (length(kinos$snow_imputed)) kinos$snow_imputed[cells] else rep(FALSE, length(cells))
  list(X = X, cells = cells, years = years, features = info, typical = cbind(up = up, peak = pk, down = dn),
       imputed = imp)
}
