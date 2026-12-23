#' Trend period from the amount of data
#'
#' Decides over which season-years trends can be estimated, and whether at all, from how much of the
#' landscape the kept observations cover in each season-year. A season-year counts as *observed* when its
#' kept observations in the season window add up to at least one full clear view of the landscape (the mean
#' number of kept observations per land pixel, which is also the sum over scenes of the share of the land
#' they show clear, is at least `min_views`). The period starts at the first observed season-year from which
#' every run of `window` years holds at least `min_share` observed years, and ends at the last observed
#' season-year. Early eras whose years are mostly unobserved are left out: there a few scenes, often of one
#' sensor whose offset is known only from the global prior, would decide the trend. If the period is
#' shorter than `min_years`, or holds fewer than `min_observed` observed years, no trends are estimated.
#'
#' Calibration on 11 Landsat sites (2026-12-23, `min_share` 0.3): Kilpisjarvi starts 1984, Bylot and Toolik
#' 1985, Pizol 1985, Kosciuszko 1987, Cairngorms 1988 (their full records, as before), Mt Elgon 1994,
#' Togiak 1995, Kilimanjaro 1999 (0-1 clear views a year before) and Svalbard 2000 (2 of 15 years observed
#' in 1985-1999).
#'
#' @param cube A `ruska_cube` (see [open_cube()]) or its directory; [cluster_priors()] must have run.
#' @param min_views Mean kept observations per land pixel in the season window that make a season-year
#'   observed (default 1).
#' @param min_share Share of observed years that every `window`-year run from the start must hold
#'   (default 0.3).
#' @param window Length of those runs in years (default 10).
#' @param min_years,min_observed Shortest period and fewest observed years with which trends are
#'   estimated at all (defaults 15 and 10).
#' @param priors_file The priors whose season axis is used (default priors.rds).
#' @param pixels Pixels sampled from the screening when fit_pixels()'s support.tif is missing (default 5000).
#' @return A list: `ok` (logical), `start`, `end`, `reason` (text), `years` (a data frame of season-year,
#'   `views` and `observed`) and the settings. Also written to `trend_period.csv` in the summary folder.
#' @examples
#' \dontrun{
#' # after cluster_priors() (and fit_pixels(), whose support.tif it reads if present)
#' tp <- trend_period(cube)
#' tp$start; tp$reason
#' }
#' @export
trend_period <- function(cube, min_views = 1, min_share = 0.3, window = 10, min_years = 15, min_observed = 10,
                         priors_file = "priors.rds", pixels = 5000) {
  cube <- open_cube(cube)
  pf <- file.path(cube$dir, priors_file)
  if (!file.exists(pf)) stop("Run cluster_priors() first", call. = FALSE)
  axis <- readRDS(pf)$axis
  years <- axis$years
  views <- period_views(cube, axis, pixels, newer_than = file.mtime(pf))
  all_years <- seq(min(years), max(years))
  v <- views[match(all_years, years)]
  v[is.na(v)] <- 0
  obs <- v >= min_views
  start <- NA_integer_
  for (i in which(obs)) {
    ok <- TRUE
    for (j in i:length(all_years)) {
      w <- j:(j + window - 1)
      if (max(w) > length(all_years)) break
      if (mean(obs[w]) < min_share) { ok <- FALSE; break }
    }
    if (ok) { start <- all_years[i]; break }
  }
  end <- if (any(obs)) max(all_years[obs]) else NA_integer_
  n_obs <- if (is.na(start)) 0 else sum(obs[all_years >= start & all_years <= end])
  len <- if (is.na(start)) 0 else end - start + 1
  ok <- !is.na(start) && len >= min_years && n_obs >= min_observed
  left <- if (!is.na(start) && start > min(all_years)) sum(obs[all_years < start]) else 0
  reason <- if (ok) {
    sprintf("trends over %d-%d (%d of %d season-years observed)%s", start, end, n_obs, len,
            if (start > min(all_years)) sprintf("; %d-%d left out: only %d of %d season-years observed", min(all_years),
                                                 start - 1, left, start - min(all_years)) else "")
  } else if (is.na(start)) {
    "no trends: no period in which at least 30 % of the season-years are observed"
  } else {
    sprintf("no trends: the observed period %d-%d is too short (%d years, %d observed; at least %d and %d needed)",
            start, end, len, n_obs, min_years, min_observed)
  }
  yt <- data.frame(season_year = all_years, views = round(v, 2), observed = obs,
                   in_period = ok & all_years >= start & all_years <= end)
  out <- list(ok = ok, start = if (ok) start else NA_integer_, end = if (ok) end else NA_integer_, reason = reason,
              years = yt, settings = list(min_views = min_views, min_share = min_share, window = window,
                                          min_years = min_years, min_observed = min_observed))
  write_summary_csv(cube, cbind(yt, start = out$start, end = out$end, ok = ok, reason = reason), "trend_period.csv")
  message("Trend period: ", reason)
  out
}

# Internal: mean kept observations per land pixel in the season window, per season-year of the axis: from
# fit_pixels()'s support.tif when it is newer than the priors, else from the screening of sampled rows
period_views <- function(cube, axis, pixels = 5000, newer_than = -Inf) {
  years <- axis$years
  sf <- ruska_file(cube, "support.tif")
  if (file.exists(sf) && file.mtime(sf) >= newer_than) {
    r <- terra::rast(sf)
    nm <- paste0(years, "_n")
    if (all(nm %in% names(r))) {
      m <- terra::values(r[[nm]], mat = TRUE)
      land <- rowSums(!is.na(m)) > 0
      m[is.na(m)] <- 0
      return(as.numeric(colMeans(m[land, , drop = FALSE])))
    }
  }
  rows <- pilot_rows(cube, pixels)
  inw <- axis$s >= axis$window[1] & axis$s <= axis$window[2]
  tot <- numeric(length(years)); n <- 0
  for (r in rows) {
    k <- read_screen(cube, r, 1)
    kp <- matrix(k %in% c(1L, 2L), nrow(k), ncol(k))
    land <- rowSums(!is.na(k) & k != 20L) > 0 & rowSums(kp) > 0
    if (!any(land)) next
    kept <- kp[land, , drop = FALSE]
    sh <- colSums(kept)
    tot <- tot + vapply(years, function(y) sum(sh[axis$season_year == y & inw]), numeric(1))
    n <- n + sum(land)
  }
  if (n == 0) return(rep(0, length(years)))
  tot / n
}
