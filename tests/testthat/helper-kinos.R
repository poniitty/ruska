# Test helper: kinos-like weather and snow maps for a synthetic site, consistent with the simulator's truth.
# Summer air temperature anomalies are the year's greenness level divided by beta_t (level per degC), so
# that the planted sensitivity of the relative peak is beta_t per degC; melt-out is the simulator's melt
# of every pixel and year. Hydrological years start on 1 September.
sim_kinos <- function(site_dir, truth, template, beta_t = 0.05, first_year = 1995, seed = 7) {
  set.seed(seed)
  kd <- file.path(site_dir, "kinos")
  dir.create(file.path(kd, "weather"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(kd, "results", "maps"), recursive = TRUE, showWarnings = FALSE)
  yrs <- truth$years
  last <- max(yrs$year) + 1
  dates <- seq(as.Date(sprintf("%d-01-01", first_year)), as.Date(sprintf("%d-12-31", last)), by = 1)
  doy <- as.integer(format(dates, "%j")); y <- as.integer(format(dates, "%Y"))
  lev <- yrs$level[match(y, yrs$year)]; lev[is.na(lev)] <- 0
  summer <- exp(-((doy - 200) / 40)^2)                           # weight of the summer anomaly
  T <- -8 + 18 * sin(2 * pi * (doy - 110) / 365) + lev / beta_t * summer +
    as.numeric(stats::filter(stats::rnorm(length(dates), 0, 1), 0.7, method = "recursive"))
  daily <- data.frame(cell_id = "c1", date = dates, T = round(T, 3), P = round(stats::rexp(length(dates), 1 / 2), 3),
                      SW = round(pmax(0, 250 * sin(2 * pi * (doy - 80) / 365)), 1), Td = round(T - 3, 3),
                      VPD = round(pmax(0.02, 0.1 + 0.01 * pmax(T, 0) + stats::rnorm(length(dates), 0, 0.08)), 4))
  utils::write.csv(data.frame(cell_id = "c1", lon = 20, lat = 69, elev = 500, land = 1, weight = 1, dist_km = 0),
                   file.path(kd, "weather", "cells.csv"), row.names = FALSE)
  con <- gzfile(file.path(kd, "weather", "daily.csv.gz"), "w"); utils::write.csv(daily, con, row.names = FALSE); close(con)
  # melt-out as days of the hydrological year (from 1 September of the previous year)
  n <- nrow(truth$pixels)
  M <- matrix(NA_real_, n, nrow(yrs))
  for (j in seq_len(nrow(yrs))) {
    melt_doy <- truth$pixels$melt + truth$timing$spring[, j]
    start <- as.Date(sprintf("%d-09-01", yrs$year[j] - 1))
    M[, j] <- as.numeric(as.Date(sprintf("%d-01-01", yrs$year[j])) + round(melt_doy) - 1 - start) + 1
  }
  r <- terra::rast(template, nlyrs = nrow(yrs)); names(r) <- yrs$year
  terra::values(r) <- M
  terra::writeRaster(r, file.path(kd, "results", "maps", "sdd_annual.tif"), overwrite = TRUE)
  invisible(kd)
}
