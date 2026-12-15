# Terrain simulation: does the pipeline turn illumination, overpass drift and sensor errors into north-south
# trend contrasts? A synthetic landscape on east-west ridges (30-degree pole- and equator-facing slopes) with
# the SAME surface trends on every slope, observed on a real site's calendar (dates, satellites, cloud) and
# its latitude. Any trend difference between slopes is an artefact.
# Usage: Rscript run_terrain_sim.R <calendar_site> <scenario> <seed> [npx]
#   illum      terrain illumination + overpass drifts only (sensors otherwise equal apart from band gains)
#   illum_add  + additive red errors (TM +0.004, ETM+ +0.002) and TM quantisation 0.003 (dark-pixel errors)
#   (a flat control has no slopes to contrast; the "illum" run is the control for the sensor errors)
suppressMessages(library(ruska))
a <- commandArgs(TRUE)
cal_site <- a[1]; scen <- a[2]; seed <- as.integer(a[3]); npx <- if (length(a) >= 4) as.integer(a[4]) else 24
root <- "/home/claude/testdata/ls"
out_dir <- file.path(root, "terrain_sim", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
tag <- sprintf("%s_%s_%d", sub("_10km_sub$|_sub$", "", cal_site), scen, seed)
res_file <- file.path(out_dir, paste0(tag, ".rds"))
if (file.exists(res_file)) quit(save = "no")
t_start <- Sys.time()
rc <- open_cube(file.path(root, cal_site, "ruska", "cube"))
sc <- rc$scenes
sc <- sc[!duplicated(sc$date), ]
sc$cloud_fraction[!is.finite(sc$cloud_fraction)] <- 1
r <- terra::rast(file.path(rc$dir, "SCL.tif"), lyrs = 1); e <- terra::ext(r)
ll <- terra::geom(terra::project(terra::vect(cbind(mean(e[1:2]), mean(e[3:4])), crs = terra::crs(r)), "EPSG:4326"))
lonlat <- c(ll[1, "x"], ll[1, "y"])
years <- seq(min(as.integer(substr(sc$date, 1, 4))), max(as.integer(substr(sc$date, 1, 4))))
gains <- list(LT04 = c(B04 = 1.15, B08 = 0.95), LT05 = c(B04 = 1.15, B08 = 0.95), LE07 = c(B04 = 1.06, B08 = 0.94))
trends <- list(gmax = c(0.05, 0.02), spring = c(-3, 1), autumn = c(2, 1))
add <- if (grepl("add", scen)) list(LT04 = c(B04 = 0.004), LT05 = c(B04 = 0.004), LE07 = c(B04 = 0.002)) else NULL
quant <- if (grepl("add", scen)) list(LT04 = 0.003, LT05 = 0.003) else NULL
dem <- if (grepl("^flat", scen)) matrix(500, npx, npx) else "ridges"
wd <- file.path(tempdir(), tag)
unlink(wd, recursive = TRUE)
tr <- suppressMessages(simulate_landsat_site(wd, site_name = "ter", nrow = npx, ncol = npx, years = years,
  sats = data.frame(date = sc$date, satid = sc$satid), sensor_gain = gains, drought_year = NA,
  dates = sc$date, cloud = sc$cloud_fraction, trends = trends, seed = seed,
  terrain = list(dem = dem, period = 12, slope_deg = 30, lonlat = lonlat, add = add, quant = quant)))
cube <- suppressMessages(build_cube("ter", wd))
suppressMessages(screen_cube(cube, workers = 1, memmax = 1.5))
suppressMessages(cluster_pixels(cube, n_clusters = 4, min_kept = 10))
# the production set-up: global prior (the simulated sensors are not real ones, but the terrain terms are
# what is tested), the pairs of the calendar
suppressMessages(sensor_offsets(cube, vars = "ndvi"))
suppressMessages(cluster_priors(cube, workers = 1, memmax = 1.5))
suppressMessages(fit_trends(cube, vars = "ndvi", n_draws = 10, workers = 1, memmax = 1.5))
ad <- tryCatch(suppressMessages(aspect_diagnostics(cube, n_rows = npx, min_slope = 15)), error = function(e) NULL)
v <- terra::values(terra::rast(file.path(cube$dir, "trend_ndvi.tif")))
te <- tr$terrain
pole <- sin(te$slope) * cos(te$aspect)
px <- tr$pixels
cl <- terra::values(terra::rast(file.path(cube$dir, "cluster.tif")), mat = FALSE)
d <- data.frame(pole = pole, type = px$type, cluster = cl, real_amp = if (is.null(px$tr_gmax)) 0 else px$tr_gmax,
                peak = v[, "peak_trend"], mean = v[, "mean_trend"], amp = v[, "amplitude_rel_trend"],
                sp = v[, "spring_shift_trend"], au = v[, "autumn_shift_trend"], peak_se = v[, "peak_trend_se"])
d <- d[d$type %in% c("heath", "meadow", "birch_forest") & is.finite(d$peak), ]
fx <- function(y) { f <- summary(stats::lm(y ~ factor(cluster) + real_amp + pole, d))$coefficients; f["pole", 1:2] }
res <- list(tag = tag, lonlat = lonlat, scen = scen, n = nrow(d),
            pole_effect = rbind(peak = fx(d$peak), mean = fx(d$mean), amp = fx(d$amp), spring = fx(d$sp), autumn = fx(d$au)),
            median_peak_trend = stats::median(d$peak), sensors = readRDS(file.path(cube$dir, "sensors.rds"))$coef,
            aspect = ad, minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
saveRDS(res, res_file)
cat(tag, sprintf("%.1f min", res$minutes), "\n"); print(round(res$pole_effect, 4))
