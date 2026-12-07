# Does terrain shadow still affect the kept observations? A check with the site's DEM, after fit_pixels().
#
# For a regular sample of pixels, every kept observation gets the local solar illumination
# cos(i) = cos(slope) sin(sun elevation) + sin(slope) cos(sun elevation) cos(sun azimuth - aspect)
# from the DEM (30 m is enough for slopes) and the scene's sun angles. Self-shadowed observations have
# cos(i) <= 0; weakly lit ones have small cos(i). If shadow still biases the curves, the residuals
# (observation - fitted curve, in units of the pixel's residual SD) fall with cos(i), and more so for
# the colour indices. Cast shadows from distant ridges are not computed here (they need a horizon
# search over a DEM that reaches well beyond the site); weakly lit slopes are a fair proxy.
#
# Output: a table of kept observations and median standardised residuals by index and cos(i) class,
# and the share of kept observations in each class by month. A few minutes per site.

library(ruska)
library(terra)

cube_dir <- "/scratch/project_2003061/ruska_data/S2/kilpisjarvi_5km/ruska/cube"   # the site's cube
dem_file <- "/path/to/the/site/dem.tif"                                           # DEM used by snowman
n_points <- 1500
vars <- c("ndvi", "ndmi", "psri", "mari")

cube <- open_cube(cube_dir)
tmpl <- rast(file.path(cube$dir, "SCL.tif"), lyrs = 1)
dem <- project(rast(dem_file), crs(tmpl))
slope <- terrain(dem, "slope", unit = "radians")
aspect <- terrain(dem, "aspect", unit = "radians")

pts <- spatSample(tmpl, n_points, method = "regular", as.points = TRUE)
pts$pid <- seq_len(nrow(pts))
sl <- extract(slope, pts)[, 2]
as <- extract(aspect, pts)[, 2]
ex <- extract_points(cube, pts, id = "pid", vars = vars, metrics = FALSE)
o <- ex$obs
o <- o[is.finite(o$fitted) & o$resid_sd > 0, ]
o$z <- (o$value - o$fitted) / o$resid_sd
k <- match(as.character(o$date), as.character(cube$scenes$date))
el <- cube$scenes$sun_elevation[k] * pi / 180
az <- cube$scenes$sun_azimuth[k] * pi / 180
o$cosi <- cos(sl[o$pid]) * sin(el) + sin(sl[o$pid]) * cos(el) * cos(az - as[o$pid])
o$cos_class <- cut(o$cosi, c(-Inf, 0, 0.15, 0.3, 0.5, Inf),
                   labels = c("self-shadow", "0-0.15", "0.15-0.3", "0.3-0.5", "> 0.5"))
o$month <- format(o$date, "%m")

# median standardised residual and number of kept observations by index and illumination
res <- aggregate(z ~ var + cos_class, o, function(x) c(median = round(stats::median(x), 2), n = length(x)))
res <- do.call(data.frame, res)
print(res)
# share of kept observations by illumination class and month (NDVI)
print(round(prop.table(table(o$month[o$var == "ndvi"], o$cos_class[o$var == "ndvi"]), 1), 3))

# How to read it: residual medians within about +-0.3 SD in every class mean that shadow no longer
# biases the curves noticeably (the screening, the low-sun and darkness rules and the robust weights
# handle it). Medians below about -0.5 in the weakly lit classes, holding more than a few per cent of
# the kept observations in the season months, mean that a DEM-based illumination rule would pay off.
