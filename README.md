# ruska

Modelling multi-index land-surface phenology and trends with Sentinel-2 and Landsat.

*Ruska* is the Finnish word for the autumn colours of the northern fells. The package models, pixel
by pixel, the typical annual cycle, the annual anomalies and the long-term change of greenness,
moisture and autumn colour indices from satellite image time series.

The package is in early development. Stage 0 (the data cube) is in place; the phenology models are
next.

## Installation

```r
# install.packages("remotes")
remotes::install_github("poniitty/snowman")   # download and classification
remotes::install_github("poniitty/ruska")
```

## Workflow

### 1. Download and classify the imagery with snowman

```r
library(snowman)

site     <- "kilpisjarvi_5km"
base_dir <- "/scratch/<project>/ruska_data/S2"

image_df <- extract_sentinel2(aoi = list(lon = 20.817705, lat = 69.063719), site_name = site,
                              aoi_size = 2.5, start_date = "2015-07-01", end_date = "2026-11-30",
                              minclouds = 90, min_clear = 0.05, bands = "all",
                              base_sentinel2_dir = base_dir, workers = 16)
calc_predictors_s2(image_df, site_name = site, base_sentinel2_dir = base_dir, workers = 8)
classify_sentinel2(image_df, site_name = site, base_sentinel2_dir = base_dir, workers = 8)
```

Keep the images after classification: ruska reads the reflectances from them.

The classification is optional but recommended: its cloud and snow probabilities detect snow and
cloud over snow better than SCL in snowy landscapes. Without it, use
`build_cube(..., classification = "none")`, and the masks rest on SCL and spectral snow tests.

### 2. Build the data cube

```r
library(ruska)

cube <- build_cube(site, base_dir, workers = 8)
cube
```

The cube is one multi-layer GeoTIFF per variable (reflectance bands, SCL, snowman cloud, snow and
water probabilities, distances to cloud and snow) with one layer per scene, in
`<base_dir>/<site>/ruska/cube`.

### 3. Look at pixels and blocks

```r
# one pixel's time series with indices and quality weights
ps <- pixel_series(cube, x = 492500, y = 7665500)
plot(ndvi ~ date, data = ps[ps$weight > 0, ])

# a block of rows as pixel x scene matrices
blk <- read_cube(cube, row = 1, nrows = 50)
w   <- qa_weights(blk)                         # 0/1 weights from SCL, snowman and buffers
ind <- calc_indices(blk$refl, default_indices())
```

`qa_weights()` sets the masking thresholds (accepted SCL classes, snowman probabilities, buffers
around clouds and snow, minimum sun elevation) without rebuilding the cube.

### Indices

| Index | Bands | Describes |
|---|---|---|
| NDVI | B04, B08 | greenness |
| NIRv | B04, B08 | greenness x NIR, closer to productivity |
| NDMI | B08, B11 | canopy water content |
| PSRI | B02, B04, B06 | autumn yellowing (carotenoids / chlorophyll) |
| mARI | B03, B05, B07 | autumn reddening (anthocyanins) |
| RCC, GCC | B02, B03, B04 | red and green chromatic coordinates, as in PhenoCam |
| CIre | B05, B07 | red-edge chlorophyll |

See `ruska_indices()`.

## Trying it without data

`simulate_s2_site()` writes a synthetic site in snowman's format, with known phenology (birch forest
with yellow and heath with red autumn colours, meadows, barren ground, a lake), a drought year and
realistic contamination (clouds, haze, shadows, partial snow) detected imperfectly by SCL and the
classifier:

```r
truth <- simulate_s2_site(tempdir(), nrow = 40, ncol = 40)
cube  <- build_cube("synthetic", tempdir())
```
