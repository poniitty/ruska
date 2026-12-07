# Landsat sensor harmonisation and phenology-aware greenness trends

## What the literature settles

### Sensor offsets are real, level-dependent and site-dependent

OLI reads systematically greener than ETM+, and the size of the difference depends on the greenness level.
Across the conterminous US, about 28 million near-coincident surface-reflectance NDVI pairs gave OLI higher
than ETM+ by 0.0165 on average, with an ordinary least-squares transformation OLI = 0.0235 + 0.9723 x ETM+,
and OLI higher for a given ETM+ value up to about NDVI 0.8; the authors describe the surface-reflectance
differences as more complex than the top-of-atmosphere ones and attribute part of the pattern to NDVI
saturation over dense vegetation ([Roy 2016](https://doi.org/10.1016/j.rse.2015.12.024)). Their
coefficients come from six months of US data, and the paper does not test whether they hold elsewhere. A
field-spectra and image comparison in a Canadian grassland found the same direction, with the gap largest
at low NDVI and closing at high NDVI ([Xu 2014](https://doi.org/10.11648/j.ajrs.20140202.11)).

Regional functions beat global ones. A tool that fits ETM+/OLI harmonisation functions for a user's own
region performed as well as or better than existing models and gave more consistent data than global
functions ([Richardson 2025](https://doi.org/10.1080/10106049.2025.2538108) (not read in full)), and the
same group reports that seasonally trained functions outperform year-round ones. Arctic trend work went
further: Berner and colleagues cross-calibrated Landsat 5 and 8 to Landsat 7 with random forests whose
predictors were the NDVI, the day of year and the site coordinates, trained on 15-day moving medians from
years in which both sensors observed a site, i.e. corrections that vary with season and location
([Berner 2020](https://doi.org/10.1038/s41467-020-18479-5)). Their R package LandsatTS packages this
workflow ([Berner 2023](https://doi.org/10.1111/ecog.06768) (not read in full)). None of these methods
puts the sensor terms inside the trend model or propagates their uncertainty into the trends; Berner 2020
handles uncertainty by Monte Carlo perturbation of reflectance (up to 7 / 5 / 3 % for Landsat 5 / 7 / 8)
rather than from the calibration itself.

### Observation density inflates greening trends of annual maxima

The rise in clear summer observations over the archive biases annual-maximum NDVI upwards in recent years.
Berner 2020 report median clear summer scenes per Arctic site of 0, 2, 4 and 7 in 1985, 1995, 2005 and 2015,
note that raw annual maxima rise with observation count, and therefore estimate the maximum from a
phenology model fitted over 17-year windows, adjusting each summer observation by its timing relative to
the modelled peak. In seasonally snow-covered mountains this sampling artefact explains almost half of the
estimated greening in late-melting habitats of the European Alps, with the largest bias where seasons are
short and observations few ([Bayle 2024](https://doi.org/10.1111/ecog.07394) (not read in full)). The
Kilpisjarvi subset has the same structure: 1-2 kept in-season observations per pixel-year before 1999,
9-16 after 2022.

### Illumination and orbit drift add trends of their own

Landsat 7's drift to earlier overpasses after 2017 lowered reflectance by less than 0.007 and raised NDVI by
less than 0.003 by 2020, mostly through NIR and SWIR, with larger effects projected as the drift continued
and differences varying by land cover; c-factor BRDF normalisation reduced them
([Qiu 2021](https://doi.org/10.1016/j.srs.2021.100026) (not read in full)). In a mountainous tropical forest,
illumination conditions, NDVI and EVI all rose over 1984-2017, which the authors link to changing sensor
positions, with EVI tracking illumination closely and NDVI less so
([Martin-Ortega 2020](https://doi.org/10.3390/rs12020211) (not read in full)).

## Gaps that the ruska design addresses

No reviewed method estimates sensor offsets, phenology and trend components in one model. Calibration is a
pre-processing step whose errors are not carried into trend standard errors, and corrections are functions
of NDVI level, season or place but not of the pixel's own illumination geometry. Trend metrics are mostly
annual maxima or means, which confound a longer season, a higher peak and a uniform level rise. The design
for ruska: (1) sensor terms (level-dependent, per landscape or cluster, plus a sun-elevation term for the
Landsat 7 drift) estimated together with year effects, so that only same-year comparisons identify them;
(2) the pixel's typical curve with slowly varying trend terms for spring and autumn timing, seasonal
amplitude and whole-season level, and year anomalies shrunk to the cluster priors; (3) integral, median and
peak greenness, peak timing and amplitude trends derived from the fitted trend curves, with standard errors
from posterior draws that include the sensor terms.

Coverage: Roy 2016 (PubMed Central copy) and Berner 2020 were read through a fetch tool's account of their
full text, not the text itself; Bayle 2024, Qiu 2021, Richardson 2025, Martin-Ortega 2020 and LandsatTS
were available only as abstracts, and Ju and Masek 2016 (TM/ETM+ handling in the 1984-2012 Canada and Alaska
trends, https://doi.org/10.1016/j.rse.2016.01.001) could not be opened at all.
