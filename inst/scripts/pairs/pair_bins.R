# Binned pixel-level sensor differences by illumination and brightness (2026-12-13).
#
# Why: the per-area deep-shade terms of pair_terrain.R depend on their own precision (precise areas ~0,
# imprecise -0.14..-0.24 NDVI), which fits three explanations: (1) the effect differs between areas
# (conditions), (2) leverage: where deep-shade pixels are few they are the most extreme ones, (3) darkness,
# not geometry (an additive processing difference in red / NIR hurts dark pixels most). The per-area
# coefficients cannot tell these apart; binned pixel-level differences can.
#
# What it computes, per area x sensor combination (incl. the OLI8 - OLI9 placebo):
#   y = the within-pair NDVI difference A - B after the base model (pair fixed effects, level, level^2, haze,
#   date difference x aspect), and the raw red / NIR / NIRv / NDMI / SWIR1 differences (NDMI, SWIR1 added
#   2026-12-14 for the NDMI shade-darkness surface); every value is taken relative to the
#   same pair's sunlit pixels (cos i > 0.5), so a bin's value is "this kind of pixel minus sunlit pixels, same
#   two scenes". Pairs are the replicates: per pair the mean in each cell, then over pairs mean, sd, n.
#   Cells: (a) fine cos i bins (mean of the two scenes; < 0 = sun behind the slope) x pair sun-elevation class;
#   (b) coarse cos i x NIR brightness (mean of the scenes; separates shaded bright targets from sunlit dark
#   ones); (c) cos i difference between the scenes (the lighting difference) x coarse cos i.
#   Area covariates: latitude, median sun, share of pixels in deep shade (cos i < 0.3), share steep.
#
# Usage (RStudio on Roihu; the same pair folder as for terrain_pairs()):
#   source("inst/scripts/pairs/pair_terrain.R"); source("inst/scripts/pairs/pair_bins.R")
#   pb <- bin_pairs("pairs", workers = 8)      # writes pair_bins.rds (a few MB)
# Send pair_bins.rds.

pb_ci_fine <- c(-1, 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.01)
pb_ci_coarse <- c(-1, 0.1, 0.2, 0.3, 0.5, 0.7, 1.01)
pb_nir <- c(-1, 0.05, 0.1, 0.15, 0.2, 0.3, 2)
pb_dci <- c(-2, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2, 2)
pb_sun <- c(0, 25, 35, 45, 90)

bin_area <- function(f, haze_abs = 0.05, min_pairs = 5) {
  pp <- pt_prep(f, haze_abs = haze_abs)
  if (is.null(pp)) return(NULL)
  with(pp, {
    out <- list(); cov <- list()
    for (cb in unique(combo)) {
      j <- which(combo == cb & ok)
      if (length(unique(px$pair[j])) < min_pairs) next
      g <- px$pair[j]
      w0 <- 1 / as.vector(table(g)[as.character(g)])
      y <- A$ndvi[j] - B$ndvi[j]
      base <- cbind(lv = lv[j] - 0.5, lv2 = (lv[j] - 0.5)^2, haze = db[j], dt_pole = dt[j] * pole[j],
                    dt_east = dt[j] * east[j])
      m0 <- pt_fit(y, base, w0, g)
      if (is.null(m0)) next
      k <- j[m0$keep]
      gk <- g[m0$keep]
      cik <- ci[k]
      vals <- data.frame(e_ndvi = m0$resid, d_red = (A$red - B$red)[k], d_nir = (A$nir - B$nir)[k],
                         d_nirv = (A$nirv - B$nirv)[k], d_ndmi = (A$ndmi - B$ndmi)[k],
                         d_savi = (A$savi - B$savi)[k], d_evi2 = (A$evi2 - B$evi2)[k],
                         d_swir1 = (A$swir1 - B$swir1)[k])
      # relative to the pair's sunlit pixels
      sl <- cik > 0.5
      for (v in names(vals)) {
        ref <- tapply(vals[[v]][sl], gk[sl], mean)
        vals[[v]] <- vals[[v]] - ref[as.character(gk)]
      }
      nirm <- (A$nir[k] + B$nir[k]) / 2
      sunp <- tapply(sun[k], gk, mean)
      sunc <- cut(sunp[as.character(gk)], pb_sun)
      keys <- list(
        fine = data.frame(table = "ci_fine_x_sun", ci_bin = cut(cik, pb_ci_fine), x_bin = sunc),
        nir = data.frame(table = "ci_x_nir", ci_bin = cut(cik, pb_ci_coarse), x_bin = cut(nirm, pb_nir)),
        dci = data.frame(table = "ci_x_dci", ci_bin = cut(cik, pb_ci_coarse), x_bin = cut(ci_a[k] - ci_b[k], pb_dci)))
      for (kk in keys) {
        cell <- interaction(kk$ci_bin, kk$x_bin, drop = TRUE, sep = "|")
        ok2 <- !is.na(cell) & stats::complete.cases(vals)
        if (!any(ok2)) next
        pc <- interaction(gk[ok2], cell[ok2], drop = TRUE, sep = "#")
        pm <- rowsum(as.matrix(vals[ok2, ]), pc) / as.vector(table(pc)[rownames(rowsum(as.matrix(vals[ok2, ]), pc))])
        np <- as.vector(table(pc)[rownames(pm)])
        cl <- sub("^[^#]*#", "", rownames(pm))
        pm <- pm[np >= 3, , drop = FALSE]; cl <- cl[np >= 3]; np <- np[np >= 3]
        if (!length(cl)) next
        agg <- do.call(rbind, lapply(split(seq_along(cl), cl), function(i) {
          z <- pm[i, , drop = FALSE]
          data.frame(n_pairs = length(i), n_pix = sum(np[i]),
                     t(colMeans(z)), t(setNames(apply(z, 2, function(c) if (length(c) > 1) stats::sd(c) else NA), paste0(colnames(z), "_sd"))))
        }))
        parts <- do.call(rbind, strsplit(rownames(agg), "|", fixed = TRUE))
        out[[length(out) + 1]] <- data.frame(area = x$area, combo = cb, table = kk$table[1], ci_bin = parts[, 1],
                                             x_bin = parts[, 2], agg, row.names = NULL)
      }
      cov[[length(cov) + 1]] <- data.frame(area = x$area, combo = cb, lat = lat, lon = x$lonlat[1],
        source = if (is.null(x$settings$source)) "allas" else x$settings$source, n_pairs = length(unique(gk)),
        n_pix = length(k), sun_med = stats::median(sun[k]), deep_share = mean(cik < 0.3),
        steep_share = mean(px$slope[k] > 20), nir_med = stats::median(nirm))
    }
    list(bins = if (length(out)) do.call(rbind, out), cov = if (length(cov)) do.call(rbind, cov))
  })
}

bin_pairs <- function(dir = "pairs", workers = 1, ...) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  files <- files[!grepl("^pair_", basename(files))]
  t0 <- Sys.time()
  one <- function(f, ...) tryCatch(bin_area(f, ...), error = function(e) { message(basename(f), ": ", conditionMessage(e)); NULL })
  if (workers > 1) {
    restore <- pt_plan(workers)
    on.exit(restore(), add = TRUE)
    out <- future.apply::future_lapply(files, function(f, ...) { pt_worker_init(); one(f, ...) }, ...,
                                       future.seed = TRUE, future.chunk.size = 1)
  } else out <- lapply(files, one, ...)
  pb <- list(bins = do.call(rbind, lapply(out, `[[`, "bins")), cov = do.call(rbind, lapply(out, `[[`, "cov")),
             created = Sys.time(), version = "pair_bins 2026-12-13")
  saveRDS(pb, file.path(dir, "pair_bins.rds"))
  message(sprintf("%d areas, %d cells, %.1f min", length(unique(pb$cov$area)), nrow(pb$bins),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(pb)
}
