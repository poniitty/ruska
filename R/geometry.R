#' Check the geometry of every scene against a reference image
#'
#' Landsat Collection 2 Tier 2 scenes are those that did not meet the geometric accuracy standard
#' (often cloudy scenes without enough ground control). At Kilpisjarvi most Tier 2 TM scenes were not
#' slightly shifted but scrambled: the correlation of their NDVI pattern with the landscape's was about 0
#' (Tier 1 scenes 0.77-0.98) and no shift within 360 m restored it. Their kept pixels look like valid land,
#' so the screening keeps them, and every pixel gets a value near the landscape average: sparse pixels too
#' green, lush ones too brown (a boulder field +0.27 NDVI in 1984-1999, a spurious browning trend of -0.018
#' per decade, and the greenness gradient of the full-period trends).
#'
#' For every scene the NDVI of its clear pixels (SCL clear, away from cloud and snow) in a sample of the image
#' (blocks of `block_rows` rows spread over it, about `sample_px` pixels) is correlated with a reference: the
#' mean NDVI of up to 13 reference scenes within +-`ref_days` days of the same day of year (Tier 1 scenes of
#' the most recent sensor: OLI for Landsat, all scenes for Sentinel-2; a reference scene is compared without
#' itself). The test is the shape of that correlation around zero shift: `peak` = correlation at zero shift
#' minus the best correlation with the scene moved `shift_px` pixels in any of 8 directions. A well-placed
#' scene correlates best at zero shift, also in spring with melting snow or late with low sun, when its
#' correlation itself is low; a misplaced or scrambled scene does not. Scenes with `peak` < `min_peak` fail.
#' Kilpisjarvi Landsat subset: Tier 1 peaks 0.16-0.42 (5-95 %), failing TM Tier 2 -0.22..0 (a plain
#' correlation threshold also failed 69 Tier 1 scenes in May-June and September-October). Scenes with too few
#' clear sampled pixels (`min_px`) cannot be tested; with `untested = "tier"` (default) untested Tier 2 scenes
#' fail, others pass.
#'
#' Failed scenes get `geom_ok = FALSE` in scenes.csv, and [qa_classes()] rejects all their pixels, so they
#' drop out of the screening and everything after it. Results are in geometry.csv. Run by [build_cube()];
#' for an existing cube run it once, then [screen_cube()] and the later steps again.
#'
#' @param cube A `ruska_cube` or its directory.
#' @param min_peak Smallest accepted zero-shift peak (default 0.05).
#' @param min_px Smallest number of clear sampled pixels for a test (default 300).
#' @param sample_px Approximate number of sampled pixels (default 20000).
#' @param block_rows Rows per sampled block (default 24).
#' @param shift_px Shift (pixels) of the peak test (default 4, 120 m at 30 m).
#' @param ref_days Half-width (days) of the reference window (default 15; widened to 45 where fewer than 4
#'   reference scenes fall in it).
#' @param untested "tier": untested Tier 2 scenes fail; "keep": untested scenes pass.
#' @param tier2 "drop" (default): every Landsat Tier 2 scene fails, tested or not (at Kilpisjarvi 205 of 208
#'   tested Tier 2 scenes failed; at nine test sites 85 of 118 TM Tier 2); "test": Tier 2 scenes are judged by
#'   the test like Tier 1 (keeps well-placed ones, e.g. most OLI Tier 2 scenes at Svalbard).
#' @return The table written to geometry.csv (invisibly): layer, date, sensor, tier, n (clear sampled
#'   pixels), r (correlation with the reference), peak, ref (reference scene), ok, reason.
#' @export
geometry_check <- function(cube, min_peak = 0.05, min_px = 300, sample_px = 20000, block_rows = 24, shift_px = 4,
                           ref_days = 15, untested = c("tier", "keep"), tier2 = c("drop", "test")) {
  untested <- match.arg(untested)
  tier2 <- match.arg(tier2)
  cube <- open_cube(cube)
  sc <- cube$scenes
  ns <- nrow(sc)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  tier <- ifelse(grepl("_T2_", sc$file), "T2", ifelse(grepl("_T1_", sc$file), "T1", NA))
  # sample: blocks of block_rows contiguous rows spread over the image, every cs-th column
  cs <- if (nc > 300) 2L else 1L
  cols <- seq(1L, nc, by = cs)
  block_rows <- min(block_rows, nr)
  n_blk <- min(floor(nr / block_rows), max(1, ceiling(sample_px / (block_rows * length(cols)))))
  starts <- unique(round(seq(1, nr - block_rows + 1, length.out = n_blk + 2)[-c(1, n_blk + 2)]))
  if (!length(starts)) starts <- 1L
  blocks <- lapply(starts, function(r0) {
    b <- read_cube(cube, row = r0, nrows = block_rows, bands = c("B04", "B08"), qa = TRUE)
    cls <- qa_classes(b, max_ndsi = NA, geometry = FALSE)
    pick <- as.vector(outer(cols, (seq_len(block_rows) - 1) * nc, "+"))
    nd <- (b$refl$B08[pick, , drop = FALSE] - b$refl$B04[pick, , drop = FALSE]) /
      (b$refl$B08[pick, , drop = FALSE] + b$refl$B04[pick, , drop = FALSE])
    nd[cls[pick, , drop = FALSE] != 1L] <- NA
    nd
  })
  N <- do.call(rbind, blocks)
  rm(blocks)
  ncs <- length(cols)
  blk <- rep(seq_along(starts), each = ncs * block_rows)
  n <- colSums(is.finite(N))
  # index pairs for the shift test: cell (c, r) of a block against (c + dx, r + dy) of the same block
  dxs <- max(1L, round(shift_px / cs))
  dys <- max(1L, min(shift_px, floor((block_rows - 1) / 2)))
  ci <- rep(seq_len(ncs), block_rows)
  ri <- rep(seq_len(block_rows), each = ncs)
  inner <- ci > dxs & ci <= ncs - dxs & ri > dys & ri <= block_rows - dys
  base_idx <- which(rep(inner, length(starts)))
  shifts <- expand.grid(dx = c(-dxs, 0, dxs), dy = c(-dys, 0, dys))
  shifts <- shifts[shifts$dx != 0 | shifts$dy != 0, ]
  off <- shifts$dx + shifts$dy * ncs
  ref_sensor <- if (identical(cube$meta$platform, "landsat")) "OLI" else unique(sc$sensor)
  is_ref <- sc$sensor %in% ref_sensor & (is.na(tier) | tier == "T1") & n >= max(min_px, 0.3 * nrow(N))
  r <- peak <- rep(NA_real_, ns)
  if (sum(is_ref) < 4) {
    message("Fewer than 4 reference scenes with enough clear pixels: geometry check not done (Tier 2 scenes still ",
            if (untested == "tier") "left out" else "kept", ")")
  } else {
    doy <- sc$doy
    cdist <- function(a, b) { d <- abs(a - b); pmin(d, 365 - d) }
    near <- function(k) {
      j <- which(is_ref & cdist(doy, doy[k]) <= ref_days)
      if (length(j) < 4) j <- which(is_ref & cdist(doy, doy[k]) <= 45)
      if (length(j) < 4) j <- which(is_ref)[order(cdist(doy[is_ref], doy[k]))[1:min(13, sum(is_ref))]]
      if (length(j) > 13) j <- j[round(seq(1, length(j), length.out = 13))]
      j
    }
    Z <- N
    Z[!is.finite(Z)] <- 0
    F <- is.finite(N) * 1
    cc <- function(a, b) {
      o <- is.finite(a) & is.finite(b)
      if (sum(o) >= min_px) stats::cor(a[o], b[o]) else NA_real_
    }
    for (k in which(n >= min_px)) {
      # reference: mean NDVI of reference scenes near the same day of year, without the scene itself
      j <- setdiff(near(k), k)
      cnt <- rowSums(F[, j, drop = FALSE])
      R <- rowSums(Z[, j, drop = FALSE]) / cnt
      R[cnt < 2] <- NA
      x <- N[, k]
      r[k] <- cc(x, R)
      # a well-placed scene correlates best with the reference at zero shift; a misplaced or scrambled
      # one does not (its correlation, whatever it is, is no higher there than a few pixels away)
      b0 <- R[base_idx]
      rs <- vapply(off, function(o) cc(x[base_idx + o], b0), numeric(1))
      r0 <- cc(x[base_idx], b0)
      if (is.finite(r0) && any(is.finite(rs))) peak[k] <- r0 - max(rs, na.rm = TRUE)
    }
  }
  bad <- !is.na(peak) & peak < min_peak
  unt <- is.na(peak)
  t2 <- tier %in% "T2"
  ok <- !bad & !(unt & untested == "tier" & t2) & !(tier2 == "drop" & t2)
  reason <- ifelse(tier2 == "drop" & t2, "Tier 2", ifelse(bad, sprintf("no zero-shift peak (%.3f; r %.2f)", peak, r),
                   ifelse(!ok, "untested Tier 2", ifelse(unt, "untested", ""))))
  out <- data.frame(layer = sc$layer, date = sc$date, sensor = sc$sensor, tier = tier, n = n, r = round(r, 3),
                    peak = round(peak, 3), ref = is_ref, ok = ok, reason = reason)
  utils::write.csv(out, file.path(cube$dir, "geometry.csv"), row.names = FALSE)
  s <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  s$geom_ok <- out$ok
  utils::write.csv(s, file.path(cube$dir, "scenes.csv"), row.names = FALSE)
  message("Geometry check: ", sum(!out$ok), " of ", ns, " scenes fail (", sum(tier2 == "drop" & t2), " Tier 2, ", sum(bad & !(tier2 == "drop" & t2)), " without a zero-shift ",
          "correlation peak, ", sum(unt & !ok & !(tier2 == "drop" & t2)), " untested Tier 2); ", sum(!unt), " tested")
  if (any(!out$ok)) {
    tb <- table(paste(out$sensor, ifelse(is.na(out$tier), "", out$tier)), ifelse(out$ok, "pass", "fail"))
    message(paste(utils::capture.output(print(tb)), collapse = "\n"))
  }
  invisible(out)
}
