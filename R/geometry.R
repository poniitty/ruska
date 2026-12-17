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
#' @param tier2 "test" (default): Tier 2 scenes are judged by the test like Tier 1 (keeps well-placed ones, e.g.
#'   75 of 83 tested OLI Tier 2 scenes at Svalbard, 15 % of its kept observations; at Kilpisjarvi 205 of 208
#'   tested Tier 2 scenes fail); untested Tier 2 scenes fail with `untested = "tier"`. "drop": every Tier 2
#'   scene fails.
#' @param max_shift Whole-pixel shift search (pixels, each axis; default 2, at most 5; 0 = no shift estimate
#'   and no correction). The search compares (2 `max_shift` + 1)^2 positions per scene (25 at 2, 121 at 5); a
#'   scene several pixels off is not a local geometry error, and the zero-shift test (4 px) already rejects
#'   most of those.
#' @param min_shift,min_gain,min_shift_px An accepted scene is moved by whole pixels where its estimated shift
#'   (parabola-refined) is at least `min_shift` pixels on an axis (rounded to whole pixels), the correlation
#'   gains at least `min_gain` over zero shift, the estimate is inside the search range and the scene has at
#'   least `min_shift_px` clear sampled pixels. Sub-pixel shifts are not corrected (resampling would blur every
#'   pixel; Tier 1 scenes are within a few metres).
#' @param apply_shifts Move the layers of those scenes in the cube files (all per-scene variables); the shifts
#'   are added to `shift_x` / `shift_y` in scenes.csv (columns east, rows south: the scene's content was that
#'   far off), so a second run estimates only what is left.
#' @param memmax Memory (GB) for rewriting the cube files.
#' @return The table written to geometry.csv (invisibly): layer, date, sensor, tier, n (clear sampled
#'   pixels), r (correlation with the reference), peak, ref (reference scene), ok, reason, shift_est_x /
#'   shift_est_y (estimated shift, pixels), shift_gain (correlation gain at the best whole-pixel shift),
#'   shift_x / shift_y (whole-pixel shift applied in this run).
#' @export
geometry_check <- function(cube, min_peak = 0.05, min_px = 300, sample_px = 20000, block_rows = 24, shift_px = 4,
                           ref_days = 15, untested = c("tier", "keep"), tier2 = c("test", "drop"),
                           max_shift = 2, min_shift = 0.75, min_gain = 0.01, min_shift_px = 2000,
                           apply_shifts = TRUE, memmax = 1) {
  untested <- match.arg(untested)
  tier2 <- match.arg(tier2)
  if (!is.numeric(max_shift) || length(max_shift) != 1 || max_shift < 0 || max_shift > 5 ||
      max_shift != round(max_shift))
    stop("max_shift must be a whole number of pixels from 0 to 5", call. = FALSE)
  max_shift <- as.integer(max_shift)
  cube <- open_cube(cube)
  sc <- cube$scenes
  ns <- nrow(sc)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  tier <- ifelse(grepl("_T2_", sc$file), "T2", ifelse(grepl("_T1_", sc$file), "T1", NA))
  # sample: blocks of block_rows contiguous rows spread over the image, all columns (whole-pixel shifts in x)
  cs <- 1L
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
  mg_x <- max(dxs, max_shift)
  mg_y <- max(dys, min(max_shift, floor((block_rows - 1) / 2)))
  inner <- ci > mg_x & ci <= ncs - mg_x & ri > mg_y & ri <= block_rows - mg_y
  base_idx <- which(rep(inner, length(starts)))
  shifts <- expand.grid(dx = c(-dxs, 0, dxs), dy = c(-dys, 0, dys))
  shifts <- shifts[shifts$dx != 0 | shifts$dy != 0, ]
  off <- shifts$dx + shifts$dy * ncs
  ref_sensor <- if (identical(cube$meta$platform, "landsat")) "OLI" else unique(sc$sensor)
  is_ref <- sc$sensor %in% ref_sensor & (is.na(tier) | tier == "T1") & n >= max(min_px, 0.3 * nrow(N))
  r <- peak <- est_x <- est_y <- gain <- rep(NA_real_, ns)
  S <- max_shift
  sgrid <- expand.grid(dx = -S:S, dy = -S:S)
  soff <- sgrid$dx + sgrid$dy * ncs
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
      # small shift: correlation over whole-pixel shifts within +-max_shift, refined by a parabola per axis
      if (S > 0 && n[k] >= min_shift_px && is.finite(r0)) {
        cs_ <- vapply(soff, function(o) cc(x[base_idx + o], b0), numeric(1))
        if (any(is.finite(cs_))) {
          b <- which.max(cs_)
          bx <- sgrid$dx[b]; by <- sgrid$dy[b]
          g <- function(dx, dy) { i <- which(sgrid$dx == dx & sgrid$dy == dy); if (length(i)) cs_[i] else NA }
          par1 <- function(m, p0, p) { d <- m - 2 * p0 + p; if (!is.finite(d) || d >= 0) 0 else 0.5 * (m - p) / d }
          est_x[k] <- bx + if (abs(bx) < S) par1(g(bx - 1, by), cs_[b], g(bx + 1, by)) else 0
          est_y[k] <- by + if (abs(by) < S) par1(g(bx, by - 1), cs_[b], g(bx, by + 1)) else 0
          gain[k] <- cs_[b] - r0
        }
      }
    }
  }
  bad <- !is.na(peak) & peak < min_peak
  unt <- is.na(peak)
  t2 <- tier %in% "T2"
  ok <- !bad & !(unt & untested == "tier" & t2) & !(tier2 == "drop" & t2)
  reason <- ifelse(tier2 == "drop" & t2, "Tier 2", ifelse(bad, sprintf("no zero-shift peak (%.3f; r %.2f)", peak, r),
                   ifelse(!ok, "untested Tier 2", ifelse(unt, "untested", ""))))
  # whole-pixel shifts: only for accepted scenes whose shift is clear (>= min_shift px on an axis, a real
  # gain in correlation, not at the edge of the search)
  sx <- ifelse(abs(est_x) >= min_shift, round(est_x), 0)
  sy <- ifelse(abs(est_y) >= min_shift, round(est_y), 0)
  at_edge <- (abs(est_x) >= S | abs(est_y) >= S) & S > 0
  move <- ok & is.finite(gain) & gain >= min_gain & !at_edge & (sx != 0 | sy != 0)
  move[is.na(move)] <- FALSE
  sx[!move] <- 0; sy[!move] <- 0
  out <- data.frame(layer = sc$layer, date = sc$date, sensor = sc$sensor, tier = tier, n = n, r = round(r, 3),
                    peak = round(peak, 3), ref = is_ref, ok = ok, reason = reason,
                    shift_est_x = round(est_x, 2), shift_est_y = round(est_y, 2), shift_gain = round(gain, 4),
                    shift_x = sx, shift_y = sy)
  utils::write.csv(out, file.path(cube$dir, "geometry.csv"), row.names = FALSE)
  s <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  s_old <- s
  s$geom_ok <- out$ok
  if (is.null(s$shift_x)) s$shift_x <- s$shift_y <- 0L
  if (apply_shifts && any(move)) {
    shift_cube_layers(cube, which(move), sx[move], sy[move], memmax = memmax)
    s$shift_x[move] <- s$shift_x[move] + sx[move]
    s$shift_y[move] <- s$shift_y[move] + sy[move]
    message("Whole-pixel shifts applied to ", sum(move), " scenes (", paste(utils::capture.output(print(
      table(paste(out$sensor, out$tier)[move]))), collapse = " "), "); rerun the checks to confirm")
  } else if (any(move)) {
    message(sum(move), " scenes have a whole-pixel shift (geometry.csv shift_x / shift_y), not applied")
  }
  # the scene table only when something changed: screen_cube() screens again when it is newer than the
  # screening
  same <- function(a, b) !is.null(a) && length(a) == length(b) && isTRUE(all(as.numeric(a) == as.numeric(b)))
  if (!same(s_old$geom_ok, s$geom_ok) || !same(s_old$shift_x, s$shift_x) || !same(s_old$shift_y, s$shift_y)) {
    utils::write.csv(s, file.path(cube$dir, "scenes.csv"), row.names = FALSE)
    if (file.exists(file.path(cube$dir, "screen.rds")))
      message("The cube's scenes changed after screening: screen_cube() screens again, and the later steps ",
              "(cluster_pixels(), sensor_offsets(), cluster_priors(), ...) must be rerun")
  }
  dropped <- tier2 == "drop" & t2
  message("Geometry check: ", sum(!out$ok), " of ", ns, " scenes fail (",
          if (any(dropped)) paste0(sum(dropped), " Tier 2 dropped, ") else "",
          sum(bad & !dropped), " without a zero-shift correlation peak, ", sum(unt & !ok & !dropped),
          " untested Tier 2); ", sum(!unt), " tested")
  if (any(!out$ok)) {
    tb <- table(paste(out$sensor, ifelse(is.na(out$tier), "", out$tier)), ifelse(out$ok, "pass", "fail"))
    message(paste(utils::capture.output(print(tb)), collapse = "\n"))
  }
  invisible(out)
}

# Internal: moves the given scenes' layers by whole pixels in every per-scene cube file. The scene's content
# was dx columns east and dy rows south of where it belongs, so out[r, c] = in[r + dy, c + dx]; cells moved
# in from outside the image are NA.
shift_cube_layers <- function(cube, layers, dx, dy, memmax = 1) {
  cube <- open_cube(cube)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  ns <- nrow(cube$scenes)
  S <- max(abs(c(dx, dy)))
  vars <- cube$meta$variables
  vars <- vars[file.exists(file.path(cube$dir, paste0(vars, ".tif")))]
  wopt <- cube_gdal_options()
  for (v in vars) {
    f <- file.path(cube$dir, paste0(v, ".tif"))
    src <- terra::rast(f)
    if (terra::nlyr(src) != ns) next
    int2 <- v %in% cube$meta$settings$bands
    tmp <- file.path(cube$dir, paste0(v, "_shift_tmp.tif"))
    out <- terra::rast(src)
    terra::writeStart(out, tmp, overwrite = TRUE, datatype = if (int2) "INT2U" else "INT1U",
                      NAflag = if (int2) 0 else 255, gdal = wopt)
    rows_per <- max(1, min(nr, floor(memmax * 1e9 / (8 * ns * nc)) - 2 * S))
    terra::readStart(src)
    for (r0 in seq(1, nr, by = rows_per)) {
      nrw <- min(rows_per, nr - r0 + 1)
      a <- max(1, r0 - S); z <- min(nr, r0 + nrw - 1 + S)
      m <- terra::readValues(src, row = a, nrows = z - a + 1, mat = TRUE)
      blk <- m[(r0 - a) * nc + seq_len(nrw * nc), , drop = FALSE]
      rr <- rep(r0:(r0 + nrw - 1), each = nc)
      cc <- rep(seq_len(nc), nrw)
      for (k in seq_along(layers)) {
        sr <- rr + dy[k]; sc_ <- cc + dx[k]
        inside <- sr >= a & sr <= z & sc_ >= 1 & sc_ <= nc
        val <- rep(NA_real_, length(rr))
        val[inside] <- m[(sr[inside] - a) * nc + sc_[inside], layers[k]]
        blk[, layers[k]] <- val
      }
      terra::writeValues(out, blk, r0, nrw)
    }
    terra::readStop(src)
    terra::writeStop(out)
    names_src <- names(src)
    rm(src, out)
    ok <- file.rename(tmp, f)
    if (!ok) stop("Could not replace ", f, call. = FALSE)
  }
  invisible(TRUE)
}
