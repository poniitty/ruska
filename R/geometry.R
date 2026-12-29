#' The geometry of every scene
#'
#' **snowman checks and corrects the geolocation** of the Landsat scenes before the classification
#' (`snowman::locate_landsat()`, version 0.3.0 or later). By default this function only takes its result over from
#' the scene table: every scene that snowman has kept is used, and the offset of a few metres that is left in each
#' image (`geo_x`, `geo_y`) goes into geometry.csv, where [geometry_vectors()] turns it into the offsets of the
#' sensors that [sensor_offsets()] corrects for. No image is compared again.
#'
#' **ruska's own check** is described in the rest of this section. It runs where the scene table does not have that result
#' (Landsat sites made with snowman 0.2.1 or earlier, and Sentinel-2), or with `source = "images"`.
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
#' The peak is taken on the fine texture, NDVI minus its local mean over (2 `highpass` + 1)^2 pixels, in the
#' scene and the reference: on a mountain the NDVI pattern is mostly a broad elevation gradient, and the raw
#' correlation of a well-placed scene was nearly as high 4 pixels away (Kilimanjaro: 30 % of Tier 1 scenes
#' failed with raw NDVI, 0.5 % on the texture, while 34 of 37 scrambled Kilpisjarvi TM Tier 2 scenes still
#' fail). `r` in geometry.csv is the raw correlation, `r_hp` the texture's.
#' Kilpisjarvi Landsat subset (raw test): Tier 1 peaks 0.16-0.42 (5-95 %), failing TM Tier 2 -0.22..0 (a plain
#' correlation threshold also failed 69 Tier 1 scenes in May-June and September-October). Scenes with too few
#' clear sampled pixels (`min_px`) cannot be tested; with `untested = "tier"` (default) untested Tier 2 scenes
#' fail, others pass.
#'
#' snowman's `locate_landsat()` up to version 0.2.1 checked the TM scenes over a wide search
#' (terrain shading, lakes, Tier 1 ETM+ / OLI scenes), downloaded displaced scenes again at their true place and
#' dropped Tier 2 scenes that match nowhere; its status is in the cube's scene table (`geo_status`). The coarse
#' errors are then gone, and this check is ruska's fine-tuning on the snow-free pixels it models: the
#' zero-shift test, whole-pixel shifts up to `max_shift` (snowman counted offsets up to 3 pixels as in place) and
#' the sub-pixel vectors of [geometry_vectors()]. A Tier 2 scene that snowman verified ("in place",
#' "relocated") is not failed for being untested here (too few clear snow-free pixels); one it found no match
#' for ("no match, Tier 1 kept") fails when untested, as unchecked Tier 2 scenes do.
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
#' @param highpass Half-width (pixels) of the local mean taken off before the peak test (default 3, a 7 x 7
#'   window); 0 tests the raw NDVI as before. The whole-pixel shift estimates use the raw NDVI.
#' @param ref_days Half-width (days) of the reference window (default 15; widened to 45 where fewer than 4
#'   reference scenes fall in it).
#' @param untested "tier": untested Tier 2 scenes fail; "keep": untested scenes pass.
#' @param tier2 "test" (default): Tier 2 scenes are judged by the test like Tier 1 (keeps well-placed ones, e.g.
#'   75 of 83 tested OLI Tier 2 scenes at Svalbard, 15 % of its kept observations; at Kilpisjarvi 205 of 208
#'   tested Tier 2 scenes fail); untested Tier 2 scenes fail with `untested = "tier"`. "drop": every Tier 2
#'   scene fails.
#' @param max_shift Whole-pixel shift search (pixels, each axis; default 3, at most 5; 0 = no shift estimate
#'   and no correction). The search compares (2 `max_shift` + 1)^2 positions per scene (49 at 3, 121 at 5); a
#'   scene farther off is not a local geometry error (snowman's `locate_landsat()` relocates TM scenes from
#'   more than 3 pixels), and the zero-shift test (4 px) already rejects most of those.
#' @param min_shift,min_gain,min_shift_px An accepted scene is moved by whole pixels where its estimated shift
#'   (parabola-refined) is at least `min_shift` pixels on an axis (rounded to whole pixels), the correlation
#'   gains at least `min_gain` over zero shift, the estimate is inside the search range and the scene has at
#'   least `min_shift_px` clear sampled pixels. Sub-pixel shifts are not corrected (resampling would blur every
#'   pixel; Tier 1 scenes are within a few metres).
#' @param apply_shifts Move the layers of those scenes in the cube files (all per-scene variables); the shifts
#'   are added to `shift_x` / `shift_y` in scenes.csv (columns east, rows south: the scene's content was that
#'   far off), so a second run estimates only what is left.
#' @param memmax Memory (GB) for rewriting the cube files.
#' @param source `"auto"` (default): snowman's result where the scene table has it, otherwise the check of the images
#'   in the cube; `"images"`: always the check of the images. `tier2 = "drop"` works with both.
#' @return The table written to geometry.csv (invisibly). From snowman's check: layer, date, sensor, tier, geo_status, ok,
#'   reason, shift_est_x / shift_est_y (the offset left in the image, pixels), z (height of the match), the other
#'   columns empty. From ruska's own check: layer, date, sensor, tier, n (clear sampled
#'   pixels), r (correlation with the reference), peak, ref (reference scene), ok, reason, shift_est_x /
#'   shift_est_y (estimated shift, pixels), shift_gain (correlation gain at the best whole-pixel shift),
#'   shift_x / shift_y (whole-pixel shift applied in this run).
#' @examples
#' \dontrun{
#' # run by build_cube(geometry = TRUE); on its own for an existing Landsat cube:
#' g <- geometry_check(cube)
#' screen_cube(cube)                         # then rescreen and redo the later steps
#' }
#' @export
geometry_check <- function(cube, min_peak = 0.05, min_px = 300, sample_px = 20000, block_rows = 24, shift_px = 4,
                           ref_days = 15, untested = c("tier", "keep"), tier2 = c("test", "drop"),
                           max_shift = 3, min_shift = 0.75, min_gain = 0.01, min_shift_px = 2000,
                           apply_shifts = TRUE, memmax = 1, highpass = 3, source = c("auto", "images")) {
  untested <- match.arg(untested)
  tier2 <- match.arg(tier2)
  source <- match.arg(source)
  if (!is.numeric(max_shift) || length(max_shift) != 1 || max_shift < 0 || max_shift > 5 ||
      max_shift != round(max_shift))
    stop("max_shift must be a whole number of pixels from 0 to 5", call. = FALSE)
  max_shift <- as.integer(max_shift)
  cube <- open_cube(open_cube(cube)$dir)                    # as it is on disk now
  if (source == "auto" && snowman_checked(cube$scenes)) return(invisible(snowman_geometry(cube, tier2)))
  finish_pending_shifts(cube, memmax = memmax)
  cube <- open_cube(cube$dir)
  sc <- cube$scenes
  ns <- nrow(sc)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  tier <- ifelse(grepl("_T2_", sc$file), "T2", ifelse(grepl("_T1_", sc$file), "T1", NA))
  # snowman's geolocation (locate_landsat()): verified scenes need no test here to be kept; scenes it found no
  # match for are treated as unchecked Tier 2 scenes
  geo <- if (is.null(sc$geo_status)) rep(NA_character_, ns) else as.character(sc$geo_status)
  geo_ok <- geo %in% c("in place", "relocated")
  geo_nomatch <- !is.na(geo) & grepl("^no match", geo)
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
  # the peak test on the fine texture: NDVI minus its local mean. On a mountain the NDVI pattern is mostly a
  # broad elevation gradient, so a well-placed scene correlates nearly as well with the reference 4 pixels
  # away (Kilimanjaro: r 0.85-0.94 at zero shift, peak 0.03; 30 % of Tier 1 scenes failed); its fine
  # texture does not (high-pass r 0.6-0.8 at zero shift, ~0.05 four pixels away), and a scrambled scene has
  # none (Kilpisjarvi TM Tier 2: 0.00)
  H <- if (highpass > 0) N - block_local_mean(N, ncs, block_rows, length(starts), highpass) else N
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
  r <- r_hp <- peak <- est_x <- est_y <- gain <- rep(NA_real_, ns)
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
    ZH <- H
    ZH[!is.finite(ZH)] <- 0
    FH <- is.finite(H) * 1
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
      # one does not (its correlation, whatever it is, is no higher there than a few pixels away); tested on
      # the high-pass texture
      cntH <- rowSums(FH[, j, drop = FALSE])
      RH <- rowSums(ZH[, j, drop = FALSE]) / cntH
      RH[cntH < 2] <- NA
      xh <- H[, k]
      bh <- RH[base_idx]
      rs <- vapply(off, function(o) cc(xh[base_idx + o], bh), numeric(1))
      rh0 <- cc(xh[base_idx], bh)
      r_hp[k] <- rh0
      if (is.finite(rh0) && any(is.finite(rs))) peak[k] <- rh0 - max(rs, na.rm = TRUE)
      b0 <- R[base_idx]
      r0 <- cc(x[base_idx], b0)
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
  unchecked <- (t2 & !geo_ok) | geo_nomatch
  ok <- !bad & !(unt & untested == "tier" & unchecked) & !(tier2 == "drop" & t2)
  reason <- ifelse(tier2 == "drop" & t2, "Tier 2", ifelse(bad, sprintf("no zero-shift peak (%.3f; r %.2f)", peak, r),
                   ifelse(!ok, ifelse(geo_nomatch, "untested, no snowman match", "untested Tier 2"),
                          ifelse(unt, if (any(geo_ok)) ifelse(geo_ok, "untested (snowman verified)", "untested") else
                            "untested", ""))))
  # whole-pixel shifts: only for accepted scenes whose shift is clear (>= min_shift px on an axis, a real
  # gain in correlation, not at the edge of the search)
  sx <- ifelse(abs(est_x) >= min_shift, round(est_x), 0)
  sy <- ifelse(abs(est_y) >= min_shift, round(est_y), 0)
  at_edge <- (abs(est_x) >= S | abs(est_y) >= S) & S > 0
  move <- ok & is.finite(gain) & gain >= min_gain & !at_edge & (sx != 0 | sy != 0)
  move[is.na(move)] <- FALSE
  sx[!move] <- 0; sy[!move] <- 0
  out <- data.frame(layer = sc$layer, date = sc$date, sensor = sc$sensor, tier = tier, geo_status = geo, n = n, r = round(r, 3),
                    r_hp = round(r_hp, 3), peak = round(peak, 3), ref = is_ref, ok = ok, reason = reason,
                    shift_est_x = round(est_x, 2), shift_est_y = round(est_y, 2), shift_gain = round(gain, 4),
                    shift_x = sx, shift_y = sy)
  utils::write.csv(out, file.path(cube$dir, "geometry.csv"), row.names = FALSE)
  s <- s_old <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  s$geom_ok <- out$ok
  if (is.null(s$shift_x)) s$shift_x <- s$shift_y <- 0L
  if (apply_shifts && any(move)) {
    # a record of the shifts in progress, so that a run stopped half-way (out of memory, a killed session) is
    # finished by the next call instead of leaving some files shifted and others not, or shifting twice
    saveRDS(list(layers = which(move), dx = sx[move], dy = sy[move], done = character(0)),
            file.path(cube$dir, "shift_pending.rds"))
    shift_cube_layers(cube, which(move), sx[move], sy[move], memmax = memmax)
    s$shift_x[move] <- s$shift_x[move] + sx[move]
    s$shift_y[move] <- s$shift_y[move] + sy[move]
    message("Whole-pixel shifts applied to ", sum(move), " scenes (", paste(utils::capture.output(print(
      table(paste(out$sensor, out$tier)[move]))), collapse = " "), "); rerun the checks to confirm")
  } else if (any(move)) {
    message(sum(move), " scenes have a whole-pixel shift (geometry.csv shift_x / shift_y), not applied")
  }
  write_geometry_scenes(cube, s, s_old)
  dropped <- tier2 == "drop" & t2
  message("Geometry check: ", sum(!out$ok), " of ", ns, " scenes fail (",
          if (any(dropped)) paste0(sum(dropped), " Tier 2 dropped, ") else "",
          sum(bad & !dropped), " without a zero-shift correlation peak, ", sum(unt & !ok & !dropped),
          " untested Tier 2); ", sum(!unt), " tested")
  if (any(!out$ok)) {
    tb <- table(paste(out$sensor, ifelse(is.na(out$tier), "", out$tier)), ifelse(out$ok, "pass", "fail"))
    message(paste(utils::capture.output(print(tb)), collapse = "\n"))
  }
  if (any(!is.na(geo))) {
    tg <- table(ifelse(is.na(geo), "not checked by snowman", geo), ifelse(out$ok, "pass", "fail"))
    message("By snowman's geolocation status (locate_landsat()):\n", paste(utils::capture.output(print(tg)), collapse = "\n"))
  }
  invisible(out)
}

# Internal: scenes.csv with the result of the geometry check, written only when something changed: screen_cube()
# screens again when it is newer than the screening
write_geometry_scenes <- function(cube, s, s_old) {
  same <- function(a, b) !is.null(a) && length(a) == length(b) && isTRUE(all(as.numeric(a) == as.numeric(b)))
  if (same(s_old$geom_ok, s$geom_ok) && same(s_old$shift_x, s$shift_x) && same(s_old$shift_y, s$shift_y)) return(invisible(FALSE))
  utils::write.csv(s, file.path(cube$dir, "scenes.csv"), row.names = FALSE)
  unlink(file.path(cube$dir, "shift_pending.rds"))
  if (file.exists(file.path(cube$dir, "screen.rds")))
    message("The cube's scenes changed after screening: screen_cube() screens again, and the later steps ",
            "(cluster_pixels(), sensor_offsets(), cluster_priors(), ...) must be rerun")
  invisible(TRUE)
}

# Internal: the geometry of the scenes from snowman's check (locate_landsat(), version 0.3.0 or later): geometry.csv and
# geom_ok in scenes.csv. snowman has put displaced scenes in place in the images and has set aside the old Tier 2 scenes
# without a place, so every scene of its table is used. What is left of the offset (geo_x, geo_y) is the
# measurement that geometry_vectors() needs.
snowman_geometry <- function(cube, tier2 = "test") {
  sc <- cube$scenes
  if (any(c(sc$shift_x, sc$shift_y) != 0, na.rm = TRUE))
    stop("This cube holds whole-pixel shifts of ruska's own geometry check, and snowman has checked the images since: ",
         "run build_cube(), which makes the cube again from the corrected images", call. = FALSE)
  tier <- ifelse(grepl("_T2_", sc$file), "T2", ifelse(grepl("_T1_", sc$file), "T1", NA))
  new <- is.na(sc$geo_version)
  ok <- !(tier2 == "drop" & tier %in% "T2")
  out <- data.frame(layer = sc$layer, date = sc$date, sensor = sc$sensor, tier = tier, geo_status = sc$geo_status, n = NA_integer_,
                    r = NA_real_, r_hp = NA_real_, peak = NA_real_, ref = NA, ok = ok,
                    reason = ifelse(!ok, "Tier 2", ifelse(new, "not checked by snowman yet",
                                                          ifelse(sc$geo_status %in% "unverified", "place not verified", ""))),
                    shift_est_x = sc$geo_x, shift_est_y = sc$geo_y, shift_gain = NA_real_, shift_x = 0, shift_y = 0,
                    z = sc$geo_z, source = "snowman")
  utils::write.csv(out, file.path(cube$dir, "geometry.csv"), row.names = FALSE)
  s <- s_old <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  s$geom_ok <- out$ok
  s$shift_x <- s$shift_y <- 0L
  write_geometry_scenes(cube, s, s_old)
  if (any(new)) warning(sum(new), " scene(s) have been added since snowman checked the geolocation: run snowman::locate_landsat() ",
                        "again before building the cube (they are used as they are)", call. = FALSE)
  message("Geometry: ", nrow(out), " scenes, checked by snowman (", sum(sc$geo_status %in% "relocated"), " were displaced and are in ",
          "place now, ", sum(sc$geo_status %in% "unverified"), " not verified)", if (any(!ok)) paste0("; ", sum(!ok), " Tier 2 dropped"))
  out
}

# Internal: moves the given scenes' layers by whole pixels in every per-scene cube file. The scene's content
# was dx columns east and dy rows south of where it belongs, so out[r, c] = in[r + dy, c + dx]; cells moved
# in from outside the image are NA.
shift_cube_layers <- function(cube, layers, dx, dy, memmax = 1, skip = character(0)) {
  cube <- open_cube(cube)
  nr <- cube$meta$nrow
  nc <- cube$meta$ncol
  ns <- nrow(cube$scenes)
  S <- max(abs(c(dx, dy)))
  vars <- cube$meta$variables
  vars <- vars[file.exists(file.path(cube$dir, paste0(vars, ".tif")))]
  wopt <- cube_gdal_options()
  pend_f <- file.path(cube$dir, "shift_pending.rds")
  for (v in setdiff(vars, skip)) {
    f <- file.path(cube$dir, paste0(v, ".tif"))
    src <- terra::rast(f)
    if (terra::nlyr(src) != ns) next
    int2 <- v %in% cube$meta$settings$bands
    tmp <- file.path(cube$dir, paste0(v, "_shift_tmp.tif"))
    out <- terra::rast(src)
    terra::writeStart(out, tmp, overwrite = TRUE, datatype = if (int2) "INT2U" else "INT1U",
                      NAflag = if (int2) 0 else 255, gdal = wopt)
    # the read rows, the written block and terra's own copy (~4 copies of 8-byte values): a 333 x 333 site
    # with 993 scenes was killed holding the whole file twice
    rows_per <- max(1, min(nr, floor(memmax * 1e9 / (4 * 8 * ns * nc)) - 2 * S))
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
    if (file.exists(pend_f)) {
      p <- readRDS(pend_f)
      p$done <- unique(c(p$done, v))
      saveRDS(p, pend_f)
    }
  }
  invisible(TRUE)
}

# Internal: finishes shifts that a stopped geometry_check() left half-done (shift_pending.rds: the scenes and
# shifts, and the files already shifted), then records them in scenes.csv.
finish_pending_shifts <- function(cube, memmax = 1) {
  cube <- open_cube(cube)
  pend_f <- file.path(cube$dir, "shift_pending.rds")
  unlink(list.files(cube$dir, pattern = "_shift_tmp\\.tif$", full.names = TRUE))
  if (!file.exists(pend_f)) return(invisible(FALSE))
  p <- readRDS(pend_f)
  message("Finishing the whole-pixel shifts of ", length(p$layers), " scenes left by a stopped run (",
          length(p$done), " files done)")
  shift_cube_layers(cube, p$layers, p$dx, p$dy, memmax = memmax, skip = p$done)
  s <- utils::read.csv(file.path(cube$dir, "scenes.csv"), stringsAsFactors = FALSE)
  if (is.null(s$shift_x)) s$shift_x <- s$shift_y <- 0L
  s$shift_x[p$layers] <- s$shift_x[p$layers] + p$dx
  s$shift_y[p$layers] <- s$shift_y[p$layers] + p$dy
  utils::write.csv(s, file.path(cube$dir, "scenes.csv"), row.names = FALSE)
  unlink(pend_f)
  invisible(TRUE)
}

# Internal: NA-aware local mean over a (2h + 1) x (2h + 1) window within each block of the geometry sample
# (rows of N: cells of nb blocks of nrw rows x ncl columns, row by row; columns: scenes). Cells with fewer than
# 5 values in the window get NA.
block_local_mean <- function(N, ncl, nrw, nb, h) {
  F <- is.finite(N)
  Z <- N
  Z[!F] <- 0
  F <- F * 1
  S <- C <- matrix(0, nrow(N), ncol(N))
  cc <- rep(seq_len(ncl), nrw)
  rr <- rep(seq_len(nrw), each = ncl)
  base <- rep((seq_len(nb) - 1) * ncl * nrw, each = ncl * nrw)
  for (dr in -h:h) for (dc in -h:h) {
    c2 <- cc + dc; r2 <- rr + dr
    ok <- rep(c2 >= 1 & c2 <= ncl & r2 >= 1 & r2 <= nrw, nb)
    src <- base + rep((r2 - 1) * ncl + c2, nb)
    i <- which(ok)
    S[i, ] <- S[i, ] + Z[src[i], , drop = FALSE]
    C[i, ] <- C[i, ] + F[src[i], , drop = FALSE]
  }
  out <- S / C
  out[C < 5] <- NA
  out
}

#' Systematic sub-pixel position offsets of the sensor classes
#'
#' From the offset of each scene (geometry.csv, see [geometry_check()]), the median remaining offset of each
#' sensor class (see the classes of [sensor_offsets()]) relative to the nominal-time OLI class: estimate minus
#' the whole-pixel shift already applied, minus the OLI class's median, over the accepted Tier 1 scenes in which it is
#' known well. The offsets are measured by `snowman::locate_landsat()` (version 0.3.0 or later) on the fine pattern of the
#' near infrared, for all Tier 1 TM scenes and the 40 clearest of each later sensor in the snow-free season; scenes with
#' a match height of at least `min_z` and little snow are used. On real OLI scenes moved by known parts of a pixel this
#' measurement was right to 0.010-0.015 pixels (0.3-0.5 m; RMSE), against 0.03-0.11 pixels for ruska's own
#' ([geometry_check()], used at sites without snowman's; scenes with at least `min_px` clear sampled pixels), which
#' finds only 70-90 % of a small shift at most sites. Measured on the red, green and shortwave-infrared bands and on
#' NDVI, the offsets of a sensor were the same to about 1 m (11 test sites; evening passes of Landsat 8-9 in the high
#' Arctic to 2-6 m, because their light comes from another side).
#' Over the nine test sites these offsets are about 1-5 m, mostly stable over the eras of one sensor (so a
#' property of the sensor's processing, not of time), with exceptions that the classes catch (late Landsat 7,
#' early TM). Each median is shrunk towards 0 by max(0, 1 - se^2 / v^2) (se = 1.2533 MAD / sqrt(n) per axis),
#' classes with fewer than `min_scenes` scenes get none, and the reference class (OLI) none by definition.
#'
#' A scene whose content lies v pixels east / south of where it belongs shows at pixel c the ground of c - v, so
#' an index reads y(c) - grad(y) . v: at a sharp edge (snowbed, shore, treeline; NDVI changing 0.3 over one
#' 30 m pixel) a 4 m offset is ~0.04 NDVI, and as the shares of the sensors change over the decades it becomes
#' a false trend along edges. The pixel models add grad(baseline) . v back to each observation (no resampling;
#' [sensor_offsets()] `geometry`).
#'
#' @param cube A cube directory or object.
#' @param min_px Least clear sampled pixels of a scene (default 2000; ruska's own check).
#' @param min_scenes Least scenes of a class (default 10).
#' @param min_z Least height of the match of a scene (default 12; snowman's check).
#' @param max_snow Largest share of snow in a scene (default 0.2; snowman's check).
#' @return A data frame (sensor, n, dx, dy, dx_se, dy_se, dx_raw, dy_raw; pixels, east and south), or NULL when
#'   geometry.csv has no shift estimates.
#' @export
geometry_vectors <- function(cube, min_px = 2000, min_scenes = 10, min_z = 12, max_snow = 0.2) {
  cube <- open_cube(cube)
  f <- file.path(cube$dir, "geometry.csv")
  if (!file.exists(f)) return(NULL)
  g <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (is.null(g$shift_est_x) || is.null(g$shift_est_y)) return(NULL)
  sc <- cube$scenes
  cls <- sensor_class(sc)
  g$cls <- cls[match(g$layer, sc$layer)]
  for (nm in c("shift_x", "shift_y")) if (is.null(g[[nm]])) g[[nm]] <- 0
  g$shift_x[is.na(g$shift_x)] <- 0
  g$shift_y[is.na(g$shift_y)] <- 0
  by_snowman <- any(g$source %in% "snowman")
  sharp <- if (by_snowman) is.finite(g$z) & g$z >= min_z else is.finite(g$n) & g$n >= min_px
  use <- (is.null(g$tier) | g$tier %in% "T1") & g$ok %in% TRUE & is.finite(g$shift_est_x) & is.finite(g$shift_est_y) &
    sharp & !is.na(g$cls)
  # snowman measures whole scenes: those with little snow, as the pixels that the models use (under snow the pattern is
  # mostly the shading of the terrain, which moves with the sun). At most `max_snow` snow, or the site's lowest share + 0.1
  # (glaciers)
  if (by_snowman && !is.null(sc$snow_fraction)) {
    snow <- sc$snow_fraction[match(g$layer, sc$layer)]
    if (any(use & is.finite(snow))) {
      lim <- max(max_snow, stats::quantile(snow[use], 0.1, na.rm = TRUE, names = FALSE) + 0.1)
      use <- use & (is.na(snow) | snow <= lim)
    }
  }
  g <- g[use, , drop = FALSE]
  if (!nrow(g)) return(NULL)
  g$rx <- g$shift_est_x - g$shift_x
  g$ry <- g$shift_est_y - g$shift_y
  # relative to the reference class: its own median is not exactly 0 (the reference scenes are OLI Tier 1
  # within +-15 d, including off-nominal ones, and each scene is left out of its own reference)
  oli <- g$cls == "OLI"
  if (sum(oli) >= min_scenes) {
    g$rx <- g$rx - stats::median(g$rx[oli])
    g$ry <- g$ry - stats::median(g$ry[oli])
  }
  out <- lapply(split(g, g$cls), function(q) {
    n <- nrow(q)
    mx <- stats::median(q$rx); my <- stats::median(q$ry)
    sx <- 1.2533 * stats::mad(q$rx) / sqrt(n); sy <- 1.2533 * stats::mad(q$ry) / sqrt(n)
    shr <- function(m, s) if (!is.finite(m) || m == 0) 0 else m * max(0, 1 - s^2 / m^2)
    data.frame(sensor = q$cls[1], n = n, dx = shr(mx, sx), dy = shr(my, sy), dx_se = sx, dy_se = sy,
               dx_raw = mx, dy_raw = my, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[out$n < min_scenes | out$sensor == "OLI", c("dx", "dy")] <- 0
  out
}

# Internal: the offsets of geometry_vectors() in metres, for the summary tables
sensor_positions <- function(geom, res) {
  m <- function(v, r) round(geom[[v]] * r, 2)
  data.frame(sensor = geom$sensor, n_scenes = geom$n, east_m = m("dx", res[1]), south_m = m("dy", res[2]),
             east_se_m = m("dx_se", res[1]), south_se_m = m("dy_se", res[2]), stringsAsFactors = FALSE)
}

# Internal: the misregistration correction of the pixels of rows row..row+nrows-1 at the given scenes
# (pixel x scene): -(grad(baseline of v) . v_s), with v_s the sensor class's offset (pixels east / south) and
# the gradient from central differences of the stage-1 baselines of neighbouring pixels (one-sided at the
# image edges and next to pixels without a baseline, 0 where neither neighbour has one). NULL when no class of
# these scenes has an offset.
geometry_correction <- function(cube, geom, v, sens, Xb, row, nrows, k) {
  if (is.null(geom) || !nrow(geom)) return(NULL)
  vx <- geom$dx[match(sens, geom$sensor)]; vy <- geom$dy[match(sens, geom$sensor)]
  vx[!is.finite(vx)] <- 0; vy[!is.finite(vy)] <- 0
  if (all(vx == 0 & vy == 0)) return(NULL)
  r <- terra::rast(file.path(cube$dir, "baseline.tif"))
  nr <- terra::nrow(r); nc <- terra::ncol(r)
  r0 <- max(1, row - 1); r1 <- min(nr, row + nrows)
  nm <- paste0(v, sprintf("_c%02d", seq_len(k)))
  cf <- terra::values(r[[nm]], row = r0, nrows = r1 - r0 + 1, mat = TRUE)
  nh <- r1 - r0 + 1
  idx <- function(i, j) (i - 1) * nc + j
  ii <- rep(row:(row + nrows - 1) - r0 + 1, each = nc)
  jj <- rep(seq_len(nc), nrows)
  ok <- is.finite(rowSums(cf))
  cf[!ok, ] <- 0
  diff1 <- function(ia, ja, ib, jb) {
    # derivative from a (minus side) to b (plus side) over d pixels, falling back to one side
    a_ok <- ia >= 1 & ia <= nh & ja >= 1 & ja <= nc
    b_ok <- ib >= 1 & ib <= nh & jb >= 1 & jb <= nc
    ia2 <- pmin(pmax(ia, 1), nh); ja2 <- pmin(pmax(ja, 1), nc)
    ib2 <- pmin(pmax(ib, 1), nh); jb2 <- pmin(pmax(jb, 1), nc)
    a_ok <- a_ok & ok[idx(ia2, ja2)]; b_ok <- b_ok & ok[idx(ib2, jb2)]
    c0 <- idx(ii, jj)
    A <- cf[idx(ia2, ja2), , drop = FALSE]; B <- cf[idx(ib2, jb2), , drop = FALSE]; C <- cf[c0, , drop = FALSE]
    out <- matrix(0, length(ii), k)
    both <- a_ok & b_ok & ok[c0]
    out[both, ] <- (B[both, ] - A[both, ]) / 2
    ob <- !a_ok & b_ok & ok[c0]
    out[ob, ] <- B[ob, ] - C[ob, ]
    oa <- a_ok & !b_ok & ok[c0]
    out[oa, ] <- C[oa, ] - A[oa, ]
    out
  }
  gx <- diff1(ii, jj - 1, ii, jj + 1)
  gy <- diff1(ii - 1, jj, ii + 1, jj)
  -((gx %*% t(Xb)) * matrix(vx, length(ii), length(vx), byrow = TRUE) +
      (gy %*% t(Xb)) * matrix(vy, length(ii), length(vy), byrow = TRUE))
}
