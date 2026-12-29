#' Markdown report of the results of a site (kinos and ruska)
#'
#' Reads the result files that kinos and ruska have written for one site and writes a readable
#' markdown report with figures: first a table of quality flags and the data behind the results
#' (scenes, masks, geolocation, sensor correction, model skill, convergence, warnings), then the
#' main results: snow (kinos), greenness trends and their eras, browning and recovery, treeline and
#' the drivers of change, and how much of the change the weather explains. Details (sensor offsets,
#' warnings in full, run times, versions) come last.
#'
#' The function checks which files exist and plans the report from them, so it works when only kinos
#' or only ruska has been run, and when single steps were left out: a section whose files are missing
#' is skipped and listed under "Not available", and a section that fails while it is built is noted
#' in the report instead of stopping it. It reads tables and, for the maps, rasters that it
#' aggregates to a few hundred pixels across, so even the large result rasters are no problem. It
#' also finds a folder that was gathered for sharing (small files whole, large rasters as previews in
#' `pipeline/preview/`).
#'
#' Nothing is recomputed: the numbers are those of the result tables, with the periods they cover.
#' Standard errors (SE) are the ones the packages report; they leave out shared errors that cannot
#' be estimated, so read a trend with its z value and the quality flags beside it.
#'
#' @param site The site folder (`<base>/<site>`, with `kinos/` and / or `ruska/` inside it). A ruska
#'   cube, its folder or the `kinos/` or `ruska/` folder of the site also work.
#' @param out_dir Folder of the report (default `<site>/report`); the figures go to `figures/` in it.
#' @param file Name of the markdown file (default `report.md`).
#' @param title Title of the report (default: "Results of <site>").
#' @param var Vegetation index of the greenness sections (default `"ndvi"`).
#' @param figures Draw the figures (default TRUE; FALSE gives tables only).
#' @param maps Draw the maps (default TRUE; they need the result rasters).
#' @param map_px Longest side of the maps in pixels (rasters are aggregated to this; default 240).
#' @param html Also write a single self-contained html file next to the markdown (default TRUE): the
#'   figures are embedded in the page, so it can be emailed or shared on its own, and printed to PDF
#'   from a browser.
#' @param quiet Do not print progress messages.
#' @return The path of the markdown report (invisibly), with attributes `html` (the html file or NULL), `flags` (the quality flags as a data
#'   frame, also written as `quality_flags.csv` beside the report, which [collect_summaries()] binds over
#'   sites) and `missing` (the sections that were left out and the files they needed).
#' @examples
#' \dontrun{
#' report_results("/scratch/project_2018604/snowman/kilpisjarvi")
#' report_results("report_inputs_rastigaisa")   # a gathered folder works too
#' }
#' @export
report_results <- function(site, out_dir = NULL, file = "report.md", title = NULL, var = "ndvi",
                           figures = TRUE, maps = TRUE, map_px = 240, html = TRUE, quiet = FALSE) {
  root <- rr_root(site)
  name <- basename(root)
  if (is.null(out_dir)) out_dir <- file.path(root, "report")
  dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
  cx <- new.env(parent = emptyenv())
  cx$root <- root; cx$out <- out_dir; cx$figdir <- file.path(out_dir, "figures")
  cx$figures <- isTRUE(figures); cx$maps <- isTRUE(maps) && isTRUE(figures)
  cx$map_px <- map_px; cx$var <- var; cx$quiet <- isTRUE(quiet)
  cx$buf <- character(); cx$flags <- list(); cx$missing <- list(); cx$used <- character()
  cx$nsec <- 0L; cx$cache <- list(); cx$site <- name
  cx$has_kinos <- dir.exists(file.path(root, "kinos"))
  cx$has_ruska <- dir.exists(file.path(root, "ruska"))
  if (!cx$has_kinos && !cx$has_ruska) stop("Neither kinos/ nor ruska/ found in ", root)
  if (is.null(title)) title <- paste("Results of", name)

  secs <- list(
    list("site", "Site and data", rr_sec_site),
    list("snow", "Snow (kinos)", rr_sec_snow),
    list("snowdrv", "What drives the snow change (kinos)", rr_sec_snow_drivers),
    list("green", "Greenness trends (ruska)", rr_sec_green),
    list("browning", "Browning and recovery (ruska)", rr_sec_browning),
    list("treeline", "Treeline and where greening happens", rr_sec_treeline),
    list("climate", "Weather and the greenness trend (ruska)", rr_sec_climate),
    list("appendix", "Appendix", rr_sec_appendix))
  body <- list()
  for (s in secs) {
    if (!cx$quiet) message("report_results: ", s[[2]])
    cx$sec <- character()
    cx$why <- NULL
    cx$cur <- s[[2]]
    err <- tryCatch({ s[[3]](cx); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(err)) {
      cx$sec <- c(cx$sec, paste0("_This part could not be built: ", err, "_"), "")
      rr_missing(cx, s[[2]], paste("error:", err))
    }
    body[[s[[1]]]] <- cx$sec
  }
  # the quality section is built last (it uses what the sections found) but comes first
  q <- rr_quality(cx)
  heads <- tryCatch(rr_headlines(cx), error = function(e) {
    rr_missing(cx, "In short", paste("error:", conditionMessage(e))); character() })
  out <- c(paste("#", title), "",
           paste0("_Site ", name, ". Report made ", format(Sys.time(), "%Y-%m-%d %H:%M"),
                  " from the files of ", paste(c(if (cx$has_kinos) "kinos", if (cx$has_ruska) "ruska"),
                                                collapse = " and "), "._"), "",
           heads, q)
  n <- 2L
  for (s in secs) {
    b <- body[[s[[1]]]]
    if (length(b) <= 0) next
    out <- c(out, paste0("## ", n, ". ", s[[2]]), "", b); n <- n + 1L
  }
  out <- c(out, rr_not_available(cx))
  path <- file.path(out_dir, file)
  writeLines(out, path)
  hpath <- NULL
  if (isTRUE(html)) {
    hpath <- sub("\\.md$", ".html", path)
    if (identical(hpath, path)) hpath <- paste0(path, ".html")
    writeLines(rr_md2html(out, title, out_dir), hpath, useBytes = TRUE)
  }
  if (!cx$quiet) message("report_results: wrote ", path, if (!is.null(hpath)) paste0(" and ", hpath))
  fl <- if (length(cx$flags)) do.call(rbind, lapply(cx$flags, as.data.frame, stringsAsFactors = FALSE)) else NULL
  miss <- if (length(cx$missing)) do.call(rbind, lapply(cx$missing, as.data.frame, stringsAsFactors = FALSE)) else NULL
  # the flags as a table too: with hundreds of sites, sites are left out or weighted by rule, not by reading
  if (!is.null(fl)) utils::write.csv(cbind(site = name, fl), file.path(out_dir, "quality_flags.csv"), row.names = FALSE)
  structure(path, html = hpath, flags = fl, missing = miss)
}

# ---- infrastructure ---------------------------------------------------------------------------

rr_root <- function(site) {
  d <- if (inherits(site, "ruska_cube")) site$dir else site
  d <- normalizePath(sub("/+$", "", d), mustWork = FALSE)
  b <- basename(d)
  if (grepl("^cube", b)) d <- dirname(dirname(d))
  else if (b %in% c("ruska", "kinos")) d <- dirname(d)
  d
}

rr_path <- function(cx, rel, preview = FALSE) {
  p <- file.path(cx$root, rel)
  if (file.exists(p)) return(p)
  if (preview) {
    q <- file.path(cx$root, "pipeline", "preview", gsub("/", "__", rel, fixed = TRUE))
    if (file.exists(q)) return(q)
  }
  NA_character_
}

rr_has <- function(cx, rel) !is.na(rr_path(cx, rel))

rr_csv <- function(cx, rel) {
  if (!is.null(cx$cache[[rel]])) return(cx$cache[[rel]])
  p <- rr_path(cx, rel)
  if (is.na(p)) return(NULL)
  d <- tryCatch(utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE),
                error = function(e) NULL)
  if (!is.null(d)) cx$used <- c(cx$used, rel)
  cx$cache[[rel]] <- d
  d
}

rr_lines <- function(cx, rel) {
  p <- rr_path(cx, rel)
  if (is.na(p)) return(NULL)
  cx$used <- c(cx$used, rel)
  tryCatch(readLines(p, warn = FALSE), error = function(e) NULL)
}

rr_missing <- function(cx, what, files) {
  cx$missing[[length(cx$missing) + 1L]] <- list(part = what, files = paste(files, collapse = ", "))
}

# TRUE when all files exist; else records what is missing
rr_need <- function(cx, part, rels) {
  ok <- vapply(rels, function(r) rr_has(cx, r), TRUE)
  if (!all(ok)) rr_missing(cx, part, rels[!ok])
  all(ok)
}

rr_add <- function(cx, ...) {
  if (!is.null(cx$why)) { cx$sec <- c(cx$sec, paste0("_Why: ", cx$why, "_"), ""); cx$why <- NULL }
  cx$sec <- c(cx$sec, ...); invisible(NULL)
}
# a motivation line is held back and written just before the next content, so it only appears when
# the result it introduces exists
rr_why <- function(cx, txt) { cx$why <- txt; invisible(NULL) }
rr_h3 <- function(cx, txt) {
  w <- cx$why; cx$why <- NULL
  rr_add(cx, paste0("### ", txt), "")
  cx$why <- w
  invisible(NULL)
}
rr_p <- function(cx, ...) rr_add(cx, paste0(...), "")

rr_fmt <- function(x, d = 3) {
  if (length(x) != 1L) return(vapply(x, rr_fmt, "", d))
  if (is.na(x)) return("–")
  if (!is.finite(x)) return(as.character(x))
  if (x == 0) return("0")
  y <- signif(x, d)
  if (abs(y) >= 1e5 || abs(y) < 1e-4) return(format(y, scientific = TRUE, digits = d))
  s <- format(y, scientific = FALSE, digits = d, trim = TRUE)
  if (grepl("\\.", s)) s <- sub("\\.?0+$", "", s)
  s
}

rr_table <- function(df, d = 3) {
  if (is.null(df) || !nrow(df)) return(character())
  cols <- lapply(df, function(col) {
    if (is.numeric(col)) vapply(col, rr_fmt, "", d)
    else { v <- as.character(col); v[is.na(v)] <- "–"; gsub("\\|", "/", v) }
  })
  m <- do.call(cbind, cols)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(m, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
}

rr_tab <- function(cx, df, d = 3, caption = NULL) {
  if (is.null(df) || !nrow(df)) return(invisible(NULL))
  if (!is.null(caption)) rr_add(cx, paste0("**", caption, "**"), "")
  rr_add(cx, rr_table(df, d))
}

rr_png <- function(cx, name, w, h, draw, caption) {
  if (!cx$figures) return(invisible(FALSE))
  path <- file.path(cx$figdir, paste0(name, ".png"))
  err <- NULL
  ok <- tryCatch({
    grDevices::png(path, width = w, height = h, units = "in", res = 110)
    on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    draw(); TRUE
  }, error = function(e) { err <<- conditionMessage(e); FALSE })
  try(grDevices::dev.off(), silent = TRUE)
  on.exit()
  if (!ok) {
    unlink(path)
    rr_missing(cx, paste("figure", name), paste("could not draw:", err))
    return(invisible(FALSE))
  }
  rr_add(cx, paste0("![", caption, "](figures/", name, ".png)"), paste0("_", caption, "_"), "")
  invisible(TRUE)
}

# a figure that ruska or kinos already made
rr_copyfig <- function(cx, rel, caption, name = NULL) {
  p <- rr_path(cx, rel)
  if (is.na(p)) { rr_missing(cx, caption, rel); return(invisible(FALSE)) }
  nm <- if (is.null(name)) basename(rel) else name
  if (!cx$figures) return(invisible(FALSE))
  file.copy(p, file.path(cx$figdir, nm), overwrite = TRUE)
  cx$used <- c(cx$used, rel)
  rr_add(cx, paste0("![", caption, "](figures/", nm, ")"), paste0("_", caption, "_"), "")
  invisible(TRUE)
}

# ---- maps -------------------------------------------------------------------------------------

rr_raster <- function(cx, rel) {
  if (!cx$maps) return(NULL)
  p <- rr_path(cx, rel, preview = TRUE)
  if (is.na(p)) return(NULL)
  r <- tryCatch(terra::rast(p), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  f <- ceiling(max(terra::nrow(r), terra::ncol(r)) / cx$map_px)
  if (f > 1) r <- tryCatch(terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE), error = function(e) r)
  cx$used <- c(cx$used, rel)
  r
}

rr_pal <- function(kind) {
  switch(kind,
         green = grDevices::colorRampPalette(c("#8c510a", "#d8b365", "#f5f5f5", "#5ab4ac", "#01665e")),
         snow = grDevices::colorRampPalette(c("#b2182b", "#ef8a62", "#f7f7f7", "#67a9cf", "#2166ac")),
         warm = grDevices::colorRampPalette(c("#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b")),
         seq = function(n) grDevices::hcl.colors(n, "YlGnBu", rev = FALSE),
         cat = function(n) grDevices::hcl.colors(n, "Dark 3"))
}

rr_image <- function(r, main, pal, sym = TRUE, zlim = NULL, unit = "") {
  m <- terra::as.matrix(r, wide = TRUE)
  m <- t(m[nrow(m):1, , drop = FALSE])
  v <- m[is.finite(m)]
  if (!length(v)) { graphics::plot.new(); graphics::title(main, cex.main = 0.9); return(invisible()) }
  if (is.null(zlim)) {
    q <- stats::quantile(v, c(0.02, 0.98))
    zlim <- if (sym) { a <- max(abs(q)); c(-a, a) } else q
    if (diff(zlim) == 0) zlim <- zlim + c(-1, 1)
  }
  m[is.finite(m) & m < zlim[1]] <- zlim[1]; m[is.finite(m) & m > zlim[2]] <- zlim[2]
  graphics::image(m, col = pal(100), zlim = zlim, axes = FALSE, asp = ncol(m) / nrow(m),
                  useRaster = TRUE, xlab = "", ylab = "")
  graphics::box(col = "grey60")
  graphics::title(main, cex.main = 0.9, line = 0.3)
  u <- graphics::par("usr")
  graphics::mtext(paste0(rr_fmt(zlim[1], 2), "  to  ", rr_fmt(zlim[2], 2), if (nzchar(unit)) paste0("  ", unit)),
                  side = 1, line = 0.4, cex = 0.7)
  invisible(zlim)
}

# maps in a grid; specs: list(layer name or regex, title, palette, sym)
rr_maps <- function(cx, name, rel, specs, caption, ncol = 2) {
  r <- rr_raster(cx, rel)
  if (is.null(r)) return(invisible(FALSE))
  nms <- names(r)
  pick <- lapply(specs, function(s) {
    i <- which(nms == s$layer)
    if (!length(i) && !is.null(s$regex)) i <- grep(s$regex, nms)
    if (length(i)) i[length(i)] else NA_integer_
  })
  keep <- !is.na(unlist(pick))
  if (!any(keep)) { rr_missing(cx, caption, paste(rel, "(layers not found)")); return(invisible(FALSE)) }
  specs <- specs[keep]; pick <- unlist(pick)[keep]
  n <- length(specs); nc <- min(ncol, n); nr <- ceiling(n / nc)
  asp <- terra::nrow(r) / terra::ncol(r)
  rr_png(cx, name, 3.4 * nc, 3.5 * nr * min(1.1, max(0.8, asp)), function() {
    op <- graphics::par(mfrow = c(nr, nc), mar = c(2, 0.5, 1.6, 0.5), oma = c(0, 0, 0, 0))
    on.exit(graphics::par(op))
    for (k in seq_len(n)) {
      s <- specs[[k]]
      rr_image(r[[pick[k]]], s$title, rr_pal(s$pal), sym = isTRUE(s$sym), unit = if (is.null(s$unit)) "" else s$unit)
    }
  }, caption)
}

# ---- small helpers on tables -------------------------------------------------------------------

rr_get <- function(d, ..., col = "value") {
  # first row of d where the named columns equal the values
  cond <- list(...)
  ok <- rep(TRUE, nrow(d))
  for (n in names(cond)) ok <- ok & (d[[n]] %in% cond[[n]])
  if (!any(ok)) return(NA)
  d[[col]][which(ok)[1]]
}

rr_kn <- function(cx, metric, series = NULL, section = NULL) {
  k <- rr_csv(cx, "kinos/summary/key_numbers.csv")
  if (is.null(k)) return(NA_real_)
  ok <- k$metric == metric
  if (!is.null(series)) ok <- ok & k$series %in% series
  if (!is.null(section)) ok <- ok & k$section %in% section
  if (!any(ok)) return(NA_real_)
  as.numeric(k$value[which(ok)[1]])
}

rr_pm <- function(est, se, d = 2) paste0(rr_fmt(est, d), " (", rr_fmt(se, 2), ")")

rr_status <- function(x) c(ok = "OK", check = "**CHECK**", fail = "**PROBLEM**", info = "–")[x]

rr_flag <- function(cx, area, check, status, value, note = "") {
  cx$flags[[length(cx$flags) + 1L]] <- list(area = area, check = check, status = status,
                                            value = value, note = note)
  invisible(NULL)
}

# How far kinos reports the snow measures at this site (results/diagnostics/reliability.csv): 2 all series, 1 only the
# reconstruction where the images carry it, 0 left out, with kinos' reason. No rows without the table (older kinos).
rr_snow_reported <- function(cx) {
  r <- rr_csv(cx, "kinos/results/diagnostics/reliability.csv")
  if (is.null(r) || !all(c("metric", "model_ok", "season_ok", "reason") %in% names(r)))
    return(data.frame(metric = character(), reported = integer(), reason = character(), label = character()))
  data.frame(metric = r$metric, reported = ifelse(!as.logical(r$season_ok), 0L, ifelse(as.logical(r$model_ok), 2L, 1L)),
             reason = r$reason, label = unname(c(sdd = "melt-out", onset = "snow onset", scd = "snow-covered days")[r$metric]),
             stringsAsFactors = FALSE)
}

# ---- 1. quality at a glance --------------------------------------------------------------------

rr_quality <- function(cx) {
  tryCatch(rr_flags_kinos(cx), error = function(e) rr_missing(cx, "quality flags (kinos)", conditionMessage(e)))
  tryCatch(rr_flags_ruska(cx), error = function(e) rr_missing(cx, "quality flags (ruska)", conditionMessage(e)))
  out <- c("## 1. Quality at a glance", "")
  if (!length(cx$flags)) {
    return(c(out, "_No quality files were found._", ""))
  }
  fl <- do.call(rbind, lapply(cx$flags, as.data.frame, stringsAsFactors = FALSE))
  nbad <- sum(fl$status %in% c("check", "fail"))
  out <- c(out, if (nbad == 0) "All checks passed."
                else paste0(nbad, " of ", sum(fl$status != "info"), " checks need attention (marked **CHECK** or **PROBLEM**)."),
           "", "_Why: results are only as good as the data and corrections behind them, so these checks come first; a flag tells which results to read with care._", "", "OK means within the usual range; CHECK means read the note before relying on the related results; PROBLEM means the related results should not be used as they are.", "")
  for (a in unique(fl$area)) {
    f <- fl[fl$area == a, , drop = FALSE]
    out <- c(out, paste0("**", a, "**"), "",
             rr_table(data.frame(Check = f$check, Status = unname(rr_status(f$status)), Value = f$value,
                                 Note = f$note, stringsAsFactors = FALSE)))
  }
  out
}

rr_flags_kinos <- function(cx) {
  k <- rr_csv(cx, "kinos/summary/key_numbers.csv")
  if (is.null(k)) return(invisible())
  A <- "Snow (kinos)"
  ns <- rr_kn(cx, "n_scenes")
  rm <- rr_csv(cx, "kinos/results/diagnostics/scenes_removed.csv")
  if (!is.na(ns)) rr_flag(cx, A, "Scenes used", "info", format(ns, big.mark = " "),
                          if (!is.null(rm)) paste(nrow(rm), "scenes removed as unreliable") else "")
  ar <- rr_kn(cx, "area"); aa <- rr_kn(cx, "analysed_area")
  if (!is.na(ar) && !is.na(aa)) {
    sh <- aa / ar
    rr_flag(cx, A, "Share of the landscape mapped", if (sh >= 0.7) "ok" else if (sh >= 0.4) "check" else "fail",
            paste0(round(100 * sh), " % (", rr_fmt(aa, 3), " of ", rr_fmt(ar, 3), " km2)"),
            "water, built-up land, glaciers and forest belt are left out")
  }
  sk <- rr_kn(cx, "skill_oof")
  if (!is.na(sk)) rr_flag(cx, A, "Daily snow model skill (out of fold)",
                          if (sk >= 0.4) "ok" else if (sk >= 0.2) "check" else "fail",
                          paste0("Brier skill ", rr_fmt(sk, 2), ", Brier ", rr_fmt(rr_kn(cx, "brier_oof"), 2)),
                          "skill against each pixel's own climatology, on years the model did not see")
  cv <- rr_csv(cx, "kinos/results/diagnostics/model_cv.csv")
  if (!is.null(cv) && "skill" %in% names(cv)) {
    mn <- min(cv$skill, na.rm = TRUE)
    rr_flag(cx, A, "Skill in the worst held-out fold", if (mn >= 0.3) "ok" else if (mn >= 0.15) "check" else "fail",
            paste0(rr_fmt(mn, 2), " (folds ", rr_fmt(min(cv$skill), 2), "-", rr_fmt(max(cv$skill), 2), ")"), "")
  }
  sr <- rr_snow_reported(cx)
  if (nrow(sr)) {
    part <- sr$label[sr$reported == 1]; no <- sr$label[sr$reported == 0]
    rr_flag(cx, A, "Snow measures reported", if (all(sr$reported == 2)) "ok" else "info",
            paste(c(if (any(sr$reported == 2)) paste(sr$label[sr$reported == 2], collapse = ", "),
                    if (length(part)) paste(paste(part, collapse = ", "), "only where the images carry it"),
                    if (length(no)) paste(paste(no, collapse = ", "), "left out")), collapse = "; "),
            paste(sr$reason[sr$reported < 2], collapse = "; "))
  }
  no_melt <- any(sr$metric == "sdd" & sr$reported == 0)
  mt <- rr_csv(cx, "kinos/results/diagnostics/skill_melt_timing.csv")
  if (!is.null(mt)) {
    r <- suppressWarnings(min(mt$r_anomaly, na.rm = TRUE)); e <- suppressWarnings(max(mt$mae_sdd, na.rm = TRUE))
    rr_flag(cx, A, "Melt-out timing", if (no_melt) "info" else if (r >= 0.8 && e <= 6) "ok" else if (r >= 0.6) "check" else "fail",
            paste0("anomaly r ", rr_fmt(r, 2), " or higher, mean error up to ", rr_fmt(e, 2), " d"),
            if (no_melt) "melt-out is not reported at this site" else "in early, intermediate and late melting pixels")
  }
  va <- rr_csv(cx, "kinos/results/maps/validation.csv")
  if (!is.null(va)) {
    v <- va[va$metric %in% setdiff(c("sdd", "scd"), sr$metric[sr$reported == 0]), , drop = FALSE]
    v <- v[v$method == "per_year" | !any(v$method == "per_year"), , drop = FALSE]
    if (nrow(v)) {
      ratio <- max(v$rmse_trend / v$sd_trend_observed, na.rm = TRUE)
      rr_flag(cx, A, "Annual maps vs the pixel trends", if (ratio < 0.75) "ok" else if (ratio < 1) "check" else "fail",
              paste0("trend error / trend spread ", rr_fmt(ratio, 2)),
              "below 1 means the maps resolve differences in trend between pixels")
    }
  }
  se <- rr_csv(cx, "kinos/results/diagnostics/sensor_effects.csv")
  if (!is.null(se) && nrow(se)) {
    s <- se[se$group != "OLI", , drop = FALSE]
    rr_flag(cx, A, "Sensor corrections of the snow maps", "info",
            paste(sprintf("%s level %s, edge %s", s$group, rr_fmt(s$level, 2), rr_fmt(s$edge, 2)), collapse = "; "),
            "relative to the reference sensor")
  }
  tl <- rr_kn(cx, "treeline_status")
  if (!is.na(tl)) rr_flag(cx, A, "Treeline", if (tl == 1) "ok" else "check",
                          c("climatic treeline found", "forest without a clear climatic treeline", "no forest")[tl],
                          if (tl != 1) "treeline results are less certain" else "")
}

rr_flags_ruska <- function(cx) {
  s <- rr_csv(cx, "ruska/summary/site.csv")
  if (is.null(s)) return(invisible())
  A <- "Greenness (ruska)"
  num <- function(n) suppressWarnings(as.numeric(s[[n]][1]))
  rr_flag(cx, A, "Scenes in the cube", "info", format(num("scenes"), big.mark = " "),
          paste0(s$first_date[1], " to ", s$last_date[1], "; ", gsub(";", ", ", s$sensors[1])))
  pm <- num("pass_masks"); kp <- num("kept_of_passed")
  if (!is.na(pm)) rr_flag(cx, A, "Pixel-dates kept", "info",
                          paste0(rr_fmt(100 * pm, 2), " % pass the masks, ", rr_fmt(100 * kp, 2), " % of those kept"),
                          "cloud, snow, shadow, haze and darkness screening")
  wf <- num("whole_scene_flag_share")
  if (!is.na(wf)) rr_flag(cx, A, "Scenes flagged as a whole", if (wf < 0.15) "ok" else if (wf < 0.3) "check" else "fail",
                          paste0(round(100 * wf), " %"), "")
  gm <- rr_csv(cx, "ruska/summary/provenance/geometry.csv")
  if (!is.null(gm) && any(gm$source %in% "snowman")) {
    unv <- sum(gm$geo_status %in% "unverified"); sh <- unv / nrow(gm)
    rr_flag(cx, A, "Geolocation of the scenes", if (sh < 0.15) "ok" else "check",
            paste0(nrow(gm), " scenes, checked by snowman; the place of ", unv, " (", round(100 * sh), " %) could not be verified"),
            paste0(sum(gm$geo_status %in% "relocated"), " were displaced and are in place now"))
  } else if (!is.null(gm) && "ok" %in% names(gm)) {
    bad <- sum(!as.logical(gm$ok), na.rm = TRUE); n <- nrow(gm)
    # failed for being untested (Tier 2 or no snowman match), not every scene whose reason mentions it
    unt <- if ("reason" %in% names(gm)) sum(!as.logical(gm$ok) & grepl("^untested", gm$reason), na.rm = TRUE) else 0
    sh <- bad / n
    rr_flag(cx, A, "Scenes rejected by the geometry check", if (sh < 0.15) "ok" else if (sh < 0.3) "check" else "fail",
            paste0(bad, " of ", n, " (", round(100 * sh), " %)"),
            paste0(unt, " of them untested (too few clear pixels to test); early Landsat 5 scenes are often misplaced"))
  }
  ms <- num("masked_share"); st <- num("static_share"); wk <- num("weak_share")
  rr_flag(cx, A, "Masked and non-vegetated land", "info",
          paste0("masked ", rr_fmt(100 * ms, 2), " %, static ", rr_fmt(100 * st, 2), " %, weak season ", rr_fmt(100 * wk, 2), " %"),
          "water, built-up land and fields are masked; static = bare ground")
  # timing that is not applicable (fit_pixels(max_timing_sd), fit_trends(): fewer than 3 in 4 pixels with a
  # repeating season; tropical mountains): the timing checks are not about any result, so they are info
  lt <- rr_csv(cx, "ruska/summary/landscape_trends.csv")
  tna <- !is.null(lt) && "note" %in% names(lt) &&
    any(grepl("timing not applicable", lt$note[!is.na(lt$var) & lt$var == cx$var & lt$metric == "spring_shift"]))
  tpd <- rr_csv(cx, "ruska/summary/trend_period.csv")
  tp_ok <- !is.null(tpd) && nrow(tpd) && isTRUE(as.logical(tpd$ok[1]))
  cv <- as.logical(s$priors_converged[1])
  rr_flag(cx, A, "Landscape timing model converged", if (isTRUE(cv)) "ok" else if (tna) "info" else "check",
          paste0(if (isTRUE(cv)) "yes" else "no", ", ", s$priors_passes[1], " passes"),
          if (isTRUE(cv)) "" else if (tna) "timing is not applicable at this site (no season that repeats between years); the level results do not depend on it" else
            "yearly shifts still moved in the last pass; rerun cluster_priors() with more passes")
  yr <- rr_csv(cx, "ruska/summary/years.csv")
  if (!is.null(yr)) {
    # within the trend period when there is one: the years before it take no part in the trends
    inp <- if (tp_ok) yr$season_year >= tpd$start[1] & yr$season_year <= tpd$end[1] else rep(TRUE, nrow(yr))
    yp <- yr[inp, , drop = FALSE]
    poor <- sum(yp$support_median < 5, na.rm = TRUE); n <- sum(!is.na(yp$support_median))
    rr_flag(cx, A, "Season-years with few observations", if (poor / n < 0.2) "ok" else if (poor / n < 0.6) "check" else "fail",
            paste0(poor, " of ", n, if (tp_ok) paste0(" (", tpd$start[1], "-", tpd$end[1], ")") else "",
                   " have a median pixel with fewer than 5 kept observations"),
            "these years rest on the cluster priors; early Landsat records are sparse")
    # spring and autumn apart: northern autumns are often too poorly seen for a yearly shift, which leaves the
    # springs and the level results untouched
    for (ph in c("spring", "autumn")) {
      d <- as.logical(yp[[paste0(ph, "_determined")]])
      nd <- sum(!is.na(d))
      if (!nd) next
      ud <- sum(!d, na.rm = TRUE) / nd
      rr_flag(cx, A, paste("Yearly", ph, "shifts determined"),
              if (tna) "info" else if (ud < 0.25) "ok" else if (ud < 0.5 || ph == "autumn") "check" else "fail",
              paste0(sum(d, na.rm = TRUE), " of ", nd, " season-years"),
              if (tna) "timing is not applicable at this site" else
                paste0("the others get the value of the line through these years and give no trend information",
                       if (ph == "autumn") "; the level results do not depend on them"))
    }
  }
  if (!is.null(tpd) && nrow(tpd)) {
    rr_flag(cx, A, "Trend period", if (tp_ok) "info" else "fail",
            if (tp_ok) paste0(tpd$start[1], "-", tpd$end[1]) else "no trends",
            tpd$reason[1])
  }
  ts <- rr_csv(cx, "ruska/summary/timing_support.csv")
  if (!is.null(lt) && "reliable" %in% names(lt)) {
    sel <- !as.logical(lt$reliable) & !is.na(lt$var) & lt$var == cx$var
    if ("note" %in% names(lt)) sel <- sel & is.na(lt$note)              # not applicable: said elsewhere
    bad <- unique(lt$metric[sel])
    rr_flag(cx, A, "Timing trends supported by early years", if (tna) "info" else if (!length(bad)) "ok" else "check",
            if (tna) "timing not applicable" else if (!length(bad)) "all metrics" else paste("not reliable:", paste(bad, collapse = ", ")),
            if (tna) "no green-up, senescence or peak-day trends at this site" else if (!is.null(ts))
              paste0("springs mostly determined from ", ts$first_mostly_determined_year[ts$phase == "spring"][1]) else "")
  }
  so <- rr_csv(cx, "ruska/summary/sensor_offsets.csv")
  if (!is.null(so)) {
    o <- so[so$var == cx$var, , drop = FALSE]
    if (nrow(o)) {
      zmax <- suppressWarnings(max(abs(o$prior_z), na.rm = TRUE))
      priorOnly <- o$sensor[o$offset_source %in% c("prior")]
      rr_flag(cx, A, "Sensor offsets (Landsat harmonisation)",
              if (length(priorOnly) || (is.finite(zmax) && zmax > 2.5)) "check" else "ok",
              paste(sprintf("%s %s", o$sensor, rr_fmt(o$offset, 2)), collapse = ", "),
              paste0("NDVI at level 0.5 relative to ", o$reference[1],
                     if (length(priorOnly)) paste0("; ", paste(priorOnly, collapse = ", "), " from the global prior only") else "",
                     if (is.finite(zmax) && zmax > 2.5) paste0("; local pairs differ from the prior (z ", rr_fmt(zmax, 2), ")") else ""))
    }
  }
  td <- rr_lines(cx, "ruska/summary/diagnostics/trend_diagnostics.txt")
  if (!is.null(td)) {
    i <- grep("^Flags:", td)
    fl <- if (length(i)) sub("^\\s*-\\s*", "", grep("^\\s*-\\s", td[(i[1] + 1):length(td)], value = TRUE)) else character()
    rr_flag(cx, A, "Harmonisation diagnostics", if (length(fl)) "check" else "ok",
            if (length(fl)) paste(length(fl), "flag(s)") else "no flags",
            if (length(fl)) paste(substr(fl, 1, 160), collapse = " | ") else "")
  }
  hz <- rr_csv(cx, "ruska/summary/diagnostics/haze_episodes.csv")
  if (!is.null(hz)) rr_flag(cx, A, "Possible haze episodes", if (nrow(hz) == 0) "ok" else "check",
                            paste0(nrow(hz), " episode(s)"),
                            if (nrow(hz)) paste(paste0(hz$start, " to ", hz$end), collapse = "; ") else "")
  w <- rr_lines(cx, "ruska/summary/warnings.txt")
  if (!is.null(w)) {
    w <- w[nzchar(w)]
    rr_flag(cx, A, "Warnings of the site report", if (length(w)) "check" else "ok",
            paste0(length(w), " warning(s)"), if (length(w)) "listed in the appendix" else "")
  }
}

# ---- headlines ---------------------------------------------------------------------------------

rr_headlines <- function(cx) {
  h <- character()
  lt <- rr_csv(cx, "kinos/results/landscape_trends.csv")
  if (!is.null(lt)) {
    g <- function(m, s = "recon") lt[lt$series == s & lt$metric == m, , drop = FALSE]
    d <- g("snow_days"); m50 <- g("melt50")
    m50 <- m50[is.finite(m50$trend_per_decade), , drop = FALSE]        # left out where the snow comes and goes
    if (nrow(d) && is.finite(d$trend_per_decade)) h <- c(h, paste0("- **Snow:** snow cover lasts ", rr_fmt(d$mean, 3), " days a year on average, ",
                                  rr_fmt(abs(d$trend_per_decade), 2), " days per decade ", if (d$trend_per_decade < 0) "less" else "more",
                                  " (SE ", rr_fmt(d$se, 2), ", ", d$first, "-", d$last, ")",
                                  if (nrow(m50)) paste0("; half of the snow is gone ", rr_fmt(abs(m50$trend_per_decade), 2),
                                                        " days per decade ", if (m50$trend_per_decade < 0) "earlier" else "later") else "", "."))
  }
  g <- rr_csv(cx, "ruska/summary/landscape_trends.csv")
  if (!is.null(g)) {
    v <- g[!is.na(g$var) & g$var == cx$var, , drop = FALSE]
    one <- function(m) v[v$metric == m, , drop = FALSE]
    mean_ <- one("mean"); pk <- one("peak"); sp <- one("spring_shift")
    if (nrow(mean_)) {
      txt <- paste0(toupper(cx$var), " season mean ", rr_fmt(mean_$trend, 2), " per decade (SE ", rr_fmt(mean_$se, 2), ", z ", rr_fmt(mean_$z, 2), ")")
      if (nrow(pk)) txt <- paste0(txt, ", peak ", rr_fmt(pk$trend, 2), " (z ", rr_fmt(pk$z, 2), ")")
      if (nrow(sp) && is.finite(sp$trend)) {
        txt <- paste0(txt, "; green-up ", rr_fmt(abs(sp$trend), 2), " days per decade ", if (sp$trend < 0) "earlier" else "later", " (z ", rr_fmt(sp$z, 2), ")")
      } else if (nrow(sp) && "note" %in% names(sp) && !is.na(sp$note)) {
        txt <- paste0(txt, "; no green-up trend (", sp$note, ")")
      }
      h <- c(h, paste0("- **Greenness:** ", txt, " over ", mean_$period_start, "-", mean_$period_end, "."))
    }
  }
  cl <- rr_csv(cx, "ruska/summary/climate_landscape_ndvi.csv")
  if (!is.null(cl)) {
    s <- cl[cl$response == "spring_shift" & as.logical(cl$selected), , drop = FALSE]
    if (nrow(s)) h <- c(h, paste0("- **Weather:** of the spring shift of ", rr_fmt(s$trend_obs[1], 2), " d/decade the weather explains ",
                                  rr_fmt(s$trend_climate[1], 2), " (terms: ", s$terms[1], ")."))
  }
  da <- rr_csv(cx, "ruska/summary/drop_area_relchange_ndvi.csv")
  if (!is.null(da) && nrow(da)) {
    # new events of the year, where the table tells them from pixels still down from an earlier one
    new <- !is.null(da$area_new_ha)
    ar <- if (new) da$area_new_ha else da$area_ha
    i <- which.max(ar)
    if (ar[i] > 0) h <- c(h, paste0("- **Browning:** the largest area with a ", if (new) "new " else "", "significant NDVI drop is in ", da$season_year[i], " (",
                                    rr_fmt(ar[i], 3), " ha, ", rr_fmt(100 * da$share[i] * ar[i] / max(da$area_ha[i], 1e-9), 2), " % of the pixels tested)."))
  }
  if (length(cx$flags)) {
    fl <- do.call(rbind, lapply(cx$flags, as.data.frame, stringsAsFactors = FALSE))
    bad <- fl[fl$status %in% c("check", "fail"), , drop = FALSE]
    h <- c(h, if (nrow(bad)) paste0("- **Quality:** ", nrow(bad), " check(s) need attention: ", paste(tolower(bad$check), collapse = "; "), ".")
              else "- **Quality:** all checks passed.")
  }
  if (!length(h)) return(character())
  c("**In short**", "", h, "")
}

rr_not_available <- function(cx) {
  if (!length(cx$missing)) return(character())
  m <- do.call(rbind, lapply(cx$missing, as.data.frame, stringsAsFactors = FALSE))
  m <- m[!duplicated(m), , drop = FALSE]
  c("## Not available", "",
    "Parts of the report that were left out because their files were missing or could not be read:", "",
    rr_table(data.frame(Part = m$part, Files = m$files, stringsAsFactors = FALSE)))
}

# ---- 2. site and data --------------------------------------------------------------------------

rr_sec_site <- function(cx) {
  k <- rr_csv(cx, "kinos/summary/key_numbers.csv")
  s <- rr_csv(cx, "ruska/summary/site.csv")
  if (is.null(k) && is.null(s)) { rr_missing(cx, "Site and data", c("kinos/summary/key_numbers.csv", "ruska/summary/site.csv")); return() }
  rows <- list()
  add <- function(a, b) rows[[length(rows) + 1L]] <<- data.frame(Item = a, Value = b, stringsAsFactors = FALSE)
  if (!is.null(s)) {
    add("Position", paste0(rr_fmt(s$lat[1], 4), " N, ", rr_fmt(s$lon[1], 4), " E"))
    add("Cube grid", paste0(s$cols[1], " x ", s$rows[1], " pixels of ", s$resolution[1], " m (EPSG ", s$epsg[1], ")"))
  } else if (!is.na(rr_kn(cx, "latitude"))) {
    add("Position", paste0(rr_fmt(rr_kn(cx, "latitude"), 4), " N, ", rr_fmt(rr_kn(cx, "longitude"), 4), " E"))
  }
  if (!is.na(rr_kn(cx, "area"))) add("Area", paste0(rr_fmt(rr_kn(cx, "area"), 3), " km2"))
  if (!is.na(rr_kn(cx, "mean_elevation")))
    add("Elevation", paste0("mean ", rr_fmt(rr_kn(cx, "mean_elevation"), 3), " m (5-95 %: ", rr_fmt(rr_kn(cx, "elevation_p05"), 3), "-",
                            rr_fmt(rr_kn(cx, "elevation_p95"), 3), " m)"))
  tl <- rr_csv(cx, "ruska/summary/treeline.csv"); tk <- rr_csv(cx, "kinos/results/treeline.csv")
  if (!is.null(tl) && isTRUE(as.logical(tl$detected[1])))
    add("Treeline (ruska)", paste0("mean ", rr_fmt(tl$z_mean[1], 3), " m, transition width ", rr_fmt(tl$width_m[1], 3), " m; tundra ",
                                   rr_fmt(100 * tl$tundra_share[1], 3), " % of the land"))
  if (!is.null(tk) && isTRUE(as.logical(tk$detected[1])))
    add("Treeline (kinos)", paste0("mean ", rr_fmt(tk$z_mean[1], 3), " m, north-facing line ", rr_fmt(tk$z_north[1] - tk$z_south[1], 3),
                                   " m vs south-facing"))
  if (!is.null(s)) {
    add("Imagery", paste0(s$scenes[1], " scenes, ", s$first_date[1], " to ", s$last_date[1]))
    sn <- strsplit(strsplit(s$sensors[1], ";")[[1]], ":")
    add("Scenes by satellite", paste(vapply(sn, function(x) paste0(x[1], " ", x[2]), ""), collapse = ", "))
    add("Season window", paste0("day of the year ", s$window_start_doy[1], "-", s$window_end_doy[1],
                                " (season-years start on day ", s$season_start_doy[1], "; ", s$unobserved_days[1], " days without usable data)"))
  }
  if (!is.na(rr_kn(cx, "n_scenes"))) add("Scenes used for snow", format(rr_kn(cx, "n_scenes"), big.mark = " "))
rr_why(cx, "The basic facts of the site and of the imagery that all results rest on.")
    rr_add(cx, rr_table(do.call(rbind, rows)))

  # scenes per year and median observations
rr_why(cx, "Few observations make the yearly curves, and especially early-year results, less certain; the figure shows where the data are thin.")
    ls <- rr_csv(cx, "imagery/lss_final.csv"); yr <- rr_csv(cx, "ruska/summary/years.csv")
  if (!is.null(ls) || !is.null(yr)) {
    rr_png(cx, "data_per_year", 7.2, if (!is.null(ls) && !is.null(yr)) 5.4 else 3.0, function() {
      op <- graphics::par(mfrow = c(if (!is.null(ls) && !is.null(yr)) 2 else 1, 1), mar = c(3, 4, 1.5, 0.5), mgp = c(2.2, 0.7, 0))
      on.exit(graphics::par(op))
      if (!is.null(ls)) {
        y <- as.integer(substr(ls$date, 1, 4)); tb <- table(ls$satid, y)
        cols <- rr_pal("cat")(nrow(tb))
        graphics::barplot(tb, col = cols, border = NA, las = 2, cex.names = 0.7, ylab = "downloaded scenes",
                          main = "Scenes per year and satellite", cex.main = 0.9,
                          legend.text = rownames(tb), args.legend = list(x = "topleft", cex = 0.7, bty = "n", ncol = nrow(tb)))
      }
      if (!is.null(yr)) {
        graphics::barplot(yr$support_median, names.arg = yr$season_year, col = ifelse(yr$support_median < 5, "#d95f02", "#1b9e77"),
                          border = NA, las = 2, cex.names = 0.7, ylab = "kept observations",
                          main = "Median kept observations per pixel and season-year (orange: fewer than 5)", cex.main = 0.9)
        graphics::abline(h = 5, lty = 2, col = "grey40")
      }
    }, "Data behind the results: scenes per year, and kept observations per pixel in the season window.")
  }
  cl <- rr_csv(cx, "ruska/summary/clusters.csv"); cs <- rr_csv(cx, "ruska/summary/classes.csv")
rr_why(cx, "Pixels are grouped by the shape of their seasonal greenness curve; the groups are the units of the landscape-level timing model and of the trend priors.")
    if (!is.null(cl)) {
    rr_tab(cx, data.frame(Cluster = cl$cluster, `Share of land` = cl$share, `Typical peak` = cl$typical_peak,
                          `Green-up day` = cl$typical_up_doy, `Peak day` = cl$typical_peak_doy,
                          `Senescence day` = cl$typical_down_doy, Mode = cl$mode, check.names = FALSE),
           2, "Greenness clusters (pixels with similar seasonal curves)")
  }
  if (!is.null(cs)) rr_p(cx, "Land classes: ", paste0(cs$name, " ", rr_fmt(100 * cs$share, 2), " %", collapse = ", "), ".")
}

# ---- 3. snow -----------------------------------------------------------------------------------

rr_sec_snow <- function(cx) {
  if (!cx$has_kinos) return()
  if (!rr_need(cx, "Snow (kinos)", c("kinos/results/landscape_trends.csv", "kinos/results/landscape_annual.csv"))) return()
  lt <- rr_csv(cx, "kinos/results/landscape_trends.csv"); la <- rr_csv(cx, "kinos/results/landscape_annual.csv")
  lab <- c(snow_days = "Snow-covered days", melt50 = "Melt-out of half the snow (day of the hydrological year)",
           melt90 = "Melt-out of 90 % of the snow", melt10 = "Last 10 % of the snow melted", onset50 = "Snow onset (half cover)",
           min_cover = "Minimum snow cover (share)")
  sel <- lt[lt$metric %in% names(lab), , drop = FALSE]
  sel <- sel[is.finite(sel$mean) | is.finite(sel$trend_per_decade), , drop = FALSE]
  sel <- sel[order(match(sel$metric, names(lab)), match(sel$series, c("recon", "model", "combined"))), , drop = FALSE]
  rr_why(cx, "How much snow cover has changed over the record. Snow timing is the main control of when vegetation can start growing, so this frames the greenness results.")
  rr_h3(cx, "Landscape trends")
  rr_p(cx, "Snow of the whole landscape per hydrological year. `recon` is reconstructed from the satellite scenes (",
       min(lt$first[lt$series == "recon"]), "-", max(lt$last[lt$series == "recon"]),
       "); `model` is the daily model run over the longer weather record; `combined` joins the two.")
  rr_p(cx, "Trends are per decade. The Sen column is the Theil-Sen slope, a check that does not depend on single years.")
  sr <- rr_snow_reported(cx); sr <- sr[sr$reported < 2, , drop = FALSE]
  if (nrow(sr)) rr_p(cx, "Not everything is reported at this site: ", paste0(sr$label, ifelse(sr$reported == 0, " is left out (", " is given only where the images carry it ("),
                                                                            sr$reason, ")", collapse = "; "), ".")
  rr_tab(cx, data.frame(Metric = lab[sel$metric], Series = sel$series, Years = paste0(sel$first, "-", sel$last),
                        Mean = sel$mean, `Trend / decade` = sel$trend_per_decade, SE = sel$se, `Sen / decade` = sel$sen_per_decade,
                        `Mann-Kendall z` = sel$mk_z, Unit = sel$unit, check.names = FALSE), 3)
  rr_why(cx, "Year-to-year variation against the long-term trend; the longer daily model shows whether the satellite period is typical of the longer record.")
  ms <- Filter(function(m) any(is.finite(la[[m]])), intersect(c("snow_days", "melt50"), names(la)))
  if (length(ms)) rr_png(cx, "snow_landscape", 7.2, if (length(ms) == 2) 5.2 else 2.9, function() {
    op <- graphics::par(mfrow = c(length(ms), 1), mar = c(3, 4, 1.6, 0.5), mgp = c(2.2, 0.7, 0))
    on.exit(graphics::par(op))
    for (m in ms) {
      yl <- range(la[[m]], na.rm = TRUE); yl[2] <- yl[2] + 0.2 * diff(yl)         # room for the legend
      plot(NA, xlim = range(la$hyear), ylim = yl, xlab = "", ylab = if (m == "snow_days") "days" else "day",
           main = lab[[m]], cex.main = 0.9, cex.lab = 0.75)
      for (s in c("model", "recon")) {
        d <- la[la$series == s, , drop = FALSE]
        if (!nrow(d)) next
        col <- if (s == "recon") "#08519c" else "grey55"
        graphics::lines(d$hyear, d[[m]], col = col, lwd = if (s == "recon") 1.6 else 1)
        graphics::points(d$hyear, d[[m]], col = col, pch = 16, cex = 0.5)
        if (s == "recon" && sum(is.finite(d[[m]])) > 4) {                      # over its own years only
          b <- stats::coef(stats::lm(d[[m]] ~ d$hyear)); x <- range(d$hyear[is.finite(d[[m]])])
          graphics::lines(x, b[[1]] + b[[2]] * x, col = "#cb181d", lty = 2)
        }
      }
      graphics::legend("topright", c("reconstructed", "daily model", "trend (recon)"), col = c("#08519c", "grey55", "#cb181d"),
                       lty = c(1, 1, 2), cex = 0.7, bty = "n", horiz = TRUE)
    }
  }, "Landscape snow cover per hydrological year.")

  k <- rr_csv(cx, "kinos/summary/key_numbers.csv")
  if (!is.null(k)) {
    p <- k[k$section == "pixel_trends" & k$series == "recon", , drop = FALSE]
    if (nrow(p)) {
      g <- function(m) rr_get(p, metric = m)
      rows <- lapply(c(scd = "Snow-covered days", sdd = "Melt-out day", onset = "Snow onset day"), function(x) NULL)
      df <- do.call(rbind, lapply(names(c(scd = 1, sdd = 1, onset = 1)), function(m) {
        data.frame(Metric = c(scd = "Snow-covered days", sdd = "Melt-out day", onset = "Snow onset day")[m],
                   `Mean trend / decade` = g(paste0(m, "_trend")),
                   `10-90 % of pixels` = paste0(rr_fmt(g(paste0(m, "_trend_p10")), 2), " to ", rr_fmt(g(paste0(m, "_trend_p90")), 2)),
                   `Sen / decade` = g(paste0(m, "_sen")),
                   `Pixels with significant decrease (%)` = 100 * g(paste0(m, "_mk_share_neg")),
                   `Pixels with significant increase (%)` = 100 * g(paste0(m, "_mk_share_pos")), check.names = FALSE)
      }))
      df <- df[is.finite(df[["Mean trend / decade"]]), , drop = FALSE]
      rr_why(cx, "Shows how uniform the change is across the landscape and in how many pixels it is statistically clear.")
      rr_tab(cx, df, 3, "Trends of the individual pixels (reconstruction)")
    }
  }
  # maps
  if (cx$maps) {
    per <- NULL
    r <- rr_raster(cx, "kinos/results/maps/snow_summary.tif")
    if (!is.null(r)) {
      nm <- names(r)
      tr <- grep("^scd_trend_[0-9]{4}_[0-9]{4}$", nm, value = TRUE)
      if (length(tr)) {
        yrs <- do.call(rbind, strsplit(sub("^scd_trend_", "", tr), "_"))
        sp <- as.integer(yrs[, 2]) - as.integer(yrs[, 1])
        # the satellite-era period of the landscape trends if present, else the longest
        ty <- paste0(min(lt$first[lt$series == "recon"]), "_", max(lt$last[lt$series == "recon"]))
        pick <- if (paste0("scd_trend_", ty) %in% tr) ty else sub("^scd_trend_", "", tr[which.max(sp)])
        specs <- list(
          list(layer = "scd_mean_1991_2020", title = "Snow-covered days 1991-2020", pal = "seq", sym = FALSE, unit = "d"),
          list(layer = paste0("scd_trend_", pick), title = paste0("Trend in snow-covered days ", sub("_", "-", pick)), pal = "snow", sym = TRUE, unit = "d/decade"),
          list(layer = paste0("sdd_trend_", pick), title = paste0("Trend in melt-out day ", sub("_", "-", pick)), pal = "snow", sym = TRUE, unit = "d/decade"),
          list(layer = paste0("onset_trend_", pick), title = paste0("Trend in snow onset day ", sub("_", "-", pick)), pal = "warm", sym = TRUE, unit = "d/decade"))
        rr_why(cx, "Where in the landscape the snow season is shortening most.")
        rr_maps(cx, "snow_maps", "kinos/results/maps/snow_summary.tif", specs, "Snow maps: mean snow-covered days and trends per decade (red: less snow, later onset).")
        per <- pick
      }
    }
    rr_why(cx, "Separates landscapes with a stable snowpack from those with repeated melting and re-freezing, which affects soil and plants differently.")
    cc <- rr_raster(cx, "kinos/results/maps/continuity_recon.tif")
    if (!is.null(cc)) rr_maps(cx, "snow_continuity", "kinos/results/maps/continuity_recon.tif",
                              list(list(layer = names(cc)[1], title = "Snow continuity (share of winter days with snow)", pal = "seq", sym = FALSE)),
                              "Continuity of the snow season.", ncol = 1)
  }
  cs <- rr_csv(cx, "kinos/results/continuity_summary_recon.csv")
  if (!is.null(cs) && nrow(cs)) rr_p(cx, "Continuity of the snow season: ", rr_fmt(100 * cs$share_continuous[1], 3), " % of the landscape has continuous snow cover (class ",
                                      cs$class[1], "), ", rr_fmt(100 * cs$share_intermittent[1], 2), " % intermittent; midwinter thaws ",
                                      rr_fmt(cs$thaws[1], 2), " per winter (trend ", rr_fmt(cs$thaws_trend[1], 2), " per decade).")
}

# ---- 4. snow drivers ----------------------------------------------------------------------------

# the weather's part in the melt-out trend (climate_controls(); cc: its one-row summary)
rr_climate_controls <- function(cx, cc) {
  rr_why(cx, "To see whether the snow change follows from the weather (temperature, precipitation) and which season of weather matters.")
  rr_p(cx, "Melt-out timing explained by the weather of each pixel (", cc$first, "-", cc$last, ", ", format(cc$n_pixels, big.mark = " "),
       " sampled pixels). The weather explains ", rr_fmt(100 * cc$r2, 2), " % of the variation in melt-out between years. Of that, ",
       rr_fmt(100 * cc$temperature_share, 2), " % is temperature and ", rr_fmt(100 * cc$precipitation_share, 2),
       " % precipitation; ", rr_fmt(100 * cc$winter_share, 2), " % comes from the accumulation season and the rest from the melt season.")
  if (all(c("sdd_trend", "explained_trend") %in% names(cc)))
    rr_p(cx, "The melt-out trend is ", rr_fmt(cc$sdd_trend, 2), " days per decade, of which the weather trends explain ", rr_fmt(cc$explained_trend, 2), ".")
  ct <- unlist(cc[c("contrib_acc_snowfall", "contrib_acc_temperature", "contrib_melt_warmth", "contrib_melt_radiation")])
  wt <- rr_csv(cx, "kinos/results/drivers/weather_trends_1976_2026.csv")
  if (is.null(wt)) {
    f <- Sys.glob(file.path(cx$root, "kinos/results/drivers/weather_trends_*.csv"))
    if (length(f)) wt <- utils::read.csv(f[1], check.names = FALSE)
  }
  rr_why(cx, "Splits the melt-out trend into the parts caused by each weather component.")
  rr_png(cx, "snow_drivers", 7.2, if (!is.null(wt)) 3.4 else 3.0, function() {
    op <- graphics::par(mfrow = c(1, if (!is.null(wt)) 2 else 1), mar = c(6, 4, 1.8, 0.5), mgp = c(2.2, 0.7, 0))
    on.exit(graphics::par(op))
    nm <- c("snowfall\n(accumulation)", "temperature\n(accumulation)", "warmth\n(melt)", "radiation\n(melt)")
    graphics::barplot(ct, names.arg = nm, col = ifelse(ct < 0, "#ef8a62", "#67a9cf"), border = NA, las = 2, cex.names = 0.7,
                      ylab = "days per decade", main = "Weather contributions to melt-out trend", cex.main = 0.75)
    graphics::abline(h = 0)
    if (!is.null(wt)) {
      graphics::barplot(wt$T_trend_per_decade, names.arg = wt$month, col = "#ef8a62", border = NA, ylab = "degC per decade",
                        main = "Temperature trend by month", cex.main = 0.75, cex.names = 0.7)
    }
  }, "What the weather trends contribute to the melt-out trend, and the monthly temperature trends (kinos).")
}

rr_sec_snow_drivers <- function(cx) {
  if (!cx$has_kinos) return()
  cc <- rr_csv(cx, "kinos/results/climate_controls_summary.csv")
  if (!is.null(cc)) rr_climate_controls(cx, cc[1, ]) else {
    sr <- rr_snow_reported(cx); sr <- sr[sr$metric == "sdd" & sr$reported == 0, , drop = FALSE]
    if (nrow(sr)) rr_p(cx, "The weather's part in the melt-out trend is not given: melt-out is left out at this site (", sr$reason[1], ").") else
      rr_missing(cx, "What drives the snow change (kinos)", "kinos/results/climate_controls_summary.csv")
  }
  rr_why(cx, "What the earlier melt means for plants: a longer snow-free season and more accumulated warmth, and how much of it is from earlier melt versus warmer weather.")
  ex <- rr_csv(cx, "kinos/results/exposure_summary_recon.csv")
  if (!is.null(ex) && nrow(ex)) {
    e <- ex[1, ]
    rr_p(cx, "Snow-free season: ", rr_fmt(e$mean_free_days, 3), " days on average, ", rr_fmt(abs(e$trend_free_days), 2), " days per decade ",
         if (isTRUE(e$trend_free_days < 0)) "shorter" else "longer", "; warmth sums over the snow-free season (growing degree days) rise by ",
         rr_fmt(e$trend_gdd_free, 2), " per decade, of which ", rr_fmt(e$gdd_free_snow, 2), " come from earlier snow melt and ", rr_fmt(e$gdd_free_climate, 2), " from warmer weather.")
  }
  rr_why(cx, "Which landscape properties (elevation, sunshine, shelter from the wind, terrain, mean snow) decide where the snow change is stronger.")
  im <- rr_csv(cx, "kinos/results/drivers/snow_drivers_trend_importance.csv")
  ft <- rr_csv(cx, "kinos/results/drivers/snow_drivers_trend_fit.csv")
  cr <- if (is.null(im) || is.null(ft)) rr_csv(cx, "kinos/results/change_relations.csv")   # kinos before snow_drivers()
  nm <- c(sdd = "Melt-out", scd = "Snow cover", onset = "Snow onset")
  nm <- nm[names(nm) %in% intersect(im$response, ft$response)]
  if (length(nm)) {
    ft <- ft[match(names(nm), ft$response), , drop = FALSE]
    rows <- lapply(names(nm), function(r) {
      x <- im[im$response == r, , drop = FALSE]; x <- utils::head(x[order(-x$unique_dev), , drop = FALSE], 3)
      data.frame(`Trend of` = nm[[r]], Factor = x$term, Shape = x$shape, `Range of its effect (days per decade)` = x$effect_range,
                 `Unique deviance` = x$unique_dev, check.names = FALSE)
    })
    rr_tab(cx, do.call(rbind, rows), 2, paste0("Where the snow changes more: strongest factors of the pixel trends, ",
           ft$period_start[1], "-", ft$period_end[1], if (any(is.finite(ft$cv_r2)))
             paste0(" (skill on blocks of land that the model did not see, CV R2: ", paste(tolower(nm), rr_fmt(ft$cv_r2, 2), collapse = ", "), ")")
           else " (the area is too small for a test on land that the model did not see)"))
    rr_copyfig(cx, paste0("kinos/results/drivers/figures/snow_drivers_trend_", names(nm)[1], ".png"),
               paste0("Partial effects of the factors on the pixel trend of ", tolower(nm[[1]]), " (kinos)."))
  }
  if (!is.null(cr)) {
    top <- cr[order(-cr$partial_r2), , drop = FALSE]
    top <- top[top$response == top$response[1], , drop = FALSE]
    rr_tab(cx, data.frame(Predictor = head(top$predictor, 5), `Effect per SD` = head(top$coef_per_sd, 5), p = head(top$p, 5),
                          `Partial R2` = head(top$partial_r2, 5), check.names = FALSE), 3,
           paste0("Where the melt-out trend is stronger or weaker (", top$response[1], "; model R2 ", rr_fmt(top$r2[1], 2), ")"))
  }
  rr_why(cx, "Separates the melt-out trend of the daily model into the parts due to temperature and to precipitation.")
  at <- Sys.glob(file.path(cx$root, "kinos/results/drivers/attribution_*.csv"))
  if (length(at)) {
    a <- utils::read.csv(at[1], check.names = FALSE); w <- a$design_w
    wm <- function(x) stats::weighted.mean(x, w, na.rm = TRUE)
    rr_p(cx, "Attribution (", sub("_", "-", gsub("^attribution_|\\.csv$", "", basename(at[1]))), ", daily model, per decade): melt-out trend ", rr_fmt(wm(a$sdd_actual), 2),
         " days of which ", rr_fmt(wm(a$sdd_due_T), 2), " due to temperature and ", rr_fmt(wm(a$sdd_due_P), 2), " due to precipitation.")
  }
}

# ---- 5. greenness -------------------------------------------------------------------------------

rr_sec_green <- function(cx) {
  if (!cx$has_ruska) return()
  lt <- rr_csv(cx, "ruska/summary/landscape_trends.csv")
  if (is.null(lt)) { rr_missing(cx, "Greenness trends (ruska)", "ruska/summary/landscape_trends.csv"); return() }
  v <- cx$var
  if ("note" %in% names(lt) && all(is.na(lt$var))) {
    # fit_trends() estimated no trends on purpose (trend_period(): too few observed season-years)
    rr_p(cx, "No greenness trends were estimated: ", lt$note[1], ". The yearly curves and typical values below do not depend on this.")
    return()
  }
  d <- lt[!is.na(lt$var) & lt$var == v, , drop = FALSE]
  if (!nrow(d)) { rr_missing(cx, "Greenness trends (ruska)", paste("no rows for", v)); return() }
  per <- paste0(d$period_start[1], "-", d$period_end[1])
  rr_why(cx, "The main vegetation result: how the level and timing of the growing season have changed. Level shows more or less greenness, timing shows earlier or later green-up and senescence.")
  rr_p(cx, "Trends of the ", toupper(v), " seasonal curve over ", per, ", per decade, for the whole landscape (mean of the pixel trends). The SE includes the sensor-correction error (`SE sensor`); z is trend / SE. Timing trends are marked unreliable where the early years do not determine them.")
  lev <- c(mean = "Season mean", median = "Season median", peak = "Peak", amplitude = "Amplitude", amplitude_rel = "Relative amplitude", integral = "Season integral")
  tim <- c(spring_shift = "Spring shift (days)", up_doy = "Green-up day", peak_doy = "Peak day", down_doy = "Senescence day",
           autumn_shift = "Autumn shift (days)", season_length = "Season length (days)")
  mk <- function(nm) {
    x <- d[match(names(nm), d$metric), , drop = FALSE]
    x <- x[!is.na(x$metric), , drop = FALSE]
    data.frame(Metric = nm[x$metric], `Trend / decade` = x$trend, SE = x$se, `SE sensor` = x$se_sensor, z = x$z,
               Reliable = ifelse(as.logical(x$reliable), "yes", "**no**"), check.names = FALSE)
  }
  rr_tab(cx, mk(lev), 3, "Level and size of the season")
  rr_tab(cx, mk(tim), 3, "Timing of the season")
  rr_why(cx, "A common scale (z = trend divided by its uncertainty) so that the trends can be compared; |z| of about 2 or more is reasonably clear.")
  rr_png(cx, "green_trends", 7.2, 3.8, function() {
    op <- graphics::par(mfrow = c(1, 2), mar = c(3.2, 8.5, 1.8, 0.8), mgp = c(2, 0.7, 0))
    on.exit(graphics::par(op))
    for (grp in list(lev[c("mean", "peak", "amplitude_rel", "integral")], tim[c("up_doy", "peak_doy", "down_doy", "season_length")])) {
      x <- d[match(names(grp), d$metric), , drop = FALSE]
      ok <- !is.na(x$metric); x <- x[ok, , drop = FALSE]; nm <- grp[ok]
      z <- x$z
      # standardise to z so that the metrics are comparable
      cols <- ifelse(as.logical(x$reliable), ifelse(abs(z) >= 2, "#01665e", "grey45"), "grey80")
      graphics::plot(z, rev(seq_along(z)), xlim = range(c(-4, 4, z), na.rm = TRUE), yaxt = "n", ylab = "", pch = 16, col = cols,
                     xlab = "z (trend / SE)", main = if (identical(grp, lev[c("mean", "peak", "amplitude_rel", "integral")])) "Level" else "Timing", cex.main = 0.9)
      graphics::axis(2, at = rev(seq_along(z)), labels = nm, las = 1, cex.axis = 0.75)
      graphics::abline(v = c(-2, 0, 2), lty = c(3, 1, 3), col = "grey50")
    }
  }, paste0("Strength of the ", toupper(v), " trends (z = trend / SE; dark: |z| >= 2, light grey: timing trend not reliable)."))
  nz <- lt[lt$var == "nirv" & lt$metric %in% c("mean", "peak"), , drop = FALSE]
  if (v != "nirv" && nrow(nz)) rr_p(cx, "NIRv, which is less sensitive to the background, gives ", paste0(nz$metric, " ", rr_fmt(nz$trend, 2), " (z ", rr_fmt(nz$z, 2), ")", collapse = ", "), " per decade.")
  # eras
  rr_why(cx, "Landsat sensors differ in calibration, so a trend that has the same sign within each sensor era does not depend on the sensor correction.")
  et <- rr_csv(cx, "ruska/summary/era_trends.csv")
  if (!is.null(et)) {
    e <- et[et$var == v & et$metric %in% c("mean", "peak"), , drop = FALSE]
    if (nrow(e)) {
      rr_tab(cx, data.frame(Era = e$era, Metric = e$metric, Years = paste0(e$period_start, "-", e$period_end),
                            `Trend / decade` = e$trend, SE = e$se, z = e$z, check.names = FALSE), 3,
             "The same trends within each sensor era (no sensor harmonisation is needed inside an era)")
      rr_png(cx, "green_eras", 5.5, 3.2, function() {
        op <- graphics::par(mar = c(3, 4, 1.6, 0.5), mgp = c(2.2, 0.7, 0)); on.exit(graphics::par(op))
        m <- e[e$metric == "mean", , drop = FALSE]
        x <- seq_len(nrow(m))
        graphics::plot(x, m$trend, ylim = range(c(m$trend - 1.96 * m$se, m$trend + 1.96 * m$se, 0)), xaxt = "n", pch = 16, xlim = c(0.5, nrow(m) + 0.5),
                       xlab = "", ylab = paste(toupper(v), "season mean trend / decade"), main = "Trend within sensor eras", cex.main = 0.9, cex.lab = 0.8)
        graphics::arrows(x, m$trend - 1.96 * m$se, x, m$trend + 1.96 * m$se, angle = 90, code = 3, length = 0.05)
        graphics::axis(1, x, paste0(m$era, "\n", m$period_start, "-", m$period_end), cex.axis = 0.75, padj = 0.5)
        graphics::abline(h = 0, lty = 2, col = "grey50")
      }, "Season-mean trend within each sensor era (95 % intervals). Similar signs in all eras make a trend more believable.")
    }
  }
  # ruska's own figures
  rr_why(cx, "The yearly landscape-level shifts and levels behind the trends, with the amount of data in each year.")
  rr_copyfig(cx, "ruska/summary/figures/years.png", "Yearly landscape shifts, levels and data amount (ruska).")
  rr_copyfig(cx, "ruska/summary/figures/maps.png", "Typical season and cluster maps (ruska).")
  if (cx$maps) {
    rr_why(cx, "Where in the landscape greenness and timing have changed most.")
    specs <- list(list(layer = "typical_peak", title = paste("Typical peak", toupper(v)), pal = "seq", sym = FALSE),
                  list(layer = "mean_trend", title = "Season-mean trend", pal = "green", sym = TRUE, unit = "/decade"),
                  list(layer = "peak_trend", title = "Peak trend", pal = "green", sym = TRUE, unit = "/decade"),
                  list(layer = "spring_shift_trend", title = "Spring shift trend", pal = "warm", sym = TRUE, unit = "d/decade"))
    rr_maps(cx, "green_maps", paste0("ruska/results/trend_", v, ".tif"), specs,
            "Greenness maps: typical peak and trends per decade (green: increase; for the spring shift red means later green-up, blue earlier).")
    er <- rr_raster(cx, paste0("ruska/results/trend_", v, "_eras.tif"))
    if (!is.null(er)) {
      ml <- grep("_mean_trend$", names(er), value = TRUE)
      if (length(ml)) {
        specs <- lapply(ml, function(l) list(layer = l, title = paste0(sub("_mean_trend$", "", l), " era mean trend"), pal = "green", sym = TRUE, unit = "/decade"))
        rr_maps(cx, "green_era_maps", paste0("ruska/results/trend_", v, "_eras.tif"), specs, "Season-mean trend within each sensor era.", ncol = min(3, length(ml)))
      }
    }
  }
}

# ---- 6. browning and recovery --------------------------------------------------------------------

rr_sec_browning <- function(cx) {
  if (!cx$has_ruska) return()
  da <- rr_csv(cx, "ruska/summary/drop_area_relchange_ndvi.csv")
  if (is.null(da)) { rr_missing(cx, "Browning and recovery (ruska)", "ruska/summary/drop_area_relchange_ndvi.csv"); return() }
  rr_why(cx, "Finds years in which vegetation was clearly browner than normal (for example insect outbreaks, frost or drought) and how large an area was affected.")
  new <- !is.null(da$area_new_ha)
  rr_p(cx, paste0("Area where the NDVI of a season-year was significantly below ", if (new) "the pixel's own level in the years before" else "the pixel's own long-term path",
                  ", relative to the landscape (z below -3 and a drop of at least 0.03).", if (new) " Dark: the drop started in that year; light: still down from an earlier year.",
                  " Years with few tested pixels (early Landsat 5 years) are shown in grey."))
  rr_png(cx, "drop_area", 7.2, 3.2, function() {
    op <- graphics::par(mar = c(3.2, 4.5, 1.6, 0.5), mgp = c(2.4, 0.7, 0)); on.exit(graphics::par(op))
    tested <- da$tested_ha / max(da$tested_ha, na.rm = TRUE)
    b <- graphics::barplot(da$area_ha, names.arg = da$season_year, las = 2, cex.names = 0.7, border = NA,
                           col = ifelse(tested < 0.05, "grey80", if (new) "#dfc27d" else "#8c510a"), ylab = "hectares with a significant drop",
                           main = "Area of significant NDVI drops per season-year", cex.main = 0.9)
    if (new) graphics::rect(b - 0.5, 0, b + 0.5, da$area_new_ha, col = ifelse(tested < 0.05, "grey80", "#8c510a"), border = NA)
  }, "Area of significant NDVI drops per season-year.")
  if (!new) da$area_new_ha <- da$area_ha
  top <- da[order(-da$area_new_ha), , drop = FALSE]; top <- head(top[top$area_new_ha > 0, , drop = FALSE], 5)
  if (nrow(top)) rr_tab(cx, data.frame(`Season-year` = as.character(top$season_year), `New (ha)` = top$area_new_ha, `All (ha)` = top$area_ha, `Share of tested pixels (%)` = 100 * top$share,
                                       `Median drop` = top$median_drop, Tested = format(round(top$tested_ha), big.mark = " "), check.names = FALSE), 3, "Years with the largest drops")
  rr_copyfig(cx, "ruska/summary/figures/drop_maps_relchange_ndvi.png", "Maps of the pixels with a significant drop in the years with the largest drops.")
  rr_why(cx, "How well vegetation recovered after those drops: 1 means back to the level before the drop.")
  rc <- rr_csv(cx, "ruska/summary/recovery_ndvi.csv")
  if (!is.null(rc) && nrow(rc)) {
    w <- rc$n_measured; w[is.na(w)] <- 0
    ev <- do.call(rbind, lapply(split(seq_len(nrow(rc)), rc$event_start), function(i) {
      wi <- w[i]; if (sum(wi) < 100) return(NULL)
      wm <- function(x) stats::weighted.mean(x[i], wi, na.rm = TRUE)
      data.frame(`Drop year` = as.character(rc$event_start[i[1]]), Pixels = format(round(sum(wi)), big.mark = " "), `Drop (relative to the season amplitude)` = wm(rc$resistance_rel),
                 `Recovered after 1-2 years` = wm(rc$rec_1_2), `after 4-6` = wm(rc$rec_4_6), `after 9-11` = wm(rc$rec_9_11),
                 `From noise alone` = if (is.null(rc$rec_noise)) NA else wm(rc$rec_noise), check.names = FALSE)
    }))
    if (!is.null(ev) && nrow(ev)) rr_tab(cx, head(ev[order(-as.numeric(gsub(" ", "", ev$Pixels))), , drop = FALSE], 10), 2, "Recovery after drops (the 10 largest events with at least 100 measured pixels; 1 = back at the level before the drop; the last column is what noise alone gives a pixel that did not recover)")
  }
  rr_why(cx, "Share of pixels where the long-term change differs clearly from the landscape average.")
  rs <- rr_csv(cx, "ruska/summary/diagnostics/relchange_summary.csv")
  if (!is.null(rs)) {
    r <- rs[rs$var == cx$var, , drop = FALSE]
    if (nrow(r)) rr_p(cx, "Relative change (", toupper(cx$var), "): ", rr_fmt(100 * r$share_z3[1], 2), " % of the pixels have a total change over the record that is significant (|z| > 3) relative to the landscape.")
  }
}

# ---- 7. treeline and drivers ---------------------------------------------------------------------

rr_sec_treeline <- function(cx) {
  if (!cx$has_ruska) return()
  tt <- rr_csv(cx, "ruska/summary/treeline_tests_trend.csv")
  fit <- rr_csv(cx, "ruska/summary/drivers/drivers_trend_fit.csv")
  imp <- rr_csv(cx, "ruska/summary/drivers/drivers_trend_importance.csv")
  if (is.null(tt) && is.null(fit)) {
    rr_missing(cx, "Treeline and where greening happens", c("ruska/summary/treeline_tests_trend.csv", "ruska/summary/drivers/drivers_trend_fit.csv")); return()
  }
  if (!is.null(tt)) {
    t2 <- tt[tt$response %in% c(paste0(cx$var, "_mean"), paste0(cx$var, "_peak"), paste0(cx$var, "_spring_shift")) &
               tt$test %in% c("above_minus_below", "near_above_minus_near_below", "ecotone_hump", "peak_dz_m"), , drop = FALSE]
    if (nrow(t2)) {
      rr_why(cx, "Tests the common expectation that tundra above the treeline greens more than the forest below it.")
      rr_h3(cx, "Is greening different at the treeline?")
      rr_p(cx, "Trends per decade compared between zones relative to the treeline (", t2$period_start[1], "-", t2$period_end[1], "). A positive difference means stronger greening above the line.")
      rr_tab(cx, data.frame(Response = t2$response, Test = t2$test, Estimate = t2$estimate, `95 % interval` = ifelse(is.na(t2$lo), "–", paste0(rr_fmt(t2$lo, 2), " to ", rr_fmt(t2$hi, 2))),
                            Note = t2$note, check.names = FALSE), 3)
    }
    rr_copyfig(cx, "ruska/summary/figures/treeline_trend.png", "Trend by elevation relative to the treeline (ruska).")
  }
  if (!is.null(fit)) {
    rr_why(cx, "Looks for the landscape factors (terrain, wetness, snow, land cover) that explain where trends are strongest, and how reliable that explanation is.")
    rr_h3(cx, "What explains where the trends are strongest?")
    rr_p(cx, "Additive models of the pixel trends on terrain, wetness, snow, land cover and the typical value of the index. `CV R2` is the skill on blocks of land the model did not see (1 km blocks); values below about 0.1 mean that the pattern is mostly not explained by these factors.")
    f <- fit[fit$response_type == "trend", , drop = FALSE]
    rr_tab(cx, data.frame(Response = f$response, `Deviance explained` = f$dev_expl, `CV R2` = f$cv_r2, Pixels = format(round(f$n), big.mark = " "), `Period` = paste0(f$period_start, "-", f$period_end), check.names = FALSE), 2)
    if (!is.null(imp)) {
      pick <- c(paste0(cx$var, "_mean"), paste0(cx$var, "_peak"), paste0(cx$var, "_spring_shift"))
      pick <- pick[pick %in% imp$response]
      rows <- lapply(pick, function(r) {
        x <- imp[imp$response == r, , drop = FALSE]; x <- head(x[order(-x$unique_dev), , drop = FALSE], 3)
        data.frame(Response = r, Rank = seq_len(nrow(x)), Factor = x$term, `Unique deviance` = x$unique_dev, Shape = x$shape, check.names = FALSE)
      })
      if (length(rows)) rr_tab(cx, do.call(rbind, rows), 2, "Strongest factors (deviance explained by the factor alone, beyond the others)")
    }
    for (r in c(paste0("drivers_trend_", cx$var, "_mean.png"), paste0("drivers_trend_", cx$var, "_spring_shift.png")))
      rr_copyfig(cx, file.path("ruska/summary/figures", r), paste0("Partial effects of the factors on the pixel trend of ", gsub("_", " ", gsub("^drivers_trend_|\\.png$", "", r)), "."))
  }
}

# ---- 8. weather and greenness --------------------------------------------------------------------

rr_sec_climate <- function(cx) {
  if (!cx$has_ruska) return()
  cl <- rr_csv(cx, paste0("ruska/summary/climate_landscape_", cx$var, ".csv"))
  if (is.null(cl)) { rr_missing(cx, "Weather and the greenness trend (ruska)", paste0("ruska/summary/climate_landscape_", cx$var, ".csv")); return() }
  rr_why(cx, "Tests how much of the observed trend the weather of each year can account for. The rest is the unexplained trend.")
  s <- cl[as.logical(cl$selected), , drop = FALSE]
  rr_p(cx, "For each response the weather model that predicted the held-out years best was chosen (blocked cross-validation; `skill` is the improvement over a trend alone, `p` from permuting the weather years). The yearly values of the landscape are regressed on the weather windows of the season (", s$period_start[1], "-", s$period_end[1], ").")
  rr_tab(cx, data.frame(Response = s$response, `Weather terms` = s$terms, `CV skill` = s$cv_skill, p = s$perm_p, Years = as.character(s$n_years),
                        `Observed trend` = s$trend_obs, `Explained by weather` = s$trend_climate,
                        `Unexplained trend` = s$trend_unexplained, `SE unexplained` = s$trend_unexplained_se, check.names = FALSE), 3)
  rr_png(cx, "climate_trends", 7.2, 3.4, function() {
    op <- graphics::par(mfrow = c(1, 2), mar = c(5, 4, 1.8, 0.5), mgp = c(2.2, 0.7, 0)); on.exit(graphics::par(op))
    for (g in list(c("spring_shift", "autumn_shift"), setdiff(s$response, c("spring_shift", "autumn_shift")))) {
      x <- s[s$response %in% g, , drop = FALSE]
      if (!nrow(x)) { graphics::plot.new(); next }
      m <- rbind(x$trend_obs, x$trend_climate, x$trend_unexplained)
      span <- diff(range(c(0, m), na.rm = TRUE))
      graphics::barplot(m, beside = TRUE, ylim = range(c(0, m), na.rm = TRUE) + c(-1, 1) * 0.35 * span, names.arg = x$response, col = c("grey40", "#2166ac", "#d95f02"), border = NA, las = 2, cex.names = 0.8,
                        ylab = if (identical(g, c("spring_shift", "autumn_shift"))) "days per decade" else "index per decade",
                        main = if (identical(g, c("spring_shift", "autumn_shift"))) "Timing" else "Level", cex.main = 0.9)
      graphics::abline(h = 0)
      graphics::legend("top", horiz = TRUE, c("observed", "weather", "unexplained"), fill = c("grey40", "#2166ac", "#d95f02"), border = NA, cex = 0.7, bty = "n")
    }
  }, "Observed trend of the landscape, the part explained by the weather, and the rest.")
  rr_why(cx, "The same split for individual pixels, to see how common unexplained change is.")
  cp <- rr_csv(cx, paste0("ruska/summary/climate_pixels_", cx$var, ".csv"))
  if (!is.null(cp)) rr_tab(cx, data.frame(Response = cp$response, Pixels = format(round(cp$n_pixels), big.mark = " "), `Observed trend` = cp$trend_obs, `Weather part` = cp$trend_climate,
                                          `Unexplained` = cp$trend_unexplained, `Share of pixels with significant unexplained trend` = cp$share_unexplained_z2,
                                          `Weather share of variation` = cp$climate_share, check.names = FALSE), 3,
                           "The same at pixel level (medians over pixels)")
  rr_p(cx, "An unexplained trend is what the weather windows cannot account for: land use (grazing, people), disturbance, outbreaks, slow changes in soil or vegetation (also slow responses to the climate), or errors in the data. A large unexplained trend with a small SE is where to look for non-climatic change; it is not proof of it.")
}

# ---- 9. appendix --------------------------------------------------------------------------------

rr_sec_appendix <- function(cx) {
  rr_why(cx, "Automatic warnings from the greenness run; each points to results that need care.")
  w <- rr_lines(cx, "ruska/summary/warnings.txt")
  if (!is.null(w) && any(nzchar(w))) { rr_h3(cx, "Warnings of the ruska site report"); rr_add(cx, paste0("- ", w[nzchar(w)]), "") }
  rr_why(cx, "How much brighter or darker each older Landsat sensor reads than Landsat 8, corrected before the trends are fitted. Large or uncertain offsets weaken long-term trends.")
  so <- rr_csv(cx, "ruska/summary/sensor_offsets.csv")
  if (!is.null(so)) {
    o <- so[so$var == cx$var, , drop = FALSE]
    if (nrow(o)) rr_tab(cx, data.frame(Sensor = o$sensor, Offset = o$offset, SD = o$offset_sd, Source = o$offset_source, `Local pairs` = o$n_pairs,
                                       `Pairs vs prior (z)` = o$prior_z, `Share of data` = o$data_share, `Shared years` = o$shared_years, check.names = FALSE), 3,
                        paste0("Sensor offsets of ", toupper(cx$var), " at level 0.5 relative to ", o$reference[1]))
  }
  rr_why(cx, "A check of the correction: any offset left after harmonisation should be close to zero.")
  ro <- rr_csv(cx, paste0("ruska/summary/diagnostics/residual_offsets_", cx$var, ".csv"))
  if (!is.null(ro)) {
    r0 <- ro[ro$cluster == 0, , drop = FALSE]
    if (nrow(r0)) rr_tab(cx, data.frame(Sensor = r0$sensor, `Residual offset` = r0$offset, SE = r0$se, z = r0$z, `Shared years` = r0$years, check.names = FALSE), 3,
                         "Offsets left after harmonisation (should be near zero)")
  }
  td <- rr_lines(cx, "ruska/summary/diagnostics/trend_diagnostics.txt")
  if (!is.null(td)) {
    i <- grep("^Flags:", td)
    fl <- if (length(i)) grep("^\\s*-\\s", td[(i[1] + 1):length(td)], value = TRUE) else character()
    if (length(fl)) { rr_h3(cx, "Harmonisation flags"); rr_add(cx, sub("^\\s*", "", fl), "") }
  }
  rr_why(cx, "Older sensors blur narrow features, which can create false trends along edges; this correction removes that.")
  sh <- rr_csv(cx, "ruska/summary/sensor_sharpness.csv")
  if (!is.null(sh)) {
    s <- sh[sh$var == cx$var, , drop = FALSE]
    if (nrow(s)) rr_tab(cx, data.frame(Sensor = s$sensor, `Sharpness term` = s$k, SE = s$k_se, Source = s$source, check.names = FALSE), 3,
                        "Sharpness correction (older sensors blur narrow features more than Landsat 8)")
  }
  rr_why(cx, "The images of the sensors differ in position by a few metres, which can create false trends along edges; this correction removes that.")
  po <- rr_csv(cx, "ruska/summary/sensor_positions.csv")
  if (!is.null(po)) rr_tab(cx, data.frame(Sensor = po$sensor, `East (m)` = po$east_m, `South (m)` = po$south_m, `SE east (m)` = po$east_se_m,
                                          `SE south (m)` = po$south_se_m, Scenes = po$n_scenes, check.names = FALSE), 3,
                           "Position of the sensors' images relative to Landsat 8-9")
  rr_why(cx, "Timing trends need early years with enough data; this shows how many years are usable in each half of the record.")
  ts <- rr_csv(cx, "ruska/summary/timing_support.csv")
  if (!is.null(ts)) rr_tab(cx, data.frame(Phase = ts$phase, Period = paste0(ts$period_start, "-", ts$period_end),
                                          `Years determined, first half` = ts$determined_first_half, `Years determined, second half` = ts$determined_second_half,
                                          `First year with most determined` = as.character(ts$first_mostly_determined_year), check.names = FALSE), 3, "Timing support")
  cv <- rr_csv(cx, "ruska/summary/diagnostics/convergence.csv")
  if (!is.null(cv) && nrow(cv)) {
    l <- cv[nrow(cv), ]
    rr_p(cx, "Landscape timing model: last pass changed the yearly spring shifts by up to ", rr_fmt(l$landscape_spring, 2), " d, autumn ", rr_fmt(l$landscape_autumn, 2), " d and the cluster shifts by up to ", rr_fmt(l$clusters, 2), " d (", nrow(cv), " passes).")
  }
  rr_why(cx, "Run time and memory of the pipeline steps, useful for planning large runs.")
  tm <- rr_csv(cx, "pipeline/timing.csv")
  if (!is.null(tm) && nrow(tm)) {
    rr_h3(cx, "Run")
    rr_p(cx, nrow(tm), " pipeline steps, ", rr_fmt(sum(tm$minutes, na.rm = TRUE) / 60, 3), " hours in all (", sum(tm$status != "ok", na.rm = TRUE), " not finished).")
    t8 <- head(tm[order(-tm$minutes), , drop = FALSE], 8)
    rr_tab(cx, data.frame(Step = t8$step, Minutes = t8$minutes, `Peak memory (GB)` = t8$peak_mem_gb, Status = t8$status, check.names = FALSE), 3, "Longest steps")
  }
  v <- rr_lines(cx, "pipeline/versions.txt")
  if (!is.null(v)) rr_p(cx, "Software: ", paste(v[nzchar(v)], collapse = "; "), ".")
}

# ---- html output ---------------------------------------------------------------------------------
# A small converter for the markdown subset the report uses (headings, tables, bullets, images, bold,
# italic, code). Figures are embedded as base64, so the html is one self-contained file.

rr_b64 <- function(path) {
  x <- readBin(path, "raw", file.info(path)$size)
  n <- length(x)
  pad <- (3 - n %% 3) %% 3
  v <- c(as.integer(x), rep(0L, pad))
  m <- matrix(v, nrow = 3)
  w <- m[1, ] * 65536 + m[2, ] * 256 + m[3, ]
  chars <- c(LETTERS, letters, 0:9, "+", "/")
  idx <- cbind(w %/% 262144, (w %/% 4096) %% 64, (w %/% 64) %% 64, w %% 64) + 1
  out <- chars[t(idx)]
  if (pad > 0) out[(length(out) - pad + 1):length(out)] <- "="
  paste(out, collapse = "")
}

rr_esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }

rr_inline <- function(x) {
  x <- rr_esc(x)
  x <- gsub("`([^`]+)`", "<code>\\1</code>", x)
  x <- gsub("\\*\\*([^*]+)\\*\\*", "<strong>\\1</strong>", x)
  x
}

rr_md2html <- function(lines, title, dir) {
  css <- "body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1000px;margin:2em auto;padding:0 1em;line-height:1.5;color:#222}
h1{border-bottom:2px solid #01665e;padding-bottom:.2em}h2{margin-top:2em;border-bottom:1px solid #ccc;padding-bottom:.15em;color:#01665e}h3{margin-top:1.4em}
table{border-collapse:collapse;margin:.6em 0 1.2em;font-size:.9em}th,td{border:1px solid #ddd;padding:3px 8px;text-align:left;vertical-align:top}th{background:#f0f5f4}tr:nth-child(even) td{background:#fafafa}
figure{margin:1em 0}figure img{max-width:100%;border:1px solid #eee}figcaption{font-size:.85em;color:#555}code{background:#f3f3f3;padding:0 3px;border-radius:3px}
.table-wrap{overflow-x:auto}
@media print{body{max-width:none;margin:0}h2{page-break-before:auto}table,figure{page-break-inside:avoid}}"
  out <- c("<!DOCTYPE html>", "<html><head><meta charset='utf-8'>", paste0("<title>", rr_esc(title), "</title>"),
           paste0("<style>", css, "</style></head><body>"))
  i <- 1L; n <- length(lines); inlist <- FALSE
  close_list <- function() if (inlist) { out <<- c(out, "</ul>"); inlist <<- FALSE }
  while (i <= n) {
    l <- lines[i]
    if (grepl("^\\|", l)) {
      close_list()
      j <- i; while (j <= n && grepl("^\\|", lines[j])) j <- j + 1L
      tb <- lines[i:(j - 1L)]
      cells <- function(r) { r <- sub("^\\|\\s*", "", sub("\\s*\\|$", "", r)); strsplit(r, "\\s*\\|\\s*")[[1]] }
      hd <- cells(tb[1]); rows <- tb[-(1:2)]
      out <- c(out, "<div class='table-wrap'><table>", paste0("<tr>", paste0("<th>", vapply(hd, rr_inline, ""), "</th>", collapse = ""), "</tr>"))
      for (r in rows) out <- c(out, paste0("<tr>", paste0("<td>", vapply(cells(r), rr_inline, ""), "</td>", collapse = ""), "</tr>"))
      out <- c(out, "</table></div>")
      i <- j; next
    }
    if (grepl("^!\\[", l)) {
      close_list()
      cap <- sub("^!\\[(.*)\\]\\(.*\\)$", "\\1", l); src <- sub("^!\\[.*\\]\\((.*)\\)$", "\\1", l)
      p <- file.path(dir, src)
      img <- if (file.exists(p)) paste0("data:image/png;base64,", rr_b64(p)) else src
      out <- c(out, paste0("<figure><img src='", img, "' alt='", rr_esc(cap), "'><figcaption>", rr_esc(cap), "</figcaption></figure>"))
      i <- i + 1L
      if (i <= n && grepl("^_.*_$", lines[i])) i <- i + 1L   # the italic caption line repeats the alt text
      next
    }
    if (grepl("^#{1,3} ", l)) {
      close_list()
      k <- nchar(sub("^(#+) .*", "\\1", l)); out <- c(out, paste0("<h", k, ">", rr_inline(sub("^#+ ", "", l)), "</h", k, ">")); i <- i + 1L; next
    }
    if (grepl("^- ", l)) {
      if (!inlist) { out <- c(out, "<ul>"); inlist <- TRUE }
      out <- c(out, paste0("<li>", rr_inline(sub("^- ", "", l)), "</li>")); i <- i + 1L; next
    }
    if (!nzchar(trimws(l))) { close_list(); i <- i + 1L; next }
    close_list()
    if (grepl("^_.*_$", l)) out <- c(out, paste0("<p><em>", rr_inline(sub("^_(.*)_$", "\\1", l)), "</em></p>"))
    else out <- c(out, paste0("<p>", rr_inline(l), "</p>"))
    i <- i + 1L
  }
  close_list()
  c(out, "</body></html>")
}
