test_that("sensor_sharpness() finds a simulated blur of ETM+ relative to OLI and none without it", {
  skip_on_cran()
  run <- function(blur) {
    b <- file.path(tempdir(), paste0("ruska_test_sharp_", blur))
    unlink(b, recursive = TRUE)
    suppressMessages(simulate_landsat_site(b, nrow = 20, ncol = 20, years = 2013:2018, revisit = 4, seed = 3,
      sats = c("LE07", "LC08"), sensor_blur = if (blur) c(LE07 = 0.6, LC08 = 0.4) else NULL))
    cube <- suppressMessages(build_cube("synthetic_ls", b))
    suppressMessages(screen_cube(cube))
    suppressMessages(cluster_pixels(cube, n_clusters = 3, min_kept = 5))
    so <- suppressMessages(sensor_offsets(cube, vars = "ndvi", priors = sensor_priors(source = "literature"),
                                          pairs = "none"))
    list(cube = cube, k = so$sharp)
  }
  r1 <- run(TRUE)
  k1 <- r1$k$k[r1$k$var == "ndvi" & r1$k$sensor == "ETM"]
  expect_true(k1 > 0.05 && k1 < 0.4)
  # the correction removes most of the ETM+ - OLI dependence on the Laplacian
  cube <- r1$cube
  ss <- ruska:::read_screening(cube)
  sens <- ruska:::sensor_class(cube$scenes)
  slope <- function(sharpness) {
    d <- ruska:::pm_block_data(cube, 1, cube$meta$nrow, "ndvi", ss, 0.5, sharpness = sharpness)
    Xb <- ruska:::cyclic_basis(cube$scenes$doy[d$cols], ss$k)
    L <- ruska:::baseline_laplacian(cube, "ndvi", Xb, 1, cube$meta$nrow, ss$k)
    dep <- d$z$ndvi * d$scale[, "ndvi"]
    s <- sens[d$cols]
    use <- d$w > 0
    e <- rowSums(ifelse(use & rep(s == "ETM", each = nrow(dep)), dep, 0)) / pmax(1, rowSums(use & rep(s == "ETM", each = nrow(dep))))
    o <- rowSums(ifelse(use & rep(s == "OLI", each = nrow(dep)), dep, 0)) / pmax(1, rowSums(use & rep(s == "OLI", each = nrow(dep))))
    lp <- rowMeans(L)
    stats::coef(stats::lm(I(e - o) ~ lp))[2]
  }
  s0 <- slope(FALSE); s1 <- slope(TRUE)
  expect_true(abs(s1) < 0.4 * abs(s0))
  r0 <- run(FALSE)
  k0 <- r0$k$k[r0$k$var == "ndvi" & r0$k$sensor == "ETM"]
  expect_true(abs(k0) < 0.03)
})
