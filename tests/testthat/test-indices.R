spec <- function(name) as.list(ruska:::sim_endmembers[name, ])

test_that("indices match hand calculations", {
  g <- spec("green")
  ind <- calc_indices(g, c("ndvi", "nirv", "ndmi", "psri", "mari", "rcc", "gcc", "cire"))
  expect_equal(ind$ndvi, (0.48 - 0.04) / (0.48 + 0.04))
  expect_equal(ind$nirv, ind$ndvi * 0.48)
  expect_equal(ind$ndmi, (0.48 - 0.24) / (0.48 + 0.24))
  expect_equal(ind$psri, (0.04 - 0.04) / 0.35)
  expect_equal(ind$mari, (1 / 0.09 - 1 / 0.12) * 0.45)
  expect_equal(ind$rcc, 0.04 / (0.04 + 0.09 + 0.04))
  expect_equal(ind$cire, 0.45 / 0.12 - 1)
})

test_that("autumn indices separate yellow and red leaves from green", {
  ind <- lapply(c("green", "yellow", "red"), function(s) calc_indices(spec(s), c("psri", "mari", "ndvi")))
  names(ind) <- c("green", "yellow", "red")
  expect_gt(ind$yellow$psri, ind$green$psri + 0.2)
  expect_gt(ind$red$mari, 2 * ind$green$mari)
  expect_gt(ind$red$mari, 2 * ind$yellow$mari)
  expect_gt(ind$green$ndvi, ind$yellow$ndvi)
})

test_that("indices keep the shape of matrices and guard dark pixels", {
  m <- lapply(spec("green"), function(v) matrix(v, 3, 4))
  m$B03[1, 1] <- 0.005
  ind <- calc_indices(m, c("ndvi", "mari"))
  expect_equal(dim(ind$ndvi), c(3, 4))
  expect_true(is.na(ind$mari[1, 1]))
  expect_false(anyNA(ind$mari[-1]))
})

test_that("unknown indices and missing bands give errors", {
  expect_error(calc_indices(spec("green"), "foo"), "Unknown index")
  expect_error(calc_indices(list(B04 = 0.1), "ndvi"), "Bands missing")
  expect_equal(index_bands(c("ndvi", "psri")), c("B02", "B04", "B06", "B08"))
  expect_true(all(default_indices() %in% ruska_indices()$index))
})
