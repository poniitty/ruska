# A small synthetic site and its cube, built once and shared by the tests
test_base <- file.path(tempdir(), "ruska_test_s2")
if (!dir.exists(file.path(test_base, "synthetic", "ruska", "cube"))) {
  suppressMessages({
    simulate_s2_site(test_base, nrow = 16, ncol = 18, years = 2021:2022, revisit = 3, seed = 42)
    build_cube("synthetic", test_base)
  })
}
test_truth <- readRDS(file.path(test_base, "synthetic", "truth.rds"))
test_cube <- open_cube(file.path(test_base, "synthetic", "ruska", "cube"))
