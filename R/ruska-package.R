#' ruska: pixel-wise multi-index land surface phenology
#'
#' The workflow starts from a site downloaded and classified with the snowman package:
#' [build_cube()] stacks the images into a data cube, [read_cube()] reads it block by block,
#' [qa_weights()] masks clouds, snow and water and [calc_indices()] computes the vegetation indices.
#' [simulate_s2_site()] writes a synthetic site with known phenology for testing.
#'
#' @keywords internal
"_PACKAGE"
