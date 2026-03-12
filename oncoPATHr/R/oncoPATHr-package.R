#' @title oncoPATHr: Pathway-Level Treatment Resistance from Mutation Data
#'
#' @description Extends VNNBio into clinical oncology by converting somatic
#'   mutation data (MAF files) into pathway-level treatment resistance and
#'   sensitivity profiles.
#'
#' @import methods
#' @importFrom Matrix sparseMatrix nnzero
#' @importFrom S4Vectors DataFrame
#' @importFrom ggplot2 ggplot aes geom_tile geom_col geom_point
#'   coord_flip labs theme_minimal theme element_text element_blank
#'   scale_fill_gradient2 scale_fill_manual scale_color_manual
#'   facet_wrap guides guide_colorbar .data
#' @importFrom data.table fread
#' @importFrom stats setNames median
#' @importFrom utils head tail read.delim
#'
#' @aliases oncoPATHr-package
#' @keywords internal
"_PACKAGE"
