#' CID: Cell-Type Interaction Decomposition of bulk gene-gene covariance
#'
#' Bulk expression of a gene is the sum of its cell-type contributions, so the
#' bulk covariance between two genes splits into terms for gene 1 in cell type
#' *n* and gene 2 in cell type *m*. The diagonal (*n = m*) is the
#' within-cell-type part and the off-diagonal is the cross-cell-type part.
#'
#' Main entry points:
#' * Inputs: [as_z_list()] (InstaPrism / BayesPrism arrays), [z_from_paired_sc()],
#'   [deconvolve_nnls()], [deconvolve_bayesprism()], [lognormalize_cpm()].
#' * Per gene pair, cell type x cell type: [cid_pair()], summarised by
#'   [cid_within_cross()].
#' * Ligand-receptor workflow: [cid_lr_each()], [cid_lr_workflow()],
#'   [pct_expressed()].
#' * Matrix-wide decomposition: [cov_decompose_exact()], [cov_pairs_table()].
#' * Mixed-model decomposition: [vp_cov_decompose()] (variancePartition).
#' * Plots: [plot_cid_pair()], [plot_cov_exact()], [plot_vp_pairs()].
#' * Simulation with known truth: [simulate_cid()].
#'
#' @keywords internal
#' @importFrom stats cov cor var sd ave p.adjust rnorm rpois rgamma rlnorm rbinom
#' @importFrom ggplot2 ggplot aes geom_point geom_col geom_tile geom_text geom_hline geom_vline
#' @importFrom ggplot2 scale_colour_gradient2 scale_fill_gradient2 scale_fill_manual labs theme_bw theme
#' @importFrom ggplot2 element_text
"_PACKAGE"

utils::globalVariables(c("cov_within", "cov_cross", "cor_total", "cov", "pair",
                         "component", "celltype.1", "celltype.2", "ct.cor", "label", "val"))
