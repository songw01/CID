#' CID: Cell-Type Interaction Decomposition of bulk gene-gene covariance
#'
#' Bulk expression of a gene is the sum of its cell-type contributions, so the
#' bulk covariance between two genes splits into terms for gene 1 in cell type
#' *n* and gene 2 in cell type *m*. The diagonal (*n = m*) is the
#' within-cell-type part and the off-diagonal is the cross-cell-type part.
#'
#' CID splits each cell type's contribution further into an abundance part and
#' a per-cell expression part (two-factor LMDI), which gives three blocks per
#' entry: abundance (A), co-regulation (E) and mixed (M; recruitment-like).
#'
#' Main entry points:
#' * Inputs: [as_z_list()] / [as_z_array()] (InstaPrism or BayesPrism Z),
#'   [lognormalize_cpm()], [mrna_fractions()], [proportions_from_z()],
#'   [refine_fractions()].
#' * Per gene pair, cell type x cell type: [cid_pair_components()]
#'   (A, E and M blocks, or Pearson residuals, with studentized tests), built on
#'   [lmdi2_contrib()], [lmdi_contrib()], [pearson_contrib()], [pearson_residuals()]
#'   and [abundance_cov()].
#' * Ligand-receptor screens: [cid_lr_each()], [cid_lr_workflow()],
#'   [pct_expressed()], [pct_expressed_seurat()], [add_pct_expressed()], with
#'   recalibration against an empirical null ([cid_empirical_null()]).
#' * Cohorts and groups: [cid_meta()], [cid_group_perm()].
#' * Networks and summaries: [cid_lr_table()], [cid_network()], [cid_networks()],
#'   [cid_pathway_summary()], [plot_cid_network()], [cid_quadrants()],
#'   [cid_quadrant_diff()], [plot_cid_quadrants()].
#' * Simulation with known truth: [simulate_cid_components()].
#'
#' @keywords internal
#' @importFrom stats cov cor var sd ave p.adjust rnorm rpois rgamma rlnorm rbinom
#' @importFrom ggplot2 ggplot aes geom_point geom_col geom_tile geom_text geom_hline geom_vline
#' @importFrom ggplot2 scale_colour_gradient2 scale_fill_gradient2 scale_fill_manual labs theme_bw theme
#' @importFrom ggplot2 element_text
"_PACKAGE"

utils::globalVariables(c("cov_within", "cov_cross", "cor_total", "cov", "pair",
                         "component", "celltype.1", "celltype.2", "ct.cor", "label", "val"))
