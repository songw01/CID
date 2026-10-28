#' Legacy function names from scripts_wms/R_functions.v5*.R
#'
#' Kept so existing analysis scripts run after `library(CID)` in place of
#' `source("R_functions.v5_optimized.R")`. New code should use the snake_case
#' functions they wrap.
#'
#' | Legacy | New |
#' |---|---|
#' | `lognormalize.cpm` | [lognormalize_cpm()] |
#' | `get_normalized_ct_specific_expr` | [normalize_ct_expr()] |
#' | `calculate.dx_contrib` | [dx_contrib()] |
#' | `calculate.dx_weights.gene` | [dx_weights_gene()] |
#' | `calculate_cid.per.pair_v3` | [cid_pair()] |
#' | `CID.LR_each` | [cid_lr_each()] |
#' | `CID.LR_workflow` | [cid_lr_workflow()] |
#' | `update_pct_express` | [add_pct_expressed()] + [pct_expressed_seurat()] |
#'
#' @param seu Seurat object.
#' @param ct.col cell-type column in `seu@meta.data`.
#' @param calculate.pct attach percent expressing (needs `seu`).
#' @param cid.dat CID output to annotate.
#' @param ... arguments of the wrapped function.
#' @param method CID method (legacy default kept).
#' @inheritParams cid_lr_each
#' @inheritParams cid_lr_workflow
#' @name legacy
NULL

#' @rdname legacy
#' @export
lognormalize.cpm <- function(...) lognormalize_cpm(...)

#' @rdname legacy
#' @export
get_normalized_ct_specific_expr <- function(...) normalize_ct_expr(...)

#' @rdname legacy
#' @export
calculate.dx_contrib <- function(...) dx_contrib(...)

#' @rdname legacy
#' @export
calculate.dx_weights.gene <- function(...) dx_weights_gene(...)

#' @rdname legacy
#' @export
calculate_cid.per.pair_v3 <- function(..., method = "count.normalized") cid_pair(..., method = method)

#' @rdname legacy
#' @export
CID.LR_each <- function(ligand.gene, receptor.gene, bulk.lognorm, prior.count, deconv.gene.expr,
                        seu = NULL, ct.col = NULL, calculate.pct = FALSE) {
  pct <- if (calculate.pct) pct_expressed_seurat(seu, ct.col, c(ligand.gene, receptor.gene)) else NULL
  cid_lr_each(ligand.gene, receptor.gene, bulk.lognorm, deconv.gene.expr,
              prior.count = prior.count, method = "exact.normalized", pct = pct,
              nperm = 100, seed = 1234)
}

#' @rdname legacy
#' @export
CID.LR_workflow <- function(int.table, bulk.lognorm, deconv.gene.expr, prior.count, seu, ct.col,
                            pct.cutoff = 5, pval.cutoff = 0.05) {
  genes <- unique(trimws(unlist(strsplit(c(int.table$ligand.symbol, int.table$receptor.symbol), ","))))
  cid_lr_workflow(int.table, bulk.lognorm, deconv.gene.expr, prior.count = prior.count,
                  pct = pct_expressed_seurat(seu, ct.col, genes),
                  pct.cutoff = pct.cutoff, pval.cutoff = pval.cutoff,
                  method = "exact.normalized", nperm = 100, seed = 1234)
}

#' @rdname legacy
#' @export
update_pct_express <- function(cid.dat, seu, ct.col) {
  add_pct_expressed(cid.dat, pct_expressed_seurat(seu, ct.col, union(cid.dat$gene.1, cid.dat$gene.2)))
}
