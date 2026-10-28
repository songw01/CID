#' Long format: one row per sample x cell type
#' @keywords internal
#' @noRd
make_long <- function(Z, sample_meta = NULL) {
  cts <- names(Z); smp <- rownames(Z[[1]])
  long_expr <- do.call(rbind, Z)
  info <- data.frame(Sample = factor(rep(smp, times = length(cts))),
                     CellType = factor(rep(cts, each = length(smp))))
  rownames(long_expr) <- rownames(info) <- paste(info$Sample, info$CellType, sep = "__")
  if (!is.null(sample_meta)) {
    extra <- sample_meta[as.character(info$Sample), , drop = FALSE]
    extra <- extra[, setdiff(colnames(extra), c("Sample", "CellType")), drop = FALSE]
    info <- cbind(info, extra)
    rownames(info) <- rownames(long_expr)
  }
  list(expr = t(long_expr), info = info)
}

#' Mixed-model decomposition of gene-gene covariance with variancePartition
#'
#' variancePartition partitions variance, so covariance is obtained through
#' the polarization identity `Cov(g, h) = [Var(g + h) - Var(g) - Var(h)] / 2`
#' applied to each variance component. Data are in long format (rows = sample
#' x cell type), fitted with e.g. `~ (1|CellType) + (1|Sample) + (1|Batch)`:
#' * `Sample`: co-variation shared across cell types (cross-cell-type);
#' * `Residuals`: sample x cell-type specific co-variation (cell type-specific);
#' * `CellType`: co-variation from cell-type identity (marker structure), not
#'   across samples.
#'
#' @param Z array or list (see [as_z_list()]), linear scale.
#' @param pairs data.frame with columns `gene1`, `gene2`.
#' @param sample_meta optional data.frame of sample covariates, rownames = samples.
#' @param formula variancePartition formula; must include `(1|CellType)` and `(1|Sample)`.
#' @param scale `"expression"` (default): per-cell-type expression
#'   `log2(Z_k / w_k + 1)`. A regulator acting in every cell type then appears
#'   as a clean `Sample` effect and composition variation is removed.
#'   `"contribution"`: model `Z_k` (proportion x expression), which sums to bulk,
#'   but a shared regulator is rescaled by `w_k` per cell type and partly lands
#'   in the residual.
#' @param W samples x cell types proportions (required for `"expression"`).
#' @param min_prop drop sample x cell-type observations below this proportion
#'   (expression scale only; their expression estimates are unreliable).
#' @param scale_genes scale each gene to unit (within-cell-type) SD, so components
#'   are on a correlation scale and comparable across pairs.
#' @param BPPARAM BiocParallel parameter.
#' @param ... passed to `variancePartition::fitVarPartModel()` (e.g. `showWarnings = FALSE`).
#' @return list with `pairs` (one row per pair: `cov_<component>`, plus aliases
#'   `cov_cross_shared` = Sample, `cov_celltype_spec` = Residuals, and
#'   `frac_celltype_spec_abs`) and `var_components` (per gene, raw variances).
#' @export
vp_cov_decompose <- function(Z, pairs, sample_meta = NULL,
                             formula = ~ (1 | CellType) + (1 | Sample),
                             scale = c("expression", "contribution"), W = NULL,
                             min_prop = 0.02, scale_genes = TRUE, BPPARAM = NULL, ...) {
  if (!requireNamespace("variancePartition", quietly = TRUE))
    stop("Install variancePartition (Bioconductor).")
  if (is.null(BPPARAM)) BPPARAM <- BiocParallel::SerialParam()
  scale <- match.arg(scale)
  Z <- as_z_list(Z)
  if (scale == "expression" && identical(attr(Z, "method"), "proportional_allocation"))
    stop("Z from deconvolve_nnls() splits each sample's bulk deviation across cell types by ",
         "the reference profile, so it carries no cell type-specific variation on the ",
         "expression scale. Use InstaPrism/BayesPrism or z_from_paired_sc(), ",
         "or scale = 'contribution'.")
  pairs <- as.data.frame(pairs)[, c("gene1", "gene2")]
  genes <- unique(c(pairs$gene1, pairs$gene2))
  miss <- setdiff(genes, colnames(Z[[1]]))
  if (length(miss)) stop("Genes not in Z: ", paste(utils::head(miss, 5), collapse = ", "))
  Zg <- lapply(Z, function(z) z[, genes, drop = FALSE])

  if (scale == "expression") {
    if (is.null(W)) stop("W (samples x cell types proportions) is required for scale = 'expression'.")
    if (!all(names(Zg) %in% colnames(W))) stop("Cell types in Z missing from W.")
    Zg <- lapply(stats::setNames(names(Zg), names(Zg)), function(k) {
      wk <- W[rownames(Zg[[k]]), k]
      x <- log2(Zg[[k]] / pmax(wk, 1e-8) + 1)
      x[wk < min_prop, ] <- NA
      x
    })
  }
  L <- make_long(Zg, sample_meta)
  keep <- colSums(is.na(L$expr)) == 0
  L$expr <- L$expr[, keep, drop = FALSE]
  L$info <- droplevels(L$info[keep, , drop = FALSE])
  if (scale_genes) {
    sdg <- if (scale == "contribution") {
      apply(Reduce(`+`, Zg), 2, sd)[rownames(L$expr)]
    } else {
      apply(L$expr, 1, function(v) sd(v - ave(v, L$info$CellType)))
    }
    L$expr <- L$expr / sdg
  }

  sums <- L$expr[pairs$gene1, , drop = FALSE] + L$expr[pairs$gene2, , drop = FALSE]
  rownames(sums) <- paste(pairs$gene1, pairs$gene2, sep = "+")
  resp <- rbind(L$expr, sums)

  vc <- variancePartition::fitVarPartModel(
    resp, formula, L$info, BPPARAM = BPPARAM, ...,
    fxn = function(fit) variancePartition::calcVarPart(fit, returnFractions = FALSE))
  vc <- do.call(rbind, vc)
  rownames(vc) <- rownames(resp)

  comp <- colnames(vc)
  covc <- (vc[rownames(sums), comp, drop = FALSE] -
             vc[pairs$gene1, comp, drop = FALSE] -
             vc[pairs$gene2, comp, drop = FALSE]) / 2
  out <- data.frame(pairs, covc, check.names = FALSE, row.names = NULL)
  colnames(out)[-(1:2)] <- paste0("cov_", comp)
  out$cov_cross_shared <- out$cov_Sample
  out$cov_celltype_spec <- out$cov_Residuals
  out$frac_celltype_spec_abs <- abs(out$cov_celltype_spec) /
    (abs(out$cov_celltype_spec) + abs(out$cov_cross_shared))
  list(pairs = out, var_components = vc[rownames(L$expr), , drop = FALSE])
}
