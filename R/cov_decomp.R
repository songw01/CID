#' Exact decomposition of bulk covariance into within- and cross-cell-type parts
#'
#' * `scale = "log2"` (default): decomposes the covariance of the log2 bulk you
#'   analyse, using LMDI contributions ([lmdi_contrib()]); the matrix-wide
#'   counterpart of `cid_pair(method = "lmdi")`.
#'   `total = within + cross + eta`, where `eta` holds terms involving the prior
#'   count and deconvolution mismatch.
#' * `scale = "linear"`: `Cov(y_g, y_h) = sum_k Cov(Z_kg, Z_kh) + sum_{k != l}
#'   Cov(Z_kg, Z_lh)` for CPM-scale bulk `y = sum_k Z_k`. Exact, but on a scale
#'   dominated by the most highly expressed samples.
#'
#' @param Z array or list (see [as_z_list()]), linear (CPM) scale.
#' @param genes genes to include (memory is O(K x G^2); keep to a few thousand).
#' @param scale `"log2"` or `"linear"`.
#' @param bulk_log genes x samples log2 bulk (e.g. `lognormalize_cpm()$cpm.lognorm`)
#'   for `scale = "log2"`. Default: `log2(sum_k Z_k + prior.count)`.
#' @param prior.count prior count for the default `bulk_log`.
#' @return list of genes x genes matrices: `total`, `within`, `cross`,
#'   `per_celltype` (list of within-cell-type covariances) and, for `"log2"`,
#'   `eta`; plus `scale`.
#' @export
cov_decompose_exact <- function(Z, genes = NULL, scale = c("log2", "linear"),
                                bulk_log = NULL, prior.count = 2) {
  scale <- match.arg(scale)
  Z <- as_z_list(Z)
  if (is.null(genes)) genes <- colnames(Z[[1]])
  Zg <- lapply(Z, function(z) z[, genes, drop = FALSE])
  ok <- Reduce(`&`, lapply(Zg, function(z) rowSums(is.na(z)) == 0))
  if (!all(ok)) message("cov_decompose_exact: using ", sum(ok), " samples with all cell types present")
  Zg <- lapply(Zg, function(z) z[ok, , drop = FALSE])

  if (scale == "linear") {
    total <- cov(Reduce(`+`, Zg))
    per_ct <- lapply(Zg, cov)
    within <- Reduce(`+`, per_ct)
    return(list(total = total, within = within, cross = total - within,
                per_celltype = per_ct, scale = scale))
  }

  smp <- rownames(Zg[[1]])
  B <- if (is.null(bulk_log)) {
    log2(Reduce(`+`, Zg) + prior.count)
  } else {
    if (!all(smp %in% colnames(bulk_log)) || !all(genes %in% rownames(bulk_log)))
      stop("bulk_log must contain all samples (columns) and genes (rows) of Z.")
    t(bulk_log[genes, smp, drop = FALSE])
  }
  C <- lmdi_contrib_matrix(B, Zg)
  cts <- names(Zg)
  total <- cov(B)
  per_ct <- lapply(C[cts], cov)
  within <- Reduce(`+`, per_ct)
  ct_sum <- cov(Reduce(`+`, C[cts]))
  list(total = total, within = within, cross = ct_sum - within, eta = total - ct_sum,
       per_celltype = per_ct, scale = scale)
}

#' Gene-pair table from [cov_decompose_exact()]
#'
#' @param dec output of [cov_decompose_exact()].
#' @return data.frame, one row per gene pair (upper triangle), sorted by |bulk r|:
#'   `cov_total`, `cov_within`, `cov_cross`, `cov_eta` (log2 scale only), one
#'   `cov_within_<celltype>` per cell type, `cor_total`, and `frac_within_abs`
#'   (signed terms can cancel, so the share is computed on magnitudes).
#' @export
cov_pairs_table <- function(dec) {
  ut <- which(upper.tri(dec$total), arr.ind = TRUE)
  g <- rownames(dec$total)
  out <- data.frame(gene1 = g[ut[, 1]], gene2 = g[ut[, 2]],
                    cov_total = dec$total[ut], cov_within = dec$within[ut],
                    cov_cross = dec$cross[ut], stringsAsFactors = FALSE)
  if (!is.null(dec$eta)) out$cov_eta <- dec$eta[ut]
  for (k in names(dec$per_celltype)) out[[paste0("cov_within_", k)]] <- dec$per_celltype[[k]][ut]
  sd_g <- sqrt(diag(dec$total))
  out$cor_total <- out$cov_total / (sd_g[ut[, 1]] * sd_g[ut[, 2]])
  out$frac_within_abs <- abs(out$cov_within) / (abs(out$cov_within) + abs(out$cov_cross))
  out[order(-abs(out$cor_total)), ]
}
