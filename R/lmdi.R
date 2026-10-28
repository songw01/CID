## Exact additive split of log2 bulk deviations across cell types (LMDI).
##
## For a gene in sample i, let T_i = 2^b_i be the bulk on the linear scale
## (b = the log2 values you analyse, prior count included) and
## G = 2^mean(b) its geometric mean. With components Z_ik (cell types) plus
## eta_i = T_i - sum_k Z_ik (prior count and any deconvolution mismatch),
## and pi_k = mean_i(Z_ik / T_i) the average share of component k,
##
##   b_i - mean(b) = log2(T_i / G) = sum_k (Z_ik - G pi_k) / (L(T_i, G) ln 2)
##
## exactly, where L(a, c) = (a - c) / (ln a - ln c) is the logarithmic mean.
## Each cell type is credited with its departure from its usual level, so a
## cell type expressing the gene at a high but stable level gets ~0.

#' Logarithmic mean
#' @keywords internal
#' @noRd
log_mean <- function(a, c) {
  out <- (a - c) / (log(a) - log(c))
  same <- abs(a - c) <= 1e-10 * pmax(abs(a), abs(c))
  out[same] <- a[same]
  out
}

#' LMDI contributions of cell types to log2 bulk deviations
#'
#' Splits each sample's centred log2 bulk expression of a gene exactly into
#' cell-type contributions plus an `eta` term (prior count, and any mismatch
#' between the deconvolution and the bulk). Contributions are based on how far
#' each cell type moved from its usual level, so cell types that express the
#' gene at a high but stable level receive little credit.
#'
#' @param bulk_log log2 bulk expression of one gene, named by sample (e.g. a
#'   row of `lognormalize_cpm()$cpm.lognorm`).
#' @param deconv samples x cell types deconvolved expression of the gene on the
#'   linear scale matching `2^bulk_log` (e.g. InstaPrism Z from `cpm.norm`).
#' @return samples x (cell types + `eta`) matrix; rows sum exactly to
#'   `bulk_log - mean(bulk_log)`.
#' @export
lmdi_contrib <- function(bulk_log, deconv) {
  deconv <- as.matrix(deconv)
  if (length(bulk_log) != nrow(deconv)) stop("bulk_log and deconv differ in number of samples.")
  tot <- 2^bulk_log
  eta <- tot - rowSums(deconv)
  comp <- cbind(deconv, eta = eta)
  G <- 2^mean(bulk_log)
  pi_k <- colMeans(comp / tot)
  L <- log_mean(tot, G)
  sweep(comp, 2, G * pi_k, "-") / (L * log(2))
}

#' LMDI contributions for many genes at once
#'
#' @param bulk_log samples x genes log2 bulk.
#' @param Z list (one per cell type) of samples x genes linear-scale matrices
#'   (see [as_z_list()]), same samples and genes as `bulk_log`.
#' @return named list of samples x genes contribution matrices: one per cell
#'   type plus `eta`. Their sum equals the column-centred `bulk_log`.
#' @keywords internal
lmdi_contrib_matrix <- function(bulk_log, Z) {
  tot <- 2^bulk_log
  comp <- c(Z, list(eta = tot - Reduce(`+`, Z)))
  G <- 2^colMeans(bulk_log)
  L <- log_mean(tot, matrix(G, nrow(tot), ncol(tot), byrow = TRUE))
  denom <- L * log(2)
  lapply(comp, function(z) {
    pi_k <- colMeans(z / tot)
    sweep(z, 2, G * pi_k, "-") / denom
  })
}
