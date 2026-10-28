## Cell-type-resolved expression ("Z"): per sample, per cell type, per gene.
## Internally a named list (one per cell type) of samples x genes matrices on a
## linear (CPM) scale, so that sum over cell types = bulk.

#' Convert deconvolution output to a list of per-cell-type matrices
#'
#' @param x samples x genes x cell types array (`InstaPrism::get_Z_array()`,
#'   BayesPrism `Z`), or a named list of samples x genes matrices.
#' @return named list of samples x genes matrices.
#' @export
as_z_list <- function(x) {
  if (is.array(x) && length(dim(x)) == 3) {
    cts <- dimnames(x)[[3]]
    if (is.null(cts)) cts <- paste0("ct", seq_len(dim(x)[3]))
    out <- lapply(seq_along(cts), function(k) x[, , k])
    names(out) <- cts
    attr(out, "method") <- attr(x, "method")
    return(out)
  }
  if (is.list(x) && !is.null(names(x)) && all(vapply(x, is.matrix, logical(1)))) {
    d <- vapply(x, function(m) dim(m), integer(2))
    if (any(d != d[, 1])) stop("All matrices in the Z list must have the same dimensions.")
    return(x)
  }
  stop("x must be a samples x genes x cell types array or a named list of matrices.")
}

#' @rdname as_z_list
#' @export
as_z_array <- function(x) {
  x <- as_z_list(x)
  a <- array(unlist(x, use.names = FALSE),
             dim = c(dim(x[[1]]), length(x)),
             dimnames = c(dimnames(x[[1]]), list(names(x))))
  a
}

#' Cell-type signature from scRNA-seq
#'
#' @param sc_counts genes x cells counts (dense or sparse).
#' @param cell_type cell-type label per cell.
#' @param donor optional donor label per cell; if given, CPM is computed per
#'   donor pseudobulk and averaged (more robust than pooled cell means).
#' @param min_cells drop cell types with fewer cells.
#' @return genes x cell types CPM matrix.
#' @export
build_signature <- function(sc_counts, cell_type, donor = NULL, min_cells = 10) {
  cell_type <- as.character(cell_type)
  keep_ct <- names(which(table(cell_type) >= min_cells))
  keep <- cell_type %in% keep_ct
  sc_counts <- sc_counts[, keep, drop = FALSE]
  cell_type <- cell_type[keep]
  grp <- if (is.null(donor)) cell_type else paste(cell_type, donor[keep], sep = "||")
  f <- factor(grp)
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
  pb <- as.matrix(sc_counts %*% ind)
  cpm <- sweep(pb, 2, colSums(pb), "/") * 1e6
  ct_of_grp <- sub("\\|\\|.*$", "", colnames(cpm))
  sig <- vapply(split(seq_len(ncol(cpm)), ct_of_grp),
                function(j) rowMeans(cpm[, j, drop = FALSE]), numeric(nrow(cpm)))
  rownames(sig) <- rownames(cpm)
  sig[, sort(colnames(sig)), drop = FALSE]
}

#' Z from matched single-cell data (per-sample, per-cell-type pseudobulk)
#'
#' Best input when the bulk samples have matched sc/snRNA-seq.
#' `Z_ikg = w_ik * CPM_ikg`.
#'
#' @param sc_counts genes x cells counts.
#' @param cell_type,sample cell-type and sample label per cell.
#' @param W optional samples x cell types proportions (e.g. from deconvolving
#'   the bulk, since dissociation biases scRNA composition); default is the
#'   scRNA cell fractions.
#' @param min_cells pseudobulks with fewer cells are set to `NA`.
#' @return list with `Z` (list of samples x genes) and `W`.
#' @export
z_from_paired_sc <- function(sc_counts, cell_type, sample, W = NULL, min_cells = 20) {
  cell_type <- as.character(cell_type); sample <- as.character(sample)
  f <- factor(paste(sample, cell_type, sep = "||"))
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
  pb <- as.matrix(sc_counts %*% ind)
  cpm <- sweep(pb, 2, pmax(colSums(pb), 1), "/") * 1e6
  ncell <- table(f)[colnames(pb)]
  smp <- sort(unique(sample)); cts <- sort(unique(cell_type))
  if (is.null(W)) {
    tab <- table(factor(sample, smp), factor(cell_type, cts))
    W <- unclass(tab / rowSums(tab))
    W <- matrix(W, nrow(W), dimnames = list(smp, cts))
  }
  Z <- lapply(cts, function(k) {
    z <- matrix(NA_real_, length(smp), nrow(sc_counts), dimnames = list(smp, rownames(sc_counts)))
    for (i in smp) {
      key <- paste(i, k, sep = "||")
      if (key %in% colnames(cpm) && ncell[key] >= min_cells) z[i, ] <- W[i, k] * cpm[, key]
    }
    z
  })
  names(Z) <- cts
  attr(Z, "method") <- "paired_pseudobulk"
  list(Z = Z, W = W[, cts, drop = FALSE])
}

#' Simple deconvolution: NNLS proportions + proportional allocation
#'
#' `Z_ikg = y_ig * w_ik S_gk / sum_l w_il S_gl`, so cell types sum to bulk
#' exactly. Within a sample the split of a gene follows the reference
#' profile, so this carries no cell type-specific variation of its own: use it
#' for [cov_decompose_exact()] or `vp_cov_decompose(scale = "contribution")`,
#' and prefer InstaPrism/BayesPrism or [z_from_paired_sc()] otherwise.
#'
#' @param bulk_cpm genes x samples CPM.
#' @param signature genes x cell types CPM ([build_signature()]).
#' @param marker_genes genes used to fit proportions (default all shared genes).
#' @return list with `Z` and `W`.
#' @export
deconvolve_nnls <- function(bulk_cpm, signature, marker_genes = NULL) {
  if (!requireNamespace("nnls", quietly = TRUE)) stop("Install the 'nnls' package.")
  genes <- intersect(rownames(bulk_cpm), rownames(signature))
  bulk_cpm <- bulk_cpm[genes, , drop = FALSE]
  signature <- signature[genes, , drop = FALSE]
  fit_genes <- if (is.null(marker_genes)) genes else intersect(marker_genes, genes)
  W <- t(apply(bulk_cpm[fit_genes, , drop = FALSE], 2, function(b) {
    co <- nnls::nnls(signature[fit_genes, , drop = FALSE], b)$x
    co / max(sum(co), .Machine$double.eps)
  }))
  colnames(W) <- colnames(signature)
  denom <- tcrossprod(W, signature)
  denom[denom == 0] <- .Machine$double.eps
  Y <- t(bulk_cpm)
  Z <- lapply(colnames(signature), function(k) Y * outer(W[, k], signature[, k]) / denom)
  names(Z) <- colnames(signature)
  attr(Z, "method") <- "proportional_allocation"
  list(Z = Z, W = W)
}

#' Deconvolution with BayesPrism
#'
#' @param bulk_counts genes x samples counts.
#' @param sc_counts genes x cells counts.
#' @param cell_type,cell_state labels per cell.
#' @param n_cores cores for `run.prism`.
#' @return list with `Z` (CPM scale, list of samples x genes) and `W`.
#' @export
deconvolve_bayesprism <- function(bulk_counts, sc_counts, cell_type, cell_state = cell_type,
                                  n_cores = 8) {
  if (!requireNamespace("BayesPrism", quietly = TRUE)) stop("Install BayesPrism (github.com/Danko-Lab/BayesPrism).")
  prism <- BayesPrism::new.prism(
    reference = t(as.matrix(sc_counts)), mixture = t(as.matrix(bulk_counts)),
    input.type = "count.matrix", cell.type.labels = cell_type,
    cell.state.labels = cell_state, key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
  bp <- BayesPrism::run.prism(prism = prism, n.cores = n_cores)
  W <- BayesPrism::get.fraction(bp, which.theta = "final", state.or.type = "type")
  lib <- colSums(bulk_counts)
  Z <- lapply(colnames(W), function(k) {
    z <- BayesPrism::get.exp(bp, state.or.type = "type", cell.name = k)
    sweep(z, 1, lib[rownames(z)], "/") * 1e6
  })
  names(Z) <- colnames(W)
  list(Z = Z, W = W)
}

#' Cell-type proportions from a Z array/list
#'
#' Each cell type's share of total expression per sample. With InstaPrism, the
#' fitted `theta` is preferable; this is a fallback when only Z is at hand.
#' @param Z array or list (see [as_z_list()]).
#' @return samples x cell types matrix.
#' @export
proportions_from_z <- function(Z) {
  Z <- as_z_list(Z)
  tot <- vapply(Z, rowSums, numeric(nrow(Z[[1]])), na.rm = TRUE)
  tot / rowSums(tot)
}
