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
