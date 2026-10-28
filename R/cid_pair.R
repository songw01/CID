## Per gene-pair cell type x cell type covariance decomposition (CID core).
## Ported from scripts_wms/R_functions.v5_optimized.R (calculate_cid.per.pair_v3,
## calculate.dx_weights.gene, calculate.dx_contrib).

#' Share of a log-scale bulk deviation attributable to each cell type
#'
#' For one sample: with cell-type contributions `vec` (scaled by 2^mu), the
#' contribution of cell type k is `dx - log2(sum(vec[-k]))`, normalised to sum
#' to 1. An `"eta"` entry (prior count) is included in the computation and then
#' dropped.
#'
#' @param vec named numeric vector of scaled cell-type contributions (may include "eta").
#' @param dx bulk log-deviation from the gene mean for this sample.
#' @param screen.low only attribute to cell types needed to explain `dx`
#'   within relative error `dthresh`.
#' @param dthresh relative error threshold for `screen.low`.
#' @return named vector of contribution shares (cell types only).
#' @export
dx_contrib <- function(vec, dx, screen.low = TRUE, dthresh = 0.05) {
  contrib <- dx - vapply(seq_along(vec), function(ii) log2(sum(vec[-ii])), numeric(1))

  if (screen.low) {
    ii <- order(vec, decreasing = TRUE)
    vec.sort <- vec[ii]
    dx.estim <- log2(cumsum(vec.sort)) + (sum(vec.sort) - cumsum(vec.sort)) / sum(vec.sort)
    dx.error <- (dx - dx.estim) / dx
    valid.idx <- ii[which(abs(dx.error) > dthresh)]
    contrib.prop <- rep(0, length(vec)); names(contrib.prop) <- names(vec)
    contrib.prop[valid.idx] <- contrib[valid.idx] / sum(contrib[valid.idx])
  } else {
    contrib.prop <- contrib / sum(contrib)
    names(contrib.prop) <- names(vec)
  }

  if (any(names(contrib.prop) == "eta")) {
    contrib.prop <- contrib.prop[names(contrib.prop) != "eta"]
    contrib.prop <- contrib.prop / sum(contrib.prop)
  }
  contrib.prop
}

#' Per-sample cell-type weights of a gene's bulk log-deviation
#'
#' @param bv.j bulk log2 expression of the gene (named by sample).
#' @param dv.j samples x cell types deconvolved expression of the gene
#'   (linear scale, same scale as the CPM used for `bv.j`).
#' @param prior.count scalar or per-sample prior count (the "eta" term).
#' @inheritParams dx_contrib
#' @return samples x cell types matrix of weights (rows sum to 1).
#' @export
dx_weights_gene <- function(bv.j, dv.j, screen.low = FALSE, dthresh = 0.05, prior.count = 2) {
  mu.j <- mean(bv.j, na.rm = TRUE)
  delta <- bv.j - mu.j
  dv.jj <- cbind(dv.j, prior.count)
  colnames(dv.jj)[ncol(dv.jj)] <- "eta"
  scaled.dv.j <- dv.jj / 2^mu.j

  out <- matrix(0, nrow = nrow(dv.j), ncol = ncol(dv.j),
                dimnames = list(rownames(dv.j), colnames(dv.j)))
  for (ii in seq_len(nrow(scaled.dv.j))) {
    out[ii, ] <- dx_contrib(scaled.dv.j[ii, ], delta[ii], screen.low = screen.low, dthresh = dthresh)
  }
  out
}

#' CID for one gene pair: cell type x cell type covariance of log2 bulk deviations
#'
#' Each sample's centred log2 bulk expression of a gene is split across cell
#' types; entry (n, m) is the covariance of gene 1's part in cell type n with
#' gene 2's part in cell type m. Diagonal = within cell type, off-diagonal =
#' cross cell type (see [cid_within_cross()]).
#'
#' Methods:
#' * `"lmdi"` (default): exact additive split of the log2 deviation by the
#'   log-mean Divisia index ([lmdi_contrib()]). Each cell type is credited with
#'   its *change* from its usual level, so a cell type expressing the gene at a
#'   high but stable level gets ~0. Prior count and deconvolution mismatch go to
#'   an `eta` term, reported as `eta.cov`; `sum(ct.cov) + eta.cov == tot.cov`.
#'   When several cell types vary at once, part of the log2 covariance is an
#'   inherent log-scale interaction and appears in the cross terms.
#' * `"count.normalized"` (legacy): split by each cell type's *share* of the
#'   gene in that sample. Stable high expressers absorb covariance.
#' * `"exact.normalized"` (legacy, used by the original LR workflow):
#'   leave-one-out log attribution rescaled to sum to 1 ([dx_weights_gene()]).
#'
#' @param g1.id,g2.id gene identifiers (used for labelling).
#' @param g1.bulk,g2.bulk bulk log2 expression, named by sample.
#' @param g1.deconv,g2.deconv samples x cell types deconvolved expression on
#'   the linear scale matching `2^bulk` (e.g. InstaPrism Z from `cpm.norm`).
#' @param method `"lmdi"`, `"count.normalized"` or `"exact.normalized"`.
#' @param prior.count scalar or per-sample prior count, for `"exact.normalized"`
#'   (use `lognormalize_cpm()$prior.count.scaled`).
#' @param ns.min minimum number of usable samples.
#' @param nperm number of sample permutations for p-values (`NULL` to skip).
#' @param seed random seed for permutations.
#' @inheritParams dx_contrib
#' @return data.frame with one row per (celltype.1, celltype.2): `ct.cov`,
#'   `ct.cor` (`ct.cov` scaled by the bulk SDs), `tot.cov`, `tot.cor`,
#'   `eta.cov` (`"lmdi"` only; covariance in terms involving `eta`) and, if
#'   `nperm` is set, `p.value` and `adj.p.value` (BH within the pair).
#'   `NULL` when fewer than `ns.min` samples are usable. Legacy methods drop
#'   samples where either gene has zero deconvolved expression; `"lmdi"` keeps
#'   them (they are valid low-expression samples) and drops only `NA`s.
#' @export
cid_pair <- function(g1.id, g2.id, g1.bulk, g2.bulk, g1.deconv, g2.deconv,
                     method = c("lmdi", "count.normalized", "exact.normalized"),
                     prior.count = 2, screen.low = FALSE, dthresh = 0.05,
                     ns.min = 5, nperm = 100, seed = 1234) {
  method <- match.arg(method)
  if (length(g1.bulk) != length(g2.bulk)) stop("Bulk expressions from the genes don't match in length.")
  if (any(names(g1.bulk) != names(g2.bulk))) stop("Bulk expressions from the genes don't match in sample names.")
  if (any(colnames(g1.deconv) != colnames(g2.deconv))) stop("Deconvolved gene expressions don't match in celltype names")
  if (any(rownames(g1.deconv) != rownames(g2.deconv))) stop("Deconvolved gene expressions don't match in sample names")
  if (any(rownames(g1.deconv) != names(g1.bulk))) stop("Bulk and deconvolved samples do not match.")

  ## drop samples where either gene has no deconvolved expression
  ## (samples with any NA, e.g. a missing pseudobulk, are dropped too)
  drop <- is.na(g1.bulk) | is.na(g2.bulk) | rowSums(is.na(g1.deconv)) > 0 |
    rowSums(is.na(g2.deconv)) > 0
  if (method != "lmdi")
    drop <- drop | (rowSums(g1.deconv, na.rm = TRUE) < 1e-320) | (rowSums(g2.deconv, na.rm = TRUE) < 1e-320)
  if (sum(!drop, na.rm = TRUE) < ns.min) return(NULL)
  if (any(drop)) {
    g1.bulk <- g1.bulk[!drop]; g2.bulk <- g2.bulk[!drop]
    g1.deconv <- g1.deconv[!drop, , drop = FALSE]; g2.deconv <- g2.deconv[!drop, , drop = FALSE]
    ## keep a per-sample prior count aligned with the retained samples
    if (length(prior.count) == length(drop)) prior.count <- prior.count[!drop]
  }

  ns <- length(g1.bulk)
  var.tot <- c(var(g1.bulk, na.rm = TRUE), var(g2.bulk, na.rm = TRUE))
  cor.tot <- cor(g1.bulk, g2.bulk)
  cov.tot <- cov(g1.bulk, g2.bulk)
  d1 <- g1.bulk - mean(g1.bulk, na.rm = TRUE)
  d2 <- g2.bulk - mean(g2.bulk, na.rm = TRUE)

  eta.cov <- NULL
  if (method == "lmdi") {
    C1 <- lmdi_contrib(g1.bulk, g1.deconv)
    C2 <- lmdi_contrib(g2.bulk, g2.deconv)
    C1 <- sweep(C1, 2, colMeans(C1)); C2 <- sweep(C2, 2, colMeans(C2))
    cts <- colnames(g1.deconv)
    m1 <- C1[, cts, drop = FALSE]
    m2 <- C2[, cts, drop = FALSE]
    covm <- crossprod(m1, m2) / (ns - 1)
    eta.cov <- cov.tot - sum(covm)
  } else {
    if (method == "count.normalized") {
      w1 <- g1.deconv / rowSums(g1.deconv, na.rm = TRUE)
      w2 <- g2.deconv / rowSums(g2.deconv, na.rm = TRUE)
    } else {
      w1 <- dx_weights_gene(g1.bulk, g1.deconv, screen.low, dthresh, prior.count)
      w2 <- dx_weights_gene(g2.bulk, g2.deconv, screen.low, dthresh, prior.count)
    }
    ## fractionated deviations: samples x cell types
    m1 <- w1 * d1
    m2 <- w2 * d2
    covm <- crossprod(m1, m2) / (ns - 1)
  }
  norm.c <- sqrt(var.tot[1] * var.tot[2])
  covm.decon <- covm / norm.c

  df <- as.data.frame(as.table(covm), stringsAsFactors = FALSE)
  colnames(df) <- c("celltype.1", "celltype.2", "ct.cov")
  df <- data.frame(gene.1 = g1.id, gene.2 = g2.id, df, stringsAsFactors = FALSE)
  df$ct.cor <- as.vector(covm.decon)
  df$tot.cov <- cov.tot
  df$tot.cor <- cor.tot
  if (!is.null(eta.cov)) df$eta.cov <- eta.cov

  if (!is.null(nperm)) {
    set.seed(seed)
    hits <- Reduce(`+`, replicate(nperm, {
      mf <- crossprod(m1, m2[sample.int(ns), , drop = FALSE]) / (ns - 1) / norm.c
      (abs(mf) > abs(covm.decon)) & (sign(mf) == sign(covm.decon))
    }, simplify = FALSE))
    df$p.value <- as.vector(hits) / nperm
    df$adj.p.value <- p.adjust(df$p.value, "BH")
  }
  df[order(df$ct.cov, decreasing = TRUE), ]
}

#' Summarise CID output into within- and cross-cell-type covariance
#'
#' @param cid data.frame from [cid_pair()] or [cid_lr_each()] (may hold many pairs).
#' @return one row per gene pair: `cov_within` (sum of diagonal), `cov_cross`
#'   (sum of off-diagonal), `tot.cov`, `tot.cor`, and `frac_within_abs`.
#'   `cov_within + cov_cross == tot.cov` for `count.normalized`; for `lmdi`,
#'   `cov_within + cov_cross + eta.cov == tot.cov`.
#' @export
cid_within_cross <- function(cid) {
  key <- paste(cid$gene.1, cid$gene.2, sep = "\r")
  diag <- cid$celltype.1 == cid$celltype.2
  out <- data.frame(
    gene.1 = tapply(cid$gene.1, key, `[`, 1),
    gene.2 = tapply(cid$gene.2, key, `[`, 1),
    cov_within = tapply(cid$ct.cov * diag, key, sum),
    cov_cross  = tapply(cid$ct.cov * !diag, key, sum),
    tot.cov = tapply(cid$tot.cov, key, `[`, 1),
    tot.cor = tapply(cid$tot.cor, key, `[`, 1),
    stringsAsFactors = FALSE, row.names = NULL)
  if ("eta.cov" %in% names(cid)) out$eta.cov <- as.vector(tapply(cid$eta.cov, key, `[`, 1))
  out$frac_within_abs <- abs(out$cov_within) / (abs(out$cov_within) + abs(out$cov_cross))
  out[order(-abs(out$tot.cor)), ]
}
