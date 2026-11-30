#' Log-normalize bulk counts with a library-size-scaled prior count
#'
#' TMM-normalized CPM plus a log2-CPM in which the prior count is scaled per
#' sample by library size (same scheme as edgeR's `cpm(log = TRUE)`). The scaled
#' prior count enters the LMDI decomposition through the remainder term `eta`.
#'
#' @param cnt genes x samples count matrix.
#' @param prior.count prior count added before the log.
#' @return list with `cpm.norm` (linear CPM, the input for InstaPrism),
#'   `cpm.lognorm` (log2 CPM), and `prior.count.scaled` (per sample).
#' @export
lognormalize_cpm <- function(cnt, prior.count = 2) {
  x <- edgeR::DGEList(counts = cnt)
  x <- edgeR::calcNormFactors(x)
  cpm_wo_log2 <- edgeR::cpm(x, log = FALSE, prior.count = prior.count)

  nlib <- x$samples$lib.size * x$samples$norm.factors
  prior.count.scaled <- prior.count * length(nlib) * nlib / sum(nlib)
  names(prior.count.scaled) <- colnames(cnt)

  cpm_wt_log2 <- t(log2((t(cpm_wo_log2 / 1e6) * nlib + prior.count.scaled) /
                          (nlib + 2 * prior.count.scaled) * 1e6))

  list(cpm.norm = cpm_wo_log2, cpm.lognorm = cpm_wt_log2,
       prior.count.scaled = prior.count.scaled)
}

