#' Cell type x cell type CID matrix for one gene pair
#'
#' @param cid [cid_pair()] output (or a subset of [cid_lr_each()] for one gene pair).
#' @param value column to plot (`"ct.cor"` or `"ct.cov"`).
#' @param fdr mark cells with `adj.p.value` below this.
#' @return ggplot.
#' @export
plot_cid_pair <- function(cid, value = "ct.cor", fdr = 0.05) {
  d <- cid
  d$val <- d[[value]]
  d$label <- if ("adj.p.value" %in% names(d)) ifelse(d$adj.p.value < fdr, "*", "") else ""
  lim <- max(abs(d$val), na.rm = TRUE)
  ggplot(d, aes(celltype.1, celltype.2, fill = val)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = label), size = 5) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim)) +
    labs(x = paste(unique(d$gene.1), collapse = ";"), y = paste(unique(d$gene.2), collapse = ";"),
         fill = value, title = "CID: gene 1 in x cell type, gene 2 in y cell type") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

#' Within vs cross-cell-type covariance across gene pairs
#'
#' @param tab [cov_pairs_table()] output.
#' @return ggplot.
#' @export
plot_cov_exact <- function(tab) {
  ggplot(tab, aes(cov_within, cov_cross, colour = cor_total)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 1.4, alpha = 0.8) +
    scale_colour_gradient2(low = "#2166ac", mid = "grey85", high = "#b2182b", limits = c(-1, 1)) +
    labs(x = "Within-cell-type covariance", y = "Cross-cell-type covariance", colour = "Bulk r",
         title = "Bulk gene-gene covariance: within vs cross cell type") +
    theme_bw()
}

#' variancePartition covariance components for the top gene pairs
#'
#' @param vp_tab `vp_cov_decompose()$pairs`.
#' @param top number of pairs (largest total |covariance|).
#' @param exclude components to leave out; `CellType` by default, as it reflects
#'   cell-type identity rather than co-variation across samples.
#' @return ggplot.
#' @export
plot_vp_pairs <- function(vp_tab, top = 30, exclude = "CellType") {
  cols <- setdiff(grep("^cov_", names(vp_tab), value = TRUE),
                  c("cov_cross_shared", "cov_celltype_spec", paste0("cov_", exclude)))
  lab <- sub("^cov_", "", cols)
  lab[lab == "Sample"] <- "Cross-cell-type (shared, Sample)"
  lab[lab == "Residuals"] <- "Cell type-specific (Sample x CellType)"
  tot <- rowSums(vp_tab[, cols, drop = FALSE])
  sel <- utils::head(order(-abs(tot)), top)
  pr <- paste(vp_tab$gene1[sel], vp_tab$gene2[sel], sep = "-")
  d <- data.frame(pair = factor(rep(pr, length(cols)), levels = rev(pr)),
                  component = rep(lab, each = length(sel)),
                  cov = unlist(vp_tab[sel, cols], use.names = FALSE))
  ggplot(d, aes(cov, pair, fill = component)) + geom_col() + geom_vline(xintercept = 0) +
    scale_fill_manual(values = c("#d95f02", "#1b9e77", "#7570b3", "#e7298a", "#66a61e")[seq_along(lab)]) +
    labs(x = "Covariance contribution (correlation scale)", y = NULL, fill = NULL,
         title = "variancePartition covariance components, top pairs") +
    theme_bw() + theme(legend.position = "bottom")
}
