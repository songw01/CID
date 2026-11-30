## Ligand-receptor workflow. Ported from CID.LR_each / CID.LR_workflow /
## update_pct_express, without the scCustomize / fuzzy-name-matching dependency:
## percent-expressing is computed directly from counts with exact cell-type names.

#' Percent of cells expressing each gene, per cell type
#'
#' @param counts genes x cells count matrix (dense or sparse).
#' @param cell_type cell-type label per cell.
#' @param genes genes to compute (default: all rows).
#' @return genes x cell types matrix of percentages (0-100).
#' @export
pct_expressed <- function(counts, cell_type, genes = rownames(counts)) {
  genes <- intersect(genes, rownames(counts))
  x <- counts[genes, , drop = FALSE] > 0
  f <- factor(cell_type)
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)),
                              dimnames = list(NULL, levels(f)))
  pct <- as.matrix(x %*% ind)
  sweep(pct, 2, as.vector(table(f)), "/") * 100
}

#' @rdname pct_expressed
#' @param seu Seurat object.
#' @param ct.col cell-type column in `seu@meta.data`.
#' @export
pct_expressed_seurat <- function(seu, ct.col, genes = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) stop("Install SeuratObject.")
  counts <- tryCatch(SeuratObject::LayerData(seu, layer = "counts"),
                     error = function(e) SeuratObject::GetAssayData(seu, slot = "counts"))
  if (is.null(genes)) genes <- rownames(counts)
  pct_expressed(counts, seu[[ct.col, drop = TRUE]], genes)
}

#' Attach percent-expressing columns to CID output
#'
#' @param cid data.frame from [cid_pair_components()] / [cid_lr_each()].
#' @param pct genes x cell types matrix from [pct_expressed()].
#' @return `cid` with `pct.expressed.1` (gene.1 in celltype.1) and
#'   `pct.expressed.2` (gene.2 in celltype.2).
#' @export
add_pct_expressed <- function(cid, pct) {
  cid$pct.expressed.1 <- pct[cbind(match(cid$gene.1, rownames(pct)), match(cid$celltype.1, colnames(pct)))]
  cid$pct.expressed.2 <- pct[cbind(match(cid$gene.2, rownames(pct)), match(cid$celltype.2, colnames(pct)))]
  cid
}

#' CID for one ligand-receptor interaction (all subunit gene pairs)
#'
#' @param ligand.gene,receptor.gene gene symbol(s); complexes are given as
#'   several symbols and every ligand x receptor gene pair is tested.
#' @param bulk.lognorm genes x samples log2 expression (`lognormalize_cpm()$cpm.lognorm`).
#' @param deconv.gene.expr samples x genes x cell types array
#'   (`InstaPrism::get_Z_array()`), same samples as `bulk.lognorm`.
#' @param method `"lmdi2"` (default; two-factor LMDI with abundance, expression
#'   and mixed blocks) or `"pearson"` (Pearson residuals; expression block only),
#'   passed to [cid_pair_components()].
#' @param W samples x cell types proportions (mRNA fractions, see [mrna_fractions()]).
#' @param lib.size effective library sizes, for `"pearson"`.
#' @param target block used for `p.value` / `adj.p.value` with `"lmdi2"`:
#'   `"expr"` (co-regulation, default), `"mixed"` (recruitment-like), `"abund"`
#'   or `"total"`.
#' @param pct optional genes x cell types percent-expressing matrix to attach.
#' @param verbose print each pair as it is tested.
#' @param ... further arguments to [cid_pair_components()]
#'   (`nperm`, `seed`, `ns.min`, `size`, ...).
#' @return data.frame of [cid_pair_components()] rows for all gene pairs, with
#'   `genetype.1 = "ligand"` and `genetype.2 = "receptor"`; `NULL` if any gene
#'   is missing from the data.
#' @export
cid_lr_each <- function(ligand.gene, receptor.gene, bulk.lognorm, deconv.gene.expr,
                        method = c("lmdi2", "pearson"), pct = NULL,
                        W = NULL, lib.size = NULL, target = "expr",
                        verbose = FALSE, ...) {
  method <- .cid_method(method)
  if (is.null(W)) stop("method = '", method, "' needs W (samples x cell types proportions).")
  bg <- intersect(rownames(bulk.lognorm), dimnames(deconv.gene.expr)[[2]])
  if (!all(c(ligand.gene, receptor.gene) %in% bg)) return(NULL)
  res <- list()
  for (lg in ligand.gene) for (rc in receptor.gene) {
    if (verbose) message("Testing: ", lg, " - ", rc)
    out <- cid_pair_components(lg, rc,
                               g1.bulk = bulk.lognorm[lg, ], g2.bulk = bulk.lognorm[rc, ],
                               g1.deconv = deconv.gene.expr[, lg, ], g2.deconv = deconv.gene.expr[, rc, ],
                               W = W, method = method, lib.size = lib.size, target = target, ...)
    if (!is.null(out)) {
      out$genetype.1 <- "ligand"; out$genetype.2 <- "receptor"
      res[[length(res) + 1]] <- out
    }
  }
  if (!length(res)) return(data.frame())
  out <- do.call(rbind, res)
  if (!is.null(pct)) out <- add_pct_expressed(out, pct)
  out
}

#' CID across a ligand-receptor interaction table
#'
#' Runs [cid_lr_each()] for every interaction, attaches percent-expressing,
#' and calls a sender -> receiver cell-type pair significant for an interaction
#' when *every* subunit gene pair passes `pct.cutoff` (both genes) and
#' `adj.p.value < pval.cutoff`.
#'
#' @param int.table data.frame with `interaction_name`, `ligand.symbol`,
#'   `receptor.symbol` (comma-separated subunits), e.g. `CellChatDB.human$interaction`.
#' @param pct genes x cell types matrix from [pct_expressed()] /
#'   [pct_expressed_seurat()]; cell-type names must match the deconvolution.
#' @param pct.cutoff minimum percent expressing for both genes.
#' @param pval.cutoff adjusted p-value cutoff.
#' @param BPPARAM optional BiocParallel parameter to run interactions in parallel.
#' @param null for `method = "lmdi2"`: `"empirical"` (default) recalibrates the
#'   expression and mixed blocks (incl. its halves) against an empirical null
#'   estimated per sender -> receiver entry from all tested gene pairs that pass
#'   `pct.cutoff` ([cid_empirical_null()]), which corrects the anti-conservative
#'   p-values of deconvolved inputs. `p.*` / `adj.p.*` (and `p.value` /
#'   `adj.p.value`) then hold the recalibrated values, and the theoretical ones
#'   are kept as `p.nominal.*` / `adj.p.nominal.*`; BH adjustment stays within
#'   gene pair across cell-type entries. Falls back to the theoretical null, with
#'   a warning, when fewer than `null.min.total` expressed entries are tested.
#'   The abundance block always uses the theoretical null. `"theoretical"`: the
#'   normal approximation only (e.g. for a hand-picked list of known
#'   interactors, where most tested pairs are expected to interact).
#' @param null.min.total minimum number of expressed entries for the empirical null.
#' @inheritParams cid_lr_each
#' @return list with `cid.per.interaction` (per-interaction data.frames) and
#'   `interaction.summary` (one row per significant interaction x sender x receiver),
#'   and, with the empirical null, `null.fit` (fitted null mean and SD per block and entry).
#' @export
cid_lr_workflow <- function(int.table, bulk.lognorm, deconv.gene.expr,
                            pct, pct.cutoff = 5, pval.cutoff = 0.05,
                            method = c("lmdi2", "pearson"), BPPARAM = NULL,
                            null = c("empirical", "theoretical"), null.min.total = 200, ...) {
  null <- match.arg(null); method <- .cid_method(method)
  split_sym <- function(s) trimws(strsplit(s, ",")[[1]])
  run_one <- function(i) {
    out <- cid_lr_each(split_sym(int.table$ligand.symbol[i]), split_sym(int.table$receptor.symbol[i]),
                       bulk.lognorm, deconv.gene.expr,
                       method = method, pct = pct, ...)
    if (!is.null(out) && nrow(out)) out$interaction.name <- int.table$interaction_name[i]
    out
  }
  idx <- seq_len(nrow(int.table))
  res <- if (is.null(BPPARAM)) lapply(idx, run_one) else BiocParallel::bplapply(idx, run_one, BPPARAM = BPPARAM)
  names(res) <- int.table$interaction_name
  res <- res[!vapply(res, function(x) is.null(x) || !nrow(x), logical(1))]
  null.fit <- NULL
  if (method == "lmdi2" && null == "empirical" && length(res)) {
    rec <- .empirical_null_lr(res, pct.cutoff, null.min.total)
    res <- rec$res; null.fit <- rec$fit
  }

  summ <- lapply(names(res), function(nm) {
    out <- res[[nm]]
    ok <- out$pct.expressed.1 >= pct.cutoff & out$pct.expressed.2 >= pct.cutoff &
      out$adj.p.value < pval.cutoff
    ok[is.na(ok)] <- FALSE
    key <- paste(out$celltype.1, out$celltype.2, sep = "\r")
    all_ok <- tapply(ok, key, all)
    keep <- names(all_ok)[all_ok]
    if (!length(keep)) return(NULL)
    sub <- out[key %in% keep, ]
    k <- paste(sub$celltype.1, sub$celltype.2, sep = "\r")
    data.frame(from = tapply(sub$celltype.1, k, `[`, 1),
               to = tapply(sub$celltype.2, k, `[`, 1),
               interaction.name = nm,
               mean.pct.ligand = tapply(sub$pct.expressed.1, k, mean, na.rm = TRUE),
               mean.pct.receptor = tapply(sub$pct.expressed.2, k, mean, na.rm = TRUE),
               mean.ct.cor = tapply(sub$ct.cor, k, mean, na.rm = TRUE),
               ligand.gene = paste(unique(sub$gene.1), collapse = ";"),
               receptor.gene = paste(unique(sub$gene.2), collapse = ";"),
               stringsAsFactors = FALSE, row.names = NULL)
  })
  summ <- do.call(rbind, summ)
  out <- list(cid.per.interaction = res, interaction.summary = summ)
  if (!is.null(null.fit)) out$null.fit <- null.fit
  out
}

## Recalibrate the E and mixed blocks of a cid_lr_workflow run against empirical nulls (one per entry and block),
## estimated from the tested gene pairs that pass the expression filter.
.empirical_null_lr <- function(res, pct.cutoff, min.total, blocks = c("expr", "mixed", "mixed.send", "mixed.recv")) {
  nm <- rep(names(res), vapply(res, nrow, 1L))
  cols <- Reduce(intersect, lapply(res, names))
  tab <- do.call(rbind, lapply(res, function(d) d[, cols, drop = FALSE]))
  tab$.id <- nm; tab$.row <- unlist(lapply(res, function(d) seq_len(nrow(d))))
  use <- if (all(c("pct.expressed.1", "pct.expressed.2") %in% names(tab)))
    tab$pct.expressed.1 >= pct.cutoff & tab$pct.expressed.2 >= pct.cutoff else rep(TRUE, nrow(tab))
  use[is.na(use)] <- FALSE
  blocks <- blocks[paste0("z.", blocks) %in% names(tab)]
  if (sum(use) < min.total || !length(blocks)) {
    warning("Only ", sum(use), " expressed entries were tested; kept the theoretical null. ",
            "With deconvolved inputs its p-values can be anti-conservative.")
    return(list(res = res, fit = NULL))
  }
  tab$.pair <- paste(tab$.id, tab$gene.1, tab$gene.2, sep = "\r")
  e <- cid_empirical_null(tab, blocks = blocks, fdr.by = ".pair", fit.rows = use)
  fit <- attr(e, "null.fit")
  for (i in seq_along(res)) {
    j <- which(e$.id == names(res)[i]); j <- j[order(e$.row[j])]
    d <- res[[i]]
    for (b in blocks) {
      d[[paste0("p.nominal.", b)]] <- d[[paste0("p.", b)]]; d[[paste0("adj.p.nominal.", b)]] <- d[[paste0("adj.p.", b)]]
      d[[paste0("z.emp.", b)]] <- e[[paste0("z.emp.", b)]][j]
      d[[paste0("p.", b)]] <- e[[paste0("p.emp.", b)]][j]; d[[paste0("adj.p.", b)]] <- e[[paste0("adj.p.emp.", b)]][j]
    }
    tb <- if ("target" %in% names(d)) d$target[1] else NA_character_
    if (tb %in% blocks) { d$p.value <- d[[paste0("p.", tb)]]; d$adj.p.value <- d[[paste0("adj.p.", tb)]] }
    d$null <- "empirical"
    res[[i]] <- d
  }
  list(res = res, fit = fit)
}

## Exact match only, so that the single-factor methods removed in 0.2.0
## ("lmdi", "count.normalized", "exact.normalized") fail loudly instead of
## partially matching "lmdi2".
.cid_method <- function(method) {
  if (identical(method, c("lmdi2", "pearson"))) return("lmdi2")
  if (length(method) != 1 || !method %in% c("lmdi2", "pearson"))
    stop("'method' should be one of \"lmdi2\", \"pearson\". The single-factor methods ",
         "(\"lmdi\", \"count.normalized\", \"exact.normalized\") were removed in CID 0.2.0.")
  method
}
