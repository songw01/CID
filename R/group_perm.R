#' Label permutation test of group differences in CID effect sizes
#'
#' Tests whether CID effect sizes (rho) of chosen entries differ between two
#' response groups, e.g. non-responders (NR) and responders (RE). Within each
#' cohort, whole samples are permuted between the two groups, the LMDI parts are
#' recomputed in each permuted group (the per-cell and abundance references are
#' group-specific), and the group difference of rho is recomputed. The test
#' therefore compares the two groups' joint distributions through rho; it does not
#' assume that the per-group studentized statistics are independent.
#'
#' Entries can be grouped into sets (e.g. a pathway x sender -> receiver triplet
#' with several gene pairs); the statistic of a set is the mean rho over its
#' entries. Across cohorts, the observed mean difference is compared with the
#' mean of the per-cohort permutation draws (`p`), and per-cohort permutation z
#' scores are combined by Stouffer's method (`z.stouffer`). `q` is the
#' Benjamini-Hochberg adjustment of `p` over all sets and blocks.
#'
#' @param inputs one cohort's CID inputs, or a named list of them (one per
#'   cohort). Each has `groups[[g]]` for both groups, each with `Zarr`
#'   (samples x genes x cell types), `W.cpm` (samples x cell types) and
#'   `bulk.lognorm` (genes x samples), as used by [cid_lr_workflow()].
#' @param entries data frame with `gene.1`, `gene.2`, `celltype.1`, `celltype.2`
#'   (sender and receiver), and optionally `set`. Without `set`, each entry is
#'   its own set.
#' @param groups the two group names, in the order of the difference
#'   (`groups[1] - groups[2]`).
#' @param blocks CID blocks to test: any of `"expr"` (co-regulation),
#'   `"abund"`, `"mixed"`, `"mixed.send"`, `"mixed.recv"`.
#' @param B number of permutations per cohort.
#' @param seed optional random seed.
#' @param verbose print progress per cohort.
#' @return a data frame (class `cid_group_perm`) with one row per set and block:
#'   `rho.<group>` (mean over cohorts), `diff`, `n.same.sign` (cohorts with the
#'   sign of `diff`), `z.stouffer`, `p`, `q`, and per-cohort values as
#'   `/`-separated strings. `attr(, "by_cohort")` holds the per-cohort table.
#' @examples
#' \dontrun{
#' liu <- readRDS(system.file("extdata", "liu2019_lr.rds", package = "CID"))
#' ent <- data.frame(set = "XCR: Cycling T > cDC1", gene.1 = c("XCL1", "XCL2"),
#'                   gene.2 = "XCR1", celltype.1 = "Cycling T-cells", celltype.2 = "cDC1")
#' cid_group_perm(liu, ent, B = 1000, seed = 1)
#' }
#' @export
cid_group_perm <- function(inputs, entries, groups = c("NR", "RE"),
                           blocks = c("expr", "abund"), B = 2000, seed = NULL, verbose = TRUE) {
  blocks <- match.arg(blocks, c("expr", "abund", "mixed", "mixed.send", "mixed.recv"), several.ok = TRUE)
  if (!is.null(inputs$groups)) inputs <- list(cohort = inputs)
  if (is.null(names(inputs))) names(inputs) <- paste0("cohort", seq_along(inputs))
  ent <- as.data.frame(entries, stringsAsFactors = FALSE)
  need <- c("gene.1", "gene.2", "celltype.1", "celltype.2")
  if (!all(need %in% names(ent))) stop("entries needs columns ", paste(need, collapse = ", "), ".")
  if (is.null(ent$set)) ent$set <- paste0(ent$gene.1, "_", ent$gene.2, ": ", ent$celltype.1, " > ", ent$celltype.2)
  if (length(groups) != 2) stop("groups must name two groups.")
  if (!is.null(seed)) set.seed(seed)
  sets <- unique(ent$set); genes <- unique(c(ent$gene.1, ent$gene.2))

  ## pool the two groups of one cohort over the genes of `entries`
  pool <- function(x) {
    a <- x$groups[[groups[1]]]; b <- x$groups[[groups[2]]]
    if (is.null(a) || is.null(b)) stop("each cohort needs groups '", groups[1], "' and '", groups[2], "'.")
    ks <- intersect(dimnames(a$Zarr)[[3]], dimnames(b$Zarr)[[3]])
    g <- intersect(intersect(dimnames(a$Zarr)[[2]], dimnames(b$Zarr)[[2]]), intersect(rownames(a$bulk.lognorm), rownames(b$bulk.lognorm)))
    g <- intersect(genes, g)
    sa <- rownames(a$W.cpm); sb <- rownames(b$W.cpm); s <- c(sa, sb)
    Z <- array(0, c(length(s), length(g), length(ks)), list(s, g, ks))
    Z[sa, , ] <- a$Zarr[sa, g, ks, drop = FALSE]; Z[sb, , ] <- b$Zarr[sb, g, ks, drop = FALSE]
    list(Z = Z, W = rbind(a$W.cpm[sa, ks, drop = FALSE], b$W.cpm[sb, ks, drop = FALSE]),
         bulk = cbind(a$bulk.lognorm[g, sa, drop = FALSE], b$bulk.lognorm[g, sb, drop = FALSE]),
         lab = rep(groups, c(length(sa), length(sb))))
  }
  cen <- function(v) v - mean(v)
  ## rho per set and block in one group (samples s)
  group_stat <- function(P, e, s) {
    W <- P$W[s, , drop = FALSE]; sz <- rowSums(W); ug <- unique(c(e$gene.1, e$gene.2))
    parts <- lapply(stats::setNames(ug, ug), function(g) {
      b <- P$bulk[g, s]; c2 <- lmdi2_contrib(b, P$Z[s, g, ], W, size = sz)
      list(A = c2$abund, E = c2$expr, sd = stats::sd(b)) })
    r <- vapply(seq_len(nrow(e)), function(j) {
      p1 <- parts[[e$gene.1[j]]]; p2 <- parts[[e$gene.2[j]]]; k1 <- e$celltype.1[j]; k2 <- e$celltype.2[j]
      A1 <- cen(p1$A[, k1]); E1 <- cen(p1$E[, k1]); A2 <- cen(p2$A[, k2]); E2 <- cen(p2$E[, k2])
      cv <- function(x, y) sum(x * y) / (length(x) - 1)
      v <- c(expr = cv(E1, E2), abund = cv(A1, A2), mixed.send = cv(A1, E2), mixed.recv = cv(E1, A2))
      v <- c(v, mixed = v[["mixed.send"]] + v[["mixed.recv"]])
      v[blocks] / (p1$sd * p2$sd) }, numeric(length(blocks)))
    r <- matrix(r, nrow = length(blocks), dimnames = list(blocks, NULL))
    vapply(sets, function(st) { i <- which(e$set == st); if (!length(i)) return(rep(NA_real_, length(blocks)))
      rowMeans(r[, i, drop = FALSE]) }, numeric(length(blocks)))          # blocks x sets
  }
  diff_stat <- function(P, e, lab) {
    s1 <- rownames(P$W)[lab == groups[1]]; s2 <- rownames(P$W)[lab == groups[2]]
    o1 <- group_stat(P, e, s1); o2 <- group_stat(P, e, s2)
    list(g1 = o1, g2 = o2, d = o1 - o2)
  }

  res <- lapply(names(inputs), function(nm) {
    P <- pool(inputs[[nm]])
    e <- ent[ent$gene.1 %in% dimnames(P$Z)[[2]] & ent$gene.2 %in% dimnames(P$Z)[[2]] &
             ent$celltype.1 %in% colnames(P$W) & ent$celltype.2 %in% colnames(P$W), , drop = FALSE]
    if (nrow(e) < nrow(ent)) warning(nm, ": ", nrow(ent) - nrow(e), " entries missing and skipped.")
    if (!nrow(e)) stop(nm, ": no entries available.")
    if (verbose) message(sprintf("%s: %d %s, %d %s, %d entries, B = %d", nm, sum(P$lab == groups[1]), groups[1],
                                 sum(P$lab == groups[2]), groups[2], nrow(e), B))
    obs <- diff_stat(P, e, P$lab)
    perm <- vapply(seq_len(B), function(b) diff_stat(P, e, sample(P$lab))$d,
                   matrix(0, length(blocks), length(sets)))                # blocks x sets x B
    list(obs = obs, perm = perm)
  })
  names(res) <- names(inputs)

  ## per-cohort table
  K <- length(res); grid <- expand.grid(block = blocks, set = sets, stringsAsFactors = FALSE)
  pv <- function(x, d) { m <- mean(x); (1 + sum(abs(x - m) >= abs(d - m) - 1e-12)) / (length(x) + 1) }
  bc <- do.call(rbind, lapply(names(res), function(nm) { R <- res[[nm]]
    do.call(rbind, lapply(seq_len(nrow(grid)), function(i) { b <- grid$block[i]; st <- grid$set[i]
      x <- R$perm[b, st, ]; d <- R$obs$d[b, st]
      data.frame(cohort = nm, set = st, block = b, g1 = R$obs$g1[b, st], g2 = R$obs$g2[b, st], diff = d,
                 z = (d - mean(x)) / stats::sd(x), p = pv(x, d), stringsAsFactors = FALSE) })) }))
  names(bc)[4:5] <- paste0("rho.", groups)

  ## combined over cohorts
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) { b <- grid$block[i]; st <- grid$set[i]
    x <- bc[bc$block == b & bc$set == st, ]
    ok <- is.finite(x$diff)
    mp <- Reduce(`+`, lapply(names(res)[ok], function(nm) res[[nm]]$perm[b, st, ])) / sum(ok)
    d <- mean(x$diff[ok])
    f <- function(v, dg = 3) paste(formatC(v, digits = dg, format = "f"), collapse = "/")
    data.frame(set = st, block = b, n.cohorts = sum(ok),
               g1 = mean(x[[paste0("rho.", groups[1])]][ok]), g2 = mean(x[[paste0("rho.", groups[2])]][ok]),
               diff = d, n.same.sign = sum(sign(x$diff[ok]) == sign(d)),
               z.stouffer = sum(x$z[ok]) / sqrt(sum(ok)), p = pv(mp, d),
               diff.by.cohort = f(x$diff), p.by.cohort = paste(signif(x$p, 2), collapse = "/"),
               stringsAsFactors = FALSE) }))
  names(out)[4:5] <- paste0("rho.", groups)
  out$q <- stats::p.adjust(out$p, "BH")
  out <- out[, c("set", "block", "n.cohorts", paste0("rho.", groups), "diff", "n.same.sign", "z.stouffer", "p", "q",
                 "diff.by.cohort", "p.by.cohort")]
  rownames(out) <- NULL
  attr(out, "by_cohort") <- bc; attr(out, "groups") <- groups; attr(out, "B") <- B
  attr(out, "cohorts") <- names(res)
  class(out) <- c("cid_group_perm", "data.frame")
  out
}

#' @export
print.cid_group_perm <- function(x, digits = 3, ...) {
  g <- attr(x, "groups")
  cat(sprintf("CID label permutation test: %s - %s, %d cohort(s), B = %d per cohort\n",
              g[1], g[2], length(attr(x, "cohorts")), attr(x, "B")))
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  attr(y, "by_cohort") <- NULL
  num <- vapply(y, is.numeric, TRUE); y[num] <- lapply(y[num], signif, digits)
  print(y, row.names = FALSE, ...)
  invisible(x)
}
