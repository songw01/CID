## Abundance-aware ("marginalized") CID.
##
## Each cell type's contribution is abundance x per-cell expression,
## Z_ik = w_ik * x_ik. Two estimators:
##
## * "lmdi2": two-factor LMDI on the log2 scale. Each LMDI contribution splits
##   exactly into an abundance part and a per-cell expression part,
##     Z_ik - Z*_k = L(Z_ik, Z*_k) [ ln(w_ik / w*_k) + ln(x_ik / x*_k) ],
##   so covariance splits into abundance x abundance, expression x expression
##   and mixed (expression x abundance) blocks, which add up to the LMDI total.
## * "pearson": Pearson residuals from a composition-mean model
##   mu_i = sum_k w_ik beta_k, Var = mu/s + phi mu^2. The residual splits
##   exactly into sum_k w_ik (x_ik - beta_k) / sd_i, so abundance variation alone
##   creates no covariance (fully marginalized).

#' Proportions consistent with a Z array: mRNA fractions
#'
#' Each cell type's share of total expression per sample, computed over **all**
#' genes. With CPM-scale Z this makes `x = Z / w` a CPM profile per cell type,
#' the scale the abundance x expression split assumes. Compute it from the
#' full deconvolution output, before subsetting genes.
#'
#' With `scale = "share"` (default) rows sum to 1, so `x = Z / w` sums to the
#' bulk total `sum_g y_ig`. After TMM normalization that total is `1e6 / f_i`,
#' not `1e6`, and `log x` then carries a sample factor `-log f_i` shared by every
#' gene and cell type. When TMM factors vary with composition this factor inflates
#' the expression and mixed blocks. `scale = "cpm"` closes each cell type's
#' profile instead (`w_ik = sum_g Z_ikg / 1e6`, so `sum_g x_ikg = 1e6` exactly) and
#' moves the normalization factor into the abundance part.
#'
#' @param Z array or list (see [as_z_list()]) covering all genes.
#' @param scale `"share"` (rows sum to 1) or `"cpm"` (per-cell-type CPM closure).
#' @return samples x cell types matrix.
#' @export
mrna_fractions <- function(Z, scale = c("share", "cpm")) {
  scale <- match.arg(scale)
  if (scale == "share") return(proportions_from_z(Z))
  Z <- as_z_list(Z)
  vapply(Z, rowSums, numeric(nrow(Z[[1]])), na.rm = TRUE) / 1e6
}

#' Two-factor LMDI contributions: abundance and per-cell expression parts
#'
#' @inheritParams lmdi_contrib
#' @param w samples x cell types proportions (mRNA fractions, see [mrna_fractions()]).
#' @param floor lower bound applied to `w` and `deconv` inside logarithms.
#' @param size optional per-sample size factor `s_i` (e.g. `rowSums(W)`, which
#'   equals `1 / f_i` for CPM-closed fractions of TMM-normalized data). When
#'   given, the abundance part is split further (three-factor LMDI,
#'   `Z_ik = s_i * (w_ik / s_i) * x_ik`) into a size part shared by all cell
#'   types, `L_k ln(s_i / s*)`, and a closed-composition part
#'   `L_k ln((w_ik / s_i) / (w*_k / s*))`; the expression part is unchanged.
#' @return list with `total` (as [lmdi_contrib()], incl. `eta`), and
#'   `abund`, `expr` (samples x cell types); `abund + expr == total[, cell types]`.
#'   With `size`, also `size`, and then `abund + expr + size == total[, cell types]`.
#' @export
lmdi2_contrib <- function(bulk_log, deconv, w, floor = 1e-8, size = NULL) {
  deconv <- as.matrix(deconv); w <- as.matrix(w)[rownames(deconv), colnames(deconv), drop = FALSE]
  C <- lmdi_contrib(bulk_log, deconv)
  tot <- 2^bulk_log
  G <- 2^mean(bulk_log)
  LT <- log_mean(tot, G) * log(2)
  comp <- cbind(deconv, eta = tot - rowSums(deconv))
  pi_k <- colMeans(comp / tot)[colnames(deconv)]
  Zs <- G * pi_k
  wf <- pmax(w, floor)
  zero <- getOption("CID.zero", "floor")
  ## References: x*_k = geometric mean of per-cell expression, so the expression
  ## part ln(x / x*) is centred for every gene; w*_k = Z*_k / x*_k then carries
  ## any offset into the abundance part (where composition effects belong).
  Zf <- pmax(deconv, floor * pmax(matrix(Zs, nrow(deconv), length(Zs), byrow = TRUE), 1))
  if (zero == "pseudo") Zf <- deconv + getOption("CID.pseudo", 1) * wf          # per-cell pseudo-count (CPM within cell type)
  lx <- log(Zf / wf)
  if (zero == "nonzero") {                                                   # reference from expressing samples only
    nz <- deconv > 0
    xstar <- vapply(seq_len(ncol(lx)), function(k) if (any(nz[, k])) exp(mean(lx[nz[, k], k])) else exp(mean(lx[, k])), 0)
    names(xstar) <- colnames(deconv)
  } else xstar <- exp(colMeans(lx))
  wstar <- Zs / xstar
  abund <- vapply(colnames(deconv), function(k) {
    Lk <- log_mean(Zf[, k], rep(Zs[k], nrow(deconv)))
    Lk * log(wf[, k] / wstar[k]) / LT
  }, numeric(nrow(deconv)))
  abund <- matrix(abund, nrow(deconv), dimnames = dimnames(deconv))
  expr <- C[, colnames(deconv), drop = FALSE] - abund
  if (is.null(size)) return(list(total = C, abund = abund, expr = expr))
  size <- as.numeric(size); if (length(size) != nrow(deconv)) stop("size must have one value per sample.")
  ls <- log(pmax(size, floor)); ls <- ls - mean(ls)                    # ln(s_i / s*), s* = geometric mean
  sz <- vapply(colnames(deconv), function(k) log_mean(Zf[, k], rep(Zs[k], nrow(deconv))) * ls / LT, numeric(nrow(deconv)))
  sz <- matrix(sz, nrow(deconv), dimnames = dimnames(deconv))
  list(total = C, abund = abund - sz, expr = expr, size = sz)
}

#' Pearson-residual contributions (composition-marginalized)
#'
#' Fits the composition-expected mean `mu_i = sum_k w_ik beta_k` with
#' `beta_k = sum_i Z_ik / sum_i w_ik` (abundance-weighted mean per-cell expression,
#' unless `beta` is given), NB variance `mu/s + phi mu^2` (CPM scale,
#' `s` = library size / 1e6, `phi` by method of moments), and splits the Pearson
#' residual exactly across cell types.
#'
#' @param deconv samples x cell types deconvolved expression (CPM) of one gene;
#'   bulk CPM is taken as its row sums.
#' @param w samples x cell types proportions.
#' @param lib.size effective library sizes (counts); `NULL` drops the Poisson term.
#' @param beta optional per-cell-type mean expression for this gene.
#' @param clip clip residuals to +/- `clip` (default `sqrt(n)`), scaling all
#'   contributions of a sample together so additivity is kept.
#' @return list with `contrib` (samples x cell types), `resid` (Pearson residual,
#'   row sums of `contrib`), `mu`, `phi`, `beta`.
#' @export
pearson_contrib <- function(deconv, w, lib.size = NULL, beta = NULL, clip = NULL) {
  deconv <- as.matrix(deconv); w <- as.matrix(w)[rownames(deconv), colnames(deconv), drop = FALSE]
  y <- rowSums(deconv)
  if (is.null(beta)) beta <- colSums(deconv) / pmax(colSums(w), 1e-12)
  mu <- pmax(as.vector(w %*% beta), 1e-12)
  pois <- if (is.null(lib.size)) 0 else mu / (lib.size[rownames(deconv)] / 1e6)
  phi <- max(0, sum((y - mu)^2 - pois) / sum(mu^2))
  sdv <- sqrt(pmax(pois + phi * mu^2, 1e-12))
  contrib <- (deconv - sweep(w, 2, beta, "*")) / sdv
  resid <- rowSums(contrib)
  if (is.null(clip)) clip <- sqrt(nrow(deconv))
  big <- abs(resid) > clip
  if (any(big)) {
    contrib[big, ] <- contrib[big, ] * (clip / abs(resid[big]))
    resid <- rowSums(contrib)
  }
  list(contrib = contrib, resid = resid, mu = mu, phi = phi, beta = beta)
}

#' Pearson residuals for many genes (composition-marginalized bulk)
#'
#' @param Z array or list (see [as_z_list()]), CPM scale.
#' @param W samples x cell types proportions.
#' @param lib.size effective library sizes; `NULL` drops the Poisson term.
#' @return samples x genes matrix of Pearson residuals; `cov()` of it is the
#'   composition-marginalized gene-gene covariance.
#' @export
pearson_residuals <- function(Z, W, lib.size = NULL) {
  Z <- as_z_list(Z)
  genes <- colnames(Z[[1]])
  out <- vapply(genes, function(g) {
    pearson_contrib(vapply(Z, function(z) z[, g], numeric(nrow(Z[[1]]))), W, lib.size)$resid
  }, numeric(nrow(Z[[1]])))
  dimnames(out) <- list(rownames(Z[[1]]), genes)
  out
}

#' Abundance-driven part of bulk covariance (moment formula)
#'
#' Under independence of abundance and per-cell expression,
#' `Cov(y_g, y_h) = sum_kl E[w_k w_l] Cov(x_kg, x_lh) + sum_kl Cov(w_k, w_l) mu_kg mu_lh`.
#' This returns the second term, `M Cov(W) M'`, on the linear (CPM) scale.
#'
#' @param W samples x cell types proportions.
#' @param M genes x cell types mean per-cell expression (e.g. `beta` from
#'   [pearson_contrib()]).
#' @return genes x genes matrix.
#' @export
abundance_cov <- function(W, M) {
  M <- as.matrix(M)[, colnames(W), drop = FALSE]
  M %*% cov(W) %*% t(M)
}

#' CID for one gene pair, split by abundance and per-cell expression
#'
#' @param g1.id,g2.id gene identifiers (used for labelling).
#' @param g1.bulk,g2.bulk bulk log2 expression, named by sample.
#' @param g1.deconv,g2.deconv samples x cell types deconvolved expression on
#'   the linear scale matching `2^bulk` (e.g. InstaPrism Z from `cpm.norm`).
#' @param ns.min minimum number of usable samples.
#' @param seed random seed for permutations.
#' @param W samples x cell types proportions (mRNA fractions, [mrna_fractions()]).
#' @param method `"lmdi2"` (log2 scale; abundance, expression and mixed blocks)
#'   or `"pearson"` (composition-marginalized Pearson residuals; one block).
#' @param lib.size effective library sizes, for `"pearson"`.
#' @param size `"separate"` (default): the per-sample size factor
#'   `s_i = sum_k W_ik` (`1 / f_i` for CPM-closed fractions of TMM-normalized
#'   data) gets its own LMDI part, so the abundance block reflects closed
#'   composition only; every covariance term involving it is reported as
#'   `cov.size` / `cor.size` (no test), and
#'   `cov.abund + cov.expr + cov.mixed + cov.size == ct.cov`. A no-op when `W`
#'   rows sum to 1. `"abundance"`: the previous two-factor split, in which the
#'   size factor is part of every cell type's abundance part.
#' @param target block whose p-values fill `p.value` / `adj.p.value` (for
#'   compatibility with [cid_lr_workflow()]): `"expr"` (default), `"mixed"`,
#'   `"abund"`, `"mixed.recv"`, `"mixed.send"` or `"total"`. `"total"` tests the
#'   whole CID entry, `A + E + M` (the size part, if separate, is excluded), by
#'   the studentized covariance of the summed abundance and per-cell parts; its
#'   effect size is `cor.total = cor.abund + cor.expr + cor.mixed`. Like the
#'   abundance block, the total is not calibrated against background gene
#'   pairs, which co-vary through shared composition.
#' @param nperm `NULL` (default): p-values from the normal approximation of the
#'   studentized statistic, calibrated in simulation at n = 47-120 (4.4-5.8% at
#'   alpha = 0.05). An integer: studentized permutation p-values instead; the
#'   smallest attainable p is `1 / (nperm + 1)`, so with BH across e.g.
#'   24 x 24 = 576 cell-type pairs it needs tens of thousands of permutations.
#' @return data.frame with one row per (celltype.1, celltype.2). For `"lmdi2"`:
#'   `ct.cov` (LMDI total) and its parts `cov.abund`, `cov.expr`, `cov.mixed`
#'   (`cov.abund + cov.expr + cov.mixed == ct.cov`), each also scaled by the
#'   bulk SDs (`cor.*`), with p-values `p.*` and BH `adj.p.*` (within the pair).
#'   The mixed block is also reported as its two halves, `*.mixed.send`
#'   (abundance of gene 1 in `celltype.1` x per-cell gene 2 in `celltype.2`)
#'   and `*.mixed.recv` (per-cell gene 1 in `celltype.1` x abundance of gene 2
#'   in `celltype.2`; recruitment in the strict sense), each with its own
#'   studentized test; `cov.mixed == cov.mixed.send + cov.mixed.recv`.
#'   For `"pearson"`: `cov.expr` (= Pearson-residual covariance part),
#'   `tot.cov.marginal`, `tot.cor.marginal`. Both include `ct.cor` and
#'   `p.value` / `adj.p.value` for the `target` block. Tests use the
#'   studentized covariance (DiCiccio & Romano 2017), by normal approximation or
#'   by a two-sided studentized permutation test, in which gene 2's
#'   components are shuffled across samples and each covariance is divided by
#'   its heteroscedasticity-robust standard error. The plain permutation test is
#'   miscalibrated here, because both genes' parts share composition-dependent
#'   scaling (uncorrelated but dependent); permuting abundance-removed parts is
#'   a residual permutation in the Freedman-Lane sense. Columns `z.*` and
#'   `p.asym.*` give the studentized statistics and their normal-approximation
#'   p-values.
#' @export
cid_pair_components <- function(g1.id, g2.id, g1.bulk, g2.bulk, g1.deconv, g2.deconv, W,
                                method = c("lmdi2", "pearson"), lib.size = NULL,
                                target = c("expr", "mixed", "abund", "mixed.recv", "mixed.send", "total"),
                                ns.min = 5, nperm = NULL, seed = 1234, size = c("separate", "abundance")) {
  method <- match.arg(method); target <- match.arg(target); size <- match.arg(size)
  if (method == "pearson" && target != "expr")
    stop("method = 'pearson' only has the marginalized (expr) block.")
  smp <- rownames(g1.deconv)
  if (any(rownames(g2.deconv) != smp)) stop("Deconvolved gene expressions don't match in sample names")
  if (any(colnames(g1.deconv) != colnames(g2.deconv))) stop("Deconvolved gene expressions don't match in celltype names")
  if (!all(smp %in% rownames(W)) || !all(colnames(g1.deconv) %in% colnames(W)))
    stop("W must contain all samples (rows) and cell types (columns) of the deconvolution.")
  drop <- rowSums(is.na(g1.deconv)) > 0 | rowSums(is.na(g2.deconv)) > 0 | rowSums(is.na(W[smp, , drop = FALSE])) > 0
  if (method == "lmdi2") drop <- drop | is.na(g1.bulk) | is.na(g2.bulk)
  if (sum(!drop) < ns.min) return(NULL)
  keep <- !drop
  g1.deconv <- g1.deconv[keep, , drop = FALSE]; g2.deconv <- g2.deconv[keep, , drop = FALSE]
  Wk <- W[rownames(g1.deconv), colnames(g1.deconv), drop = FALSE]
  ns <- nrow(g1.deconv); cts <- colnames(g1.deconv)
  cen <- function(m) sweep(m, 2, colMeans(m))
  blk <- function(a, b) crossprod(a, b) / (ns - 1)
  ## studentized covariance (DiCiccio & Romano 2017): sum_i u_i / sqrt(sum_i u_i^2)
  ## with u_i = a_in * b_im; valid when the components are uncorrelated but
  ## dependent through composition.
  stud <- function(a, b) {
    num <- crossprod(a, b)
    den <- sqrt(crossprod(a^2, b^2) - num^2 / ns)
    num / pmax(den, 1e-300)
  }
  stud2 <- function(a1, b2, b1, a2) {   # for cov(a1, b2) + cov(b1, a2)
    num <- crossprod(a1, b2) + crossprod(b1, a2)
    sq <- crossprod(a1^2, b2^2) + crossprod(b1^2, a2^2) + 2 * crossprod(a1 * b1, b2 * a2)
    den <- sqrt(pmax(sq - num^2 / ns, 0))
    num / pmax(den, 1e-300)
  }

  if (method == "lmdi2") {
    b1 <- g1.bulk[keep]; b2 <- g2.bulk[keep]
    sf <- if (size == "separate") rowSums(W[rownames(g1.deconv), , drop = FALSE]) else NULL
    s1 <- lmdi2_contrib(b1, g1.deconv, Wk, size = sf); s2 <- lmdi2_contrib(b2, g2.deconv, Wk, size = sf)
    A1 <- cen(s1$abund); E1 <- cen(s1$expr); A2 <- cen(s2$abund); E2 <- cen(s2$expr)
    if (!is.null(sf)) { S1 <- cen(s1$size); S2 <- cen(s2$size)
      size.blk <- blk(S1, S2) + blk(S1, A2 + E2) + blk(A1 + E1, S2) }
    ## mixed = mixed.send + mixed.recv:
    ##   mixed.send = Cov(abundance part of gene 1 in celltype.1, per-cell part of gene 2 in celltype.2)
    ##   mixed.recv = Cov(per-cell part of gene 1 in celltype.1, abundance part of gene 2 in celltype.2)
    stat <- function(A2, E2) list(abund = blk(A1, A2), expr = blk(E1, E2), mixed = blk(A1, E2) + blk(E1, A2),
                                  mixed.send = blk(A1, E2), mixed.recv = blk(E1, A2))
    tstat <- function(A2, E2) list(abund = stud(A1, A2), expr = stud(E1, E2), mixed = stud2(A1, E2, E1, A2),
                                   mixed.send = stud(A1, E2), mixed.recv = stud(E1, A2),
                                   total = stud(A1 + E1, A2 + E2))
    tot.cov <- cov(b1, b2); norm.c <- sqrt(var(b1) * var(b2)); tot.cor <- cor(b1, b2)
    eta.cov <- tot.cov - sum(blk(cen(s1$total[, cts, drop = FALSE]), cen(s2$total[, cts, drop = FALSE])))
  } else {
    lib <- if (is.null(lib.size)) NULL else lib.size[rownames(g1.deconv)]
    p1 <- pearson_contrib(g1.deconv, Wk, lib); p2 <- pearson_contrib(g2.deconv, Wk, lib)
    E1 <- cen(p1$contrib); E2 <- cen(p2$contrib); A2 <- E2 * 0
    stat <- function(A2, E2) list(expr = blk(E1, E2))
    tstat <- function(A2, E2) list(expr = stud(E1, E2))
    tot.cov <- cov(p1$resid, p2$resid); norm.c <- sqrt(var(p1$resid) * var(p2$resid))
    tot.cor <- tot.cov / norm.c; eta.cov <- NULL
  }
  obs <- stat(A2, E2)
  if (method == "lmdi2" && size == "separate") obs$size <- size.blk
  obs$total <- Reduce(`+`, obs[intersect(c("abund", "expr", "mixed", "size"), names(obs))])

  df <- as.data.frame(as.table(obs$total), stringsAsFactors = FALSE)
  colnames(df) <- c("celltype.1", "celltype.2", "ct.cov")
  df <- data.frame(gene.1 = g1.id, gene.2 = g2.id, df, stringsAsFactors = FALSE)
  for (b in setdiff(names(obs), "total")) {
    df[[paste0("cov.", b)]] <- as.vector(obs[[b]])
    df[[paste0("cor.", b)]] <- as.vector(obs[[b]]) / norm.c
  }
  if (method == "lmdi2") {
    df$tot.cov <- tot.cov; df$tot.cor <- tot.cor; df$eta.cov <- eta.cov
  } else {
    df$tot.cov.marginal <- tot.cov; df$tot.cor.marginal <- tot.cor
  }

  if (!is.null(nperm)) {
    set.seed(seed)
    tobs <- tstat(A2, E2)
    hits <- lapply(tobs, function(m) m * 0)
    for (it in seq_len(nperm)) {
      ii <- sample.int(ns)
      pm <- tstat(A2[ii, , drop = FALSE], E2[ii, , drop = FALSE])
      for (b in names(tobs)) hits[[b]] <- hits[[b]] + (abs(pm[[b]]) >= abs(tobs[[b]]))
    }
    for (b in names(tobs)) {
      p <- (as.vector(hits[[b]]) + 1) / (nperm + 1)
      df[[paste0("p.", b)]] <- p
      df[[paste0("adj.p.", b)]] <- p.adjust(p, "BH")
    }
  } else {
    tobs <- tstat(A2, E2)
    for (b in names(tobs)) {
      p <- 2 * stats::pnorm(-abs(as.vector(tobs[[b]])))
      df[[paste0("p.", b)]] <- p
      df[[paste0("adj.p.", b)]] <- p.adjust(p, "BH")
    }
  }
  ## asymptotic two-sided p-values of the studentized statistics (no permutation floor)
  for (b in names(tobs)) {
    df[[paste0("z.", b)]] <- as.vector(tobs[[b]])
    df[[paste0("p.asym.", b)]] <- 2 * stats::pnorm(-abs(as.vector(tobs[[b]])))
  }
  tb <- target
  if (tb == "total") df$cor.total <- df$cor.abund + df$cor.expr + df$cor.mixed
  df$ct.cor <- df[[paste0("cor.", tb)]]
  df$p.value <- df[[paste0("p.", tb)]]; df$adj.p.value <- df[[paste0("adj.p.", tb)]]
  df$method <- method; df$target <- tb
  df[order(-abs(df$ct.cor)), ]
}

#' Per-cell-type normalization of abundance estimates
#'
#' Errors in estimated proportions, and CPM closure within a cell type, add a
#' factor shared by every gene to the per-cell expression `x = Z / w`. That
#' factor induces spurious expression-block covariance between all gene pairs.
#' Assuming most genes do not change per cell (as TMM does for libraries), this
#' moves the median per-cell log shift across genes into the abundance term:
#' `w'_ik = w_ik * exp(median_g [ln x_ikg - mean_i ln x_ikg])`.
#'
#' Use the full deconvolution (all genes), before subsetting.
#'
#' @param Z array or list (see [as_z_list()]), CPM scale, many genes.
#' @param W samples x cell types proportions (e.g. [mrna_fractions()]).
#' @param min_cpm genes used for cell type k must have per-cell expression
#'   (`Z / w`) of at least this in every sample.
#' @param min_genes minimum genes per cell type; otherwise `W` is left unchanged for it.
#' @return samples x cell types "effective abundance" matrix (rows need not sum to 1).
#' @export
refine_fractions <- function(Z, W, min_cpm = 10, min_genes = 200) {
  Z <- as_z_list(Z)
  W <- as.matrix(W)[rownames(Z[[1]]), names(Z), drop = FALSE]
  out <- W
  for (k in names(Z)) {
    wk <- pmax(W[, k], 1e-12)
    x <- Z[[k]] / wk
    ok <- colSums(!(x >= min_cpm), na.rm = TRUE) == 0 & colSums(is.na(x)) == 0
    if (sum(ok) < min_genes) next
    lx <- log(x[, ok, drop = FALSE])
    dev <- sweep(lx, 2, colMeans(lx))
    out[, k] <- wk * exp(apply(dev, 1, stats::median))
  }
  out
}
