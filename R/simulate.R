#' Simulate bulk + single-cell data with known covariance structure
#'
#' Module A genes are co-regulated by a factor acting in every cell type
#' (cross-cell-type covariance); module B genes by a factor acting only in the
#' first cell type (cell type-specific). Useful for checking a pipeline.
#'
#' @param n_samples,n_genes,n_cells_per_sample sizes.
#' @param celltypes cell-type names; the first carries module B.
#' @param seed random seed.
#' @return list with `Z_true` (list of samples x genes, CPM scale), `W`
#'   (proportions), `bulk_counts` (genes x samples), `sc_counts` (genes x cells,
#'   matched to the samples), `sc_meta` (`sample`, `cell_type`), `signature`,
#'   `modA`, `modB`.
#' @export
simulate_cid <- function(n_samples = 80, n_genes = 60, n_cells_per_sample = 400,
                         celltypes = c("Tumor", "Fibro", "Tcell", "Myeloid"), seed = 1) {
  set.seed(seed)
  K <- length(celltypes); G <- n_genes; n <- n_samples
  stopifnot(G >= 20 + 5 * K)
  genes <- sprintf("g%03d", seq_len(G))
  smp <- sprintf("S%03d", seq_len(n))
  S <- matrix(rlnorm(G * K, 3, 1), G, K, dimnames = list(genes, celltypes))
  for (k in seq_len(K)) {
    mk <- 20 + (k - 1) * 5 + 1:5
    S[mk, k] <- S[mk, k] * 30
  }
  S <- sweep(S, 2, colSums(S), "/") * 1e6
  modA <- genes[1:10]; modB <- genes[11:20]
  f <- rnorm(n); u <- rnorm(n)
  W <- t(replicate(n, { a <- rgamma(K, c(8, rep(3, K - 1))); a / sum(a) }))
  dimnames(W) <- list(smp, celltypes)
  X <- lapply(celltypes, function(k) {
    eff <- matrix(0.15 * rnorm(n * G), n, G, dimnames = list(smp, genes))
    eff[, modA] <- eff[, modA] + 0.4 * f
    if (k == celltypes[1]) eff[, modB] <- eff[, modB] + 0.6 * u
    x <- matrix(S[, k], n, G, byrow = TRUE, dimnames = list(smp, genes)) * exp(eff)
    sweep(x, 1, rowSums(x), "/") * 1e6
  })
  names(X) <- celltypes
  Z <- lapply(celltypes, function(k) W[, k] * X[[k]]); names(Z) <- celltypes
  Y <- Reduce(`+`, Z)
  bulk_counts <- t(matrix(rpois(length(Y), Y * 30), n, G, dimnames = dimnames(Y)))

  meta <- do.call(rbind, lapply(smp, function(i) {
    nc <- rbinom(K, n_cells_per_sample, W[i, ])
    data.frame(sample = rep(i, sum(nc)), cell_type = rep(celltypes, nc), stringsAsFactors = FALSE)
  }))
  lam <- vapply(seq_len(nrow(meta)), function(j) X[[meta$cell_type[j]]][meta$sample[j], ], numeric(G))
  sc_counts <- matrix(rpois(length(lam), lam * 3e-3 * rlnorm(length(lam), 0, 0.3)), G,
                      dimnames = list(genes, paste0("cell", seq_len(nrow(meta)))))
  sc_counts <- Matrix::Matrix(sc_counts, sparse = TRUE)

  list(Z_true = Z, W = W, bulk_counts = bulk_counts, sc_counts = sc_counts, sc_meta = meta,
       signature = S, modA = modA, modB = modB)
}

#' Simulate bulk data with abundance, co-regulation and recruitment signals
#'
#' Expression in each cell type is abundance x per-cell expression
#' (`Z_ik = w_ik * x_ik`, `x` normalised to CPM within each cell type). Three
#' kinds of gene-pair covariance are planted:
#' * **abundance** (`A1`, `A2`): both genes T-cell specific with constant
#'   per-cell expression; they co-vary only through T-cell abundance
#'   (expected block: abundance, Tcell x Tcell).
#' * **co-regulation** (`B1`, `B2`): co-regulated per cell in Myeloid cells by a
#'   shared factor, independent of abundance (expected: expression, Myeloid x Myeloid).
#' * **recruitment** (`L`, `R`): ligand `L` rises per cell in Tumor with a factor
#'   that also raises T-cell abundance; receptor `R` is constant per T cell
#'   (expected: mixed, Tumor (expression) x Tcell (abundance)).
#'
#' @param n_samples number of samples.
#' @param n_background number of background genes.
#' @param depth reads per CPM unit (library size / 1e6).
#' @param profile_sdlog log-SD of the background genes' base per-cell levels
#'   across genes and cell types (fixed per gene, not per sample). Larger values
#'   make cell-type profiles more distinct and more dominated by a few genes.
#' @param expr_noise SD of the per-sample, per-gene log-scale noise on per-cell
#'   expression, in every cell type (`x * exp(expr_noise * e)`). The planted
#'   co-regulation and recruitment effects are 0.5 and 0.6 on this scale.
#' @param seed random seed.
#' @return list with `Z` (list of samples x genes, CPM, sums to observed bulk
#'   CPM), `Z_true`, `W` (true mRNA fractions), `bulk_counts`, `lib.size`,
#'   `truth` (expected block per planted pair).
#' @export
simulate_cid_components <- function(n_samples = 120, n_background = 200, depth = 30,
                                    profile_sdlog = 1, expr_noise = 0.1, seed = 1) {
  set.seed(seed)
  n <- n_samples
  cts <- c("Tumor", "Tcell", "Myeloid", "Fibro")
  smp <- sprintf("S%03d", seq_len(n))
  planted <- c("A1", "A2", "B1", "B2", "L", "R")
  genes <- c(planted, sprintf("bg%03d", seq_len(n_background)))
  G <- length(genes)

  ## base per-cell profiles
  S <- matrix(rlnorm(G * 4, 3, profile_sdlog), G, 4, dimnames = list(genes, cts))
  S[c("A1", "A2", "R"), ] <- 2; S[c("A1", "A2", "R"), "Tcell"] <- c(3000, 2500, 2000)
  S[c("B1", "B2"), ] <- 20;     S[c("B1", "B2"), "Myeloid"] <- c(1500, 1200)
  S["L", ] <- 2;                S["L", "Tumor"] <- 800

  ## latent factors
  r <- rnorm(n)                     # recruitment: tumor ligand expression & T-cell influx
  f <- rnorm(n)                     # myeloid co-regulation, independent of abundance
  eta <- cbind(Tumor = 1.5 + 0.6 * rnorm(n),
               Tcell = -0.5 + 0.8 * r + 0.5 * rnorm(n),
               Myeloid = -0.5 + 0.6 * rnorm(n),
               Fibro = -0.8 + 0.6 * rnorm(n))
  W <- exp(eta) / rowSums(exp(eta)); rownames(W) <- smp

  X <- lapply(cts, function(k) {
    eff <- matrix(expr_noise * rnorm(n * G), n, G, dimnames = list(smp, genes))
    if (k == "Myeloid") eff[, c("B1", "B2")] <- eff[, c("B1", "B2")] + 0.5 * f
    if (k == "Tumor") eff[, "L"] <- eff[, "L"] + 0.6 * r
    x <- matrix(S[, k], n, G, byrow = TRUE, dimnames = list(smp, genes)) * exp(eff)
    sweep(x, 1, rowSums(x), "/") * 1e6
  })
  names(X) <- cts
  Z_true <- lapply(cts, function(k) W[, k] * X[[k]]); names(Z_true) <- cts

  Y <- Reduce(`+`, Z_true)
  lib <- round(depth * 1e6 * exp(0.2 * rnorm(n)))
  bulk_counts <- t(matrix(rpois(length(Y), Y * lib / 1e6), n, G, dimnames = dimnames(Y)))
  cpm_obs <- t(sweep(bulk_counts, 2, colSums(bulk_counts), "/") * 1e6)
  Z <- lapply(Z_true, function(z) z / Y * cpm_obs)      # deconvolution summing to observed bulk

  truth <- data.frame(gene.1 = c("A1", "B1", "L"), gene.2 = c("A2", "B2", "R"),
                      celltype.1 = c("Tcell", "Myeloid", "Tumor"),
                      celltype.2 = c("Tcell", "Myeloid", "Tcell"),
                      block = c("abundance", "expression", "mixed"), stringsAsFactors = FALSE)
  names(lib) <- smp
  list(Z = Z, Z_true = Z_true, W = W, bulk_counts = bulk_counts, lib.size = lib, truth = truth)
}
