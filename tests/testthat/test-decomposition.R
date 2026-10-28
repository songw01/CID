test_that("as_z_list / as_z_array round-trip", {
  s <- sim_small()
  a <- as_z_array(s$Z_true)
  expect_equal(dim(a), c(50, 40, 4))
  expect_equal(as_z_list(a)[["Tcell"]], s$Z_true[["Tcell"]])
})

test_that("linear decomposition: within + cross == total", {
  s <- sim_small()
  dec <- cov_decompose_exact(s$Z_true, scale = "linear")
  expect_equal(dec$within + dec$cross, cov(Reduce(`+`, s$Z_true)))
  tab <- cov_pairs_table(dec)
  expect_equal(nrow(tab), 40 * 39 / 2)
})

test_that("NNLS deconvolution sums to bulk", {
  skip_if_not_installed("nnls")
  s <- sim_small()
  cpm <- sweep(s$bulk_counts, 2, colSums(s$bulk_counts), "/") * 1e6
  sig <- build_signature(s$sc_counts, s$sc_meta$cell_type)
  dc <- deconvolve_nnls(cpm, sig)
  expect_lt(max(abs(Reduce(`+`, dc$Z) - t(cpm))), 1e-6)
  expect_gt(min(diag(cor(dc$W[, colnames(s$W)], s$W))), 0.9)
})

test_that("variancePartition decomposition recovers shared vs tumor-specific modules", {
  skip_if_not_installed("variancePartition")
  s <- sim_small()
  pz <- z_from_paired_sc(s$sc_counts, s$sc_meta$cell_type, s$sc_meta$sample)
  pairs <- rbind(t(utils::combn(s$modA[1:5], 2)), t(utils::combn(s$modB[1:5], 2)))
  pairs <- data.frame(gene1 = pairs[, 1], gene2 = pairs[, 2])
  vp <- vp_cov_decompose(pz$Z, pairs, W = pz$W, showWarnings = FALSE, quiet = TRUE)$pairs
  inA <- vp$gene1 %in% s$modA
  expect_lt(mean(vp$frac_celltype_spec_abs[inA]), 0.25)
  expect_gt(mean(vp$frac_celltype_spec_abs[!inA]), 0.75)
})

test_that("vp_cov_decompose refuses proportional-allocation Z on expression scale", {
  skip_if_not_installed("variancePartition")
  skip_if_not_installed("nnls")
  s <- sim_small()
  cpm <- sweep(s$bulk_counts, 2, colSums(s$bulk_counts), "/") * 1e6
  dc <- deconvolve_nnls(cpm, build_signature(s$sc_counts, s$sc_meta$cell_type))
  expect_error(vp_cov_decompose(dc$Z, data.frame(gene1 = "g001", gene2 = "g002"), W = dc$W),
               "proportional|reference profile")
})
