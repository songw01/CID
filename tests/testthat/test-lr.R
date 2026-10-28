test_that("LR workflow runs and summarises valid sender/receiver pairs", {
  x <- sim_cid_inputs()
  s <- x$sim
  pct <- pct_expressed(s$sc_counts, s$sc_meta$cell_type)
  expect_true(all(pct >= 0 & pct <= 100))

  int <- data.frame(interaction_name = c("A1_A2", "CPLX", "MISSING"),
                    ligand.symbol = c("g001", "g001, g002", "nope"),
                    receptor.symbol = c("g003", "g004", "g003"),
                    stringsAsFactors = FALSE)
  res <- cid_lr_workflow(int, x$bulk.lognorm, x$Zarr, prior.count = x$prior, pct = pct,
                         pct.cutoff = 0, pval.cutoff = 1.01, nperm = 20)
  expect_named(res$cid.per.interaction, c("A1_A2", "CPLX"))
  expect_equal(nrow(res$cid.per.interaction$CPLX), 2 * 4^2)
  expect_true(all(c("pct.expressed.1", "pct.expressed.2") %in% names(res$cid.per.interaction$A1_A2)))
  ## with no filtering, every sender x receiver pair is reported
  expect_equal(sum(res$interaction.summary$interaction.name == "A1_A2"), 16)
})

test_that("legacy names are available", {
  expect_true(is.function(calculate_cid.per.pair_v3))
  expect_true(is.function(CID.LR_each))
  expect_true(is.function(lognormalize.cpm))
})
