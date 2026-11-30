test_that("cid_lr_each defaults to the two-factor decomposition and rejects removed methods", {
  x <- sim_cid_inputs()
  d <- cid_lr_each("L", "R", x$bulk.lognorm, x$Zarr, W = x$W)
  expect_true(all(d$method == "lmdi2"))
  expect_error(cid_lr_each("L", "R", x$bulk.lognorm, x$Zarr, W = x$W, method = "lmdi"), "should be one of")
})

test_that("LR workflow runs and summarises valid sender/receiver pairs", {
  x <- sim_cid_inputs()
  cts <- dimnames(x$Zarr)[[3]]
  set.seed(1)
  cnt <- matrix(rpois(200 * 4, 1), 200, 40, dimnames = list(c("L", "R", "A1", sprintf("bg%03d", 1:197)), NULL))
  cnt <- cnt[, rep(1:40, length.out = 40)]
  pct <- pct_expressed(cnt, rep(cts, length.out = 40))
  expect_true(all(pct >= 0 & pct <= 100))

  int <- data.frame(interaction_name = c("A1_A2", "CPLX", "MISSING"),
                    ligand.symbol = c("L", "L, A1", "nope"),
                    receptor.symbol = c("R", "A2", "R"),
                    stringsAsFactors = FALSE)
  res <- cid_lr_workflow(int, x$bulk.lognorm, x$Zarr, pct = pct, W = x$W,
                         pct.cutoff = 0, pval.cutoff = 1.01, nperm = 20, null = "theoretical")
  expect_named(res$cid.per.interaction, c("A1_A2", "CPLX"))
  expect_equal(nrow(res$cid.per.interaction$CPLX), 2 * 4^2)
  expect_true(all(c("pct.expressed.1", "pct.expressed.2") %in% names(res$cid.per.interaction$A1_A2)))
  ## with no filtering, every sender x receiver pair is reported
  expect_equal(sum(res$interaction.summary$interaction.name == "A1_A2"), 16)
})
