test_that("lmdi_contrib rows sum exactly to the centred log2 bulk (lognormalize_cpm scale)", {
  x <- sim_cid_inputs()
  g <- "B1"
  C <- lmdi_contrib(x$bulk.lognorm[g, ], x$Zarr[, g, ])
  expect_equal(unname(rowSums(C)), unname(x$bulk.lognorm[g, ] - mean(x$bulk.lognorm[g, ])),
               tolerance = 1e-10)
  expect_true("eta" %in% colnames(C))
})

## Scenario: genes high and stable in Tumor, co-regulated only in T cells.
## Truth: all of the log2 covariance comes from Tcell x Tcell.
tcell_only_pair <- function(n = 300, seed = 3) {
  set.seed(seed)
  cts <- c("Tumor", "Tcell", "Fibro")
  mk <- function(...) { m <- cbind(...); dimnames(m) <- list(sprintf("S%03d", 1:n), cts); m }
  f <- rnorm(n)
  Z1 <- mk(800 * exp(0.05 * rnorm(n)), 100 * exp(0.9 * f), 30 * exp(0.05 * rnorm(n)))
  Z2 <- mk(500 * exp(0.05 * rnorm(n)), 80 * exp(0.9 * f + 0.2 * rnorm(n)), 20 * exp(0.05 * rnorm(n)))
  b1 <- log2(rowSums(Z1) + 2); b2 <- log2(rowSums(Z2) + 2)
  W <- mk(rep(0.7, n), rep(0.2, n), rep(0.1, n))
  list(Z1 = Z1, Z2 = Z2, b1 = b1, b2 = b2, W = W)
}

test_that("LMDI credits the cell type that changed, not the stable high expresser", {
  p <- tcell_only_pair()
  d <- cid_pair_components("A", "B", p$b1, p$b2, p$Z1, p$Z2, W = p$W, nperm = NULL, size = "abundance")
  share <- function(a, b) d$ct.cov[d$celltype.1 == a & d$celltype.2 == b] / d$tot.cov[1]
  expect_gt(share("Tcell", "Tcell"), 0.95)
  expect_lt(abs(share("Tumor", "Tumor")), 0.02)
  ## with constant proportions, the co-regulation block carries the T-cell signal
  e <- d[d$celltype.1 == "Tcell" & d$celltype.2 == "Tcell", ]
  expect_lt(e$p.asym.expr, 1e-6)
})

test_that("cell-type terms + eta add up to the bulk log2 covariance", {
  p <- tcell_only_pair()
  d <- cid_pair_components("A", "B", p$b1, p$b2, p$Z1, p$Z2, W = p$W, nperm = NULL, size = "abundance")
  expect_equal(sum(d$ct.cov) + d$eta.cov[1], d$tot.cov[1], tolerance = 1e-10)
})

test_that("samples with zero deconvolved expression are kept", {
  p <- tcell_only_pair()
  Z1 <- p$Z1; Z1[1:5, ] <- 0
  b1 <- log2(rowSums(Z1) + 2)
  d <- cid_pair_components("A", "B", b1, p$b2, Z1, p$Z2, W = p$W, nperm = NULL)
  expect_equal(d$tot.cov[1], cov(b1, p$b2))
})
