## Scenario: genes high & stable in Tumor, co-regulated only in T cells.
## Truth: all of the log2 covariance comes from Tcell x Tcell.
tcell_only_pair <- function(n = 300, seed = 3) {
  set.seed(seed)
  cts <- c("Tumor", "Tcell", "Fibro")
  mk <- function(...) { m <- cbind(...); dimnames(m) <- list(sprintf("S%03d", 1:n), cts); m }
  f <- rnorm(n)
  Z1 <- mk(800 * exp(0.05 * rnorm(n)), 100 * exp(0.9 * f), 30 * exp(0.05 * rnorm(n)))
  Z2 <- mk(500 * exp(0.05 * rnorm(n)), 80 * exp(0.9 * f + 0.2 * rnorm(n)), 20 * exp(0.05 * rnorm(n)))
  b1 <- log2(rowSums(Z1) + 2); b2 <- log2(rowSums(Z2) + 2)
  list(Z1 = Z1, Z2 = Z2, b1 = b1, b2 = b2)
}
share <- function(out, a, b) sum(out$ct.cov[out$celltype.1 == a & out$celltype.2 == b]) / out$tot.cov[1]

test_that("lmdi_contrib rows sum exactly to the centred log2 bulk (lognormalize_cpm scale)", {
  x <- sim_cid_inputs()
  C <- lmdi_contrib(x$bulk.lognorm["g003", ], x$Zarr[, "g003", ])
  expect_equal(unname(rowSums(C)), unname(x$bulk.lognorm["g003", ] - mean(x$bulk.lognorm["g003", ])),
               tolerance = 1e-10)
  expect_true("eta" %in% colnames(C))
})

test_that("cid_pair(lmdi) credits the cell type that changed, not the stable high expresser", {
  p <- tcell_only_pair()
  out <- cid_pair("A", "B", p$b1, p$b2, p$Z1, p$Z2, method = "lmdi", nperm = NULL)
  expect_gt(share(out, "Tcell", "Tcell"), 0.95)
  expect_lt(abs(share(out, "Tumor", "Tumor")), 0.02)
  ## legacy methods put most of it elsewhere (documents the motivation)
  leg <- cid_pair("A", "B", p$b1, p$b2, p$Z1, p$Z2, method = "count.normalized", nperm = NULL)
  expect_lt(share(leg, "Tcell", "Tcell"), 0.5)
})

test_that("cid_pair(lmdi): cell-type terms + eta add up to the bulk log2 covariance", {
  x <- sim_cid_inputs()
  out <- cid_pair("g001", "g012", x$bulk.lognorm["g001", ], x$bulk.lognorm["g012", ],
                  x$Zarr[, "g001", ], x$Zarr[, "g012", ], nperm = 30)
  expect_equal(sum(out$ct.cov) + out$eta.cov[1], out$tot.cov[1], tolerance = 1e-10)
  wc <- cid_within_cross(out)
  expect_equal(wc$cov_within + wc$cov_cross + wc$eta.cov, wc$tot.cov, tolerance = 1e-10)
  expect_true(all(out$p.value >= 0 & out$p.value <= 1))
})

test_that("cid_pair(lmdi) keeps samples with zero deconvolved expression", {
  p <- tcell_only_pair()
  Z1 <- p$Z1; Z1[1:5, ] <- 0
  b1 <- log2(rowSums(Z1) + 2)
  out <- cid_pair("A", "B", b1, p$b2, Z1, p$Z2, nperm = NULL)
  expect_equal(out$tot.cov[1], cov(b1, p$b2))
})

test_that("matrix-wide log2 decomposition matches cid_pair(lmdi) and adds up", {
  x <- sim_cid_inputs()
  genes <- c("g001", "g002", "g012", "g015")
  dec <- cov_decompose_exact(x$Zarr, genes = genes, bulk_log = x$bulk.lognorm)
  expect_equal(dec$within + dec$cross + dec$eta, dec$total, tolerance = 1e-10)
  expect_equal(dec$total, cov(t(x$bulk.lognorm[genes, ])), tolerance = 1e-12, ignore_attr = TRUE)
  out <- cid_pair("g001", "g012", x$bulk.lognorm["g001", ], x$bulk.lognorm["g012", ],
                  x$Zarr[, "g001", ], x$Zarr[, "g012", ], nperm = NULL)
  wc <- cid_within_cross(out)
  expect_equal(dec$within["g001", "g012"], wc$cov_within, tolerance = 1e-10)
  expect_equal(dec$cross["g001", "g012"], wc$cov_cross, tolerance = 1e-10)
  tc <- out$ct.cov[out$celltype.1 == "Tcell" & out$celltype.2 == "Tcell"]
  expect_equal(dec$per_celltype$Tcell["g001", "g012"], tc, tolerance = 1e-10)
})

test_that("legacy wrappers keep their original methods", {
  x <- sim_cid_inputs()
  a <- calculate_cid.per.pair_v3("g001", "g012", x$bulk.lognorm["g001", ], x$bulk.lognorm["g012", ],
                                 x$Zarr[, "g001", ], x$Zarr[, "g012", ], nperm = NULL)
  b <- cid_pair("g001", "g012", x$bulk.lognorm["g001", ], x$bulk.lognorm["g012", ],
                x$Zarr[, "g001", ], x$Zarr[, "g012", ], method = "count.normalized", nperm = NULL)
  expect_equal(a, b)
  expect_false("eta.cov" %in% names(a))
})
