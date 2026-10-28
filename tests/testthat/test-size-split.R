test_that("three-factor split separates the size factor and preserves the total and expression block", {
  set.seed(3); n <- 40; K <- 3
  W <- matrix(rexp(n * K), n, K, dimnames = list(paste0("s", 1:n), paste0("k", 1:K))); W <- W / rowSums(W)
  sf <- exp(rnorm(n, 0, .2)); Wc <- W * sf                                  # rows sum to the size factor
  mk <- function() { Z <- Wc * matrix(rexp(n * K, .01), n, K); dimnames(Z) <- dimnames(W); Z }
  Z1 <- mk(); Z2 <- mk(); b1 <- log2(rowSums(Z1) + 1); b2 <- log2(rowSums(Z2) + 1)
  a <- cid_pair_components("g1", "g2", b1, b2, Z1, Z2, Wc, size = "abundance")
  s <- cid_pair_components("g1", "g2", b1, b2, Z1, Z2, Wc)
  m <- merge(a, s, by = c("celltype.1", "celltype.2"))
  expect_equal(m$ct.cov.x, m$ct.cov.y)
  expect_equal(m$cov.expr.x, m$cov.expr.y)
  expect_equal(m$cov.abund.y + m$cov.expr.y + m$cov.mixed.y + m$cov.size, m$ct.cov.y)
  ## with rows summing to 1 the size part vanishes
  s1 <- cid_pair_components("g1", "g2", b1, b2, Z1, Z2, W)
  expect_true(all(abs(s1$cov.size) < 1e-12))
  l <- lmdi2_contrib(b1, Z1, Wc, size = rowSums(Wc))
  expect_equal(l$abund + l$expr + l$size, l$total[, colnames(Z1)])
})
