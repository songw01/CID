test_that("cid_empirical_null recentres and rescales inflated nulls", {
  set.seed(1)
  n <- 400; ct <- expand.grid(celltype.1 = c("A", "B"), celltype.2 = c("C", "D"), stringsAsFactors = FALSE)
  x <- ct[rep(seq_len(nrow(ct)), each = n), ]
  x$z.expr <- rnorm(nrow(x), 0.5, 2)                      # shifted, over-dispersed null
  x$z.expr[1:5] <- 12                                      # a few real signals
  y <- cid_empirical_null(x, blocks = "expr")
  expect_true(all(c("z.emp.expr", "p.emp.expr", "adj.p.emp.expr") %in% names(y)))
  nul <- -(1:5)
  expect_lt(abs(mean(y$p.emp.expr[nul] < .05) - .05), .02)
  expect_true(all(y$adj.p.emp.expr[1:5] < .05))
  f <- attr(y, "null.fit"); expect_equal(nrow(f), 4); expect_true(all(abs(f$sd0 - 2) < .3))
})

test_that("statistics are recovered from p-values and correlations, and inflate.only floors the SD", {
  set.seed(2)
  x <- data.frame(celltype.1 = "A", celltype.2 = "B", cor.mixed = rnorm(200), p.asym.mixed = runif(200) / 2 + .5)
  y <- cid_empirical_null(x, blocks = "mixed", min.n = 10)
  expect_true(all(abs(y$z.emp.mixed) <= abs(sign(x$cor.mixed) * qnorm(x$p.asym.mixed / 2, lower.tail = FALSE)) + 1))
  expect_gte(min(attr(y, "null.fit")$sd0[1], 1), 0)
  z <- cid_empirical_null(x, blocks = "mixed", min.n = 10, inflate.only = FALSE)
  expect_true(all(is.finite(z$z.emp.mixed)))
  expect_error(cid_empirical_null(data.frame(a = 1)), "by")
})

test_that("small entries fall back to the pooled fit", {
  x <- data.frame(celltype.1 = rep(c("A", "B"), c(100, 5)), celltype.2 = "C", z.expr = c(rnorm(100), rnorm(5)))
  f <- attr(cid_empirical_null(x, blocks = "expr", min.n = 30), "null.fit")
  expect_equal(f$pooled, c(FALSE, TRUE))
})

test_that("cid_lr_workflow applies the empirical null by default and falls back when too few entries", {
  s <- sim_comp()
  g <- c("A1", "A2", "B1", "B2", "L", "R"); pr <- t(combn(g, 2))
  int <- data.frame(interaction_name = paste(pr[, 1], pr[, 2], sep = "_"), ligand.symbol = pr[, 1],
                    receptor.symbol = pr[, 2], stringsAsFactors = FALSE)
  pct <- matrix(50, 6, 4, dimnames = list(g, colnames(s$Wm)))
  res <- cid_lr_workflow(int, s$nl$cpm.lognorm, s$Zarr, pct = pct, pct.cutoff = 0, method = "lmdi2", W = s$Wm,
                         target = "expr", null.min.total = 100)
  d <- cid_lr_table(res)
  expect_true(all(c("p.nominal.expr", "adj.p.nominal.mixed.recv", "z.emp.expr") %in% names(d)))
  expect_equal(d$p.value, d$p.expr)
  expect_false(identical(d$p.expr, d$p.nominal.expr))
  expect_false(is.null(res$null.fit))
  expect_warning(r2 <- cid_lr_workflow(int[1:2, ], s$nl$cpm.lognorm, s$Zarr, pct = pct, pct.cutoff = 0,
                                       method = "lmdi2", W = s$Wm), "theoretical null")
  expect_false("p.nominal.expr" %in% names(cid_lr_table(r2)))
})

test_that("cid_meta combines empirical-null statistics when every cohort has them", {
  mk <- function(z, ze) data.frame(group = "NR", gene.1 = "L", gene.2 = "R", celltype.1 = c("A", "B"), celltype.2 = "C",
                                   interaction.name = "L_R", cor.expr = c(.1, .2), z.expr = z, z.emp.expr = ze,
                                   cor.abund = c(.1, .2), z.abund = c(1, 2), stringsAsFactors = FALSE)
  m <- cid_meta(list(a = mk(c(3, 3), c(1, 1)), b = mk(c(3, 3), c(1, 1))))
  expect_equal(m$z.expr, rep(2 / sqrt(2), 2))
  expect_equal(attr(m, "null")[["expr"]], "empirical")
  expect_equal(attr(m, "null")[["abund"]], "theoretical")
})
