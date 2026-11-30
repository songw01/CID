
test_that("mRNA fractions recover the simulated proportions", {
  s <- sim_comp()
  expect_gt(min(diag(cor(s$Wm, s$W[, colnames(s$Wm)]))), 0.99)
})

test_that("two-factor LMDI and Pearson contributions are exactly additive", {
  s <- sim_comp()
  x <- lmdi2_contrib(s$nl$cpm.lognorm["L", ], s$Zarr[, "L", ], s$Wm)
  expect_equal(x$abund + x$expr, x$total[, colnames(s$Wm)], tolerance = 1e-10)
  p <- pearson_contrib(s$Zarr[, "B1", ], s$Wm, s$lib.size)
  expect_equal(rowSums(p$contrib), p$resid, tolerance = 1e-10)
})

test_that("lmdi2 blocks add up to the single-factor LMDI total", {
  s <- sim_comp()
  a <- comp_pair(s, "B1", "B2", nperm = NULL, size = "abundance")
  expect_equal(a$cov.abund + a$cov.expr + a$cov.mixed, a$ct.cov, tolerance = 1e-10)
  b1 <- s$nl$cpm.lognorm["B1", ]; b2 <- s$nl$cpm.lognorm["B2", ]
  C1 <- lmdi_contrib(b1, s$Zarr[, "B1", ]); C2 <- lmdi_contrib(b2, s$Zarr[, "B2", ])
  cts <- colnames(s$Wm)
  tot <- crossprod(scale(C1[, cts], scale = FALSE), scale(C2[, cts], scale = FALSE)) / (nrow(C1) - 1)
  for (i in seq_len(nrow(a)))
    expect_equal(a$ct.cov[i], tot[a$celltype.1[i], a$celltype.2[i]], tolerance = 1e-10)
})

test_that("target = 'total' tests A + E + M with its own studentized statistic", {
  s <- sim_comp()
  d <- comp_pair(s, "A1", "A2", nperm = NULL, target = "total")
  expect_equal(d$ct.cor, d$cor.abund + d$cor.expr + d$cor.mixed, tolerance = 1e-12)
  expect_equal(d$p.value, d$p.total)
  e <- entry(d, "Tcell", "Tcell")
  expect_lt(e$p.total, 1e-4)
  expect_true(all(is.finite(d$z.total)))
})

test_that("planted signals land in the expected blocks", {
  s <- sim_comp()
  ## abundance only: T-cell markers with constant per-cell expression
  a <- entry(comp_pair(s, "A1", "A2", nperm = NULL), "Tcell", "Tcell")
  expect_lt(a$p.asym.abund, 1e-4); expect_gt(a$p.asym.expr, 0.01)
  q <- entry(comp_pair(s, "A1", "A2", method = "pearson", nperm = NULL), "Tcell", "Tcell")
  expect_gt(q$p.asym.expr, 0.01)
  ## co-regulation in myeloid cells
  b <- entry(comp_pair(s, "B1", "B2", nperm = NULL), "Myeloid", "Myeloid")
  expect_lt(b$p.asym.expr, 1e-4); expect_gt(b$cor.expr, 0)
  q <- entry(comp_pair(s, "B1", "B2", method = "pearson", nperm = NULL), "Myeloid", "Myeloid")
  expect_lt(q$p.asym.expr, 1e-4)
  ## recruitment: tumor ligand expression x T-cell abundance
  r <- entry(comp_pair(s, "L", "R", nperm = NULL), "Tumor", "Tcell")
  expect_lt(r$p.asym.mixed, 1e-4); expect_gt(r$cor.mixed, 0)
  expect_gt(abs(r$cor.mixed), abs(r$cor.expr))
})

test_that("expression-block tests are calibrated on null gene pairs", {
  s <- sim_comp()
  bg <- grep("^bg", dimnames(s$Zarr)[[2]], value = TRUE)
  set.seed(9)
  p <- unlist(lapply(1:40, function(i) {
    g <- sample(bg, 2)
    d <- comp_pair(s, g[1], g[2], nperm = NULL)
    c(d$p.asym.expr, comp_pair(s, g[1], g[2], method = "pearson", nperm = NULL)$p.asym.expr)
  }))
  expect_lt(mean(p < 0.05), 0.10)
})

test_that("permutation p-values are returned and bounded", {
  s <- sim_comp()
  d <- comp_pair(s, "L", "R", nperm = 99)
  expect_true(all(d$p.expr >= 0.01 & d$p.expr <= 1))
  expect_true(all(c("adj.p.abund", "adj.p.mixed", "p.value", "adj.p.value") %in% names(d)))
})

test_that("helpers: refine_fractions, pearson_residuals, abundance_cov", {
  s <- sim_comp()
  Wr <- refine_fractions(s$Zarr, s$Wm)
  expect_equal(dim(Wr), dim(s$Wm))
  R <- pearson_residuals(s$Zarr[, c("B1", "B2", "A1"), ], s$Wm, s$lib.size)
  expect_equal(dim(R), c(100, 3))
  expect_gt(cor(R[, "B1"], R[, "B2"]), 0.5)
  M <- t(sapply(c("A1", "A2"), function(g) colSums(s$Zarr[, g, ]) / colSums(s$Wm)))
  A <- abundance_cov(s$Wm, M)
  expect_equal(A, t(A))
})

test_that("LR workflow runs with abundance-aware methods", {
  s <- sim_comp()
  int <- data.frame(interaction_name = c("L_R", "B1_B2"), ligand.symbol = c("L", "B1"),
                    receptor.symbol = c("R", "B2"), stringsAsFactors = FALSE)
  pct <- matrix(50, 6, 4, dimnames = list(c("A1", "A2", "B1", "B2", "L", "R"), colnames(s$Wm)))
  res <- cid_lr_workflow(int, s$nl$cpm.lognorm, s$Zarr, pct = pct, pct.cutoff = 0, pval.cutoff = 0.05,
                         method = "lmdi2", W = s$Wm, target = "mixed", nperm = 199, null = "theoretical")
  expect_true(any(res$interaction.summary$interaction.name == "L_R" &
                    res$interaction.summary$from == "Tumor" & res$interaction.summary$to == "Tcell"))
  expect_error(cid_lr_each("L", "R", s$nl$cpm.lognorm, s$Zarr, method = "lmdi2"), "needs W")
})

test_that("mrna_fractions(scale = 'cpm') closes each cell type to 1e6", {
  s <- sim_comp()
  Wc <- mrna_fractions(s$Zarr, scale = "cpm")
  x <- s$Zarr[, , "Tumor"] / Wc[, "Tumor"]
  expect_equal(unname(rowSums(x)), rep(1e6, nrow(x)), tolerance = 1e-8)
  expect_gt(min(diag(cor(Wc / rowSums(Wc), s$Wm))), 0.999)
})
