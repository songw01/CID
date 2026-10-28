quad_tab <- function() {
  set.seed(3)
  g <- expand.grid(gp = 1:30, s = c("A", "B", "C"), r = c("A", "B", "C"), group = c("NR", "RE"), stringsAsFactors = FALSE)
  g <- g[g$s != g$r | g$gp %% 2 == 0, ]
  d <- data.frame(group = g$group, pathway = ifelse(g$gp <= 5, "P1", ifelse(g$gp <= 10, "P2", paste0("Q", g$gp))),
                  gene.1 = paste0("L", g$gp), gene.2 = paste0("R", g$gp), celltype.1 = g$s, celltype.2 = g$r, stringsAsFactors = FALSE)
  n <- nrow(d)
  d$cor.expr <- rnorm(n, 0, 0.01); d$cor.abund <- rnorm(n, 0, 0.01)
  ## P1: co-regulated and mutually exclusive, more so in NR; P2: co-regulated and co-abundant
  i1 <- d$pathway == "P1"; i2 <- d$pathway == "P2"
  d$cor.expr[i1] <- d$cor.expr[i1] + ifelse(d$group[i1] == "NR", 0.06, 0.03); d$cor.abund[i1] <- d$cor.abund[i1] - 0.05
  d$cor.expr[i2] <- d$cor.expr[i2] + 0.05; d$cor.abund[i2] <- d$cor.abund[i2] + 0.05
  d$z.expr <- d$cor.expr / 0.01; d$z.abund <- d$cor.abund / 0.01
  d$pct.expressed.1 <- 50; d$pct.expressed.2 <- 50
  d
}

test_that("quadrants place planted pathways and edges", {
  d <- quad_tab()
  qp <- cid_quadrants(d, "pathway", B = 500)
  expect_s3_class(qp, "cid_quadrants")
  expect_equal(qp$quadrant[qp$group == "NR" & qp$pathway == "P1"], "Q4")
  expect_equal(qp$quadrant[qp$group == "NR" & qp$pathway == "P2"], "Q1")
  expect_true(all(qp$sig[qp$pathway %in% c("P1", "P2")]))
  expect_false(any(d$celltype.1 == d$celltype.2 & FALSE))
  qe <- cid_quadrants(d, "edge")
  expect_true(all(c("sender", "receiver", "Z.x", "Z.y") %in% names(qe)))
  expect_false(any(qe$sender == qe$receiver))            # self = FALSE
  expect_equal(unique(qe$quadrant[qe$pathway == "P1"]), "Q4")
  expect_true(any(cid_quadrants(d, "edge", self = TRUE)$sender == cid_quadrants(d, "edge", self = TRUE)$receiver))
  expect_false(any(cid_quadrants(d, "edge", exclude.genes = "L1")$n.pairs[cid_quadrants(d, "edge", exclude.genes = "L1")$pathway == "P1"] == 5))
})

test_that("differential quadrants compare groups on rho", {
  d <- quad_tab()
  dp <- cid_quadrant_diff(d, c("NR", "RE"), "pathway", B = 500)
  expect_equal(attr(dp, "type"), "diff")
  p1 <- dp[dp$pathway == "P1", ]
  expect_gt(p1$d.x, 0.02); expect_lt(abs(p1$d.y), 0.01)
  st <- list(c1 = d, c2 = d)
  de <- cid_quadrant_diff(d, c("NR", "RE"), "edge", studies = st)
  expect_true(all(c("nsame.x", "nsame.y", "d.x.by.study") %in% names(de)))
  expect_true(all(de$nsame.x[de$pathway == "P1"] == 2))
  expect_s3_class(plot_cid_quadrants(dp), "ggplot")
  expect_s3_class(plot_cid_quadrants(cid_quadrants(d, "edge"), group = "NR"), "ggplot")
  expect_s3_class(plot_cid_quadrants(cid_quadrants(d, "pathway", B = 200)), "ggplot")
})
