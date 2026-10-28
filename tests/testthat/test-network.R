test_that("mixed block is the sum of its two halves", {
  x <- sim_cid_inputs()
  W <- proportions_from_z(x$Zarr)
  d <- cid_pair_components("g001", "g003", x$bulk.lognorm["g001", ], x$bulk.lognorm["g003", ],
                           x$Zarr[, "g001", ], x$Zarr[, "g003", ], W = W)
  expect_true(all(c("cor.mixed.send", "cor.mixed.recv", "adj.p.mixed.recv", "z.mixed.send") %in% names(d)))
  expect_equal(d$cov.mixed, d$cov.mixed.send + d$cov.mixed.recv, tolerance = 1e-12)
  expect_equal(d$ct.cov, d$cov.abund + d$cov.expr + d$cov.mixed, tolerance = 1e-12)
  ## receiver half of (gene1 in k, gene2 in l) = sender half of the swapped pair (gene2 in l, gene1 in k)
  s <- cid_pair_components("g003", "g001", x$bulk.lognorm["g003", ], x$bulk.lognorm["g001", ],
                           x$Zarr[, "g003", ], x$Zarr[, "g001", ], W = W)
  m <- merge(d, s, by.x = c("celltype.1", "celltype.2"), by.y = c("celltype.2", "celltype.1"))
  expect_equal(m$cov.mixed.recv.x, m$cov.mixed.send.y, tolerance = 1e-12)
})

test_that("networks aggregate interaction calls per sender -> receiver", {
  tab <- data.frame(
    group = "G", interaction.name = c("L1_R1", "L1_R1", "L2_R2", "L3_R3A_R3B", "L3_R3A_R3B"),
    gene.1 = c("L1", "L1", "L2", "L3", "L3"), gene.2 = c("R1", "R1", "R2", "R3A", "R3B"),
    celltype.1 = c("A", "B", "A", "B", "B"), celltype.2 = c("B", "B", "B", "A", "A"),
    cor.abund = 0, adj.p.abund = 1, cor.expr = c(0.2, 0.05, -0.1, 0.3, 0.3), adj.p.expr = c(0.01, 0.01, 0.01, 0.01, 0.2),
    cor.mixed.recv = c(0.1, 0, 0, 0, 0), adj.p.mixed.recv = c(0.01, 1, 1, 1, 1),
    pct.expressed.1 = 50, pct.expressed.2 = 50, stringsAsFactors = FALSE)
  int <- data.frame(interaction_name = c("L1_R1", "L2_R2", "L3_R3A_R3B"), pathway_name = c("P1", "P1", "P2"))
  n <- cid_network(tab, "coregulation", int.table = int)
  expect_s3_class(n, "cid_network")
  e <- n$edges
  ab <- e[e$from == "A" & e$to == "B", ]
  expect_equal(ab$n, 2); expect_equal(ab$weight, 0.3); expect_equal(ab$net, 0.1)
  expect_equal(e$n[e$from == "B" & e$to == "B"], 1)
  ## L3 needs both subunits with subunits = "all", one with "any"
  expect_false(any(e$from == "B" & e$to == "A"))
  expect_true(any(cid_network(tab, "coregulation", subunits = "any")$edges$from == "B"))
  expect_equal(nrow(cid_network(tab, "coregulation", pathway = "P1", int.table = int, self = FALSE)$edges), 1)
  r <- cid_network(tab, "recruitment")
  expect_equal(nrow(r$edges), 1)
  s <- cid_pathway_summary(tab, int.table = int)
  expect_true(all(c("pathway", "block", "n.edges", "weight") %in% names(s)))
  nl <- cid_networks(tab, int.table = int, pathway = "P1")
  expect_s3_class(plot_cid_network(nl), "ggplot")
  expect_s3_class(plot_cid_network(nl, type = "heatmap"), "ggplot")
})

test_that("cid_meta combines studentized statistics by Stouffer", {
  x <- sim_cid_inputs()
  W <- proportions_from_z(x$Zarr)
  d <- cid_pair_components("g001", "g003", x$bulk.lognorm["g001", ], x$bulk.lognorm["g003", ],
                           x$Zarr[, "g001", ], x$Zarr[, "g003", ], W = W)
  d$interaction.name <- "g001_g003"; d$group <- "G"
  m <- cid_meta(list(a = d, b = d))
  m <- m[match(paste(d$celltype.1, d$celltype.2), paste(m$celltype.1, m$celltype.2)), ]
  expect_equal(m$z.expr, sqrt(2) * d$z.expr, tolerance = 1e-10)
  expect_equal(m$cor.mixed.recv, d$cor.mixed.recv, tolerance = 1e-12)
  expect_true(all(m$nsame.expr == 2))
  expect_equal(m$adj.p.expr, p.adjust(2 * pnorm(-abs(sqrt(2) * d$z.expr)), "BH"), tolerance = 1e-10)
  expect_s3_class(cid_network(m, "recruitment"), "cid_network")
})
