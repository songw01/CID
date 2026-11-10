liu_small <- function() {
  x <- readRDS(system.file("extdata", "liu2019_lr.rds", package = "CID"))
  g <- c("XCL1", "XCR1", "HLA-B", "CD8B")
  x$groups <- lapply(x$groups, function(G) list(Zarr = G$Zarr[, g, , drop = FALSE], W.cpm = G$W.cpm,
                                                bulk.lognorm = G$bulk.lognorm[g, , drop = FALSE]))
  x
}
ent <- data.frame(set = c("XCR", "MHC"), gene.1 = c("XCL1", "HLA-B"), gene.2 = c("XCR1", "CD8B"),
                  celltype.1 = c("Cycling T-cells", "Tumor cells"), celltype.2 = c("cDC1", "Cycling T-cells"))

test_that("observed rho per group matches cid_pair_components", {
  skip_if(system.file("extdata", "liu2019_lr.rds", package = "CID") == "")
  x <- liu_small()
  r <- cid_group_perm(x, ent, B = 20, seed = 1, blocks = c("expr", "abund", "mixed"), verbose = FALSE)
  expect_s3_class(r, "cid_group_perm")
  expect_equal(nrow(r), 6)
  for (gr in c("NR", "RE")) {
    G <- x$groups[[gr]]
    cp <- cid_pair_components("XCL1", "XCR1", G$bulk.lognorm["XCL1", ], G$bulk.lognorm["XCR1", ],
                              G$Zarr[, "XCL1", ], G$Zarr[, "XCR1", ], G$W.cpm)
    cp <- cp[cp$celltype.1 == "Cycling T-cells" & cp$celltype.2 == "cDC1", ]
    for (b in c("expr", "abund", "mixed"))
      expect_equal(r[[paste0("rho.", gr)]][r$set == "XCR" & r$block == b], cp[[paste0("cor.", b)]], tolerance = 1e-8)
  }
  expect_true(all(r$p > 0 & r$p <= 1))
  expect_equal(r$diff, r$rho.NR - r$rho.RE)
})

test_that("swapping groups flips the difference", {
  skip_if(system.file("extdata", "liu2019_lr.rds", package = "CID") == "")
  x <- liu_small()
  a <- cid_group_perm(x, ent, B = 30, seed = 2, verbose = FALSE)
  b <- cid_group_perm(x, ent, groups = c("RE", "NR"), B = 30, seed = 2, verbose = FALSE)
  expect_equal(a$diff, -b$diff)
  expect_equal(nrow(attr(a, "by_cohort")), 4)
})
