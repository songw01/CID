norm_df <- function(d) {
  d <- as.data.frame(d)
  d$celltype.1 <- as.character(d$celltype.1); d$celltype.2 <- as.character(d$celltype.2)
  d <- d[order(d$celltype.1, d$celltype.2), ]
  rownames(d) <- NULL
  d
}

test_that("cid_pair matches original exact.normalized (v5_optimized)", {
  skip_if_not_installed("reshape2")
  x <- sim_cid_inputs()
  g1 <- "g001"; g2 <- "g005"
  args <- list(g1.id = g1, g2.id = g2,
               g1.bulk = x$bulk.lognorm[g1, ], g2.bulk = x$bulk.lognorm[g2, ],
               g1.deconv = x$Zarr[, g1, ], g2.deconv = x$Zarr[, g2, ],
               prior.count = x$prior, method = "exact.normalized", nperm = 50, seed = 1)
  new <- norm_df(do.call(cid_pair, args))
  old <- norm_df(do.call(legacy_opt$calculate_cid.per.pair_v3, args))
  expect_equal(new$ct.cov, old$ct.cov, tolerance = 1e-10)
  expect_equal(new$ct.cor, old$ct.cor, tolerance = 1e-10)
  expect_equal(new$p.value, old$p.value)
  expect_equal(new$adj.p.value, old$adj.p.value)
})

test_that("cid_pair matches original count.normalized (v5, non-optimized)", {
  skip_if_not_installed("reshape2")
  x <- sim_cid_inputs()
  g1 <- "g012"; g2 <- "g015"
  args <- list(g1.id = g1, g2.id = g2,
               g1.bulk = x$bulk.lognorm[g1, ], g2.bulk = x$bulk.lognorm[g2, ],
               g1.deconv = x$Zarr[, g1, ], g2.deconv = x$Zarr[, g2, ],
               method = "count.normalized", nperm = 50, seed = 1)
  new <- norm_df(do.call(cid_pair, args))
  old <- norm_df(do.call(legacy_v5$calculate_cid.per.pair_v3, args))
  expect_equal(new$ct.cov, old$ct.cov, tolerance = 1e-10)
  expect_equal(new$p.value, old$p.value)
})

test_that("count.normalized CID entries sum to the bulk covariance", {
  x <- sim_cid_inputs()
  out <- cid_pair("g001", "g012", x$bulk.lognorm["g001", ], x$bulk.lognorm["g012", ],
                  x$Zarr[, "g001", ], x$Zarr[, "g012", ], method = "count.normalized", nperm = NULL)
  wc <- cid_within_cross(out)
  expect_equal(wc$cov_within + wc$cov_cross, wc$tot.cov, tolerance = 1e-10)
  expect_equal(sum(out$ct.cov), out$tot.cov[1], tolerance = 1e-10)
})

test_that("cid_pair keeps per-sample prior counts aligned when samples are dropped", {
  x <- sim_cid_inputs()
  d1 <- x$Zarr[, "g001", ]; d1[1:3, ] <- 0
  out <- cid_pair("g001", "g005", x$bulk.lognorm["g001", ], x$bulk.lognorm["g005", ],
                  d1, x$Zarr[, "g005", ], prior.count = x$prior,
                  method = "exact.normalized", nperm = NULL)
  expect_s3_class(out, "data.frame")
  expect_true(all(is.finite(out$ct.cov)))
})

test_that("cid_pair drops samples with missing cell-type expression", {
  x <- sim_cid_inputs()
  d1 <- x$Zarr[, "g001", ]; d1[2, "Tcell"] <- NA
  out <- cid_pair("g001", "g005", x$bulk.lognorm["g001", ], x$bulk.lognorm["g005", ],
                  d1, x$Zarr[, "g005", ], nperm = 10)
  expect_true(all(is.finite(out$ct.cov)))
})

test_that("cid_pair returns NULL with too few usable samples", {
  x <- sim_cid_inputs()
  ## legacy methods: zero-expression samples are unusable
  d1 <- x$Zarr[, "g001", ]; d1[-(1:3), ] <- 0
  expect_null(cid_pair("g001", "g005", x$bulk.lognorm["g001", ], x$bulk.lognorm["g005", ],
                       d1, x$Zarr[, "g005", ], method = "count.normalized", nperm = NULL))
  ## lmdi: only missing values make a sample unusable
  d1 <- x$Zarr[, "g001", ]; d1[-(1:3), 1] <- NA
  expect_null(cid_pair("g001", "g005", x$bulk.lognorm["g001", ], x$bulk.lognorm["g005", ],
                       d1, x$Zarr[, "g005", ], nperm = NULL))
})
