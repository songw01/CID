sim_comp <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      s <- simulate_cid_components(n_samples = 100, n_background = 1500, seed = 2)
      s$nl <- lognormalize_cpm(s$bulk_counts)
      s$Zarr <- as_z_array(s$Z)
      s$Wm <- mrna_fractions(s$Zarr)
      cache <<- s
    }
    cache
  }
})
comp_pair <- function(s, g1, g2, method = "lmdi2", ...) {
  cid_pair_components(g1, g2, s$nl$cpm.lognorm[g1, ], s$nl$cpm.lognorm[g2, ],
                      s$Zarr[, g1, ], s$Zarr[, g2, ], s$Wm, method = method,
                      lib.size = s$lib.size, ...)
}
entry <- function(d, k1, k2) d[d$celltype.1 == k1 & d$celltype.2 == k2, ]
