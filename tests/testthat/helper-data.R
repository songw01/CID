## Small shared simulated dataset (cached per test run)
sim_small <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- simulate_cid(n_samples = 50, n_genes = 40, n_cells_per_sample = 300, seed = 7)
    cache
  }
})

## Bulk log-CPM, prior counts and an InstaPrism-like Z array from the simulation
sim_cid_inputs <- function() {
  s <- sim_small()
  nl <- lognormalize_cpm(s$bulk_counts)
  ## Z array scaled so cell types sum to the observed bulk CPM (as InstaPrism does)
  Zt <- s$Z_true
  tot <- Reduce(`+`, Zt)
  obs <- t(nl$cpm.norm)
  Z <- lapply(Zt, function(z) z / tot * obs)
  list(sim = s, bulk.lognorm = nl$cpm.lognorm, prior = nl$prior.count.scaled,
       Zarr = as_z_array(Z))
}
