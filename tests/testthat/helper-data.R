## Small shared dataset from the component simulator (cached per test run), in the
## layout of an InstaPrism run: bulk log2 CPM, a Z array and mRNA fractions.
sim_cid_inputs <- function() {
  s <- sim_comp()
  list(sim = s, bulk.lognorm = s$nl$cpm.lognorm, Zarr = s$Zarr, W = s$Wm)
}
