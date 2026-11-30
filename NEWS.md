# CID 0.2.0

CID 0.2.0 keeps only the two-factor decomposition used in the manuscript and
removes the single-factor, legacy and alternative decompositions.

## Removed

* Legacy wrappers from `scripts_wms/R_functions.v5*.R`: `lognormalize.cpm()`,
  `get_normalized_ct_specific_expr()`, `calculate.dx_contrib()`,
  `calculate.dx_weights.gene()`, `calculate_cid.per.pair_v3()`,
  `CID.LR_each()`, `CID.LR_workflow()`, `update_pct_express()`.
* Single-factor CID: `cid_pair()` (methods `"lmdi"`, `"count.normalized"`,
  `"exact.normalized"`), `dx_contrib()`, `dx_weights_gene()`,
  `cid_within_cross()`, `plot_cid_pair()`.
* Matrix-wide and mixed-model decompositions: `cov_decompose_exact()`,
  `cov_pairs_table()`, `lmdi_contrib_matrix()`, `plot_cov_exact()`,
  `vp_cov_decompose()`, `plot_vp_pairs()`.
* Input helpers used only by those: `deconvolve_nnls()`,
  `deconvolve_bayesprism()`, `z_from_paired_sc()`, `build_signature()`,
  `normalize_ct_expr()`.
* `simulate_cid()` (single-cell-level simulator); `simulate_cid_components()`
  remains.
* Suggested packages `variancePartition`, `nnls`, `BayesPrism` and `reshape2`.

## Changed

* `cid_lr_each()` and `cid_lr_workflow()` accept only `method = "lmdi2"`
  (now the default) or `"pearson"`, and require `W`. The `prior.count`
  argument is gone (the prior count enters through `eta`). The removed
  single-factor methods raise an error rather than partially matching
  `"lmdi2"`.
* The empirical null in `cid_lr_workflow()` is therefore on by default.

## Added

* `cid_pair_components(target = "total")`: tests the whole entry (A + E + M,
  size part excluded) by the studentized covariance of the summed abundance
  and per-cell parts (`z.total`, `p.total`, `adj.p.total`), with effect size
  `cor.total = cor.abund + cor.expr + cor.mixed`. This replaces the
  `cid_pair()` total.

## Migrating from 0.1.x

| 0.1.x | 0.2.0 |
|---|---|
| `cid_pair(..., method = "lmdi")` | `cid_pair_components(..., W = W, target = "total")` |
| `cid_lr_workflow(..., method = "lmdi")` (old default) | `cid_lr_workflow(..., W = W)` |
| `cid_within_cross(out)` | sum `ct.cov` over `celltype.1 == celltype.2` (within) and the rest (cross) |
| `lognormalize.cpm()` | `lognormalize_cpm()` |
