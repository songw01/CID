## CID example workflow
## Part 1 runs as-is on simulated data. Part 2 is a template for a real cohort
## (Liu et al. 2019 / InstaPrism), mirroring scripts_wms/check_ICB_treated_cohort.v3.R.

library(CID)

## ---------------------------------------------------------------------------
## Part 1: simulated data with known truth
##   modA = co-regulated in all cell types  -> cross-cell-type covariance
##   modB = co-regulated in Tumor only      -> cell type-specific covariance
## ---------------------------------------------------------------------------
s  <- simulate_cid()
nl <- lognormalize_cpm(s$bulk_counts)

## Cell-type-resolved expression from matched scRNA (stand-in for InstaPrism Z)
pz <- z_from_paired_sc(s$sc_counts, s$sc_meta$cell_type, s$sc_meta$sample)
Zarr <- as_z_array(lapply(pz$Z, function(z) z[colnames(nl$cpm.lognorm), ]))

## (a) CID per gene pair: cell type x cell type
cid <- cid_pair("g001", "g002",
                nl$cpm.lognorm["g001", ], nl$cpm.lognorm["g002", ],
                Zarr[, "g001", ], Zarr[, "g002", ],
                nperm = 200)                         # method = "lmdi" (default)
cid_within_cross(cid)
plot_cid_pair(cid)

## (b) Matrix-wide exact within/cross split of the log2 bulk covariance
dec <- cov_decompose_exact(Zarr, bulk_log = nl$cpm.lognorm)
tab <- cov_pairs_table(dec)
plot_cov_exact(tab)

## (c) variancePartition: shared (Sample) vs cell type-specific (Residual)
pairs <- head(tab[, c("gene1", "gene2")], 200)   # tab is sorted by |bulk r|
vp <- vp_cov_decompose(pz$Z, pairs, W = pz$W, showWarnings = FALSE,
                       BPPARAM = BiocParallel::MulticoreParam(4))
plot_vp_pairs(vp$pairs)

## ---------------------------------------------------------------------------
## Part 2: real cohort template (edit paths)
## ---------------------------------------------------------------------------
if (FALSE) {
  library(InstaPrism)
  library(Seurat)

  ## single-cell reference
  seu <- readRDS("/Volumes/My Passport/SingleCell/Cancer/Melanoma/sc_Biermann_et_al_2022/single_cell/seu.rpca_integrated.RDS")
  ct.col <- "cell_type_fine"
  sc.exp <- LayerData(seu, layer = "counts")
  ref <- refPrepare(sc_Expr = sc.exp, cell.type.labels = seu$cell_type_main,
                    cell.state.labels = seu[[ct.col, drop = TRUE]])

  ## bulk
  nl <- lognormalize_cpm(count.mat, prior.count = 2)
  ip <- InstaPrism(bulk_Expr = nl$cpm.norm, refPhi_cs = ref)
  Zarr <- get_Z_array(ip, n.core = 8, resolution = "cs")   # samples x genes x cell states
  W <- proportions_from_z(Zarr)   # samples x cell states (or use InstaPrism's fitted theta)

  ## ligand-receptor CID (same method as before: exact.normalized)
  int.table <- CellChat::CellChatDB.human$interaction
  pct <- pct_expressed_seurat(seu, ct.col)
  lr <- cid_lr_workflow(int.table, nl$cpm.lognorm, Zarr, prior.count = nl$prior.count.scaled,
                        pct = pct, pct.cutoff = 5, pval.cutoff = 0.05,
                        BPPARAM = BiocParallel::MulticoreParam(8))

  ## within vs cross summary per LR gene pair
  wc <- cid_within_cross(do.call(rbind, lr$cid.per.interaction))

  ## variancePartition on LR gene pairs (expression scale; add covariates as needed)
  lr_pairs <- unique(wc[, c("gene.1", "gene.2")]); names(lr_pairs) <- c("gene1", "gene2")
  vp <- vp_cov_decompose(Zarr, lr_pairs, W = W, formula = ~ (1 | CellType) + (1 | Sample),
                         BPPARAM = BiocParallel::MulticoreParam(8))
}
