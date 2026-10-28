## Cell type networks per signaling pathway: abundance, co-regulatory and recruitment
## Inputs per response group: bulk.lognorm (genes x samples), Zarr (samples x genes x cell types,
## InstaPrism get_Z_array()), W.cpm (samples x cell types, mrna_fractions(Z, scale = "cpm") over ALL
## genes), pct (genes x cell types, % expressing in the single-cell reference), and a CellChatDB
## interaction table with pathway_name.
library(CID)
load("CellChatDB.human.rda")                      # from the CellChat package (data/)
DB <- CellChatDB.human$interaction
inp <- readRDS("CID_inputs.RDS")                  # list(groups = list(NR = ..., RE = ...), pct, int.table)

## 1. CID with the abundance-aware split (adds the mixed-block halves used by the recruitment network)
tab <- do.call(rbind, lapply(names(inp$groups), function(g) { G <- inp$groups[[g]]
  r <- cid_lr_workflow(inp$int.table, G$bulk.lognorm, G$Zarr, pct = inp$pct, method = "lmdi2", W = G$W.cpm)
  t <- cid_lr_table(r, DB); t$group <- g; t }))

## optional: combine cohorts first (Stouffer's method on the studentized statistics)
## tab <- cid_meta(list(cohortA = tabA, cohortB = tabB))

## 2. pathways with edges in each network
ps <- cid_pathway_summary(tab)
head(ps[ps$block == "recruitment", ], 20)

## 3. networks for one pathway and plots
nl <- cid_networks(tab, pathway = "CXCL")
nl$recruitment$edges
ggplot2::ggsave("CXCL_networks.pdf", plot_cid_network(nl), width = 14, height = 9)
ggplot2::ggsave("CXCL_networks_heatmap.pdf", plot_cid_network(nl, type = "heatmap"), width = 16, height = 10)

## positive recruitment edges only, cross-cell-type, selected cell types
r <- cid_network(tab, "recruitment", pathway = "CXCL", sign = "positive", self = FALSE)
plot_cid_network(r, celltypes = c("Cycling myeloid cells", "Monocytes", "MDM", "CAFs", "Cycling T-cells", "CD8+ T cells TOX+"))
