## Abundance x co-regulation quadrants and NR vs RE differences across ICB cohorts.
## Inputs: per-cohort cid_lr_table() outputs with a `group` column (NR / RE) and pathways.
library(CID)
studies <- list(Liu = readRDS("net_Liu2019_all.RDS"), Riaz = readRDS("net_Riaz2017_all.RDS"),
                GidePD1 = readRDS("net_Gide2019_PD1_all.RDS"), GideCombo = readRDS("net_Gide2019_PD1CTLA4_all.RDS"))
meta <- cid_meta(studies)                                   # Stouffer over cohorts, per group
qp <- cid_quadrants(meta, "pathway", exclude.genes = "CD8B2", B = 10000)
qe <- cid_quadrants(meta, "edge", exclude.genes = "CD8B2")
dp <- cid_quadrant_diff(meta, c("NR", "RE"), "pathway", exclude.genes = "CD8B2", studies = studies, B = 10000)
de <- cid_quadrant_diff(meta, c("NR", "RE"), "edge", exclude.genes = "CD8B2", studies = studies)
print(qe)                                                    # significant edges per quadrant and group
hl <- c("MHC-I: Tumor cells -> CD8+ T cells TOX+", "MHC-I: Tumor cells -> Cycling T-cells")
plot_cid_quadrants(qp)
plot_cid_quadrants(qe, group = "NR", highlight = hl)
plot_cid_quadrants(de, highlight = hl)
