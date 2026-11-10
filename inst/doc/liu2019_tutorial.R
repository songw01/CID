## ----setup, include = FALSE-----------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.align = "center", dpi = 96)
options(width = 100)

## ----concept, echo = FALSE, out.width = "100%", fig.cap = "CID concept."--------------------------
knitr::include_graphics("figures/CID_concept.png")

## ----libs-----------------------------------------------------------------------------------------
library(CID)
library(ggplot2)

## ----build, eval = FALSE--------------------------------------------------------------------------
#  library(InstaPrism); library(Seurat); library(CellChat); library(readxl)
#  
#  ## single-cell reference: 24 cell states
#  seu <- readRDS("seu.rpca_integrated.RDS")          # Biermann et al. 2022
#  seu <- subset(seu, !(cell_type_main %in% c("CNS cells", "Low-quality cells")) &
#                  cell_type_fine != "Contamination" &
#                  !grepl("doublet|Doublet|Undetermined", cell_type_fine))
#  cyc <- seu$cell_type_fine == "Cycling cells"
#  seu$cell_type_fine[cyc & seu$cell_type_main == "T/NK cells"] <- "Cycling T-cells"
#  seu$cell_type_fine[cyc & seu$cell_type_main == "Myeloid cells"] <- "Cycling myeloid cells"
#  sc.exp <- GetAssayData(seu, layer = "counts")
#  sc.exp <- sc.exp[rowSums(sc.exp > 0) > 20, ]
#  ref <- refPrepare(sc_Expr = sc.exp, cell.type.labels = seu$cell_type_main,
#                    cell.state.labels = seu$cell_type_fine)
#  
#  ## ligand-receptor pairs: secreted signaling, cytokines and immune checkpoints
#  pttrn <- "PD-L1|TIGIT|CD226|CTLA4|SIRP|BTLA|CD96|PDCD|LAG|CD27|CD70|OX40|TIM|LGAL|CD134|TNF|HLA"
#  DB <- CellChatDB.human$interaction
#  int.table <- subset(DB, annotation == "Secreted Signaling" | grepl("cytokine", ligand.secreted_type) |
#                        grepl(pttrn, receptor) | grepl(pttrn, ligand))
#  lr.genes <- unique(trimws(unlist(strsplit(c(int.table$ligand.symbol, int.table$receptor.symbol), ","))))
#  
#  ## bulk counts and response groups (best overall response, BR)
#  cnt <- read.delim("rnaseq_rawcounts.txt")
#  cnt <- as.matrix(cnt[, -1]); rownames(cnt) <- read.delim("rnaseq_rawcounts.txt")[[1]]
#  cif <- read_excel("41591_2019_654_MOESM4_ESM.xlsx", sheet = 1, skip = 2)
#  colnames(cif)[1] <- "sample.id"
#  counts <- list(NR = cnt[, colnames(cnt) %in% cif$sample.id[cif$BR %in% c("PD", "SD")]],
#                 RE = cnt[, colnames(cnt) %in% cif$sample.id[cif$BR %in% c("PR", "CR")]])
#  
#  ## per group: normalize, deconvolve, amounts of cells
#  groups <- lapply(counts, function(x) {
#    nl <- lognormalize_cpm(x, prior.count = 2)
#    ip <- InstaPrism(bulk_Expr = nl$cpm.norm, refPhi_cs = ref)
#    Zarr <- get_Z_array(ip, n.core = 8, resolution = "cs")      # samples x genes x cell states
#    W.cpm <- mrna_fractions(Zarr, scale = "cpm")                # use ALL genes, before subsetting
#    g <- intersect(intersect(lr.genes, rownames(nl$cpm.lognorm)), dimnames(Zarr)[[2]])
#    list(bulk.lognorm = nl$cpm.lognorm[g, ], Zarr = Zarr[, g, ], W.cpm = W.cpm)
#  })
#  pct <- pct_expressed_seurat(seu, "cell_type_fine", lr.genes)
#  liu <- list(groups = groups, pct = pct,
#              int.table = int.table[, c("interaction_name", "pathway_name", "annotation",
#                                        "ligand.symbol", "receptor.symbol")])

## ----load-----------------------------------------------------------------------------------------
liu <- readRDS(system.file("extdata", "liu2019_lr.rds", package = "CID"))
str(liu$groups$NR, max.level = 1)
dim(liu$groups$NR$Zarr)      # samples x genes x cell states
dimnames(liu$groups$NR$Zarr)[[3]]
nrow(liu$int.table)          # ligand-receptor interactions

## ----pair-----------------------------------------------------------------------------------------
G <- liu$groups$NR
p <- cid_pair_components("CXCL9", "CXCR3",
                         G$bulk.lognorm["CXCL9", ], G$bulk.lognorm["CXCR3", ],
                         G$Zarr[, "CXCL9", ], G$Zarr[, "CXCR3", ], W = G$W.cpm)
nrow(p)    # 24 x 24 sender x receiver entries

## ----closure--------------------------------------------------------------------------------------
c(bulk = cov(G$bulk.lognorm["CXCL9", ], G$bulk.lognorm["CXCR3", ]),
  CID_matrix = sum(p$ct.cov), eta = p$eta.cov[1],
  CID_plus_eta = sum(p$ct.cov) + p$eta.cov[1])

## ----within-cross---------------------------------------------------------------------------------
within <- p$celltype.1 == p$celltype.2
c(within = sum(p$ct.cov[within]), cross = sum(p$ct.cov[!within]), eta = p$eta.cov[1])

## ----blocks---------------------------------------------------------------------------------------
c(abundance = sum(p$cov.abund), coregulation = sum(p$cov.expr),
  recruitment = sum(p$cov.mixed), size = sum(p$cov.size))

## ----pair-heatmap, fig.width = 9, fig.height = 4.2------------------------------------------------
top <- function(v, by, n = 8) names(sort(tapply(abs(v), by, sum), decreasing = TRUE))[1:n]
snd <- top(p$ct.cov, p$celltype.1); rcv <- top(p$ct.cov, p$celltype.2)
long <- do.call(rbind, lapply(c(Abundance = "cor.abund", `Co-regulation` = "cor.expr",
                                `Recruitment (mixed)` = "cor.mixed"), function(v)
  data.frame(sender = p$celltype.1, receiver = p$celltype.2, rho = p[[v]])))
long$block <- rep(c("Abundance", "Co-regulation", "Recruitment (mixed)"), each = nrow(p))
long <- long[long$sender %in% snd & long$receiver %in% rcv, ]
ggplot(long, aes(receiver, sender, fill = rho)) + geom_tile(colour = "white") +
  facet_wrap(~block) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", name = "share of\nbulk cor.") +
  scale_y_discrete(limits = rev(snd)) + scale_x_discrete(limits = rcv) +
  labs(x = "CXCR3 in receiver", y = "CXCL9 in sender") + theme_bw(10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

## ----screen---------------------------------------------------------------------------------------
tab <- do.call(rbind, lapply(names(liu$groups), function(g) {
  G <- liu$groups[[g]]
  r <- cid_lr_workflow(liu$int.table, G$bulk.lognorm, G$Zarr, pct = liu$pct,
                       method = "lmdi2", W = G$W.cpm, pct.cutoff = 5)
  t <- cid_lr_table(r, liu$int.table)   # adds pathway and annotation
  t$group <- g
  t
}))
dim(tab)

## ----calls----------------------------------------------------------------------------------------
ok <- tab$pct.expressed.1 >= 5 & tab$pct.expressed.2 >= 5
call <- function(b) ok & tab[[paste0("adj.p.", b)]] < 0.05 & abs(tab[[paste0("cor.", b)]]) >= 0.01
blocks <- c(Abundance = "abund", `Co-regulation` = "expr", Recruitment = "mixed",
            `Recruitment, receiver half` = "mixed.recv")
calls <- sapply(blocks, function(b) tapply(call(b), tab$group, sum, na.rm = TRUE))
calls

## ----calls-wc-------------------------------------------------------------------------------------
self <- tab$celltype.1 == tab$celltype.2
sapply(blocks, function(b) { x <- call(b); x[is.na(x)] <- FALSE
  c(within = sum(x & self), cross = sum(x & !self)) })

## ----top-E----------------------------------------------------------------------------------------
cols <- c("group", "interaction.name", "celltype.1", "celltype.2", "cor.expr", "z.emp.expr", "adj.p.expr")
e <- tab[call("expr") %in% TRUE, cols]
head(e[order(-abs(e$cor.expr)), ], 10)

## ----top-M----------------------------------------------------------------------------------------
cols <- c("group", "interaction.name", "celltype.1", "celltype.2", "cor.mixed.recv", "z.emp.mixed.recv", "adj.p.mixed.recv")
m <- tab[call("mixed.recv") %in% TRUE, cols]
head(m[order(-abs(m$cor.mixed.recv)), ], 10)

## ----pair-screen----------------------------------------------------------------------------------
x <- tab[tab$gene.1 == "CXCL9" & tab$gene.2 == "CXCR3",
         c("group", "celltype.1", "celltype.2", "cor.mixed.recv", "z.emp.mixed.recv", "adj.p.mixed.recv")]
do.call(rbind, lapply(split(x, x$group), function(d) head(d[order(-abs(d$cor.mixed.recv)), ], 3)))

## ----pathways-------------------------------------------------------------------------------------
ps <- cid_pathway_summary(tab)
head(ps[ps$block == "recruitment", ], 10)

## ----mhc-net, fig.width = 10, fig.height = 6------------------------------------------------------
mhc <- cid_networks(tab, pathway = "MHC-I")
e <- mhc$coregulation$edges
e[order(e$group, -e$weight), c("group", "from", "to", "n", "weight", "top")]
plot_cid_network(mhc)

## ----mhc-heat, fig.width = 10, fig.height = 8-----------------------------------------------------
plot_cid_network(mhc, type = "heatmap")

## ----mhc-focus, fig.width = 7, fig.height = 4.5---------------------------------------------------
r <- cid_network(tab, "coregulation", pathway = "MHC-I", self = FALSE)
plot_cid_network(r, celltypes = c("Tumor cells", "Cycling myeloid cells", "Monocytes",
                                  "CAFs", "Cycling T-cells"))

## ----quadrants, fig.width = 7, fig.height = 5.5---------------------------------------------------
q <- cid_quadrant_diff(tab, groups = c("NR", "RE"), B = 500)
q
plot_cid_quadrants(q)

## ----group-perm-----------------------------------------------------------------------------------
ent <- data.frame(
  set        = c("XCL1/2 > XCR1: Cycling T > cDC1", "XCL1/2 > XCR1: Cycling T > cDC1",
                 "HLA-B/F > CD8B: Tumor > Cycling T", "HLA-B/F > CD8B: Tumor > Cycling T"),
  gene.1     = c("XCL1", "XCL2", "HLA-B", "HLA-F"),
  gene.2     = c("XCR1", "XCR1", "CD8B", "CD8B"),
  celltype.1 = c("Cycling T-cells", "Cycling T-cells", "Tumor cells", "Tumor cells"),
  celltype.2 = c("cDC1", "cDC1", "Cycling T-cells", "Cycling T-cells"))
dp <- cid_group_perm(liu, ent, groups = c("NR", "RE"), blocks = c("expr", "abund"), B = 500, seed = 1)
dp

## ----session--------------------------------------------------------------------------------------
sessionInfo()

