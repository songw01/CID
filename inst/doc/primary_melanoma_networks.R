## ----setup, include = FALSE---------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.align = "center", dpi = 96)
options(width = 110)
## The analysis runs only when the input bundle is available (see "Inputs").
data.dir <- Sys.getenv("CID_PRIMARY_DATA", "CID_primary_melanoma_vignette_data")
have.data <- file.exists(file.path(data.dir, "bulk_counts.rds")) &&
  requireNamespace("InstaPrism", quietly = TRUE) && requireNamespace("igraph", quietly = TRUE) &&
  requireNamespace("data.table", quietly = TRUE)
lincs.file <- file.path(data.dir, c("lincs_A375_shRNA_DEGs.txt.gz", "lincs_A375_shRNA_DEGs.txt"))
lincs.file <- c(lincs.file[file.exists(lincs.file)], NA)[1]
have.lincs <- have.data && !is.na(lincs.file)
cand <- c(system.file("extdata", "primary_melanoma_expected", package = "CID"),
          file.path("..", "inst", "extdata", "primary_melanoma_expected"), file.path(data.dir, "expected"))
expected.dir <- c(cand[file.exists(file.path(cand, "depmap_summary.csv"))], NA)[1]
have.expected <- !is.na(expected.dir)

## ----status, echo = FALSE, results = "asis"-----------------------------------------------------------------
if (!have.data) cat("> **The input bundle was not found when this vignette was built, so the analysis chunks were not run.** Set the environment variable `CID_PRIMARY_DATA` to the folder of the bundle and rebuild. The stored manuscript results are shown in sections 4 to 6.\n")

## ----libs, eval = have.data---------------------------------------------------------------------------------
# library(CID)
# library(InstaPrism)
# library(data.table)
# library(igraph)
# library(ggplot2)
# 
# cohorts <- c(TCGA = "TCGA", Kunz.et.al_2019 = "Kunz et al. 2019", Badal.et.al_2017 = "Badal et al. 2017")
# counts <- readRDS(file.path(data.dir, "bulk_counts.rds"))
# sapply(counts, dim)
# 
# ## single-cell reference: drop the "Undetermined" state and renormalize
# ref <- suppressWarnings(readRDS(file.path(data.dir, "instaprism_reference_biermann2022.rds")))
# keep <- colnames(ref@phi.cs) != "Undetermined"
# ref@phi.cs <- sweep(ref@phi.cs[, keep], 2, colSums(ref@phi.cs[, keep]), "/")
# ref@map <- lapply(ref@map, setdiff, "Undetermined")
# names(ref@map)
# 
# ## % of reference cells expressing each gene, per cell type
# pct <- readRDS(file.path(data.dir, "pct_expressed_biermann2022.rds"))$ct
# round(pct[c("MLANA", "CD3E", "COL1A1"), ], 1)

## ----build-ref, eval = FALSE--------------------------------------------------------------------------------
# library(Seurat)
# seu <- readRDS("seu.rpca_integrated.RDS")
# seu <- subset(seu, !(cell_type_main %in% c("CNS cells", "Low-quality cells")) & cell_type_fine != "Contamination")
# cyc <- seu$cell_type_fine == "Cycling cells"
# seu$cell_type_fine[cyc & seu$cell_type_main == "T/NK cells"] <- "Cycling T-cells"
# seu$cell_type_fine[cyc & seu$cell_type_main == "Myeloid cells"] <- "Cycling myeloid cells"
# sc.exp <- GetAssayData(seu, layer = "counts"); sc.exp <- sc.exp[rowSums(sc.exp > 0) > 20, ]
# ref <- refPrepare(sc_Expr = sc.exp, cell.type.labels = seu$cell_type_main, cell.state.labels = seu$cell_type_fine)
# pct <- list(ct = pct_expressed_seurat(seu, "cell_type_main"), cs = pct_expressed_seurat(seu, "cell_type_fine"))

## ----deconvolve, eval = have.data---------------------------------------------------------------------------
# if (requireNamespace("pbapply", quietly = TRUE)) pbapply::pboptions(type = "none")   # no progress bars
# inputs <- lapply(setNames(names(cohorts), names(cohorts)), function(co) {
#   net <- read.delim(file.path(data.dir, sprintf("megena_network.%s.txt", co)))
#   nl <- lognormalize_cpm(counts[[co]], prior.count = 2)
#   ip <- InstaPrism(bulk_Expr = nl$cpm.norm, refPhi_cs = ref, n.core = 2, verbose = FALSE)
#   Z <- get_Z_array(ip, n.core = 2, resolution = "ct")           # samples x genes x cell types
#   W <- mrna_fractions(Z, scale = "cpm")                          # amount of each cell type
#   g <- intersect(intersect(union(net$row, net$col), rownames(nl$cpm.lognorm)), dimnames(Z)[[2]])
#   list(bulk.lognorm = nl$cpm.lognorm[g, ], Zarr = Z[, g, , drop = FALSE], W.cpm = W, net = net)
# })
# sapply(inputs, function(x) c(samples = dim(x$Zarr)[1], network.genes = dim(x$Zarr)[2], bulk.edges = nrow(x$net)))
# round(colMeans(inputs$TCGA$W.cpm), 3)                            # mean amount per cell type, TCGA

## ----helpers, eval = have.data------------------------------------------------------------------------------
# center <- function(m) sweep(m, 2, colMeans(m))
# 
# ## per-gene contributions: samples x genes x cell types arrays
# gene_contributions <- function(x) {
#   Z <- x$Zarr; smp <- dimnames(Z)[[1]]; genes <- dimnames(Z)[[2]]; cts <- dimnames(Z)[[3]]
#   size <- rowSums(x$W.cpm[smp, , drop = FALSE]); W <- x$W.cpm[smp, cts, drop = FALSE]
#   A <- E <- S <- array(NA_real_, dim(Z), dimnames(Z)); B <- x$bulk.lognorm[genes, smp, drop = FALSE]
#   for (j in seq_along(genes)) {
#     p <- lmdi2_contrib(B[j, ], Z[, j, ], W, size = size)
#     A[, j, ] <- center(p$abund); E[, j, ] <- center(p$expr); S[, j, ] <- center(p$size)
#   }
#   list(A = A, E = E, S = S, B = B, celltypes = cts)
# }
# 
# ## studentized covariance statistic of two contributions
# stud <- function(x, y) { n <- nrow(x); s <- colSums(x * y); s / sqrt(pmax(colSums(x^2 * y^2) - s^2 / n, 1e-300)) }
# 
# ## all cell type x cell type entries of the gene pairs (g1[i], g2[i])
# edge_entries <- function(P, g1, g2, pct) {
#   n <- dim(P$A)[1]; i1 <- match(g1, dimnames(P$A)[[2]]); i2 <- match(g2, dimnames(P$A)[[2]])
#   bc <- center(t(P$B)); norm <- sqrt(colSums(bc[, i1]^2) * colSums(bc[, i2]^2)) / (n - 1)
#   bulk.cor <- colSums(bc[, i1] * bc[, i2]) / (n - 1) / norm
#   cv <- function(a, b) colSums(a * b) / (n - 1)
#   pk <- function(g, k) { v <- pct[cbind(match(g, rownames(pct)), match(k, colnames(pct)))]; v[is.na(v)] <- 0; v }
#   rbindlist(lapply(P$celltypes, function(k) rbindlist(lapply(P$celltypes, function(l) {
#     A1 <- P$A[, i1, k]; E1 <- P$E[, i1, k]; A2 <- P$A[, i2, l]; E2 <- P$E[, i2, l]
#     C1 <- A1 + E1 + P$S[, i1, k]; C2 <- A2 + E2 + P$S[, i2, l]
#     data.table(pair = seq_along(g1), gene.1 = g1, gene.2 = g2, celltype.1 = k, celltype.2 = l, bulk.cor = bulk.cor,
#                cor.total = cv(C1, C2) / norm, cor.abund = cv(A1, A2) / norm, cor.expr = cv(E1, E2) / norm,
#                z.total = stud(C1, C2), z.abund = stud(A1, A2), z.expr = stud(E1, E2),
#                pct.expressed.1 = pk(g1, k), pct.expressed.2 = pk(g2, l))
#   }))))
# }

## ----cid, eval = have.data----------------------------------------------------------------------------------
# cid <- lapply(inputs, function(x) {
#   P <- gene_contributions(x)
#   net <- x$net[x$net$row %in% dimnames(P$A)[[2]] & x$net$col %in% dimnames(P$A)[[2]], ]
#   D <- edge_entries(P, net$row, net$col, pct)
#   for (b in c("total", "abund", "expr"))
#     D[, paste0("adj.p.", b) := p.adjust(2 * pnorm(-abs(get(paste0("z.", b)))), "BH"), by = .(celltype.1, celltype.2)]
#   D
# })
# sapply(cid, function(D) c(edges = uniqueN(D$pair), entries = nrow(D)))

## ----check, eval = have.data--------------------------------------------------------------------------------
# x <- inputs$TCGA; e <- cid$TCGA[pair == 1]; g1 <- e$gene.1[1]; g2 <- e$gene.2[1]
# ref.pair <- as.data.table(cid_pair_components(g1, g2, x$bulk.lognorm[g1, ], x$bulk.lognorm[g2, ],
#                                               x$Zarr[, g1, ], x$Zarr[, g2, ], W = x$W.cpm))
# m <- merge(e, ref.pair, by = c("celltype.1", "celltype.2"))
# c(max.abs.diff.cor.expr = max(abs(m$cor.expr.x - m$cor.expr.y)), max.abs.diff.cor.abund = max(abs(m$cor.abund.x - m$cor.abund.y)))

## ----one-edge, eval = have.data-----------------------------------------------------------------------------
# round(xtabs(cor.total ~ celltype.1 + celltype.2, e), 3)
# c(sum.of.entries = sum(e$cor.total), bulk.correlation = e$bulk.cor[1])

## ----networks, eval = have.data-----------------------------------------------------------------------------
# k <- "Tumor cells"; min.rho <- 0.01; min.pct <- 5
# cid_network <- function(D, block) {
#   d <- D[celltype.1 == k & celltype.2 == k & pct.expressed.1 >= min.pct & pct.expressed.2 >= min.pct &
#          get(paste0("adj.p.", block)) < 0.05 & get(paste0("cor.", block)) >= min.rho]
#   data.frame(row = d$gene.1, col = d$gene.2, weight = d[[paste0("cor.", block)]])
# }
# dominant_network <- function(D) {
#   d <- D[D[, .I[which.max(cor.total)], by = pair]$V1]
#   d <- d[celltype.1 == k & celltype.2 == k & pct.expressed.1 >= min.pct & pct.expressed.2 >= min.pct &
#          cor.total >= 0.5 * bulk.cor & bulk.cor > 0]
#   data.frame(row = d$gene.1, col = d$gene.2, weight = d$cor.total)
# }
# networks <- lapply(setNames(names(cohorts), names(cohorts)), function(co) {
#   bulk <- inputs[[co]]$net[, c("row", "col", "weight")]
#   f <- file.path(data.dir, sprintf("megena_network_tumor_specific.%s.txt", co))
#   n <- list(Bulk = bulk,
#             `Tumor specific` = if (file.exists(f)) read.delim(f)[, 1:3],
#             `CID tumor (total)` = cid_network(cid[[co]], "total"),
#             `CID tumor (co-regulation)` = cid_network(cid[[co]], "expr"),
#             `CID tumor (abundance)` = cid_network(cid[[co]], "abund"),
#             `CID tumor-dominant edges` = dominant_network(cid[[co]]))
#   n[!sapply(n, is.null)]
# })
# sizes <- rbindlist(lapply(names(cohorts), function(co) rbindlist(lapply(names(networks[[co]]), function(n) {
#   e <- networks[[co]][[n]]; data.table(cohort = cohorts[[co]], network = n, edges = nrow(e), genes = length(union(e$row, e$col))) }))))
# dcast(sizes, network ~ cohort, value.var = "edges")

## ----sizes-expected, eval = have.data && have.expected------------------------------------------------------
# expected <- fread(file.path(expected.dir, "network_sizes.csv"))
# m <- merge(sizes, expected, by = c("cohort", "network"), suffixes = c("", ".manuscript"))
# all(m$edges == m$edges.manuscript & m$genes == m$genes.manuscript)   # same networks as in the manuscript

## ----sizes-stored, eval = !have.data && have.expected, echo = FALSE-----------------------------------------
x <- read.csv(file.path(expected.dir, "network_sizes.csv"))
knitr::kable(x[!grepl("calibrated|Bulk weights|tumor-expressed", x$network), ], row.names = FALSE, caption = "Network sizes in the manuscript (stored results).")

## ----depmap, eval = have.data-------------------------------------------------------------------------------
# dep <- fread(file.path(data.dir, "depmap_25Q3_CRISPRGeneEffect_skin.csv.gz"))
# gene.effect <- t(as.matrix(dep[, -1])); colnames(gene.effect) <- dep[[1]]
# rownames(gene.effect) <- sub(" \\(.*$", "", rownames(gene.effect))      # "A1BG (1)" -> "A1BG"
# dim(gene.effect)                                                        # genes x cell lines
# 
# depmap <- rbindlist(lapply(names(cohorts), function(co) {
#   bg <- intersect(V(graph_from_data_frame(networks[[co]]$Bulk, directed = FALSE))$name, rownames(gene.effect))
#   rbindlist(lapply(names(networks[[co]]), function(n) {
#     s <- strength(graph_from_data_frame(networks[[co]][[n]], directed = FALSE))[bg]; s[is.na(s)] <- 0
#     r <- t(apply(gene.effect[bg, ], 2, function(v) {
#       t <- suppressWarnings(cor.test(v, s, method = "spearman", exact = FALSE)); c(rho = unname(t$estimate), p = t$p.value) }))
#     data.table(cohort = cohorts[[co]], network = n, cell.line = rownames(r), rho = r[, "rho"], p = r[, "p"])
#   }))
# }))
# depmap[, fdr := p.adjust(p, "BH"), by = .(cohort, network)]
# depmap.summary <- depmap[, .(median.rho = median(rho), lines.negative.FDR05 = sum(fdr < 0.05 & rho < 0), lines = .N), by = .(cohort, network)]
# dcast(depmap.summary, network ~ cohort, value.var = "median.rho")[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)]

## ----depmap-plot, eval = have.data, fig.height = 5.5, fig.cap = "Spearman correlation between node strength and DepMap gene effect, one point per skin cancer cell line."----
# lev <- c("Bulk", "Tumor specific", "CID tumor (total)", "CID tumor (co-regulation)",
#          "CID tumor (abundance)", "CID tumor-dominant edges")
# depmap[, `:=`(network = factor(network, rev(lev)), cohort = factor(cohort, cohorts))]
# ggplot(depmap, aes(network, rho)) + geom_hline(yintercept = 0, colour = "grey70") +
#   geom_boxplot(outlier.size = 0.4, width = 0.6, fill = "#c9dcf2") + coord_flip() + facet_grid(cohort ~ .) +
#   labs(x = NULL, y = "Spearman correlation of node strength with gene effect") + theme_classic(base_size = 10)

## ----depmap-expected, eval = have.data && have.expected-----------------------------------------------------
# expected <- fread(file.path(expected.dir, "depmap_summary.csv"))
# m <- merge(depmap.summary, expected, by = c("cohort", "network"), suffixes = c("", ".manuscript"))
# max(abs(m$median.rho - m$median.rho.manuscript))                        # difference from the manuscript

## ----depmap-stored, eval = !have.data && have.expected, echo = FALSE----------------------------------------
x <- read.csv(file.path(expected.dir, "depmap_summary.csv")); x <- x[!grepl("calibrated|Bulk weights|tumor-expressed", x$network), ]; x$median.rho <- round(x$median.rho, 3)
knitr::kable(x, row.names = FALSE, caption = "DepMap association in the manuscript (stored results).")

## ----lincs-run, eval = have.lincs---------------------------------------------------------------------------
# read_gene_sets <- function(file) {
#   x <- strsplit(readLines(file), "\t"); x <- x[lengths(x) > 1]
#   setNames(lapply(x, function(v) unique(v[-1][nzchar(v[-1])])), sapply(x, `[`, 1))
# }
# sig <- read_gene_sets(lincs.file)
# sig <- sig[grepl("fc1.2fdr0.05", names(sig)) & lengths(sig) >= 5]
# sig.info <- data.frame(signature = names(sig),
#                        target = gsub("\\.(.*)$", "", gsub("^sh\\.", "", names(sig))),
#                        direction = c(up = "UP", dn = "DN")[gsub("^(.*)fc1.2fdr0.05\\.", "", names(sig))])
# 
# fet <- function(a, b, bg) { a <- intersect(a, bg); b <- intersect(b, bg); x <- length(intersect(a, b))
#   c(overlap = x, p = phyper(x - 1, length(b), length(bg) - length(b), length(a), lower.tail = FALSE)) }
# use <- c("Bulk", "Tumor specific", "CID tumor (total)", "CID tumor (co-regulation)", "CID tumor-dominant edges")
# lincs <- rbindlist(lapply(names(cohorts), function(co) {
#   nets <- networks[[co]][intersect(use, names(networks[[co]]))]
#   bg <- Reduce(union, lapply(nets, function(e) union(e$row, e$col)))
#   rbindlist(lapply(names(nets), function(n) {
#     g <- graph_from_data_frame(nets[[n]], directed = FALSE); src <- intersect(sig.info$target, V(g)$name)
#     nb <- setNames(lapply(ego(g, order = 5, nodes = src), names), src)
#     s <- sig.info[sig.info$target %in% src, ]
#     r <- t(mapply(function(sg, tg) fet(sig[[sg]], nb[[tg]], bg), s$signature, s$target))
#     data.table(cohort = cohorts[[co]], network = n, s, neighborhood = lengths(nb)[s$target], r)[, fdr := p.adjust(p, "BH")]
#   }))
# }))
# lincs.summary <- lincs[, .(signatures = .N, enriched = sum(fdr < 0.05), pct.enriched = round(100 * mean(fdr < 0.05), 1),
#                            median.neighborhood = as.numeric(median(neighborhood))), by = .(cohort, network, direction)]
# dcast(lincs.summary, network + direction ~ cohort, value.var = "pct.enriched")

## ----lincs-plot, eval = have.lincs, fig.height = 5, fig.cap = "Percentage of A375 shRNA signatures enriched in the 5-step neighborhood of the knocked-down gene (FDR < 0.05)."----
# lincs.summary[, `:=`(network = factor(network, rev(lev)), cohort = factor(cohort, cohorts),
#                      direction = factor(direction, c("UP", "DN"), c("Up-regulated", "Down-regulated")))]
# ggplot(lincs.summary, aes(network, pct.enriched)) + geom_col(width = 0.7, fill = "#4a7fb5") + coord_flip() +
#   facet_grid(cohort ~ direction) + labs(x = NULL, y = "% of signatures enriched") + theme_classic(base_size = 10)

## ----lincs-expected, eval = have.lincs && have.expected-----------------------------------------------------
# expected <- fread(file.path(expected.dir, "lincs_summary.csv"))
# m <- merge(lincs.summary[, .(cohort = as.character(cohort), network = as.character(network),
#                              DEG.ID = c("Up-regulated" = "UP", "Down-regulated" = "DN")[as.character(direction)], enriched)],
#            expected, by = c("cohort", "network", "DEG.ID"))
# all(m$enriched == m$n.sig)                                              # same counts as in the manuscript

## ----lincs-stored, eval = !have.lincs && have.expected, echo = FALSE----------------------------------------
x <- read.csv(file.path(expected.dir, "lincs_summary.csv")); x <- x[!grepl("tumor-expressed", x$network), ]
x <- data.frame(cohort = x$cohort, network = x$network, direction = x$DEG.ID, signatures = x$n.sigs, enriched = x$n.sig, pct.enriched = round(100 * x$frac.sig, 1))
knitr::kable(x, row.names = FALSE, caption = "LINCS enrichment in the manuscript (stored results; the signature file was not available when this vignette was built).")

## ----session------------------------------------------------------------------------------------------------
sessionInfo()

