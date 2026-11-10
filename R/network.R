## Cell type networks per signaling pathway from CID ligand-receptor results.
##
## Three networks, one per block of the two-factor LMDI split:
##   abundance     A block: ligand and receptor co-vary because the amounts of the
##                 sender and receiver cell types co-vary;
##   coregulation  E block: per-cell ligand in the sender co-varies with per-cell
##                 receptor in the receiver (abundance removed);
##   recruitment   receiver half of the mixed block (mixed.recv): per-cell ligand
##                 in the sender co-varies with the abundance of the receiver.

.cid_blocks <- c(abundance = "abund", coregulation = "expr", recruitment = "mixed.recv")

#' Combine CID ligand-receptor results into one table
#'
#' @param x output of [cid_lr_workflow()], its `cid.per.interaction` list, or a
#'   data.frame of [cid_lr_each()] / [cid_pair_components()] rows with an
#'   `interaction.name` column. A `group` column (e.g. responders vs
#'   non-responders, after binding two runs) is kept.
#' @param int.table optional interaction table with `interaction_name` and
#'   `pathway_name` (e.g. `CellChatDB.human$interaction`); adds `pathway` and,
#'   when present, `annotation`.
#' @return data.frame, one row per gene pair x sender x receiver (x group).
#' @export
cid_lr_table <- function(x, int.table = NULL) {
  if (is.list(x) && !is.data.frame(x) && !is.null(x$cid.per.interaction)) x <- x$cid.per.interaction
  if (is.list(x) && !is.data.frame(x)) {
    x <- Map(function(d, nm) { if (!"interaction.name" %in% names(d)) d$interaction.name <- nm; d }, x, names(x))
    cols <- Reduce(intersect, lapply(x, names))
    x <- do.call(rbind, lapply(x, function(d) d[, cols, drop = FALSE]))
  }
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  rownames(x) <- NULL
  if (!"interaction.name" %in% names(x)) x$interaction.name <- paste(x$gene.1, x$gene.2, sep = "_")
  if (!is.null(int.table)) {
    m <- match(x$interaction.name, int.table$interaction_name)
    if (!"pathway_name" %in% names(int.table)) stop("int.table needs a pathway_name column (e.g. CellChatDB.human$interaction).")
    x$pathway <- as.character(int.table$pathway_name[m])
    if ("annotation" %in% names(int.table)) x$annotation <- as.character(int.table$annotation[m])
  }
  x
}

## interaction-level calls for one block: one row per interaction x sender x receiver (x group)
.cid_calls <- function(tab, block, fdr, min.effect, pct.cutoff, subunits) {
  b <- .cid_blocks[[block]]
  if (b == "mixed.recv" && !"cor.mixed.recv" %in% names(tab)) {
    message("No mixed-block halves in the input (CID < 0.1.1 results); using the pooled mixed block for 'recruitment'.")
    b <- "mixed"
  }
  rc <- paste0("cor.", b); pc <- paste0("adj.p.", b)
  if (!all(c(rc, pc) %in% names(tab))) stop("Input lacks ", rc, " / ", pc, "; run cid_lr_workflow(..., method = 'lmdi2', W = ...).")
  ok <- tab[[pc]] < fdr & abs(tab[[rc]]) >= min.effect
  if (!is.null(pct.cutoff) && all(c("pct.expressed.1", "pct.expressed.2") %in% names(tab)))
    ok <- ok & tab$pct.expressed.1 >= pct.cutoff & tab$pct.expressed.2 >= pct.cutoff
  ok[is.na(ok)] <- FALSE
  grp <- if ("group" %in% names(tab)) tab$group else ""
  pw <- if ("pathway" %in% names(tab)) tab$pathway else NA_character_
  key <- paste(grp, tab$interaction.name, tab$celltype.1, tab$celltype.2, sep = "\r")
  d <- data.frame(key = key, group = grp, pathway = pw, interaction.name = tab$interaction.name,
                  from = tab$celltype.1, to = tab$celltype.2, rho = tab[[rc]], ok = ok,
                  gp = paste(tab$gene.1, tab$gene.2, sep = "_"), stringsAsFactors = FALSE)
  agg <- function(v, f) tapply(v, d$key, f)
  called <- if (subunits == "all") agg(d$ok, all) else agg(d$ok, any)
  ## interaction effect: mean over its gene pairs ("all") or the strongest called gene pair ("any")
  rho <- if (subunits == "all") agg(d$rho, mean) else
    tapply(seq_len(nrow(d)), d$key, function(i) { j <- i[d$ok[i]]; if (!length(j)) j <- i; d$rho[j][which.max(abs(d$rho[j]))] })
  first <- !duplicated(d$key)
  out <- d[first, c("key", "group", "pathway", "interaction.name", "from", "to")]
  out$rho <- as.numeric(rho[out$key]); out$called <- as.logical(called[out$key])
  out$gene.pairs <- as.character(tapply(d$gp, d$key, function(v) paste(unique(v), collapse = ";"))[out$key])
  out$block <- block
  out$key <- NULL
  out[out$called, setdiff(names(out), "called"), drop = FALSE]
}

#' Cell type network of one CID block for a signaling pathway
#'
#' Aggregates CID ligand-receptor calls into a directed sender -> receiver cell
#' type network. An interaction is called for a sender -> receiver pair when
#' its gene pairs pass `fdr`, `min.effect` and `pct.cutoff` (all subunit gene
#' pairs with `subunits = "all"`, as in [cid_lr_workflow()]). Each edge sums
#' the called interactions of the pathway.
#'
#' * `"abundance"`: the A block; ligand and receptor co-vary because the
#'   amounts of the two cell types co-vary (shared composition, not signaling).
#' * `"coregulation"`: the E block; per-cell ligand in the sender co-varies with
#'   per-cell receptor in the receiver, with abundance removed.
#' * `"recruitment"`: the receiver half of the mixed block (`mixed.recv`); per-cell
#'   ligand in the sender co-varies with the abundance of the receiver. Results
#'   from CID < 0.1.1 lack the halves, and the pooled mixed block is used instead.
#'
#' @param x [cid_lr_workflow()] output (with `method = "lmdi2"`) or a
#'   [cid_lr_table()] data.frame. With a `group` column, one network per group.
#' @param block `"abundance"`, `"coregulation"` or `"recruitment"`.
#' @param pathway optional pathway name(s) to keep (needs `int.table` or a
#'   `pathway` column).
#' @param interactions optional interaction names to keep.
#' @param int.table interaction table with `pathway_name`, e.g.
#'   `CellChatDB.human$interaction`.
#' @param fdr BH-adjusted p-value cutoff (within gene pair, across K^2 entries).
#' @param min.effect minimum |rho| (normalized covariance).
#' @param pct.cutoff minimum percent of reference cells expressing each gene in
#'   its cell type; `NULL` to skip.
#' @param subunits `"all"` (every ligand-receptor subunit gene pair must be
#'   called) or `"any"`.
#' @param sign keep `"both"` signs, or only `"positive"` / `"negative"` interactions.
#' @param self keep within-cell-type (autocrine) edges.
#' @return object of class `cid_network`: list with `edges` (from, to, group,
#'   `n` interactions, `weight` = sum |rho|, `net` = sum rho, `n.pos`, `n.neg`,
#'   `top` interactions), `nodes` (cell type, out- and in-strength),
#'   `interactions` (interaction-level calls), `block`, `pathway` and `params`.
#' @examples
#' \dontrun{
#' load("CellChatDB.human.rda")  # from the CellChat package
#' res <- cid_lr_workflow(int.table, bulk.lognorm, Z, pct = pct, method = "lmdi2", W = W)
#' net <- cid_network(res, "recruitment", pathway = "CXCL", int.table = CellChatDB.human$interaction)
#' plot_cid_network(net)
#' }
#' @export
cid_network <- function(x, block = c("abundance", "coregulation", "recruitment"),
                        pathway = NULL, interactions = NULL, int.table = NULL,
                        fdr = 0.05, min.effect = 0.01, pct.cutoff = 5,
                        subunits = c("all", "any"), sign = c("both", "positive", "negative"),
                        self = TRUE) {
  block <- match.arg(block); subunits <- match.arg(subunits); sign <- match.arg(sign)
  tab <- if (is.data.frame(x) && "interaction.name" %in% names(x) && (is.null(int.table) || "pathway" %in% names(x))) x else cid_lr_table(x, int.table)
  if (!is.null(pathway)) {
    if (!"pathway" %in% names(tab)) stop("Filtering by pathway needs int.table with pathway_name, or a pathway column.")
    tab <- tab[tab$pathway %in% pathway, , drop = FALSE]
  }
  if (!is.null(interactions)) tab <- tab[tab$interaction.name %in% interactions, , drop = FALSE]
  if (!nrow(tab)) stop("No entries left after filtering by pathway / interactions.")
  cts <- unique(c(as.character(tab$celltype.1), as.character(tab$celltype.2)))
  calls <- .cid_calls(tab, block, fdr, min.effect, pct.cutoff, subunits)
  if (sign == "positive") calls <- calls[calls$rho > 0, , drop = FALSE]
  if (sign == "negative") calls <- calls[calls$rho < 0, , drop = FALSE]
  if (!self) calls <- calls[calls$from != calls$to, , drop = FALSE]
  edges <- .cid_edges(calls)
  groups <- unique(if ("group" %in% names(tab)) tab$group else "")
  nodes <- do.call(rbind, lapply(groups, function(g) {
    e <- edges[edges$group == g, , drop = FALSE]
    data.frame(group = g, celltype = cts,
               out.weight = vapply(cts, function(k) sum(e$weight[e$from == k]), 0),
               in.weight = vapply(cts, function(k) sum(e$weight[e$to == k]), 0),
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  structure(list(edges = edges, nodes = nodes, interactions = calls, block = block,
                 pathway = if (is.null(pathway)) "all" else paste(pathway, collapse = ", "),
                 celltypes = cts,
                 params = list(fdr = fdr, min.effect = min.effect, pct.cutoff = pct.cutoff, subunits = subunits, sign = sign)),
            class = "cid_network")
}

.cid_edges <- function(calls) {
  empty <- data.frame(group = character(), from = character(), to = character(), n = integer(),
                      weight = numeric(), net = numeric(), n.pos = integer(), n.neg = integer(), top = character())
  if (!nrow(calls)) return(empty)
  k <- paste(calls$group, calls$from, calls$to, sep = "\r")
  idx <- split(seq_len(nrow(calls)), k)
  do.call(rbind, lapply(idx, function(i) {
    r <- calls$rho[i]; o <- i[order(-abs(r))]
    data.frame(group = calls$group[i[1]], from = calls$from[i[1]], to = calls$to[i[1]], n = length(i),
               weight = sum(abs(r)), net = sum(r), n.pos = sum(r > 0), n.neg = sum(r < 0),
               top = paste(utils::head(sprintf("%s (%.2f)", calls$interaction.name[o], calls$rho[o]), 3), collapse = "; "),
               stringsAsFactors = FALSE)
  })) -> e
  rownames(e) <- NULL
  e[order(e$group, -e$weight), ]
}

#' Networks of all three CID blocks
#'
#' Convenience wrapper: [cid_network()] for `"abundance"`, `"coregulation"`
#' and `"recruitment"` with the same settings.
#' @inheritParams cid_network
#' @param blocks blocks to build.
#' @param ... passed to [cid_network()].
#' @return list of class `cid_network_list`, named by block.
#' @export
cid_networks <- function(x, blocks = c("abundance", "coregulation", "recruitment"), ...) {
  out <- lapply(blocks, function(b) cid_network(x, b, ...))
  names(out) <- blocks
  structure(out, class = "cid_network_list")
}

#' @export
print.cid_network <- function(x, ...) {
  cat(sprintf("CID %s network | pathway: %s | %d cell types | %d edges, %d interaction calls\n",
              x$block, x$pathway, length(x$celltypes), nrow(x$edges), nrow(x$interactions)))
  if (nrow(x$edges)) print(utils::head(x$edges[, c("group", "from", "to", "n", "weight", "net", "top")], 10), row.names = FALSE)
  invisible(x)
}

#' @export
print.cid_network_list <- function(x, ...) { for (n in x) print(n); invisible(x) }

#' Pathway-level summary of CID networks
#'
#' Counts sender -> receiver edges and their total strength per pathway and
#' block, to choose pathways for [cid_network()].
#' @inheritParams cid_network
#' @param blocks blocks to summarize.
#' @return data.frame: group, pathway, block, `n.edges`, `n.interactions`
#'   (interaction x sender x receiver calls), `weight` (sum |rho|), `net` (sum rho),
#'   and `top.edge`.
#' @export
cid_pathway_summary <- function(x, int.table = NULL, blocks = c("abundance", "coregulation", "recruitment"),
                                fdr = 0.05, min.effect = 0.01, pct.cutoff = 5, subunits = c("all", "any")) {
  subunits <- match.arg(subunits)
  tab <- if (is.data.frame(x) && "pathway" %in% names(x)) x else cid_lr_table(x, int.table)
  if (!"pathway" %in% names(tab)) stop("Needs int.table with pathway_name, or a pathway column.")
  out <- do.call(rbind, lapply(blocks, function(b) {
    cl <- .cid_calls(tab, b, fdr, min.effect, pct.cutoff, subunits)
    if (!nrow(cl)) return(NULL)
    cl$edge <- paste(cl$from, "->", cl$to)
    k <- paste(cl$group, cl$pathway, sep = "\r")
    do.call(rbind, lapply(split(seq_len(nrow(cl)), k), function(i) {
      w <- tapply(abs(cl$rho[i]), cl$edge[i], sum)
      data.frame(group = cl$group[i[1]], pathway = cl$pathway[i[1]], block = b,
                 n.edges = length(unique(cl$edge[i])), n.interactions = length(i),
                 weight = sum(abs(cl$rho[i])), net = sum(cl$rho[i]),
                 top.edge = names(w)[which.max(w)], stringsAsFactors = FALSE)
    }))
  }))
  if (is.null(out)) return(data.frame())
  rownames(out) <- NULL
  out[order(out$block, out$group, -out$weight), ]
}

## combine networks into one edge / node table with block (and group) columns
.cid_net_frames <- function(net) {
  if (inherits(net, "cid_network")) net <- list(net)
  e <- do.call(rbind, lapply(net, function(n) if (nrow(n$edges)) cbind(n$edges, block = n$block) else NULL))
  v <- do.call(rbind, lapply(net, function(n) cbind(n$nodes, block = n$block)))
  cts <- unique(unlist(lapply(net, `[[`, "celltypes")))
  list(edges = e, nodes = v, celltypes = cts, pathway = unique(vapply(net, `[[`, "", "pathway")))
}

.block_label <- c(abundance = "Abundance network", coregulation = "Co-regulatory network", recruitment = "Recruitment network")

#' Plot CID cell type networks
#'
#' Circle plot (default) or sender x receiver heat map of one or more
#' [cid_network()] results. Several networks (a `cid_network_list`, or a list
#' of networks) are drawn as panels by block, and by group when the input had
#' a `group` column.
#'
#' In the circle plot, arrows point from sender (ligand) to receiver
#' (receptor) cell type; width = total |rho| over the pathway's called
#' interactions; colour = sign of the summed rho; loops = within-cell-type
#' (autocrine) edges; node size = in- plus out-strength.
#'
#' @param net a `cid_network`, `cid_network_list` or list of `cid_network`.
#' @param type `"circle"` or `"heatmap"`.
#' @param celltypes optional cell types (and their order) to show; default all
#'   cell types in the input. With `drop = TRUE`, cell types without edges in
#'   any panel are dropped.
#' @param drop drop cell types without edges.
#' @param node.colors optional named colour vector for cell types.
#' @param edge.colors colours for positive and negative edges.
#' @param max.width maximum edge width (mm-ish ggplot linewidth).
#' @param label.size cell type label size.
#' @param curvature edge curvature.
#' @param title plot title; default the pathway.
#' @param wrap wrap cell type labels at this many characters.
#' @param label.radius distance of cell type labels from the centre (circle radius = 1).
#' @param xlim,ylim plot limits of the circle layout; narrow them (with a smaller
#'   `label.radius`) to enlarge the circle in small panels.
#' @return ggplot.
#' @export
plot_cid_network <- function(net, type = c("circle", "heatmap"), celltypes = NULL, drop = TRUE,
                             node.colors = NULL, edge.colors = c(positive = "#b2182b", negative = "#2166ac"),
                             max.width = 2.5, label.size = 3, curvature = 0.25, title = NULL, wrap = 14,
                             label.radius = 1.33, xlim = c(-2.1, 2.1), ylim = c(-1.5, 1.5)) {
  type <- match.arg(type)
  f <- .cid_net_frames(net)
  e <- f$edges; v <- f$nodes
  cts <- if (!is.null(celltypes)) celltypes else f$celltypes
  if (drop && !is.null(e) && nrow(e)) cts <- cts[cts %in% c(e$from, e$to)]
  if (!length(cts)) stop("No edges to plot; relax fdr / min.effect or choose another pathway.")
  if (is.null(title)) title <- paste("Pathway:", paste(f$pathway, collapse = " / "))
  blocks <- unique(v$block)
  panel <- function(d) factor(.block_label[d$block], .block_label[blocks])
  has_group <- any(v$group != "")
  facet <- if (has_group) ggplot2::facet_grid(group ~ panel) else ggplot2::facet_wrap(~ panel, nrow = 1)
  if (!is.null(e) && nrow(e)) {
    e <- e[e$from %in% cts & e$to %in% cts, , drop = FALSE]
    e$panel <- panel(e)
    e$sign <- ifelse(e$net >= 0, "positive", "negative")
  }
  v <- v[v$celltype %in% cts, , drop = FALSE]; v$panel <- panel(v)

  if (type == "heatmap") {
    grid <- expand.grid(from = cts, to = cts, stringsAsFactors = FALSE)
    pan <- unique(v[, c("group", "block", "panel")])
    H <- do.call(rbind, lapply(seq_len(nrow(pan)), function(i) cbind(grid, pan[i, , drop = FALSE], row.names = NULL)))
    if (!is.null(e) && nrow(e)) {
      m <- match(paste(H$group, H$block, H$from, H$to), paste(e$group, e$block, e$from, e$to))
      H$net <- e$net[m]; H$n <- e$n[m]
    } else { H$net <- NA_real_; H$n <- NA_integer_ }
    H$from <- factor(H$from, cts); H$to <- factor(H$to, rev(cts))
    lim <- max(abs(H$net), na.rm = TRUE); if (!is.finite(lim)) lim <- 1
    p <- ggplot2::ggplot(H, ggplot2::aes(from, to)) +
      ggplot2::geom_tile(ggplot2::aes(fill = net), colour = "grey85", linewidth = 0.3) +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(is.na(n), "", n)), size = label.size * 0.8) +
      ggplot2::scale_fill_gradient2(low = edge.colors[["negative"]], mid = "white", high = edge.colors[["positive"]],
                                    limits = c(-lim, lim), na.value = "white", name = "Sum of rho") +
      facet + ggplot2::labs(x = "Sender (ligand)", y = "Receiver (receptor)", title = title,
                            subtitle = "number = called interactions") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
    return(p)
  }

  ## circle layout
  K <- length(cts); ang <- pi / 2 - 2 * pi * (seq_len(K) - 1) / K
  pos <- data.frame(celltype = cts, x = cos(ang), y = sin(ang), ang = ang, stringsAsFactors = FALSE)
  v <- merge(v, pos, by = "celltype"); v$strength <- v$out.weight + v$in.weight
  if (is.null(node.colors)) node.colors <- stats::setNames(grDevices::hcl.colors(K, "Dark 3"), cts)
  lab <- pos; lab$lx <- label.radius * cos(lab$ang); lab$ly <- label.radius * sin(lab$ang)
  lab$label <- vapply(lab$celltype, function(s) paste(strwrap(s, width = wrap), collapse = "\n"), "")
  lab$hjust <- ifelse(abs(cos(lab$ang)) < 0.2, 0.5, ifelse(cos(lab$ang) > 0, 0, 1))
  lab <- merge(unique(v[, c("panel", "group", "celltype")]), lab, by = "celltype")
  p <- ggplot2::ggplot() + ggplot2::coord_equal(xlim = xlim, ylim = ylim, clip = "off")
  wmax <- if (!is.null(e) && nrow(e)) max(e$weight) else 1
  if (!is.null(e) && nrow(e)) {
    ee <- merge(e, stats::setNames(pos[, c("celltype", "x", "y")], c("from", "x0", "y0")), by = "from")
    ee <- merge(ee, stats::setNames(pos[, c("celltype", "x", "y")], c("to", "x1", "y1")), by = "to")
    cr <- ee[ee$from != ee$to, , drop = FALSE]
    if (nrow(cr)) {
      sh <- 0.09; dx <- cr$x1 - cr$x0; dy <- cr$y1 - cr$y0; L <- sqrt(dx^2 + dy^2)
      cr$xs <- cr$x0 + sh * dx / L; cr$ys <- cr$y0 + sh * dy / L
      cr$xe <- cr$x1 - sh * dx / L; cr$ye <- cr$y1 - sh * dy / L
      cr <- cr[order(cr$weight), ]
      p <- p + ggplot2::geom_curve(data = cr, ggplot2::aes(x = xs, y = ys, xend = xe, yend = ye, colour = sign, linewidth = weight),
                                   curvature = curvature, alpha = 0.75, lineend = "round",
                                   arrow = ggplot2::arrow(length = ggplot2::unit(2.2, "mm"), type = "closed"))
    }
    sl <- ee[ee$from == ee$to, , drop = FALSE]
    if (nrow(sl)) {
      th <- seq(0, 2 * pi, length.out = 40); r <- 0.085
      loops <- do.call(rbind, lapply(seq_len(nrow(sl)), function(i) {
        a <- atan2(sl$y0[i], sl$x0[i]); cx <- sl$x0[i] + 1.15 * r * cos(a); cy <- sl$y0[i] + 1.15 * r * sin(a)
        data.frame(sl[rep(i, length(th)), c("panel", "group", "sign", "weight")], lx = cx + r * cos(th), ly = cy + r * sin(th), id = i)
      }))
      p <- p + ggplot2::geom_path(data = loops, ggplot2::aes(lx, ly, group = id, colour = sign, linewidth = weight), alpha = 0.75)
    }
  }
  p + ggplot2::geom_point(data = v, ggplot2::aes(x, y, size = strength, fill = celltype), shape = 21, colour = "grey20", stroke = 0.3) +
    ggplot2::geom_text(data = lab, ggplot2::aes(lx, ly, label = label, hjust = hjust), size = label.size, lineheight = 0.85) +
    ggplot2::scale_colour_manual(values = edge.colors, drop = FALSE, name = "Sum of rho") +
    ggplot2::scale_linewidth(range = c(0.3, max.width), limits = c(0, wmax), name = "Sum of |rho|") +
    ggplot2::scale_size(range = c(1.2, 7), limits = c(0, NA), guide = "none") +
    ggplot2::scale_fill_manual(values = node.colors, guide = "none") +
    facet + ggplot2::labs(title = title) + ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", margin = ggplot2::margin(4, 0, 4, 0)),
                   legend.position = "bottom", plot.margin = ggplot2::margin(8, 30, 8, 30),
                   plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

utils::globalVariables(c("from", "to", "net", "n", "xs", "ys", "xe", "ye", "weight", "lx", "ly", "id",
                         "x", "y", "strength", "celltype", "hjust", "panel", "group", "label"))

#' Combine CID ligand-receptor results across studies
#'
#' Meta-analysis of [cid_lr_table()] results from several cohorts with the
#' same cell types and interactions. For each entry (gene pair x sender x
#' receiver x group) and block, the studentized statistics are combined by
#' Stouffer's method, `Z = sum(z) / sqrt(k)`, with two-sided p-values and BH
#' adjustment across the sender x receiver entries of each gene pair, as in a
#' single run; effect sizes (`cor.*`) and percent expressing are averaged. The
#' result can be passed to [cid_network()] and [cid_pathway_summary()].
#' When every cohort carries empirical-null statistics (`z.emp.*`, the default
#' of [cid_lr_workflow()] from CID 0.1.5), those are combined for that block
#' instead of the theoretical `z.*`; `attr(, "null")` records which was used.
#'
#' @param x named list of [cid_lr_table()] data.frames (one per cohort), or one
#'   data.frame with a column named by `study`.
#' @param study column holding the cohort name when `x` is a data.frame.
#' @param min.studies keep entries present in at least this many cohorts
#'   (default: all).
#' @param by.study add `cor.*.by.study` columns with the effect in each cohort
#'   (`NA` where absent), `/`-separated in the order of `x`.
#' @return data.frame in the [cid_lr_table()] format with `cor.*`, `z.*`,
#'   `p.*`, `adj.p.*`, plus `n.studies` and `nsame.*` (cohorts whose effect has
#'   the sign of `Z`) and `cor.*.by.study` (effects per cohort, `/`-separated).
#' @export
cid_meta <- function(x, study = "cohort", min.studies = NULL, by.study = TRUE) {
  if (is.data.frame(x)) x <- split(x, x[[study]])
  if (is.null(names(x))) names(x) <- paste0("study", seq_along(x))
  K <- length(x)
  blocks <- c("abund", "expr", "mixed", "mixed.send", "mixed.recv")
  blocks <- blocks[vapply(blocks, function(b) all(vapply(x, function(d) all(c(paste0("z.", b), paste0("cor.", b)) %in% names(d)), TRUE)), TRUE)]
  if (!length(blocks)) stop("Inputs need z.* and cor.* columns (cid_lr_workflow(..., method = 'lmdi2')).")
  common <- Reduce(intersect, lapply(x, names))
  keycols <- intersect(c("group", "pathway", "annotation", "interaction.name", "gene.1", "gene.2", "celltype.1", "celltype.2"), common)
  idcols <- setdiff(keycols, c("pathway", "annotation"))
  pcts <- intersect(c("pct.expressed.1", "pct.expressed.2"), common)
  ## align studies on a shared entry index, without stacking the tables
  keys <- lapply(x, function(d) do.call(paste, c(lapply(idcols, function(cc) d[[cc]]), sep = "\r")))
  u <- unique(unlist(keys, use.names = FALSE))
  idx <- lapply(keys, match, table = u); rm(keys)
  nst <- tabulate(unlist(idx, use.names = FALSE), length(u))
  k <- if (is.null(min.studies)) K else min.studies
  keep <- which(nst >= k)
  pos <- match(seq_along(u), keep)   # u index -> output row
  first <- integer(length(keep)); src <- integer(length(keep))
  for (s in rev(seq_len(K))) { r <- pos[idx[[s]]]; ok <- !is.na(r); first[r[ok]] <- which(ok); src[r[ok]] <- s }
  out <- do.call(rbind, lapply(seq_len(K), function(s) { w <- which(src == s); if (!length(w)) return(NULL)
    d <- as.data.frame(x[[s]][first[w], keycols, drop = FALSE]); d$.row <- w; d }))
  out <- out[order(out$.row), keycols, drop = FALSE]
  out$n.studies <- nst[keep]
  acc <- function(col, f = identity) {   # per-study vectors aligned to output rows (NA when absent)
    m <- matrix(NA_real_, length(keep), K)
    for (s in seq_len(K)) { r <- pos[idx[[s]]]; ok <- !is.na(r); m[r[ok], s] <- f(x[[s]][[col]][ok]) }
    m
  }
  emp <- vapply(blocks, function(b) all(vapply(x, function(d) paste0("z.emp.", b) %in% names(d), TRUE)), TRUE)
  for (b in blocks) {
    zm <- acc(paste0(if (emp[[b]]) "z.emp." else "z.", b)); rm_ <- acc(paste0("cor.", b))
    n <- rowSums(!is.na(zm))
    Z <- rowSums(zm, na.rm = TRUE) / sqrt(n)
    out[[paste0("cor.", b)]] <- rowMeans(rm_, na.rm = TRUE)
    out[[paste0("z.", b)]] <- Z
    out[[paste0("p.", b)]] <- 2 * stats::pnorm(-abs(Z))
    out[[paste0("nsame.", b)]] <- rowSums(sign(zm) == sign(Z), na.rm = TRUE)
    if (by.study) out[[paste0("cor.", b, ".by.study")]] <- do.call(paste, c(lapply(seq_len(K), function(s) sprintf("%.3f", rm_[, s])), sep = "/"))
  }
  for (pc in pcts) out[[pc]] <- rowMeans(acc(pc), na.rm = TRUE)
  gk <- do.call(paste, c(lapply(intersect(c("group", "gene.1", "gene.2"), names(out)), function(cc) out[[cc]]), sep = "\r"))
  for (b in blocks) out[[paste0("adj.p.", b)]] <- stats::ave(out[[paste0("p.", b)]], gk, FUN = function(p) stats::p.adjust(p, "BH"))
  rownames(out) <- NULL
  attr(out, "studies") <- names(x)
  attr(out, "null") <- ifelse(emp, "empirical", "theoretical")
  out
}
