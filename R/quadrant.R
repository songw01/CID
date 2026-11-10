## Abundance x co-regulation quadrants per pathway or per pathway x sender -> receiver.
##
## Each ligand-receptor entry carries an abundance (A) and a co-regulation (E)
## effect. Summarizing both per pathway (or per pathway and sender -> receiver)
## places every unit in one of four quadrants:
##   Q1 (+E, +A)  co-regulated and co-abundant
##   Q2 (-E, +A)  anti-regulated, co-abundant
##   Q3 (-E, -A)  anti-regulated, mutually exclusive
##   Q4 (+E, -A)  co-regulated, mutually exclusive

.quad_names <- c(Q1 = "co-regulated, co-abundant", Q2 = "anti-regulated, co-abundant",
                 Q3 = "anti-regulated, exclusive", Q4 = "co-regulated, exclusive")

.quadrant <- function(x, y) ifelse(x >= 0, ifelse(y >= 0, "Q1", "Q4"), ifelse(y >= 0, "Q2", "Q3"))

.quad_entries <- function(x, x.block, y.block, int.table, pct.cutoff, self, exclude.genes) {
  keepc <- intersect(c("group", "pathway", "interaction.name", "gene.1", "gene.2", "celltype.1", "celltype.2",
                       paste0(rep(c("cor.", "z."), 2), rep(c(x.block, y.block), each = 2)), "pct.expressed.1", "pct.expressed.2"), names(x))
  x <- as.data.frame(x, stringsAsFactors = FALSE)[, keepc, drop = FALSE]
  if (!"pathway" %in% names(x)) {
    if (is.null(int.table)) stop("No 'pathway' column; supply int.table (e.g. CellChatDB.human$interaction).")
    x <- cid_lr_table(x, int.table)
  }
  need <- c("gene.1", "gene.2", "celltype.1", "celltype.2", paste0("cor.", c(x.block, y.block)))
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("Input lacks columns: ", paste(miss, collapse = ", "))
  if (!"group" %in% names(x)) x$group <- "all"
  keep <- !is.na(x$pathway) & !is.na(x[[paste0("cor.", x.block)]]) & !is.na(x[[paste0("cor.", y.block)]])
  if (!is.null(pct.cutoff) && all(c("pct.expressed.1", "pct.expressed.2") %in% names(x)))
    keep <- keep & x$pct.expressed.1 >= pct.cutoff & x$pct.expressed.2 >= pct.cutoff
  if (!self) keep <- keep & x$celltype.1 != x$celltype.2
  if (length(exclude.genes)) keep <- keep & !(x$gene.1 %in% exclude.genes | x$gene.2 %in% exclude.genes)
  x <- x[which(keep), , drop = FALSE]
  key <- paste(x$group, x$pathway, x$gene.1, x$gene.2, x$celltype.1, x$celltype.2, sep = "\r")
  x <- x[!duplicated(key), , drop = FALSE]
  x$.gp <- paste(x$gene.1, x$gene.2, sep = "|")
  x$.rx <- x[[paste0("cor.", x.block)]]; x$.ry <- x[[paste0("cor.", y.block)]]
  zx <- paste0("z.", x.block); zy <- paste0("z.", y.block)
  x$.zx <- if (zx %in% names(x)) x[[zx]] else NA_real_
  x$.zy <- if (zy %in% names(x)) x[[zy]] else NA_real_
  x
}

## unit means of selected columns
.unit_means <- function(d, unit, cols) {
  s <- rowsum(as.matrix(d[, cols, drop = FALSE]), unit, reorder = FALSE)
  n <- as.vector(rowsum(rep(1, nrow(d)), unit, reorder = FALSE))
  list(mean = s / n, n = n, unit = rownames(s))
}

## competitive null for pathway means: random sets of k gene pairs (all their entries) from the pool
.competitive <- function(d, pw, cols, B, seed) {
  pool <- d[!duplicated(paste(d$.gp, d$celltype.1, d$celltype.2, sep = "\r")), , drop = FALSE]
  G <- rowsum(as.matrix(pool[, cols, drop = FALSE]), pool$.gp, reorder = FALSE)
  cnt <- as.vector(rowsum(rep(1, nrow(pool)), pool$.gp, reorder = FALSE)); ng <- nrow(G)
  kp <- tapply(d$.gp, d$pathway, function(g) length(unique(g)))
  obs <- .unit_means(d, d$pathway, cols)
  kk <- kp[obs$unit]
  if (!is.null(seed)) set.seed(seed)
  Z <- P <- matrix(NA_real_, length(obs$unit), length(cols), dimnames = list(obs$unit, cols))
  for (k in sort(unique(kk))) {
    idx <- matrix(sample.int(ng, k * B, replace = TRUE), B, k)
    den <- rowSums(matrix(cnt[idx], B, k))
    for (j in seq_along(cols)) {
      nd <- rowSums(matrix(G[idx, j], B, k)) / den; mu <- mean(nd); s <- stats::sd(nd)
      w <- which(kk == k); o <- obs$mean[w, j]
      Z[w, j] <- (o - mu) / s
      P[w, j] <- vapply(o, function(v) (1 + sum(abs(nd - mu) >= abs(v - mu))) / (B + 1), 0)
    }
  }
  list(obs = obs, Z = Z, P = P, k = as.vector(kk))
}

#' Abundance x co-regulation quadrants of ligand-receptor signaling
#'
#' Summarizes, per signaling pathway or per pathway and sender -> receiver,
#' the co-regulation (x) and abundance (y) effects of CID ligand-receptor
#' entries, and places each unit in one of four quadrants: Q1 co-regulated and
#' co-abundant (+E, +A), Q2 anti-regulated but co-abundant (-E, +A), Q3
#' anti-regulated and mutually exclusive (-E, -A), Q4 co-regulated but
#' mutually exclusive (+E, -A).
#'
#' Pathway level: the effect of a pathway is the mean `cor.*` over its entries,
#' tested against a competitive null of `B` random sets of the same number of
#' ligand-receptor gene pairs (with all their sender -> receiver entries),
#' which keeps the dependence between entries of a gene pair. Edge level (one
#' unit per pathway x sender -> receiver): the effect is the mean over the
#' pathway's gene pairs, with a conservative Z, the mean of the entry `z.*`,
#' which assumes fully dependent gene pairs. In both cases the two axes are
#' combined by a chi-square test (2 df) and adjusted by Benjamini-Hochberg
#' within each group; a unit is significant (`sig`) at `q < fdr` with
#' `|Z| >= z.min` on both axes.
#'
#' @param x [cid_meta()] or [cid_lr_table()] output, with `pathway` (or
#'   `int.table`), `cor.*` and `z.*` columns; an optional `group` column
#'   (e.g. responders vs non-responders) is analysed group by group.
#' @param level `"pathway"` or `"edge"` (pathway x sender -> receiver).
#' @param x.block,y.block blocks on the x and y axes (`"expr"` co-regulation,
#'   `"abund"` abundance, or `"mixed"`, `"mixed.send"`, `"mixed.recv"`).
#' @param int.table interaction table with `pathway_name`, used when `x` has
#'   no `pathway` column.
#' @param pct.cutoff minimum percent of reference cells expressing each gene
#'   (`pct.expressed.*` columns); `NULL` to skip.
#' @param self include within-cell type entries (default `FALSE`: their
#'   abundance effect mostly reflects the variance of one cell type).
#' @param exclude.genes genes to drop (e.g. `"CD8B2"`).
#' @param B,seed number of random gene-pair sets and RNG seed (pathway level).
#' @param fdr,z.min significance thresholds.
#' @return data.frame of class `cid_quadrants`: `group`, `pathway` (and
#'   `sender`, `receiver` at edge level), `n.pairs`, `n.entries`, `rho.x`,
#'   `rho.y`, `Z.x`, `Z.y`, `p`, `q`, `quadrant`, `sig`.
#' @seealso [cid_quadrant_diff()], [plot_cid_quadrants()]
#' @export
cid_quadrants <- function(x, level = c("pathway", "edge"), x.block = "expr", y.block = "abund", int.table = NULL,
                          pct.cutoff = 5, self = FALSE, exclude.genes = NULL, B = 2000, seed = 1, fdr = 0.05, z.min = 1.96) {
  level <- match.arg(level)
  d <- .quad_entries(x, x.block, y.block, int.table, pct.cutoff, self, exclude.genes)
  if (!nrow(d)) stop("No entries left after filtering.")
  out <- lapply(split(d, d$group), function(g) {
    if (level == "pathway") {
      cp <- .competitive(g, g$pathway, c(".rx", ".ry"), B, seed)
      np <- tapply(g$.gp, g$pathway, function(v) length(unique(v)))[cp$obs$unit]
      r <- data.frame(group = g$group[1], pathway = cp$obs$unit, n.pairs = as.vector(np), n.entries = cp$obs$n,
                      rho.x = cp$obs$mean[, 1], rho.y = cp$obs$mean[, 2], Z.x = cp$Z[, 1], Z.y = cp$Z[, 2], stringsAsFactors = FALSE)
    } else {
      if (anyNA(g$.zx) || anyNA(g$.zy)) stop("Edge level needs z.", x.block, " and z.", y.block, " columns.")
      u <- paste(g$pathway, g$celltype.1, g$celltype.2, sep = "\r")
      um <- .unit_means(g, u, c(".rx", ".ry", ".zx", ".zy"))
      pr <- do.call(rbind, strsplit(um$unit, "\r", fixed = TRUE))
      np <- tapply(g$.gp, u, function(v) length(unique(v)))[um$unit]
      r <- data.frame(group = g$group[1], pathway = pr[, 1], sender = pr[, 2], receiver = pr[, 3], n.pairs = as.vector(np), n.entries = um$n,
                      rho.x = um$mean[, 1], rho.y = um$mean[, 2], Z.x = um$mean[, 3], Z.y = um$mean[, 4], stringsAsFactors = FALSE)
    }
    r$p <- stats::pchisq(r$Z.x^2 + r$Z.y^2, 2, lower.tail = FALSE)
    r$q <- stats::p.adjust(r$p, "BH")
    r
  })
  out <- do.call(rbind, out); rownames(out) <- NULL
  out$quadrant <- .quadrant(out$rho.x, out$rho.y)
  out$sig <- out$q < fdr & abs(out$Z.x) >= z.min & abs(out$Z.y) >= z.min
  out <- out[order(out$group, out$p), ]
  attr(out, "level") <- level; attr(out, "blocks") <- c(x = x.block, y = y.block); attr(out, "type") <- "groups"
  class(out) <- c("cid_quadrants", "data.frame")
  out
}

#' Differential abundance x co-regulation quadrants between two groups
#'
#' Compares two groups (e.g. non-responders vs responders) on both axes:
#' per unit (pathway, or pathway x sender -> receiver), the mean over its
#' entries of `cor.*` in `alt` minus `ref`. At pathway level the differences are
#' tested against the same competitive null as [cid_quadrants()]. Effects are
#' compared on `cor.*`, not `z.*`, since Z grows with sample size. When
#' per-cohort tables are given in `studies`, the per-cohort differences and
#' the number of cohorts sharing the sign of the combined difference are added
#' (`nsame.x`, `nsame.y`), which is the replication evidence at edge level.
#'
#' @inheritParams cid_quadrants
#' @param groups length-2 character: `c(alt, ref)`; the difference is alt - ref.
#' @param studies optional named list of per-cohort [cid_lr_table()] data.frames
#'   (with the same `group` labels) for per-cohort differences.
#' @return data.frame of class `cid_quadrants` (`type = "diff"`): `d.x`, `d.y`,
#'   pathway level `Z.x`, `Z.y`, `p`, `q`, and with `studies` `nsame.x`,
#'   `nsame.y`, `d.x.by.study`, `d.y.by.study`; plus `quadrant`, `sig`.
#' @export
cid_quadrant_diff <- function(x, groups = c("NR", "RE"), level = c("pathway", "edge"), x.block = "expr", y.block = "abund",
                              int.table = NULL, pct.cutoff = 5, self = FALSE, exclude.genes = NULL, studies = NULL,
                              B = 2000, seed = 1, fdr = 0.05, z.min = 1.96) {
  level <- match.arg(level)
  stopifnot(length(groups) == 2)
  d <- .quad_entries(x, x.block, y.block, int.table, pct.cutoff, self, exclude.genes)
  pair <- function(d) {
    a <- d[d$group == groups[1], ]; b <- d[d$group == groups[2], ]
    ka <- paste(a$pathway, a$gene.1, a$gene.2, a$celltype.1, a$celltype.2, sep = "\r")
    kb <- paste(b$pathway, b$gene.1, b$gene.2, b$celltype.1, b$celltype.2, sep = "\r")
    m <- match(ka, kb); a <- a[!is.na(m), ]; b <- b[m[!is.na(m)], ]
    a$.dx <- a$.rx - b$.rx; a$.dy <- a$.ry - b$.ry; a
  }
  e <- pair(d)
  if (!nrow(e)) stop("No entries shared by groups ", paste(groups, collapse = " and "), ".")
  unit <- if (level == "pathway") e$pathway else paste(e$pathway, e$celltype.1, e$celltype.2, sep = "\r")
  if (level == "pathway") {
    cp <- .competitive(e, e$pathway, c(".dx", ".dy"), B, seed)
    np <- tapply(e$.gp, e$pathway, function(v) length(unique(v)))[cp$obs$unit]
    r <- data.frame(pathway = cp$obs$unit, n.pairs = as.vector(np), n.entries = cp$obs$n, d.x = cp$obs$mean[, 1], d.y = cp$obs$mean[, 2],
                    Z.x = cp$Z[, 1], Z.y = cp$Z[, 2], stringsAsFactors = FALSE)
    r$p <- stats::pchisq(r$Z.x^2 + r$Z.y^2, 2, lower.tail = FALSE); r$q <- stats::p.adjust(r$p, "BH")
    r$unit <- r$pathway
  } else {
    um <- .unit_means(e, unit, c(".dx", ".dy"))
    pr <- do.call(rbind, strsplit(um$unit, "\r", fixed = TRUE))
    np <- tapply(e$.gp, unit, function(v) length(unique(v)))[um$unit]
    r <- data.frame(pathway = pr[, 1], sender = pr[, 2], receiver = pr[, 3], n.pairs = as.vector(np), n.entries = um$n,
                    d.x = um$mean[, 1], d.y = um$mean[, 2], stringsAsFactors = FALSE)
    r$unit <- um$unit
  }
  if (!is.null(studies)) {
    if (is.null(names(studies))) names(studies) <- paste0("study", seq_along(studies))
    keys <- unique(e[, c("pathway", "gene.1", "gene.2", "celltype.1", "celltype.2")])
    kk <- do.call(paste, c(keys, sep = "\r"))
    per <- lapply(studies, function(s) {
      sd_ <- .quad_entries(s, x.block, y.block, int.table, NULL, TRUE, NULL)
      sd_ <- sd_[do.call(paste, c(sd_[, c("pathway", "gene.1", "gene.2", "celltype.1", "celltype.2")], sep = "\r")) %in% kk, ]
      ps <- pair(sd_)
      u <- if (level == "pathway") ps$pathway else paste(ps$pathway, ps$celltype.1, ps$celltype.2, sep = "\r")
      um <- .unit_means(ps, u, c(".dx", ".dy"))
      list(x = stats::setNames(um$mean[, 1], um$unit), y = stats::setNames(um$mean[, 2], um$unit))
    })
    mx <- sapply(per, function(p) p$x[r$unit]); my <- sapply(per, function(p) p$y[r$unit])
    mx <- matrix(mx, nrow(r)); my <- matrix(my, nrow(r))
    r$nsame.x <- rowSums(sign(mx) == sign(r$d.x), na.rm = TRUE); r$nsame.y <- rowSums(sign(my) == sign(r$d.y), na.rm = TRUE)
    r$d.x.by.study <- apply(mx, 1, function(v) paste(sprintf("%.3f", v), collapse = "/"))
    r$d.y.by.study <- apply(my, 1, function(v) paste(sprintf("%.3f", v), collapse = "/"))
  }
  r$unit <- NULL
  r$quadrant <- .quadrant(r$d.x, r$d.y)
  r$sig <- if (level == "pathway") r$q < fdr & abs(r$Z.x) >= z.min & abs(r$Z.y) >= z.min else
    if (!is.null(studies)) r$nsame.x >= ceiling(0.75 * length(studies)) & r$nsame.y >= ceiling(0.75 * length(studies)) else NA
  r <- r[order(if (level == "pathway") r$p else -sqrt(r$d.x^2 + r$d.y^2)), ]
  rownames(r) <- NULL
  attr(r, "level") <- level; attr(r, "blocks") <- c(x = x.block, y = y.block); attr(r, "type") <- "diff"; attr(r, "groups") <- groups
  class(r) <- c("cid_quadrants", "data.frame")
  r
}

#' Plot abundance x co-regulation quadrants
#'
#' @param q output of [cid_quadrants()] or [cid_quadrant_diff()].
#' @param group for [cid_quadrants()] output with several groups, the group to
#'   plot; `NULL` overlays all groups (pathway level: segments join the same
#'   pathway across the first two groups).
#' @param label.n label the top units per quadrant among significant ones.
#' @param highlight optional character vector of units to circle and label
#'   (pathway names, or `"pathway: sender -> receiver"` at edge level).
#' @param k scale of the inverse hyperbolic sine axis transform (axes are
#'   linear within about +-k and logarithmic beyond).
#' @param colours named colours for groups (overlay) or quadrants.
#' @return a ggplot object.
#' @importFrom ggplot2 .data
#' @export
plot_cid_quadrants <- function(q, group = NULL, label.n = 3, highlight = NULL, k = 0.003, colours = NULL) {
  stopifnot(inherits(q, "cid_quadrants"))
  type <- attr(q, "type"); level <- attr(q, "level"); bl <- attr(q, "blocks")
  axlab <- c(expr = "co-regulation", abund = "abundance", mixed = "mixed", mixed.send = "mixed (sender half)", mixed.recv = "mixed (receiver half)")
  d <- as.data.frame(q)
  if (type == "diff") { d$x <- d$d.x; d$y <- d$d.y } else { d$x <- d$rho.x; d$y <- d$rho.y }
  d$label <- if (level == "edge") paste0(d$pathway, ": ", d$sender, " -> ", d$receiver) else d$pathway
  tr <- .asinh_trans(k)
  qcol <- if (is.null(colours)) c(Q1 = "#b35806", Q2 = "#2a78d6", Q3 = "#6b6964", Q4 = "#8a4fc7") else colours
  overlay <- type == "groups" && is.null(group) && length(unique(d$group)) > 1
  if (type == "groups" && !is.null(group)) d <- d[d$group == group, ]
  sig <- if (is.null(d$sig)) rep(FALSE, nrow(d)) else (!is.na(d$sig) & d$sig)
  lab <- d[sig, ]
  lab <- do.call(rbind, lapply(split(lab, if (overlay) paste(lab$group, lab$quadrant) else lab$quadrant), function(z) utils::head(z, label.n)))
  if (is.null(lab)) lab <- d[0, ]
  if (!is.null(highlight)) lab <- unique(rbind(lab, d[d$label %in% highlight, ]))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) + ggplot2::geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3)
  if (overlay) {
    g2 <- unique(d$group)[1:2]
    if (level == "pathway") {
      a <- d[d$group == g2[2], c("pathway", "x", "y")]; b <- d[d$group == g2[1], c("pathway", "x", "y")]
      s <- merge(a, b, by = "pathway", suffixes = c(".from", ".to")); s <- s[s$pathway %in% lab$pathway, ]
      p <- p + ggplot2::geom_segment(data = s, ggplot2::aes(x = .data$x.from, y = .data$y.from, xend = .data$x.to, yend = .data$y.to),
                                     colour = "grey70", linewidth = 0.35, arrow = ggplot2::arrow(length = ggplot2::unit(1.2, "mm"), type = "closed"))
    }
    gcol <- if (is.null(colours)) stats::setNames(c("#b2182b", "#3a9a2e", "#2a78d6", "#6b6964")[seq_along(unique(d$group))], unique(d$group)) else colours
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$group, alpha = sig), size = 1.3) +
      ggplot2::scale_colour_manual(values = gcol, name = NULL) + ggplot2::scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), guide = "none")
  } else {
    qlab <- if (type == "diff") { g <- attr(q, "groups")
      paste0(names(qcol), c(" higher co-reg., higher abund. in ", " lower co-reg., higher abund. in ", " lower co-reg., lower abund. in ", " higher co-reg., lower abund. in "), g[1])
    } else paste(names(qcol), .quad_names[names(qcol)])
    p <- p + ggplot2::geom_point(data = d[!sig, ], colour = "grey85", size = 0.6) +
      ggplot2::geom_point(data = d[sig, ], ggplot2::aes(colour = .data$quadrant), size = 1) +
      ggplot2::scale_colour_manual(values = qcol, breaks = names(qcol), limits = names(qcol), labels = qlab, name = NULL)
  }
  if (!is.null(highlight)) p <- p + ggplot2::geom_point(data = d[d$label %in% highlight, ], shape = 21, fill = NA, colour = "black", size = 2.6, stroke = 0.8)
  if (nrow(lab)) {
    lb <- if (overlay) lab[lab$group == unique(d$group)[1], ] else lab
    p <- p + if (requireNamespace("ggrepel", quietly = TRUE))
      ggrepel::geom_text_repel(data = lb, ggplot2::aes(label = .data$label), size = 2.4, min.segment.length = 0, segment.size = 0.2, max.overlaps = 40, seed = 1)
    else ggplot2::geom_text(data = lb, ggplot2::aes(label = .data$label), size = 2.4, vjust = -0.6)
  }
  pre <- if (type == "diff") paste0("\u0394 ") else ""
  suf <- if (type == "diff") paste0(" (", paste(attr(q, "groups"), collapse = " \u2212 "), ")") else ""
  br <- c(-0.1, -0.01, 0, 0.01, 0.1)
  p + ggplot2::scale_x_continuous(trans = tr, breaks = br) + ggplot2::scale_y_continuous(trans = tr, breaks = br) +
    ggplot2::labs(x = paste0(pre, axlab[[bl[["x"]]]], " \u03c1", suf), y = paste0(pre, axlab[[bl[["y"]]]], " \u03c1", suf),
                  title = paste0(if (level == "pathway") "Pathway level" else "Pathway x sender -> receiver", if (type == "groups" && !is.null(group)) paste0(", ", group) else "")) +
    ggplot2::theme_bw(base_size = 9) + ggplot2::theme(panel.grid = ggplot2::element_blank())
}

.asinh_trans <- function(k) scales::trans_new("asinh", function(x) asinh(x / k), function(y) k * sinh(y))

#' @export
print.cid_quadrants <- function(x, n = 6, ...) {
  lv <- attr(x, "level"); ty <- attr(x, "type")
  if (is.null(lv) || is.null(ty)) { print(as.data.frame(unclass(x), stringsAsFactors = FALSE), ...); return(invisible(x)) }  # subset: attributes dropped
  cat(sprintf("<cid_quadrants: %s level, %s, %d units>\n", lv, if (ty == "diff") paste("difference", paste(attr(x, "groups"), collapse = " - ")) else "per group", nrow(x)))
  if (!is.null(x$sig)) { s <- !is.na(x$sig) & x$sig
    tb <- if (ty == "groups") table(x$group[s], x$quadrant[s]) else table(x$quadrant[s])
    cat("Significant units per quadrant:\n"); print(tb) }
  print(utils::head(as.data.frame(x), n))
  invisible(x)
}
