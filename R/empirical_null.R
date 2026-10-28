## Empirical-null recalibration of CID block tests.
##
## With deconvolved inputs, every gene pair in a cell-type entry shares the same estimation error (bulk
## variation is re-allocated across cell types by the same fractions and reference profiles), so the
## studentized statistics of the expression (E) and mixed (M) blocks are shifted and over-dispersed relative
## to N(0, 1) even when no pair interacts. Following Efron (2004), the null distribution is estimated from the
## bulk of the tested pairs themselves, separately for each directed cell-type entry and block, and the
## statistics are re-standardized against it.

.z_from <- function(x, b) {
  zc <- paste0("z.", b)
  if (zc %in% names(x)) return(as.numeric(x[[zc]]))
  pc <- intersect(c(paste0("p.asym.", b), paste0("p.", b)), names(x))[1]
  cc <- paste0("cor.", b)
  if (is.na(pc) || !cc %in% names(x)) return(NULL)
  sign(as.numeric(x[[cc]])) * stats::qnorm(pmax(as.numeric(x[[pc]]), 1e-300) / 2, lower.tail = FALSE)
}

.null_fit <- function(z, method) {
  z <- z[is.finite(z)]
  if (method == "mad") return(c(mu0 = stats::median(z), sd0 = stats::mad(z)))
  ## central matching: median and the interquartile range of the central half
  q <- stats::quantile(z, c(.25, .5, .75), names = FALSE)
  c(mu0 = q[2], sd0 = (q[3] - q[1]) / (2 * stats::qnorm(.75)))
}

#' Empirical-null recalibration of CID block statistics
#'
#' Re-standardizes the studentized statistics of the CID blocks against a null
#' distribution estimated from the tested pairs themselves (Efron 2004), one fit
#' per directed cell-type entry and block. This corrects the shift and
#' over-dispersion that deconvolution error induces in the expression and mixed
#' blocks: with deconvolved inputs every gene pair in an entry inherits the same
#' re-allocation error, so nominal p-values are anti-conservative even though
#' true interactions still rank above the rest.
#'
#' The fit assumes that most tested pairs in an entry do not interact, which is
#' reasonable for the expression and mixed blocks of a ligand-receptor screen.
#' It is not applied to the abundance block by default, because composition
#' makes abundance covariation pervasive by design.
#'
#' @param x data frame of CID results with `celltype.1`, `celltype.2` and, per
#'   block, either `z.<block>` or `p.asym.<block>` (or `p.<block>`) with
#'   `cor.<block>` (from [cid_pair_components()], [cid_lr_workflow()] or a
#'   network table).
#' @param blocks blocks to recalibrate.
#' @param by columns defining the units that get their own null fit.
#' @param method `"central"` (median and central interquartile range, default)
#'   or `"mad"` (median and MAD).
#' @param min.n entries with fewer finite statistics than this use the pooled
#'   fit across all entries.
#' @param inflate.only if `TRUE` (default) the null SD is floored at 1, so the
#'   correction never makes a test more liberal than the nominal one.
#' @param fdr.by optional columns within which BH adjustment is done (default:
#'   across all rows, per block).
#' @param fit.rows optional logical vector: rows used to estimate the nulls (e.g.
#'   entries passing the percent-expressing filter); the fits are applied to all rows.
#' @return `x` with `z.emp.<block>`, `p.emp.<block>` and `adj.p.emp.<block>`
#'   added, and the fitted nulls in `attr(, "null.fit")`.
#' @references Efron B (2004) Large-scale simultaneous hypothesis testing: the
#'   choice of a null hypothesis. J Am Stat Assoc 99:96-104.
#' @export
cid_empirical_null <- function(x, blocks = c("expr", "mixed", "mixed.send", "mixed.recv"),
                               by = c("celltype.1", "celltype.2"), method = c("central", "mad"),
                               min.n = 30, inflate.only = TRUE, fdr.by = NULL, fit.rows = NULL) {
  method <- match.arg(method)
  if (!all(by %in% names(x))) stop("x must contain the 'by' columns: ", paste(by, collapse = ", "))
  cls <- class(x); x <- as.data.frame(x, stringsAsFactors = FALSE)
  key <- do.call(paste, c(lapply(by, function(b) x[[b]]), sep = "\r"))
  fits <- list()
  for (b in blocks) {
    z <- .z_from(x, b); if (is.null(z)) next
    use <- if (is.null(fit.rows)) rep(TRUE, length(z)) else (fit.rows %in% TRUE)
    pool <- .null_fit(z[use], method)
    ze <- rep(NA_real_, length(z))
    for (k in unique(key)) {
      i <- which(key == k); n <- sum(is.finite(z[i]) & use[i])
      f <- if (n >= min.n) .null_fit(z[i][use[i]], method) else pool
      sd0 <- if (inflate.only) max(f[["sd0"]], 1) else f[["sd0"]]
      ze[i] <- (z[i] - f[["mu0"]]) / sd0
      fits[[length(fits) + 1]] <- data.frame(block = b, unit = k, n = n, mu0 = f[["mu0"]], sd0 = f[["sd0"]],
                                             pooled = n < min.n, stringsAsFactors = FALSE)
    }
    p <- 2 * stats::pnorm(-abs(ze))
    adj <- rep(NA_real_, length(p))
    grp <- if (is.null(fdr.by)) rep("all", nrow(x)) else do.call(paste, c(lapply(fdr.by, function(b) x[[b]]), sep = "\r"))
    for (g in unique(grp)) { i <- which(grp == g & is.finite(p)); adj[i] <- stats::p.adjust(p[i], "BH") }
    x[[paste0("z.emp.", b)]] <- ze; x[[paste0("p.emp.", b)]] <- p; x[[paste0("adj.p.emp.", b)]] <- adj
  }
  fit <- do.call(rbind, fits)
  if (!is.null(fit)) {
    u <- do.call(rbind, strsplit(fit$unit, "\r", fixed = TRUE)); colnames(u) <- by
    fit <- cbind(fit["block"], as.data.frame(u, stringsAsFactors = FALSE), fit[c("n", "mu0", "sd0", "pooled")])
  }
  if (inherits(x, "data.frame") && "data.table" %in% cls && requireNamespace("data.table", quietly = TRUE)) x <- data.table::as.data.table(x)
  attr(x, "null.fit") <- fit
  x
}
