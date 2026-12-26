# Donor-level limma-voom test on scagg similarity metacells.
#
# For each donor and gene, the test takes the 90th and the 10th percentile of
# metacell log-CPM (one value per donor each), compares donors between two
# conditions with limma-voom, and keeps the stronger of the two results:
# p = min(1, 2 * min(p_upper, p_lower)). Up-regulation in part of the cells
# shows in the upper percentile, down-regulation in the lower one.
#
# Each metacell gets its own median-of-ratios size factor (as in DESeq2)
# before log-CPM, so responding metacells dominated by a few strongly
# changed genes don't make other genes look low. voom weights come from the
# library size of the metacell(s) behind each percentile value.
#
# Usage:
#   source("metacell_voom_test.R")
#   res <- metacell_voom_test(counts, donor, condition)
#   # counts:    genes x metacells raw counts (e.g. t(mc.X) from scagg, or
#   #            res$obj[["RNA"]]$counts in R); filter out low-count genes first
#   # donor:     donor / sample of each metacell
#   # condition: condition of each metacell (two levels; the first is the reference)

suppressPackageStartupMessages(library(limma))

metacell_voom_test <- function(counts, donor, condition, q = 0.9) {
  counts <- as.matrix(counts)
  donor <- as.character(donor)
  donors <- unique(donor)
  cond <- factor(condition[match(donors, donor)])
  stopifnot(nlevels(cond) == 2)
  design <- model.matrix(~ cond)

  # per-metacell size factor: median ratio to the pooled profile over well-expressed genes
  ref <- rowSums(counts) / sum(counts) * 1e6; g <- ref >= 100
  r <- log((counts[g, , drop = FALSE] + 0.5) / rep(colSums(counts), each = sum(g)) * 1e6) - log(ref[g])
  sf <- exp(apply(r, 2, median)); lib <- colSums(counts) * sf / exp(mean(log(sf)))

  prior <- lib / mean(lib)
  y <- log2(t((t(counts) + prior) / (lib + 2 * prior)) * 1e6)

  # per-donor percentile (as quantile(type = 7)) and its library size
  pct <- function(q) {
    val <- libq <- matrix(NA_real_, nrow(y), length(donors))
    for (j in seq_along(donors)) {
      yd <- y[, donor == donors[j], drop = FALSE]
      ld <- lib[donor == donors[j]]
      n <- ncol(yd)
      o <- t(apply(yd, 1, order))
      if (n == 1) o <- t(o)
      h <- (n - 1) * q
      i0 <- floor(h) + 1
      i1 <- min(i0 + 1, n)
      fr <- h - floor(h)
      g <- seq_len(nrow(yd))
      val[, j] <- yd[cbind(g, o[, i0])] * (1 - fr) + yd[cbind(g, o[, i1])] * fr
      libq[, j] <- ld[o[, i0]] * (1 - fr) + ld[o[, i1]] * fr
    }
    list(y = val, lib = libq)
  }

  # limma-voom on one value per donor: voom's mean-variance trend, with each
  # value's weight taken from its fitted log count
  voom_test <- function(v) {
    res <- data.frame(logFC = rep(0, nrow(v$y)), P.Value = rep(1, nrow(v$y)))
    keep <- apply(v$y, 1, var) > 1e-8
    if (sum(keep) < 10) return(res)
    yk <- v$y[keep, , drop = FALSE]
    lk <- v$lib[keep, , drop = FALSE]
    fit <- lmFit(yk, design)
    sx <- fit$Amean + mean(log2(lk + 1)) - log2(1e6)
    l <- lowess(sx, sqrt(fit$sigma), f = 0.5)
    f <- approxfun(l, rule = 2, ties = list("ordered", mean))
    w <- 1 / f(fit$coefficients %*% t(design) + log2(lk + 1) - log2(1e6))^4
    dim(w) <- dim(yk)
    tt <- topTable(eBayes(lmFit(yk, design, weights = w)), coef = 2,
                   number = Inf, sort.by = "none")
    res$logFC[keep] <- tt$logFC
    res$P.Value[keep] <- tt$P.Value
    res
  }

  hi <- voom_test(pct(q))
  lo <- voom_test(pct(1 - q))
  p <- pmin(1, 2 * pmin(hi$P.Value, lo$P.Value))
  data.frame(gene = rownames(counts),
             logFC = ifelse(hi$P.Value <= lo$P.Value, hi$logFC, lo$logFC),
             P.Value = p, adj.P.Val = p.adjust(p, "BH"),
             tail = ifelse(hi$P.Value <= lo$P.Value, "upper", "lower"))
}
