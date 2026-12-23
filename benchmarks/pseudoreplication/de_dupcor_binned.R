# limma-voom + duplicateCorrelation with the correlation estimated separately
# within expression bins, for one benchmark replicate.
# Usage: Rscript de_dupcor_binned.R <workdir> [n_bins]   -> res_binned.csv
#
# Why: a single consensus correlation is too small for highly expressed genes.
# Their within-sample (counting) noise is small, so donor effects make up a
# larger share of their variance and metacells from one donor are more
# strongly correlated. Estimating the correlation per expression bin keeps the
# fast limma machinery and lets the correlation follow expression level.

suppressPackageStartupMessages({
  library(Matrix)
  library(limma)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]
n_bins <- if (length(args) > 1) as.integer(args[2]) else 4L
genes <- readLines(file.path(wd, "genes.csv"))

dupcor_binned <- function(name) {
  m <- as.matrix(readMM(file.path(wd, name, "counts.mtx")))
  obs <- read.csv(file.path(wd, name, "obs.csv"), row.names = 1)
  rownames(m) <- genes
  obs$condition <- factor(obs$condition, levels = c("A", "B"))
  dge <- calcNormFactors(DGEList(m))
  design <- model.matrix(~ condition, obs)
  block <- obs$sample

  # standard first steps: voom, consensus correlation, voom again with block
  v <- voom(dge, design)
  dc <- duplicateCorrelation(v, design, block = block)
  v <- voom(dge, design, block = block, correlation = dc$consensus)
  # then one correlation per expression bin instead of one for all genes
  ave <- rowMeans(v$E)
  bins <- cut(ave, quantile(ave, seq(0, 1, length.out = n_bins + 1)),
              include.lowest = TRUE, labels = FALSE)
  # start from the usual consensus fit, then refit each bin with its own
  # correlation and copy the per-gene results in
  fit <- lmFit(v, design, block = block, correlation = dc$consensus)
  for (b in seq_len(n_bins)) {
    idx <- which(bins == b)
    vb <- v[idx, ]
    cb <- duplicateCorrelation(vb, design, block = block)$consensus
    fb <- lmFit(vb, design, block = block, correlation = cb)
    for (k in c("coefficients", "stdev.unscaled"))
      fit[[k]][idx, ] <- fb[[k]]
    for (k in c("sigma", "df.residual", "Amean"))
      fit[[k]][idx] <- fb[[k]]
  }
  fit <- eBayes(fit)   # one variance prior shared across bins
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")[genes, ]
  data.frame(gene = genes, method = paste0("dupcor_binned_", name),
             pvalue = tt$P.Value, logfc = tt$logFC)
}

res <- do.call(rbind, lapply(c("mc10_rand", "mc10_sim"), dupcor_binned))
write.csv(res, file.path(wd, "res_binned.csv"), row.names = FALSE)
