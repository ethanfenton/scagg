# limma tests for one metacell-size sweep replicate.
# Usage: Rscript de_sweep.R <workdir> <sizes, comma separated>  -> res_sweep.csv
# hi_<size>.csv / lo_<size>.csv: genes x donors, per-donor 90th / 10th
# percentile of unit log-CPM (written by sweep.py).

suppressPackageStartupMessages({
  library(Matrix)
  library(limma)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]
sizes <- strsplit(args[2], ",")[[1]]
genes <- readLines(file.path(wd, "genes.csv"))
donors <- read.csv(file.path(wd, "donors.csv"))
design <- model.matrix(~ factor(donors$condition, levels = c("A", "B")))

# Genes whose donor summaries do not vary (e.g. the 10th percentile of single
# cells is zero in every donor) cannot be tested: they get p = 1.
trend <- function(y) {
  ok <- apply(y, 1, var) > 1e-8
  res <- data.frame(logFC = rep(0, nrow(y)), P.Value = rep(1, nrow(y)))
  if (sum(ok) > 10) {
    tt <- topTable(eBayes(lmFit(y[ok, , drop = FALSE], design), trend = TRUE),
                   coef = 2, number = Inf, sort.by = "none")
    res$logFC[ok] <- tt$logFC
    res$P.Value[ok] <- tt$P.Value
  }
  res
}

out <- list()
for (s in sizes) {
  hi <- as.matrix(read.csv(file.path(wd, paste0("hi_", s, ".csv")), header = FALSE))
  lo <- as.matrix(read.csv(file.path(wd, paste0("lo_", s, ".csv")), header = FALSE))
  th <- trend(hi)
  if (s == "pb") {   # one unit per donor: both percentiles equal the value
    p <- th$P.Value; lfc <- th$logFC
  } else {
    tl <- trend(lo)
    p <- pmin(1, 2 * pmin(th$P.Value, tl$P.Value))
    lfc <- ifelse(th$P.Value <= tl$P.Value, th$logFC, tl$logFC)
  }
  out[[s]] <- data.frame(gene = genes, method = paste0("tail_", s), pvalue = p, logfc = lfc)
}

# reference pseudobulk methods on counts
m <- as.matrix(readMM(file.path(wd, "pb_counts.mtx")))
rownames(m) <- genes
dge <- calcNormFactors(DGEList(m))
tt <- topTable(eBayes(lmFit(voom(dge, design), design)), coef = 2, number = Inf,
               sort.by = "none")
out$voom <- data.frame(gene = genes, method = "voom_pb", pvalue = tt$P.Value, logfc = tt$logFC)
q <- topTags(glmQLFTest(glmQLFit(estimateDisp(dge, design), design), coef = 2),
             n = Inf, sort.by = "none")$table
out$edger <- data.frame(gene = genes, method = "edger_pb", pvalue = q$PValue, logfc = q$logFC)

write.csv(do.call(rbind, out), file.path(wd, "res_sweep.csv"), row.names = FALSE)
