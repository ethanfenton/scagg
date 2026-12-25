# Donor-level tail test with limma-voom for one grid replicate.
# Usage: Rscript de_grid.R <workdir> <sizes, comma separated>  -> res_grid.csv
#
# hi_<s>.csv / lo_<s>.csv:       genes x donors, per-donor 90th / 10th
#                                percentile of metacell log-CPM
# hilib_<s>.csv / lolib_<s>.csv: genes x donors, (normalised) library size of
#                                the metacell behind each percentile value
# pb_counts.mtx:                 pseudobulk counts, genes x donors
#
# voom needs counts, but the tail test gives limma one percentile value per
# donor. Each percentile comes from one metacell (or interpolates two), so it
# carries that metacell's library size. voom's own steps are then applied:
# fit sqrt(residual SD) against average log2 count with lowess, and weight
# each value by the trend at its fitted log2 count.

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
rd <- function(f) as.matrix(read.csv(file.path(wd, f), header = FALSE))

voom_weights <- function(y, lib) {
  fit <- lmFit(y, design)
  sx <- fit$Amean + mean(log2(lib + 1)) - log2(1e6)
  sy <- sqrt(fit$sigma)
  l <- lowess(sx, sy, f = 0.5)
  f <- approxfun(l, rule = 2, ties = list("ordered", mean))
  fitted_logcount <- fit$coefficients %*% t(design) + log2(lib + 1) - log2(1e6)
  w <- 1 / f(fitted_logcount)^4
  dim(w) <- dim(y)
  w
}

# Genes whose donor summaries do not vary cannot be tested: they get p = 1.
voom_test <- function(y, lib) {
  ok <- apply(y, 1, var) > 1e-8
  res <- data.frame(logFC = rep(0, nrow(y)), P.Value = rep(1, nrow(y)))
  if (sum(ok) > 10) {
    y <- y[ok, , drop = FALSE]
    lib <- lib[ok, , drop = FALSE]
    fit <- eBayes(lmFit(y, design, weights = voom_weights(y, lib)))
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    res$logFC[ok] <- tt$logFC
    res$P.Value[ok] <- tt$P.Value
  }
  res
}

out <- list()
for (s in sizes) {
  th <- voom_test(rd(paste0("hi_", s, ".csv")), rd(paste0("hilib_", s, ".csv")))
  tl <- voom_test(rd(paste0("lo_", s, ".csv")), rd(paste0("lolib_", s, ".csv")))
  out[[s]] <- data.frame(gene = genes, method = paste0("tail_", s),
                         pvalue = pmin(1, 2 * pmin(th$P.Value, tl$P.Value)),
                         logfc = ifelse(th$P.Value <= tl$P.Value, th$logFC, tl$logFC))
}

if (file.exists(file.path(wd, "pb_counts.mtx"))) {
  m <- as.matrix(readMM(file.path(wd, "pb_counts.mtx")))
  dge <- calcNormFactors(DGEList(m))
  tt <- topTable(eBayes(lmFit(voom(dge, design), design)), coef = 2,
                 number = Inf, sort.by = "none")
  out$pb <- data.frame(gene = genes, method = "voom_pb", pvalue = tt$P.Value,
                       logfc = tt$logFC)
}
write.csv(do.call(rbind, out), file.path(wd, "res_grid.csv"), row.names = FALSE)
