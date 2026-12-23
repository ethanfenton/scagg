# DESeq2 on pseudobulk for one benchmark replicate.
# Usage: Rscript de_deseq2.R <workdir>   -> res_deseq2.csv

suppressPackageStartupMessages({
  library(Matrix)
  library(DESeq2)
})

wd <- commandArgs(trailingOnly = TRUE)[1]
genes <- readLines(file.path(wd, "genes.csv"))
m <- as.matrix(readMM(file.path(wd, "pb", "counts.mtx")))
obs <- read.csv(file.path(wd, "pb", "obs.csv"), row.names = 1)
rownames(m) <- genes
colnames(m) <- rownames(obs)
obs$condition <- factor(obs$condition, levels = c("A", "B"))
storage.mode(m) <- "integer"

t0 <- proc.time()[["elapsed"]]
dds <- DESeqDataSetFromMatrix(m, obs, ~ condition)
dds <- DESeq(dds, quiet = TRUE)
r <- results(dds, name = "condition_B_vs_A", independentFiltering = FALSE,
             cooksCutoff = FALSE)
write.csv(data.frame(gene = rownames(r), method = "deseq2_pb",
                     pvalue = r$pvalue, logfc = r$log2FoldChange),
          file.path(wd, "res_deseq2.csv"), row.names = FALSE)
