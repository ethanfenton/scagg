# limma / edgeR / dream for one benchmark replicate.
# Usage: Rscript de_limma.R <workdir>
# <workdir>/<units>/counts.mtx (genes x units) and obs.csv, as written by
# run_benchmark.py. Writes res_limma.csv, dupcor.json and timing.json.

suppressPackageStartupMessages({
  library(Matrix)
  library(limma)
  library(edgeR)
  library(variancePartition)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]
genes <- readLines(file.path(wd, "genes.csv"))

read_units <- function(name) {
  m <- as.matrix(readMM(file.path(wd, name, "counts.mtx")))
  obs <- read.csv(file.path(wd, name, "obs.csv"), row.names = 1)
  rownames(m) <- genes
  colnames(m) <- rownames(obs)
  obs$condition <- factor(obs$condition, levels = c("A", "B"))
  obs$sample <- factor(obs$sample)
  list(counts = m, obs = obs)
}

out <- list()
dupcor <- list()
timing <- list()
add <- function(method, tt, coef_col = "logFC") {
  out[[method]] <<- data.frame(gene = rownames(tt), method = method,
                               pvalue = tt$P.Value, logfc = tt[[coef_col]])
}
tic <- function() proc.time()[["elapsed"]]
logf <- file.path(wd, "progress.log")
note <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n", file = logf, append = TRUE)

make_dge <- function(u, tmm = TRUE) {
  dge <- DGEList(u$counts)
  if (tmm) dge <- calcNormFactors(dge)
  dge
}

# voom + duplicateCorrelation, iterated twice as in the limma user guide
voom_dupcor <- function(u, tmm = TRUE) {
  dge <- make_dge(u, tmm)
  design <- model.matrix(~ condition, u$obs)
  v <- voom(dge, design)
  dc <- duplicateCorrelation(v, design, block = u$obs$sample)
  v <- voom(dge, design, block = u$obs$sample, correlation = dc$consensus)
  dc <- duplicateCorrelation(v, design, block = u$obs$sample)
  fit <- lmFit(v, design, block = u$obs$sample, correlation = dc$consensus)
  fit <- eBayes(fit)
  list(tt = topTable(fit, coef = 2, number = Inf, sort.by = "none"),
       cor = dc$consensus)
}

voom_naive <- function(u, tmm = TRUE) {
  dge <- make_dge(u, tmm)
  design <- model.matrix(~ condition, u$obs)
  fit <- eBayes(lmFit(voom(dge, design), design))
  topTable(fit, coef = 2, number = Inf, sort.by = "none")
}

run_dream <- function(u) {
  dge <- make_dge(u)
  form <- ~ condition + (1 | sample)
  bp <- SerialParam()
  v <- voomWithDreamWeights(dge, form, u$obs, BPPARAM = bp, quiet = TRUE)
  fit <- dream(v, form, u$obs, BPPARAM = bp, quiet = TRUE)
  fit <- eBayes(fit)
  topTable(fit, coef = "conditionB", number = Inf, sort.by = "none")
}

# ── pseudobulk ────────────────────────────────────────────────────────────────
note("start")
pb <- read_units("pb")
t0 <- tic()
dge <- make_dge(pb)
design <- model.matrix(~ condition, pb$obs)
dge <- estimateDisp(dge, design)
qfit <- glmQLFit(dge, design)
qtt <- topTags(glmQLFTest(qfit, coef = 2), n = Inf, sort.by = "none")$table
out[["edger_pb"]] <- data.frame(gene = rownames(qtt), method = "edger_pb",
                                pvalue = qtt$PValue, logfc = qtt$logFC)
timing$edger_pb <- tic() - t0
t0 <- tic(); add("voom_pb", voom_naive(pb)); timing$voom_pb <- tic() - t0

# ── single cells + duplicateCorrelation ──────────────────────────────────────
# limma-trend (log-CPM, no voom weights) rather than voom: with per-observation
# weights lmFit's blocked fit needs a separate n x n decomposition per gene,
# which takes well over 10 minutes per dataset at ~3,000 cells. Without
# weights one decomposition serves every gene.
sc <- read_units("sc")
t0 <- tic()
lc <- cpm(DGEList(sc$counts), log = TRUE, prior.count = 1)
design <- model.matrix(~ condition, sc$obs)
dc <- duplicateCorrelation(lc, design, block = sc$obs$sample)
fit <- eBayes(lmFit(lc, design, block = sc$obs$sample, correlation = dc$consensus),
              trend = TRUE)
add("dupcor_sc", topTable(fit, coef = 2, number = Inf, sort.by = "none"))
dupcor$sc <- dc$consensus
timing$dupcor_sc <- tic() - t0
rm(sc); invisible(gc()); note("single cells done")

# ── metacells ─────────────────────────────────────────────────────────────────
for (name in c("mc10_rand", "mc20_rand", "mc10_sim", "mc20_sim")) {
  u <- read_units(name)
  t0 <- tic()
  r <- voom_dupcor(u)
  add(paste0("dupcor_", name), r$tt); dupcor[[name]] <- r$cor
  timing[[paste0("dupcor_", name)]] <- tic() - t0
  note(name, "dupcor done")

  if (name == "mc10_rand") {
    # the mistake to avoid: metacells treated as independent replicates
    add(paste0("naive_", name), voom_naive(u))
  }
  if (name %in% c("mc10_rand", "mc10_sim")) {
    t0 <- tic()
    add(paste0("dream_", name), run_dream(u))
    timing[[paste0("dream_", name)]] <- tic() - t0
  }
}

res <- do.call(rbind, out)
write.csv(res, file.path(wd, "res_limma.csv"), row.names = FALSE)
writeLines(sprintf("{%s}", paste(sprintf('"%s": %.6f', names(dupcor), unlist(dupcor)),
                                  collapse = ", ")), file.path(wd, "dupcor.json"))
writeLines(sprintf("{%s}", paste(sprintf('"%s": %.3f', names(timing), unlist(timing)),
                                  collapse = ", ")), file.path(wd, "timing.json"))
