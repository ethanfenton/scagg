# Metacells as within-sample pseudoreplicates: a DE benchmark

**Question.** scagg metacells are meant to be used as *pseudoreplicates within a
sample*, paired with a DE model that accounts for the correlation between
units from the same sample: limma-voom + `duplicateCorrelation` with sample as
the block, or `dream` (variancePartition). Does that give valid tests, and does
it beat the alternatives?

**Short answer, from this simulation (8 donors, 4 vs 4):**

1. Metacells do what they are built to do. They cut within-sample variance
   (log2-CPM, median gene) from 0.90 in single cells to 0.48 with ~10-cell
   metacells and 0.22 with ~20-cell metacells, so a larger share of the
   remaining variance is between donors. Averaging always shrinks variance,
   so this alone doesn't show the DE results are better.
2. **Metacells + dream is close to calibrated.** Under the null, 6.1–6.3 % of
   genes had p < 0.05 (target 5 %), versus 52 % for single-cell Wilcoxon and
   48 % for metacells analysed with no sample block.
3. **Metacells + limma `duplicateCorrelation` is not calibrated.** 12.6–14.1 %
   of null genes had p < 0.05, and observed FDR at BH 0.05 was about 46 %. The
   same happens with single cells (11.9 %). The cause is in the method, not in
   the metacells (see *Why duplicateCorrelation is anti-conservative here*).
4. **Pseudobulk is still the reference.** Pseudobulk edgeR QL and limma-voom
   were calibrated (5.1–5.7 %, FDR 4.6–5.3 %) with power of 0.52–0.54.
   Metacells + dream reached power 0.49 with FDR 0.12–0.13, so in this setting
   metacells did not add power over pseudobulk.

## Setup

| | |
|---|---|
| Data | Simulated, one cell type, 8 donors (4 per condition), 150–500 cells per donor, 2,000 genes, ~4,000 UMIs per cell |
| Donor effects | Per-gene donor effect, SD 0.25 on the log scale, varying across genes (log-normal spread 0.5) |
| Within-donor structure | 3 cell states (5 % of genes each), donor-specific state proportions |
| Scenarios | `null`: no DE, 16 replicates. `de`: 10 % of genes DE, \|log FC\| 0.4–1.2, 16 replicates. `null_eqvar`: like `null`, but every gene has the same donor SD, 8 replicates |
| Units | single cells; scagg pseudobulk per donor; scagg `make_metacells_by_size` with 10 or 20 cells, `random` or `similarity` (PCA) |
| Genes tested | Same genes for every method: pseudobulk CPM ≥ 5 in ≥ 4 donors (~1,960 genes) |
| Calls | BH-adjusted p < 0.05; a DE call counts as true only with the right sign |

Methods:

| Units | Method | Accounts for donor? |
|---|---|---|
| single cells | Wilcoxon rank-sum on log-normalised counts | no |
| metacells 10 random | limma-voom, no block | no |
| single cells | limma-trend + `duplicateCorrelation`, block = sample ¹ | yes |
| metacells (4 kinds) | limma-voom + `duplicateCorrelation`, block = sample (iterated twice) | yes |
| metacells 10 (random, similarity) | limma-voom + `duplicateCorrelation` estimated per expression quartile | yes |
| metacells 10 (random, similarity) | `dream`: `~ condition + (1 \| sample)`, voomWithDreamWeights, Satterthwaite df | yes |
| pseudobulk | edgeR quasi-likelihood, DESeq2 (Wald), limma-voom | one value per donor |

¹ voom weights make limma's blocked fit decompose an n × n matrix per gene;
with ~3,000 cells that took over 10 minutes per dataset, so single cells use
unweighted log-CPM (limma-trend).

Software: limma 3.66, edgeR, variancePartition 1.40.2 (R 4.5, conda-forge /
bioconda); DESeq2 1.42 (R 4.3); scagg 0.3.0.

## Results

### 1. Within-sample variance

![variance](results/fig1_variance.png)

| units | units per donor | within-donor var | between-donor var | ICC | dupCor consensus |
|---|---:|---:|---:|---:|---:|
| single cells | 327 | 0.898 | 0.021 | 0.022 | 0.033 |
| metacells 10, random | 32 | 0.477 | 0.096 | 0.200 | 0.235 |
| metacells 20, random | 16 | 0.220 | 0.110 | 0.341 | 0.374 |
| metacells 10, similarity | 32 | 0.572 | 0.091 | 0.171 | 0.214 |
| metacells 20, similarity | 16 | 0.292 | 0.104 | 0.284 | 0.333 |
| pseudobulk | 1 | – | 0.151 | – | – |

Medians over genes, means over the 16 null replicates; log2-CPM.

Most single-cell variance is counting noise, which pooling averages out. Two
details:

- **Similarity metacells keep more within-donor variance than random ones**
  (0.57 vs 0.48 at 10 cells). This is by design: each similarity metacell is
  one cell state, so metacells from one donor differ by state, while random
  metacells all average over the donor's state mix. Similarity metacells
  preserve within-sample heterogeneity; they don't minimise variance.
- The between-donor variance of single cells looks small (0.02) because the
  log of sparse counts compresses everything. On the scale DE methods use,
  it's the ICC that matters: the share of variance shared within a donor. That
  rises from 0.02 to 0.2–0.34 with metacells, and `duplicateCorrelation`'s
  consensus estimate tracks it.

### 2. False positives with no true DE

![null calibration](results/fig2_null_calibration.png)

![null QQ](results/fig3_null_qq.png)

### 3. Power and FDR with known DE

![power and FDR](results/fig4_power_fdr.png)

| method | null: p < 0.05 | null: false hits per dataset (BH 0.05) | DE: power | DE: FDR | equal-donor-var null: p < 0.05 |
|---|---:|---:|---:|---:|---:|
| Wilcoxon, single cells | 0.517 | 911 | 0.961 | 0.813 | 0.506 |
| voom, metacells 10, no block | 0.476 | 806 | 0.954 | 0.795 | 0.469 |
| limma-trend + dupCor, single cells | 0.119 | 92 | 0.636 | 0.467 | 0.098 |
| voom + dupCor, metacells 10 random | 0.128 | 97 | 0.662 | 0.464 | 0.111 |
| voom + dupCor, metacells 20 random | 0.126 | 85 | 0.663 | 0.451 | 0.108 |
| voom + dupCor, metacells 10 similarity | 0.140 | 114 | 0.671 | 0.498 | 0.123 |
| voom + dupCor, metacells 20 similarity | 0.141 | 106 | 0.679 | 0.481 | 0.127 |
| voom + binned dupCor, metacells 10 random | 0.104 | 42 | 0.745 | 0.319 | 0.074 |
| voom + binned dupCor, metacells 10 similarity | 0.122 | 63 | 0.755 | 0.367 | 0.091 |
| **dream, metacells 10 random** | **0.063** | **1.8** | **0.494** | **0.116** | **0.067** |
| **dream, metacells 10 similarity** | **0.061** | **2.2** | **0.491** | **0.129** | **0.064** |
| edgeR QL, pseudobulk | 0.057 | 0 | 0.544 | 0.053 | 0.055 |
| DESeq2, pseudobulk | 0.063 | 3.8 | 0.678 | 0.131 | 0.059 |
| limma-voom, pseudobulk | 0.051 | 0 | 0.524 | 0.046 | 0.052 |

Power only means something where FDR is controlled. The naive and
`duplicateCorrelation` rows look powerful because they call many false genes.

The full table, including p < 0.01 and runtimes, is in
[`results/summary.md`](results/summary.md). Per-replicate metrics are in
[`results/metrics_per_rep.csv`](results/metrics_per_rep.csv).

## Why duplicateCorrelation is anti-conservative here

`duplicateCorrelation` estimates **one** within-sample correlation, a
consensus over all genes, and limma then tests the condition effect with the
residual degrees of freedom of all units (~250 metacells), not of the 8
donors. Two things go wrong when the condition varies only between donors:

1. **The true correlation differs by gene, mostly with expression level.**
   Even when every gene has the same donor-effect SD (`null_eqvar`), the
   metacell ICC rose from 0.04 in the lowest expression quartile to 0.51 in
   the highest (one replicate, 10-cell random metacells), because counting
   noise is smaller for highly expressed genes. The consensus (~0.2) is too
   small for highly expressed genes, so their standard errors are too small.
   Estimating the correlation per expression quartile ("binned dupCor")
   helped (11.1 % → 7.4 % in `null_eqvar`, 12.8 % → 10.4 % in `null`) but
   didn't fix it.
2. **Degrees of freedom.** With the block absorbed into a fixed correlation,
   limma's t-tests have hundreds of df for a contrast that has only 8 donors
   behind it. dream estimates a variance component per gene and uses
   Satterthwaite df, which is why it is close to calibrated on the same
   metacells.

This matches what the dream paper reported for repeated-measures designs
(Hoffman & Roussos, *Bioinformatics* 2021). It is not specific to metacells:
single cells + `duplicateCorrelation` failed the same way.

## What this means for using scagg

- If you use metacells as pseudoreplicates, analyse them with **dream**
  (`~ condition + (1 | sample)`), not limma `duplicateCorrelation`, when the
  condition varies between samples.
- For a plain condition comparison between samples, **pseudobulk** (scagg
  `make_pseudobulk`) with edgeR QL or limma-voom was calibrated and at least
  as powerful in this simulation.
- Where metacells could add something, untested here: within-sample
  contrasts (e.g. two cell states inside each donor, where limma
  `duplicateCorrelation` is on firmer ground because the contrast is within
  the block), designs with few donors but many cells, and analyses that need
  cell-state resolution inside a sample (similarity metacells).

## Limits

- One simulator, one design (4 vs 4 donors, one cell type). Results on real
  data, e.g. a null made by permuting condition labels across donors in a
  public multi-donor dataset, would be a useful check. Public dataset hosts
  were not reachable from the environment this was run in.
- Only 10-cell metacells were run with dream (it takes ~2 min per dataset).
- DESeq2 was run with default settings; its mild anti-conservatism with 4 vs 4
  donors is in line with other benchmarks.

## Reproduce

```bash
pip install -e ".[dev]" matplotlib scikit-learn tabulate
# R: limma, edgeR, variancePartition (>= 1.40) in one R; DESeq2 in any R
export RSCRIPT=/path/to/Rscript            # limma / edgeR / variancePartition
export RSCRIPT_DESEQ2=/path/to/Rscript     # DESeq2 (defaults to RSCRIPT)
cd benchmarks/pseudoreplication
python run_benchmark.py --out results --reps 16 --jobs 4                      # null + de
python run_benchmark.py --out results --reps 8 --scenarios null_eqvar --jobs 4
python analyze.py results
```

The full run took ~2 hours on 4 cores; dream and single-cell
`duplicateCorrelation` take most of it. Replicates are saved as they finish
and a re-run resumes. `results/pvalues.csv.gz` (all gene-level p-values,
~24 MB) is not committed; `analyze.py` needs it, so re-run to regenerate.

| file | role |
|---|---|
| `simulate.py` | multi-donor NB simulator with donor effects, cell states, known DE |
| `run_benchmark.py` | builds units with scagg, runs Wilcoxon, calls the R scripts, variance stats |
| `de_limma.R` | edgeR / limma-voom pseudobulk, `duplicateCorrelation`, dream |
| `de_dupcor_binned.R` | `duplicateCorrelation` per expression bin |
| `de_deseq2.R` | DESeq2 pseudobulk |
| `analyze.py` | metrics, `summary.md`, figures |
