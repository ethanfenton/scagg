# Metacell grid benchmark

The code and results behind the README's
[Why metacells?](../../README.md#why-metacells) results. It asks when metacells grouped by similarity beat pseudobulk and metacells
grouped randomly, across effect sizes, shares of responding cells and ways
the response is spread over genes and cells.

> All numbers come from simulations.

## Methods compared

All three test **donors**, not cells, so cells from one donor never count
as independent replicates.

| Method | What it is |
|---|---|
| **Metacells grouped by similarity** | `scagg.make_metacells_by_size(..., method="similarity")`: cells with similar expression pooled into metacells of 20 cells (10 also run) |
| **Metacells grouped randomly** | `method="random"`: same sizes, cells picked at random. Like the similarity version, it only pools cells from the same donor and cell type |
| **Pseudobulk** | all of a donor's cells summed, then limma-voom |

Both metacell versions use the same donor-level limma-voom test
([`docs/metacell_voom_test.R`](../../docs/metacell_voom_test.R)): for each donor
and gene, take the 90th and 10th percentile of metacell log-CPM, compare
donors between conditions with limma-voom, and combine as
`p = min(1, 2 × min(p_upper, p_lower))`.

- **voom weights for percentiles.** voom needs counts and library sizes,
  but the test gives limma one percentile value per donor. Each
  percentile comes from one metacell (or interpolates two), so it carries
  that metacell's library size. `de_grid.R` then applies voom's own steps:
  fit the mean–variance trend, and weight each value by the trend at its
  fitted log count.
- **Library-size normalisation.** Before log-CPM, each metacell's library
  size is multiplied by its donor's median-of-ratios factor, computed from
  the pseudobulk counts. This is the analogue of TMM in pseudobulk voom.
  Without it, large changes in most cells shift every other gene's CPM. In
  an earlier run with no normalisation, the observed FDR reached about
  50 % when every cell responded with a large change.

## Simulated settings

The simulator is `simulate.py`, the same one as `benchmarks/metacell_power`
plus gene modules. Each dataset has 8 donors (4 control, 4 treated),
150–500 cells per donor, 2,000 genes, three cell sub-states and 10 % of
genes DE.

- **Size of the change in responding cells:** small (1.3–2.7×), medium
  (2–7×) or large (4.5–20×), up or down.
- **Share of treated cells that respond:** 10, 20, 30, 50 or 100 %.
- **Which genes respond in which cells:**
  - *Same genes in every responding cell.* One set of responding cells
    carries every DE gene.
  - *Different genes in different cells, partly tied to cell state.* The
    DE genes form 3 modules, each with its own responding cells. On
    average 70 % of module k's responders are in cell state k.
  - *Different genes in different cells, unrelated to cell state.* 3
    modules, each with responders picked at random from any state.

  In every pattern, each DE gene changes in the stated share of treated
  cells. 100 % is run once, because with every cell responding the
  patterns are the same.
- **Replicates:** 10 datasets per setting, plus a null with no DE. That
  makes 400 datasets.
- **Metric:** genes found is the share of truly changed genes detected at a
  matched 5 % false discovery rate. Genes are ranked by p and cut where the
  true false-discovery proportion first passes 5 %, so every method is
  compared at the same error rate.

## Results

![Every setting](figures/fig_grid.png)

**Where similarity metacells win.** When 20–50 % of cells respond with a
medium or large change, they found about 1.2–5× more true DE genes than
either pseudobulk or randomly grouped metacells. This held in all three
gene patterns. At a medium change with 30 % responding (the README figure):

| Which genes respond | Metacells grouped by similarity | Metacells grouped randomly | Pseudobulk |
|---|---:|---:|---:|
| Same genes in every responding cell | **55 %** | 15 % | 16 % |
| Different genes, partly tied to cell state | **47 %** | 18 % | 17 % |
| Different genes, unrelated to cell state | **36 %** | 18 % | 17 % |

**Randomly grouped metacells match pseudobulk everywhere.** Each random
metacell holds roughly the same share of responders as the whole donor, so
the change is diluted just as in pseudobulk. The gain comes from grouping
similar cells, not from pooling as such.

**Why similarity helps even when the response is unrelated to cell
state.** Similarity grouping does not use the state labels. It compares
cells on their measured expression, which includes the genes the treatment
changed. So responders resemble each other because they responded, and
they end up in the same metacells, which show close to the full change.
The response has to be strong enough to shape the embedding, so the gain
is larger when the response lines up with an existing state (47 % vs
36 % above).

**Where they don't help:**

- *Small changes (1.3–2.7×).* No method finds much unless every cell
  responds, and then pseudobulk leads (43 % vs 38 %).
- *Only 10 % of cells responding.* Every method is weak. With a large
  change, pseudobulk and random metacells do better (10–19 %) than
  similarity metacells (1–10 %).
- *Every cell responding.* Pseudobulk is tied or slightly ahead.

**False positives.** With no true effect, 3.8 % of genes had p < 0.05 with
similarity metacells, 3.7 % with random metacells and 5.1 % with pseudobulk
(target 5 %). Observed FDR at BH 0.05 averaged 3.5–4.0 % across settings.
Settings where a method makes only a handful of calls give noisy values.

Every setting, method and metric (10- and 20-cell metacells, power and FDR
at BH 0.05, null): [`results/summary.md`](results/summary.md).

## Reproduce

```bash
pip install -e ".[dev]" matplotlib scikit-learn tabulate
# R with limma, edgeR and Matrix
export RSCRIPT=/path/to/Rscript
cd benchmarks/metacell_grid
python grid.py --out results --reps 10 --jobs 4   # ~40 min on 4 cores
python figures.py results figures
```

The grid can be split across machines with `--patterns`, for example
`null shared`, `mod_rand` and `mod_state`. Copy the `per_rep` folders into
one `results/per_rep` before running `figures.py`.
`results/metrics_per_rep.csv` holds per-replicate metrics. Gene-level
p-values (`results/per_rep/`) are regenerated by `grid.py` and not
committed.
