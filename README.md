# scagg

**Pseudobulk and metacell aggregation for single-cell RNA-seq, in Python
(AnnData) and R (Seurat).**

| Strategy | Function | Output |
|---|---|---|
| **Pseudobulk** | `make_pseudobulk` | One profile per sample × cell type |
| **Metacells by size** | `make_metacells_by_size` | Metacells of ~N cells |
| **Metacells by count** | `make_metacells_by_num` | Exactly N metacells per group |

Metacells pool cells either at random or by **similarity** in an embedding
(`method="similarity"`; PCA, Harmony or scVI), always within one sample and
cell type, with sizes balanced to within one cell. Raw counts are summed,
and every cell is traceable to its metacell.

[![CI](https://github.com/ethanfenton/scagg/actions/workflows/ci.yml/badge.svg)](https://github.com/ethanfenton/scagg/actions)
[![PyPI](https://img.shields.io/pypi/v/scagg.svg)](https://pypi.org/project/scagg/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

## Why metacells?

Many treatments reach only some of the cells in a cell type. Single cells
are too sparse to see that well: for a typical gene, 59 % of values are zero.
Pseudobulk removes the zeros but averages the responders together with the
cells that didn't respond. Similarity metacells sit in between. Pooling 10–20
similar cells removes the zeros, and because responding cells resemble each
other, they stay together.

![One gene, three resolutions](benchmarks/metacell_power/figures/fig1_example_gene.png)

In simulations (4 vs 4 donors, 10 % of genes changing 2–7 fold in the
responding cells), similarity metacells found far more of the true DE genes
when only part of the cells responded:

| Treated cells that respond | Metacells grouped by similarity | Metacells grouped randomly | Pseudobulk |
|---|---:|---:|---:|
| 100 % | 87 % | 87 % | **89 %** |
| 50 % | **64 %** | 37 % | 39 % |
| 30 % | **55 %** | 15 % | 16 % |
| 20 % | **34 %** | 7 % | 7 % |
| False positives with no true effect (target 5 %) | 3.8 % | 3.7 % | 5.1 % |

*Share of true DE genes found at a 5 % false discovery rate, 20-cell
metacells, 10 datasets per row. All three methods test donors with
limma-voom (below).*

The gain comes from grouping similar cells, not from pooling as such: random
metacells do no better than pseudobulk. It holds whether every responding
cell changes the same genes or different cells change different genes:

![Similarity vs random metacells vs pseudobulk](benchmarks/metacell_grid/figures/fig_patterns.png)

**When to use what**

- **Response in part of a cell type** (20–50 % of cells, changes of about
  2-fold or more): similarity metacells with the donor-level test below.
- **Whole cell type shifts together**, small changes, only ~10 % of cells
  responding, 2–3 donors per group or fewer than ~80 cells per donor:
  pseudobulk with edgeR or limma-voom.

Details, every setting tested and code:
[`benchmarks/metacell_grid/`](benchmarks/metacell_grid) and
[`benchmarks/metacell_power/`](benchmarks/metacell_power).

## How it works

![How scagg builds metacells](docs/scagg_metacells.gif)

Within each sample and cell type, scagg splits the cells by balanced
recursive bisection along the embedding's principal axes, refines each cut
with a size-constrained 2-means step, and swaps cells between neighbouring
metacells when that makes them tighter. The result is deterministic and the
same in Python and R ([details](docs/usage.md#random-vs-similarity-grouping)).

## Installation

```bash
pip install scagg                                   # Python ≥ 3.10
```

```r
remotes::install_github("ethanfenton/scagg", subdir = "R/scagg")   # needs Seurat
```

```bash
docker run --rm -v $(pwd):/data ghcr.io/ethanfenton/scagg:latest --help
```

## Usage

**1. Build similarity metacells** within each sample and cell type, from raw
counts and a PCA (or Harmony / scVI) embedding:

```python
import scagg
mc = scagg.make_metacells_by_size(
    adata, group_vars=["cell_type", "sample"], cell_size=20,
    method="similarity", use_rep="X_pca", layer="counts",
)
```

```r
res <- make_metacells_by_size(seurat_obj, group_vars = c("cell_type", "sample"),
                              cell_size = 20, method = "similarity", reduction = "pca")
```

`optimize_size=True` picks `cell_size` from your data instead
([how](docs/usage.md#choosing-the-metacell-size-optional)). Larger datasets
often need larger metacells (about 10 cells for ~100 cells per donor, 80 for
~1,000).

**2. Test donors with limma-voom.** For each donor and gene, take the 90th
and 10th percentile of metacell log-CPM, so each donor gives one upper and
one lower value. limma-voom then compares donors between conditions, once on
each, and the stronger result is kept (p doubled). Up-regulation in part of
the cells shows in the upper value, down-regulation in the lower one.
[`docs/metacell_voom_test.R`](docs/metacell_voom_test.R) does all of this,
including per-donor library-size normalisation, in one call:

```r
source("metacell_voom_test.R")
res <- metacell_voom_test(counts, donor, condition)   # counts: genes x metacells
```

Metacells from one donor are not independent replicates, so don't test them
as if they were: compare donors, as above, or use pseudobulk.

More: [full usage guide](docs/usage.md) (log-normalised input, CLI, R
options, API reference, traceability output).

## License

MIT © 2026 Ethan Fenton
