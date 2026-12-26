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

Many treatments reach only some cells of a cell type. Single cells are too
sparse to see that, and pseudobulk averages responders with non-responders.
Similarity metacells (10–20 similar cells) remove the zeros and keep
responding cells together.

Simulations (4 vs 4 donors, 10 % of genes changing 2–7 fold in responding
cells; share of true DE genes found at 5 % FDR, 20-cell metacells, all tested
with the limma-voom donor test below):

| Treated cells that respond | Similarity metacells | Random metacells | Pseudobulk |
|---|---:|---:|---:|
| 100 % | 87 % | 87 % | **89 %** |
| 50 % | **64 %** | 37 % | 39 % |
| 30 % | **55 %** | 15 % | 16 % |
| 20 % | **34 %** | 7 % | 7 % |
| False positives, no true effect (target 5 %) | 3.8 % | 3.7 % | 5.1 % |

Random metacells do no better than pseudobulk, so the gain comes from
grouping similar cells. It holds whether responding cells share the same
genes or change different ones:

![Similarity vs random metacells vs pseudobulk](benchmarks/metacell_grid/figures/fig_patterns.png)

Use similarity metacells when part of a cell type responds (20–50 % of cells,
~2-fold or larger changes). Use pseudobulk when the whole cell type shifts,
changes are small, or there are 2–3 donors per group. Details:
[`benchmarks/metacell_grid/`](benchmarks/metacell_grid),
[`benchmarks/metacell_power/`](benchmarks/metacell_power).

## How it works

![How scagg builds metacells](docs/scagg_metacells.gif)

Within each sample and cell type, cells are split by balanced recursive
bisection along the embedding's principal axes, then refined so metacells are
tight and equal in size. Deterministic and identical in Python and R
([details](docs/usage.md#random-vs-similarity-grouping)).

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

`optimize_size=True` picks `cell_size` from your data
([how](docs/usage.md#choosing-the-metacell-size-optional)).

**2. Test donors with limma-voom.** For each donor and gene, take the 90th
and 10th percentile of metacell log-CPM, compare donors with limma-voom on
each, and keep the stronger result (p doubled). Each metacell gets its own
median-of-ratios size factor first.
[`docs/metacell_voom_test.R`](docs/metacell_voom_test.R) does it in one call:

```r
source("metacell_voom_test.R")
res <- metacell_voom_test(counts, donor, condition)   # counts: genes x metacells
```

Don't test metacells as independent replicates; compare donors.

More: [full usage guide](docs/usage.md) (log-normalised input, CLI, R
options, API reference, traceability output).

## License

MIT © 2026 Ethan Fenton
