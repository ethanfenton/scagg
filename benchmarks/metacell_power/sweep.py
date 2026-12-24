"""
Metacell-size sweep: from single cells to pseudobulk, one simple experiment.

For each simulated dataset, aggregate cells into scagg similarity metacells of
size 1 (single cells), 3, 5, 10, 20, 50, and pseudobulk (all cells of a donor).
At every size run the SAME donor-level test:

    per gene and donor, take the 90th and 10th percentile of unit log-CPM;
    compare donors between conditions with limma-trend (one value per donor);
    p = min(1, 2 * min(p_hi, p_lo)).

At size 1 this is a single-cell test; for pseudobulk the "percentile" of one
unit is the unit itself, so it is plain limma-trend on pseudobulk. The sweep
therefore asks one question: how much should cells be pooled?

Scenarios: a fraction f of treated cells respond (f = 1, 0.5, 0.3, 0.2), plus
a null with no DE. Pseudobulk limma-voom and edgeR QL are run as references,
and a Wilcoxon test that treats single cells as replicates (the common
default) shows what ignoring donors does.

    python sweep.py --out results --reps 10 --jobs 4
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse

import scagg

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from simulate import SimParams, simulate  # noqa: E402
from common import gene_filter, pca_embedding  # noqa: E402

SIZES = [1, 3, 5, 10, 20, 50]           # plus "pb"
Q = 0.9
DE = SimParams(frac_de=0.10, lfc_min=0.8, lfc_max=2.0)
SCENARIOS = {
    "null": replace(DE, frac_de=0.0),
    "f100": DE,
    "f50": replace(DE, resp_frac=0.5),
    "f30": replace(DE, resp_frac=0.3),
    "f20": replace(DE, resp_frac=0.2),
}


def logcpm(X):
    """edgeR-style log2 CPM with prior count 1 scaled by library size."""
    lib = X.sum(1, keepdims=True).astype(float)
    prior = lib / lib.mean()
    return np.log2((X + prior) / (lib + 2 * prior) * 1e6)


def donor_summaries(X, samples, donors):
    y = logcpm(X)
    hi = np.vstack([np.quantile(y[samples == d], Q, axis=0) for d in donors])
    lo = np.vstack([np.quantile(y[samples == d], 1 - Q, axis=0) for d in donors])
    zero = np.vstack([(X[samples == d] == 0).mean(0) for d in donors])
    # coefficient of variation of normalised expression (CPM) within a donor
    cpm = X / X.sum(1, keepdims=True) * 1e6
    cv = np.vstack([cpm[samples == d].std(0) / np.maximum(cpm[samples == d].mean(0), 1e-12)
                    for d in donors])
    return hi, lo, zero, cv


def one_rep(args):
    scen, rep, outdir = args
    seed = zlib.crc32(scen.encode()) % 100_000 * 100 + rep
    counts, obs, genes = simulate(SCENARIOS[scen], seed)
    a = ad.AnnData(X=sparse.csr_matrix(counts), obs=obs.copy())
    a.var_names = genes.index
    a.obsm["X_pca"] = pca_embedding(counts, seed=seed)
    gv = ["cell_type", "sample"]

    pb = scagg.make_pseudobulk(a, gv, meta_vars=["condition"])
    pbX = np.asarray(pb.X.toarray() if sparse.issparse(pb.X) else pb.X)
    keep = gene_filter(pbX, pb.obs)
    donors = pb.obs["sample"].to_numpy()
    cond = pb.obs["condition"].to_numpy()

    work = Path(outdir) / "work" / f"{scen}_rep{rep:02d}"
    work.mkdir(parents=True, exist_ok=True)
    gnames = genes.index.to_numpy()[keep]
    pd.DataFrame({"donor": donors, "condition": cond}).to_csv(work / "donors.csv", index=False)
    spio.mmwrite(str(work / "pb_counts.mtx"), sparse.csr_matrix(pbX[:, keep].T))
    pd.Series(gnames).to_csv(work / "genes.csv", index=False, header=False)

    noise = []
    units_per_donor = {}
    for size in SIZES + ["pb"]:
        if size == 1:
            X, s = counts[:, keep], obs["sample"].to_numpy()
        elif size == "pb":
            X, s = pbX[:, keep], donors
        else:
            m = scagg.make_metacells_by_size(a, gv, size, method="similarity",
                                             meta_vars=["condition"])
            X = np.asarray(m.X.toarray() if sparse.issparse(m.X) else m.X)[:, keep]
            s = m.obs["sample"].to_numpy()
        hi, lo, zero, cv = donor_summaries(X, s, donors)
        np.savetxt(work / f"hi_{size}.csv", hi.T, delimiter=",")
        np.savetxt(work / f"lo_{size}.csv", lo.T, delimiter=",")
        units_per_donor[size] = float(np.median([(s == d).sum() for d in donors]))
        # noise summary on non-DE genes, by expression tertile of the gene
        ok = ~genes["is_de"].to_numpy()[keep]
        mean_count = counts[:, keep].mean(0)
        noise.append(dict(scenario=scen, rep=rep, size=str(size),
                          units_per_donor=units_per_donor[size],
                          zero_frac=float(np.median(zero[:, ok])),
                          within_cv=float(np.median(cv[:, ok])),
                          mean_count_per_cell=float(np.median(mean_count[ok]))))

    r = subprocess.run([os.environ.get("RSCRIPT", "Rscript"), str(HERE / "de_sweep.R"),
                        str(work), ",".join(map(str, SIZES + ["pb"]))],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    res = pd.read_csv(work / "res_sweep.csv")
    # Wilcoxon rank-sum on log-normalised single cells, cells as replicates
    from scipy.stats import mannwhitneyu
    x = np.log1p(counts[:, keep] / counts.sum(1, keepdims=True) * 1e4)
    b = (obs["condition"] == "B").to_numpy()
    _, pw = mannwhitneyu(x[b], x[~b], axis=0)
    res = pd.concat([res, pd.DataFrame({"gene": gnames, "method": "wilcoxon_sc", "pvalue": pw,
                                        "logfc": x[b].mean(0) - x[~b].mean(0)})])
    res = res.merge(genes[["is_de", "lfc"]].rename(columns={"lfc": "true_lfc"}),
                    left_on="gene", right_index=True)
    res.insert(0, "rep", rep)
    res.insert(0, "scenario", scen)
    shutil.rmtree(work)
    return scen, rep, res, pd.DataFrame(noise)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    per = Path(a.out) / "per_rep"
    per.mkdir(parents=True, exist_ok=True)
    tasks = [(s, r, a.out) for r in range(a.reps) for s in a.scenarios
             if not (per / f"{s}_rep{r:02d}_noise.csv").exists()]
    with ProcessPoolExecutor(a.jobs) as ex:
        for f in as_completed([ex.submit(one_rep, t) for t in tasks]):
            scen, rep, res, noise = f.result()
            res.to_csv(per / f"{scen}_rep{rep:02d}_pvalues.csv.gz", index=False)
            noise.to_csv(per / f"{scen}_rep{rep:02d}_noise.csv", index=False)
            print(f"[sweep] {scen} rep {rep} done", flush=True)
    for kind in ("pvalues.csv.gz", "noise.csv"):
        pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""])
                   for f in sorted(per.glob(f"*_{kind}"))]).to_csv(Path(a.out) / kind, index=False)


if __name__ == "__main__":
    main()
