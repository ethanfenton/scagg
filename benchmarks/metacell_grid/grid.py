"""
Grid benchmark: when do similarity metacells beat pseudobulk and randomly
grouped metacells?

Each simulated dataset (simulate.py: 8 donors, 4 control and 4 treated) is
analysed three ways, all tested at the donor level:

  * metacells grouped by similarity (scagg, method="similarity") + tail test
  * metacells grouped randomly (scagg, method="random") + tail test
  * pseudobulk + limma-voom

Metacells of 10 and 20 cells are built within each donor (one cell type).
Tail test: per gene and donor, the 90th and 10th percentile of metacell
log-CPM, compared between conditions with limma-voom (de_grid.R),
p = min(1, 2 * min(p_upper, p_lower)).

Library sizes are normalised per donor before log-CPM: each metacell's
library size is multiplied by its donor's median-of-ratios factor from the
pseudobulk counts (the analogue of TMM in the pseudobulk voom fit). Without
it, large changes in most cells shift every other gene's CPM and inflate
false discoveries.

Grid: effect size per responding cell (small 1.3-2.7x, medium 2-7x,
large 4.5-20x) x share of treated cells that respond (10, 20, 30, 50, 100 %)
x which genes respond in which cells:

  shared     the same responding cells carry every DE gene
  mod_rand   DE genes in 3 modules, each with its own random responders
  mod_state  3 modules; on average 70 % of module k's responders are in
             cell state k (partly tied to cell state)

plus a null with no DE. In every pattern each DE gene changes in the stated
share of treated cells. 100 % is run for "shared" only (with everyone
responding, the patterns are the same).

    export RSCRIPT=/path/to/Rscript   # R with limma, edgeR, Matrix
    python grid.py --out results --reps 10 --jobs 4
    # split across machines: --patterns null shared | mod_rand | mod_state
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse

import scagg

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parent / "metacell_power"))
from common import gene_filter, pca_embedding
from simulate import SimParams, simulate

Q = 0.9
SIZES = [10, 20]
METHODS = ["similarity", "random"]
EFFECTS = {"small": (0.4, 1.0), "medium": (0.8, 2.0), "large": (1.5, 3.0)}
FRACS = [0.1, 0.2, 0.3, 0.5, 1.0]
PATTERNS = {
    "shared": {},
    "mod_rand": {"n_modules": 3},
    "mod_state": {"n_modules": 3, "module_state_w": 0.7},
}
SCENARIOS = {"null": SimParams(frac_de=0.0)}
for e, (lo, hi) in EFFECTS.items():
    for pat, kw in PATTERNS.items():
        for f in FRACS:
            if f == 1.0 and pat != "shared":
                continue
            SCENARIOS[f"{pat}|{e}|{f}"] = SimParams(
                frac_de=0.10, lfc_min=lo, lfc_max=hi, resp_frac=f, **kw)


def donor_norm_factors(P):
    """Median-of-ratios size factor per donor from pseudobulk counts
    (donors x genes), relative to library size, so it multiplies library
    sizes like edgeR's TMM factors."""
    P = P.astype(float)
    ok = (P > 0).all(0)
    lg = np.log(P[:, ok])
    sf = np.exp(np.median(lg - lg.mean(0), axis=1))
    lib = P.sum(1)
    nf = sf / (lib / np.exp(np.log(lib).mean()))
    return nf / np.exp(np.log(nf).mean())


def logcpm(X, lib):
    """edgeR-style log2 CPM with prior count 1 scaled by library size."""
    lib = lib[:, None]
    prior = lib / lib.mean()
    return np.log2((X + prior) / (lib + 2 * prior) * 1e6)


def percentile_with_lib(y, lib, q):
    """Per-gene percentile of y (units x genes), interpolated as np.quantile,
    and the library size of the unit(s) behind it, interpolated the same way."""
    n = y.shape[0]
    order = np.argsort(y, axis=0, kind="stable")
    h = (n - 1) * q
    i0 = int(np.floor(h))
    i1 = min(i0 + 1, n - 1)
    fr = h - i0
    ys = np.take_along_axis(y, order, 0)
    return ys[i0] * (1 - fr) + ys[i1] * fr, lib[order[i0]] * (1 - fr) + lib[order[i1]] * fr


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
    nf = dict(zip(donors, donor_norm_factors(pbX[:, keep])))

    work = Path(outdir) / "work" / f"{zlib.crc32(scen.encode())}_rep{rep:02d}"
    work.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"donor": donors, "condition": pb.obs["condition"].to_numpy()}).to_csv(
        work / "donors.csv", index=False)
    spio.mmwrite(str(work / "pb_counts.mtx"), sparse.csr_matrix(pbX[:, keep].T))
    pd.Series(genes.index.to_numpy()[keep]).to_csv(work / "genes.csv", index=False,
                                                   header=False)
    units = []
    for method in METHODS:
        for size in SIZES:
            m = scagg.make_metacells_by_size(a, gv, size, method=method,
                                             meta_vars=["condition"])
            X = np.asarray(m.X.toarray() if sparse.issparse(m.X) else m.X)[:, keep]
            s = m.obs["sample"].to_numpy()
            lib = X.sum(1).astype(float) * np.array([nf[d] for d in s])
            y = logcpm(X, lib)
            out = {k: [] for k in ("hi", "lo", "hilib", "lolib")}
            for d in donors:
                v, lv = percentile_with_lib(y[s == d], lib[s == d], Q)
                out["hi"].append(v)
                out["hilib"].append(lv)
                v, lv = percentile_with_lib(y[s == d], lib[s == d], 1 - Q)
                out["lo"].append(v)
                out["lolib"].append(lv)
            unit = f"{method}_{size}"
            for k, v in out.items():
                np.savetxt(work / f"{k}_{unit}.csv", np.vstack(v).T, delimiter=",")
            units.append(unit)

    r = subprocess.run([os.environ.get("RSCRIPT", "Rscript"), str(HERE / "de_grid.R"),
                        str(work), ",".join(units)], capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    res = pd.read_csv(work / "res_grid.csv").merge(
        genes[["is_de", "lfc"]].rename(columns={"lfc": "true_lfc"}),
        left_on="gene", right_index=True)
    res.insert(0, "rep", rep)
    res.insert(0, "scenario", scen)
    shutil.rmtree(work)
    return scen, rep, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--patterns", nargs="+", default=["null", *PATTERNS],
                    help="subset of: null shared mod_rand mod_state")
    a = ap.parse_args()
    per = Path(a.out) / "per_rep"
    per.mkdir(parents=True, exist_ok=True)

    def fn(s, r):
        return per / f"{s.replace('|', '__')}_rep{r:02d}.csv.gz"

    tasks = [(s, r, a.out) for r in range(a.reps) for s in SCENARIOS
             if s.split("|")[0] in a.patterns and not fn(s, r).exists()]
    print(f"[grid] {len(tasks)} datasets", flush=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        for f in as_completed([ex.submit(one_rep, t) for t in tasks]):
            scen, rep, res = f.result()
            res.to_csv(fn(scen, rep), index=False)
            print(f"[grid] {scen} rep {rep} done", flush=True)
    shutil.rmtree(Path(a.out) / "work", ignore_errors=True)


if __name__ == "__main__":
    main()
