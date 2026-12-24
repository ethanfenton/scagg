"""
Data-driven choice of metacell size (cells per metacell).

The check plants a known partial response into the user's own counts and asks
which metacell size recovers it best with a donor-level test:

1. Donors (optionally only those of a control condition) are split at random
   into two pseudo-groups, A and B.
2. In group B a fraction ``response_frac`` of cells are made "responders".
   10 % of genes are made DE (fold change 2.2x to 7.4x) by binomial thinning
   of the real counts only: down genes are thinned in responders, up genes in
   every other cell.  Depth, sparsity, donor effects and cell-state structure
   therefore stay those of the real data.
3. A PCA is recomputed on the planted data, cells are grouped into similarity
   metacells within each donor at every candidate size, and each donor is
   summarised by the 90th and 10th percentile of metacell log-CPM.  Groups
   are compared with a limma-trend style moderated t-test, and the share of
   planted genes found at a matched 5 % false discovery rate is recorded.
4. Steps 1-3 are repeated ``n_reps`` times; the size with the highest mean
   share wins.

In simulations (3 sequencing depths x 3 cell numbers) the size picked this way
reached on average 95 % of the power of the true best size.  The best size
tracks the number of cells per donor more than depth: roughly 10 metacells
per donor.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
from scipy import special, stats

from ._partition import balanced_partition

DEFAULT_SIZES = (3, 5, 8, 10, 15, 20, 30, 50, 80, 120, 200)
_Q = 0.9                 # tail percentile used by the donor-level test
_MIN_UNITS = 5           # need at least this many metacells per donor
_FRAC_DE = 0.10
_LFC = (0.8, 2.0)        # natural-log fold change range of planted genes


# ── statistics ──────────────────────────────────────────────────────────────

def _logcpm(X: np.ndarray) -> np.ndarray:
    lib = X.sum(1, keepdims=True).astype(float)
    lib = np.maximum(lib, 1.0)
    prior = lib / lib.mean()
    return np.log2((X + prior) / (lib + 2 * prior) * 1e6)


def _trigamma_inv(x: float) -> float:
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return float(y)


def _running_mean(x: np.ndarray, y: np.ndarray, frac: float = 0.3) -> np.ndarray:
    """Smooth y against x with a centred running mean over a fraction of points."""
    o = np.argsort(x, kind="stable")
    n = len(x)
    w = max(3, int(frac * n))
    c = np.concatenate([[0.0], np.cumsum(y[o])])
    lo = np.clip(np.arange(n) - w // 2, 0, n - w)
    out = np.empty(n)
    out[o] = (c[lo + w] - c[lo]) / w
    return out


def _moderated_t(y: np.ndarray, group: np.ndarray):
    """Two-group moderated t-test (limma-trend style) on genes x samples.
    Returns two-sided p-values and group B - A differences."""
    g = np.asarray(group, dtype=bool)
    n1, n2 = int((~g).sum()), int(g.sum())
    m1, m2 = y[:, ~g].mean(1), y[:, g].mean(1)
    diff = m2 - m1
    d = n1 + n2 - 2
    s2 = (((y[:, ~g] - m1[:, None]) ** 2).sum(1)
          + ((y[:, g] - m2[:, None]) ** 2).sum(1)) / d
    ok = s2 > 1e-8
    p = np.ones(len(s2))
    if ok.sum() < 10:
        return p, diff
    e = np.log(s2[ok]) - special.digamma(d / 2) + np.log(d / 2)
    trend = _running_mean(y.mean(1)[ok], e)
    evar = np.mean((e - trend) ** 2) * ok.sum() / (ok.sum() - 1) - special.polygamma(1, d / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inv(evar)
        s02 = np.exp(trend + special.digamma(d0 / 2) - np.log(d0 / 2))
        post, df = (d0 * s02 + d * s2[ok]) / (d0 + d), d + d0
    else:
        post, df = np.exp(trend), 1e6
    t = diff[ok] / np.sqrt(post * (1 / n1 + 1 / n2))
    p[ok] = 2 * stats.t.sf(np.abs(t), df)
    return p, diff


def _tail_test(X, unit_donor, donors, is_b):
    y = _logcpm(X)
    hi = np.vstack([np.quantile(y[unit_donor == d], _Q, axis=0) for d in donors]).T
    lo = np.vstack([np.quantile(y[unit_donor == d], 1 - _Q, axis=0) for d in donors]).T
    ph, dh = _moderated_t(hi, is_b)
    pl, dl = _moderated_t(lo, is_b)
    return np.minimum(1, 2 * np.minimum(ph, pl)), np.where(ph <= pl, dh, dl)


def _power_at_fdr(p, hit_truth, n_true, target=0.05) -> float:
    o = np.argsort(p, kind="stable")
    hit = hit_truth[o]
    fdp = np.cumsum(~hit) / np.arange(1, len(p) + 1)
    ok = np.nonzero(fdp <= target)[0]
    return 0.0 if len(ok) == 0 else float(np.cumsum(hit)[ok[-1]] / max(n_true, 1))


# ── embedding ───────────────────────────────────────────────────────────────

def _pca(counts: np.ndarray, n_hvg: int = 1000, n_pcs: int = 20) -> np.ndarray:
    lib = np.maximum(counts.sum(1, keepdims=True), 1)
    x = np.log1p(counts / lib * 1e4)
    mean, var = x.mean(0), x.var(0)
    hvg = np.argsort(-(var / np.maximum(mean, 1e-8)) * (mean > 0.01))[:n_hvg]
    z = x[:, hvg]
    z = np.clip((z - z.mean(0)) / np.maximum(z.std(0), 1e-8), -10, 10)
    # top PCs from the gene x gene covariance (fast when cells >> genes)
    w, v = np.linalg.eigh(z.T @ z)
    k = min(n_pcs, z.shape[1])
    return z @ v[:, ::-1][:, :k]


# ── the check ───────────────────────────────────────────────────────────────

def _plant(counts, cell_donor, donors, rng, response_frac):
    is_b = np.zeros(len(donors), dtype=bool)
    is_b[rng.permutation(len(donors))[: len(donors) // 2]] = True
    cell_b = np.isin(cell_donor, donors[is_b])
    resp = cell_b & (rng.random(len(cell_donor)) < response_frac)
    G = counts.shape[1]
    de = rng.choice(G, max(1, int(round(_FRAC_DE * G))), replace=False)
    sign = np.zeros(G)
    sign[de] = rng.choice([-1, 1], len(de))
    keep_p = np.ones(G)
    keep_p[de] = np.exp(-rng.uniform(*_LFC, len(de)))
    X = counts.copy()
    down, up = de[sign[de] < 0], de[sign[de] > 0]
    if len(down) and resp.any():
        X[np.ix_(resp, down)] = rng.binomial(X[np.ix_(resp, down)], keep_p[down])
    if len(up) and (~resp).any():
        X[np.ix_(~resp, up)] = rng.binomial(X[np.ix_(~resp, up)], keep_p[up])
    return X, is_b, sign


def _metacell_counts(X, cell_donor, donors, emb, size):
    rows, unit_donor = [], []
    for d in donors:
        idx = np.nonzero(cell_donor == d)[0]
        n_mc = len(idx) // size
        labels = balanced_partition(emb[idx], n_mc)
        for k in range(n_mc):
            rows.append(X[idx[labels == k]].sum(0))
            unit_donor.append(d)
    return np.vstack(rows), np.asarray(unit_donor)


def run_size_check(
    counts,
    donor: Sequence,
    *,
    response_frac: float = 0.3,
    sizes: Sequence[int] = DEFAULT_SIZES,
    n_reps: int = 8,
    seed: int = 0,
    min_cpm: float = 5.0,
) -> pd.DataFrame:
    """Planted-response check on one cell population.

    ``counts`` is a cells x genes count matrix (dense or sparse) and ``donor``
    the donor of each cell.  Returns one row per repeat and size with the
    share of planted genes found at 5 % FDR (``power``).
    """
    if not 0 < response_frac <= 1:
        raise ValueError(f"response_frac must be in (0, 1], got {response_frac}")
    donor = np.asarray(donor).astype(str)
    donors, n_per = np.unique(donor, return_counts=True)
    if len(donors) < 4:
        raise ValueError(f"the size check needs at least 4 donors, found {len(donors)}")

    # genes with pseudobulk CPM >= min_cpm in at least half of the donors,
    # chosen before densifying so that only those genes are held in memory
    pb = np.vstack([np.asarray(counts[donor == d].sum(0)).ravel() for d in donors])
    cpm = pb / np.maximum(pb.sum(1, keepdims=True), 1) * 1e6
    genes = np.nonzero((cpm >= min_cpm).sum(0) >= len(donors) // 2)[0]
    if len(genes) < 50:
        raise ValueError("too few expressed genes for the size check")
    counts = counts[:, genes]
    if hasattr(counts, "toarray"):
        counts = counts.toarray()
    counts = np.rint(np.asarray(counts)).astype(np.int64)

    # every donor must give at least _MIN_UNITS metacells
    usable = sorted(int(s) for s in sizes if s >= 2 and n_per.min() // s >= _MIN_UNITS)
    if not usable:
        raise ValueError(
            f"donors are too small for the size check: the smallest has {n_per.min()} "
            f"cells, and every candidate size must leave >= {_MIN_UNITS} metacells "
            "per donor")

    rng = np.random.default_rng(seed)
    rows = []
    for r in range(n_reps):
        X, is_b, sign = _plant(counts, donor, donors, rng, response_frac)
        res = _score_sizes(X, donor, donors, is_b, sign, _pca(X), usable)
        rows.append(res.assign(rep=r))
    return pd.concat(rows, ignore_index=True)[["rep", "cell_size", "metacells_per_donor",
                                               "power"]]


def _score_sizes(X, donor, donors, is_b, sign, emb, sizes) -> pd.DataFrame:
    """Power at 5 % FDR of the donor-level tail test at each size, for one
    planted dataset (deterministic given its inputs)."""
    truth = sign != 0
    n_per = np.array([(donor == d).sum() for d in donors])
    rows = []
    for s in sizes:
        U, ud = _metacell_counts(X, donor, donors, emb, s)
        p, diff = _tail_test(U, ud, donors, is_b)
        hit = truth & (np.sign(diff) == sign)
        rows.append(dict(cell_size=int(s),
                         metacells_per_donor=float(np.median(n_per // s)),
                         power=_power_at_fdr(p, hit, truth.sum())))
    return pd.DataFrame(rows)


def _summarise(res: pd.DataFrame, plateau: float = 0.9) -> dict:
    m = res.groupby("cell_size")["power"].mean()
    best = int(m.idxmax())
    near = m[m >= plateau * m.max()].index
    return dict(best=best, plateau=(int(near.min()), int(near.max())),
                mean_power=m.round(3).to_dict())


def estimate_cell_size(
    adata,
    sample_col: str,
    *,
    group_vars: str | Sequence[str] | None = None,
    response_frac: float = 0.3,
    condition_col: str | None = None,
    control: str | None = None,
    layer: str | None = None,
    sizes: Sequence[int] = DEFAULT_SIZES,
    n_reps: int = 8,
    seed: int = 0,
    counts=None,
) -> dict:
    """Estimate a good number of cells per metacell for this dataset.

    Plants a known partial response into the data (see module docstring)
    and returns the size that recovers it best.

    Parameters
    ----------
    adata:
        AnnData with raw counts in ``X`` or *layer*.
    sample_col:
        obs column with the donor / sample of each cell.
    group_vars:
        Optional obs column(s) defining clusters (e.g. ``"cell_type"``).  The
        check runs separately in each cluster that has at least 4 donors, and
        the recommendation is the median of the per-cluster best sizes.
    response_frac:
        Assumed fraction of a cluster's treated cells that respond (default
        0.3).  Sparser responses favour smaller metacells, broad responses
        larger ones.
    condition_col, control:
        If given, only cells with ``obs[condition_col] == control`` are used,
        so real treatment effects do not count against any size.
    layer:
        Layer with raw counts.  ``None`` = ``adata.X``.
    sizes:
        Candidate cell sizes.  Sizes that leave fewer than 5 metacells in any
        donor are skipped.
    n_reps:
        Number of random splits and plants (default 8).
    seed:
        Random seed.

    Returns
    -------
    dict with ``cell_size`` (recommended), ``per_cluster`` (DataFrame with
    the best size, near-best range and cells per donor for each cluster),
    ``results`` (per-repeat power for every cluster and size) and
    ``response_frac``.
    """
    obs = adata.obs
    if sample_col not in obs:
        raise KeyError(f"sample_col={sample_col!r} not found in adata.obs")
    mask = np.ones(adata.n_obs, dtype=bool)
    if condition_col is not None:
        if control is None:
            raise ValueError("give control together with condition_col")
        mask = (obs[condition_col].astype(str) == str(control)).to_numpy()
        if not mask.any():
            raise ValueError(f"no cells with {condition_col} == {control!r}")
    if counts is None:
        counts = adata.X if layer is None else adata.layers[layer]
    if isinstance(group_vars, str):
        group_vars = [group_vars]
    clusters = [c for c in (group_vars or []) if c != sample_col]

    if clusters:
        keys = obs[clusters].astype(str).agg("|".join, axis=1).to_numpy()
    else:
        keys = np.full(adata.n_obs, "all", dtype=object)

    rows, per = [], []
    for k in pd.unique(keys[mask]):
        idx = np.nonzero(mask & (keys == k))[0]
        donor = obs[sample_col].astype(str).to_numpy()[idx]
        try:
            res = run_size_check(counts[idx], donor, response_frac=response_frac,
                                 sizes=sizes, n_reps=n_reps, seed=seed)
        except ValueError as err:
            print(f"[scagg] size check skipped for {k}: {err}", flush=True)
            continue
        s = _summarise(res)
        per.append(dict(cluster=k, best=s["best"], plateau_min=s["plateau"][0],
                        plateau_max=s["plateau"][1],
                        cells_per_donor=float(np.median(np.unique(donor, return_counts=True)[1]))))
        rows.append(res.assign(cluster=k))
    if not per:
        raise ValueError("the size check could not run on any cluster (see messages above)")

    per = pd.DataFrame(per)
    results = pd.concat(rows, ignore_index=True)
    best = int(np.median(per["best"]))
    cand = np.asarray(sorted(set(results["cell_size"])))
    best = int(cand[np.argmin(np.abs(np.log(cand / best)))])
    print(f"[scagg] size check (response_frac={response_frac}): "
          f"recommended cell_size = {best}", flush=True)
    if len(per) > 1 and per["best"].max() > 2 * per["best"].min():
        print("[scagg] best sizes differ between clusters "
              f"({per['best'].min()}-{per['best'].max()}); consider making metacells "
              "per cluster with its own size (see per_cluster)", flush=True)
    return dict(cell_size=best, per_cluster=per, results=results,
                response_frac=response_frac)
