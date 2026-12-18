from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
from run_analysis import pairwise_matrices, basic_metrics  # R1-1 reference implementation (shipped alongside)

DROP = {
    "apple": ["Malus xrobusta 5", "Malus xfloribunda 821"],
    "cherry": ["Prunus incisa E621", "Prunus mahaleb SL 64", "Prunus nipponica F1292"],
}
SEED = 20261209


def load_genotypes(species):
    filename = "apple_15SSR_1085_genotypes.csv" if species == "apple" else "cherry_13SSR_383_genotypes.csv"
    path = ROOT / "data" / "genotypes" / filename
    df = pd.read_csv(path, encoding="latin1")
    genotype_names = df.iloc[:, 0].astype(str).tolist()
    assert len(genotype_names) == len(set(genotype_names))
    numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, copy=True)
    numeric[~np.isfinite(numeric) | (numeric <= 0)] = -1
    numeric = numeric.astype(np.int32)
    a1, a2 = numeric[:, 0::2].copy(), numeric[:, 1::2].copy()
    loci = [c.rsplit("_", 1)[0] for c in df.columns[1::2]]
    for l in range(a1.shape[1]):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.unique(np.concatenate([a1[valid, l], a2[valid, l]]))
        mapping = np.full(int(alleles.max()) + 1, -1, dtype=np.int32)
        mapping[alleles] = np.arange(len(alleles))
        for arr in (a1, a2):
            old = arr[:, l].copy()
            arr[:, l] = -1
            arr[valid, l] = mapping[old[valid]]
    basic_dir = "Apple_full1085" if species == "apple" else "Cherry_full383"
    basic = pd.read_csv(ROOT / "data" / "mmm_outputs" / basic_dir / "MMM_basic.csv", encoding="utf-8-sig")
    basic_names = basic.iloc[:, 0].astype(str).tolist()
    assert len(basic_names) == len(genotype_names)
    return basic_names, genotype_names, a1, a2, loci


def pure_indices(names, species):
    return np.array([i for i, name in enumerate(names) if name not in DROP[species]], dtype=int)


def mismatch_only(a1, a2, min_shared=None):
    n, nl = a1.shape
    if min_shared is None:
        min_shared = int(np.ceil(0.8 * nl))
    valid_n = np.zeros((n, n), dtype=np.int16)
    mismatch = np.zeros((n, n), dtype=np.int16)
    for l in range(nl):
        a, b = a1[:, l], a2[:, l]
        valid = (a >= 0) & (b >= 0)
        pv = valid[:, None] & valid[None, :]
        shared = ((a[:, None] == a[None, :]) | (a[:, None] == b[None, :]) |
                  (b[:, None] == a[None, :]) | (b[:, None] == b[None, :]))
        valid_n += pv
        mismatch += pv & ~shared
    eligible = valid_n >= min_shared
    np.fill_diagonal(eligible, False)
    out = mismatch.astype(float)
    out[~eligible] = np.nan
    return out, eligible, valid_n


def metrics(mismatch):
    with np.errstate(all="ignore"):
        return {
            "Mmin": np.nanmin(mismatch, axis=1),
            "Mavg": np.nanmean(mismatch, axis=1),
            "Mmax": np.nanmax(mismatch, axis=1),
            "Mzmp": np.nansum(mismatch == 0, axis=1).astype(int),
        }


def mgi(mmin):
    x = np.asarray(mmin, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return np.nan, 0, {}
    m = int(np.max(x))
    if m <= 0:
        return 0.0, m, {0: int(len(x))}
    counts = {k: int(np.sum(x == k)) for k in range(m + 1)}
    empty = sum(v == 0 for v in counts.values())
    return empty / (m + 1), m, counts


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z*z/n
    center = (p + z*z/(2*n))/den
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/den
    return center-half, center+half


def safe_spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return np.nan
    return float(stats.spearmanr(x[ok], y[ok]).statistic)


def safe_pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return np.nan
    return float(stats.pearsonr(x[ok], y[ok]).statistic)


def write_csv(df, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.17g")


def read_csv(path):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip")
