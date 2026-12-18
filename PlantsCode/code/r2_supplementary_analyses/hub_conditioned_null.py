# -*- coding: utf-8 -*-
"""Round-2 response analysis (Reviewer 2, main point 3).

Hub-conditioned null model: for each hub accession h, h's own genotype is held
fixed while all OTHER accessions' diploid genotypes are permuted within each
locus (preserving locus-specific genotype frequencies, as in the round-1 null).
The number of zero-mismatch partners of h is recomputed for every permutation,
giving a null distribution of h's Mzmp that is conditioned on h's own genotype
(homozygosity and carried allele frequencies). If the observed Mzmp lies far
above this conditional null, hub status cannot be explained by common alleles
alone.
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes

OUT = ROOT / "data" / "analysis_outputs"
OUT.mkdir(parents=True, exist_ok=True)
SEED_HUB = SEED + 6100  # 20267309
R = 1000

HUBS = {
    "cherry": ["Lübecker Bunte", "Bopparder Krächer", "Pa_223"],
    "apple": ["Cox Orange", "Golden Delicious", "Kaiser Alexander"],
}


def permute_within_locus(rng, a1, a2):
    p1, p2 = a1.copy(), a2.copy()
    n, nl = a1.shape
    for l in range(nl):
        idx = np.where((a1[:, l] >= 0) & (a2[:, l] >= 0))[0]
        perm = rng.permutation(len(idx))
        p1[idx, l] = a1[idx, l][perm]
        p2[idx, l] = a2[idx, l][perm]
    return p1, p2


def zero_mismatch_partners(ha1, ha2, a1, a2, min_shared):
    """Mmn of hub (ha1,ha2) vs every accession; returns (Mmn, n_shared)."""
    n, nl = a1.shape
    h_valid = (ha1 >= 0) & (ha2 >= 0)
    mm = np.zeros(n, dtype=np.int16)
    sh = np.zeros(n, dtype=np.int16)
    for l in range(nl):
        valid = ((a1[:, l] >= 0) & (a2[:, l] >= 0)) & h_valid[l]
        same = ((a1[:, l] == ha1[l]) | (a1[:, l] == ha2[l]) |
                (a2[:, l] == ha1[l]) | (a2[:, l] == ha2[l]))
        sh += valid
        mm += valid & ~same
    return mm, sh


def run_species(species, rng):
    names, _, a1, a2, loci = load_genotypes(species)
    n, nl = a1.shape
    min_shared = int(np.ceil(0.8 * nl))
    rows, dists = [], {}
    canon = {nm.strip(): i for i, nm in enumerate(names)}
    for hub in HUBS[species]:
        h = canon[hub]
        ha1, ha2 = a1[h], a2[h]
        # observed
        mm, sh = zero_mismatch_partners(ha1, ha2, a1, a2, min_shared)
        elig = (sh >= min_shared)
        elig[h] = False
        obs0 = int((mm[elig] == 0).sum())
        obs1 = int((mm[elig] <= 1).sum())
        # conditional null
        null0 = np.empty(R)
        for r in range(R):
            p1, p2 = permute_within_locus(rng, a1, a2)
            p1[h], p2[h] = ha1, ha2  # condition on hub genotype
            mmr, shr = zero_mismatch_partners(ha1, ha2, p1, p2, min_shared)
            eligr = (shr >= min_shared)
            eligr[h] = False
            null0[r] = (mmr[eligr] == 0).sum()
        p = float((null0 >= obs0).mean())
        rows.append({
            "species": species, "hub": hub, "R": R,
            "observed_Mzmp": obs0, "observed_Mmn_le_1_partners": obs1,
            "null_mean": float(null0.mean()), "null_sd": float(null0.std()),
            "null_median": float(np.median(null0)),
            "null_p95": float(np.percentile(null0, 95)),
            "null_p975": float(np.percentile(null0, 97.5)),
            "null_max": int(null0.max()),
            "p_conditional": p,
            "observed_over_null_mean": (round(obs0 / null0.mean(), 1)
                                        if null0.mean() > 0 else None),
        })
        dists[f"{species}:{hub}"] = null0.astype(int).tolist()
    return rows, dists


def main():
    rng = np.random.default_rng(SEED_HUB)
    all_rows, all_dists = [], {}
    for sp in ["cherry", "apple"]:
        rows, dists = run_species(sp, rng)
        all_rows += rows
        all_dists.update(dists)
    df = pd.DataFrame(all_rows)
    df.to_csv(OUT / "hub_conditioned_null_summary.csv", index=False)
    (OUT / "hub_conditioned_null_distributions.json").write_text(json.dumps({
        "seed": SEED_HUB, "R": R, "distributions": all_dists}))
    print(df[["species", "hub", "observed_Mzmp", "null_mean", "null_sd",
              "null_p975", "null_max", "p_conditional",
              "observed_over_null_mean"]].to_string(index=False))
    print("DONE")


if __name__ == "__main__":
    main()
