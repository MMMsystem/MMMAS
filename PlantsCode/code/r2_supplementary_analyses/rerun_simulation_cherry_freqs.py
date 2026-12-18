# -*- coding: utf-8 -*-
"""Round-2 response analysis (Reviewer 2, main point 1).

Reruns the Table R1-3a relationship simulation with the observed species-pure
sweet cherry allele-frequency vectors (13 SSR), keeping the round-1 design
unchanged in every other respect (5,000 pairs per class, error/missing grid,
HWE gamete sampling, eligibility rule). Round 1 used the apple frequency
vectors for both panels; that mismatch explains the 40- to 85-fold gap between
the simulated unrelated FPR and the cherry permutation null / CERVUS NEP.
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes, pure_indices
from analyze_r1_3 import (N_PAIRS, CLASSES, ERRORS, MISSING, pic,
                          generate_pairs, perturb, pair_mismatch)

OUT = ROOT / "data" / "analysis_outputs"
OUT.mkdir(parents=True, exist_ok=True)
SEED_R2 = SEED + 6000  # 20267209


def cherry_freqs():
    names, _, a1, a2, loci = load_genotypes("cherry")
    idx = pure_indices(names, "cherry")
    a1, a2 = a1[idx], a2[idx]
    freqs, pics, hes = [], [], []
    for l in range(a1.shape[1]):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.concatenate([a1[valid, l], a2[valid, l]])
        p = np.bincount(alleles).astype(float)
        p /= p.sum()
        freqs.append(p)
        pics.append(pic(p))
        hes.append(1 - np.sum(p ** 2))
    return freqs, pics, hes


def main():
    freqs, pics, hes = cherry_freqs()
    rng = np.random.default_rng(SEED_R2)
    min_shared = int(np.ceil(0.8 * len(freqs)))
    rows = []
    for err in ERRORS:
        for miss in MISSING:
            for rel in CLASSES:
                p1, p2 = generate_pairs(rng, rel, N_PAIRS, freqs)
                p1, p2 = perturb(p1, p2, err, miss, rng, freqs)
                mm, shared = pair_mismatch(p1, p2)
                elig = shared >= min_shared
                mm = mm[elig]
                rows.append({
                    "panel": "cherry_species_pure_13SSR",
                    "seed": SEED_R2,
                    "error_per_allele": err,
                    "missing_per_diploid": miss,
                    "relationship": rel,
                    "n_eligible_pairs": int(len(mm)),
                    "rate_mmn_eq0": float((mm == 0).mean()),
                    "rate_mmn_le1": float((mm <= 1).mean()),
                    "rate_mmn_le2": float((mm <= 2).mean()),
                })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "simulation_performance_cherry13.csv", index=False)

    design = {
        "seed": SEED_R2,
        "base_seed_note": "round-1 simulation used SEED+3000 = 20264209",
        "pairs_per_relationship_per_scenario": N_PAIRS,
        "relationships": CLASSES,
        "loci": 13,
        "panel": "species-pure sweet cherry (380 accessions, 13 SSR)",
        "error_rates_per_allele": ERRORS,
        "missing_rates_per_diploid_genotype": MISSING,
        "polymorphism_regime": "observed species-pure cherry allele-frequency vectors (HWE gamete sampling, as in round 1)",
        "mean_PIC": float(np.mean(pics)),
        "mean_expected_heterozygosity": float(np.mean(hes)),
        "round1_comparison": {
            "apple_panel_mean_PIC": 0.818178,
            "cherry_panel_mean_PIC": float(np.mean(pics)),
        },
        "interpretation": "Mmn<=1 is a parent-offspring screening rule; full-sib/half-sib rates are Mendelian compatibility rates, not parentage errors.",
    }
    (OUT / "simulation_design_cherry13.json").write_text(json.dumps(design, indent=2))

    # headline comparison requested by Reviewer 2
    key = df[df.missing_per_diploid == 0.03].set_index(["error_per_allele", "relationship"])
    comp = []
    for err in ERRORS:
        u0 = key.loc[(err, "unrelated"), "rate_mmn_eq0"]
        u1 = key.loc[(err, "unrelated"), "rate_mmn_le1"]
        po = key.loc[(err, "parent_offspring"), "rate_mmn_le1"]
        comp.append({"error_per_allele": err,
                     "parent_offspring_rate_mmn_le1": po,
                     "unrelated_rate_mmn_eq0": u0,
                     "unrelated_rate_mmn_le1": u1})
    compdf = pd.DataFrame(comp)
    compdf.to_csv(OUT / "cherry13_headline_comparison.csv", index=False)
    print(compdf.to_string(index=False))
    print("mean PIC (cherry species-pure):", round(float(np.mean(pics)), 4))
    print("DONE")


if __name__ == "__main__":
    main()
