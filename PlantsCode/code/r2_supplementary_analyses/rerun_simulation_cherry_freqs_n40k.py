# -*- coding: utf-8 -*-
"""Round-2 response analysis (Reviewer 2, main point 1) — upgraded sample size.

The first rerun (N_PAIRS=5000, seed 20267209) produced a non-monotonic
unrelated Mmn=0 curve (2.03% -> 1.27% -> 1.69%) that is Monte Carlo noise:
the perturb() operator maps alleles to *different* alleles, so unrelated-pair
sharing must be monotone non-increasing in the per-allele error rate.
This run repeats the identical design with 40,000 pairs per class and
reports binomial 95% CIs. Design otherwise unchanged (grid, eligibility,
HWE gamete sampling from species-pure cherry frequencies).
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes
from analyze_r1_3 import CLASSES, ERRORS, MISSING, pic, generate_pairs, perturb, pair_mismatch
from rerun_simulation_cherry_freqs import cherry_freqs

OUT = ROOT / "data" / "analysis_outputs"
N_PAIRS = 40_000
SEED_R2 = 20268001  # documented; larger-N rerun of seed-20267209 design


def ci95(p, n):
    se = np.sqrt(p * (1 - p) / n)
    return 1.96 * se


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
                n = len(mm)
                rows.append({
                    "panel": "cherry_species_pure_13SSR_n40k",
                    "seed": SEED_R2,
                    "error_per_allele": err,
                    "missing_per_diploid": miss,
                    "relationship": rel,
                    "n_eligible_pairs": int(n),
                    "rate_mmn_eq0": float((mm == 0).mean()),
                    "ci95_mmn_eq0": float(ci95((mm == 0).mean(), n)),
                    "rate_mmn_le1": float((mm <= 1).mean()),
                    "ci95_mmn_le1": float(ci95((mm <= 1).mean(), n)),
                    "rate_mmn_le2": float((mm <= 2).mean()),
                })
                print(f"err={err} miss={miss} {rel}: n={n} "
                      f"Mmn0={(mm == 0).mean():.4f} Mmn<=1={(mm <= 1).mean():.4f}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "simulation_performance_cherry13_n40k.csv", index=False)

    key = df[df.missing_per_diploid == 0.03].set_index(["error_per_allele", "relationship"])
    comp = []
    for err in ERRORS:
        u0 = key.loc[(err, "unrelated"), "rate_mmn_eq0"]
        u1 = key.loc[(err, "unrelated"), "rate_mmn_le1"]
        po = key.loc[(err, "parent_offspring"), "rate_mmn_le1"]
        comp.append({
            "error_per_allele": err,
            "parent_offspring_rate_mmn_le1": round(po, 4),
            "unrelated_rate_mmn_eq0": round(u0, 4),
            "ci95_mmn_eq0": round(key.loc[(err, "unrelated"), "ci95_mmn_eq0"], 4),
            "unrelated_rate_mmn_le1": round(u1, 4),
            "ci95_mmn_le1": round(key.loc[(err, "unrelated"), "ci95_mmn_le1"], 4),
        })
    compdf = pd.DataFrame(comp)
    compdf.to_csv(OUT / "cherry13_headline_comparison_n40k.csv", index=False)
    print("\n== headline (missing=3%) ==")
    print(compdf.to_string(index=False))
    print("mean PIC:", round(float(np.mean(pics)), 4))


if __name__ == "__main__":
    main()
