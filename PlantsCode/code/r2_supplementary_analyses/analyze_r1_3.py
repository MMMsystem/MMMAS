from __future__ import annotations
import json
import numpy as np
import pandas as pd
from scipy import stats
from mmm_core import ROOT, SEED, load_genotypes, pure_indices, wilson, write_csv

OUT = ROOT / "results" / "R1-3"
TRUTH = OUT / "simulated_truth"
OUT.mkdir(parents=True, exist_ok=True)
TRUTH.mkdir(parents=True, exist_ok=True)
N_PAIRS = 5000
CLASSES = ["parent_offspring", "full_sib", "half_sib", "unrelated"]
ERRORS = [0.0, 0.005, 0.01]
MISSING = [0.0, 0.03, 0.10]


def pic(p):
    p = np.asarray(p, float)
    return float(1 - np.sum(p**2) - 2*np.sum((p[:, None]**2) * (p[None, :]**2)) / 2 + np.sum(p**4))


def empirical_regimes():
    names, _, a1, a2, loci = load_genotypes("apple")
    idx = pure_indices(names, "apple")
    a1, a2 = a1[idx], a2[idx]
    base = []
    for l in range(a1.shape[1]):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.concatenate([a1[valid, l], a2[valid, l]])
        p = np.bincount(alleles).astype(float)
        p /= p.sum()
        base.append(p)
    # 13-locus subset fixed before evaluating any scenario.
    keep13 = np.sort(np.random.default_rng(SEED + 300).choice(15, 13, replace=False))
    return base, keep13


def sample_individuals(rng, n, freqs):
    a1 = np.empty((n, len(freqs)), dtype=np.int16)
    a2 = np.empty_like(a1)
    for l, p in enumerate(freqs):
        a1[:, l] = rng.choice(len(p), size=n, replace=True, p=p)
        a2[:, l] = rng.choice(len(p), size=n, replace=True, p=p)
    return a1, a2


def offspring(rng, p1, p2, q1, q2, freqs):
    n = len(p1)
    c1 = np.empty_like(p1)
    c2 = np.empty_like(p1)
    take1 = rng.integers(0, 2, size=(n, len(freqs)))
    take2 = rng.integers(0, 2, size=(n, len(freqs)))
    np.copyto(c1, p1, where=take1 == 0)
    np.copyto(c1, p2, where=take1 == 1)
    np.copyto(c2, q1, where=take2 == 0)
    np.copyto(c2, q2, where=take2 == 1)
    return c1, c2


def generate_pairs(rng, relationship, n, freqs):
    if relationship == "unrelated":
        return sample_individuals(rng, n, freqs), sample_individuals(rng, n, freqs)
    p = sample_individuals(rng, n, freqs)
    q = sample_individuals(rng, n, freqs)
    if relationship == "parent_offspring":
        child = offspring(rng, *p, *q, freqs)
        return p, child
    if relationship == "full_sib":
        return offspring(rng, *p, *q, freqs), offspring(rng, *p, *q, freqs)
    if relationship == "half_sib":
        q2 = sample_individuals(rng, n, freqs)
        return offspring(rng, *p, *q, freqs), offspring(rng, *p, *q2, freqs)
    raise ValueError(relationship)


def perturb(pair1, pair2, error_rate, missing_rate, rng, freqs):
    arrays = [x.copy() for x in (*pair1, *pair2)]
    n, nl = arrays[0].shape
    if error_rate:
        for l, p in enumerate(freqs):
            k = len(p)
            for arr in arrays:
                for col in (arr[:, l],):
                    mask = (rng.random(n) < error_rate) & (col >= 0)
                    old = col[mask]
                    # Uniform draw from the other alleles, conditional on a real change.
                    offset = rng.integers(1, k, size=len(old))
                    col[mask] = (old + offset) % k
    if missing_rate:
        # Missingness is applied to a diploid genotype call, not independently to alleles.
        for arr1, arr2 in ((arrays[0], arrays[1]), (arrays[2], arrays[3])):
            mask = rng.random((n, nl)) < missing_rate
            arr1[mask] = -1
            arr2[mask] = -1
    return (arrays[0], arrays[1]), (arrays[2], arrays[3])


def pair_mismatch(pair1, pair2):
    a, b = pair1
    c, d = pair2
    mismatch = np.zeros(len(a), dtype=np.int16)
    shared = np.zeros(len(a), dtype=np.int16)
    for l in range(a.shape[1]):
        valid = (a[:, l] >= 0) & (b[:, l] >= 0) & (c[:, l] >= 0) & (d[:, l] >= 0)
        same = ((a[:, l] == c[:, l]) | (a[:, l] == d[:, l]) |
                (b[:, l] == c[:, l]) | (b[:, l] == d[:, l]))
        shared += valid
        mismatch += valid & ~same
    return mismatch, shared


def auc(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    ranks = stats.rankdata(np.concatenate([x, y]))
    u = ranks[:len(x)].sum() - len(x)*(len(x)+1)/2
    return float(u/(len(x)*len(y)))


def main():
    base, keep13 = empirical_regimes()
    design = {
        "seed": SEED + 3000, "pairs_per_relationship_per_scenario": N_PAIRS,
        "relationships": CLASSES, "loci": [13, 15], "error_rates_per_allele": ERRORS,
        "missing_rates_per_diploid_genotype": MISSING,
        "polymorphism_regimes": {
            "empirical": "observed species-pure apple allele-frequency vectors",
            "reduced": "p_i^2 normalized within each locus, reducing allele evenness"
        },
        "truth_design": "parents and offspring are generated directly; no parent is inferred from MMM",
        "missing_rule": "pair eligible when shared called loci >= ceil(0.8*L); rates use eligible pairs",
        "interpretation": "Mmn<=1 is a parent-offspring screening rule; full-sib/half-sib rates are compatibility rates, not parentage errors."
    }
    summary_rows, outcome_rows = [], []
    for ri, regime in enumerate(["empirical", "reduced"]):
        regime_p = [p if regime == "empirical" else p**2/np.sum(p**2) for p in base]
        for nl in [13, 15]:
            selected = keep13 if nl == 13 else np.arange(15)
            freqs = [regime_p[i] for i in selected]
            design.setdefault("realized_marker_informativeness", []).append({
                "regime": regime, "n_loci": nl,
                "mean_expected_heterozygosity": float(np.mean([1-np.sum(p**2) for p in freqs])),
                "mean_PIC": float(np.mean([pic(p) for p in freqs])),
                "selected_zero_based_loci": selected.tolist()
            })
            base_pairs = {}
            for ci, relationship in enumerate(CLASSES):
                rng = np.random.default_rng(SEED + 3000 + ri*100000 + nl*1000 + ci)
                pair1, pair2 = generate_pairs(rng, relationship, N_PAIRS, freqs)
                base_pairs[relationship] = (pair1, pair2)
                np.savez_compressed(TRUTH / f"{regime}_{nl}SSR_{relationship}.npz",
                                    individual1_a1=pair1[0], individual1_a2=pair1[1],
                                    individual2_a1=pair2[0], individual2_a2=pair2[1],
                                    pair_id=np.arange(1, N_PAIRS+1),
                                    relationship=np.array([relationship]*N_PAIRS))
            for ei, error in enumerate(ERRORS):
                for mi, missing in enumerate(MISSING):
                    perturbed = {}
                    for ci, relationship in enumerate(CLASSES):
                        rng = np.random.default_rng(SEED + 300000 + ri*1000000 + nl*10000 + ei*1000 + mi*100 + ci)
                        perturbed[relationship] = perturb(*base_pairs[relationship], error, missing, rng, freqs)
                    mismatches = {}
                    for relationship in CLASSES:
                        mm, shared = pair_mismatch(*perturbed[relationship])
                        eligible = shared >= int(np.ceil(.8*nl))
                        mme = mm[eligible]
                        mismatches[relationship] = np.where(eligible, mm, np.nan)
                        k0, k1 = int(np.sum(mme == 0)), int(np.sum(mme <= 1))
                        lo1, hi1 = wilson(k1, len(mme))
                        summary_rows.append({
                            "polymorphism": regime, "n_loci": nl, "error_rate": error,
                            "missing_rate": missing, "relationship": relationship,
                            "n_pairs": N_PAIRS, "eligible_pairs": int(eligible.sum()),
                            "eligible_rate": float(eligible.mean()), "n_Mmn_eq_0": k0,
                            "rate_Mmn_eq_0": float(k0/len(mme)),
                            "n_Mmn_le_1": k1, "rate_Mmn_le_1": float(k1/len(mme)),
                            "rate_Mmn_le_1_CI95_low": lo1, "rate_Mmn_le_1_CI95_high": hi1,
                            "sensitivity_PO": float(k1/len(mme)) if relationship == "parent_offspring" else np.nan,
                            "false_positive_rate_unrelated": float(k1/len(mme)) if relationship == "unrelated" else np.nan,
                            "specificity_unrelated": float(1-k1/len(mme)) if relationship == "unrelated" else np.nan,
                        })
                    unrel = mismatches["unrelated"]
                    for relationship in ["parent_offspring", "full_sib", "half_sib"]:
                        outcome_rows.append({"polymorphism": regime, "n_loci": nl, "error_rate": error,
                                             "missing_rate": missing, "comparison": f"{relationship}_vs_unrelated",
                                             "AUC_minus_Mmn": auc(-mismatches[relationship], -unrel)})
            print("FINISHED", regime, nl, flush=True)
    summary = pd.DataFrame(summary_rows)
    write_csv(summary, OUT / "simulation_performance.csv")
    write_csv(pd.DataFrame(outcome_rows), OUT / "simulation_auc.csv")
    # Archived S1 non-exclusion probabilities are transcribed from the workbook, not inferred from MMM.
    book = ROOT / "data" / "ground_truth" / "SSR_polymorphism_statistics_S1.xlsx"
    overview = pd.read_excel(book, sheet_name="Overview", header=1)
    cervus = []
    for _, row in overview.iterrows():
        label = str(row.iloc[0])
        if label in ["Apple (15 SSR)", "Cherry (13 SSR)", "Cherry (16 SSR)"]:
            for col, name in [("Cmb NE-1P", "single_parent"), ("Cmb NE-2P", "second_parent"), ("Cmb NE-PP", "parent_pair")]:
                if col in overview.columns and pd.notna(row[col]):
                    cervus.append({"panel": label, "quantity": name, "non_exclusion_probability": float(row[col]),
                                   "exclusion_probability": float(1-float(row[col]))})
    write_csv(pd.DataFrame(cervus), OUT / "cervus_exclusion_probabilities.csv")
    (OUT / "simulation_design.json").write_text(json.dumps(design, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(design["realized_marker_informativeness"], indent=2))
    main_rows = summary[(summary.missing_rate == .03) & (summary.polymorphism == "empirical")]
    print(main_rows.to_string(index=False))
    print(pd.DataFrame(cervus).to_string(index=False))

if __name__ == "__main__":
    main()
