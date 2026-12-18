# -*- coding: utf-8 -*-
"""Round-2 response analyses: (minor 7) AUC difference bootstrap; (minor 8) CH02g09 sensitivity.

AUC component: replicates the round-1 recorded-pedigree discrimination AUCs (species-pure
subsets, S3 labels, all upper-triangle non-PO pairs as the comparison pool) and adds a paired
bootstrap over the recorded parent-offspring pairs (B = 2,000) for the three AUCs and their
pairwise differences. The non-PO pool exceeds 5 x 10^5 pairs, so resampling it would change the
AUC only in the fourth decimal; the bootstrap therefore resamples the parent-offspring pairs,
which dominate the uncertainty.

CH02g09 component: recomputes per-pair Mmn for the 335 confirmed apple parent-offspring pairs
with and without locus 10 (CH02g09) to quantify the sensitivity of the mismatch profile to the
dominant error locus.
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
from scipy import stats

from mmm_core import ROOT, SEED, load_genotypes, pure_indices
from run_analysis import pairwise_matrices
from relatedness import wang_matrix
from analyze_r1_2 import extract_pedigree_pairs, auc_high_for_po, make_name_map

OUT = ROOT / "data" / "analysis_outputs"
OUT.mkdir(parents=True, exist_ok=True)
SEED_B = SEED + 6300  # 20267409
B = 2000
DROP = {
    "apple": ["Malus xrobusta 5", "Malus xfloribunda 821"],
    "cherry": ["Prunus incisa E621", "Prunus mahaleb SL 64", "Prunus nipponica F1292"],
}


def po_mask_for(species, names_sp, mm):
    n = len(names_sp)
    nm = make_name_map(names_sp)
    pairs = extract_pedigree_pairs(species, nm)
    iu = np.triu_indices(n, 1)
    mask = np.zeros(len(iu[0]), dtype=bool)
    for r in pairs:
        i, j = sorted((r["child_index"], r["parent_index"]))
        flat = (i * (2 * n - i - 1)) // 2 + (j - i - 1)
        mask[flat] = True
    return mask, pairs


def auc_bootstrap(species, seed_offset):
    names, _, a1, a2, loci = load_genotypes(species)
    idx = pure_indices(names, species)
    names_sp = [names[i] for i in idx]
    a1p, a2p = a1[idx], a2[idx]
    n, nl = a1p.shape
    min_shared = int(np.ceil(0.8 * nl))
    mm, dps, _sim, eligible, _vn = pairwise_matrices(a1p, a2p, min_shared)
    wang, _phi, _delta = wang_matrix(a1p, a2p, eligible)
    iu = np.triu_indices(n, 1)
    mmv = np.where(eligible[iu], mm[iu], np.nan)
    dps_sim = np.where(eligible[iu], 1 - dps[iu], np.nan)  # DPS similarity
    wv = np.where(eligible[iu], wang[iu], np.nan)
    po, _pairs = po_mask_for(species, names_sp, mm)
    fin = np.isfinite(mmv)
    po_v, ot_v = po & fin, ~po & fin

    def auc(scores):
        return auc_high_for_po(scores[po_v], scores[ot_v])

    aucs = {"AUC_minus_Mmn": auc(-mmv), "AUC_DPS_similarity": auc(dps_sim),
            "AUC_Wang_r": auc(wv)}
    po_idx = np.where(po_v)[0]
    ot_sorted = {k: np.sort(v[ot_v]) for k, v in
                 [("m", -mmv), ("d", dps_sim), ("w", wv)]}

    def auc_vs_sorted(scores_po, sorted_ot):
        r = np.searchsorted(sorted_ot, scores_po)
        ties = np.searchsorted(sorted_ot, scores_po, side="right")
        return float(np.mean(r + 0.5 * (ties - r)) / len(sorted_ot))

    rng = np.random.default_rng(SEED_B + seed_offset)
    diffs = {"minusMmn_minus_DPS": [], "minusMmn_minus_Wang": [], "DPS_minus_Wang": []}
    auc_boot = {k: [] for k in aucs}
    for _ in range(B):
        sel = rng.choice(po_idx, size=len(po_idx), replace=True)
        bm = -mmv[sel]
        bd = dps_sim[sel]
        bw = wv[sel]
        a_m = auc_vs_sorted(bm, ot_sorted["m"])
        a_d = auc_vs_sorted(bd, ot_sorted["d"])
        a_w = auc_vs_sorted(bw, ot_sorted["w"])
        auc_boot["AUC_minus_Mmn"].append(a_m)
        auc_boot["AUC_DPS_similarity"].append(a_d)
        auc_boot["AUC_Wang_r"].append(a_w)
        diffs["minusMmn_minus_DPS"].append(a_m - a_d)
        diffs["minusMmn_minus_Wang"].append(a_m - a_w)
        diffs["DPS_minus_Wang"].append(a_d - a_w)

    out = {"species": species, "n_species_pure": n, "n_PO_pairs": int(po_v.sum()),
           "n_other_pairs": int(ot_v.sum()), "B": B,
           "seed": SEED_B + seed_offset, "AUC_point": aucs}
    for k, v in auc_boot.items():
        lo, hi = np.percentile(v, [2.5, 97.5])
        out[f"{k}_CI95"] = [float(lo), float(hi)]
    for k, v in diffs.items():
        lo, hi = np.percentile(v, [2.5, 97.5])
        out[f"dAUC_{k}_CI95"] = [float(lo), float(hi)]
        out[f"dAUC_{k}_covers_zero"] = bool(lo <= 0 <= hi)
    return out


def ch02g09_sensitivity():
    names, _, a1, a2, loci = load_genotypes("apple")
    nm = make_name_map(names)
    pairs = extract_pedigree_pairs("apple", nm)
    confirmed = [r for r in pairs if r["confirmed"]]
    locus_drop = loci.index("CH02g09")

    def mmn_of(i, j, drop_locus=None):
        m = 0
        for l in range(a1.shape[1]):
            if drop_locus is not None and l == drop_locus:
                continue
            A = {a1[i, l], a2[i, l]} - {-1}
            B = {a1[j, l], a2[j, l]} - {-1}
            if not A or not B:
                continue
            if A.isdisjoint(B):
                m += 1
        return m

    rows = []
    for r in confirmed:
        i, j = r["child_index"], r["parent_index"]
        rows.append({"child": r["child"], "parent": r["parent"], "role": r["role"],
                     "Mmn_full": mmn_of(i, j), "Mmn_no_CH02g09": mmn_of(i, j, locus_drop)})
    df = pd.DataFrame(rows)
    full = df.Mmn_full.to_numpy()
    no09 = df.Mmn_no_CH02g09.to_numpy()
    summary = {
        "n_confirmed_pairs": len(df),
        "total_mismatches_full": int(full.sum()),
        "total_mismatches_no_CH02g09": int(no09.sum()),
        "mean_Mmn_full": float(full.mean()),
        "mean_Mmn_no_CH02g09": float(no09.mean()),
        "mismatch_free_full": int((full == 0).sum()),
        "mismatch_free_no_CH02g09": int((no09 == 0).sum()),
        "dist_full": {str(k): int(v) for k, v in pd.Series(full).value_counts().items()},
        "dist_no_CH02g09": {str(k): int(v) for k, v in pd.Series(no09).value_counts().items()},
    }
    df.to_csv(OUT / "confirmed_pairs_mmn_with_without_CH02g09.csv", index=False)
    return summary


def main():
    results = []
    for si, sp in enumerate(["apple", "cherry"]):
        r = auc_bootstrap(sp, si)
        results.append(r)
        pa = {k: round(v, 4) for k, v in r["AUC_point"].items()}
        print(f"{sp}: point AUCs {pa}")
        print("   ", json.dumps({k: v for k, v in r.items() if "dAUC" in k or "CI95" in k},
                                 default=str)[:400])
    (OUT / "auc_difference_bootstrap.json").write_text(json.dumps(results, indent=2))
    ch = ch02g09_sensitivity()
    (OUT / "ch02g09_sensitivity_summary.json").write_text(json.dumps(ch, indent=2))
    print("\nCH02g09:", json.dumps(ch, indent=1))
    print("DONE")


if __name__ == "__main__":
    main()
