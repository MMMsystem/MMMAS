from __future__ import annotations
import json, warnings
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes, pure_indices, metrics, mgi, safe_spearman, write_csv

OUT = ROOT / "results" / "R1-5"
OUT.mkdir(parents=True, exist_ok=True)
N_REP = 200
warnings.filterwarnings("ignore", message="All-NaN axis encountered")


def per_locus_components(a1, a2):
    n, nl = a1.shape
    mm = np.zeros((nl, n, n), dtype=np.int16)
    vv = np.zeros((nl, n, n), dtype=np.int16)
    for l in range(nl):
        a, b = a1[:, l], a2[:, l]
        valid = (a >= 0) & (b >= 0)
        pv = valid[:, None] & valid[None, :]
        shared = ((a[:, None] == a[None, :]) | (a[:, None] == b[None, :]) |
                  (b[:, None] == a[None, :]) | (b[:, None] == b[None, :]))
        vv[l] = pv
        mm[l] = pv & ~shared
    return mm, vv


def from_components(mm_l, vv_l, cols):
    nl = len(cols)
    shared = vv_l[cols].sum(axis=0)
    mismatch = mm_l[cols].sum(axis=0).astype(float)
    mismatch[shared < int(np.ceil(.8*nl))] = np.nan
    np.fill_diagonal(mismatch, np.nan)
    return mismatch, shared


def missing_summary(species, set_name, a1, a2, loci):
    n, nl = a1.shape
    valid = (a1 >= 0) & (a2 >= 0)
    _, vv = per_locus_components(a1, a2)
    shared = vv.sum(axis=0)
    iu = np.triu_indices(n, 1)
    min_shared = int(np.ceil(.8*nl))
    pair_shared = shared[iu]
    rows = []
    for l, locus in enumerate(loci):
        rows.append({"species": species, "set": set_name, "locus": locus,
                     "N": n, "called_genotypes": int(valid[:, l].sum()),
                     "missing_genotypes": int((~valid[:, l]).sum()),
                     "missing_genotype_rate": float((~valid[:, l]).mean())})
    summary = {"species": species, "set": set_name, "N": n, "L": nl,
               "missing_diploid_genotype_cells": int((~valid).sum()),
               "total_diploid_genotype_cells": int(valid.size),
               "missing_genotype_rate": float((~valid).mean()),
               "minimum_shared_loci_observed_off_diagonal": int(pair_shared.min()),
               "pairs_with_any_missing_locus": int(np.sum(pair_shared < nl)),
               "pairs_with_any_missing_locus_rate": float(np.mean(pair_shared < nl)),
               "QC_minimum_shared_loci": min_shared,
               "pairs_below_QC_threshold": int(np.sum(pair_shared < min_shared)),
               "pairs_below_QC_threshold_rate": float(np.mean(pair_shared < min_shared)),
               "rule": "Mmn counts incompatibilities only at shared called loci; pairs below QC are excluded from Mmin, Mavg, Mzmp, Mmmd and downstream MES/MGI."}
    return summary, rows


def main():
    all_sub, missing_rows, locus_rows, summaries = [], [], [], []
    for si, species in enumerate(["apple", "cherry"]):
        names, _, a1, a2, loci = load_genotypes(species)
        pure = pure_indices(names, species)
        a1p, a2p = a1[pure], a2[pure]
        names_p = [names[i] for i in pure]
        for set_name, x1, x2 in [("full", a1, a2), ("species_pure", a1p, a2p)]:
            summary, rows = missing_summary(species, set_name, x1, x2, loci)
            summaries.append(summary)
            locus_rows.extend(rows)
        mm_l, vv_l = per_locus_components(a1p, a2p)
        full_cols = np.arange(len(loci))
        base_mm, _ = from_components(mm_l, vv_l, full_cols)
        base = metrics(base_mm)
        base_mgi, _, _ = mgi(base["Mmin"])
        levels = [13, 11, 9, 7, 5] if species == "apple" else [11, 9, 7, 5]
        rng = np.random.default_rng(SEED + 6000 + si)
        for nl in levels:
            for rep in range(N_REP):
                cols = np.sort(rng.choice(len(loci), nl, replace=False))
                mm, shared = from_components(mm_l, vv_l, cols)
                met = metrics(mm)
                value, maxmin, counts = mgi(met["Mmin"])
                comparable = np.isfinite(base["Mmin"]) & np.isfinite(met["Mmin"])
                all_sub.append({"species": species, "set": "species_pure", "n_loci": nl,
                                "replicate": rep+1, "loci_zero_based": ";".join(map(str, cols)),
                                "N_comparable": int(comparable.sum()),
                                "spearman_Mmin": safe_spearman(base["Mmin"], met["Mmin"]),
                                "spearman_Mavg": safe_spearman(base["Mavg"], met["Mavg"]),
                                "spearman_Mzmp": safe_spearman(base["Mzmp"], met["Mzmp"]),
                                "exact_Dk_Mmin_grade_agreement": float(np.mean(base["Mmin"][comparable] == met["Mmin"][comparable])),
                                "D0_jaccard": float(len(set(np.where(base["Mmin"] == 0)[0]) & set(np.where(met["Mmin"] == 0)[0])) /
                                                    max(len(set(np.where(base["Mmin"] == 0)[0]) | set(np.where(met["Mmin"] == 0)[0])), 1)),
                                "MGI": value, "baseline_MGI": base_mgi,
                                "MGI_exact_agreement": float(value == base_mgi),
                                "max_Mmin": maxmin,
                                "pairs_below_QC_threshold": int(np.sum(shared[np.triu_indices(len(names_p), 1)] < int(np.ceil(.8*nl))))})
            print("MARKER_SUBSAMPLE", species, nl, N_REP, flush=True)
    sub = pd.DataFrame(all_sub)
    write_csv(sub, OUT / "marker_subsampling_replicates.csv")
    agg = []
    for (species, nl), group in sub.groupby(["species", "n_loci"], sort=True):
        row = {"species": species, "n_loci": nl, "replicates": len(group)}
        for metric in ["spearman_Mmin", "spearman_Mavg", "spearman_Mzmp", "exact_Dk_Mmin_grade_agreement",
                       "D0_jaccard", "MGI", "MGI_exact_agreement", "max_Mmin", "pairs_below_QC_threshold"]:
            x = group[metric].to_numpy(dtype=float)
            row[f"{metric}_mean"] = float(np.nanmean(x))
            row[f"{metric}_sd"] = float(np.nanstd(x, ddof=1))
            row[f"{metric}_P2.5"] = float(np.nanpercentile(x, 2.5))
            row[f"{metric}_P97.5"] = float(np.nanpercentile(x, 97.5))
        agg.append(row)
    write_csv(pd.DataFrame(agg), OUT / "marker_subsampling_summary.csv")
    write_csv(pd.DataFrame(locus_rows), OUT / "per_locus_missing_rates.csv")
    write_csv(pd.DataFrame(summaries), OUT / "missing_data_summary.csv")
    (OUT / "missing_data_summary.json").write_text(json.dumps(summaries, ensure_ascii=False, indent=2), encoding="utf-8")
    # Verify the 17-to-15 change is both panel reduction and genotype-quality filtering.
    book = ROOT / "data" / "ground_truth" / "SSR_polymorphism_statistics_S1.xlsx"
    panels = {}
    for sheet in ["Apple_17SSR", "Apple_15SSR"]:
        raw = pd.read_excel(book, sheet_name=sheet, header=1)
        raw = raw[pd.to_numeric(raw["PIC"], errors="coerce").notna()].copy()
        panels[sheet] = raw
    keep = set(panels["Apple_15SSR"]["Locus"].astype(str).str.rstrip("_"))
    removed = panels["Apple_17SSR"][~panels["Apple_17SSR"]["Locus"].astype(str).str.rstrip("_").isin(keep)]
    removed_out = [{"locus": str(r["Locus"]), "PIC": float(r["PIC"]), "F_Null": float(r["F(Null)"])}
                   for _, r in removed.iterrows()]
    (OUT / "panel_filtering.json").write_text(json.dumps({"removed_loci_17_to_15": removed_out,
        "interpretation": "The 17-to-15 change combines marker reduction with genotype-quality filtering; random subsets therefore start from the filtered 15-SSR panel."}, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(agg).to_string(index=False))
    print(pd.DataFrame(summaries).to_string(index=False))
    print(json.dumps(removed_out, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
