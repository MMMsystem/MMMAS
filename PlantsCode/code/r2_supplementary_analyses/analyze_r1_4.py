from __future__ import annotations
import json, warnings
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes, pure_indices, mismatch_only, metrics, mgi, write_csv

OUT = ROOT / "results" / "R1-4"
OUT.mkdir(parents=True, exist_ok=True)
N_SUB = 200
N_BOOT = 2000
FRACTIONS = [0.2, 0.4, 0.6, 0.8, 1.0]
warnings.filterwarnings("ignore", message="All-NaN axis encountered")


def summarize_set(species, set_name, names, mm):
    n, nl = len(names), 15 if species == "apple" else 13
    met = metrics(mm)
    val, mx, counts = mgi(met["Mmin"])
    iu = np.triu_indices(n, 1)
    return {
        "species": species, "set": set_name, "N": n, "L": nl,
        "minimum_shared_loci": int(np.ceil(.8*nl)),
        "eligible_pairs": int(np.isfinite(mm[iu]).sum()),
        "excluded_pairs": int((~np.isfinite(mm[iu])).sum()),
        "MGI": val, "max_Mmin": mx, "Dk_counts": counts,
        "mean_Mmin": float(np.mean(met["Mmin"])),
        "mean_Mmin_per_locus": float(np.mean(met["Mmin"])/nl),
        "mean_Mzmp": float(np.mean(met["Mzmp"])),
        "mean_Mzmp_per_N_minus_1": float(np.mean(met["Mzmp"])/(n-1)),
        "max_Mzmp": int(np.max(met["Mzmp"])),
        "interpretation_limit": "MGI is a descriptive grade-gap statistic; it does not identify evolutionary history or founder effects."
    }


def bootstrap(mm, seed):
    n = len(mm)
    rng = np.random.default_rng(seed)
    vals = np.empty(N_BOOT)
    maxima = np.empty(N_BOOT, dtype=int)
    for b in range(N_BOOT):
        idx = rng.integers(0, n, n)
        sub = mm[np.ix_(idx, idx)]
        met = metrics(sub)
        vals[b], maxima[b], _ = mgi(met["Mmin"])
    return {"replicates": N_BOOT, "mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1)),
            "median": float(np.median(vals)), "CI95_low": float(np.percentile(vals, 2.5)),
            "CI95_high": float(np.percentile(vals, 97.5)),
            "max_Mmin_median": float(np.median(maxima)),
            "max_Mmin_range": [int(maxima.min()), int(maxima.max())]}


def main():
    set_rows, boot_rows, sub_rows = [], [], []
    for si, species in enumerate(["apple", "cherry"]):
        names, _, a1, a2, _ = load_genotypes(species)
        full_mm, _, _ = mismatch_only(a1, a2)
        pure = pure_indices(names, species)
        pure_mm = full_mm[np.ix_(pure, pure)]
        pure_names = [names[i] for i in pure]
        for set_name, ns, mm in [("full", names, full_mm), ("species_pure", pure_names, pure_mm)]:
            summary = summarize_set(species, set_name, ns, mm)
            set_rows.append(summary)
            boot = bootstrap(mm, SEED + 4000 + si*100 + (0 if set_name == "full" else 1))
            boot_rows.append({"species": species, "set": set_name, **boot})
        nfull = len(pure)
        rng = np.random.default_rng(SEED + 5000 + si)
        for fraction in FRACTIONS:
            n = nfull if fraction == 1 else int(round(nfull*fraction))
            reps = 1 if fraction == 1 else N_SUB
            for rep in range(reps):
                idx = np.arange(nfull) if fraction == 1 else np.sort(rng.choice(nfull, n, replace=False))
                sub = pure_mm[np.ix_(idx, idx)]
                met = metrics(sub)
                val, mx, counts = mgi(met["Mmin"])
                sub_rows.append({"species": species, "fraction": fraction, "N": n,
                                 "replicate": rep+1, "mean_Mmin": float(np.mean(met["Mmin"])),
                                 "mean_Mmin_per_locus": float(np.mean(met["Mmin"])/a1.shape[1]),
                                 "max_Mmin": mx, "mean_Mzmp": float(np.mean(met["Mzmp"])),
                                 "mean_Mzmp_per_N_minus_1": float(np.mean(met["Mzmp"])/(n-1)),
                                 "MGI": val, "n_empty_grades": int(sum(v == 0 for v in counts.values()))})
            print("SUBSAMPLED", species, fraction, n, reps, flush=True)
    sub = pd.DataFrame(sub_rows)
    sub_summary = []
    for (species, fraction, n), group in sub.groupby(["species", "fraction", "N"], sort=True):
        row = {"species": species, "fraction": fraction, "N": n, "replicates": len(group)}
        for metric in ["mean_Mmin", "mean_Mmin_per_locus", "max_Mmin", "mean_Mzmp", "mean_Mzmp_per_N_minus_1", "MGI"]:
            x = group[metric].to_numpy()
            row[f"{metric}_mean"] = float(np.mean(x))
            row[f"{metric}_sd"] = float(np.std(x, ddof=1)) if len(x) > 1 else 0.0
            row[f"{metric}_P2.5"] = float(np.percentile(x, 2.5))
            row[f"{metric}_P97.5"] = float(np.percentile(x, 97.5))
        sub_summary.append(row)
    write_csv(pd.DataFrame(set_rows), OUT / "set_summary.csv")
    write_csv(pd.DataFrame(boot_rows), OUT / "mgi_bootstrap_summary.csv")
    write_csv(sub, OUT / "accession_subsampling_replicates.csv")
    write_csv(pd.DataFrame(sub_summary), OUT / "accession_subsampling_summary.csv")
    (OUT / "set_summary.json").write_text(json.dumps(set_rows, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(set_rows).drop(columns="Dk_counts").to_string(index=False))
    print(pd.DataFrame(boot_rows).to_string(index=False))
    print(pd.DataFrame(sub_summary).to_string(index=False))

if __name__ == "__main__":
    main()
