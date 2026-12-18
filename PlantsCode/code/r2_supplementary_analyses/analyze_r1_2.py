from __future__ import annotations
import json, re, unicodedata, difflib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from mmm_core import ROOT, SEED, load_genotypes, pure_indices, pairwise_matrices, write_csv, read_csv

OUT = ROOT / "results" / "R1-2"
OUT.mkdir(parents=True, exist_ok=True)


def norm_name(value):
    if pd.isna(value):
        return ""
    s = str(value).casefold().strip()
    # S3 uses German transliterations (ue/oe/ae), whereas the genotype table
    # uses Unicode umlauts; harmonise these before removing diacritics.
    s = s.replace("ue", "ü").replace("oe", "ö").replace("ae", "ä")
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.replace("ß", "ss").replace("×", "x")
    return re.sub(r"[^a-z0-9]+", "", s)


class NameMap(dict):
    """Exact matching followed by a conservative, unique fuzzy encoding match."""
    def get(self, key, default=None):
        if key in self:
            return super().get(key, default)
        if not key:
            return default
        scored = sorted(((difflib.SequenceMatcher(None, key, candidate).ratio(), candidate)
                         for candidate in self.keys()), reverse=True)
        if not scored:
            return default
        best, candidate = scored[0]
        second = scored[1][0] if len(scored) > 1 else 0.0
        if best >= 0.80 and best - second >= 0.02:
            return super().get(candidate, default)
        return default


def make_name_map(names):
    return NameMap({norm_name(name): i for i, name in enumerate(names)})


def individual_covariates(a1, a2):
    n, nl = a1.shape
    hobs = np.full(n, np.nan)
    mcaf = np.full(n, np.nan)
    called = np.full(n, 0, dtype=int)
    for l in range(nl):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.concatenate([a1[valid, l], a2[valid, l]])
        p = np.bincount(alleles) / len(alleles)
        called += valid
        h = np.full(n, np.nan)
        h[valid] = (a1[valid, l] != a2[valid, l]).astype(float)
        hobs = np.nansum(np.vstack([hobs, h]), axis=0) if l else h
        freq = np.full(n, np.nan)
        freq[valid] = (p[a1[valid, l]] + p[a2[valid, l]]) / 2
        mcaf = np.nansum(np.vstack([mcaf, freq]), axis=0) if l else freq
    hobs /= called
    mcaf /= called
    return hobs, mcaf, called


def boot_spearman(x, y, seed, nboot=2000):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    rng = np.random.default_rng(seed)
    vals = np.full(nboot, np.nan)
    for b in range(nboot):
        idx = rng.integers(0, len(x), len(x))
        xr, yr = stats.rankdata(x[idx]), stats.rankdata(y[idx])
        if np.std(xr) > 0 and np.std(yr) > 0:
            vals[b] = np.corrcoef(xr, yr)[0, 1]
    return np.nanpercentile(vals, 2.5), np.nanpercentile(vals, 97.5), int(np.isfinite(vals).sum())


def auc_high_for_po(po_values, other_values):
    po_values = np.asarray(po_values, float)
    other_values = np.asarray(other_values, float)
    po_values = po_values[np.isfinite(po_values)]
    other_values = other_values[np.isfinite(other_values)]
    if not len(po_values) or not len(other_values):
        return np.nan
    # P(PO > other) + 0.5 P(tie), computed from ranks without a large cross-product.
    combined = np.concatenate([po_values, other_values])
    ranks = stats.rankdata(combined)
    u = ranks[:len(po_values)].sum() - len(po_values)*(len(po_values)+1)/2
    return float(u / (len(po_values)*len(other_values)))


def extract_pedigree_pairs(species, name_to_idx):
    book = ROOT / "data" / "ground_truth" / "apple_cherry_recorded_pedigrees_S3.xlsx"
    records = []
    if species == "apple":
        df = pd.read_excel(book, sheet_name="253 381 apple")
        for _, row in df.iterrows():
            child = row["Name"]
            status = str(row["CERVUS"])
            for role, col in [("mother", "CERVUS moehter"), ("father", "CERVUS father")]:
                parent = row[col]
                if pd.isna(parent):
                    continue
                confirmed = ((status == "both parents confirmed") or
                             (status == f"{role} confirmed") or
                             (status == f"{role} confirmed/{'father' if role == 'mother' else 'mother'} rejected"))
                ci, pi = name_to_idx.get(norm_name(child)), name_to_idx.get(norm_name(parent))
                if ci is not None and pi is not None and ci != pi:
                    records.append({"child": child, "parent": parent, "child_index": ci, "parent_index": pi,
                                    "role": role, "cervus_status": status, "confirmed": confirmed})
    else:
        df = pd.read_excel(book, sheet_name="Cherry")
        for _, row in df.iterrows():
            child = row["Cultivar Name"]
            for role, col in [("mother", "Assumed Mother"), ("father", "Assumed Father")]:
                parent = row[col]
                if pd.isna(parent):
                    continue
                ci, pi = name_to_idx.get(norm_name(child)), name_to_idx.get(norm_name(parent))
                if ci is not None and pi is not None and ci != pi:
                    records.append({"child": child, "parent": parent, "child_index": ci, "parent_index": pi,
                                    "role": role, "cervus_status": f"{row['confidence']}; Trio Confidence={row['Trio Confidence']}",
                                    "confirmed": str(row["Trio Confidence"]).strip() == "+"})
    # Same parent-child pair can occur only once; retain the most confident record.
    unique = {}
    for r in records:
        key = tuple(sorted((r["child_index"], r["parent_index"])))
        if key not in unique or r["confirmed"]:
            unique[key] = r
    return list(unique.values())


def cox_orange(names, mismatch, name_to_idx):
    ci = name_to_idx[norm_name("Cox Orange")]
    ped = pd.read_excel(ROOT / "data/ground_truth/apple_cherry_recorded_pedigrees_S3.xlsx", sheet_name="253 381 apple")
    ped["key"] = ped["Name"].map(norm_name)
    ped_names = set(ped["key"])
    mother = ped["CERVUS moehter"].map(norm_name)
    father = ped["CERVUS father"].map(norm_name)
    direct = set(ped.loc[(mother == norm_name("Cox Orange")) | (father == norm_name("Cox Orange")), "key"])
    grand = set(ped.loc[mother.isin(direct) | father.isin(direct), "key"]) - direct
    cox_rows = ped[ped["key"] == norm_name("Cox Orange")]
    parents = set()
    if len(cox_rows):
        parents = {norm_name(cox_rows.iloc[0]["CERVUS moehter"]), norm_name(cox_rows.iloc[0]["CERVUS father"])} - {""}
    partners = np.where(mismatch[ci] == 0)[0]
    rows = []
    for j in partners:
        key = norm_name(names[j])
        relation = ("direct_offspring" if key in direct else "grand_offspring" if key in grand else
                    "parent" if key in parents else "in_pedigree_other" if key in ped_names else "not_in_pedigree")
        rows.append({"SampleID": names[j], "normalized_name": key, "relation": relation})
    detail = pd.DataFrame(rows)
    counts = detail["relation"].value_counts().to_dict()
    return detail, {
        "zero_mismatch_partners": int(len(partners)),
        "in_pedigree_table": int(sum(k != "not_in_pedigree" for k in detail["relation"])),
        "documented_direct_offspring": int(counts.get("direct_offspring", 0)),
        "documented_grand_offspring": int(counts.get("grand_offspring", 0)),
        "documented_parent": int(counts.get("parent", 0)),
        "documented_relatives_total": int(sum(counts.get(k, 0) for k in ["direct_offspring", "grand_offspring", "parent"])),
        "interpretation_limit": "S3 records cover documented relationships only; absence from S3 is not evidence of unrelatedness."
    }


def main():
    all_covariates, corr_rows, ped_summaries, pair_outputs = [], [], {}, []
    for si, species in enumerate(["apple", "cherry"]):
        names, genotype_names, a1, a2, loci = load_genotypes(species)
        pure = pure_indices(names, species)
        names_p = [names[i] for i in pure]
        a1p, a2p = a1[pure], a2[pure]
        n, nl = a1p.shape
        mm, dps, similarity, eligible, valid_n = pairwise_matrices(a1p, a2p, int(np.ceil(.8*nl)))
        ref = read_csv(ROOT / "results" / f"{species}_species_pure_per_sample.csv")
        assert ref["SampleID"].tolist() == names_p
        assert np.array_equal(np.nansum(mm == 0, axis=1), ref["Mzmp_QC"].to_numpy())
        npz = np.load(ROOT / "results" / f"{species}_species_pure_pairwise_matrices.npz")
        assert np.array_equal(npz["SampleID"].astype(str), np.array(names_p))
        assert np.array_equal(npz["eligible"], eligible)
        wang = npz["Wang_r"]
        hobs, mcaf, called = individual_covariates(a1p, a2p)
        dps_mean = np.nanmean(np.where(np.eye(n, dtype=bool), np.nan, dps), axis=1)
        data = ref.copy()
        data["Hobs"] = hobs
        data["mean_carried_allele_frequency"] = mcaf
        data["called_loci"] = called
        data["DPS_mean_distance"] = dps_mean
        all_covariates.append(data)
        xmap = {"Mmin": data["Mmin_QC"], "Mavg": data["Mavg_QC"], "Mzmp": data["Mzmp_QC"],
                "Mzmp_rate": data["Mzmp_rate_QC"]}
        ymap = {"Hobs": hobs, "mean_carried_allele_frequency": mcaf,
                "DPS_mean_distance": dps_mean, "Wang_r_signed_mean": data["Wang_r_signed_mean"]}
        for xn, x in xmap.items():
            for yn, y in ymap.items():
                lo, hi, nb = boot_spearman(x, y, SEED + si*1000 + len(corr_rows))
                corr_rows.append({"species": species, "N": n, "index": xn, "covariate": yn,
                                  "Spearman_rho": stats.spearmanr(x, y).statistic,
                                  "Spearman_CI95_low": lo, "Spearman_CI95_high": hi,
                                  "Pearson_r": stats.pearsonr(x, y).statistic,
                                  "bootstrap_replicates": nb})
        name_to_idx = make_name_map(names_p)
        ped_pairs = extract_pedigree_pairs(species, name_to_idx)
        iu = np.triu_indices(n, 1)
        mmv, dpsv, wv = mm[iu], 1-dps[iu], wang[iu]
        po_mask = np.zeros(len(mmv), dtype=bool)
        out_pairs = []
        for r in ped_pairs:
            i, j = sorted((r["child_index"], r["parent_index"]))
            flat = (i*(2*n-i-1))//2 + (j-i-1)
            assert iu[0][flat] == i and iu[1][flat] == j
            po_mask[flat] = True
            out_pairs.append({"species": species, "child": r["child"], "parent": r["parent"],
                              "role": r["role"], "record_status": r["cervus_status"], "high_confidence": r["confirmed"],
                              "Mmn": mm[i,j], "DPS_similarity": 1-dps[i,j], "Wang_r": wang[i,j]})
        pair_outputs.extend(out_pairs)
        other = ~po_mask & np.isfinite(mmv)
        po = po_mask & np.isfinite(mmv)
        ped_summaries[species] = {
            "N": n, "matched_recorded_parent_offspring_pairs": int(po.sum()),
            "high_confidence_pairs": int(sum(r["high_confidence"] for r in out_pairs)),
            "PO_Mmn0_rate": float(np.mean(mmv[po] == 0)),
            "PO_Mmn_le1_rate": float(np.mean(mmv[po] <= 1)),
            "other_pairs_Mmn0_rate_descriptive_not_unrelated": float(np.mean(mmv[other] == 0)),
            "PO_median_Mmn": float(np.median(mmv[po])),
            "other_median_Mmn": float(np.median(mmv[other])),
            "PO_median_Wang_r": float(np.nanmedian(wv[po])),
            "other_median_Wang_r": float(np.nanmedian(wv[other])),
            "AUC_minus_Mmn_PO_vs_other": auc_high_for_po(-mmv[po], -mmv[other]),
            "AUC_DPS_similarity_PO_vs_other": auc_high_for_po(dpsv[po], dpsv[other]),
            "AUC_Wang_r_PO_vs_other": auc_high_for_po(wv[po], wv[other]),
            "limitation": "S3 is an external pedigree compilation, not an error-free truth set; non-PO pairs are not proven unrelated."
        }
        if species == "apple":
            cox_detail, cox_summary = cox_orange(names_p, mm, name_to_idx)
            write_csv(cox_detail, OUT / "cox_orange_zero_partner_pedigree.csv")
            ped_summaries["Cox_Orange"] = cox_summary
    write_csv(pd.concat(all_covariates, ignore_index=True), OUT / "accession_covariates.csv")
    write_csv(pd.DataFrame(corr_rows), OUT / "index_covariate_correlations.csv")
    write_csv(pd.DataFrame(pair_outputs), OUT / "documented_parent_offspring_pairs.csv")
    (OUT / "pedigree_validation_summary.json").write_text(json.dumps(ped_summaries, ensure_ascii=False, indent=2), encoding="utf-8")
    # Independently reproduce the two archived CERVUS denominators from S3.
    apple_book = ROOT / "data/ground_truth" / "apple_cherry_recorded_pedigrees_S3.xlsx"
    raw = pd.read_excel(apple_book, sheet_name="253 381 apple")
    confirmed = [r for r in extract_pedigree_pairs("apple", make_name_map(load_genotypes("apple")[0])) if r["confirmed"]]
    cervus = {"S3_matched_confirmed_parent_offspring_pairs": len(confirmed)}
    summary_sheet = pd.read_excel(apple_book, sheet_name="apple")
    cervus["archived_confirmed_total_cell"] = int(summary_sheet.iloc[16, 1])
    cervus["archived_confirmed_Mmn_le1_cell_sum"] = int(summary_sheet.iloc[16, 3]) + int(summary_sheet.iloc[16, 4])
    cervus["note"] = "326/335 = 97.31% is sensitivity among archived confirmed pairs; 326/327 = 99.69% is restricted-candidate precision, not collection-wide precision."
    (OUT / "cervus_scope_verification.json").write_text(json.dumps(cervus, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(corr_rows).to_string(index=False))
    print(json.dumps(ped_summaries, ensure_ascii=False, indent=2))
    print(json.dumps(cervus, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
