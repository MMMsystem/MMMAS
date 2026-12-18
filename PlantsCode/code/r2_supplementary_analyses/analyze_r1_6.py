from __future__ import annotations
import json
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes, mismatch_only, write_csv, read_csv
from analyze_r1_2 import make_name_map, extract_pedigree_pairs

OUT = ROOT / "results" / "R1-6"
OUT.mkdir(parents=True, exist_ok=True)


def genotype_keys(a1, a2):
    """Unordered diploid multilocus keys, preserving both alleles and missingness."""
    return [tuple(sorted((int(a1[i, l]), int(a2[i, l]))) for l in range(a1.shape[1]))
            for i in range(a1.shape[0])]


def mmmd_table(mismatch):
    n = len(mismatch)
    iu = np.triu_indices(n, 1)
    zero = np.where(mismatch[iu] == 0)[0]
    rows = []
    for flat in zero:
        i, j = int(iu[0][flat]), int(iu[1][flat])
        mask = np.ones(n, dtype=bool)
        mask[[i, j]] = False
        profile_equal = bool(np.allclose(mismatch[i, mask], mismatch[j, mask],
                                         atol=1e-12, equal_nan=True))
        rows.append({"i": i, "j": j, "Mmmd": int(profile_equal)})
    return pd.DataFrame(rows)


def modified_row(a1, a2, i, new_a1, new_a2):
    n, nl = a1.shape
    row = np.zeros(n, dtype=np.int16)
    for l in range(nl):
        x, y = int(new_a1[l]), int(new_a2[l])
        valid = (x >= 0) & (y >= 0) & (a1[:, l] >= 0) & (a2[:, l] >= 0)
        shared = ((x == a1[:, l]) | (x == a2[:, l]) |
                  (y == a1[:, l]) | (y == a2[:, l]))
        row += valid & ~shared
    return row


def main():
    names, _, a1, a2, loci = load_genotypes("cherry")
    n, nl = a1.shape
    mismatch, eligible, valid_n = mismatch_only(a1, a2, int(np.ceil(0.8 * nl)))
    keys = genotype_keys(a1, a2)
    zero = mmmd_table(mismatch)
    zero["SampleID_1"] = [names[i] for i in zero["i"]]
    zero["SampleID_2"] = [names[j] for j in zero["j"]]
    zero["direct_hash"] = [int(keys[i] == keys[j]) for i, j in zip(zero["i"], zero["j"])]
    zero["shared_loci"] = [int(valid_n[i, j]) for i, j in zip(zero["i"], zero["j"])]
    zero["classification_agreement"] = (zero["Mmmd"] == zero["direct_hash"]).astype(int)
    zero["difference_from_direct_hash"] = np.where(
        zero["Mmmd"] != zero["direct_hash"],
        np.where(zero["Mmmd"] == 1, "Mmmd_only", "hash_only"), "none")
    cols = ["i", "j", "SampleID_1", "SampleID_2", "shared_loci", "Mmmd",
            "direct_hash", "classification_agreement", "difference_from_direct_hash"]
    write_csv(zero[cols], OUT / "observed_zero_mismatch_pairs.csv")

    name_to_idx = make_name_map(names)
    ped = extract_pedigree_pairs("cherry", name_to_idx)
    mmmd_lookup = {(r.i, r.j): int(r.Mmmd) for r in zero.itertuples()}
    ped_rows = []
    for r in ped:
        i, j = sorted((r["child_index"], r["parent_index"]))
        m = int(mismatch[i, j])
        if m != 0:
            continue
        hash_dup = int(keys[i] == keys[j])
        ped_rows.append({
            "child": r["child"], "parent": r["parent"], "role": r["role"],
            "record_status": r["cervus_status"], "high_confidence": r["confirmed"],
            "i": i, "j": j, "Mmn": m, "Mmmd": mmmd_lookup.get((i, j), np.nan),
            "direct_hash": hash_dup,
            "known_non_identical_negative_control": int(not hash_dup)
        })
    ped_out = pd.DataFrame(ped_rows)
    write_csv(ped_out, OUT / "documented_parent_offspring_zero_mismatch_controls.csv")

    rng = np.random.default_rng(SEED + 6000)
    perturbation_rows = []
    for ndiff in (0, 1, 2):
        # Sample references independently within each scenario; record all identities.
        refs = rng.choice(n, size=200, replace=False)
        for rep, i in enumerate(refs, start=1):
            i = int(i)
            c1, c2 = a1[i].copy(), a2[i].copy()
            changed = []
            if ndiff:
                positions = [(l, allele) for l in range(nl) for allele in (0, 1)
                             if (a1[i, l] if allele == 0 else a2[i, l]) >= 0]
                chosen = rng.choice(len(positions), size=ndiff, replace=False)
                for pos in chosen:
                    l, allele = positions[int(pos)]
                    arr = c1 if allele == 0 else c2
                    old = int(arr[l])
                    pool = np.unique(np.concatenate([a1[a1[:, l] >= 0, l], a2[a2[:, l] >= 0, l]]))
                    alternatives = pool[pool != old]
                    new = int(rng.choice(alternatives))
                    arr[l] = new
                    changed.append({"locus": loci[l], "allele_position": allele + 1,
                                    "old_code": old, "new_code": new})
            new_key = tuple(sorted((int(c1[l]), int(c2[l]))) for l in range(nl))
            hash_positive = int(new_key == keys[i])
            row = modified_row(a1, a2, i, c1, c2)
            mask = np.ones(n, dtype=bool)
            mask[i] = False
            profile_equal = bool(np.array_equal(row[mask], mismatch[i, mask].astype(np.int16)))
            mmmd_positive = int(row[i] == 0 and profile_equal)
            actual_differences = sum(
                tuple(sorted((int(c1[l]), int(c2[l])))) != tuple(sorted((int(a1[i, l]), int(a2[i, l]))))
                for l in range(nl))
            perturbation_rows.append({
                "scenario": f"controlled_{ndiff}_allele_position_differences",
                "replicate": rep, "reference_index": i, "SampleID": names[i],
                "requested_allele_position_differences": ndiff,
                "realized_diploid_locus_differences": actual_differences,
                "changed_positions": json.dumps(changed, ensure_ascii=False),
                "Mmn_to_original": int(row[i]), "third_party_profile_equal": int(profile_equal),
                "Mmmd_positive": mmmd_positive, "direct_hash_positive": hash_positive,
                "agreement": int(mmmd_positive == hash_positive),
                "outcome": ("both_positive" if mmmd_positive and hash_positive else
                             "Mmmd_only_false_positive" if mmmd_positive else
                             "hash_only_Mmmd_false_negative" if hash_positive else "both_negative")
            })
            # Independent logical checks for the controlled truth.
            assert hash_positive == int(ndiff == 0)
            assert (actual_differences == 0) == (ndiff == 0)
            if ndiff == 0:
                assert mmmd_positive == 1
    perturbations = pd.DataFrame(perturbation_rows)
    write_csv(perturbations, OUT / "controlled_allele_perturbations.csv")
    summary = (perturbations.groupby("scenario", sort=False)
               .agg(n_tests=("replicate", "count"), Mmmd_positive=("Mmmd_positive", "sum"),
                    direct_hash_positive=("direct_hash_positive", "sum"),
                    agreement=("agreement", "mean")).reset_index())
    write_csv(summary, OUT / "controlled_perturbation_summary.csv")

    observed_summary = {
        "N_full_cherry": n, "n_loci": nl, "minimum_shared_loci": int(np.ceil(0.8 * nl)),
        "observed_zero_mismatch_pairs": int(len(zero)),
        "Mmmd_positive_pairs": int(zero["Mmmd"].sum()),
        "direct_hash_positive_pairs_among_zero_mismatch": int(zero["direct_hash"].sum()),
        "classification_agreement_among_zero_mismatch_pairs": float(zero["classification_agreement"].mean()),
        "Mmmd_only_pairs": int(((zero["Mmmd"] == 1) & (zero["direct_hash"] == 0)).sum()),
        "hash_only_pairs": int(((zero["Mmmd"] == 0) & (zero["direct_hash"] == 1)).sum()),
        "Mmmd_positive_pair_names": zero.loc[zero["Mmmd"] == 1, ["SampleID_1", "SampleID_2"]].to_dict("records"),
        "documented_parent_offspring_pairs_with_Mmn0": int(len(ped_out)),
        "documented_non_identical_PO_negative_controls": int(ped_out["known_non_identical_negative_control"].sum()) if len(ped_out) else 0,
        "documented_non_identical_PO_Mmmd_false_positives": int(((ped_out["known_non_identical_negative_control"] == 1) & (ped_out["Mmmd"] == 1)).sum()) if len(ped_out) else 0,
        "documented_non_identical_PO_hash_positives": int(ped_out.loc[ped_out["known_non_identical_negative_control"] == 1, "direct_hash"].sum()) if len(ped_out) else 0,
        "direct_hash_definition": "unordered allele pair at every locus; missing calls remain explicit -1/-1 values",
        "Mmmd_definition": "Mmn=0 plus identical mismatch counts against every third-party accession",
        "literature_scope": "Reim et al. (2023), Plants 12:205, DOI 10.3390/plants12010205: the main text reports 100% identical allelic patterns for Querfurter Königskirsche and Büttners Rote Knorpelkirsche, while warning that phenotype-differentiated accessions may be false duplications. No claim of independently verified synonymy or supplementary-table allele recount is made here.",
        "interpretation": "Mmmd is an ancillary summary of the same mismatch matrix; direct multilocus genotype comparison is the simpler confirmation method. No speed or reliability advantage is claimed."
    }
    (OUT / "r1_6_summary.json").write_text(json.dumps(observed_summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(observed_summary, ensure_ascii=False, indent=2))
    print(summary.to_string(index=False))
    if len(ped_out):
        print(ped_out.to_string(index=False))


if __name__ == "__main__":
    main()
