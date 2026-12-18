"""Reviewer 1 R1-1: Mzmp versus independent similarity/relatedness centrality.

Primary analysis: species-pure subsets; full sets are sensitivity analyses.
All pairwise metrics use the same >=80% shared-locus eligibility rule.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from relatedness import qg_matrix, wang_matrix

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
SEED = 20261209
N_BOOT = 2000
N_SUB = 200
DROP = {
    "apple": ["Malus xrobusta 5", "Malus xfloribunda 821"],
    "cherry": ["Prunus incisa E621", "Prunus mahaleb SL 64", "Prunus nipponica F1292"],
}
LABEL = {"apple": "Apple", "cherry": "Sweet cherry"}


def load_genotypes(species):
    filename = "apple_15SSR.csv" if species == "apple" else "cherry_13SSR.csv"
    fname = "apple_15SSR_1085_genotypes.csv" if species == "apple" else "cherry_13SSR_383_genotypes.csv"
    path = ROOT / "data" / "genotypes" / fname
    df = pd.read_csv(path, encoding="latin1")
    genotype_names = df.iloc[:, 0].astype(str).tolist()
    assert len(genotype_names) == len(set(genotype_names)), "Duplicate genotype IDs"
    numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float, copy=True)
    numeric[~np.isfinite(numeric) | (numeric <= 0)] = -1
    numeric = numeric.astype(np.int32)
    a1 = numeric[:, 0::2].copy()
    a2 = numeric[:, 1::2].copy()
    loci = [c.rsplit("_", 1)[0] for c in df.columns[1::2]]
    # Recode within locus to consecutive non-negative integers.
    for l in range(a1.shape[1]):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.unique(np.concatenate([a1[valid, l], a2[valid, l]]))
        mapping = np.full(int(alleles.max()) + 1, -1, dtype=np.int32)
        mapping[alleles] = np.arange(len(alleles))
        for arr in (a1, a2):
            old = arr[:, l].copy()
            arr[:, l] = -1
            arr[valid, l] = mapping[old[valid]]
    return genotype_names, a1, a2, loci


def pairwise_matrices(a1, a2, min_shared):
    """Return QC Mendelian mismatches and D_PS under a common missing rule."""
    n, nl = a1.shape
    shared = np.zeros((n, n), dtype=np.int8)
    valid_n = np.zeros((n, n), dtype=np.int8)
    incompat_n = np.zeros((n, n), dtype=np.int8)
    for l in range(nl):
        a, b = a1[:, l], a2[:, l]
        valid = (a >= 0) & (b >= 0)
        pair_valid = valid[:, None] & valid[None, :]
        raw = (
            (a[:, None] == a[None, :]).astype(np.int8)
            + (a[:, None] == b[None, :]).astype(np.int8)
            + (b[:, None] == a[None, :]).astype(np.int8)
            + (b[:, None] == b[None, :]).astype(np.int8)
        )
        # Identical genotypes share two alleles. Otherwise the four allele
        # comparisons count 0 (no shared allele) or 1 (one shared allele);
        # raw=2 for homozygote/heterozygote pairs still means only one shared.
        identical = (
            ((a[:, None] == a[None, :]) & (b[:, None] == b[None, :]))
            | ((a[:, None] == b[None, :]) & (b[:, None] == a[None, :]))
        ) & pair_valid
        shared_locus = np.where(identical, 2, np.minimum(raw, 1)).astype(np.int8)
        shared += shared_locus * pair_valid
        valid_n += pair_valid
        incompat_n += pair_valid & (raw == 0)
    eligible = valid_n >= min_shared
    np.fill_diagonal(eligible, False)
    mismatch = incompat_n.astype(float)
    mismatch[~eligible] = np.nan
    similarity = np.divide(
        shared.astype(float), 2.0 * valid_n,
        out=np.full((n, n), np.nan), where=eligible,
    )
    dps = 1.0 - similarity
    # Ineligible pairs have no network edge (zero weight), not NaN weights.
    similarity[~eligible] = 0.0
    np.fill_diagonal(similarity, 0.0)
    np.fill_diagonal(dps, 0.0)
    return mismatch, dps, similarity, eligible, valid_n


def basic_metrics(mismatch):
    return {
        "Mmin": np.nanmin(mismatch, axis=1).astype(int),
        "Mmax": np.nanmax(mismatch, axis=1).astype(int),
        "Mavg": np.round(np.nanmean(mismatch, axis=1), 2),
        "Mzmp": np.nansum(mismatch == 0, axis=1).astype(int),
    }


def verify_mapping(species, genotype_names, a1, a2):
    """Map by row only after all original metrics and zero-pair lists agree."""
    basic_dir = "Apple_full1085" if species == "apple" else "Cherry_full383"
    basic = pd.read_csv(ROOT / "data" / "mmm_outputs" / basic_dir / "MMM_basic.csv", encoding="utf-8-sig")
    basic_names = basic.iloc[:, 0].astype(str).tolist()
    n = len(genotype_names)
    assert len(basic_names) == n, f"{species}: unequal sample counts"
    mismatch, _, _, eligible, _ = pairwise_matrices(a1, a2, min_shared=1)
    calculated = basic_metrics(mismatch)
    comparisons = {}
    for key in ("Mmin", "Mmax", "Mavg", "Mzmp"):
        expected = basic[key].to_numpy(dtype=float)
        observed = calculated[key].astype(float)
        comparisons[key] = bool(np.array_equal(expected, observed))
    list_matches = []
    for i in range(n):
        expected = "" if pd.isna(basic.iloc[i, 6]) else str(basic.iloc[i, 6])
        observed = ",".join(basic_names[j] for j in range(n) if j != i and eligible[i, j] and mismatch[i, j] == 0)
        list_matches.append(expected == observed)
    comparisons["Mzmp_list"] = bool(all(list_matches))
    if not all(comparisons.values()):
        failed = {k: v for k, v in comparisons.items() if not v}
        raise AssertionError(f"{species}: mapping verification failed; stop: {failed}")
    mapping = pd.DataFrame({
        "species": species,
        "source_row_1based": np.arange(1, n + 1),
        "genotype_id": genotype_names,
        "basic_id": basic_names,
        "name_exact_match": np.array(genotype_names) == np.array(basic_names),
        "Mmin_verified": comparisons["Mmin"],
        "Mmax_verified": comparisons["Mmax"],
        "Mavg_verified": comparisons["Mavg"],
        "Mzmp_verified": comparisons["Mzmp"],
        "Mzmp_list_verified": comparisons["Mzmp_list"],
        "verification_status": "PASS_all_metrics_and_zero_pair_lists",
    })
    mapping.to_csv(RESULTS / f"{species}_sample_id_mapping.csv", index=False, encoding="utf-8-sig")
    return basic_names, {
        "n": n,
        "exact_name_matches": int(mapping["name_exact_match"].sum()),
        "verified_encoding_differences": int((~mapping["name_exact_match"]).sum()),
        "metric_and_list_comparisons": comparisons,
        "status": "PASS",
    }


def eigenvector_centrality(weight):
    """Deterministic power iteration for a nonnegative weighted network."""
    n = weight.shape[0]
    v = np.full(n, 1 / np.sqrt(n))
    for iteration in range(1, 10001):
        new = weight @ v
        norm = np.linalg.norm(new)
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("Eigenvector iteration failed")
        new /= norm
        if new @ v < 0:
            new *= -1
        if np.max(np.abs(new - v)) < 1e-12:
            return new, iteration
        v = new
    raise RuntimeError("Eigenvector iteration did not converge in 10000 iterations")


def correlations(x, y):
    good = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[good], np.asarray(y)[good]
    rho = stats.spearmanr(x, y).statistic
    tau = stats.kendalltau(x, y).statistic
    pearson = stats.pearsonr(x, y).statistic
    return int(good.sum()), float(rho), float(tau), float(pearson)


def bootstrap_spearman(x, y, seed):
    rng = np.random.default_rng(seed)
    n = len(x)
    values = np.empty(N_BOOT)
    for b in range(N_BOOT):
        idx = rng.integers(0, n, n)
        xr = stats.rankdata(x[idx])
        yr = stats.rankdata(y[idx])
        if np.std(xr) == 0 or np.std(yr) == 0:
            values[b] = np.nan
        else:
            values[b] = np.corrcoef(xr, yr)[0, 1]
    return float(np.nanpercentile(values, 2.5)), float(np.nanpercentile(values, 97.5)), int(np.isfinite(values).sum())


def analyze_set(species, set_name, indices, basic_names, a1, a2, loci):
    start = time.time()
    names = [basic_names[i] for i in indices]
    x1, x2 = a1[indices], a2[indices]
    n = len(indices)
    nl = x1.shape[1]
    min_shared = int(np.ceil(0.8 * nl))
    mismatch, dps, similarity, eligible, valid_n = pairwise_matrices(x1, x2, min_shared)
    metrics = basic_metrics(mismatch)
    strength = similarity.sum(axis=1)
    mean_strength = strength / (n - 1)
    eigen, iterations = eigenvector_centrality(similarity)
    rw, phi, delta = wang_matrix(x1, x2, eligible)
    rqg = qg_matrix(x1, x2, eligible)
    for name, matrix in (("Wang_r", rw), ("Wang_phi", phi), ("Wang_Delta", delta), ("QG_r", rqg)):
        assert np.allclose(matrix, matrix.T, equal_nan=True), f"{name} asymmetric"
    assert np.isfinite(rw[eligible]).all(), "Undefined Wang estimates among eligible pairs"
    rw_pos = np.maximum(rw, 0)
    rw_pos[~np.isfinite(rw_pos)] = 0
    qg_pos = np.maximum(rqg, 0)
    qg_pos[~np.isfinite(qg_pos)] = 0
    per_sample = pd.DataFrame({
        "species": species,
        "set": set_name,
        "SampleID": names,
        "N": n,
        "n_loci": nl,
        "minimum_shared_loci": min_shared,
        "Mmin_QC": metrics["Mmin"],
        "Mmax_QC": metrics["Mmax"],
        "Mavg_QC": metrics["Mavg"],
        "Mzmp_QC": metrics["Mzmp"],
        "Mzmp_rate_QC": metrics["Mzmp"] / (n - 1),
        "eligible_pair_count": eligible.sum(axis=1),
        "DPS_strength": strength,
        "DPS_mean_strength": mean_strength,
        "DPS_eigenvector_centrality": eigen,
        "Wang_r_signed_mean": np.nanmean(rw, axis=1),
        "Wang_positive_strength": rw_pos.sum(axis=1),
        "Wang_phi_mean": np.nanmean(phi, axis=1),
        "Wang_Delta_mean": np.nanmean(delta, axis=1),
        "QG_r_signed_mean": np.nanmean(rqg, axis=1),
        "QG_positive_strength": qg_pos.sum(axis=1),
    })
    per_sample.to_csv(RESULTS / f"{species}_{set_name}_per_sample.csv", index=False, encoding="utf-8-sig")
    # Reproducible matrices; SampleID order is exactly the per-sample CSV order.
    np.savez_compressed(
        RESULTS / f"{species}_{set_name}_pairwise_matrices.npz",
        SampleID=np.array(names), DPS=dps, eligible=eligible,
        shared_loci=valid_n, Wang_r=rw, Wang_phi=phi, Wang_Delta=delta, QG_r=rqg,
    )
    endpoints = [
        ("DPS_strength", strength, True),
        ("DPS_mean_strength", mean_strength, False),
        ("DPS_eigenvector_centrality", eigen, False),
        ("Wang_positive_strength", rw_pos.sum(axis=1), True),
        ("Wang_r_signed_mean", np.nanmean(rw, axis=1), False),
        ("QG_positive_strength", qg_pos.sum(axis=1), False),
        ("QG_r_signed_mean", np.nanmean(rqg, axis=1), False),
    ]
    correlation_rows = []
    for endpoint, values, primary in endpoints:
        nn, rho, tau, pearson = correlations(metrics["Mzmp"], values)
        row = {
            "species": species, "set": set_name, "x": "Mzmp_QC", "y": endpoint,
            "N": nn, "Spearman_rho": rho, "Kendall_tau_b": tau, "Pearson_r": pearson,
            "primary_endpoint": primary, "bootstrap_replicates": N_BOOT if primary else 0,
            "Spearman_CI95_low": np.nan, "Spearman_CI95_high": np.nan,
        }
        if primary:
            low, high, valid_boot = bootstrap_spearman(metrics["Mzmp"], values, SEED + len(correlation_rows) + n)
            row.update(Spearman_CI95_low=low, Spearman_CI95_high=high, bootstrap_replicates=valid_boot)
        correlation_rows.append(row)
    iu = np.triu_indices(n, 1)
    pair_eligible = eligible[iu]
    pair_rho_dps_wang = stats.spearmanr((1 - dps[iu][pair_eligible]), rw[iu][pair_eligible]).statistic
    summary = {
        "species": species, "set": set_name, "N": n, "L": nl,
        "minimum_shared_loci": min_shared,
        "total_pairs": n * (n - 1) // 2,
        "eligible_pairs": int(pair_eligible.sum()),
        "excluded_pairs": int((~pair_eligible).sum()),
        "excluded_pair_percent": float(100 * (~pair_eligible).mean()),
        "Mzmp_zero_n": int((metrics["Mzmp"] == 0).sum()),
        "Mzmp_zero_percent": float(100 * (metrics["Mzmp"] == 0).mean()),
        "Mzmp_max": int(metrics["Mzmp"].max()),
        "DPS_eigenvector_iterations": iterations,
        "Wang_r_pair_min": float(np.nanmin(rw)),
        "Wang_r_pair_max": float(np.nanmax(rw)),
        "Wang_r_pair_mean": float(np.nanmean(rw)),
        "QG_undefined_eligible_pairs": int((~np.isfinite(rqg[iu][pair_eligible])).sum()),
        "pairwise_Spearman_DPS_similarity_vs_Wang_r": float(pair_rho_dps_wang),
        "runtime_seconds": time.time() - start,
    }
    print("ANALYZED", json.dumps(summary, ensure_ascii=False), flush=True)
    return per_sample, correlation_rows, summary


def subsampling(species, indices, a1, a2):
    """Eighty-percent without-replacement recalculation; all inputs rebuilt."""
    rng = np.random.default_rng(SEED + (0 if species == "apple" else 10000))
    rows = []
    for rep in range(N_SUB):
        subset = np.sort(rng.choice(indices, size=int(np.floor(0.8 * len(indices))), replace=False))
        x1, x2 = a1[subset], a2[subset]
        n = len(subset)
        min_shared = int(np.ceil(0.8 * x1.shape[1]))
        mismatch, _, similarity, eligible, _ = pairwise_matrices(x1, x2, min_shared)
        mzmp_rate = np.nansum(mismatch == 0, axis=1) / (n - 1)
        rw, _, _ = wang_matrix(x1, x2, eligible)
        rw_pos = np.maximum(rw, 0)
        rw_pos[~np.isfinite(rw_pos)] = 0
        row = {"species": species, "set": "species_pure", "replicate": rep + 1, "N": n}
        for endpoint, values in (("DPS_strength", similarity.sum(axis=1)), ("Wang_positive_strength", rw_pos.sum(axis=1))):
            nn, rho, tau, pearson = correlations(mzmp_rate, values)
            row[f"{endpoint}_Spearman_rho"] = rho
            row[f"{endpoint}_Kendall_tau_b"] = tau
            row[f"{endpoint}_Pearson_r"] = pearson
        rows.append(row)
        if (rep + 1) % 10 == 0:
            print(f"SUBSAMPLE {species} {rep + 1}/{N_SUB}", flush=True)
    return rows


def main():
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    validation = json.loads((RESULTS / "relatedness_validation.json").read_text(encoding="utf-8"))
    assert validation["status"] == "PASS", "Relatedness validation has not passed"
    all_samples, all_corr, all_summaries = [], [], []
    mapping_reports = {}
    pure_indices = {}
    data = {}
    for species in ("apple", "cherry"):
        genotype_names, a1, a2, loci = load_genotypes(species)
        basic_names, mapping_report = verify_mapping(species, genotype_names, a1, a2)
        mapping_reports[species] = mapping_report
        data[species] = (a1, a2)
        pure = np.array([i for i, name in enumerate(basic_names) if name not in DROP[species]], dtype=int)
        pure_indices[species] = pure
        for set_name, indices in (("species_pure", pure), ("full", np.arange(len(basic_names)))):
            samples, corr, summary = analyze_set(species, set_name, indices, basic_names, a1, a2, loci)
            all_samples.append(samples)
            all_corr.extend(corr)
            all_summaries.append(summary)
    pd.concat(all_samples, ignore_index=True).to_csv(RESULTS / "per_sample_all_sets.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(all_corr).to_csv(RESULTS / "correlation_summary.csv", index=False, encoding="utf-8-sig")
    sub_rows = []
    for species in ("apple", "cherry"):
        a1, a2 = data[species]
        sub_rows.extend(subsampling(species, pure_indices[species], a1, a2))
    sub = pd.DataFrame(sub_rows)
    sub.to_csv(RESULTS / "subsampling_80pct_200_replicates.csv", index=False, encoding="utf-8-sig")
    sub_summary_rows = []
    for species in ("apple", "cherry"):
        group = sub[sub["species"] == species]
        for endpoint in ("DPS_strength", "Wang_positive_strength"):
            for metric in ("Spearman_rho", "Kendall_tau_b", "Pearson_r"):
                values = group[f"{endpoint}_{metric}"].to_numpy()
                sub_summary_rows.append({
                    "species": species, "set": "species_pure", "endpoint": endpoint,
                    "metric": metric, "replicates": len(values), "mean": np.mean(values),
                    "sd": np.std(values, ddof=1), "median": np.median(values),
                    "percentile_2.5": np.percentile(values, 2.5),
                    "percentile_97.5": np.percentile(values, 97.5),
                    "min": np.min(values), "max": np.max(values),
                })
    pd.DataFrame(sub_summary_rows).to_csv(RESULTS / "subsampling_summary.csv", index=False, encoding="utf-8-sig")
    report = {
        "analysis": "Reviewer 1 R1-1: Mzmp versus independent D_PS and molecular-relatedness centrality",
        "seed": SEED, "bootstrap_replicates": N_BOOT, "subsampling_replicates_per_species": N_SUB,
        "primary_analysis": "species_pure", "sensitivity_analysis": "full",
        "missing_rule": "eligible when shared called loci >= ceil(0.8*L), for Mzmp, D_PS, Wang and QG",
        "D_PS": "1 - sum_l(shared alleles)/(2*shared called loci); similarity=1-D_PS",
        "relatedness": "Wang 2002 primary; Queller-Goodnight 1989 sensitivity; signed values retained",
        "positive_strength": "sum_j max(0,r_ij), only for explicitly positive-relatedness subnetwork",
        "correlations": "Spearman primary; Kendall tau-b and Pearson supplementary; percentile accession bootstrap 95% intervals",
        "subsampling": "200 independent 80% without-replacement subsets; rebuild Mzmp, allele frequencies, D_PS network and Wang relatedness",
        "mapping_verification": mapping_reports,
        "set_summaries": all_summaries,
        "software": {"python": __import__("sys").version, "numpy": np.__version__, "pandas": pd.__version__, "scipy": __import__("scipy").__version__},
        "status": "PASS",
    }
    (RESULTS / "analysis_results.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print("ALL_ANALYSES_PASS", flush=True)


if __name__ == "__main__":
    main()
