from __future__ import annotations
import itertools
import json
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import minimum_spanning_tree
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score
from mmm_core import ROOT, SEED, load_genotypes, pure_indices, pairwise_matrices, write_csv

OUT = ROOT / "results" / "R1-7"
OUT.mkdir(parents=True, exist_ok=True)
SEEDS = [SEED + 7000 + i for i in range(20)]
K_VALUES = [2, 3, 4, 5]


def pcoa(distance, variance_target=0.90):
    """Classical PCoA on complete nonnegative distances; retain positive axes only."""
    n = len(distance)
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ (distance ** 2) @ j
    b = (b + b.T) / 2
    eig, vec = np.linalg.eigh(b)
    order = np.argsort(eig)[::-1]
    eig, vec = eig[order], vec[:, order]
    pos = eig > max(eig[0] * 1e-12, 1e-12)
    eig_pos, vec_pos = eig[pos], vec[:, pos]
    cumulative = np.cumsum(eig_pos) / eig_pos.sum()
    n_axes = int(np.searchsorted(cumulative, variance_target) + 1)
    coordinates = vec_pos[:, :n_axes] * np.sqrt(eig_pos[:n_axes])
    diagnostics = {
        "positive_axes_available": int(pos.sum()),
        "negative_eigenvalue_axes": int(np.sum(eig < -max(eig[0] * 1e-12, 1e-12))),
        "axes_retained": n_axes,
        "positive_eigenvalue_fraction_retained": float(cumulative[n_axes - 1]),
        "first_five_positive_eigenvalue_fraction": float(min(5, len(eig_pos)) and eig_pos[:5].sum() / eig_pos.sum()),
        "minimum_eigenvalue": float(eig.min()),
        "note": "PCoA uses the corrected DPS; KMeans is exploratory and is not STRUCTURE or DAPC."
    }
    return coordinates, diagnostics


def complete_distance_subset(distance, eligible, names):
    """Remove the smallest greedy vertex cover of any ineligible-pair graph."""
    remaining = np.arange(len(names))
    removed = []
    while True:
        bad = np.argwhere(np.triu(~eligible[np.ix_(remaining, remaining)], 1))
        if not len(bad):
            break
        # Pick the accession with greatest current ineligible degree; deterministic tie break.
        local_degrees = np.zeros(len(remaining), dtype=int)
        for u, v in bad:
            local_degrees[u] += 1
            local_degrees[v] += 1
        drop_local = int(np.argmax(local_degrees))
        removed.append(names[remaining[drop_local]])
        remaining = np.delete(remaining, drop_local)
    return remaining, removed


def main():
    outputs = {"design": {
        "seed_list": SEEDS, "k_values": K_VALUES, "n_seeds": len(SEEDS),
        "method": "Species-pure subsets; corrected DPS=1-shared alleles/(2*shared called loci); complete eligible-pair subset; classical PCoA; KMeans over positive axes covering 90% positive eigenvalue mass.",
        "scope": "Exploratory mismatch-based classification only; no STRUCTURE/DAPC equivalence, breeding value, conservation priority, or lineage-bridge inference."
    }, "species": {}}
    all_solutions, hub_rows, stability_rows = [], [], []
    for species in ["apple", "cherry"]:
        names_all, _, a1_all, a2_all, loci = load_genotypes(species)
        pure = pure_indices(names_all, species)
        names = [names_all[i] for i in pure]
        a1, a2 = a1_all[pure], a2_all[pure]
        mismatch, dps, similarity, eligible, valid_n = pairwise_matrices(a1, a2, int(np.ceil(0.8 * len(loci))))
        keep, removed = complete_distance_subset(dps, eligible, names)
        kept_names = [names[i] for i in keep]
        distance = dps[np.ix_(keep, keep)]
        assert np.isfinite(distance).all()
        assert np.allclose(distance, distance.T) and np.allclose(np.diag(distance), 0)
        coordinates, diagnostics = pcoa(distance)
        solutions = np.zeros((len(K_VALUES), len(SEEDS), len(keep)), dtype=np.int16)
        for ki, k in enumerate(K_VALUES):
            for si, seed in enumerate(SEEDS):
                model = KMeans(n_clusters=k, random_state=seed, n_init=1, algorithm="lloyd")
                labels = model.fit_predict(coordinates)
                solutions[ki, si] = labels
                all_solutions.append({"species": species, "k": k, "seed": seed,
                                      "inertia": float(model.inertia_),
                                      "silhouette_DPS": float(silhouette_score(distance, labels, metric="precomputed"))})
                pd.DataFrame({"SampleID": kept_names, "cluster": labels}).to_csv(
                    OUT / f"labels_{species}_k{k}_seed{seed}.csv", index=False, encoding="utf-8-sig")
            aris = [adjusted_rand_score(solutions[ki, a], solutions[ki, b])
                    for a, b in itertools.combinations(range(len(SEEDS)), 2)]
            stability_rows.append({"species": species, "k": k,
                                   "ARI_pairwise_mean": float(np.mean(aris)),
                                   "ARI_pairwise_median": float(np.median(aris)),
                                   "ARI_pairwise_min": float(np.min(aris)),
                                   "ARI_pairwise_max": float(np.max(aris))})
        global_to_keep = {g: local for local, g in enumerate(keep)}
        hubs = ["Kaiser Alexander", "Cox Orange", "Golden Delicious"] if species == "apple" else []
        name_to_global = {name: i for i, name in enumerate(names)}
        for hub in hubs:
            hi = name_to_global.get(hub)
            if hi is None or hi not in global_to_keep:
                continue
            partners = [j for j in np.where(mismatch[hi] == 0)[0] if j in global_to_keep]
            for ki, k in enumerate(K_VALUES):
                for si, seed in enumerate(SEEDS):
                    labels = solutions[ki, si]
                    hub_label = labels[global_to_keep[hi]]
                    partner_labels = [labels[global_to_keep[j]] for j in partners]
                    same = sum(label == hub_label for label in partner_labels)
                    hub_rows.append({"species": species, "hub": hub, "k": k, "seed": seed,
                                     "zero_mismatch_partners_analyzed": len(partners),
                                     "partner_clusters": len(set(partner_labels)),
                                     "same_cluster_partners": same,
                                     "same_cluster_fraction": same / len(partners) if partners else np.nan})
        hub_df = pd.DataFrame([r for r in hub_rows if r["species"] == species])
        hub_summary = []
        if len(hub_df):
            hub_summary = (hub_df.groupby(["hub", "k"], sort=False)
                           .agg(partners=("zero_mismatch_partners_analyzed", "first"),
                                partner_clusters_min=("partner_clusters", "min"),
                                partner_clusters_median=("partner_clusters", "median"),
                                partner_clusters_max=("partner_clusters", "max"),
                                same_cluster_fraction_min=("same_cluster_fraction", "min"),
                                same_cluster_fraction_median=("same_cluster_fraction", "median"),
                                same_cluster_fraction_max=("same_cluster_fraction", "max"))
                           .reset_index())
            write_csv(hub_summary, OUT / f"{species}_hub_cluster_sensitivity_summary.csv")
        outputs["species"][species] = {
            "N_species_pure": len(names), "N_clustered_complete_DPS": len(keep),
            "removed_for_incomplete_DPS": removed,
            "PCoA": diagnostics,
            "hub_summary": hub_summary.to_dict("records") if len(hub_df) else []
        }
        print(species, json.dumps(outputs["species"][species], ensure_ascii=False, indent=2))
    write_csv(pd.DataFrame(all_solutions), OUT / "kmeans_solution_quality.csv")
    write_csv(pd.DataFrame(stability_rows), OUT / "kmeans_seed_stability.csv")
    write_csv(pd.DataFrame(hub_rows), OUT / "hub_partner_cluster_replicates.csv")
    (OUT / "r1_7_summary.json").write_text(json.dumps(outputs, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(stability_rows).to_string(index=False))


if __name__ == "__main__":
    main()
