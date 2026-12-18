from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from mmm_core import ROOT

OUT = ROOT / "results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 12,
    "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 160, "savefig.dpi": 220, "savefig.bbox": "tight"
})
COLORS = {"dark": "#263238", "primary": "#4D6A6D", "accent": "#A36A4F", "light": "#8DA9C4", "pale": "#DCE6E5"}

# R1-3: direct-truth simulation at 3% genotype missingness.
d = pd.read_csv(ROOT / "results/R1-3/simulation_performance.csv")
d = d[(d.polymorphism == "empirical") & np.isclose(d.missing_rate, .03)]
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
for nl, color in [(13, COLORS["primary"]), (15, COLORS["accent"])]:
    po = d[(d.n_loci == nl) & (d.relationship == "parent_offspring")].sort_values("error_rate")
    un = d[(d.n_loci == nl) & (d.relationship == "unrelated")].sort_values("error_rate")
    axes[0].plot(po.error_rate * 100, po.rate_Mmn_le_1, "o-", color=color, label=f"{nl} SSR")
    axes[1].plot(un.error_rate * 100, un.false_positive_rate_unrelated * 100, "o-", color=color, label=f"{nl} SSR")
axes[0].set(title="Parent–offspring detection remains high", xlabel="Allelic error rate (%)", ylabel="Sensitivity for Mmn ≤ 1", ylim=(0.975, 1.003))
axes[1].set(title="Unrelated-pair false positives are not zero", xlabel="Allelic error rate (%)", ylabel="False-positive rate (%)")
for ax in axes:
    ax.legend(frameon=False)
    ax.grid(axis="y", color=COLORS["pale"], linewidth=.7)
fig.suptitle("Direct-truth simulation: empirical polymorphism, 3% diploid-genotype missingness", fontsize=13, fontweight="bold", color=COLORS["dark"])
fig.tight_layout()
fig.savefig(OUT / "R1-3_direct_truth_simulation.png")
plt.close(fig)

# R1-4: sample-size effects and taxonomic sensitivity.
s = pd.read_csv(ROOT / "results/R1-4/accession_subsampling_summary.csv")
m = pd.read_csv(ROOT / "results/R1-4/mgi_bootstrap_summary.csv")
fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1))
for species, color in [("apple", COLORS["primary"]), ("cherry", COLORS["accent"])]:
    q = s[s.species == species].sort_values("N")
    axes[0].plot(q.N, q.mean_Mmin_mean, "o-", color=color, label=species.capitalize())
    axes[1].plot(q.N, q.mean_Mzmp_per_N_minus_1_mean, "o-", color=color, label=species.capitalize())
axes[0].set(title="Mean Mmin declines with collection size", xlabel="Accessions (N)", ylabel="Mean Mmin")
axes[1].set(title="Mzmp/(N−1) is comparatively stable", xlabel="Accessions (N)", ylabel="Mean Mzmp/(N−1)")
labels, values, lows, highs, colors = [], [], [], [], []
for species in ["apple", "cherry"]:
    for aset in ["full", "species_pure"]:
        r = m[(m.species == species) & (m.set == aset)].iloc[0]
        labels.append(f"{species.capitalize()}\n{'full' if aset == 'full' else 'species-pure'}")
        values.append(r["mean"])
        lows.append(r.CI95_low)
        highs.append(r.CI95_high)
        colors.append(COLORS["light"] if aset == "full" else COLORS["primary"])
axes[2].bar(np.arange(4), values, color=colors, width=.68)
# Percentile intervals need not contain the bootstrap mean for discrete MGI.
axes[2].vlines(np.arange(4), lows, highs, color=COLORS["dark"], linewidth=1.3)
axes[2].hlines(lows, np.arange(4)-.06, np.arange(4)+.06, color=COLORS["dark"], linewidth=1.3)
axes[2].hlines(highs, np.arange(4)-.06, np.arange(4)+.06, color=COLORS["dark"], linewidth=1.3)
axes[2].set_xticks(np.arange(4), labels)
axes[2].set(title="MGI is sensitive to taxonomic composition", ylabel="Bootstrap mean and percentile 95% CI")
for ax in axes:
    ax.grid(axis="y", color=COLORS["pale"], linewidth=.7)
axes[0].legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "R1-4_collection_sensitivity.png")
plt.close(fig)

# R1-5: random marker-panel stability.
s = pd.read_csv(ROOT / "results/R1-5/marker_subsampling_summary.csv")
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
for species, color in [("apple", COLORS["primary"]), ("cherry", COLORS["accent"])]:
    q = s[s.species == species].sort_values("n_loci")
    axes[0].plot(q.n_loci, q.spearman_Mmin_mean, "o-", color=color, label=f"{species.capitalize()}: Mmin")
    axes[0].plot(q.n_loci, q.spearman_Mzmp_mean, "s--", color=color, alpha=.7, label=f"{species.capitalize()}: Mzmp")
    axes[1].plot(q.n_loci, q.exact_Dk_Mmin_grade_agreement_mean * 100, "o-", color=color, label=species.capitalize())
axes[0].set(title="Ranking stability falls below 13 SSR", xlabel="Randomly sampled loci", ylabel="Mean Spearman ρ", ylim=(0, 1.02))
axes[1].set(title="Exact Dk (Mmin) grade agreement", xlabel="Randomly sampled loci", ylabel="Agreement (%)", ylim=(70, 102))
for ax in axes:
    ax.set_xticks([5, 7, 9, 11, 13])
    ax.grid(axis="y", color=COLORS["pale"], linewidth=.7)
    ax.legend(frameon=False, fontsize=8)
fig.suptitle("200 random marker subsets per level in species-pure collections", fontsize=13, fontweight="bold", color=COLORS["dark"])
fig.tight_layout()
fig.savefig(OUT / "R1-5_marker_stability.png")
plt.close(fig)

# R1-6: the observed match does not imply universal agreement.
s = pd.read_csv(ROOT / "results/R1-6/controlled_perturbation_summary.csv")
labels = ["0 allele-position\ndifferences", "1 allele-position\ndifference", "2 allele-position\ndifferences"]
x = np.arange(3)
fig, ax = plt.subplots(figsize=(8.2, 4.3))
ax.bar(x - .18, s.Mmmd_positive, .36, label="Mmmd positive", color=COLORS["light"])
ax.bar(x + .18, s.direct_hash_positive, .36, label="Direct genotype match", color=COLORS["primary"])
for i, r in enumerate(s.itertuples()):
    ax.text(i - .18, r.Mmmd_positive + 4, str(int(r.Mmmd_positive)), ha="center", fontsize=9)
    ax.text(i + .18, r.direct_hash_positive + 4, str(int(r.direct_hash_positive)), ha="center", fontsize=9)
ax.set_xticks(x, labels)
ax.set_ylabel("Positive calls among 200 tests")
ax.set_title("One allele-position difference yields 9 Mmmd-only false positives", fontweight="bold", color=COLORS["dark"])
ax.grid(axis="y", color=COLORS["pale"], linewidth=.7)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "R1-6_direct_genotype_comparison.png")
plt.close(fig)

# R1-7: k/seed sensitivity.
s = pd.read_csv(ROOT / "results/R1-7/kmeans_seed_stability.csv")
fig, ax = plt.subplots(figsize=(8.2, 4.4))
for species, color in [("apple", COLORS["primary"]), ("cherry", COLORS["accent"])]:
    q = s[s.species == species].sort_values("k")
    ax.plot(q.k, q.ARI_pairwise_mean, "o-", color=color, label=species.capitalize())
    ax.fill_between(q.k, q.ARI_pairwise_min, q.ARI_pairwise_max, color=color, alpha=.15)
ax.set_xticks([2, 3, 4, 5])
ax.set_xlabel("KMeans clusters (k)")
ax.set_ylabel("Pairwise adjusted Rand index across 20 seeds")
ax.set_title("Partitions for k = 3–5 are seed-sensitive", fontweight="bold", color=COLORS["dark"])
ax.grid(axis="y", color=COLORS["pale"], linewidth=.7)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "R1-7_clustering_sensitivity.png")
plt.close(fig)

for path in sorted(OUT.glob("*.png")):
    print(path.name, path.stat().st_size)
