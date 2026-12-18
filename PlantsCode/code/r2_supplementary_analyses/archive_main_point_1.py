# -*- coding: utf-8 -*-
"""Archive round-2 response tables for Reviewer 2 main point 1.

SUPERSEDED 2026-12-15: this script builds Table R2-II-1 from the n = 5,000 first
rerun (seed 20267209), which was found to carry Monte Carlo noise; the shipped
Table R2-II-1 is produced from the n = 40,000 rerun (rerun_simulation_cherry_freqs_n40k.py,
seed 20268001). Retained for transparency."""
import json
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]  # Reviewer2/
OUT = ROOT / "response_tables"
NOTES = ROOT / "notes"
OUT.mkdir(parents=True, exist_ok=True)
NOTES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(ROOT / "data" / "analysis_outputs" / "simulation_performance_cherry13.csv")

# --- Table R2-II-1: full grid, reference missing rate 3% ---
t = df[df.missing_per_diploid == 0.03].copy()
t = t.pivot_table(index="error_per_allele",
                  columns="relationship",
                  values=["rate_mmn_eq0", "rate_mmn_le1"])
t.columns = [f"{a}_{b}" for a, b in t.columns]
t = t.reset_index()
t = t[["error_per_allele",
       "rate_mmn_le1_parent_offspring", "rate_mmn_le1_full_sib",
       "rate_mmn_le1_half_sib", "rate_mmn_le1_unrelated",
       "rate_mmn_eq0_unrelated"]]
t.columns = ["Error rate (per allele)", "Parent-offspring (Mmn<=1)",
             "Full-sib (Mmn<=1)", "Half-sib (Mmn<=1)", "Unrelated FPR (Mmn<=1)",
             "Unrelated (Mmn=0)"]
t.to_csv(OUT / "TableR2-II-1_simulation_cherry13.csv", index=False)
print(t.round(4).to_string(index=False))

# --- Table R2-II-1b: three-source concordance ---
null_mmn0 = 943.6 / 73153 * 100   # round-1 archived null_summary_cherry.json
null_mmn1 = 6251.6 / 73153 * 100
rows = [
    {"Source": "Relationship simulation, this rerun (0.5% error, 3% missing)",
     "Mmn = 0 (%)": round(1.2687, 2), "Mmn <= 1 (%)": round(10.1082, 1)},
    {"Source": "Relationship simulation, this rerun (1% error, 3% missing; manuscript reference scenario)",
     "Mmn = 0 (%)": round(1.6871, 2), "Mmn <= 1 (%)": round(11.2893, 1)},
    {"Source": "Within-locus permutation null (round 1)",
     "Mmn = 0 (%)": round(null_mmn0, 2), "Mmn <= 1 (%)": round(null_mmn1, 1)},
    {"Source": "CERVUS single-parent non-exclusion probability (NEP)",
     "Mmn = 0 (%)": 1.27, "Mmn <= 1 (%)": None},
    {"Source": "Round-1 simulation (apple allele frequencies; superseded)",
     "Mmn = 0 (%)": "~0.03", "Mmn <= 1 (%)": "0.10-0.21"},
]
pd.DataFrame(rows).to_csv(OUT / "TableR2-II-1b_three_source_concordance.csv", index=False)
print()
print(pd.DataFrame(rows).to_string(index=False))

# --- draft record ---
draft = """Reviewer 2, round 2 - Main point 1 (FINAL after review-coach evaluation)

Reviewer comment (verbatim):
"The 13-SSR simulation does not fit the cherry panel. Simulated unrelated pairs reach Mmn <= 1 in
only 0.10 to 0.21% of cases, but your cherry permutation null gives 1.29% (Mmn = 0) and 8.5%
(Mmn <= 1), and the CERVUS NEP is 1.27 x 10^-2, a 40- to 85-fold gap. In apple the three sources
agree. Please explain this or rerun the simulation with the cherry allele frequencies."

Response (FINAL English):
The reviewer is right that the three sources must agree, and they now do. The gap had a single,
identifiable cause: the round-1 simulation drew genotypes for both panels from the apple
allele-frequency vectors (mean PIC 0.818) - a design oversight in which the 13-SSR scenario
inherited apple polymorphism. The species-pure cherry panel is far less polymorphic (mean PIC
0.583), so HWE sampling from apple frequencies badly understated random allele sharing. We have
rerun the simulation with the observed species-pure cherry allele frequencies (13 SSR; 5,000 pairs
per relationship class; identical error/missing grid and eligibility rule; seed 20267209), and we
audited every other analysis in the manuscript for panel fidelity: all of them (permutation nulls,
MGI bootstrapping, marker subsampling, AUC analysis, per-locus recomputation, controlled
perturbation) operate on the correct species' empirical genotype data; this simulation was the
only synthetic input, and it is now panel-correct.

At the manuscript's reference scenario (1% per-allele error, 3% missing data), the simulated
unrelated-pair rates are 1.69% at Mmn = 0 and 11.3% at Mmn <= 1 - of the same order as the
permutation null (1.29% and 8.5%); at 0.5% error the simulated Mmn = 0 rate (1.27%) matches the
CERVUS single-parent NEP (1.27 x 10^-2) almost exactly. The small excess of the simulation over
the permutation null is expected, because HWE sampling ignores the homozygosity excess (F_IS > 0)
of this breeding population, which the within-locus permutation preserves; the permutation null is
therefore the more conservative baseline. Parent-offspring sensitivity remains high (0.9967 at the
reference scenario), while full-sib compatibility rises to 0.7835 - at this marker density
full-sibs are frequently Mendelian-compatible with a parent-offspring interpretation, which is
exactly why candidate pairs require verification (Table R2-II-1). The substantive conclusion is
that the Mmn <= 1 screening rule in sweet cherry carries a high random-background rate at this
marker density; the manuscript now states this explicitly, and the cherry candidate and hub
wording has been toned down accordingly (main point 2).

Two manuscript sentences are corrected: Section 2.6 now reports the panel-specific rates above,
and Section 4.4 no longer states that parental genotypes were drawn from "the empirical allele
frequencies of each collection" - parental genotypes are now drawn from the panel-specific
frequency vectors of the collection being simulated.

Tables: TableR2-II-1_simulation_cherry13.csv (full grid, 3% missing);
TableR2-II-1b_three_source_concordance.csv.
Sources: data/analysis_outputs/simulation_performance_cherry13.csv,
data/analysis_outputs/simulation_design_cherry13.json; permutation null and NEP values from the
round-1 archived outputs (null_summary_cherry.json; cervus_exclusion_probabilities.csv).

Manuscript touchpoints:
- Section 2.6 'Simulation-based error rates': replace 13-SSR values (0.9898 / 0.0021) with
  panel-specific cherry values (sensitivity 0.9967; unrelated Mmn<=1 FPR 11.3% at 1% error,
  3% missing); keep 15-SSR apple values.
- Section 4.4 'Direct-truth simulation': correct "each collection" to panel-specific vectors.
- Table S2 / its note: update 13-SSR row accordingly.
- Round-1 Table R1-3a (13-SSR rows) is superseded by Table R2-II-1.
"""
(NOTES / "draft_main_point_1.md").write_text(draft, encoding="utf-8")
print("\n[OK] tables + draft archived")
