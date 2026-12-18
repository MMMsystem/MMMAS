# -*- coding: utf-8 -*-
"""Japanese pear external validation: cross-check of MMMAS output against the
independently published pedigrees of Sawamura et al. (2008).

Inputs (inside this response package):
  data/mmm_outputs/JapanesePear_full30/          MMMAS v2.0.0 output, all 30 cultivars (18 SSR)
  data/mmm_outputs/JapanesePear_deduplicated24/  MMMAS re-run after removing 6 literature-documented duplicate pairs

Outputs (regenerate the archived evidence files):
  data/genotypes/japanese_pear_pedigree_truth_Sawamura2008.csv
  data/genotypes/japanese_pear_summary_stats.json
  data/analysis_outputs/JapanesePear_mzmp_vs_breeding_usage.csv
  data/analysis_outputs/JapanesePear_dedup24_mzmp_vs_breeding_usage.csv
  data/analysis_outputs/TableR1-3b_truth_pairs_vs_MMM.csv
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

PKG = Path(__file__).resolve().parents[2]
FULL30 = PKG / "data" / "mmm_outputs" / "JapanesePear_full30"
DEDUP24 = PKG / "data" / "mmm_outputs" / "JapanesePear_deduplicated24"
GEN_OUT = PKG / "data" / "genotypes"
AO_OUT = PKG / "data" / "analysis_outputs"
RT_OUT = PKG / "data" / "analysis_outputs"
for d in (GEN_OUT, AO_OUT, RT_OUT):
    d.mkdir(parents=True, exist_ok=True)

# ---------- 1. Read the MMMAS Mmn matrix (full 30-cultivar run) ----------
mat = pd.read_csv(FULL30 / "MMM_Matrix.csv", index_col=0, encoding="utf-8-sig")
mat.index = mat.index.astype(str).str.strip()
mat.columns = mat.columns.astype(str).str.strip()

def mmn(a, b):
    return int(mat.loc[a, b])

basic = pd.read_csv(FULL30 / "MMM_basic.csv", encoding="utf-8-sig", index_col=0)
dup = pd.read_csv(FULL30 / "MMM_Duplicate_Samples.csv", encoding="utf-8-sig")
dup_pairs = {tuple(sorted([r["SampleID_1"], r["SampleID_2"]])) for _, r in dup.iterrows()}

# ---------- 2. Sawamura (2008) truth table, restricted to the 30 genotyped cultivars ----------
# Relationship codes: TRUE_PO = parent-offspring confirmed by Sawamura et al.;
# FALSE_PARENT = recorded parent falsified by molecular evidence;
# SYNONYM = synonymous names (identical genotype); BUD_SPORT = bud sport (identical genotype);
# UNSOLVED = parentage unresolved.
truth = [
    ("Akemizu", "Hosui", "TRUE_PO", "Hosui confirmed as a parent of Akemizu (Meigetsu excluded from the original record Meigetsu x Hosui)"),
    ("Akemizu", "Shinsui", "TRUE_PO", "Shinsui confirmed as a parent of Akemizu"),
    ("Akemizu", "Hiratsuka 17 gou", "FALSE_PARENT", "Recorded parent Hiratsuka 17 gou excluded (not a true parent)"),
    ("Akemizu", "Meigetsu", "FALSE_PARENT", "Meigetsu shares no allele with Akemizu at 3 SSR loci; excluded"),
    ("Kisui", "Hosui", "TRUE_PO", "Kisui confirmed as Hosui x Shinsui"),
    ("Kisui", "Shinsui", "TRUE_PO", "Kisui confirmed as Hosui x Shinsui"),
    ("Kisui", "Meigetsu", "FALSE_PARENT", "Recorded parent Meigetsu shares no allele with Kisui at NH014a/NH029a/NH207a; excluded"),
    ("Shusui", "Kosui", "TRUE_PO", "Shusui confirmed as Kumoi x Kosui (Kosui is a true parent)"),
    ("Shusui", "Kumoi", "TRUE_PO", "Kumoi confirmed as a parent of Shusui"),
    ("Shusui", "Hosui", "FALSE_PARENT", "Recorded parent Hosui excluded (inconsistent at S and 3 SSR loci)"),
    ("Shusui", "Hiratsuka 17 gou", "SYNONYM", "Identical S genotype and 18 SSRs; synonymous names"),
    ("Kogiku", "Kosui", "BUD_SPORT", "Kogiku is a bud sport of Kosui; identical at 18 SSRs"),
    ("Tanzawa", "Waseaka", "SYNONYM", "Identical S genotype and 18 SSRs; synonymous names"),
    ("Akitaka", "Niitaka", "BUD_SPORT", "Akitaka is a bud sport of Niitaka; identical at 18 SSRs"),
    ("Momoeduki", "Hakko", "SYNONYM", "Identical S genotype and 18 SSRs to Hakko (not a bud sport of Niitaka)"),
    ("Sanko", "Tama", "SYNONYM", "Identical S genotype and 18 SSRs to Tama (not a bud sport of Kosui)"),
    ("Niitaka", "Amanogawa", "TRUE_PO", "Niitaka confirmed as Amanogawa x Chojuro (Amanogawa is the recorded and confirmed maternal parent)"),
    ("Niitaka", "Chojuro", "TRUE_PO", "Chojuro newly confirmed as a parent of Niitaka (recorded parent Imamuraaki excluded)"),
    ("Niitaka", "Imamuraaki", "FALSE_PARENT", "Recorded parent Imamuraaki shares no allele with Niitaka at 7 SSR loci; excluded"),
    ("Atago", "Chojuro", "TRUE_PO", "Atago confirmed as Chojuro x Amanogawa (both original records Nijisseiki x Imamuraaki wrong)"),
    ("Atago", "Amanogawa", "TRUE_PO", "Amanogawa confirmed as a parent of Atago"),
    ("Atago", "Nijisseiki", "FALSE_PARENT", "Recorded parent Nijisseiki inconsistent at S plus 12 SSR loci; excluded"),
    ("Atago", "Imamuraaki", "FALSE_PARENT", "Imamuraaki inconsistent with Atago at S plus 7 SSR loci; excluded"),
    ("Echigonishiki", "Chojuro", "TRUE_PO", "Echigonishiki confirmed as Chojuro x Amanogawa (recorded parent Nijisseiki excluded)"),
    ("Echigonishiki", "Amanogawa", "TRUE_PO", "Amanogawa is the recorded and confirmed parent"),
    ("Echigonishiki", "Nijisseiki", "FALSE_PARENT", "Recorded parent Nijisseiki inconsistent at 3 SSR loci; excluded"),
    ("Shinko", "Nijisseiki", "TRUE_PO", "Shinko is an open-pollinated seedling of Nijisseiki; maternal parent confirmed"),
    ("Shinko", "Amanogawa", "TRUE_PO", "Amanogawa confirmed as the paternal parent"),
    ("Yoshikaori", "Nijisseiki", "TRUE_PO", "Yoshikaori confirmed as Nijisseiki x Chojuro"),
    ("Yoshikaori", "Chojuro", "TRUE_PO", "Chojuro confirmed as a parent of Yoshikaori"),
    ("Yachiyo", "Waseaka", "TRUE_PO", "Waseaka confirmed as a parent of Yachiyo (recorded parent Chojuro excluded)"),
    ("Yachiyo", "Chojuro", "FALSE_PARENT", "Recorded parent Chojuro inconsistent at 4 SSR loci; excluded"),
    ("Tanzawa", "Chojuro", "FALSE_PARENT", "Recorded parent Chojuro inconsistent at 6 SSR loci (Tanzawa is Waseaka)"),
    ("Tanzawa", "Nijisseiki", "FALSE_PARENT", "Recorded parent Nijisseiki inconsistent at 9 SSR loci; excluded"),
    ("Seiryu", "Nijisseiki", "FALSE_PARENT", "Recorded parent Nijisseiki inconsistent with Seiryu; excluded"),
    ("Seiryu", "Chojuro", "FALSE_PARENT", "Recorded parent Chojuro inconsistent with Seiryu (S alleles mutually exclusive); excluded"),
    ("Ishiiwase", "Doitsu", "FALSE_PARENT", "Putative parent Doitsu inconsistent at 5 SSR loci; excluded"),
    ("Ishiiwase", "Nijisseiki", "FALSE_PARENT", "Putative parent Nijisseiki inconsistent at 5 SSR loci; excluded"),
    ("Hakko", "Kosui", "TRUE_PO", "Hakko confirmed as Yakumo x Kosui (Kosui is a confirmed parent)"),
    ("Kumoi", "Ishiiwase", "TRUE_PO", "Kumoi confirmed as Ishiiwase x Yakumo (Ishiiwase is the recorded and confirmed parent)"),
]

rows = []
for a, b, typ, note in truth:
    pair = tuple(sorted([a, b]))
    rows.append({
        "AccessionA": a, "AccessionB": b, "Relationship": typ,
        "Sawamura2008_conclusion": note,
        "MMM_Mmn": mmn(a, b),
        "Mmmd": int(pair in dup_pairs),
    })
df = pd.DataFrame(rows)
df["Verdict"] = np.where(
    df["Relationship"].isin(["SYNONYM", "BUD_SPORT"]),
    np.where(df["Mmmd"] == 1, "concordant", "discordant"),
    np.where(df["Relationship"] == "TRUE_PO",
             np.where(df["MMM_Mmn"] <= 1, "concordant (compatible)", "discordant (false exclusion)"),
             np.where(df["MMM_Mmn"] >= 1, "concordant (excluded)", "discordant (not excluded)")))

df.to_csv(GEN_OUT / "japanese_pear_pedigree_truth_Sawamura2008.csv", index=False, encoding="utf-8-sig")
df.to_csv(RT_OUT / "TableR1-3b_truth_pairs_vs_MMM.csv", index=False, encoding="utf-8-sig")

# ---------- 3. Summary statistics ----------
t = df[df["Relationship"] == "TRUE_PO"]
f = df[df["Relationship"] == "FALSE_PARENT"]
s = df[df["Relationship"].isin(["SYNONYM", "BUD_SPORT"])]
stats = {
    "confirmed_parent_offspring_pairs (truth)": {
        "pairs": len(t),
        "Mmn=0": int((t["MMM_Mmn"] == 0).sum()),
        "Mmn=1": int((t["MMM_Mmn"] == 1).sum()),
        "Mmn>=2 (false exclusions)": int((t["MMM_Mmn"] >= 2).sum()),
        "compatibility_rate (Mmn<=1)": round(float((t["MMM_Mmn"] <= 1).mean()), 4),
        "Mmn_distribution": t["MMM_Mmn"].value_counts().sort_index().to_dict(),
    },
    "falsified_recorded_parents (should be excluded)": {
        "pairs": len(f),
        "Mmn>=1 (correctly excluded)": int((f["MMM_Mmn"] >= 1).sum()),
        "Mmn=0 (not excluded)": int((f["MMM_Mmn"] == 0).sum()),
        "exclusion_rate": round(float((f["MMM_Mmn"] >= 1).mean()), 4),
        "Mmn_distribution": f["MMM_Mmn"].value_counts().sort_index().to_dict(),
    },
    "synonyms_and_bud_sports (should be genotypically identical)": {
        "pairs": len(s),
        "Mmmd=1": int((s["Mmmd"] == 1).sum()),
        "detection_rate": round(float((s["Mmmd"] == 1).mean()), 4),
    },
}

# ---------- 4. Mzmp vs documented breeding usage (full 30-cultivar run) ----------
usage = {"Nijisseiki": 12, "Kosui": 11, "Chojuro": 5, "Hosui": 4, "Amanogawa": 3,
         "Shinsui": 3, "Hiratsuka 17 gou": 2, "Kumoi": 2, "Niitaka": 2, "Shinko": 2,
         "Waseaka": 2, "Doitsu": 1, "Hakko": 1, "Imamuraaki": 1, "Ishiiwase": 1, "Tama": 1}
cmp = pd.DataFrame({"Breeding_uses": pd.Series(usage)})
cmp.index.name = "Parent"
cmp["Mzmp"] = basic["Mzmp"]
cmp["Mmin"] = basic["Mmin"]
rho = cmp["Breeding_uses"].corr(cmp["Mzmp"], method="spearman")
cmp.to_csv(AO_OUT / "JapanesePear_mzmp_vs_breeding_usage.csv", encoding="utf-8-sig")
stats["Mzmp_vs_breeding_uses"] = {
    "parents": len(cmp), "Spearman_rho": round(float(rho), 4),
    "parents_used_3plus_times": cmp[cmp["Breeding_uses"] >= 3].sort_values("Breeding_uses", ascending=False).to_dict("index"),
}

# ---------- 5. Deduplicated 24-cultivar run: Mzmp vs usage, restricted to survivors ----------
basic24 = pd.read_csv(DEDUP24 / "MMM_basic.csv", encoding="utf-8-sig", index_col=0)
surviving = [p for p in usage if p in basic24.index]
cmp24 = pd.DataFrame({"Parent": surviving})
cmp24["Breeding_uses"] = cmp24["Parent"].map(usage)
cmp24["Mzmp_deduplicated"] = cmp24["Parent"].map(basic24["Mzmp"])
cmp24 = cmp24.set_index("Parent")
rho24 = cmp24["Breeding_uses"].corr(cmp24["Mzmp_deduplicated"], method="spearman")
cmp24.to_csv(AO_OUT / "JapanesePear_dedup24_mzmp_vs_breeding_usage.csv", encoding="utf-8-sig")
stats["Mzmp_vs_breeding_uses_deduplicated24"] = {
    "parents": len(cmp24), "Spearman_rho": round(float(rho24), 4),
}

(GEN_OUT / "japanese_pear_summary_stats.json").write_text(
    json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(stats, ensure_ascii=False, indent=2))
print(df.to_string())
