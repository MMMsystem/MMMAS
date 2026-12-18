# -*- coding: utf-8 -*-
"""Regenerate Figure 3b: sweet cherry Mavg-Mzmp dual-index scatter (round-2 fix).
Reviewer 2 (round 2): 'Figure 3b repeats Figure 2b.' The old panel b duplicated the
Fig 2b Mmin-Mavg scatter; it is replaced by the Mavg-Mzmp joint distribution,
mirroring panel (a) for apple. Panel (a) is left untouched.

NOTE on the shipped figure: the FINAL panel (b) shipped in Manuscript/Figures/Fig 3.tiff
is the authors' Origin 2024 re-drawing of this same replacement (Mzmp Top-10 box; legend
values from the same MMM_basic.csv). This script keeps a scripted (Matplotlib) rendition
of the intermediate replacement step and writes to a SEPARATE output file below, so it
never overwrites the shipped figure.
Output: 'Fig 3 scripted reproduction (intermediate).tiff', panel (b) composited at its original bbox.
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

# Paths are package-relative: this file lives at PlantsCode/code/r2_supplementary_analyses/.
# SRC_FIG is the ORIGINAL round-1 Figure 3, shipped in this repository at
# PlantsCode/data/reference_fig3/ so the figure can be re-composited end to end.
from pathlib import Path
_PKG = Path(__file__).resolve().parents[2]                  # PlantsCode/
SRC_FIG = _PKG / "data/reference_fig3/Fig 3 original (round 1).tiff"
if not SRC_FIG.exists():                                    # fallback: journal response package layout
    SRC_FIG = _PKG / "reference/Fig 3 original (round 1).tiff"
if not SRC_FIG.exists():                                    # fallback: round-1 archive outside the package
    SRC_FIG = _PKG.parent / "manuscript/figures/Fig 3.tiff"
OUT_FIG_R1 = _PKG / "data/analysis_outputs/Fig 3 scripted reproduction (intermediate).tiff"
DATA = _PKG / "data/mmm_outputs/Cherry_full383/MMM_basic.csv"
PANEL_PNG = OUT_FIG_R1.parent / "fig3b_panel_scripted.png"

df = pd.read_csv(DATA)
df.columns = [c.strip("\ufeff") for c in df.columns]
df["SampleID"] = df["SampleID"].str.strip()
df["Mavg"] = df["Mavg"].astype(float)
df["Mzmp"] = df["Mzmp"].astype(int)

mavg = df["Mavg"]
q1, q3 = mavg.quantile(0.25), mavg.quantile(0.75)
tukey = q3 + 1.5 * (q3 - q1)
med = mavg.median()

GRADE_COLOR = {0: "#E08214", 1: "#1B9E4B", 2: "#7E57C2", 4: "#2E5FA3", 10: "#8C8C8C"}

W, H = 543, 551          # target panel bbox size (px @600dpi)
SCALE = 4                # render 4x, downscale
fig = plt.figure(figsize=(W * SCALE / 600.0, H * SCALE / 600.0), dpi=600)
ax = fig.add_axes([0.135, 0.115, 0.845, 0.845])

xlim, ylim = (1.3, 13.0), (-1.5, 55)
ax.set_xlim(*xlim); ax.set_ylim(*ylim)
ax.set_xlabel("Mavg", fontsize=11)
ax.set_ylabel("Mzmp", fontsize=11)
ax.tick_params(labelsize=9, length=3, width=0.6)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# threshold lines
ax.axvline(tukey, color="#2E5FA3", ls="--", lw=1.2)   # Tukey 5.22
ax.axvline(med, color="#1B9E4B", ls="--", lw=1.2)     # median 3.37
ax.axhline(10, color="#E91E63", ls="--", lw=1.2)     # Mzmp = 10

# points by grade
gstats = df.groupby("MES_grade").agg(n=("SampleID", "count"), mm=("Mavg", "mean"))
for grade in sorted(df["MES_grade"].unique()):
    sub = df[df["MES_grade"] == grade]
    ax.scatter(sub["Mavg"], sub["Mzmp"], s=13, color=GRADE_COLOR.get(grade, "#666666"),
               edgecolors="none", zorder=2)

# top-20 hub box
top20 = df.sort_values("Mzmp", ascending=False).head(20)
ax.add_patch(Rectangle((1.8, 29.5), 2.6, 24.0, fill=False, edgecolor="red",
                       ls="--", lw=1.2, zorder=3))

# annotations
ANN = [
    ("Lübecker Bunte", "Lübecker Bunte", (2.32, 49), (6.5, 53.0), "left"),
    ("Dudenroter Knorpelkirsche", "Dudenroter\nKnorpelkirsche", (2.12, 47), (7.9, 48.8), "left"),
    ("Pa_223", "Pa_223", (2.50, 47), (6.3, 44.4), "left"),
    ("Reiffenhäuser Herzförmige An", "Reiffenhäuser\nHerzförmige An", (2.26, 46), (8.6, 41.6), "left"),
    ("Bopparder Krächer", "Bopparder Krächer", (2.18, 46), (6.4, 38.6), "left"),
    ("Prunus incisa E621", "Prunus incisa E621", (11.79, 0), (12.9, 5.4), "right"),
    ("Prunus mahaleb SL 64", "Prunus mahaleb SL 64", (11.62, 0), (12.9, 3.3), "right"),
    ("Prunus nipponica F1292", "Prunus nipponica F1292", (11.29, 0), (12.9, 1.3), "right"),
]
for name, label, xy, xytext, ha in ANN:
    row = df[df["SampleID"] == name]
    if len(row):
        xy = (float(row["Mavg"].values[0]), int(row["Mzmp"].values[0]))
    ax.annotate(label, xy=xy, xytext=xytext, fontsize=8, ha=ha,
                arrowprops=dict(arrowstyle="-", lw=0.7, color="black",
                                shrinkA=1, shrinkB=3), zorder=4)

# legend (mirrors panel a layout)
rows = []
for grade in sorted(gstats.index):
    rows.append((f"{grade} (n={int(gstats.loc[grade,'n'])})", f"{gstats.loc[grade,'mm']:.2f}"))
handles, labels = [], []
for grade in sorted(gstats.index):
    handles.append(plt.Line2D([], [], marker="o", ls="none", ms=4.5,
                              color=GRADE_COLOR.get(grade, "#666666")))
    labels.append(f"{grade} (n={int(gstats.loc[grade,'n'])})   {gstats.loc[grade,'mm']:.2f}")
handles += [
    plt.Line2D([], [], color="#2E5FA3", ls="--", lw=1.2),
    plt.Line2D([], [], color="#E91E63", ls="--", lw=1.2),
    plt.Line2D([], [], color="#1B9E4B", ls="--", lw=1.2),
    plt.Line2D([], [], color="red", ls="--", lw=1.2),
]
labels += [
    f"Tukey Value={tukey:.2f}",
    "Mzmp Value=10",
    f"Mavg Median={med:.2f}",
    "Mzmp Top 20",
]
leg = ax.legend(handles, labels, loc="center right", bbox_to_anchor=(1.0, 0.40),
                fontsize=7.6, frameon=True,
                borderpad=0.6, labelspacing=0.42, handletextpad=0.8,
                title="D Grade    Mavg mean", title_fontsize=8)
leg.get_frame().set_linewidth(0.6)

# panel label
fig.text(0.015, 0.955, "(b)", fontsize=15, weight="bold")

fig.savefig(str(PANEL_PNG), dpi=600)
plt.close(fig)

# --- composite onto original canvas ---
panel = Image.open(str(PANEL_PNG)).convert("RGB")
panel = panel.resize((W, H), Image.LANCZOS)
canvas = Image.open(SRC_FIG).convert("RGB")
canvas.paste((255, 255, 255), (766, 765, 1460, 1355))   # clear old panel b area (incl. its "(b)" label and axis titles)
canvas.paste(panel, (895, 782))
canvas.save(OUT_FIG_R1, dpi=(600, 600), compression="tiff_lzw")
print("saved", OUT_FIG_R1, canvas.size)
print("tukey", round(tukey, 2), "median", round(med, 2))
