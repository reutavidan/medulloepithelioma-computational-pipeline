#!/usr/bin/env python3
"""Volcano plot of DepMap DICER1 lineage-corrected synthetic lethality screen."""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Paths
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "results", "depmap", "lineage_corrected_dependencies.tsv")
OUT = os.path.join(BASE, "results", "depmap", "figure1_volcano.png")

# Load
df = pd.read_csv(DATA, sep="\t")
df["neg_log10p"] = -np.log10(df["p_value"].clip(lower=1e-20))

# Significance threshold
P_THRESH = 0.05
COEF_THRESH = -0.05  # synthetic lethal = negative coefficient

# Classify points
df["category"] = "ns"  # not significant
mask_sl = (df["p_value"] < P_THRESH) & (df["DICER1_coef"] < COEF_THRESH)
mask_less = (df["p_value"] < P_THRESH) & (df["DICER1_coef"] > abs(COEF_THRESH))
df.loc[mask_sl, "category"] = "sl"  # synthetic lethal
df.loc[mask_less, "category"] = "less_essential"

# Key genes to label
HIGHLIGHT = {
    "TSC1": {"color": "#D62728", "bold": True},
    "TSC2": {"color": "#D62728", "bold": True},
    "PLK1": {"color": "#FF7F0E", "bold": True},
    "BRD2": {"color": "#9467BD", "bold": True},
    "SF1":  {"color": "#2CA02C", "bold": False},
    "PTEN": {"color": "#8C564B", "bold": False},
    "MTOR": {"color": "#8C564B", "bold": False},
}

# Plot
fig, ax = plt.subplots(figsize=(8, 6))

# Background points
ns = df[df["category"] == "ns"]
ax.scatter(ns["DICER1_coef"], ns["neg_log10p"], c="#CCCCCC", s=6, alpha=0.4,
           edgecolors="none", rasterized=True)

# Significant synthetic lethal (left side)
sl = df[(df["category"] == "sl") & (~df["Gene"].isin(HIGHLIGHT))]
ax.scatter(sl["DICER1_coef"], sl["neg_log10p"], c="#6BAED6", s=12, alpha=0.6,
           edgecolors="none", rasterized=True)

# Significant less essential (right side)
le = df[(df["category"] == "less_essential") & (~df["Gene"].isin(HIGHLIGHT))]
ax.scatter(le["DICER1_coef"], le["neg_log10p"], c="#FC9272", s=12, alpha=0.6,
           edgecolors="none", rasterized=True)

# Highlighted genes
for gene, props in HIGHLIGHT.items():
    row = df[df["Gene"] == gene]
    if row.empty:
        continue
    x = row["DICER1_coef"].values[0]
    y = row["neg_log10p"].values[0]
    ax.scatter(x, y, c=props["color"], s=60, zorder=5, edgecolors="black", linewidths=0.5)

# Label highlighted genes with offsets to avoid overlap
label_offsets = {
    "TSC2": (12, 10),
    "TSC1": (-50, 14),
    "PLK1": (-50, 4),
    "BRD2": (14, -14),
    "SF1":  (-50, -8),
    "PTEN": (10, 8),
    "MTOR": (10, -8),
}

for gene, props in HIGHLIGHT.items():
    row = df[df["Gene"] == gene]
    if row.empty:
        continue
    x = row["DICER1_coef"].values[0]
    y = row["neg_log10p"].values[0]
    offset = label_offsets.get(gene, (10, 5))
    weight = "bold" if props["bold"] else "normal"
    ax.annotate(
        gene,
        (x, y),
        xytext=offset,
        textcoords="offset points",
        fontsize=9,
        fontweight=weight,
        color=props["color"],
        arrowprops=dict(arrowstyle="-", color=props["color"], lw=0.8),
        zorder=6,
    )

# Significance line
ax.axhline(-np.log10(P_THRESH), color="grey", linestyle="--", linewidth=0.8, alpha=0.6)
ax.text(ax.get_xlim()[1] * 0.92, -np.log10(P_THRESH) + 0.05, "p = 0.05",
        fontsize=7, color="grey", ha="right")

# Vertical line at 0
ax.axvline(0, color="grey", linestyle="-", linewidth=0.5, alpha=0.4)

# Labels
ax.set_xlabel("DICER1 mutation effect on gene dependency\n(lineage-corrected coefficient)",
              fontsize=10)
ax.set_ylabel("−log₁₀(p-value)", fontsize=10)
ax.set_title("Genome-wide synthetic lethality screen: DICER1-mutant vs wildtype\n"
             "DepMap 25Q3 · 18,435 genes · 1,181 cell lines · lineage-corrected",
             fontsize=10, fontweight="bold")

# Legend
legend_elements = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#D62728",
           markersize=8, markeredgecolor="black", markeredgewidth=0.5,
           label="TSC1/TSC2 (mTOR pathway)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#FF7F0E",
           markersize=8, markeredgecolor="black", markeredgewidth=0.5,
           label="PLK1 (cell cycle)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#9467BD",
           markersize=8, markeredgecolor="black", markeredgewidth=0.5,
           label="BRD2 (epigenetic)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#6BAED6",
           markersize=7, label="Synthetic lethal (p < 0.05)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#CCCCCC",
           markersize=7, label="Not significant"),
]
ax.legend(handles=legend_elements, fontsize=7.5, loc="upper right",
          framealpha=0.9, edgecolor="lightgrey")

# Arrow annotation explaining direction
ax.annotate("← More essential\nin DICER1 mutants",
            xy=(ax.get_xlim()[0] * 0.7, ax.get_ylim()[1] * 0.15),
            fontsize=7, color="grey", ha="center", style="italic")

plt.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
print(f"Saved: {OUT}")
print(f"Total genes: {len(df)}")
print(f"Synthetic lethal (p<0.05, coef<-0.05): {mask_sl.sum()}")
print(f"Less essential (p<0.05, coef>0.05): {mask_less.sum()}")
