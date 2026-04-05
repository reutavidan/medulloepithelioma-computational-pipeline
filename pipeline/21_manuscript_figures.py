#!/usr/bin/env python3
"""
Figure 2: Multi-panel validation of PI3K/AKT/mTOR vulnerability in DICER1-mutant IO-MEPL.

Panel A: AKT inhibitor drug sensitivity (PRISM) - box plot
Panel B: Key miRNA bar chart (tumor vs control)
Panel C: TSC1/PTEN/EIF4EBP1 mRNA expression (IO-MEPL vs other embryonal)
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# ── paths ──
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(BASE, "results", "depmap")
OUT = os.path.join(RESULTS, "figure2_validation.png")

# ── style ──
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
})

COL_MUT = "#E64B35"    # DICER1-mutant / IO-MEPL / tumor
COL_WT  = "#4DBBD5"    # wildtype / control
COL_NS  = "#AAAAAA"    # not significant

# ── load data ──
prism = pd.read_csv(os.path.join(RESULTS, "drug_sensitivity_prism.tsv"), sep="\t")
mirna = pd.read_csv(os.path.join(RESULTS, "mepl_mirna_de.tsv"), sep="\t")
mrna  = pd.read_csv(os.path.join(RESULTS, "mepl_nanostring_full_de.tsv"), sep="\t")

# ════════════════════════════════════════════════════════════════
# Figure layout: 3 panels side by side
# ════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.5),
                         gridspec_kw={"width_ratios": [1, 1.2, 1]})

# ────────────────────────────────────────────────────────────────
# PANEL A: AKT inhibitor drug sensitivity (PRISM)
# ────────────────────────────────────────────────────────────────
ax = axes[0]

# Top drug hits to show (sorted by LFC_Diff)
drugs_of_interest = [
    "GSK2110183",   # AKT inhibitor - #1 hit
    "verdiperstat",
    "vadadustat",
    "SAM-315",
    "SBHA",
    "lotamilast",
]
drug_data = prism[prism["Drug"].isin(drugs_of_interest)].copy()
drug_data = drug_data.sort_values("LFC_Diff")

colors = []
labels = []
for _, row in drug_data.iterrows():
    if row["Drug"] == "GSK2110183":
        colors.append(COL_MUT)
        labels.append(f"GSK2110183\n(AKT-i)")
    else:
        colors.append(COL_NS)
        labels.append(row["Drug"])

y_pos = range(len(drug_data))
bars = ax.barh(y_pos, drug_data["LFC_Diff"].values, color=colors,
               edgecolor="white", height=0.6)

ax.set_yticks(list(y_pos))
ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("Δ LFC (mutant − wildtype)")
ax.set_title("A  Drug sensitivity (PRISM)", fontweight="bold", loc="left")
ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")

# Add p-value annotations
for i, (_, row) in enumerate(drug_data.iterrows()):
    p = row["p_value"]
    stars = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
    if stars:
        x_pos = row["LFC_Diff"] - 0.01
        ax.text(x_pos, i, f"p={p:.3f}", va="center", ha="right",
                fontsize=6.5, color="black")

ax.text(0.02, 0.97, "← mutant more sensitive",
        transform=ax.transAxes, fontsize=6.5, color="grey",
        va="top", style="italic")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# ────────────────────────────────────────────────────────────────
# PANEL B: Key miRNA bar chart (tumor vs control)
# ────────────────────────────────────────────────────────────────
ax = axes[1]

mirnas_show = ["hsa-miR-217", "hsa-miR-130b", "hsa-miR-21",
               "hsa-miR-19b", "hsa-miR-19a", "hsa-miR-99a"]
mirna_labels = ["miR-217\n(→TSC2)", "miR-130b\n(→TSC1)", "miR-21\n(→PTEN/TSC1/2)",
                "miR-19b\n(→PTEN)", "miR-19a\n(→PTEN)", "miR-99a\n(→mTOR)"]

mirna_sub = mirna[mirna["miRNA"].isin(mirnas_show)].copy()
# Ensure order matches
mirna_sub = mirna_sub.set_index("miRNA").loc[mirnas_show].reset_index()

x = np.arange(len(mirnas_show))
width = 0.35

bars_tumor = ax.bar(x - width/2, mirna_sub["mean_tumor"].values, width,
                    label="IO-MEPL (n=7)", color=COL_MUT, edgecolor="white")
bars_ctrl  = ax.bar(x + width/2, mirna_sub["mean_control"].values, width,
                    label="Control (n=8)", color=COL_WT, edgecolor="white")

ax.set_xticks(x)
ax.set_xticklabels(mirna_labels, fontsize=7, rotation=25, ha="right")
ax.set_ylabel("Log2 expression")
ax.set_title("B  miRNA expression (GSE62367)", fontweight="bold", loc="left")
ax.legend(fontsize=7, loc="upper right", framealpha=0.9)

# Significance stars
for i, (_, row) in enumerate(mirna_sub.iterrows()):
    p = row["p_value"]
    fdr = row["FDR"]
    stars = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
    if stars:
        max_h = max(row["mean_tumor"], row["mean_control"])
        ax.text(i, max_h + 0.3, stars, ha="center", fontsize=9, fontweight="bold")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# ────────────────────────────────────────────────────────────────
# PANEL C: mRNA expression (IO-MEPL vs other embryonal tumors)
# ────────────────────────────────────────────────────────────────
ax = axes[2]

genes_show = ["PTEN", "TSC1", "EIF4EBP1"]
gene_labels_display = ["PTEN", "TSC1", "EIF4EBP1\n(4E-BP1)"]
mrna_sub = mrna[mrna["Gene"].isin(genes_show)].copy()
mrna_sub = mrna_sub.set_index("Gene").loc[genes_show].reset_index()

x = np.arange(len(genes_show))

bars_mepl  = ax.bar(x - width/2, mrna_sub["Mean_IOMEPL"].values, width,
                    label="IO-MEPL (n=8)", color=COL_MUT, edgecolor="white")
bars_other = ax.bar(x + width/2, mrna_sub["Mean_Other"].values, width,
                    label="Other embryonal (n=16)", color=COL_WT, edgecolor="white")

ax.set_xticks(x)
ax.set_xticklabels(gene_labels_display, fontsize=8)
ax.set_ylabel("NanoString counts")
ax.set_title("C  mRNA expression (GSE173763)", fontweight="bold", loc="left")
ax.legend(fontsize=7, loc="upper right", framealpha=0.9)

# Significance and direction
for i, (_, row) in enumerate(mrna_sub.iterrows()):
    fdr = row["FDR"]
    p = row["p_value"]
    if fdr < 0.05:
        label = f"FDR={fdr:.3f}"
    elif p < 0.1:
        label = f"p={p:.3f}"
    else:
        label = ""
    if label:
        max_h = max(row["Mean_IOMEPL"], row["Mean_Other"])
        ax.text(i, max_h + 40, label, ha="center", fontsize=6.5)
        # Draw bracket
        y_bar = max_h + 20
        ax.plot([i - width/2, i - width/2, i + width/2, i + width/2],
                [y_bar - 10, y_bar, y_bar, y_bar - 10],
                color="black", linewidth=0.7)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# ── finalize ──
plt.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
print(f"Saved: {OUT}")
print(f"Panel A: {len(drug_data)} drugs shown")
print(f"Panel B: {len(mirna_sub)} miRNAs shown")
print(f"Panel C: {len(mrna_sub)} genes shown")
