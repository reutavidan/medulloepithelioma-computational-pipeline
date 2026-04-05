#!/usr/bin/env python3
"""
Developmental arrest analysis: Cross-reference Berdasco NPE developmental
methylation program with DICER1-mutant vulnerabilities.

Hypothesis: IO-MEPL is a developmental arrest tumor. Genes that should be
silenced during normal NPE maturation (Berdasco DeltaBeta > 0) are the same
genes that DICER1-mutant cells depend on for survival.

Data sources:
  - Berdasco NPE methylation (adult - embryo) from multi_omics_explorer_table
  - DICER1 CRISPR dependency (lineage-corrected) from DepMap
  - IO-MEPL miRNA dysregulation and target connections
  - IO-MEPL mRNA expression (NanoString)
  - Ciliary body expression (Lou et al. scRNA-seq)
"""

import os, warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore")

# ── paths ──
MEPL = "/Users/reutavidan/medulloepithelioma_analysis/results/depmap"
OMICS = "/Users/reutavidan/mouse_lens_methylation/schey_analysis/multi_omics_explorer_table.csv"
OUT_DIR = os.path.join(MEPL)

# ── style ──
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
})

COL_SIL = "#E64B35"     # silenced in adult (should be OFF)
COL_ACT = "#4DBBD5"     # activated in adult (should be ON)
COL_DEP = "#3C5488"     # DICER1-dependent
COL_HIT = "#7E57C2"     # overlap / key hits
COL_NS = "#CCCCCC"


def main():
    # ================================================================
    # 1. Load data
    # ================================================================
    print("Loading data...")

    # Berdasco NPE methylation + CB expression from multi-omics table
    omics = pd.read_csv(OMICS)
    print(f"  Multi-omics table: {len(omics)} genes")

    # DICER1 CRISPR dependency
    crispr = pd.read_csv(os.path.join(MEPL, "lineage_corrected_dependencies.tsv"), sep="\t")
    print(f"  CRISPR dependencies: {len(crispr)} genes")

    # IO-MEPL miRNA DE
    mirna = pd.read_csv(os.path.join(MEPL, "mepl_mirna_de.tsv"), sep="\t")
    print(f"  miRNA DE: {len(mirna)} miRNAs")

    # miRNA-target connections
    mirna_targets = pd.read_csv(os.path.join(MEPL, "mepl_mirna_target_connections.tsv"), sep="\t")
    print(f"  miRNA-target pairs: {len(mirna_targets)}")

    # IO-MEPL mRNA (NanoString)
    mrna = pd.read_csv(os.path.join(MEPL, "mepl_nanostring_full_de.tsv"), sep="\t")
    print(f"  mRNA DE: {len(mrna)} genes")

    # ================================================================
    # 2. Merge Berdasco + CRISPR
    # ================================================================
    # Berdasco: NPE_Meth_DeltaBeta > 0 = silenced during normal maturation
    #           NPE_Meth_DeltaBeta < 0 = activated during normal maturation
    berdasco = omics[["Gene", "NPE_Meth_DeltaBeta", "NPE_Meth_N_Probes",
                       "CB_Expr_Mean", "CB_Expr_Pct"]].dropna(subset=["NPE_Meth_DeltaBeta"])
    print(f"\n  Genes with Berdasco NPE data: {len(berdasco)}")

    # Merge with CRISPR
    merged = berdasco.merge(crispr[["Gene", "DICER1_coef", "DICER1_se", "p_value", "FDR"]],
                            on="Gene", how="inner")
    print(f"  Genes with both Berdasco + CRISPR: {len(merged)}")

    # ================================================================
    # 3. Core question: Are DICER1-dependent genes enriched among
    #    genes that should be SILENCED during normal NPE maturation?
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 1: Correlation between developmental silencing and DICER1 dependency")
    print("=" * 70)

    # Correlation: NPE_Meth_DeltaBeta vs DICER1_coef
    r, p = stats.pearsonr(merged["NPE_Meth_DeltaBeta"], merged["DICER1_coef"])
    rho, p_rho = stats.spearmanr(merged["NPE_Meth_DeltaBeta"], merged["DICER1_coef"])
    print(f"  Pearson r = {r:.4f}, p = {p:.4g}")
    print(f"  Spearman ρ = {rho:.4f}, p = {p_rho:.4g}")

    # Bin analysis: genes silenced (DeltaBeta > 0.05) vs activated (< -0.05)
    silenced = merged[merged["NPE_Meth_DeltaBeta"] > 0.05]
    activated = merged[merged["NPE_Meth_DeltaBeta"] < -0.05]
    neutral = merged[merged["NPE_Meth_DeltaBeta"].abs() <= 0.05]

    print(f"\n  Developmentally silenced genes (DeltaBeta > 0.05): {len(silenced)}")
    print(f"    Mean DICER1_coef: {silenced['DICER1_coef'].mean():.4f}")
    print(f"  Developmentally activated genes (DeltaBeta < -0.05): {len(activated)}")
    print(f"    Mean DICER1_coef: {activated['DICER1_coef'].mean():.4f}")
    print(f"  Neutral genes: {len(neutral)}")
    print(f"    Mean DICER1_coef: {neutral['DICER1_coef'].mean():.4f}")

    t_sil_vs_act, p_sil_vs_act = stats.ttest_ind(
        silenced["DICER1_coef"], activated["DICER1_coef"], equal_var=False)
    print(f"\n  T-test silenced vs activated DICER1_coef: t={t_sil_vs_act:.3f}, p={p_sil_vs_act:.4g}")

    # Enrichment: among top DICER1 dependencies (p < 0.05, negative coef),
    # are they more likely to be developmentally silenced?
    dep_genes = merged[(merged["DICER1_coef"] < 0) & (merged["p_value"] < 0.05)]
    non_dep = merged[~merged["Gene"].isin(dep_genes["Gene"])]

    dep_silenced = (dep_genes["NPE_Meth_DeltaBeta"] > 0.05).sum()
    dep_total = len(dep_genes)
    nondep_silenced = (non_dep["NPE_Meth_DeltaBeta"] > 0.05).sum()
    nondep_total = len(non_dep)

    # Fisher's exact test
    from scipy.stats import fisher_exact
    table = [[dep_silenced, dep_total - dep_silenced],
             [nondep_silenced, nondep_total - nondep_silenced]]
    odds, p_fisher = fisher_exact(table, alternative="greater")
    print(f"\n  DICER1-dependent genes (p<0.05, coef<0): {dep_total}")
    print(f"    Of these, developmentally silenced: {dep_silenced} ({100*dep_silenced/dep_total:.1f}%)")
    print(f"  Non-dependent genes: {nondep_total}")
    print(f"    Of these, developmentally silenced: {nondep_silenced} ({100*nondep_silenced/nondep_total:.1f}%)")
    print(f"  Fisher's exact OR={odds:.2f}, p={p_fisher:.4g}")

    # ================================================================
    # 4. Key genes: Where do TSC1, TSC2, PTEN, PLK1, BRD2 fall?
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 2: Key DICER1-dependent genes in the developmental program")
    print("=" * 70)

    key_genes = ["TSC1", "TSC2", "PTEN", "PLK1", "BRD2", "MTOR",
                 "AKT1", "AKT2", "PIK3CA", "EIF4EBP1", "RPS6KB1"]

    print(f"\n  {'Gene':<10s} {'NPE_DeltaBeta':>14s} {'Dev_Status':<18s} "
          f"{'DICER1_coef':>12s} {'CRISPR_p':>10s} {'CB_Expr':>8s}")
    print("-" * 80)

    for gene in key_genes:
        row_b = berdasco[berdasco["Gene"] == gene]
        row_c = crispr[crispr["Gene"] == gene]

        db = row_b["NPE_Meth_DeltaBeta"].values[0] if len(row_b) > 0 else np.nan
        cb_expr = row_b["CB_Expr_Mean"].values[0] if len(row_b) > 0 else np.nan
        coef = row_c["DICER1_coef"].values[0] if len(row_c) > 0 else np.nan
        pval = row_c["p_value"].values[0] if len(row_c) > 0 else np.nan

        if not np.isnan(db):
            if db > 0.05:
                status = "SILENCED in adult"
            elif db < -0.05:
                status = "ACTIVATED in adult"
            else:
                status = "neutral"
        else:
            status = "no data"

        db_str = f"{db:.4f}" if not np.isnan(db) else "N/A"
        coef_str = f"{coef:.4f}" if not np.isnan(coef) else "N/A"
        p_str = f"{pval:.4f}" if not np.isnan(pval) else "N/A"
        cb_str = f"{cb_expr:.4f}" if not np.isnan(cb_expr) else "N/A"

        sig = " *" if (not np.isnan(pval) and pval < 0.05 and not np.isnan(coef) and coef < 0) else ""
        print(f"  {gene:<10s} {db_str:>14s} {status:<18s} {coef_str:>12s} {p_str:>10s} {cb_str:>8s}{sig}")

    # ================================================================
    # 5. miRNA-mediated developmental program
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 3: miRNAs dysregulated in IO-MEPL targeting developmental genes")
    print("=" * 70)

    # Key upregulated miRNAs and their targets
    mirna_up = mirna_targets[mirna_targets["log2FC"] > 0].copy()
    mirna_down = mirna_targets[mirna_targets["log2FC"] < 0].copy()

    # For each target gene, check if it should be silenced in adult NPE
    mirna_targets_dev = mirna_targets.merge(
        berdasco[["Gene", "NPE_Meth_DeltaBeta"]], on="Gene", how="left")

    # Upregulated miRNAs → their targets should be repressed
    # If target is a gene that should be SILENCED in adult NPE, the miRNA is HELPING maturation
    # If target is a gene that should be ACTIVATED in adult NPE, the miRNA is BLOCKING maturation
    up_mirna_targets = mirna_targets_dev[mirna_targets_dev["log2FC"] > 1]  # log2FC > 1 in tumor
    down_mirna_targets = mirna_targets_dev[mirna_targets_dev["log2FC"] < -1]

    print(f"\n  Upregulated miRNAs (in IO-MEPL) targeting developmental genes:")
    print(f"  {'miRNA':<20s} {'Target':<10s} {'miRNA_log2FC':>12s} {'Target_NPE_DB':>14s} {'Interpretation':<30s}")
    print("-" * 90)

    for _, row in up_mirna_targets.iterrows():
        gene = row["Gene"]
        mirna_name = row["miRNA"]
        lfc = row["log2FC"]
        db = row.get("NPE_Meth_DeltaBeta", np.nan)
        if np.isnan(db):
            interp = "no NPE data"
        elif db > 0.02:
            interp = "target should be OFF → redundant"
        elif db < -0.02:
            interp = "target should be ON → BLOCKS maturation!"
        else:
            interp = "neutral target"

        if gene in ["TSC1", "TSC2", "PTEN", "AKT1", "MTOR", "PLK1", "BRD2", "BRD4",
                     "PIK3CA", "EIF4EBP1", "RPS6KB1"] or abs(db) > 0.05 if not np.isnan(db) else False:
            print(f"  {mirna_name:<20s} {gene:<10s} {lfc:>12.2f} {db:>14.4f}" if not np.isnan(db)
                  else f"  {mirna_name:<20s} {gene:<10s} {lfc:>12.2f} {'N/A':>14s}",
                  f" {interp}")

    # ================================================================
    # 6. NanoString mRNA: developmental context
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 4: IO-MEPL mRNA expression vs developmental methylation")
    print("=" * 70)

    mrna_dev = mrna.merge(berdasco[["Gene", "NPE_Meth_DeltaBeta"]], on="Gene", how="left")
    mrna_sig = mrna_dev[(mrna_dev["FDR"] < 0.1) | (mrna_dev["p_value"] < 0.05)].copy()
    mrna_sig = mrna_sig.sort_values("p_value")

    # Genes downregulated in IO-MEPL: are they genes that should be ACTIVATED in adult NPE?
    mrna_down_mepl = mrna_sig[mrna_sig["log2FC"] < 0]
    mrna_up_mepl = mrna_sig[mrna_sig["log2FC"] > 0]

    print(f"\n  Significantly downregulated in IO-MEPL (n={len(mrna_down_mepl)}):")
    print(f"    Mean NPE_DeltaBeta: {mrna_down_mepl['NPE_Meth_DeltaBeta'].mean():.4f}")
    print(f"    (negative = should be ACTIVATED in adult → IO-MEPL has LESS of these)")
    print(f"\n  Significantly upregulated in IO-MEPL (n={len(mrna_up_mepl)}):")
    print(f"    Mean NPE_DeltaBeta: {mrna_up_mepl['NPE_Meth_DeltaBeta'].mean():.4f}")
    print(f"    (positive = should be SILENCED in adult → IO-MEPL has MORE of these)")

    # Key genes
    print(f"\n  Key genes in IO-MEPL mRNA with developmental context:")
    print(f"  {'Gene':<12s} {'log2FC':>8s} {'FDR':>8s} {'NPE_DB':>8s} {'Dev_Status':<20s}")
    print("-" * 60)
    for _, row in mrna_sig.head(30).iterrows():
        db = row.get("NPE_Meth_DeltaBeta", np.nan)
        if np.isnan(db):
            status = "no data"
        elif db > 0.05:
            status = "SILENCED in adult"
        elif db < -0.05:
            status = "ACTIVATED in adult"
        else:
            status = "neutral"
        db_s = f"{db:.4f}" if not np.isnan(db) else "N/A"
        print(f"  {row['Gene']:<12s} {row['log2FC']:>8.2f} {row['FDR']:>8.3f} {db_s:>8s} {status}")

    # ================================================================
    # 7. FIGURE
    # ================================================================
    print("\n" + "=" * 70)
    print("Generating figure...")
    print("=" * 70)

    fig = plt.figure(figsize=(15, 12))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.3)

    # ── Panel A: Scatter — Berdasco DeltaBeta vs DICER1 coefficient ──
    ax = fig.add_subplot(gs[0, 0])

    ax.scatter(merged["NPE_Meth_DeltaBeta"], merged["DICER1_coef"],
               c=COL_NS, s=3, alpha=0.3, rasterized=True, zorder=1)

    # Highlight key genes
    for gene in ["TSC1", "TSC2", "PTEN", "PLK1", "BRD2", "MTOR"]:
        row = merged[merged["Gene"] == gene]
        if len(row) > 0:
            x = row["NPE_Meth_DeltaBeta"].values[0]
            y = row["DICER1_coef"].values[0]
            color = COL_HIT if row["p_value"].values[0] < 0.05 and y < 0 else COL_DEP
            ax.scatter(x, y, c=color, s=80, edgecolor="black", linewidth=0.8,
                       zorder=5, marker="D")
            ax.annotate(gene, (x, y), fontsize=8, fontweight="bold",
                        xytext=(5, 5), textcoords="offset points", color=color)

    ax.axhline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")

    # Quadrant labels
    ax.text(0.02, 0.02, "Activated in adult\nNot DICER1-dependent",
            transform=ax.transAxes, fontsize=6.5, color="grey", style="italic")
    ax.text(0.02, 0.95, "Activated in adult\nDICER1-dependent",
            transform=ax.transAxes, fontsize=6.5, color="grey", style="italic", va="top")
    ax.text(0.95, 0.02, "Silenced in adult\nNot dependent",
            transform=ax.transAxes, fontsize=6.5, color="grey", style="italic", ha="right")
    ax.text(0.95, 0.95, "Silenced in adult\nDICER1-dependent",
            transform=ax.transAxes, fontsize=6.5, color=COL_HIT, style="italic",
            ha="right", va="top", fontweight="bold")

    ax.set_xlabel("NPE developmental methylation\n(Berdasco: adult − embryo)")
    ax.set_ylabel("DICER1 dependency\n(CRISPR coefficient, negative = more essential)")
    ax.set_title("A  Developmental silencing vs DICER1 dependency\n"
                 f"    Pearson r={r:.3f}, p={p:.2g}",
                 fontweight="bold", loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel B: Box plot — DICER1 coef by developmental status ──
    ax = fig.add_subplot(gs[0, 1])

    box_data = [silenced["DICER1_coef"].values,
                neutral["DICER1_coef"].values,
                activated["DICER1_coef"].values]
    box_labels = [f"Silenced\nin adult\n(n={len(silenced)})",
                  f"Neutral\n(n={len(neutral)})",
                  f"Activated\nin adult\n(n={len(activated)})"]
    box_colors = [COL_SIL, COL_NS, COL_ACT]

    bp = ax.boxplot(box_data, labels=box_labels, patch_artist=True,
                    widths=0.5, showfliers=False,
                    medianprops=dict(color="black", linewidth=1.5))
    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.6)

    # Significance bracket
    y_max = max(d.max() for d in box_data if len(d) > 0)
    y_bracket = y_max + 0.05
    ax.plot([1, 1, 3, 3], [y_bracket, y_bracket + 0.02, y_bracket + 0.02, y_bracket],
            color="black", linewidth=1)
    sig_str = f"p={p_sil_vs_act:.2g}" if p_sil_vs_act < 0.05 else f"p={p_sil_vs_act:.2f}"
    ax.text(2, y_bracket + 0.03, sig_str, ha="center", fontsize=8, fontweight="bold")

    ax.axhline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.set_ylabel("DICER1 dependency coefficient\n(negative = more essential)")
    ax.set_title("B  DICER1 dependency by developmental\n    methylation status (Berdasco)",
                 fontweight="bold", loc="left")
    ax.text(0.5, 0.02, "← more essential in DICER1-mutant",
            transform=ax.transAxes, fontsize=7, color="grey", style="italic", ha="center")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel C: Key genes — developmental + dependency + tumor expression ──
    ax = fig.add_subplot(gs[1, 0])

    plot_genes = ["TSC2", "TSC1", "PTEN", "PLK1", "BRD2", "MTOR",
                  "EIF4EBP1", "PIK3CA", "AKT1"]
    plot_data = []
    for gene in plot_genes:
        row_b = berdasco[berdasco["Gene"] == gene]
        row_c = crispr[crispr["Gene"] == gene]
        row_m = mrna[mrna["Gene"] == gene]
        db = row_b["NPE_Meth_DeltaBeta"].values[0] if len(row_b) > 0 else 0
        coef = row_c["DICER1_coef"].values[0] if len(row_c) > 0 else 0
        coef_p = row_c["p_value"].values[0] if len(row_c) > 0 else 1
        mrna_lfc = row_m["log2FC"].values[0] if len(row_m) > 0 else 0
        mrna_p = row_m["p_value"].values[0] if len(row_m) > 0 else 1
        plot_data.append({
            "Gene": gene, "NPE_DB": db, "DICER1_coef": coef,
            "DICER1_p": coef_p, "mRNA_lfc": mrna_lfc, "mRNA_p": mrna_p
        })
    pdf = pd.DataFrame(plot_data)

    y = np.arange(len(plot_genes))
    # Three metrics side by side as horizontal bars
    bar_height = 0.25

    # Normalize for visualization
    db_max = pdf["NPE_DB"].abs().max()
    coef_max = pdf["DICER1_coef"].abs().max()
    mrna_max = pdf["mRNA_lfc"].abs().max()

    # Developmental methylation
    bars1 = ax.barh(y + bar_height, pdf["NPE_DB"] / db_max if db_max > 0 else pdf["NPE_DB"],
                     bar_height, label="NPE methylation\n(+silenced, −activated)",
                     color=COL_SIL, alpha=0.7, edgecolor="white")
    # CRISPR dependency
    bars2 = ax.barh(y, pdf["DICER1_coef"] / coef_max if coef_max > 0 else pdf["DICER1_coef"],
                     bar_height, label="DICER1 dependency\n(−more essential)",
                     color=COL_DEP, alpha=0.7, edgecolor="white")
    # Tumor mRNA
    bars3 = ax.barh(y - bar_height, pdf["mRNA_lfc"] / mrna_max if mrna_max > 0 else pdf["mRNA_lfc"],
                     bar_height, label="IO-MEPL mRNA\n(−downregulated)",
                     color=COL_HIT, alpha=0.7, edgecolor="white")

    # Stars for significance
    for i, (_, row) in enumerate(pdf.iterrows()):
        if row["DICER1_p"] < 0.05 and row["DICER1_coef"] < 0:
            ax.text(1.05, i, "*", fontsize=12, fontweight="bold", color=COL_DEP, va="center")
        if row["mRNA_p"] < 0.05:
            ax.text(1.15, i - bar_height, "*", fontsize=12, fontweight="bold",
                    color=COL_HIT, va="center")

    ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.set_yticks(y)
    ax.set_yticklabels(plot_genes, fontsize=9, fontweight="bold")
    ax.set_xlabel("Normalized effect (see legend for sign convention)")
    ax.set_title("C  Multi-layer evidence per gene\n"
                 "    Developmental program × CRISPR × tumor mRNA",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=7, loc="lower right", framealpha=0.9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel D: Conceptual model ──
    ax = fig.add_subplot(gs[1, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("D  Developmental arrest model of IO-MEPL",
                 fontweight="bold", loc="left")

    # Draw flow diagram
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

    def draw_box(ax, x, y, w, h, text, color, fontsize=8):
        box = FancyBboxPatch((x - w/2, y - h/2), w, h,
                             boxstyle="round,pad=0.15", facecolor=color,
                             edgecolor="black", linewidth=1, alpha=0.8)
        ax.add_patch(box)
        ax.text(x, y, text, ha="center", va="center", fontsize=fontsize,
                fontweight="bold", wrap=True)

    def draw_arrow(ax, x1, y1, x2, y2, text="", color="black"):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1.5))
        if text:
            mx, my = (x1+x2)/2, (y1+y2)/2
            ax.text(mx + 0.3, my, text, fontsize=6.5, color=color, style="italic")

    # Normal pathway
    draw_box(ax, 2.5, 9, 3.5, 0.9, "Embryonic NPE\n(proliferative progenitor)", "#FFF3E0")
    draw_arrow(ax, 2.5, 8.5, 2.5, 7.5, "miRNA-mediated\ndifferentiation", "green")
    draw_box(ax, 2.5, 7, 3.5, 0.9, "Adult NPE\n(quiescent, mature)", "#E8F5E9")
    ax.text(2.5, 6.2, "TSC1/TSC2 silenced\nPTEN silenced\nProliferative genes OFF",
            ha="center", fontsize=7, color="green", style="italic")

    # DICER1-mutant pathway
    draw_box(ax, 7.5, 9, 3.5, 0.9, "Embryonic NPE\n+ DICER1 mutation", "#FFEBEE")
    draw_arrow(ax, 7.5, 8.5, 7.5, 7.5, "miRNA processing\nBROKEN", "red")
    draw_box(ax, 7.5, 7, 3.5, 0.9, "ARRESTED progenitor\n(IO-MEPL)", COL_SIL)
    ax.text(7.5, 6.2, "TSC1/TSC2 still active\nPTEN active\nmTOR partially restrained",
            ha="center", fontsize=7, color="red", style="italic")

    # Therapeutic arrows
    draw_arrow(ax, 7.5, 6.7, 7.5, 5.0, "", "#7E57C2")
    draw_box(ax, 7.5, 4.3, 4, 1.2,
             "Vulnerabilities:\n• TSC1/TSC2 dependency (CRISPR)\n"
             "• HDAC inhibitors (epigenetic)\n"
             "→ push arrested cell to collapse",
             "#EDE7F6", fontsize=7)

    # Labels
    ax.text(2.5, 9.8, "NORMAL", ha="center", fontsize=9, fontweight="bold", color="green")
    ax.text(7.5, 9.8, "DICER1-MUTANT", ha="center", fontsize=9, fontweight="bold", color="red")

    ax.text(5, 4.3, "Berdasco\nNPE data", ha="center", fontsize=7, color="grey",
            bbox=dict(boxstyle="round", facecolor="white", edgecolor="grey", alpha=0.8))

    # ── Save ──
    out_png = os.path.join(OUT_DIR, "figure_developmental_arrest.png")
    out_pdf = os.path.join(OUT_DIR, "figure_developmental_arrest.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    print(f"\nSaved: {out_png}")
    print(f"Saved: {out_pdf}")

    # ── Save summary table ──
    summary = merged[["Gene", "NPE_Meth_DeltaBeta", "NPE_Meth_N_Probes",
                       "CB_Expr_Mean", "CB_Expr_Pct",
                       "DICER1_coef", "p_value", "FDR"]].copy()
    summary = summary.sort_values("p_value")
    summary.to_csv(os.path.join(OUT_DIR, "developmental_arrest_crossref.tsv"),
                   sep="\t", index=False, float_format="%.6f")
    print(f"Saved: {os.path.join(OUT_DIR, 'developmental_arrest_crossref.tsv')}")


if __name__ == "__main__":
    main()
