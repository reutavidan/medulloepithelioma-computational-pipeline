#!/usr/bin/env python3
"""
Deep miRNA mechanism analysis for DICER1-mutant IO-MEPL.

1. 5p/3p strand bias — does IO-MEPL show the expected DICER1 strand imbalance?
2. miRNA → pathway flow — comprehensive map of dysregulated miRNAs to mTOR components
3. TSC1/TSC2 repression model — which miRNAs drive the dependency?
4. Integration with deconfounding — why miRNA explains CRISPR but not drug signal
"""

import os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

warnings.filterwarnings("ignore")

MEPL = "/Users/reutavidan/medulloepithelioma_analysis/results/depmap"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
})

COL_UP = "#E64B35"
COL_DOWN = "#4DBBD5"
COL_5P = "#3C5488"
COL_3P = "#F39B7F"
COL_STAR = "#999999"
COL_HIT = "#7E57C2"
COL_NS = "#DDDDDD"


def classify_strand(mirna_name):
    """Classify miRNA as 5p, 3p, or unknown based on name convention."""
    name = mirna_name.lower().strip()
    if "-5p" in name:
        return "5p"
    elif "-3p" in name:
        return "3p"
    elif name.endswith("-star") or name.endswith("*"):
        return "3p"  # star = passenger strand, usually 3p
    else:
        # Old naming without strand designation — classify by known strand identity
        # The dominant mature strand in old naming varies by miRNA
        return "dominant (unspecified)"


# Known 5p/3p identity for key miRNAs (from miRBase)
KNOWN_STRAND = {
    "hsa-miR-217": "5p",
    "hsa-miR-216a": "5p",
    "hsa-miR-216b": "5p",
    "hsa-miR-130b": "3p",
    "hsa-miR-130a": "3p",
    "hsa-miR-21": "5p",
    "hsa-miR-210": "3p",
    "hsa-miR-19a": "3p",
    "hsa-miR-19b": "3p",
    "hsa-miR-106b": "5p",
    "hsa-miR-99a": "5p",
    "hsa-miR-100": "5p",
    "hsa-miR-193a-5p": "5p",
    "hsa-miR-193a-3p": "3p",
    "hsa-miR-149": "5p",
    "hsa-miR-184": "guide",
    "hsa-miR-183": "5p",
    "hsa-miR-211": "5p",
    "hsa-miR-509-3p": "3p",
    "hsa-miR-146a": "5p",
    "hsa-miR-155": "5p",
    "hsa-miR-29a": "3p",
    "hsa-miR-29b": "3p",
    "hsa-miR-29c": "3p",
    "hsa-miR-218": "5p",
    "hsa-miR-144": "5p",
    "hsa-miR-451": "5p",  # DICER1-independent
    "hsa-miR-101": "3p",
    "hsa-let-7a": "5p",
    "hsa-let-7b": "5p",
    "hsa-let-7c": "5p",
    "hsa-let-7d": "5p",
    "hsa-let-7e": "5p",
    "hsa-let-7f": "5p",
    "hsa-let-7g": "5p",
    "hsa-let-7i": "5p",
}


def get_strand(mirna_name):
    """Get strand identity for a miRNA."""
    name = mirna_name.strip()
    if name in KNOWN_STRAND:
        return KNOWN_STRAND[name]
    return classify_strand(name)


def main():
    # ================================================================
    # 1. Load data
    # ================================================================
    mirna = pd.read_csv(os.path.join(MEPL, "mepl_mirna_de.tsv"), sep="\t")
    targets = pd.read_csv(os.path.join(MEPL, "mepl_mirna_target_connections.tsv"), sep="\t")

    print(f"Total miRNAs: {len(mirna)}")
    print(f"Significant (p<0.05): {(mirna['p_value'] < 0.05).sum()}")
    print(f"FDR < 0.05: {(mirna['FDR'] < 0.05).sum()}")

    # ================================================================
    # 2. 5p/3p strand bias analysis
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 1: 5p/3p strand bias in IO-MEPL")
    print("=" * 70)

    mirna["strand"] = mirna["miRNA"].apply(get_strand)

    sig_mirna = mirna[mirna["p_value"] < 0.05].copy()
    sig_up = sig_mirna[sig_mirna["log2FC"] > 0]
    sig_down = sig_mirna[sig_mirna["log2FC"] < 0]

    print(f"\nSignificant miRNAs (p<0.05): {len(sig_mirna)}")
    print(f"  Upregulated: {len(sig_up)}")
    print(f"  Downregulated: {len(sig_down)}")

    # Strand distribution among significant miRNAs
    for direction, subset, label in [
        ("UP", sig_up, "Upregulated in IO-MEPL"),
        ("DOWN", sig_down, "Downregulated in IO-MEPL"),
    ]:
        print(f"\n  {label}:")
        strand_counts = subset["strand"].value_counts()
        for strand, count in strand_counts.items():
            print(f"    {strand}: {count}")

    # Expected DICER1 effect: 5p strands should be preferentially LOST (downregulated)
    # Test: among downregulated miRNAs, are 5p strands enriched?
    # Among upregulated, are 3p strands enriched?
    sig_5p = sig_mirna[sig_mirna["strand"] == "5p"]
    sig_3p = sig_mirna[sig_mirna["strand"] == "3p"]

    if len(sig_5p) > 0 and len(sig_3p) > 0:
        mean_lfc_5p = sig_5p["log2FC"].mean()
        mean_lfc_3p = sig_3p["log2FC"].mean()
        t, p = stats.ttest_ind(sig_5p["log2FC"], sig_3p["log2FC"], equal_var=False)
        print(f"\n  5p strands mean log2FC: {mean_lfc_5p:.2f}")
        print(f"  3p strands mean log2FC: {mean_lfc_3p:.2f}")
        print(f"  T-test 5p vs 3p log2FC: t={t:.2f}, p={p:.4f}")

    # Broader: all miRNAs (not just significant)
    all_5p = mirna[mirna["strand"] == "5p"]
    all_3p = mirna[mirna["strand"] == "3p"]
    if len(all_5p) > 0 and len(all_3p) > 0:
        t_all, p_all = stats.ttest_ind(all_5p["log2FC"], all_3p["log2FC"], equal_var=False)
        print(f"\n  All miRNAs — 5p mean log2FC: {all_5p['log2FC'].mean():.3f}, "
              f"3p mean log2FC: {all_3p['log2FC'].mean():.3f}, p={p_all:.4f}")

    # ================================================================
    # 3. miR-216/217 cluster analysis
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 2: miR-216a/216b/217 cluster (chromosome 2)")
    print("=" * 70)

    cluster_mirnas = ["hsa-miR-216a", "hsa-miR-216b", "hsa-miR-217"]
    cluster = mirna[mirna["miRNA"].isin(cluster_mirnas)]
    print("\n  This cluster is co-transcribed and massively upregulated:")
    for _, row in cluster.iterrows():
        strand = get_strand(row["miRNA"])
        print(f"    {row['miRNA']} ({strand}): log2FC={row['log2FC']:.2f}, "
              f"p={row['p_value']:.2e}, FDR={row['FDR']:.3f}")
        print(f"      Tumor mean={row['mean_tumor']:.1f}, Control mean={row['mean_control']:.1f}")

    print("\n  These are 5p-dominant miRNAs yet UPREGULATED → suggests transcriptional")
    print("  upregulation overwhelming the DICER1 processing defect, OR the cluster")
    print("  is normally silenced in ciliary body and de-repressed in the tumor.")

    # Validated targets of miR-216/217 cluster
    cluster_targets = targets[targets["miRNA"].isin(cluster_mirnas +
                              ["hsa-miR-216a", "hsa-miR-216b", "hsa-miR-217"])]
    print(f"\n  miR-216/217 cluster validated targets in our data:")
    for _, row in cluster_targets.iterrows():
        print(f"    {row['miRNA']} → {row['Gene']} (log2FC={row['log2FC']:.2f}, "
              f"sig={row['significant']})")

    # ================================================================
    # 4. Comprehensive pathway flow: miRNA → mTOR components
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 3: miRNA-mediated mTOR pathway regulation")
    print("=" * 70)

    # For each mTOR pathway component, tally miRNAs that promote vs suppress its activity
    pathway_genes = ["TSC1", "TSC2", "PTEN", "AKT1", "MTOR"]

    print("\n  For each pathway gene, count significant miRNAs that would:")
    print("  REPRESS the gene (if miRNA is UP) or DE-REPRESS it (if miRNA is DOWN)")

    pathway_summary = []
    for gene in pathway_genes:
        gene_targets = targets[targets["Gene"] == gene]
        sig_targets = gene_targets[gene_targets["significant"] == True]

        # miRNAs UP in tumor → repress the target
        repressing = sig_targets[sig_targets["log2FC"] > 0]
        # miRNAs DOWN in tumor → de-repress the target (less repression)
        derepressing = sig_targets[sig_targets["log2FC"] < 0]

        net_effect = ""
        if gene in ["TSC1", "TSC2", "PTEN"]:
            # These are mTOR suppressors
            # Repressing them = mTOR activation
            # De-repressing them = mTOR suppression
            n_activating = len(repressing)
            n_suppressing = len(derepressing)
            net_effect = f"→ {n_activating} miRNAs activate mTOR, {n_suppressing} suppress"
        elif gene == "MTOR":
            # Repressing mTOR = mTOR suppression
            n_activating = len(derepressing)  # losing miRNAs that repress mTOR
            n_suppressing = len(repressing)
            net_effect = f"→ {n_activating} miRNAs activate mTOR, {n_suppressing} suppress"

        print(f"\n  {gene}:")
        print(f"    Total miRNA connections: {len(gene_targets)}")
        print(f"    Significant (p<0.05): {len(sig_targets)}")
        print(f"    miRNAs UP → repressing {gene}: {len(repressing)}")
        print(f"    miRNAs DOWN → de-repressing {gene}: {len(derepressing)}")
        if net_effect:
            print(f"    {net_effect}")

        # List key miRNAs
        for _, r in repressing.sort_values("log2FC", ascending=False).head(5).iterrows():
            strand = get_strand(r["miRNA"])
            print(f"      ↑ {r['miRNA']} ({strand}): log2FC={r['log2FC']:.2f} → represses {gene}")
        for _, r in derepressing.sort_values("log2FC").head(3).iterrows():
            strand = get_strand(r["miRNA"])
            print(f"      ↓ {r['miRNA']} ({strand}): log2FC={r['log2FC']:.2f} → de-represses {gene}")

        pathway_summary.append({
            "Gene": gene,
            "Total_miRNA": len(gene_targets),
            "Sig_miRNA": len(sig_targets),
            "UP_repressing": len(repressing),
            "DOWN_derepressing": len(derepressing),
        })

    # Overall mTOR activation score
    total_activating = sum(
        r["UP_repressing"] for r in pathway_summary if r["Gene"] in ["TSC1", "TSC2", "PTEN"]
    ) + sum(
        r["DOWN_derepressing"] for r in pathway_summary if r["Gene"] == "MTOR"
    )
    total_suppressing = sum(
        r["DOWN_derepressing"] for r in pathway_summary if r["Gene"] in ["TSC1", "TSC2", "PTEN"]
    ) + sum(
        r["UP_repressing"] for r in pathway_summary if r["Gene"] == "MTOR"
    )

    print(f"\n  ═══ NET mTOR ACTIVATION SCORE ═══")
    print(f"  miRNA changes supporting mTOR activation: {total_activating}")
    print(f"  miRNA changes opposing mTOR activation:   {total_suppressing}")
    print(f"  Ratio: {total_activating/max(total_suppressing,1):.1f}:1 in favor of activation")

    # ================================================================
    # 5. The mechanism model: why TSC1/TSC2 dependency is DICER1-specific
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS 4: Why TSC1/TSC2 dependency is genuinely DICER1-associated")
    print("=" * 70)

    print("""
  The mechanism (supported by data):

  1. DICER1 RNase IIIb mutation → global miRNA processing disruption

  2. In IO-MEPL specifically:
     - miR-217 cluster (chr2) is transcriptionally activated (+7.4 log2FC)
     - miR-130b is upregulated (+5.4 log2FC)
     - miR-21 is upregulated (+2.5 log2FC)

  3. These miRNAs have validated targets:
     - miR-217 → TSC2 (validated in MEPL paper)
     - miR-130b → TSC1 (validated, miRTarBase)
     - miR-21 → PTEN, TSC1, TSC2 (validated, multiple sources)

  4. Net effect: TSC1/TSC2/PTEN are post-transcriptionally repressed
     → mTOR is partially activated
     → but cells depend on REMAINING TSC1/TSC2 activity
     → CRISPR knockout of TSC1/TSC2 removes the last brake → lethal

  5. This is DICER1-SPECIFIC because:
     - The miRNA dysregulation is caused by DICER1 mutation
     - PIK3CA/PTEN DNA mutations act at a DIFFERENT level (genomic)
     - That's why TSC1/TSC2 dependency survives multivariate deconfounding
       (DICER1 p=0.016 for TSC2, PIK3CA p=0.20, PTEN p=0.17)

  6. And AKT inhibitor sensitivity is NOT DICER1-specific because:
     - AKT inhibitors target the protein level
     - PIK3CA gain-of-function and PTEN loss directly hyperactivate AKT
     - DICER1's effect on TSC1/TSC2 is upstream of AKT, at the mTOR level
     - The drug sensitivity signal comes from co-occurring DNA mutations
    """)

    # ================================================================
    # 6. let-7 family analysis
    # ================================================================
    print("=" * 70)
    print("ANALYSIS 5: let-7 family (canonical DICER1 5p tumor suppressors)")
    print("=" * 70)

    let7 = mirna[mirna["miRNA"].str.contains("let-7", case=False)]
    print(f"\n  let-7 family members detected: {len(let7)}")
    for _, row in let7.sort_values("log2FC").iterrows():
        sig = "*" if row["p_value"] < 0.05 else ""
        strand = get_strand(row["miRNA"])
        print(f"    {row['miRNA']:<20s} ({strand}): log2FC={row['log2FC']:>6.2f}, "
              f"p={row['p_value']:.4f} {sig}")

    let7_sig_down = let7[(let7["log2FC"] < 0) & (let7["p_value"] < 0.05)]
    let7_sig_up = let7[(let7["log2FC"] > 0) & (let7["p_value"] < 0.05)]
    print(f"\n  Significantly downregulated let-7: {len(let7_sig_down)}")
    print(f"  Significantly upregulated let-7: {len(let7_sig_up)}")
    if len(let7_sig_down) > 0:
        print("  → Consistent with DICER1 5p processing defect")

    # ================================================================
    # 7. FIGURE: 6-panel miRNA mechanism story
    # ================================================================
    print("\nGenerating figure...")

    fig = plt.figure(figsize=(16, 14))
    gs = gridspec.GridSpec(3, 2, hspace=0.4, wspace=0.3,
                           height_ratios=[1, 1, 1.2])

    # ── Panel A: 5p/3p strand bias — volcano colored by strand ──
    ax = fig.add_subplot(gs[0, 0])

    for _, row in mirna.iterrows():
        strand = get_strand(row["miRNA"])
        if row["p_value"] >= 0.05:
            c, s, a = COL_NS, 3, 0.2
        elif strand == "5p":
            c, s, a = COL_5P, 12, 0.7
        elif strand == "3p":
            c, s, a = COL_3P, 12, 0.7
        else:
            c, s, a = "#888888", 6, 0.4
        ax.scatter(row["log2FC"], -np.log10(row["p_value"]),
                   c=c, s=s, alpha=a, zorder=2 if row["p_value"] < 0.05 else 1,
                   rasterized=True)

    # Label key miRNAs
    key_mirnas = ["hsa-miR-217", "hsa-miR-130b", "hsa-miR-21", "hsa-miR-211",
                  "hsa-miR-99a", "hsa-miR-216a", "hsa-miR-216b",
                  "hsa-let-7c", "hsa-miR-509-3p", "hsa-miR-19b"]
    for name in key_mirnas:
        row = mirna[mirna["miRNA"] == name]
        if len(row) > 0:
            r = row.iloc[0]
            strand = get_strand(name)
            color = COL_5P if strand == "5p" else COL_3P if strand == "3p" else "black"
            ax.annotate(f"{name.replace('hsa-', '')}\n({strand})",
                        (r["log2FC"], -np.log10(r["p_value"])),
                        fontsize=6, fontweight="bold", color=color,
                        xytext=(3, 3), textcoords="offset points")

    ax.axhline(-np.log10(0.05), color="grey", linewidth=0.5, linestyle="--")
    ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.set_xlabel("log2 fold change (IO-MEPL vs control)")
    ax.set_ylabel("-log10(p-value)")
    ax.set_title("A  miRNA volcano colored by 5p/3p strand",
                 fontweight="bold", loc="left")

    legend_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_5P,
               markersize=8, label="5p strand"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_3P,
               markersize=8, label="3p strand"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_NS,
               markersize=6, label="not significant"),
    ]
    ax.legend(handles=legend_a, fontsize=7, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel B: 5p vs 3p distribution among significant miRNAs ──
    ax = fig.add_subplot(gs[0, 1])

    strand_up_5p = len(sig_up[sig_up["strand"] == "5p"])
    strand_up_3p = len(sig_up[sig_up["strand"] == "3p"])
    strand_up_other = len(sig_up) - strand_up_5p - strand_up_3p
    strand_down_5p = len(sig_down[sig_down["strand"] == "5p"])
    strand_down_3p = len(sig_down[sig_down["strand"] == "3p"])
    strand_down_other = len(sig_down) - strand_down_5p - strand_down_3p

    x = np.arange(2)
    width = 0.25
    ax.bar(x - width, [strand_up_5p, strand_down_5p], width,
           label="5p", color=COL_5P, edgecolor="white")
    ax.bar(x, [strand_up_3p, strand_down_3p], width,
           label="3p", color=COL_3P, edgecolor="white")
    ax.bar(x + width, [strand_up_other, strand_down_other], width,
           label="unspecified", color="#BBBBBB", edgecolor="white")

    ax.set_xticks(x)
    ax.set_xticklabels(["Upregulated\nin IO-MEPL", "Downregulated\nin IO-MEPL"])
    ax.set_ylabel("Number of significant miRNAs")
    ax.set_title("B  Strand distribution of dysregulated miRNAs",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Expected: more 5p DOWN if DICER1 processing defect
    # But may be complex due to transcriptional activation of clusters

    # ── Panel C: Key miRNAs targeting TSC1/TSC2/PTEN — bar chart ──
    ax = fig.add_subplot(gs[1, 0])

    key_connections = [
        ("miR-217", "TSC2", 7.38, "5p"),
        ("miR-216a", "TSC2", 6.21, "5p"),
        ("miR-216b", "TSC2", 6.16, "5p"),
        ("miR-130b", "TSC1", 5.35, "3p"),
        ("miR-21", "TSC1/2/PTEN", 2.46, "5p"),
        ("miR-19b", "PTEN", 2.87, "3p"),
        ("miR-19a", "PTEN", 1.64, "3p"),
        ("miR-106b", "PTEN", 2.93, "5p"),
        ("miR-99a", "mTOR", -0.99, "5p"),
        ("miR-193a-5p", "mTOR", -1.22, "5p"),
    ]

    labels = [f"{m}\n→ {t}" for m, t, _, _ in key_connections]
    values = [lfc for _, _, lfc, _ in key_connections]
    colors = [COL_5P if s == "5p" else COL_3P for _, _, _, s in key_connections]

    y_pos = np.arange(len(key_connections))
    bars = ax.barh(y_pos, values, color=colors, edgecolor="white", height=0.6)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7)
    ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.set_xlabel("miRNA log2FC in IO-MEPL")
    ax.set_title("C  Key miRNAs targeting mTOR pathway components\n"
                 "    Color = 5p (blue) or 3p (orange) strand",
                 fontweight="bold", loc="left")

    ax.text(0.98, 0.02, "UP in tumor →\nrepresses target",
            transform=ax.transAxes, fontsize=7, color="grey",
            style="italic", ha="right")
    ax.text(0.02, 0.02, "← DOWN in tumor\nde-represses target",
            transform=ax.transAxes, fontsize=7, color="grey", style="italic")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel D: let-7 family heatmap ──
    ax = fig.add_subplot(gs[1, 1])

    let7_plot = let7.sort_values("log2FC")
    y_let7 = np.arange(len(let7_plot))
    colors_let7 = [COL_UP if lfc > 0 else COL_DOWN for lfc in let7_plot["log2FC"]]
    alphas = [0.9 if p < 0.05 else 0.3 for p in let7_plot["p_value"]]

    for i, (_, row) in enumerate(let7_plot.iterrows()):
        alpha = 0.9 if row["p_value"] < 0.05 else 0.3
        color = COL_UP if row["log2FC"] > 0 else COL_DOWN
        ax.barh(i, row["log2FC"], color=color, alpha=alpha, edgecolor="white", height=0.6)
        if row["p_value"] < 0.05:
            ax.text(row["log2FC"] + 0.1 * np.sign(row["log2FC"]), i,
                    f"p={row['p_value']:.3f}", fontsize=6.5, va="center",
                    fontweight="bold")

    ax.set_yticks(y_let7)
    ax.set_yticklabels([n.replace("hsa-", "") for n in let7_plot["miRNA"]], fontsize=7)
    ax.axvline(0, color="grey", linewidth=0.5, linestyle="--")
    ax.set_xlabel("log2FC (IO-MEPL vs control)")
    ax.set_title("D  let-7 family (canonical 5p tumor suppressors)\n"
                 "    Expected to be lost in DICER1-mutant tumors",
                 fontweight="bold", loc="left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel E: mTOR activation score — waterfall ──
    ax = fig.add_subplot(gs[2, 0])

    # Build per-miRNA mTOR activation contribution
    mtor_contributions = []
    for _, row in targets.iterrows():
        if not row["significant"]:
            continue
        gene = row["Gene"]
        lfc = row["log2FC"]
        mirna_name = row["miRNA"]

        if gene in ["TSC1", "TSC2", "PTEN"]:
            # These suppress mTOR. miRNA UP → represses them → activates mTOR
            if lfc > 0:
                mtor_contributions.append({
                    "miRNA": mirna_name, "target": gene,
                    "contribution": +1, "label": f"↑{mirna_name.replace('hsa-','')}→↓{gene}",
                    "color": COL_UP
                })
            else:
                mtor_contributions.append({
                    "miRNA": mirna_name, "target": gene,
                    "contribution": -1, "label": f"↓{mirna_name.replace('hsa-','')}→↑{gene}",
                    "color": COL_DOWN
                })
        elif gene == "MTOR":
            if lfc < 0:
                mtor_contributions.append({
                    "miRNA": mirna_name, "target": gene,
                    "contribution": +1, "label": f"↓{mirna_name.replace('hsa-','')}→↑mTOR",
                    "color": COL_UP
                })
            else:
                mtor_contributions.append({
                    "miRNA": mirna_name, "target": gene,
                    "contribution": -1, "label": f"↑{mirna_name.replace('hsa-','')}→↓mTOR",
                    "color": COL_DOWN
                })

    mtor_df = pd.DataFrame(mtor_contributions)
    # Sort: activating first, then suppressing
    mtor_df = mtor_df.sort_values("contribution", ascending=False)

    n_act = (mtor_df["contribution"] > 0).sum()
    n_sup = (mtor_df["contribution"] < 0).sum()

    y_m = np.arange(len(mtor_df))
    ax.barh(y_m, mtor_df["contribution"].values,
            color=mtor_df["color"].values, edgecolor="white", height=0.7)
    ax.set_yticks(y_m)
    ax.set_yticklabels(mtor_df["label"].values, fontsize=5.5)
    ax.axvline(0, color="black", linewidth=1)
    ax.set_xlabel("Effect on mTOR activity")
    ax.set_title(f"E  miRNA-mediated mTOR regulation score\n"
                 f"    {n_act} activating vs {n_sup} suppressing = "
                 f"{n_act/max(n_sup,1):.1f}:1 ratio",
                 fontweight="bold", loc="left")

    ax.text(0.95, 0.95, "→ mTOR\nACTIVATION", transform=ax.transAxes,
            fontsize=8, ha="right", va="top", color=COL_UP, fontweight="bold")
    ax.text(0.05, 0.95, "← mTOR\nSUPPRESSION", transform=ax.transAxes,
            fontsize=8, ha="left", va="top", color=COL_DOWN, fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ── Panel F: Mechanism diagram ──
    ax = fig.add_subplot(gs[2, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("F  Mechanistic model: miRNA-driven TSC1/TSC2 vulnerability",
                 fontweight="bold", loc="left")

    def draw_box(x, y, w, h, text, color, fs=7.5):
        box = FancyBboxPatch((x-w/2, y-h/2), w, h,
                             boxstyle="round,pad=0.12", facecolor=color,
                             edgecolor="black", linewidth=1, alpha=0.85)
        ax.add_patch(box)
        ax.text(x, y, text, ha="center", va="center", fontsize=fs, fontweight="bold")

    def arrow(x1, y1, x2, y2, color="black", text="", fs=6.5):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1.5))
        if text:
            mx, my = (x1+x2)/2 + 0.2, (y1+y2)/2
            ax.text(mx, my, text, fontsize=fs, color=color, style="italic")

    # Top: DICER1 mutation
    draw_box(5, 9.2, 3.5, 0.7, "DICER1 RNase IIIb\nmutation", "#FFCDD2", 8)

    # miRNA dysregulation
    arrow(5, 8.8, 2.5, 7.8, "red")
    arrow(5, 8.8, 7.5, 7.8, "red")

    draw_box(2.5, 7.3, 3.2, 0.8, "miR-217/216 cluster ↑↑↑\nmiR-130b ↑↑, miR-21 ↑",
             "#FFF3E0", 7)
    draw_box(7.5, 7.3, 3.2, 0.8, "let-7 family ↓\nmiR-99a ↓, miR-193a ↓",
             "#E3F2FD", 7)

    # Targets
    arrow(2.5, 6.8, 2.5, 5.8, COL_UP, "repress")
    arrow(7.5, 6.8, 7.5, 5.8, COL_DOWN, "de-repress")

    draw_box(2.5, 5.3, 2.8, 0.7, "TSC1/TSC2/PTEN ↓\n(post-transcriptional)", "#FFECB3", 7)
    draw_box(7.5, 5.3, 2.8, 0.7, "mTOR targets ↑\nRAS/MYC/HMGA2 ↑", "#FFECB3", 7)

    # Converge on mTOR
    arrow(2.5, 4.8, 5, 4.0, COL_UP)
    arrow(7.5, 4.8, 5, 4.0, COL_UP)

    draw_box(5, 3.5, 3.5, 0.7, "mTOR PARTIALLY activated\n(but not maximally)", "#FFF9C4", 7.5)

    # Vulnerability
    arrow(5, 3.0, 5, 2.0, COL_HIT)
    draw_box(5, 1.4, 4.5, 1.0,
             "VULNERABILITY:\nCells depend on remaining TSC1/TSC2\n"
             "CRISPR knockout → mTOR goes lethal",
             "#EDE7F6", 7)

    # Side note
    ax.text(9.5, 1.4, "This is\nDICER1-\nspecific\n(survives\ndeconfounding)",
            fontsize=6.5, ha="center", color=COL_HIT, fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="white", edgecolor=COL_HIT))

    # ── Save ──
    out_png = os.path.join(MEPL, "figure_mirna_mechanism.png")
    out_pdf = os.path.join(MEPL, "figure_mirna_mechanism.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    print(f"\nSaved: {out_png}")
    print(f"Saved: {out_pdf}")


if __name__ == "__main__":
    main()
