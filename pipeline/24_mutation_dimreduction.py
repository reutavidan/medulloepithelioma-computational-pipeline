#!/usr/bin/env python3
"""
Dimensionality reduction on cell line mutation profiles.

Build a binary mutation matrix (cell line × gene) for cancer-relevant genes,
run PCA and UMAP, and color by DICER1 status and PI3K/AKT/mTOR co-mutations.
"""

import os, re, warnings
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore")

# ── paths ──
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPMAP = "/Users/reutavidan/iih_analysis/data/depmap"
RESULTS = os.path.join(BASE, "results", "depmap")

HOTSPOT_RESIDUES = ["E1705", "D1709", "G1809", "D1810", "E1813"]

PI3K_AKT_MTOR_GENES = {
    "PIK3CA", "PIK3CB", "PIK3R1", "PIK3R2",
    "PTEN", "AKT1", "AKT2", "AKT3",
    "TSC1", "TSC2", "MTOR", "RPTOR", "RICTOR",
    "RPS6KB1", "EIF4EBP1", "STK11", "NF1", "NF2",
}


def classify_dicer1(row):
    pc = str(row.get("ProteinChange", ""))
    impact = str(row.get("VepImpact", ""))
    for res in HOTSPOT_RESIDUES:
        if res in pc:
            return "RNase_IIIb_hotspot"
    if any(x in pc for x in ["Ter", "fsTer", "*", "fs"]) or impact == "HIGH":
        return "truncating"
    m = re.search(r"[A-Z](\d+)", pc)
    if m and 1700 <= int(m.group(1)) <= 1850:
        return "RNase_IIIb_other"
    return "missense_other"


def main():
    # ── Load ──
    print("Loading data...")
    mutations = pd.read_csv(os.path.join(DEPMAP, "OmicsSomaticMutations.csv"),
                            low_memory=False)
    model_df = pd.read_csv(os.path.join(DEPMAP, "Model.csv"))

    # ── DICER1 lines ──
    dicer1_muts = mutations[mutations["HugoSymbol"] == "DICER1"].copy()
    dicer1_muts["severity"] = dicer1_muts.apply(classify_dicer1, axis=1)
    sev_order = {"RNase_IIIb_hotspot": 0, "truncating": 1,
                 "RNase_IIIb_other": 2, "missense_other": 3}
    dicer1_muts["sev_rank"] = dicer1_muts["severity"].map(sev_order)
    dicer1_muts = dicer1_muts.sort_values("sev_rank").drop_duplicates("ModelID", keep="first")
    all_dicer1 = set(dicer1_muts["ModelID"])

    # ── Pathway co-mutation status per DICER1 line ──
    pathway_muts_dicer1 = mutations[
        (mutations["HugoSymbol"].isin(PI3K_AKT_MTOR_GENES)) &
        (mutations["ModelID"].isin(all_dicer1)) &
        (mutations["VepImpact"].isin(["HIGH", "MODERATE"]))
    ]
    lines_with_comut = set(pathway_muts_dicer1["ModelID"])

    print(f"DICER1 lines: {len(all_dicer1)}")
    print(f"  with pathway co-mut: {len(lines_with_comut)}")
    print(f"  clean: {len(all_dicer1 - lines_with_comut)}")

    # ══════════════════════════════════════════════════════════════════
    # Build binary mutation matrix: cell line × gene
    # Use HIGH/MODERATE impact mutations in frequently mutated genes
    # ══════════════════════════════════════════════════════════════════
    print("Building mutation matrix...")

    # Filter to HIGH/MODERATE impact
    muts_hm = mutations[mutations["VepImpact"].isin(["HIGH", "MODERATE"])].copy()

    # Get cell lines that have CRISPR or PRISM data (the ones we analyze)
    # Use all cell lines with mutation data
    all_lines = muts_hm["ModelID"].unique()
    print(f"Cell lines with mutation data: {len(all_lines)}")

    # Select top mutated genes (genes mutated in ≥2% of lines, capped at ~500 genes)
    gene_freq = muts_hm.groupby("HugoSymbol")["ModelID"].nunique()
    min_lines = max(len(all_lines) * 0.02, 20)  # ≥2% or ≥20 lines
    top_genes = gene_freq[gene_freq >= min_lines].sort_values(ascending=False)
    # Cap at 500 for computational tractability
    if len(top_genes) > 500:
        top_genes = top_genes.head(500)
    print(f"Genes used (mutated in ≥{int(min_lines)} lines): {len(top_genes)}")

    gene_list = top_genes.index.tolist()

    # Build binary matrix
    muts_filtered = muts_hm[muts_hm["HugoSymbol"].isin(gene_list)]
    mut_matrix = muts_filtered.groupby(["ModelID", "HugoSymbol"]).size().unstack(fill_value=0)
    mut_matrix = (mut_matrix > 0).astype(int)

    # Ensure all lines are present (add zeros for lines with no mutations in these genes)
    mut_matrix = mut_matrix.reindex(all_lines, fill_value=0)
    mut_matrix = mut_matrix.reindex(columns=gene_list, fill_value=0)

    print(f"Mutation matrix: {mut_matrix.shape[0]} lines × {mut_matrix.shape[1]} genes")

    # ══════════════════════════════════════════════════════════════════
    # Dimensionality reduction
    # ══════════════════════════════════════════════════════════════════
    print("Running PCA...")
    pca = PCA(n_components=50, random_state=42)
    X_pca50 = pca.fit_transform(mut_matrix.values)

    print(f"PCA variance explained (first 10): {pca.explained_variance_ratio_[:10].cumsum()[-1]:.1%}")

    # UMAP on PCA-reduced data
    try:
        import umap
        print("Running UMAP...")
        reducer = umap.UMAP(n_neighbors=30, min_dist=0.3, n_components=2,
                            metric="jaccard", random_state=42)
        X_umap = reducer.fit_transform(mut_matrix.values)
        has_umap = True
    except ImportError:
        print("UMAP not available, using t-SNE...")
        from sklearn.manifold import TSNE
        tsne = TSNE(n_components=2, perplexity=30, random_state=42, n_iter=1000)
        X_umap = tsne.fit_transform(X_pca50)
        has_umap = False

    # ── Metadata for coloring ──
    lineage_map = model_df.drop_duplicates("ModelID").set_index("ModelID")["OncotreeLineage"]
    lineages = mut_matrix.index.map(lineage_map).fillna("Unknown")

    is_dicer1 = mut_matrix.index.isin(all_dicer1)
    is_comut = mut_matrix.index.isin(lines_with_comut)
    is_clean = is_dicer1 & ~is_comut

    # Count pathway mutations per line
    pathway_gene_cols = [g for g in PI3K_AKT_MTOR_GENES if g in mut_matrix.columns]
    n_pathway_muts = mut_matrix[pathway_gene_cols].sum(axis=1)

    # ══════════════════════════════════════════════════════════════════
    # Figure: 2×2 panels
    # ══════════════════════════════════════════════════════════════════
    dim_label = "UMAP" if has_umap else "t-SNE"

    fig = plt.figure(figsize=(15, 13))
    gs = gridspec.GridSpec(2, 2, hspace=0.3, wspace=0.3)

    # ── Panel A: All lines, colored by lineage, DICER1 highlighted ──
    ax = fig.add_subplot(gs[0, 0])

    # Background: all lines in grey
    ax.scatter(X_umap[~is_dicer1, 0], X_umap[~is_dicer1, 1],
               c="#DDDDDD", s=3, alpha=0.3, rasterized=True, zorder=1)

    # DICER1 lines: co-mutated vs clean
    ax.scatter(X_umap[is_comut, 0], X_umap[is_comut, 1],
               c="#F39B7F", s=40, alpha=0.8, edgecolor="black", linewidth=0.5,
               zorder=3, label=f"DICER1 + pathway co-mut (n={is_comut.sum()})")
    ax.scatter(X_umap[is_clean, 0], X_umap[is_clean, 1],
               c="#3C5488", s=40, alpha=0.8, edgecolor="black", linewidth=0.5,
               zorder=4, label=f"DICER1 clean (n={is_clean.sum()})", marker="D")

    ax.set_xlabel(f"{dim_label} 1")
    ax.set_ylabel(f"{dim_label} 2")
    ax.set_title("A  Mutation landscape: DICER1 lines\n    do NOT form a distinct cluster",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=7, loc="upper right", framealpha=0.9, markerscale=1.2)

    # ── Panel B: Colored by # pathway mutations ──
    ax = fig.add_subplot(gs[0, 1])

    sc = ax.scatter(X_umap[:, 0], X_umap[:, 1],
                    c=n_pathway_muts.values, cmap="YlOrRd", s=4, alpha=0.5,
                    vmin=0, vmax=5, rasterized=True, zorder=1)

    # Overlay DICER1 lines
    ax.scatter(X_umap[is_dicer1, 0], X_umap[is_dicer1, 1],
               facecolors="none", edgecolors="black", s=40, linewidth=1,
               zorder=3, label=f"DICER1 lines (n={is_dicer1.sum()})")

    cbar = plt.colorbar(sc, ax=ax, shrink=0.7, label="# PI3K/AKT/mTOR gene mutations")
    ax.set_xlabel(f"{dim_label} 1")
    ax.set_ylabel(f"{dim_label} 2")
    ax.set_title("B  PI3K/AKT/mTOR mutation burden\n    DICER1 lines overlap with high-burden regions",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=7, loc="upper right", framealpha=0.9)

    # ── Panel C: Top lineages colored ──
    ax = fig.add_subplot(gs[1, 0])

    # Top lineages among DICER1 lines
    dicer1_lineages = lineages[is_dicer1]
    top_lin = dicer1_lineages.value_counts().head(6).index.tolist()

    lineage_colors = {
        top_lin[0]: "#E64B35",  # usually Endometrium
        top_lin[1]: "#4DBBD5",
        top_lin[2]: "#00A087",
        top_lin[3]: "#3C5488",
        top_lin[4]: "#F39B7F",
        top_lin[5]: "#7E57C2",
    }

    # Background
    ax.scatter(X_umap[~is_dicer1, 0], X_umap[~is_dicer1, 1],
               c="#EEEEEE", s=2, alpha=0.2, rasterized=True, zorder=1)

    # Color DICER1 lines by lineage
    for lin, color in lineage_colors.items():
        mask = is_dicer1 & (lineages == lin)
        n = mask.sum()
        if n > 0:
            ax.scatter(X_umap[mask, 0], X_umap[mask, 1],
                       c=color, s=40, alpha=0.8, edgecolor="black", linewidth=0.5,
                       zorder=3, label=f"{lin} (n={n})")

    # Other DICER1 lineages
    mask_other = is_dicer1 & ~lineages.isin(top_lin)
    if mask_other.sum() > 0:
        ax.scatter(X_umap[mask_other, 0], X_umap[mask_other, 1],
                   c="#999999", s=30, alpha=0.7, edgecolor="black", linewidth=0.5,
                   zorder=3, label=f"Other (n={mask_other.sum()})")

    ax.set_xlabel(f"{dim_label} 1")
    ax.set_ylabel(f"{dim_label} 2")
    ax.set_title("C  DICER1 lines by tissue of origin\n    scattered across lineage clusters",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=6.5, loc="upper right", framealpha=0.9, markerscale=1.0,
              title="DICER1 lineages", title_fontsize=7)

    # ── Panel D: PCA — variance explained + loadings ──
    ax = fig.add_subplot(gs[1, 1])

    # PCA biplot-style: PC1 vs PC2 with gene loadings
    ax.scatter(X_pca50[~is_dicer1, 0], X_pca50[~is_dicer1, 1],
               c="#DDDDDD", s=3, alpha=0.3, rasterized=True, zorder=1)
    ax.scatter(X_pca50[is_comut, 0], X_pca50[is_comut, 1],
               c="#F39B7F", s=40, alpha=0.8, edgecolor="black", linewidth=0.5,
               zorder=3, label=f"DICER1+co-mut (n={is_comut.sum()})")
    ax.scatter(X_pca50[is_clean, 0], X_pca50[is_clean, 1],
               c="#3C5488", s=40, alpha=0.8, edgecolor="black", linewidth=0.5,
               zorder=4, label=f"DICER1 clean (n={is_clean.sum()})", marker="D")

    # Add top gene loading arrows for PI3K/AKT/mTOR genes
    loadings = pca.components_[:2]  # PC1, PC2 loadings
    scale = np.abs(X_pca50[:, :2]).max() * 0.8
    for gene in ["PIK3CA", "PTEN", "TP53", "KRAS", "DICER1", "MTOR", "TSC2"]:
        if gene in gene_list:
            idx = gene_list.index(gene)
            lx = loadings[0, idx] * scale * 3
            ly = loadings[1, idx] * scale * 3
            if abs(lx) > scale * 0.1 or abs(ly) > scale * 0.1:
                ax.annotate("", xy=(lx, ly), xytext=(0, 0),
                            arrowprops=dict(arrowstyle="->", color="#E64B35",
                                            lw=1.2, alpha=0.7))
                ax.text(lx * 1.1, ly * 1.1, gene, fontsize=7, fontweight="bold",
                        color="#E64B35", ha="center", va="center", alpha=0.8)

    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%} var)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%} var)")
    ax.set_title("D  PCA of mutation profiles\n    with gene loading vectors",
                 fontweight="bold", loc="left")
    ax.legend(fontsize=7, loc="upper right", framealpha=0.9)

    # ── Save ──
    OUT_PNG = os.path.join(RESULTS, "figure_mutation_landscape.png")
    OUT_PDF = os.path.join(RESULTS, "figure_mutation_landscape.pdf")
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_PDF, bbox_inches="tight", facecolor="white")
    print(f"Saved: {OUT_PNG}")
    print(f"Saved: {OUT_PDF}")


if __name__ == "__main__":
    main()
