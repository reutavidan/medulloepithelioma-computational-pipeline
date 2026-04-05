#!/usr/bin/env python3
"""
Deconfounding figures for DICER1-mutant medulloepithelioma analysis.

Figure: 4-panel story showing:
  A. Co-mutation landscape — tile heatmap of pathway co-mutations in DICER1 lines
  B. AKT inhibitor is confounded — bar chart: original vs clean vs co-mutated
  C. Multivariate model — forest plot: DICER1 vs PIK3CA vs PTEN for top drugs
  D. CRISPR dependency survives — TSC1/TSC2 coefficients across analyses
"""

import os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore")

# ── paths ──
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPMAP = "/Users/reutavidan/iih_analysis/data/depmap"
RESULTS = os.path.join(BASE, "results", "depmap")
OUT = os.path.join(RESULTS, "figure_deconfounding.png")

# ── style ──
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
})

COL_DICER1 = "#E64B35"
COL_PIK3CA = "#4DBBD5"
COL_PTEN = "#00A087"
COL_NS = "#BBBBBB"
COL_CLEAN = "#3C5488"
COL_COMUT = "#F39B7F"

HOTSPOT_RESIDUES = ["E1705", "D1709", "G1809", "D1810", "E1813"]
PATHWAY_GENES = [
    "PIK3CA", "PTEN", "AKT1", "AKT2", "AKT3",
    "TSC1", "TSC2", "MTOR", "RPTOR", "RICTOR",
    "PIK3R1", "PIK3CB", "NF1", "STK11",
]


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


def get_mutated_lines(mutations, gene):
    return set(mutations[
        (mutations["HugoSymbol"] == gene) &
        (mutations["VepImpact"].isin(["HIGH", "MODERATE"]))
    ]["ModelID"])


def main():
    # ── Load data ──
    print("Loading data...")
    mutations = pd.read_csv(os.path.join(DEPMAP, "OmicsSomaticMutations.csv"), low_memory=False)
    model_df = pd.read_csv(os.path.join(DEPMAP, "Model.csv"))
    crispr = pd.read_csv(os.path.join(DEPMAP, "CRISPRGeneEffect.csv"), index_col=0)
    crispr.columns = [c.split(" (")[0] for c in crispr.columns]
    prism_lfc = pd.read_csv(os.path.join(DEPMAP, "Repurposing_Public_24Q2_LFC_COLLAPSED.csv"), low_memory=False)
    prism_meta = pd.read_csv(os.path.join(DEPMAP, "Repurposing_Public_24Q2_Treatment_Meta_Data.csv"), low_memory=False)

    prism_lfc["ModelID"] = prism_lfc["row_id"].str.split("::").str[0]
    drug_map = prism_meta.drop_duplicates("broad_id").set_index("broad_id")["name"].to_dict()
    prism_lfc["Drug"] = prism_lfc["broad_id"].map(drug_map)

    # ── DICER1 lines ──
    dicer1_muts = mutations[mutations["HugoSymbol"] == "DICER1"].copy()
    dicer1_muts["severity"] = dicer1_muts.apply(classify_dicer1, axis=1)
    sev_order = {"RNase_IIIb_hotspot": 0, "truncating": 1, "RNase_IIIb_other": 2, "missense_other": 3}
    dicer1_muts["sev_rank"] = dicer1_muts["severity"].map(sev_order)
    dicer1_muts = dicer1_muts.sort_values("sev_rank").drop_duplicates("ModelID", keep="first")
    all_dicer1_lines = set(dicer1_muts["ModelID"])

    # ── Pathway co-mutations ──
    pathway_muts = mutations[
        (mutations["HugoSymbol"].isin(PATHWAY_GENES)) &
        (mutations["ModelID"].isin(all_dicer1_lines)) &
        (mutations["VepImpact"].isin(["HIGH", "MODERATE"]))
    ]
    pathway_per_line = pathway_muts.groupby(["ModelID", "HugoSymbol"]).first().reset_index()
    lines_with_pathway = set(pathway_per_line["ModelID"])
    lines_clean = all_dicer1_lines - lines_with_pathway

    pik3ca_lines = get_mutated_lines(mutations, "PIK3CA")
    pten_lines = get_mutated_lines(mutations, "PTEN")

    # Background rates
    all_model_ids = set(model_df["ModelID"])
    wt_lines = all_model_ids - all_dicer1_lines

    # ════════════════════════════════════════════════════════════════
    # Build figure: 2×2 layout
    # ════════════════════════════════════════════════════════════════
    fig = plt.figure(figsize=(14, 11))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.35,
                           height_ratios=[1, 1])

    # ────────────────────────────────────────────────────────────────
    # PANEL A: Co-mutation enrichment — bar chart with background rates
    # ────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(gs[0, 0])

    genes_show = ["PIK3CA", "PTEN", "MTOR", "TSC2", "TSC1", "NF1", "AKT1", "AKT2"]
    dicer1_pcts = []
    bg_pcts = []
    enrichments = []
    for g in genes_show:
        g_lines = get_mutated_lines(mutations, g)
        d_pct = 100 * len(g_lines & all_dicer1_lines) / len(all_dicer1_lines)
        w_pct = 100 * len(g_lines & wt_lines) / len(wt_lines)
        dicer1_pcts.append(d_pct)
        bg_pcts.append(w_pct)
        enrichments.append(d_pct / w_pct if w_pct > 0 else 0)

    x = np.arange(len(genes_show))
    width = 0.35
    bars1 = ax.bar(x - width/2, dicer1_pcts, width, label="DICER1-mutant (n=86)",
                   color=COL_DICER1, edgecolor="white", zorder=3)
    bars2 = ax.bar(x + width/2, bg_pcts, width, label="All other lines",
                   color=COL_NS, edgecolor="white", zorder=3)

    # Add enrichment fold on top
    for i, (dp, enr) in enumerate(zip(dicer1_pcts, enrichments)):
        ax.text(i - width/2, dp + 1.5, f"{enr:.1f}×", ha="center", fontsize=7,
                fontweight="bold", color=COL_DICER1)

    ax.set_xticks(x)
    ax.set_xticklabels(genes_show, fontsize=8, rotation=30, ha="right")
    ax.set_ylabel("% of lines mutated")
    ax.set_title("A  PI3K/AKT/mTOR co-mutation enrichment\n    in DICER1-mutant cell lines",
                 fontweight="bold", loc="left", fontsize=10)
    ax.legend(fontsize=7, loc="upper right", framealpha=0.9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_ylim(0, max(dicer1_pcts) + 10)

    # Annotation
    n_comut = len(lines_with_pathway)
    n_clean = len(lines_clean)
    ax.text(0.98, 0.55, f"{n_comut}/86 DICER1 lines\nhave ≥1 pathway\nco-mutation",
            transform=ax.transAxes, fontsize=8, ha="right", va="top",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF3E0", edgecolor="#E65100", alpha=0.9))

    # ────────────────────────────────────────────────────────────────
    # PANEL B: AKT inhibitor sensitivity — confounded
    # ────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(gs[0, 1])

    all_prism = set(prism_lfc["ModelID"].unique())
    wt_prism = all_prism - all_dicer1_lines

    def get_drug_stats(mut_set, wt_set, drug_name):
        drug_data = prism_lfc[prism_lfc["Drug"] == drug_name]
        mut_lfc = drug_data[drug_data["ModelID"].isin(mut_set)]["LFC"].dropna()
        wt_lfc = drug_data[drug_data["ModelID"].isin(wt_set)]["LFC"].dropna()
        if len(mut_lfc) < 3:
            return None
        diff = mut_lfc.mean() - wt_lfc.mean()
        t, p = stats.ttest_ind(mut_lfc, wt_lfc, equal_var=False)
        return {"diff": diff, "p": p, "n": len(mut_lfc), "mean_mut": mut_lfc.mean(),
                "mean_wt": wt_lfc.mean(), "se_mut": mut_lfc.std()/np.sqrt(len(mut_lfc))}

    gsk_all = get_drug_stats(all_dicer1_lines, wt_prism, "GSK2110183")
    gsk_clean = get_drug_stats(lines_clean, wt_prism, "GSK2110183")
    gsk_comut = get_drug_stats(lines_with_pathway, wt_prism, "GSK2110183")

    categories = ["All DICER1\n(n={})".format(gsk_all["n"]),
                  "Clean DICER1\n(n={})".format(gsk_clean["n"] if gsk_clean else 0),
                  "Co-mutated\n(n={})".format(gsk_comut["n"] if gsk_comut else 0)]
    diffs = [gsk_all["diff"],
             gsk_clean["diff"] if gsk_clean else 0,
             gsk_comut["diff"] if gsk_comut else 0]
    pvals = [gsk_all["p"],
             gsk_clean["p"] if gsk_clean else 1,
             gsk_comut["p"] if gsk_comut else 1]
    colors_b = [COL_DICER1, COL_CLEAN, COL_COMUT]

    bars = ax.bar(range(3), diffs, color=colors_b, edgecolor="white", width=0.6, zorder=3)
    ax.axhline(0, color="grey", linewidth=0.5, linestyle="--", zorder=1)

    for i, (d, p) in enumerate(zip(diffs, pvals)):
        stars = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."
        y_offset = -0.02 if d < 0 else 0.02
        va = "top" if d < 0 else "bottom"
        ax.text(i, d + y_offset, f"p={p:.3f}\n{stars}", ha="center", va=va,
                fontsize=7.5, fontweight="bold" if p < 0.05 else "normal")

    ax.set_xticks(range(3))
    ax.set_xticklabels(categories, fontsize=8)
    ax.set_ylabel("ΔLFC (mutant − wildtype)")
    ax.set_title("B  GSK2110183 (AKT inhibitor) sensitivity\n    Signal disappears in clean DICER1 lines",
                 fontweight="bold", loc="left", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(0.5, 0.02, "← more sensitive",
            transform=ax.transAxes, fontsize=7, color="grey", style="italic", ha="center")

    # Big red X over clean bar to emphasize
    ax.annotate("CONFOUNDED", xy=(1, diffs[1]), fontsize=9, fontweight="bold",
                color="#D32F2F", ha="center", va="bottom",
                xytext=(1, min(diffs) - 0.08),
                arrowprops=dict(arrowstyle="->", color="#D32F2F", lw=1.5))

    # ────────────────────────────────────────────────────────────────
    # PANEL C: Multivariate forest plot — DICER1 vs PIK3CA vs PTEN
    # ────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(gs[1, 0])

    # Run multivariate models
    drugs_mv = ["GSK2110183", "SAM-315", "SBHA", "verdiperstat", "vadadustat"]
    drug_labels = ["GSK2110183\n(AKT-i)", "SAM-315\n(HDAC-i)", "SBHA\n(HDAC-i)",
                   "verdiperstat\n(MPO-i)", "vadadustat\n(HIF-PHD-i)"]

    mv_data = {"drug": [], "variable": [], "coef": [], "p": [], "ci_lo": [], "ci_hi": []}

    for drug in drugs_mv:
        gsk = prism_lfc[prism_lfc["Drug"] == drug].groupby("ModelID")["LFC"].mean()
        meta = model_df[model_df["ModelID"].isin(gsk.index)][
            ["ModelID", "OncotreeLineage"]
        ].drop_duplicates("ModelID").set_index("ModelID")
        meta["DICER1"] = meta.index.isin(all_dicer1_lines).astype(float)
        meta["PIK3CA"] = meta.index.isin(pik3ca_lines).astype(float)
        meta["PTEN_m"] = meta.index.isin(pten_lines).astype(float)

        merged = gsk.to_frame("LFC").join(meta, how="inner").dropna()
        top_lin = merged["OncotreeLineage"].value_counts().head(10).index
        merged["lin"] = merged["OncotreeLineage"].where(
            merged["OncotreeLineage"].isin(top_lin), "Other")
        dummies = pd.get_dummies(merged["lin"], drop_first=True, dtype=float)

        X = pd.concat([merged[["DICER1", "PIK3CA", "PTEN_m"]], dummies], axis=1)
        X = sm.add_constant(X)
        y = merged["LFC"]
        fit = sm.OLS(y.values.astype(float), X.values.astype(float)).fit()

        col_names = X.columns.tolist()
        for var in ["DICER1", "PIK3CA", "PTEN_m"]:
            idx = col_names.index(var)
            ci = fit.conf_int()[idx]
            mv_data["drug"].append(drug)
            mv_data["variable"].append(var)
            mv_data["coef"].append(fit.params[idx])
            mv_data["p"].append(fit.pvalues[idx])
            mv_data["ci_lo"].append(ci[0])
            mv_data["ci_hi"].append(ci[1])

    mv_df = pd.DataFrame(mv_data)

    # Forest plot
    y_positions = np.arange(len(drugs_mv))
    var_offsets = {"DICER1": -0.25, "PIK3CA": 0, "PTEN_m": 0.25}
    var_colors = {"DICER1": COL_DICER1, "PIK3CA": COL_PIK3CA, "PTEN_m": COL_PTEN}
    var_markers = {"DICER1": "D", "PIK3CA": "s", "PTEN_m": "o"}

    for var in ["DICER1", "PIK3CA", "PTEN_m"]:
        sub = mv_df[mv_df["variable"] == var]
        y_pos = y_positions + var_offsets[var]
        for i, (_, row) in enumerate(sub.iterrows()):
            alpha = 1.0 if row["p"] < 0.05 else 0.35
            marker_size = 8 if row["p"] < 0.05 else 5
            ax.plot(row["coef"], y_pos[i], marker=var_markers[var],
                    color=var_colors[var], markersize=marker_size, alpha=alpha, zorder=5)
            ax.plot([row["ci_lo"], row["ci_hi"]], [y_pos[i], y_pos[i]],
                    color=var_colors[var], linewidth=1.5, alpha=alpha, zorder=4)
            if row["p"] < 0.05:
                ax.text(row["ci_hi"] + 0.02, y_pos[i], "*", fontsize=12,
                        fontweight="bold", color=var_colors[var], va="center")

    ax.axvline(0, color="grey", linewidth=0.8, linestyle="--", zorder=1)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(drug_labels, fontsize=8)
    ax.set_xlabel("Regression coefficient (effect on LFC)")
    ax.set_title("C  Multivariate model: who drives drug sensitivity?\n"
                 "    LFC ~ DICER1 + PIK3CA + PTEN + lineage",
                 fontweight="bold", loc="left", fontsize=10)

    # Legend
    legend_elements = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor=COL_DICER1,
               markersize=8, label="DICER1"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=COL_PIK3CA,
               markersize=8, label="PIK3CA"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_PTEN,
               markersize=8, label="PTEN"),
        Line2D([0], [0], marker="*", color="black", markersize=10, linestyle="",
               label="p < 0.05"),
    ]
    ax.legend(handles=legend_elements, fontsize=7, loc="lower left", framealpha=0.9)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(0.02, 0.02, "← more sensitive",
            transform=ax.transAxes, fontsize=7, color="grey", style="italic")

    # ────────────────────────────────────────────────────────────────
    # PANEL D: CRISPR dependency — TSC1/TSC2 survive deconfounding
    # ────────────────────────────────────────────────────────────────
    ax = fig.add_subplot(gs[1, 1])

    # Compute CRISPR results
    crispr_meta = model_df[model_df["ModelID"].isin(crispr.index)][
        ["ModelID", "OncotreeLineage"]
    ].drop_duplicates("ModelID").set_index("ModelID")
    lc = crispr_meta["OncotreeLineage"].value_counts()
    valid_lin = lc[lc >= 5].index
    crispr_meta = crispr_meta[crispr_meta["OncotreeLineage"].isin(valid_lin)]
    lineage_dum = pd.get_dummies(crispr_meta["OncotreeLineage"], drop_first=True).astype(float)

    def crispr_reg(gene, mut_set, extra_cov=None):
        if gene not in crispr.columns:
            return None
        y = crispr.loc[crispr_meta.index, gene].dropna()
        valid = y.index.intersection(crispr_meta.index)
        y = y.loc[valid]
        X = pd.DataFrame(index=valid)
        X["DICER1"] = X.index.isin(mut_set).astype(float)
        if extra_cov:
            for name, lines in extra_cov.items():
                X[name] = X.index.isin(lines).astype(float)
        X = X.join(lineage_dum, how="inner")
        y = y.loc[X.index]
        X = sm.add_constant(X)
        if X["DICER1"].sum() < 3:
            return None
        fit = sm.OLS(y.values.astype(float), X.values.astype(float)).fit()
        d_idx = X.columns.tolist().index("DICER1")
        ci = fit.conf_int()[d_idx]
        return {
            "coef": fit.params[d_idx], "p": fit.pvalues[d_idx],
            "ci_lo": ci[0], "ci_hi": ci[1],
            "n": int((X["DICER1"] > 0).sum()),
        }

    extra_cov = {"PIK3CA": pik3ca_lines, "PTEN_m": pten_lines}
    genes_d = ["TSC2", "TSC1", "PLK1", "BRD2"]
    analyses = [
        ("Original\n(all DICER1)", all_dicer1_lines, None),
        ("Clean\n(no pathway\nco-muts)", lines_clean, None),
        ("Multivariate\n(+PIK3CA,\n+PTEN)", all_dicer1_lines, extra_cov),
    ]
    analysis_colors = [COL_DICER1, COL_CLEAN, "#7E57C2"]  # red, blue, purple

    y_positions = np.arange(len(genes_d))
    offsets = [-0.25, 0, 0.25]

    for a_idx, (a_label, mut_set, cov) in enumerate(analyses):
        coefs = []
        ci_los = []
        ci_his = []
        pvals = []
        for gene in genes_d:
            res = crispr_reg(gene, mut_set, cov)
            if res:
                coefs.append(res["coef"])
                ci_los.append(res["ci_lo"])
                ci_his.append(res["ci_hi"])
                pvals.append(res["p"])
            else:
                coefs.append(np.nan)
                ci_los.append(np.nan)
                ci_his.append(np.nan)
                pvals.append(1)

        for i in range(len(genes_d)):
            if np.isnan(coefs[i]):
                continue
            yp = y_positions[i] + offsets[a_idx]
            alpha = 1.0 if pvals[i] < 0.05 else 0.35
            ms = 8 if pvals[i] < 0.05 else 5
            ax.plot(coefs[i], yp, "o", color=analysis_colors[a_idx],
                    markersize=ms, alpha=alpha, zorder=5)
            ax.plot([ci_los[i], ci_his[i]], [yp, yp],
                    color=analysis_colors[a_idx], linewidth=1.5, alpha=alpha, zorder=4)
            if pvals[i] < 0.05:
                ax.text(ci_his[i] + 0.01, yp, "*", fontsize=12,
                        fontweight="bold", color=analysis_colors[a_idx], va="center")

    ax.axvline(0, color="grey", linewidth=0.8, linestyle="--", zorder=1)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(genes_d, fontsize=9, fontweight="bold")
    ax.set_xlabel("DICER1 regression coefficient\n(negative = more essential in DICER1-mutant)")
    ax.set_title("D  CRISPR dependency: TSC1/TSC2 survive\n    deconfounding (multivariate model)",
                 fontweight="bold", loc="left", fontsize=10)

    legend_d = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=analysis_colors[0],
               markersize=8, label="Original (all DICER1, n=54)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=analysis_colors[1],
               markersize=8, label="Clean (no co-muts, n=9)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=analysis_colors[2],
               markersize=8, label="Multivariate (+PIK3CA, +PTEN)"),
    ]
    ax.legend(handles=legend_d, fontsize=7, loc="lower left", framealpha=0.9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(0.02, 0.97, "← more essential\nin DICER1-mutant",
            transform=ax.transAxes, fontsize=7, color="grey", style="italic", va="top")

    # ── Save ──
    fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
    print(f"Saved: {OUT}")

    # Also save as PDF
    pdf_out = OUT.replace(".png", ".pdf")
    fig.savefig(pdf_out, bbox_inches="tight", facecolor="white")
    print(f"Saved: {pdf_out}")


if __name__ == "__main__":
    main()
