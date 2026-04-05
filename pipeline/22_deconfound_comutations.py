#!/usr/bin/env python3
"""
Deconfounding analysis: Is the AKT inhibitor / TSC1/TSC2 signal driven by
PI3K/AKT/mTOR co-mutations in DICER1-mutant cell lines?

Three analyses:
  A. Re-run drug sensitivity (PRISM) excluding lines with pathway co-mutations
  B. Multivariate model: drug_sensitivity ~ DICER1 + PIK3CA + PTEN + lineage
  C. Re-run TSC1/TSC2 CRISPR dependency excluding co-mutated lines
"""

import os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

# ── paths ──
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPMAP = "/Users/reutavidan/iih_analysis/data/depmap"
RESULTS = os.path.join(BASE, "results", "depmap")

# ── PI3K/AKT/mTOR pathway genes ──
PATHWAY_GENES = [
    "PIK3CA", "PIK3CB", "PIK3R1", "PIK3R2",
    "PTEN", "AKT1", "AKT2", "AKT3",
    "TSC1", "TSC2", "MTOR", "RPTOR", "RICTOR",
    "RPS6KB1", "EIF4EBP1", "STK11", "NF1", "NF2",
]

HOTSPOT_RESIDUES = ["E1705", "D1709", "G1809", "D1810", "E1813"]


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
    """Get set of ModelIDs with HIGH/MODERATE mutations in a gene."""
    return set(mutations[
        (mutations["HugoSymbol"] == gene) &
        (mutations["VepImpact"].isin(["HIGH", "MODERATE"]))
    ]["ModelID"])


def main():
    # ================================================================
    # 1. Load data
    # ================================================================
    print("Loading DepMap data...")
    mutations = pd.read_csv(os.path.join(DEPMAP, "OmicsSomaticMutations.csv"),
                            low_memory=False)
    model_df = pd.read_csv(os.path.join(DEPMAP, "Model.csv"))

    print("Loading CRISPR data...")
    crispr = pd.read_csv(os.path.join(DEPMAP, "CRISPRGeneEffect.csv"), index_col=0)
    crispr.columns = [c.split(" (")[0] for c in crispr.columns]

    print("Loading PRISM data...")
    prism_meta = pd.read_csv(os.path.join(DEPMAP,
                             "Repurposing_Public_24Q2_Treatment_Meta_Data.csv"),
                             low_memory=False)
    prism_lfc = pd.read_csv(os.path.join(DEPMAP,
                            "Repurposing_Public_24Q2_LFC_COLLAPSED.csv"),
                            low_memory=False)

    # Extract ModelID from row_id (format: ACH-XXXXXX::...)
    prism_lfc["ModelID"] = prism_lfc["row_id"].str.split("::").str[0]
    drug_map = prism_meta.drop_duplicates("broad_id").set_index("broad_id")["name"].to_dict()
    prism_lfc["Drug"] = prism_lfc["broad_id"].map(drug_map)

    # ================================================================
    # 2. Identify DICER1-mutant lines
    # ================================================================
    dicer1_muts = mutations[mutations["HugoSymbol"] == "DICER1"].copy()
    dicer1_muts["severity"] = dicer1_muts.apply(classify_dicer1, axis=1)
    sev_order = {"RNase_IIIb_hotspot": 0, "truncating": 1,
                 "RNase_IIIb_other": 2, "missense_other": 3}
    dicer1_muts["sev_rank"] = dicer1_muts["severity"].map(sev_order)
    dicer1_muts = dicer1_muts.sort_values("sev_rank").drop_duplicates("ModelID", keep="first")

    damaging_types = {"RNase_IIIb_hotspot", "truncating", "RNase_IIIb_other"}
    damaging_lines = set(dicer1_muts[dicer1_muts["severity"].isin(damaging_types)]["ModelID"])
    all_dicer1_lines = set(dicer1_muts["ModelID"])

    print(f"\nDICER1-mutant lines: {len(all_dicer1_lines)} total, {len(damaging_lines)} damaging")

    # ================================================================
    # 3. Identify PI3K/AKT/mTOR co-mutations
    # ================================================================
    pathway_muts = mutations[
        (mutations["HugoSymbol"].isin(PATHWAY_GENES)) &
        (mutations["ModelID"].isin(all_dicer1_lines)) &
        (mutations["VepImpact"].isin(["HIGH", "MODERATE"]))
    ]
    pathway_per_line = pathway_muts.groupby(["ModelID", "HugoSymbol"]).first().reset_index()
    lines_with_pathway_mut = set(pathway_per_line["ModelID"])
    lines_clean = all_dicer1_lines - lines_with_pathway_mut

    print(f"DICER1 lines WITH pathway co-mutations: {len(lines_with_pathway_mut)}")
    print(f"DICER1 lines WITHOUT (clean): {len(lines_clean)}")

    # Per-gene breakdown
    gene_counts = pathway_per_line.groupby("HugoSymbol")["ModelID"].nunique().sort_values(ascending=False)
    print("\nCo-mutation breakdown:")
    for gene, n in gene_counts.items():
        print(f"  {gene}: {n}/{len(all_dicer1_lines)} ({100*n/len(all_dicer1_lines):.1f}%)")

    # Pathway mutation sets for all cell lines (for multivariate models)
    pik3ca_lines = get_mutated_lines(mutations, "PIK3CA")
    pten_lines = get_mutated_lines(mutations, "PTEN")
    akt1_lines = get_mutated_lines(mutations, "AKT1")
    tsc1_lines = get_mutated_lines(mutations, "TSC1")
    tsc2_lines = get_mutated_lines(mutations, "TSC2")

    # ================================================================
    # 4A. PRISM drug sensitivity — stratified by co-mutation status
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS A: Drug sensitivity (PRISM) — deconfounding")
    print("=" * 70)

    def run_prism_test(mut_set, wt_set, label):
        """Run Welch's t-test per drug, comparing mut_set vs wt_set on LFC."""
        results = []
        for (broad_id, drug_name), grp in prism_lfc.groupby(["broad_id", "Drug"]):
            if pd.isna(drug_name):
                continue
            mut_lfc = grp.loc[grp["ModelID"].isin(mut_set), "LFC"].dropna()
            wt_lfc = grp.loc[grp["ModelID"].isin(wt_set), "LFC"].dropna()
            if len(mut_lfc) < 3 or len(wt_lfc) < 10:
                continue
            diff = mut_lfc.mean() - wt_lfc.mean()
            t, p = stats.ttest_ind(mut_lfc, wt_lfc, equal_var=False)
            results.append({
                "Drug": drug_name, "BroadID": broad_id,
                "MeanLFC_Mut": mut_lfc.mean(), "MeanLFC_WT": wt_lfc.mean(),
                "LFC_Diff": diff, "t_stat": t, "p_value": p,
                "n_mut": len(mut_lfc), "n_wt": len(wt_lfc),
            })
        df = pd.DataFrame(results).sort_values("LFC_Diff")
        if len(df) > 0:
            _, fdr, _, _ = multipletests(df["p_value"], method="fdr_bh")
            df["FDR"] = fdr
        return df

    all_prism_models = set(prism_lfc["ModelID"].unique())
    wt_prism = all_prism_models - all_dicer1_lines

    # A1: Original (all DICER1 vs WT)
    print("\nA1. Original (all DICER1 lines):")
    df_orig = run_prism_test(all_dicer1_lines, wt_prism, "original")
    gsk_orig = df_orig[df_orig["Drug"] == "GSK2110183"]
    if len(gsk_orig) > 0:
        r = gsk_orig.iloc[0]
        rank = (df_orig["LFC_Diff"] <= r["LFC_Diff"]).sum()
        print(f"  GSK2110183 (AKT-i): LFC_diff={r['LFC_Diff']:.4f}, p={r['p_value']:.4f}, "
              f"FDR={r['FDR']:.3f}, rank={rank}/{len(df_orig)}, n_mut={int(r['n_mut'])}")

    # A2: Clean DICER1 lines only
    print(f"\nA2. Clean DICER1 lines ({len(lines_clean)} lines, no pathway co-muts):")
    if len(lines_clean) >= 3:
        df_clean = run_prism_test(lines_clean, wt_prism, "clean")
        if len(df_clean) > 0:
            gsk_clean = df_clean[df_clean["Drug"] == "GSK2110183"]
            if len(gsk_clean) > 0:
                r = gsk_clean.iloc[0]
                rank = (df_clean["LFC_Diff"] <= r["LFC_Diff"]).sum()
                print(f"  GSK2110183 (AKT-i): LFC_diff={r['LFC_Diff']:.4f}, p={r['p_value']:.4f}, "
                      f"FDR={r['FDR']:.3f}, rank={rank}/{len(df_clean)}, n_mut={int(r['n_mut'])}")
            else:
                print("  GSK2110183: <3 clean DICER1 lines with data")
            print(f"\n  Top 10 drugs (clean DICER1):")
            for i, (_, r) in enumerate(df_clean.head(10).iterrows()):
                print(f"    {i+1}. {r['Drug']}: LFC_diff={r['LFC_Diff']:.4f}, "
                      f"p={r['p_value']:.4f}, n_mut={int(r['n_mut'])}")
    else:
        print("  Insufficient clean lines")
        df_clean = pd.DataFrame()

    # A3: Co-mutated lines only
    print(f"\nA3. Co-mutated DICER1 lines ({len(lines_with_pathway_mut)} lines):")
    if len(lines_with_pathway_mut) >= 3:
        df_comut = run_prism_test(lines_with_pathway_mut, wt_prism, "co-mutated")
        if len(df_comut) > 0:
            gsk_comut = df_comut[df_comut["Drug"] == "GSK2110183"]
            if len(gsk_comut) > 0:
                r = gsk_comut.iloc[0]
                rank = (df_comut["LFC_Diff"] <= r["LFC_Diff"]).sum()
                print(f"  GSK2110183 (AKT-i): LFC_diff={r['LFC_Diff']:.4f}, p={r['p_value']:.4f}, "
                      f"FDR={r['FDR']:.3f}, rank={rank}/{len(df_comut)}, n_mut={int(r['n_mut'])}")

    # ================================================================
    # 4B. Multivariate: drug ~ DICER1 + PIK3CA + PTEN + lineage
    # ================================================================
    print("\n" + "=" * 70)
    print("ANALYSIS B: Multivariate drug sensitivity model")
    print("=" * 70)

    # Build per-ModelID metadata
    meta = model_df[model_df["ModelID"].isin(all_prism_models)][
        ["ModelID", "OncotreeLineage"]
    ].drop_duplicates("ModelID").set_index("ModelID")

    meta["DICER1"] = meta.index.isin(all_dicer1_lines).astype(int)
    meta["PIK3CA"] = meta.index.isin(pik3ca_lines).astype(int)
    meta["PTEN_mut"] = meta.index.isin(pten_lines).astype(int)
    meta["AKT1"] = meta.index.isin(akt1_lines).astype(int)

    lineage_counts = meta["OncotreeLineage"].value_counts()
    valid_lineages = lineage_counts[lineage_counts >= 5].index
    meta_filt = meta[meta["OncotreeLineage"].isin(valid_lineages)].copy()
    lineage_dummies = pd.get_dummies(meta_filt["OncotreeLineage"], drop_first=True).astype(float)

    # Key drugs to test
    key_drugs = ["GSK2110183", "verdiperstat", "vadadustat", "SAM-315", "SBHA", "lotamilast"]

    print(f"\nModel: LFC ~ DICER1 + PIK3CA + PTEN + AKT1 + lineage_dummies\n")

    mv_results = []
    for drug_name in key_drugs:
        drug_data = prism_lfc[prism_lfc["Drug"] == drug_name].copy()
        if len(drug_data) == 0:
            continue

        # Average LFC per cell line (in case of replicates)
        per_line = drug_data.groupby("ModelID")["LFC"].mean().to_frame("LFC")

        # Merge with metadata
        merged = per_line.join(meta_filt[["DICER1", "PIK3CA", "PTEN_mut", "AKT1"]], how="inner")
        merged = merged.join(lineage_dummies, how="inner")

        if merged["DICER1"].sum() < 3:
            continue

        y = merged["LFC"]
        X = merged.drop(columns=["LFC"])
        X = sm.add_constant(X)

        try:
            fit = sm.OLS(y, X).fit()
            print(f"  {drug_name} (n={len(merged)}, n_DICER1={int(merged['DICER1'].sum())}):")
            for var in ["DICER1", "PIK3CA", "PTEN_mut", "AKT1"]:
                if var in fit.params:
                    sig = "*" if fit.pvalues[var] < 0.05 else ""
                    print(f"    {var:>10s}: coef={fit.params[var]:>8.4f}, p={fit.pvalues[var]:.4f} {sig}")
            mv_results.append({
                "Drug": drug_name,
                "DICER1_coef": fit.params.get("DICER1"), "DICER1_p": fit.pvalues.get("DICER1"),
                "PIK3CA_coef": fit.params.get("PIK3CA"), "PIK3CA_p": fit.pvalues.get("PIK3CA"),
                "PTEN_coef": fit.params.get("PTEN_mut"), "PTEN_p": fit.pvalues.get("PTEN_mut"),
                "AKT1_coef": fit.params.get("AKT1"), "AKT1_p": fit.pvalues.get("AKT1"),
                "n": len(merged), "n_DICER1": int(merged["DICER1"].sum()),
            })
        except Exception as e:
            print(f"  {drug_name}: error — {e}")
        print()

    # ================================================================
    # 4C. CRISPR dependency: TSC1/TSC2 deconfounding
    # ================================================================
    print("=" * 70)
    print("ANALYSIS C: CRISPR dependency deconfounding")
    print("=" * 70)

    target_genes = ["TSC1", "TSC2", "PLK1", "BRD2", "PTEN", "MTOR"]

    crispr_meta = model_df[model_df["ModelID"].isin(crispr.index)][
        ["ModelID", "OncotreeLineage"]
    ].drop_duplicates("ModelID").set_index("ModelID")

    lc = crispr_meta["OncotreeLineage"].value_counts()
    valid_lin_c = lc[lc >= 5].index
    crispr_meta = crispr_meta[crispr_meta["OncotreeLineage"].isin(valid_lin_c)]
    lineage_dum_c = pd.get_dummies(crispr_meta["OncotreeLineage"], drop_first=True).astype(float)

    def run_crispr_reg(gene, mut_set, label, extra_cov=None):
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
        X = X.join(lineage_dum_c, how="inner")
        y = y.loc[X.index]
        X = sm.add_constant(X)

        if X["DICER1"].sum() < 3:
            return None
        try:
            fit = sm.OLS(y, X).fit()
            res = {
                "label": label, "gene": gene,
                "DICER1_coef": fit.params["DICER1"],
                "DICER1_p": fit.pvalues["DICER1"],
                "n": len(y), "n_dicer1": int((X["DICER1"] > 0).sum()),
            }
            if extra_cov:
                for name in extra_cov:
                    if name in fit.params:
                        res[f"{name}_coef"] = fit.params[name]
                        res[f"{name}_p"] = fit.pvalues[name]
            return res
        except:
            return None

    extra_cov = {"PIK3CA": pik3ca_lines, "PTEN_mut": pten_lines}

    all_crispr_results = []

    for section, label, mut_set, cov in [
        ("C1", "Original (all DICER1)", all_dicer1_lines, None),
        ("C2", f"Clean ({len(lines_clean)} lines, no pathway co-muts)", lines_clean, None),
        ("C3", "Multivariate (+PIK3CA, +PTEN)", all_dicer1_lines, extra_cov),
    ]:
        print(f"\n{section}. {label}:")
        for gene in target_genes:
            res = run_crispr_reg(gene, mut_set, label, cov)
            if res:
                extra_str = ""
                if cov:
                    for cn in cov:
                        if f"{cn}_coef" in res:
                            extra_str += f" | {cn}: coef={res[f'{cn}_coef']:.4f}, p={res[f'{cn}_p']:.4f}"
                sig = "*" if res["DICER1_p"] < 0.05 else ""
                print(f"  {gene:<6s}: DICER1_coef={res['DICER1_coef']:.4f}, "
                      f"p={res['DICER1_p']:.4f} {sig} (n_dicer1={res['n_dicer1']}){extra_str}")
                all_crispr_results.append(res)
            else:
                print(f"  {gene:<6s}: insufficient data")

    # ================================================================
    # 5. Summary
    # ================================================================
    print("\n" + "=" * 70)
    print("SUMMARY: Does the signal survive deconfounding?")
    print("=" * 70)

    print("\n--- GSK2110183 (AKT inhibitor) across analyses ---")
    print(f"{'Analysis':<40s} {'LFC_Diff':>10s} {'p-value':>10s} {'n_mut':>8s}")
    print("-" * 70)
    for label, df in [("Original (all DICER1)", df_orig),
                       ("Clean (no pathway co-muts)", df_clean)]:
        if len(df) > 0:
            gsk = df[df["Drug"] == "GSK2110183"]
            if len(gsk) > 0:
                r = gsk.iloc[0]
                print(f"{label:<40s} {r['LFC_Diff']:>10.4f} {r['p_value']:>10.4f} {int(r['n_mut']):>8d}")
            else:
                print(f"{label:<40s} {'<3 lines':>10s} {'N/A':>10s} {'N/A':>8s}")

    print("\n--- TSC1/TSC2 CRISPR dependency across analyses ---")
    print(f"{'Analysis':<40s} {'Gene':<6s} {'DICER1_coef':>12s} {'p-value':>10s} {'n_DICER1':>10s}")
    print("-" * 80)
    for gene in ["TSC1", "TSC2"]:
        for label, mut_set, cov in [
            ("Original (all DICER1)", all_dicer1_lines, None),
            ("Clean (no pathway co-muts)", lines_clean, None),
            ("Multivariate (+PIK3CA,PTEN)", all_dicer1_lines, extra_cov),
        ]:
            res = run_crispr_reg(gene, mut_set, label, cov)
            if res:
                print(f"{label:<40s} {gene:<6s} {res['DICER1_coef']:>12.4f} {res['DICER1_p']:>10.4f} {res['n_dicer1']:>10d}")
            else:
                print(f"{label:<40s} {gene:<6s} {'N/A':>12s} {'N/A':>10s} {'N/A':>10s}")

    # ================================================================
    # 6. Save results
    # ================================================================
    if all_crispr_results:
        crispr_df = pd.DataFrame(all_crispr_results)
        out1 = os.path.join(RESULTS, "deconfounding_crispr.tsv")
        crispr_df.to_csv(out1, sep="\t", index=False, float_format="%.6f")
        print(f"\nSaved: {out1}")

    if mv_results:
        mv_df = pd.DataFrame(mv_results)
        out2 = os.path.join(RESULTS, "deconfounding_drug_multivariate.tsv")
        mv_df.to_csv(out2, sep="\t", index=False, float_format="%.6f")
        print(f"Saved: {out2}")

    # Save clean vs original drug comparison
    if len(df_orig) > 0:
        out3 = os.path.join(RESULTS, "drug_sensitivity_prism_clean_dicer1.tsv")
        if len(df_clean) > 0:
            df_clean.to_csv(out3, sep="\t", index=False, float_format="%.6f")
            print(f"Saved: {out3}")

    print("\nDone.")


if __name__ == "__main__":
    main()
