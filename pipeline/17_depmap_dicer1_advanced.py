#!/usr/bin/env python3
"""
Advanced DepMap DICER1 Analysis:
  Part A: Lineage-corrected differential dependency (OLS regression)
  Part B: Drug sensitivity analysis (PRISM + Sanger GDSC)
"""
import os
import re
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

warnings.filterwarnings('ignore', category=FutureWarning)

BASE_DIR = os.path.join(os.path.dirname(__file__), '..')
DATA_DIR = os.path.join(BASE_DIR, 'data', 'depmap')
OUT_DIR = os.path.join(BASE_DIR, 'results', 'depmap')
os.makedirs(OUT_DIR, exist_ok=True)

# Pathway annotations (same as before)
PATHWAY_GENES = {
    'RAS/MAPK': {'KRAS', 'NRAS', 'HRAS', 'BRAF', 'RAF1', 'MAP2K1', 'MAP2K2',
                 'MAPK1', 'MAPK3', 'NF1', 'SOS1', 'PTPN11'},
    'PI3K/AKT/mTOR': {'PIK3CA', 'PIK3CB', 'PIK3R1', 'AKT1', 'AKT2', 'MTOR',
                       'RPTOR', 'RICTOR', 'TSC1', 'TSC2', 'PTEN', 'STK11',
                       'RPS6KB1', 'EIF4E', 'RHEB'},
    'Cell cycle / CDK': {'CDK1', 'CDK2', 'CDK4', 'CDK6', 'CCND1', 'CCNE1',
                         'RB1', 'E2F1', 'PLK1', 'AURKA', 'AURKB', 'CDK7',
                         'CDK9', 'CDK12', 'CCNA2', 'CCNB1'},
    'Epigenetic': {'KMT2A', 'KMT2D', 'EZH2', 'BRD2', 'BRD4', 'HDAC1',
                   'HDAC2', 'DNMT1', 'DNMT3A', 'ARID1A', 'SMARCA4',
                   'CREBBP', 'EP300', 'DOT1L', 'PRMT5'},
    'miRNA processing': {'DICER1', 'DROSHA', 'DGCR8', 'AGO2', 'TARBP2', 'XPO5'},
    'DNA damage repair': {'ATR', 'ATM', 'CHEK1', 'CHEK2', 'BRCA1', 'BRCA2',
                          'PARP1', 'PARP2', 'WRN', 'BLM', 'POLQ'},
    'RNA processing': {'SNRPD3', 'SF1', 'SF3B1', 'PHF5A', 'SRSF3', 'HNRNPK',
                       'DDX3X', 'U2AF1', 'U2AF2', 'PRPF8'},
}
GENE_TO_PATHWAY = {}
for pw, genes in PATHWAY_GENES.items():
    for g in genes:
        GENE_TO_PATHWAY.setdefault(g, []).append(pw)


def load_dicer1_status():
    """Load DICER1 mutation status and cell line metadata."""
    mut = pd.read_csv(
        os.path.join(DATA_DIR, 'OmicsSomaticMutations.csv'),
        usecols=['ModelID', 'HugoSymbol', 'ProteinChange', 'VepImpact'],
        low_memory=False,
    )
    model = pd.read_csv(os.path.join(DATA_DIR, 'Model.csv'), low_memory=False)

    dicer1 = mut[mut['HugoSymbol'] == 'DICER1'].copy()

    # Classify: damaging = HIGH impact or RNase IIIb domain
    def is_damaging(row):
        if row['VepImpact'] == 'HIGH':
            return True
        pc = str(row.get('ProteinChange', ''))
        m = re.search(r'[A-Z](\d+)', pc)
        if m and 1700 <= int(m.group(1)) <= 1850:
            return True
        return False

    dicer1['is_damaging'] = dicer1.apply(is_damaging, axis=1)

    # Per cell line: flag if ANY damaging mutation
    damaging_lines = set(dicer1[dicer1['is_damaging']]['ModelID'])
    any_mut_lines = set(dicer1['ModelID'])

    return damaging_lines, any_mut_lines, model


def part_a_lineage_corrected():
    """Part A: Lineage-corrected differential dependency."""
    print("=" * 70)
    print("PART A: Lineage-Corrected Differential Dependency")
    print("=" * 70)
    print()

    damaging_lines, any_mut_lines, model = load_dicer1_status()

    # Load CRISPR
    print("Loading CRISPRGeneEffect.csv...")
    crispr = pd.read_csv(os.path.join(DATA_DIR, 'CRISPRGeneEffect.csv'),
                         index_col=0, low_memory=False)
    gene_names = {col: col.split(' (')[0] for col in crispr.columns}
    print(f"  {crispr.shape[0]} cell lines, {crispr.shape[1]} genes")

    # Build metadata frame for lines with CRISPR data
    meta = model[model['ModelID'].isin(crispr.index)][
        ['ModelID', 'OncotreeLineage']
    ].set_index('ModelID')
    meta = meta.loc[meta.index.intersection(crispr.index)]

    # DICER1 status
    meta['DICER1_damaging'] = meta.index.isin(damaging_lines).astype(int)
    meta['DICER1_any'] = meta.index.isin(any_mut_lines).astype(int)

    # Filter to lines with lineage info
    meta = meta.dropna(subset=['OncotreeLineage'])
    # Remove lineages with < 5 cell lines (can't estimate effect)
    lineage_counts = meta['OncotreeLineage'].value_counts()
    valid_lineages = lineage_counts[lineage_counts >= 5].index
    meta = meta[meta['OncotreeLineage'].isin(valid_lineages)]

    common_ids = sorted(set(meta.index) & set(crispr.index))
    meta = meta.loc[common_ids]
    crispr_sub = crispr.loc[common_ids]

    n_mut = meta['DICER1_any'].sum()
    n_dam = meta['DICER1_damaging'].sum()
    n_total = len(meta)
    n_lineages = meta['OncotreeLineage'].nunique()

    print(f"  After filtering: {n_total} lines, {n_lineages} lineages")
    print(f"  DICER1-any: {n_mut}, DICER1-damaging: {n_dam}")
    print()

    # Create lineage dummies
    lineage_dummies = pd.get_dummies(meta['OncotreeLineage'], drop_first=True,
                                      dtype=float)

    # Run OLS for each gene: gene_effect ~ DICER1_any + lineage_dummies
    print("Running lineage-corrected regression for all genes...")
    X = pd.concat([meta[['DICER1_any']], lineage_dummies], axis=1)
    X = sm.add_constant(X)

    results = []
    n_genes = crispr_sub.shape[1]
    for i, col in enumerate(crispr_sub.columns):
        if (i + 1) % 5000 == 0:
            print(f"  {i+1}/{n_genes}...")

        gene = gene_names[col]
        y = crispr_sub[col].values
        valid = ~np.isnan(y)
        if valid.sum() < 30:
            continue

        y_v = y[valid]
        X_v = X.loc[X.index[valid]]

        try:
            model_fit = sm.OLS(y_v, X_v).fit()
            coef = model_fit.params['DICER1_any']
            se = model_fit.bse['DICER1_any']
            pval = model_fit.pvalues['DICER1_any']
            tval = model_fit.tvalues['DICER1_any']
        except Exception:
            continue

        pathways = GENE_TO_PATHWAY.get(gene, [])
        results.append({
            'Gene': gene,
            'DICER1_coef': coef,
            'DICER1_se': se,
            't_stat': tval,
            'p_value': pval,
            'n': int(valid.sum()),
            'Pathway': '; '.join(pathways) if pathways else '',
        })

    df = pd.DataFrame(results)
    _, fdr, _, _ = multipletests(df['p_value'], method='fdr_bh')
    df['FDR'] = fdr
    df = df.sort_values('DICER1_coef')  # most negative = more essential in mutant

    # Save
    out_path = os.path.join(OUT_DIR, 'lineage_corrected_dependencies.tsv')
    df.to_csv(out_path, sep='\t', index=False, float_format='%.6f')

    n_fdr05 = (df['FDR'] < 0.05).sum()
    n_fdr10 = (df['FDR'] < 0.10).sum()
    n_fdr25 = (df['FDR'] < 0.25).sum()
    n_nom = ((df['p_value'] < 0.05) & (df['DICER1_coef'] < 0)).sum()

    print(f"\n  Genes tested: {len(df):,}")
    print(f"  FDR < 0.05: {n_fdr05}")
    print(f"  FDR < 0.10: {n_fdr10}")
    print(f"  FDR < 0.25: {n_fdr25}")
    print(f"  Nominal p < 0.05 & more essential in mutant: {n_nom}")

    print(f"\n  {'Gene':<15s} {'Coef':>9s} {'SE':>8s} {'p':>11s} {'FDR':>9s} {'Pathway'}")
    print(f"  {'-'*15} {'-'*9} {'-'*8} {'-'*11} {'-'*9} {'-'*25}")
    for _, r in df.head(40).iterrows():
        sig = '***' if r['FDR'] < 0.001 else '**' if r['FDR'] < 0.01 else '*' if r['FDR'] < 0.05 else '.' if r['FDR'] < 0.25 else ''
        print(f"  {r['Gene']:<15s} {r['DICER1_coef']:>+9.4f} {r['DICER1_se']:>8.4f} "
              f"{r['p_value']:>11.2e} {r['FDR']:>9.4f} {r['Pathway'][:25]} {sig}")

    # Check key genes from uncorrected analysis
    print("\n  Key genes comparison (uncorrected → lineage-corrected):")
    key_genes = ['TSC2', 'TSC1', 'SNRPD3', 'GSPT1', 'BRD2', 'PLK1', 'DDX3X',
                 'KIF11', 'WRN', 'YWHAZ', 'SF1', 'PTEN', 'ATR', 'HNRNPK',
                 'PHF5A', 'MTOR', 'CDK6', 'TRIM28']
    print(f"  {'Gene':<12s} {'Coef':>9s} {'p':>11s} {'FDR':>9s} {'Rank':>6s}")
    for gene in key_genes:
        row = df[df['Gene'] == gene]
        if len(row) == 0:
            continue
        r = row.iloc[0]
        rank = (df['DICER1_coef'] <= r['DICER1_coef']).sum()
        sig = '*' if r['p_value'] < 0.05 else ''
        print(f"  {gene:<12s} {r['DICER1_coef']:>+9.4f} {r['p_value']:>11.2e} {r['FDR']:>9.4f} {rank:>6d} {sig}")

    print(f"\n  Saved: {out_path}")
    return df


def part_b_drug_sensitivity():
    """Part B: Drug sensitivity analysis."""
    print()
    print("=" * 70)
    print("PART B: Drug Sensitivity Analysis (PRISM + Sanger GDSC)")
    print("=" * 70)
    print()

    damaging_lines, any_mut_lines, model = load_dicer1_status()

    # --- Sanger GDSC ---
    print("Loading Sanger GDSC dose-response data...")
    gdsc = pd.read_csv(os.path.join(DATA_DIR, 'sanger-dose-response.csv'),
                       low_memory=False)
    print(f"  Rows: {len(gdsc):,}")
    print(f"  Unique drugs: {gdsc['DRUG_NAME'].nunique()}")
    print(f"  Unique cell lines: {gdsc['ARXSPAN_ID'].nunique()}")

    # Flag DICER1 status
    gdsc['DICER1'] = gdsc['ARXSPAN_ID'].isin(any_mut_lines).astype(int)
    gdsc['DICER1_damaging'] = gdsc['ARXSPAN_ID'].isin(damaging_lines).astype(int)

    n_mut_gdsc = gdsc[gdsc['DICER1'] == 1]['ARXSPAN_ID'].nunique()
    print(f"  DICER1-mutant lines in GDSC: {n_mut_gdsc}")

    # Use AUC (lower = more sensitive) and IC50 (lower = more sensitive)
    # Test each drug: compare AUC between DICER1-mutant vs WT
    print("\n  Testing differential drug sensitivity (GDSC)...")
    drug_results = []
    for drug_name, grp in gdsc.groupby('DRUG_NAME'):
        mut_auc = grp.loc[grp['DICER1'] == 1, 'auc'].dropna()
        wt_auc = grp.loc[grp['DICER1'] == 0, 'auc'].dropna()
        if len(mut_auc) < 3 or len(wt_auc) < 10:
            continue

        diff = mut_auc.mean() - wt_auc.mean()  # negative = more sensitive
        t, p = stats.ttest_ind(mut_auc, wt_auc, equal_var=False)

        drug_results.append({
            'Drug': drug_name,
            'Source': 'GDSC',
            'MeanAUC_Mutant': mut_auc.mean(),
            'MeanAUC_Wildtype': wt_auc.mean(),
            'AUC_Diff': diff,
            't_stat': t,
            'p_value': p,
            'n_mut': len(mut_auc),
            'n_wt': len(wt_auc),
        })

    gdsc_df = pd.DataFrame(drug_results)
    if len(gdsc_df) > 0:
        _, fdr, _, _ = multipletests(gdsc_df['p_value'], method='fdr_bh')
        gdsc_df['FDR'] = fdr
        gdsc_df = gdsc_df.sort_values('AUC_Diff')

    print(f"  Drugs tested: {len(gdsc_df)}")
    n_sig_gdsc = (gdsc_df['FDR'] < 0.25).sum() if len(gdsc_df) > 0 else 0
    print(f"  FDR < 0.25: {n_sig_gdsc}")

    # --- PRISM Repurposing ---
    print("\nLoading PRISM 24Q2 data...")
    prism_meta = pd.read_csv(
        os.path.join(DATA_DIR, 'Repurposing_Public_24Q2_Treatment_Meta_Data.csv'),
        low_memory=False,
    )
    prism_lfc = pd.read_csv(
        os.path.join(DATA_DIR, 'Repurposing_Public_24Q2_LFC_COLLAPSED.csv'),
        low_memory=False,
    )
    print(f"  PRISM LFC rows: {len(prism_lfc):,}")

    # Extract cell line ID from row_id (format: ACH-XXXXXX::...)
    prism_lfc['ModelID'] = prism_lfc['row_id'].str.split('::').str[0]
    prism_lfc['DICER1'] = prism_lfc['ModelID'].isin(any_mut_lines).astype(int)

    # Map broad_id to drug name
    drug_map = prism_meta.drop_duplicates('broad_id').set_index('broad_id')['name'].to_dict()
    prism_lfc['Drug'] = prism_lfc['broad_id'].map(drug_map)

    n_mut_prism = prism_lfc[prism_lfc['DICER1'] == 1]['ModelID'].nunique()
    print(f"  DICER1-mutant lines in PRISM: {n_mut_prism}")

    # Test each drug (using LFC — more negative = more killing)
    print("  Testing differential drug sensitivity (PRISM)...")
    prism_results = []
    for (broad_id, drug_name), grp in prism_lfc.groupby(['broad_id', 'Drug']):
        if pd.isna(drug_name):
            continue
        mut_lfc = grp.loc[grp['DICER1'] == 1, 'LFC'].dropna()
        wt_lfc = grp.loc[grp['DICER1'] == 0, 'LFC'].dropna()
        if len(mut_lfc) < 3 or len(wt_lfc) < 10:
            continue

        diff = mut_lfc.mean() - wt_lfc.mean()  # more negative = more sensitive
        t, p = stats.ttest_ind(mut_lfc, wt_lfc, equal_var=False)

        prism_results.append({
            'Drug': drug_name,
            'BroadID': broad_id,
            'Source': 'PRISM',
            'MeanLFC_Mutant': mut_lfc.mean(),
            'MeanLFC_Wildtype': wt_lfc.mean(),
            'LFC_Diff': diff,
            't_stat': t,
            'p_value': p,
            'n_mut': len(mut_lfc),
            'n_wt': len(wt_lfc),
        })

    prism_df = pd.DataFrame(prism_results)
    if len(prism_df) > 0:
        _, fdr, _, _ = multipletests(prism_df['p_value'], method='fdr_bh')
        prism_df['FDR'] = fdr
        prism_df = prism_df.sort_values('LFC_Diff')

    print(f"  Drug-dose combos tested: {len(prism_df)}")
    n_sig_prism = (prism_df['FDR'] < 0.25).sum() if len(prism_df) > 0 else 0
    print(f"  FDR < 0.25: {n_sig_prism}")

    # --- Combined output ---
    # Save full results
    if len(gdsc_df) > 0:
        gdsc_df.to_csv(os.path.join(OUT_DIR, 'drug_sensitivity_gdsc.tsv'),
                       sep='\t', index=False, float_format='%.6f')
    if len(prism_df) > 0:
        prism_df.to_csv(os.path.join(OUT_DIR, 'drug_sensitivity_prism.tsv'),
                        sep='\t', index=False, float_format='%.6f')

    # Print top results
    print()
    print("-" * 70)
    print("GDSC: Drugs where DICER1-mutant lines are MORE SENSITIVE")
    print("-" * 70)
    print(f"  {'Drug':<30s} {'AUC_Diff':>10s} {'MutAUC':>8s} {'WT_AUC':>8s} {'p':>11s} {'FDR':>9s} {'n_mut':>6s}")
    for _, r in gdsc_df.head(30).iterrows():
        sig = '*' if r['p_value'] < 0.05 else ''
        print(f"  {r['Drug'][:30]:<30s} {r['AUC_Diff']:>+10.4f} {r['MeanAUC_Mutant']:>8.4f} "
              f"{r['MeanAUC_Wildtype']:>8.4f} {r['p_value']:>11.2e} {r['FDR']:>9.4f} {r['n_mut']:>6.0f} {sig}")

    print()
    print("-" * 70)
    print("PRISM: Drugs where DICER1-mutant lines are MORE SENSITIVE")
    print("-" * 70)
    print(f"  {'Drug':<30s} {'LFC_Diff':>10s} {'MutLFC':>8s} {'WT_LFC':>8s} {'p':>11s} {'FDR':>9s} {'n_mut':>6s}")
    for _, r in prism_df.head(30).iterrows():
        sig = '*' if r['p_value'] < 0.05 else ''
        print(f"  {r['Drug'][:30]:<30s} {r['LFC_Diff']:>+10.4f} {r['MeanLFC_Mutant']:>8.4f} "
              f"{r['MeanLFC_Wildtype']:>8.4f} {r['p_value']:>11.2e} {r['FDR']:>9.4f} {r['n_mut']:>6.0f} {sig}")

    # Check specific drugs of interest
    print()
    print("-" * 70)
    print("TARGETED DRUG CHECK: Drugs relevant to DICER1 biology")
    print("-" * 70)

    target_drugs_gdsc = {
        'mTOR': ['RAPAMYCIN', 'TEMSIROLIMUS', 'EVEROLIMUS', 'AZD8055', 'AZD2014',
                 'TORIN', 'OSI-027', 'DACTOLISIB'],
        'MEK': ['TRAMETINIB', 'SELUMETINIB', 'COBIMETINIB', 'PD-0325901',
                'BINIMETINIB', 'CI-1040', 'REFAMETINIB'],
        'BET': ['JQ1', 'I-BET-762', 'OTX015', 'BIRABRESIB', 'PFI-1'],
        'PLK': ['VOLASERTIB', 'BI-2536', 'GSK461364', 'RIGOSERTIB'],
        'CDK': ['PALBOCICLIB', 'RIBOCICLIB', 'ABEMACICLIB', 'DINACICLIB',
                'FLAVOPIRIDOL', 'THZ1', 'THZ531'],
        'HDAC': ['VORINOSTAT', 'PANOBINOSTAT', 'BELINOSTAT', 'ENTINOSTAT',
                 'ROMIDEPSIN', 'TRICHOSTATIN'],
        'PI3K': ['ALPELISIB', 'PICTILISIB', 'GDC-0941', 'BKM120',
                 'COPANLISIB', 'IDELALISIB'],
        'Spliceosome': ['PLADIENOLIDE', 'E7107', 'SPLICEOSTATIN', 'SUDEMYCIN'],
        'WRN_helicase': ['NSC617145'],
        'PARP': ['OLAPARIB', 'TALAZOPARIB', 'RUCAPARIB', 'NIRAPARIB'],
    }

    for category, drug_names in target_drugs_gdsc.items():
        # Search in GDSC
        for dn in drug_names:
            matches = gdsc_df[gdsc_df['Drug'].str.upper().str.contains(dn, na=False)]
            if len(matches) > 0:
                for _, r in matches.iterrows():
                    direction = "MORE sensitive" if r['AUC_Diff'] < 0 else "LESS sensitive"
                    sig = '*' if r['p_value'] < 0.05 else ''
                    print(f"  [{category}] {r['Drug']:<25s} GDSC  AUC_diff={r['AUC_Diff']:+.4f}  p={r['p_value']:.2e}  {direction} {sig}")

        # Search in PRISM
        for dn in drug_names:
            matches = prism_df[prism_df['Drug'].str.upper().str.contains(dn, na=False)]
            if len(matches) > 0:
                for _, r in matches.head(2).iterrows():  # limit to 2 per drug
                    direction = "MORE sensitive" if r['LFC_Diff'] < 0 else "LESS sensitive"
                    sig = '*' if r['p_value'] < 0.05 else ''
                    print(f"  [{category}] {r['Drug']:<25s} PRISM LFC_diff={r['LFC_Diff']:+.4f}  p={r['p_value']:.2e}  {direction} {sig}")

    return gdsc_df, prism_df


def main():
    print()
    print("=" * 70)
    print("ADVANCED DEPMAP ANALYSIS: DICER1 Synthetic Lethality & Drug Response")
    print("=" * 70)
    print()

    dep_df = part_a_lineage_corrected()
    gdsc_df, prism_df = part_b_drug_sensitivity()

    print()
    print("=" * 70)
    print("ALL OUTPUT FILES")
    print("=" * 70)
    for f in sorted(os.listdir(OUT_DIR)):
        fpath = os.path.join(OUT_DIR, f)
        size = os.path.getsize(fpath) / 1e6
        print(f"  {f} ({size:.1f} MB)")


if __name__ == '__main__':
    main()
