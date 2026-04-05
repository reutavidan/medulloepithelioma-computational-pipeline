#!/usr/bin/env python3
"""
DepMap Synthetic Lethality Screen for DICER1-Mutant Cell Lines.

Mines the DepMap 25Q3 CRISPR gene effect dataset to identify genes that are
selectively essential in DICER1-mutant cell lines (synthetic lethal candidates).

Approach:
  1. Identify DICER1-mutant cell lines from OmicsSomaticMutations
  2. Classify mutations: HIGH impact (truncating/frameshift) and RNase IIIb hotspot
  3. Compare CRISPR gene effect scores (Welch's t-test) between mutant vs wildtype
  4. Annotate hits by pathway/druggability
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = os.path.join(os.path.dirname(__file__), '..')
DATA_DIR = os.path.join(BASE_DIR, 'data', 'depmap')
OUT_DIR = os.path.join(BASE_DIR, 'results', 'depmap')

# RNase IIIb hotspot residues (known oncogenic DICER1 hotspots)
RNASE_IIIB_HOTSPOTS = {'E1705', 'D1709', 'G1809', 'D1810', 'E1813'}

# Pathway annotations for druggability assessment
PATHWAY_GENES = {
    'RAS/MAPK': {'KRAS', 'NRAS', 'HRAS', 'BRAF', 'RAF1', 'ARAF', 'MAP2K1',
                 'MAP2K2', 'MAPK1', 'MAPK3', 'NF1', 'SOS1', 'PTPN11', 'SHP2',
                 'DUSP1', 'DUSP6', 'SPRY2', 'CBL', 'RASA1', 'ERF'},
    'PI3K/AKT/mTOR': {'PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3R1', 'AKT1', 'AKT2',
                       'AKT3', 'MTOR', 'RPTOR', 'RICTOR', 'TSC1', 'TSC2',
                       'PTEN', 'STK11', 'RPS6KB1', 'EIF4E', 'EIF4EBP1'},
    'Cell cycle / CDK': {'CDK1', 'CDK2', 'CDK4', 'CDK6', 'CCND1', 'CCND2',
                         'CCND3', 'CCNE1', 'CCNE2', 'CCNA2', 'CCNB1', 'RB1',
                         'E2F1', 'E2F3', 'CDKN1A', 'CDKN1B', 'CDKN2A',
                         'CDK7', 'CDK9', 'CDK12'},
    'Epigenetic': {'KMT2A', 'KMT2D', 'KDM1A', 'KDM5A', 'KDM6A', 'EZH2',
                   'EED', 'SUZ12', 'DNMT1', 'DNMT3A', 'DNMT3B', 'TET2',
                   'HDAC1', 'HDAC2', 'HDAC3', 'BRD4', 'BRD2', 'BRD3',
                   'CREBBP', 'EP300', 'ARID1A', 'SMARCA4', 'SMARCB1',
                   'DOT1L', 'PRMT5', 'SETD2'},
    'miRNA processing': {'DICER1', 'DROSHA', 'DGCR8', 'AGO1', 'AGO2', 'AGO3',
                         'AGO4', 'TARBP2', 'XPO5', 'TNRC6A', 'TNRC6B'},
    'DNA damage repair': {'ATR', 'ATM', 'CHEK1', 'CHEK2', 'BRCA1', 'BRCA2',
                          'PARP1', 'PARP2', 'RAD51', 'WRN', 'BLM', 'PALB2',
                          'XRCC1', 'POLQ'},
    'Proteasome/UPS': {'PSMA1', 'PSMB5', 'PSMD1', 'UBA1', 'UBE2I', 'USP7',
                       'USP1', 'RNF40'},
    'MYC targets': {'MYC', 'MYCN', 'MAX', 'MXD1', 'MNT', 'AURKA', 'AURKB'},
    'Retinoic acid': {'RARA', 'RARB', 'RARG', 'RXRA', 'RXRB', 'CYP26A1',
                      'ALDH1A1', 'ALDH1A2'},
}

# Build reverse lookup
GENE_TO_PATHWAY = {}
for pathway, genes in PATHWAY_GENES.items():
    for g in genes:
        GENE_TO_PATHWAY.setdefault(g, []).append(pathway)


def classify_dicer1_mutation(protein_change, vep_impact):
    """Classify a DICER1 mutation by type and severity."""
    if pd.isna(protein_change):
        if vep_impact == 'HIGH':
            return 'truncating'
        return 'unknown'

    pc = str(protein_change)

    # Check for RNase IIIb hotspots
    for hotspot in RNASE_IIIB_HOTSPOTS:
        if hotspot in pc:
            return 'RNase_IIIb_hotspot'

    # Check for truncating mutations
    if any(x in pc for x in ['Ter', 'fsTer', '*', 'fs']):
        return 'truncating'

    if vep_impact == 'HIGH':
        return 'truncating'

    # Missense in RNase IIIb domain (residues ~1700-1850)
    import re
    match = re.search(r'[A-Z](\d+)', pc)
    if match:
        pos = int(match.group(1))
        if 1700 <= pos <= 1850:
            return 'RNase_IIIb_other'

    return 'missense_other'


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print("=" * 70)
    print("DepMap Synthetic Lethality Screen: DICER1-Mutant Cell Lines")
    print("=" * 70)
    print()

    # =========================================================================
    # 1. Load mutations and identify DICER1-mutant cell lines
    # =========================================================================
    print("Loading OmicsSomaticMutations.csv...")
    mut = pd.read_csv(
        os.path.join(DATA_DIR, 'OmicsSomaticMutations.csv'),
        usecols=['ModelID', 'HugoSymbol', 'ProteinChange',
                 'MolecularConsequence', 'VepImpact', 'VariantType'],
        low_memory=False,
    )
    print(f"  Total mutations: {len(mut):,}")

    dicer1_mut = mut[mut['HugoSymbol'] == 'DICER1'].copy()
    print(f"  DICER1 mutations: {len(dicer1_mut)}")

    # Classify each mutation
    dicer1_mut['MutClass'] = dicer1_mut.apply(
        lambda r: classify_dicer1_mutation(r['ProteinChange'], r['VepImpact']),
        axis=1,
    )

    # Deduplicate: keep most severe mutation per cell line
    severity_order = {
        'RNase_IIIb_hotspot': 0, 'truncating': 1, 'RNase_IIIb_other': 2,
        'missense_other': 3, 'unknown': 4,
    }
    dicer1_mut['_severity'] = dicer1_mut['MutClass'].map(severity_order)
    dicer1_per_line = (
        dicer1_mut.sort_values('_severity')
        .drop_duplicates('ModelID', keep='first')
    )

    print(f"  Unique DICER1-mutant cell lines: {len(dicer1_per_line)}")
    print(f"  Mutation classes:")
    for cls, count in dicer1_per_line['MutClass'].value_counts().items():
        print(f"    {cls}: {count}")

    # For the primary analysis, focus on lines with damaging mutations
    # (HIGH impact: truncating, frameshift, RNase IIIb hotspot)
    damaging_classes = {'RNase_IIIb_hotspot', 'truncating', 'RNase_IIIb_other'}
    dicer1_damaging = dicer1_per_line[
        dicer1_per_line['MutClass'].isin(damaging_classes)
    ]
    dicer1_all = dicer1_per_line

    print(f"\n  Damaging DICER1 mutations (primary analysis): {len(dicer1_damaging)} lines")
    print(f"  All DICER1 mutations (secondary analysis): {len(dicer1_all)} lines")

    # =========================================================================
    # 2. Load cell line metadata
    # =========================================================================
    print("\nLoading Model.csv...")
    model = pd.read_csv(os.path.join(DATA_DIR, 'Model.csv'), low_memory=False)
    print(f"  Total cell lines: {len(model)}")

    # Annotate DICER1 lines with metadata
    dicer1_info = dicer1_per_line.merge(
        model[['ModelID', 'CellLineName', 'OncotreeLineage',
               'OncotreePrimaryDisease']],
        on='ModelID', how='left',
    )

    # Save cell line details
    cl_path = os.path.join(OUT_DIR, 'dicer1_cell_lines.tsv')
    dicer1_info[['ModelID', 'CellLineName', 'OncotreeLineage',
                 'OncotreePrimaryDisease', 'ProteinChange', 'MutClass',
                 'VepImpact']].to_csv(cl_path, sep='\t', index=False)
    print(f"  Saved DICER1 cell line details: {cl_path}")

    print("\n  DICER1-mutant cell lines by lineage (damaging):")
    damaging_info = dicer1_info[dicer1_info['MutClass'].isin(damaging_classes)]
    for lineage, count in damaging_info['OncotreeLineage'].value_counts().head(10).items():
        print(f"    {lineage}: {count}")

    # =========================================================================
    # 3. Load CRISPR gene effect scores
    # =========================================================================
    print("\nLoading CRISPRGeneEffect.csv (this may take a moment)...")
    crispr = pd.read_csv(os.path.join(DATA_DIR, 'CRISPRGeneEffect.csv'),
                         index_col=0, low_memory=False)
    print(f"  Cell lines with CRISPR data: {crispr.shape[0]:,}")
    print(f"  Genes screened: {crispr.shape[1]:,}")

    # Parse gene names from column headers: "GENE (entrez_id)" -> "GENE"
    gene_names = {}
    for col in crispr.columns:
        parts = col.split(' (')
        gene_names[col] = parts[0]

    # =========================================================================
    # 4. Differential dependency analysis
    # =========================================================================
    # Define mutant and wildtype sets (intersect with CRISPR data)
    mutant_ids_damaging = set(dicer1_damaging['ModelID']) & set(crispr.index)
    mutant_ids_all = set(dicer1_all['ModelID']) & set(crispr.index)
    all_screened = set(crispr.index)
    wt_ids_damaging = all_screened - set(dicer1_all['ModelID'])  # exclude ALL DICER1-mutant from WT

    n_mut_dam = len(mutant_ids_damaging)
    n_mut_all = len(mutant_ids_all)
    n_wt = len(wt_ids_damaging)

    print(f"\n  DICER1-damaging lines with CRISPR data: {n_mut_dam}")
    print(f"  DICER1-any-mutation lines with CRISPR data: {n_mut_all}")
    print(f"  Wildtype lines (no DICER1 mutation): {n_wt}")

    if n_mut_dam < 3:
        print(f"\n  WARNING: Only {n_mut_dam} damaging-mutation lines. Using all DICER1-mutant lines instead.")
        mutant_ids = mutant_ids_all
        analysis_label = "all_DICER1_mutations"
    else:
        mutant_ids = mutant_ids_damaging
        analysis_label = "damaging_DICER1_mutations"

    n_mut = len(mutant_ids)
    mutant_ids = sorted(mutant_ids)
    wt_ids = sorted(wt_ids_damaging)

    print(f"\n  Running differential dependency: {n_mut} mutant vs {n_wt} wildtype lines")
    print(f"  Analysis group: {analysis_label}")
    print(f"  Testing {crispr.shape[1]:,} genes...")

    # Run t-tests
    results = []
    mut_data = crispr.loc[mutant_ids]
    wt_data = crispr.loc[wt_ids]

    for col in crispr.columns:
        gene = gene_names[col]
        mut_vals = mut_data[col].dropna().values
        wt_vals = wt_data[col].dropna().values

        if len(mut_vals) < 3 or len(wt_vals) < 10:
            continue

        mean_mut = np.mean(mut_vals)
        mean_wt = np.mean(wt_vals)
        diff = mean_mut - mean_wt  # negative diff = more essential in mutants

        t_stat, p_val = stats.ttest_ind(mut_vals, wt_vals, equal_var=False)

        pathways = GENE_TO_PATHWAY.get(gene, [])
        pathway_str = '; '.join(pathways) if pathways else ''

        results.append({
            'Gene': gene,
            'DepMap_Column': col,
            'MeanEffect_Mutant': mean_mut,
            'MeanEffect_Wildtype': mean_wt,
            'EffectDiff': diff,
            't_stat': t_stat,
            'p_value': p_val,
            'n_mut': len(mut_vals),
            'n_wt': len(wt_vals),
            'Pathway': pathway_str,
        })

    df = pd.DataFrame(results)

    # FDR correction
    reject, fdr, _, _ = multipletests(df['p_value'], method='fdr_bh')
    df['FDR'] = fdr

    # Sort by effect difference (most essential in mutants first = most negative diff)
    df = df.sort_values('EffectDiff')

    # =========================================================================
    # 5. Output results
    # =========================================================================
    # Full results
    full_path = os.path.join(OUT_DIR, 'differential_dependencies.tsv')
    df.to_csv(full_path, sep='\t', index=False, float_format='%.6f')
    print(f"\n  Full results: {full_path} ({len(df):,} genes)")

    # Top synthetic lethal candidates (more essential in mutant = negative diff)
    top_sl = df.head(50).copy()
    top_path = os.path.join(OUT_DIR, 'top_synthetic_lethal.tsv')
    top_sl.to_csv(top_path, sep='\t', index=False, float_format='%.6f')
    print(f"  Top 50 candidates: {top_path}")

    # Also save top genes more essential in WT (less essential in mutant)
    bottom = df.tail(50).iloc[::-1]
    less_path = os.path.join(OUT_DIR, 'top_less_essential_in_mutant.tsv')
    bottom.to_csv(less_path, sep='\t', index=False, float_format='%.6f')

    # =========================================================================
    # 6. Print summary
    # =========================================================================
    print()
    print("=" * 70)
    print("RESULTS: Top Synthetic Lethal Candidates for DICER1-Mutant Lines")
    print("=" * 70)
    print(f"  Analysis: {analysis_label} ({n_mut} mutant vs {n_wt} wildtype)")
    print()

    n_fdr05 = (df['FDR'] < 0.05).sum()
    n_fdr10 = (df['FDR'] < 0.10).sum()
    n_fdr25 = (df['FDR'] < 0.25).sum()
    n_nom = ((df['p_value'] < 0.05) & (df['EffectDiff'] < 0)).sum()

    print(f"  Genes FDR < 0.05: {n_fdr05}")
    print(f"  Genes FDR < 0.10: {n_fdr10}")
    print(f"  Genes FDR < 0.25: {n_fdr25}")
    print(f"  Genes nominal p < 0.05 & more essential in mutant: {n_nom}")

    print()
    print(f"  {'Gene':<15s} {'EffectDiff':>11s} {'MeanMut':>9s} {'MeanWT':>9s} {'p-value':>11s} {'FDR':>9s} {'Pathway'}")
    print(f"  {'-'*15} {'-'*11} {'-'*9} {'-'*9} {'-'*11} {'-'*9} {'-'*25}")

    for _, row in top_sl.head(30).iterrows():
        sig = '*' if row['FDR'] < 0.05 else '.' if row['FDR'] < 0.25 else ''
        print(f"  {row['Gene']:<15s} {row['EffectDiff']:>11.4f} {row['MeanEffect_Mutant']:>9.4f} "
              f"{row['MeanEffect_Wildtype']:>9.4f} {row['p_value']:>11.2e} {row['FDR']:>9.4f} "
              f"{row['Pathway'][:25]}{sig}")

    # Pathway enrichment among top hits
    print()
    print("=" * 70)
    print("PATHWAY ANALYSIS: Top 200 Synthetic Lethal Candidates")
    print("=" * 70)

    top200 = set(df.head(200)['Gene'])
    all_genes = set(df['Gene'])

    for pathway, pathway_genes in PATHWAY_GENES.items():
        in_top = pathway_genes & top200
        total_in_screen = pathway_genes & all_genes
        if in_top:
            print(f"\n  {pathway} ({len(in_top)}/{len(total_in_screen)} in top 200):")
            for g in sorted(in_top):
                row = df[df['Gene'] == g].iloc[0]
                rank = df.index.get_loc(df[df['Gene'] == g].index[0]) + 1
                print(f"    {g:<15s}  rank={rank:<6d} diff={row['EffectDiff']:.4f}  p={row['p_value']:.2e}")

    # FDR-significant hits with pathway annotations
    sig_hits = df[(df['FDR'] < 0.25) & (df['EffectDiff'] < 0)]
    if len(sig_hits) > 0:
        print()
        print("=" * 70)
        print("FDR < 0.25 HITS (More Essential in DICER1-Mutant)")
        print("=" * 70)
        for _, row in sig_hits.iterrows():
            pathway_info = f"  [{row['Pathway']}]" if row['Pathway'] else ""
            print(f"  {row['Gene']:<15s}  diff={row['EffectDiff']:.4f}  FDR={row['FDR']:.4f}{pathway_info}")

    # Key statistics
    print()
    print("=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"  DICER1-mutant cell lines screened: {n_mut}")
    print(f"  Wildtype cell lines: {n_wt}")
    print(f"  Genes tested: {len(df):,}")
    print(f"  FDR < 0.05 hits: {n_fdr05}")
    print(f"  FDR < 0.25 hits: {n_fdr25}")
    print(f"  Nominal p < 0.05 (more essential in mutant): {n_nom}")
    print()

    if n_mut < 10:
        print("  CAVEAT: Small mutant group ({} lines) limits statistical power.".format(n_mut))
        print("  Results are hypothesis-generating, not definitive.")
    print("  NOTE: Pan-cancer analysis — lineage effects may confound results.")
    print("  Consider lineage-stratified analysis for top candidates.")
    print()
    print(f"  Output directory: {OUT_DIR}")


if __name__ == '__main__':
    main()
