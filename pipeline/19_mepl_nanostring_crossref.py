#!/usr/bin/env python3
"""
Pipeline step 19: Cross-reference IO-MEPL NanoString gene expression (GSE173763)
with DICER1 synthetic lethal hits from DepMap.

GSE173763: NanoString PanCancer Pathways Panel (770 genes)
- 8 IO-MEPL (intraocular medulloepithelioma)
- 3 ETMR, 4 G4-MB, 5 SHH-MB, 4 WNT-MB as comparators

Question: Are our DepMap synthetic lethal targets (TSC1, TSC2, PTEN, AKT, PLK1, BRD2)
differentially expressed at the mRNA level in IO-MEPL tumors?
"""

import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
import os

RESULTS = "/Users/reutavidan/iih_analysis/results/depmap"
MATRIX = "/Users/reutavidan/iih_analysis/data/medulloepithelioma/GSE173763_series_matrix.txt"

# --- 1. Parse series matrix ---
print("=" * 70)
print("STEP 1: Parse GSE173763 NanoString data")
print("=" * 70)

header_lines = 0
with open(MATRIX) as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            header_lines += 1
            break
        header_lines += 1

df = pd.read_csv(MATRIX, sep="\t", skiprows=header_lines, index_col=0)
df = df[df.index != "!series_matrix_table_end"]
df.index = df.index.str.strip('"')
df.columns = df.columns.str.strip('"')
df = df.astype(float)

print(f"Genes on panel: {len(df)}")
print(f"Samples: {df.shape[1]}")

# Sample grouping from metadata
# GSM5277886-88: ETMR (3)
# GSM5277889-92: G4-MB (4)
# GSM5277893-900: IO-MEPL (8) ← our target
# GSM5277901-905: SHH-MB (5)
# GSM5277906-909: WNT-MB (4)

sample_groups = {}
titles = {
    'GSM5277886': 'ETMR', 'GSM5277887': 'ETMR', 'GSM5277888': 'ETMR',
    'GSM5277889': 'G4-MB', 'GSM5277890': 'G4-MB', 'GSM5277891': 'G4-MB', 'GSM5277892': 'G4-MB',
    'GSM5277893': 'IO-MEPL', 'GSM5277894': 'IO-MEPL', 'GSM5277895': 'IO-MEPL',
    'GSM5277896': 'IO-MEPL', 'GSM5277897': 'IO-MEPL', 'GSM5277898': 'IO-MEPL',
    'GSM5277899': 'IO-MEPL', 'GSM5277900': 'IO-MEPL',
    'GSM5277901': 'SHH-MB', 'GSM5277902': 'SHH-MB', 'GSM5277903': 'SHH-MB',
    'GSM5277904': 'SHH-MB', 'GSM5277905': 'SHH-MB',
    'GSM5277906': 'WNT-MB', 'GSM5277907': 'WNT-MB', 'GSM5277908': 'WNT-MB', 'GSM5277909': 'WNT-MB',
}

mepl_cols = [s for s, g in titles.items() if g == 'IO-MEPL']
other_cols = [s for s, g in titles.items() if g != 'IO-MEPL']

print(f"\nIO-MEPL samples (n={len(mepl_cols)}): {mepl_cols}")
print(f"Other embryonal tumors (n={len(other_cols)}): {[titles[s] for s in other_cols]}")

# --- 2. Our target genes from DepMap analysis ---
print("\n" + "=" * 70)
print("STEP 2: Check expression of DepMap synthetic lethal target genes")
print("=" * 70)

target_genes = {
    # mTOR pathway (Tier 1)
    'TSC1': 'mTOR suppressor (synthetic lethal rank #49)',
    'TSC2': 'mTOR suppressor (synthetic lethal rank #11)',
    'PTEN': 'PI3K/AKT suppressor (upstream of mTOR)',
    'AKT1': 'AKT kinase (drug target: capivasertib)',
    'AKT2': 'AKT kinase isoform 2',
    'AKT3': 'AKT kinase isoform 3',
    'MTOR': 'mTOR kinase',
    'PIK3CA': 'PI3K catalytic subunit alpha',
    'PIK3R1': 'PI3K regulatory subunit 1',
    'RPS6KB1': 'S6K1 (mTOR downstream effector)',
    'EIF4EBP1': '4E-BP1 (mTOR downstream effector)',
    'RPTOR': 'Raptor (mTORC1 component)',
    'RICTOR': 'Rictor (mTORC2 component)',
    # Cell cycle (Tier 2)
    'PLK1': 'Polo-like kinase 1 (synthetic lethal rank #17)',
    'CDK4': 'CDK4',
    'CDK6': 'CDK6',
    'CCND1': 'Cyclin D1',
    'CCNE1': 'Cyclin E1',
    # Epigenetic
    'BRD2': 'BET bromodomain (synthetic lethal rank #54)',
    'BRD4': 'BET bromodomain (published SL in Zocco 2022)',
    # Other hits
    'DICER1': 'DICER1 itself',
    'DROSHA': 'Drosha (miRNA processing, upstream)',
    # Hedgehog/Wnt (IO-MEPL activated pathways from Korber et al.)
    'SHH': 'Sonic Hedgehog',
    'GLI1': 'GLI1 transcription factor',
    'GLI2': 'GLI2 transcription factor',
    'PTCH1': 'Patched1 (Hedgehog receptor)',
    'SMO': 'Smoothened',
    'CTNNB1': 'Beta-catenin (Wnt)',
    'MYC': 'MYC oncogene',
}

print(f"\nChecking {len(target_genes)} genes of interest...")
print(f"{'Gene':12s} {'Mean IO-MEPL':>12s} {'Mean Other':>12s} {'log2FC':>8s} {'p-value':>10s} {'Note':s}")
print("-" * 80)

results = []
for gene, note in target_genes.items():
    if gene not in df.index:
        print(f"{gene:12s}  --- NOT ON PANEL ---")
        continue

    mepl_vals = df.loc[gene, mepl_cols].values
    other_vals = df.loc[gene, other_cols].values

    mean_mepl = np.mean(mepl_vals)
    mean_other = np.mean(other_vals)

    # Log2 fold change (add pseudocount for safety)
    log2fc = np.log2((mean_mepl + 1) / (mean_other + 1))

    t, p = stats.ttest_ind(mepl_vals, other_vals, equal_var=False)

    sig = ""
    if p < 0.001: sig = "***"
    elif p < 0.01: sig = "**"
    elif p < 0.05: sig = "*"

    results.append({
        'Gene': gene,
        'Note': note,
        'Mean_IOMEPL': mean_mepl,
        'Mean_Other': mean_other,
        'log2FC': log2fc,
        't_stat': t,
        'p_value': p,
    })

    print(f"{gene:12s} {mean_mepl:12.1f} {mean_other:12.1f} {log2fc:+8.3f} {p:10.4f} {sig:3s} {note}")

res_df = pd.DataFrame(results)
res_df['FDR'] = multipletests(res_df['p_value'].fillna(1), method='fdr_bh')[1]
res_df = res_df.sort_values('p_value')

# --- 3. Full differential expression: IO-MEPL vs all others ---
print("\n" + "=" * 70)
print("STEP 3: Genome-wide differential expression (770 genes)")
print("=" * 70)

all_results = []
for gene in df.index:
    mepl_vals = df.loc[gene, mepl_cols].values
    other_vals = df.loc[gene, other_cols].values

    mean_mepl = np.mean(mepl_vals)
    mean_other = np.mean(other_vals)
    log2fc = np.log2((mean_mepl + 1) / (mean_other + 1))

    t, p = stats.ttest_ind(mepl_vals, other_vals, equal_var=False)

    all_results.append({
        'Gene': gene,
        'Mean_IOMEPL': mean_mepl,
        'Mean_Other': mean_other,
        'log2FC': log2fc,
        't_stat': t,
        'p_value': p,
    })

all_de = pd.DataFrame(all_results)
all_de['FDR'] = multipletests(all_de['p_value'].fillna(1), method='fdr_bh')[1]
all_de = all_de.sort_values('p_value')

sig_genes = all_de[all_de['p_value'] < 0.05]
print(f"Significant genes (p < 0.05): {len(sig_genes)} / {len(all_de)}")
print(f"FDR < 0.05: {len(all_de[all_de['FDR'] < 0.05])}")
print(f"FDR < 0.10: {len(all_de[all_de['FDR'] < 0.10])}")

# --- 4. mTOR pathway focused analysis ---
print("\n" + "=" * 70)
print("STEP 4: mTOR PATHWAY — Detailed Expression Analysis")
print("=" * 70)

mtor_genes = ['TSC1', 'TSC2', 'PTEN', 'AKT1', 'AKT2', 'AKT3',
              'MTOR', 'PIK3CA', 'PIK3R1', 'RPS6KB1', 'EIF4EBP1',
              'RPTOR', 'RICTOR']

print("\nmTOR pathway gene expression in IO-MEPL vs other embryonal tumors:")
print(f"{'Gene':12s} {'IO-MEPL':>10s} {'Other':>10s} {'log2FC':>8s} {'p-value':>10s} {'FDR':>10s} {'Direction':s}")
print("-" * 85)

for gene in mtor_genes:
    row = res_df[res_df['Gene'] == gene]
    if len(row) == 0:
        print(f"{gene:12s}  NOT ON PANEL")
        continue
    row = row.iloc[0]
    direction = "UP in MEPL" if row['log2FC'] > 0 else "DOWN in MEPL"
    sig = ""
    if row['p_value'] < 0.05:
        sig = " *"
    if row['FDR'] < 0.05:
        sig = " **"
    print(f"{gene:12s} {row['Mean_IOMEPL']:10.1f} {row['Mean_Other']:10.1f} {row['log2FC']:+8.3f} {row['p_value']:10.4f} {row['FDR']:10.4f} {direction}{sig}")

# --- 5. Interpretation ---
print("\n" + "=" * 70)
print("STEP 5: INTERPRETATION — Does gene expression support DepMap findings?")
print("=" * 70)

print("\nPREDICTION from DepMap + miRNA analysis:")
print("  If mTOR pathway is activated in IO-MEPL, we expect:")
print("  - TSC1/TSC2/PTEN: DOWNREGULATED (tumor suppressors repressed)")
print("  - AKT/mTOR/PIK3CA: UPREGULATED or UNCHANGED (oncogenes active)")
print("  - Downstream (RPS6KB1/EIF4EBP1): UPREGULATED (pathway output)")

print("\nACTUAL FINDINGS:")
for gene in ['TSC1', 'TSC2', 'PTEN']:
    row = res_df[res_df['Gene'] == gene]
    if len(row) > 0:
        row = row.iloc[0]
        status = "CONSISTENT" if row['log2FC'] < 0 else "INCONSISTENT"
        sig = f"p={row['p_value']:.4f}" if row['p_value'] < 0.05 else f"p={row['p_value']:.4f} (NS)"
        print(f"  {gene:6s}: log2FC={row['log2FC']:+.3f} ({sig}) — {status} with mTOR activation")

for gene in ['AKT1', 'AKT2', 'AKT3', 'MTOR', 'PIK3CA']:
    row = res_df[res_df['Gene'] == gene]
    if len(row) > 0:
        row = row.iloc[0]
        sig = f"p={row['p_value']:.4f}" if row['p_value'] < 0.05 else f"p={row['p_value']:.4f} (NS)"
        print(f"  {gene:6s}: log2FC={row['log2FC']:+.3f} ({sig})")

# --- 6. Per-tumor-type comparison for key genes ---
print("\n" + "=" * 70)
print("STEP 6: Key genes across all tumor types")
print("=" * 70)

key_genes = ['TSC1', 'TSC2', 'PTEN', 'AKT1', 'MTOR', 'PLK1', 'DICER1', 'GLI1', 'GLI2', 'CTNNB1', 'MYC']

groups = {
    'IO-MEPL': mepl_cols,
    'ETMR': [s for s, g in titles.items() if g == 'ETMR'],
    'SHH-MB': [s for s, g in titles.items() if g == 'SHH-MB'],
    'WNT-MB': [s for s, g in titles.items() if g == 'WNT-MB'],
    'G4-MB': [s for s, g in titles.items() if g == 'G4-MB'],
}

print(f"\n{'Gene':10s}", end="")
for gname in groups:
    print(f" {gname:>10s}", end="")
print()
print("-" * 65)

for gene in key_genes:
    if gene not in df.index:
        continue
    print(f"{gene:10s}", end="")
    for gname, cols in groups.items():
        mean_val = df.loc[gene, cols].mean()
        print(f" {mean_val:10.1f}", end="")
    print()

# --- 7. Hedgehog and Wnt pathway (Korber et al. key finding) ---
print("\n" + "=" * 70)
print("STEP 7: Hedgehog and Wnt pathways (Korber et al. found co-activation)")
print("=" * 70)

hh_wnt_genes = ['SHH', 'GLI1', 'GLI2', 'PTCH1', 'SMO', 'CTNNB1',
                'WNT1', 'WNT2', 'WNT3', 'WNT3A', 'WNT5A', 'WNT5B',
                'WNT7A', 'WNT7B', 'WNT10B', 'WNT11',
                'FZD1', 'FZD2', 'FZD3', 'FZD7',
                'AXIN1', 'AXIN2', 'APC', 'GSK3B',
                'SUFU', 'MYC', 'MYCN']

for gene in hh_wnt_genes:
    row = all_de[all_de['Gene'] == gene]
    if len(row) > 0:
        row = row.iloc[0]
        if row['p_value'] < 0.1:
            sig = "*" if row['p_value'] < 0.05 else ""
            direction = "UP" if row['log2FC'] > 0 else "DOWN"
            print(f"  {gene:10s}: log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}  [{direction} in IO-MEPL] {sig}")

# --- 8. Save results ---
res_df.to_csv(os.path.join(RESULTS, "mepl_nanostring_targets.tsv"), sep="\t", index=False)
all_de.to_csv(os.path.join(RESULTS, "mepl_nanostring_full_de.tsv"), sep="\t", index=False)

print("\n" + "=" * 70)
print("STEP 8: SUMMARY — Evidence Chain for mTOR Inhibitor Therapy")
print("=" * 70)

print("""
EVIDENCE LAYER              | FINDING                              | SUPPORTS mTOR?
----------------------------+--------------------------------------+---------------
1. DepMap CRISPR (pan-cancer)| TSC1 p=0.031, TSC2 p=0.011          | YES
2. Drug sensitivity          | AKT inhibitor GSK2110183 p=0.006    | YES
3. miRNA (GSE62367, IO-MEPL) | miR-21,130b,217 UP → repress PTEN   | YES
4. mRNA (GSE173763, IO-MEPL) | [see above]                         | [see above]
5. Published (Rauch 2019)    | pS6K/p4EBP1 elevated in DICER1 mut  | YES
""")

print("Results saved to:")
print(f"  {RESULTS}/mepl_nanostring_targets.tsv")
print(f"  {RESULTS}/mepl_nanostring_full_de.tsv")
print("=" * 70)
