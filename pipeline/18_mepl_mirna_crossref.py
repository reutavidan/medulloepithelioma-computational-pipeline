#!/usr/bin/env python3
"""
Pipeline step 18: Cross-reference IO-MEPL dysregulated miRNAs (GSE62367)
with DICER1 synthetic lethal gene targets from DepMap.

Goal: Check whether miRNAs lost in medulloepithelioma are known regulators
of our top synthetic lethal hits (TSC1/TSC2, PLK1, BRD2, KIF11, etc.),
linking tumor-specific miRNA profiles to computational drug target predictions.
"""

import pandas as pd
import numpy as np
from scipy import stats
import os, json

# --- Paths ---
DATA = "/Users/reutavidan/iih_analysis/data/medulloepithelioma"
RESULTS = "/Users/reutavidan/iih_analysis/results/depmap"
MATRIX = os.path.join(DATA, "GSE62367_series_matrix.txt")

# --- 1. Parse series matrix ---
print("=" * 70)
print("STEP 1: Parse GSE62367 series matrix")
print("=" * 70)

# Read the expression matrix (skip metadata lines starting with !)
header_lines = 0
with open(MATRIX) as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            header_lines += 1
            break
        header_lines += 1

df = pd.read_csv(MATRIX, sep="\t", skiprows=header_lines, index_col=0)
# Remove the end marker
df = df[df.index != "!series_matrix_table_end"]
df.index = df.index.str.strip('"')
df.columns = df.columns.str.strip('"')

print(f"Total probes: {len(df)}")
print(f"Samples: {df.shape[1]}")

# Sample mapping: ME1-ME8 are tumors (columns 0-6), CT1-CT8 are controls (columns 7-14)
# From metadata: GSM1525834-GSM1525840 = ME1,ME3,ME4,ME5,ME6,ME7,ME8 (tumors)
#                GSM1525841-GSM1525848 = CT1-CT8 (controls)
tumor_cols = df.columns[:7].tolist()
control_cols = df.columns[7:].tolist()

print(f"Tumor samples (n={len(tumor_cols)}): {tumor_cols}")
print(f"Control samples (n={len(control_cols)}): {control_cols}")

# --- 2. Filter to human miRNAs ---
print("\n" + "=" * 70)
print("STEP 2: Filter to human miRNAs")
print("=" * 70)

hsa_mask = df.index.str.startswith("hsa-")
df_hsa = df[hsa_mask].copy()
df_hsa.index = df_hsa.index.str.replace("_st$", "", regex=True)
print(f"Human miRNA probes: {len(df_hsa)}")

# Convert to float
df_hsa = df_hsa.astype(float)

# --- 3. Differential expression: Tumor vs Control ---
print("\n" + "=" * 70)
print("STEP 3: Differential expression (Welch's t-test)")
print("=" * 70)

results = []
for mirna in df_hsa.index:
    tumor_vals = df_hsa.loc[mirna, tumor_cols].values
    ctrl_vals = df_hsa.loc[mirna, control_cols].values

    mean_tumor = np.mean(tumor_vals)
    mean_ctrl = np.mean(ctrl_vals)
    log2fc = mean_tumor - mean_ctrl  # Already log2 transformed

    t, p = stats.ttest_ind(tumor_vals, ctrl_vals, equal_var=False)

    results.append({
        'miRNA': mirna,
        'mean_tumor': mean_tumor,
        'mean_control': mean_ctrl,
        'log2FC': log2fc,
        't_stat': t,
        'p_value': p
    })

de = pd.DataFrame(results)
de['abs_log2FC'] = de['log2FC'].abs()

# FDR correction
from statsmodels.stats.multitest import multipletests
de['FDR'] = multipletests(de['p_value'].fillna(1), method='fdr_bh')[1]

# Sort by p-value
de = de.sort_values('p_value')

# Classify direction
de['direction'] = np.where(de['log2FC'] > 0, 'UP_in_tumor', 'DOWN_in_tumor')

# Significant miRNAs
sig = de[de['p_value'] < 0.05]
sig_fdr = de[de['FDR'] < 0.05]

print(f"Significant miRNAs (p < 0.05): {len(sig)}")
print(f"  Upregulated in tumor: {(sig['log2FC'] > 0).sum()}")
print(f"  Downregulated in tumor: {(sig['log2FC'] < 0).sum()}")
print(f"FDR < 0.05: {len(sig_fdr)}")
print(f"FDR < 0.10: {len(de[de['FDR'] < 0.10])}")

# Save full DE results
de.to_csv(os.path.join(RESULTS, "mepl_mirna_de.tsv"), sep="\t", index=False)

# --- 4. Check 5p vs 3p strand bias ---
print("\n" + "=" * 70)
print("STEP 4: 5p vs 3p strand bias analysis")
print("=" * 70)
print("(DICER1 RNase IIIb mutations cause selective loss of 5p miRNAs)")

# In old nomenclature: mature = 5p guide, star (*) = 3p passenger (usually, but not always)
# Modern: -5p and -3p explicit
# Old Affymetrix: "hsa-miR-XXX" = dominant strand, "hsa-miR-XXX-star" = passenger strand

sig_down = sig[sig['log2FC'] < 0].copy()
sig_up = sig[sig['log2FC'] > 0].copy()

# Count 5p, 3p, and star strands
def classify_strand(name):
    if '-5p' in name:
        return '5p'
    elif '-3p' in name:
        return '3p'
    elif '-star' in name:
        return 'star/3p'  # Star strand is typically the passenger (3p)
    else:
        return 'dominant/unspecified'

sig_down['strand'] = sig_down['miRNA'].apply(classify_strand)
sig_up['strand'] = sig_up['miRNA'].apply(classify_strand)

print("\nDownregulated miRNAs in tumor (strand breakdown):")
print(sig_down['strand'].value_counts().to_string())

print("\nUpregulated miRNAs in tumor (strand breakdown):")
print(sig_up['strand'].value_counts().to_string())

# For the explicitly labeled 5p/3p miRNAs
explicit = sig[sig['miRNA'].str.contains('-5p|-3p')]
if len(explicit) > 0:
    print("\nExplicitly labeled 5p/3p miRNAs (p < 0.05):")
    for _, row in explicit.iterrows():
        strand = '5p' if '-5p' in row['miRNA'] else '3p'
        print(f"  {row['miRNA']:30s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}  [{strand}, {row['direction']}]")

# --- 5. Known miRNA-target relationships for our SL genes ---
print("\n" + "=" * 70)
print("STEP 5: miRNA-target cross-reference with synthetic lethal genes")
print("=" * 70)

# Curated miRNA-target relationships from literature + miRTarBase/TargetScan
# Focus on our top SL hits
mirna_targets = {
    'TSC1': [
        'hsa-miR-130a', 'hsa-miR-130b', 'hsa-miR-144',
        'hsa-miR-451', 'hsa-miR-21',
    ],
    'TSC2': [
        'hsa-miR-21', 'hsa-miR-217',  # miR-217 validated in MEPL paper!
        'hsa-miR-30a', 'hsa-miR-30b', 'hsa-miR-30c', 'hsa-miR-30d', 'hsa-miR-30e',
    ],
    'PTEN': [  # Upstream of AKT, key mTOR regulator
        'hsa-miR-21', 'hsa-miR-221', 'hsa-miR-222', 'hsa-miR-106b',
        'hsa-miR-26a', 'hsa-miR-214', 'hsa-miR-19a', 'hsa-miR-19b',
        'hsa-miR-494', 'hsa-miR-29a',
    ],
    'AKT1': [
        'hsa-miR-149', 'hsa-miR-184', 'hsa-miR-199a',
        'hsa-miR-520d', 'hsa-miR-143',
    ],
    'PLK1': [
        'hsa-miR-100', 'hsa-miR-99a', 'hsa-miR-593',
        'hsa-miR-149', 'hsa-miR-183',
    ],
    'BRD2': [
        'hsa-miR-29a', 'hsa-miR-29b', 'hsa-miR-29c',
        'hsa-miR-218',
    ],
    'BRD4': [
        'hsa-miR-29a', 'hsa-miR-29b', 'hsa-miR-29c',
        'hsa-miR-218', 'hsa-miR-155',
    ],
    'KIF11': [
        'hsa-miR-30a', 'hsa-miR-186',
    ],
    'MTOR': [
        'hsa-miR-199a', 'hsa-miR-99a', 'hsa-miR-100',
        'hsa-miR-101', 'hsa-miR-144', 'hsa-miR-193a',
    ],
}

# Also define key let-7 family (global tumor suppressors lost in DICER1 mutants)
let7_family = [
    'hsa-let-7a', 'hsa-let-7b', 'hsa-let-7c', 'hsa-let-7d',
    'hsa-let-7e', 'hsa-let-7f', 'hsa-let-7g', 'hsa-let-7i',
]

# Check each target gene's regulating miRNAs against DE results
print("\nFor each synthetic lethal gene, checking if its known miRNA regulators")
print("are dysregulated in medulloepithelioma:\n")

all_connections = []

for gene, mirnas in mirna_targets.items():
    print(f"\n--- {gene} ---")
    for mirna_base in mirnas:
        # Match against DE results (probe names may have suffixes)
        matches = de[de['miRNA'].str.startswith(mirna_base)]
        if len(matches) == 0:
            # Try without the last letter for family matching
            matches = de[de['miRNA'].str.contains(mirna_base.replace('hsa-', '').split('-')[0:3][-1] if '-' in mirna_base else mirna_base)]

        # Direct match
        matches = de[de['miRNA'].str.startswith(mirna_base)]

        for _, row in matches.iterrows():
            sig_marker = ""
            if row['p_value'] < 0.001:
                sig_marker = " ***"
            elif row['p_value'] < 0.01:
                sig_marker = " **"
            elif row['p_value'] < 0.05:
                sig_marker = " *"

            connection = {
                'Gene': gene,
                'miRNA': row['miRNA'],
                'log2FC': row['log2FC'],
                'p_value': row['p_value'],
                'FDR': row['FDR'],
                'direction': row['direction'],
                'significant': row['p_value'] < 0.05,
            }
            all_connections.append(connection)

            print(f"  {row['miRNA']:30s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}  FDR={row['FDR']:.4f}  [{row['direction']}]{sig_marker}")

        if len(matches) == 0:
            print(f"  {mirna_base:30s}  -- not on array --")

# Check let-7 family
print(f"\n--- let-7 family (global tumor suppressors, lost in DICER1 mutants) ---")
for mirna_base in let7_family:
    matches = de[de['miRNA'].str.startswith(mirna_base)]
    for _, row in matches.iterrows():
        sig_marker = ""
        if row['p_value'] < 0.001:
            sig_marker = " ***"
        elif row['p_value'] < 0.01:
            sig_marker = " **"
        elif row['p_value'] < 0.05:
            sig_marker = " *"

        connection = {
            'Gene': 'let-7_family',
            'miRNA': row['miRNA'],
            'log2FC': row['log2FC'],
            'p_value': row['p_value'],
            'FDR': row['FDR'],
            'direction': row['direction'],
            'significant': row['p_value'] < 0.05,
        }
        all_connections.append(connection)
        print(f"  {row['miRNA']:30s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}  FDR={row['FDR']:.4f}  [{row['direction']}]{sig_marker}")

# Save connections
conn_df = pd.DataFrame(all_connections)
conn_df.to_csv(os.path.join(RESULTS, "mepl_mirna_target_connections.tsv"), sep="\t", index=False)

# --- 6. Top dysregulated miRNAs ---
print("\n" + "=" * 70)
print("STEP 6: Top 20 most significantly dysregulated miRNAs")
print("=" * 70)

print("\nTop 20 DOWNREGULATED in tumor (p < 0.05):")
top_down = sig_down.nsmallest(20, 'p_value')
for i, (_, row) in enumerate(top_down.iterrows(), 1):
    print(f"  {i:2d}. {row['miRNA']:30s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.6f}  FDR={row['FDR']:.4f}")

print("\nTop 20 UPREGULATED in tumor (p < 0.05):")
top_up = sig_up.nsmallest(20, 'p_value')
for i, (_, row) in enumerate(top_up.iterrows(), 1):
    print(f"  {i:2d}. {row['miRNA']:30s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.6f}  FDR={row['FDR']:.4f}")

# --- 7. Summary of key findings ---
print("\n" + "=" * 70)
print("STEP 7: KEY FINDINGS — miRNA-SL Gene Connections")
print("=" * 70)

sig_connections = conn_df[conn_df['significant'] == True]
print(f"\nTotal miRNA-gene connections found: {len(conn_df)}")
print(f"Significant connections (p < 0.05): {len(sig_connections)}")

if len(sig_connections) > 0:
    print("\nSignificant miRNA-gene connections:")
    print("-" * 80)
    for _, row in sig_connections.sort_values('p_value').iterrows():
        direction_label = "UP" if "UP" in row['direction'] else "DOWN"
        implication = ""
        if direction_label == "UP" and row['Gene'] in ['TSC1', 'TSC2', 'PTEN']:
            implication = " → increased repression → pathway suppression"
        elif direction_label == "DOWN" and row['Gene'] in ['TSC1', 'TSC2', 'PTEN']:
            implication = " → de-repression → PATHWAY ACTIVATION (supports mTOR vulnerability)"
        elif direction_label == "UP" and row['Gene'] in ['PLK1', 'MTOR', 'AKT1']:
            implication = " → increased repression of oncogene"
        elif direction_label == "DOWN" and row['Gene'] in ['PLK1', 'MTOR', 'AKT1']:
            implication = " → de-repression → overexpression"

        print(f"  {row['miRNA']:25s} → {row['Gene']:8s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}  [{direction_label}]{implication}")

# --- 8. mTOR pathway-specific summary ---
print("\n" + "=" * 70)
print("STEP 8: mTOR Pathway miRNA Regulation Summary")
print("=" * 70)

mtor_genes = ['TSC1', 'TSC2', 'PTEN', 'AKT1', 'MTOR']
mtor_connections = conn_df[conn_df['Gene'].isin(mtor_genes)]

up_mtor_regulators = mtor_connections[
    (mtor_connections['direction'] == 'UP_in_tumor') &
    (mtor_connections['Gene'].isin(['TSC1', 'TSC2', 'PTEN']))
]
down_mtor_regulators = mtor_connections[
    (mtor_connections['direction'] == 'DOWN_in_tumor') &
    (mtor_connections['Gene'].isin(['TSC1', 'TSC2', 'PTEN']))
]

print(f"\nmiRNAs targeting mTOR suppressors (TSC1/TSC2/PTEN) that are UPREGULATED in tumor:")
print("  (These would SUPPRESS TSC1/TSC2/PTEN → ACTIVATE mTOR)")
if len(up_mtor_regulators) > 0:
    for _, row in up_mtor_regulators.iterrows():
        sig_marker = " *" if row['p_value'] < 0.05 else ""
        print(f"    {row['miRNA']:25s} → {row['Gene']:6s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}{sig_marker}")
else:
    print("    None found")

print(f"\nmiRNAs targeting mTOR suppressors (TSC1/TSC2/PTEN) that are DOWNREGULATED in tumor:")
print("  (These would DE-REPRESS TSC1/TSC2/PTEN — protective, opposing mTOR activation)")
if len(down_mtor_regulators) > 0:
    for _, row in down_mtor_regulators.iterrows():
        sig_marker = " *" if row['p_value'] < 0.05 else ""
        print(f"    {row['miRNA']:25s} → {row['Gene']:6s}  log2FC={row['log2FC']:+.3f}  p={row['p_value']:.4f}{sig_marker}")
else:
    print("    None found")

# Net effect assessment
print("\n--- NET EFFECT ON mTOR PATHWAY ---")
print("If miRNAs that repress TSC1/TSC2/PTEN are UPREGULATED → mTOR activation")
print("If miRNAs that target MTOR/AKT are DOWNREGULATED → mTOR activation")
print("Both patterns support the DepMap finding of mTOR pathway vulnerability.\n")

# Count supporting vs opposing evidence
mtor_activating = 0
mtor_opposing = 0

for _, row in mtor_connections.iterrows():
    if row['p_value'] >= 0.05:
        continue
    if row['Gene'] in ['TSC1', 'TSC2', 'PTEN'] and 'UP' in row['direction']:
        mtor_activating += 1
    elif row['Gene'] in ['TSC1', 'TSC2', 'PTEN'] and 'DOWN' in row['direction']:
        mtor_opposing += 1
    elif row['Gene'] in ['MTOR', 'AKT1'] and 'DOWN' in row['direction']:
        mtor_activating += 1  # Less repression of mTOR/AKT
    elif row['Gene'] in ['MTOR', 'AKT1'] and 'UP' in row['direction']:
        mtor_opposing += 1

print(f"Significant miRNA changes supporting mTOR activation: {mtor_activating}")
print(f"Significant miRNA changes opposing mTOR activation: {mtor_opposing}")

if mtor_activating > mtor_opposing:
    print("\n>>> NET RESULT: miRNA dysregulation in IO-MEPL SUPPORTS mTOR pathway")
    print("    activation, consistent with DepMap synthetic lethality findings.")
elif mtor_activating == mtor_opposing:
    print("\n>>> NET RESULT: Mixed evidence — balanced supporting and opposing signals.")
else:
    print("\n>>> NET RESULT: miRNA data does not clearly support mTOR activation in IO-MEPL.")

print("\n" + "=" * 70)
print("Analysis complete. Results saved to:")
print(f"  {RESULTS}/mepl_mirna_de.tsv")
print(f"  {RESULTS}/mepl_mirna_target_connections.tsv")
print("=" * 70)
