# Computational Drug Target Discovery in DICER1-Mutant Intraocular Medulloepithelioma

**Reut Avidan, MD** | Technion - Israel Institute of Technology

## Overview

Intraocular medulloepithelioma (IO-MEPL) is a rare pediatric eye tumor driven by biallelic *DICER1* mutations with no targeted therapies. This project presents an integrative computational pipeline that identifies druggable vulnerabilities by combining:

- **Genome-wide CRISPR dependency screening** (DepMap 25Q3; 1,181 cell lines, 18,435 genes)
- **High-throughput drug sensitivity profiling** (PRISM 1,592 compounds; GDSC 397 compounds)
- **Tumor miRNA reanalysis** (GSE62367 -- 7 IO-MEPL vs. 8 controls)
- **Tumor mRNA reanalysis** (GSE173763 -- NanoString PanCancer Pathways)
- **Systematic co-mutation deconfounding** to distinguish DICER1-intrinsic from artifact signals

## Key Findings

| Finding | Detail |
|---|---|
| **AKT inhibitors debunked** | Afuresertib (top unadjusted hit, p=0.006) was entirely driven by co-occurring PIK3CA/PTEN mutations. After multivariate correction: DICER1 p=0.446 |
| **TSC1/TSC2 dependency confirmed** | Selective CRISPR essentiality survives deconfounding (TSC2 p=0.016, TSC1 p=0.045) |
| **HDAC inhibitors validated** | SAM-315 (p=0.001) and SBHA (p=0.009) remain DICER1-specific after correction |
| **miRNA mechanism identified** | miR-217/216 cluster upregulation (miR-217 log2FC=+7.4) represses TSC1/TSC2, explaining mTOR hyperactivation |
| **Co-mutation prevalence** | 81% of DICER1-mutant lines carry PI3K/AKT/mTOR co-mutations -- a critical confounder for all prior studies |

## Figures

<p align="center">
<img src="results/depmap/figure1_volcano.png" width="600">
<br><em>Figure 1. Volcano plot of differential CRISPR dependencies in DICER1-mutant vs. wildtype cell lines</em>
</p>

<p align="center">
<img src="results/depmap/figure_deconfounding.png" width="600">
<br><em>Figure 2. Co-mutation deconfounding reveals AKT inhibitor sensitivity is a PIK3CA/PTEN artifact</em>
</p>

<p align="center">
<img src="results/depmap/figure_mirna_mechanism.png" width="600">
<br><em>Figure 3. miR-217/216-driven TSC1/TSC2 repression as the mechanistic basis for mTOR dependency</em>
</p>

<p align="center">
<img src="results/depmap/figure_mutation_landscape.png" width="600">
<br><em>Figure 4. Co-mutation landscape of DICER1-mutant cell lines across oncogenic pathways</em>
</p>

## Repository Structure

```
pipeline/               # Analysis scripts (Python)
  16_depmap_dicer1.py         # Initial CRISPR dependency screen
  17_depmap_dicer1_advanced.py # Lineage-corrected analysis
  18_mepl_mirna_crossref.py   # miRNA differential expression (GSE62367)
  19_mepl_nanostring_crossref.py # mRNA expression (GSE173763)
  20_volcano_plot.py          # Volcano plot generation
  21_manuscript_figures.py    # Publication figures
  22_deconfound_comutations.py # Co-mutation deconfounding framework
  23_deconfounding_figures.py # Deconfounding visualizations
  24_mutation_dimreduction.py # PCA/UMAP of mutation landscape
  25_developmental_arrest_crossref.py # Developmental gene analysis
  26_mirna_mechanism.py       # miRNA-target mechanism analysis

results/depmap/         # Analysis outputs
  manuscript.md               # Full manuscript draft
  dicer1_report.md            # Detailed analysis report
  figure*.png/pdf             # Publication-ready figures
  *.tsv                       # Tabular results
```

## Methods Summary

All analyses use lineage-corrected OLS regression to account for tissue-of-origin confounding. The co-mutation deconfounding framework applies three complementary strategies: (1) stratified analysis restricting to 16 "clean" DICER1 lines without PI3K/AKT/mTOR co-mutations, (2) multivariate regression controlling for PIK3CA and PTEN status, and (3) mutation landscape visualization via PCA/UMAP.

## Data Sources

- [DepMap 25Q3](https://depmap.org/portal/) -- CRISPR gene effect scores & mutation calls
- [PRISM Repurposing](https://depmap.org/repurposing/) -- Drug sensitivity (Broad Institute)
- [GDSC](https://www.cancerrxgene.org/) -- Drug sensitivity (Sanger Institute)
- [GSE62367](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62367) -- IO-MEPL miRNA expression
- [GSE173763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173763) -- IO-MEPL mRNA expression (NanoString)

## Requirements

Python 3.11+ with NumPy, SciPy, pandas, statsmodels, matplotlib, seaborn, scikit-learn.

## License

This project is for academic research purposes.
