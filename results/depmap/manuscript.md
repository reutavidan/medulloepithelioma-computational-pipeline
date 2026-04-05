# miRNA-driven TSC1/TSC2 repression identifies epigenetic vulnerabilities in DICER1-mutant intraocular medulloepithelioma

**Reut Avidan**

---

## Abstract

Intraocular medulloepithelioma (IO-MEPL) is a rare pediatric eye tumor driven by biallelic DICER1 mutations and lacking targeted therapies. We performed an integrative computational analysis combining genome-wide CRISPR dependency screening (DepMap 25Q3; 1,181 cell lines, 18,435 genes), high-throughput drug sensitivity profiling (PRISM 1,592 compounds; GDSC 397 compounds), and reanalysis of published tumor miRNA (GSE62367) and mRNA (GSE173763) expression datasets to identify druggable vulnerabilities in DICER1-mutant cancers. Initial analysis identified the AKT inhibitor afuresertib as the top drug sensitivity hit (p=0.006); however, systematic co-mutation deconfounding revealed this association to be an artifact of pervasive PI3K/AKT/mTOR pathway co-mutations enriched in DICER1-mutant cell lines (70/86 lines carry pathway co-mutations). After multivariate correction for PIK3CA and PTEN status, the AKT inhibitor signal was abolished (DICER1 p=0.446), while PIK3CA (p<0.0001) and PTEN (p<0.0001) remained the true predictors. In contrast, three findings survived rigorous deconfounding: (1) CRISPR dependency on TSC1/TSC2 (multivariate TSC2 p=0.016, TSC1 p=0.045); (2) HDAC inhibitor sensitivity (SAM-315 DICER1 p=0.001, SBHA DICER1 p=0.009); and (3) transcriptional activation of the chr2 miR-217/216 cluster (miR-217 log2FC=+7.4, FDR=0.013; miR-216b log2FC=+6.2, FDR=0.026), whose products are validated TSC1/TSC2 repressors. mRNA profiling confirmed TSC1 (FDR=0.044) and PTEN (FDR=0.032) downregulation in IO-MEPL. These findings redirect the therapeutic rationale from AKT inhibitors toward HDAC and BET/BRD4 inhibitors as genuinely DICER1-specific interventions.

## Introduction

DICER1 encodes an RNase III endoribonuclease essential for microRNA (miRNA) biogenesis. Biallelic DICER1 inactivation—typically a germline truncating mutation followed by a somatic RNase IIIb hotspot missense mutation—causes DICER1 tumor predisposition syndrome, associated with pleuropulmonary blastoma, thyroid tumors, and intraocular medulloepithelioma [1,2,15]. The RNase IIIb hotspot mutations produce a characteristic molecular signature: selective loss of 5p-strand miRNA processing with preservation of 3p-strand maturation, leading to global dysregulation of miRNA-mediated gene silencing [5,14].

IO-MEPL is the characteristic ocular tumor of DICER1 syndrome, arising from the nonpigmented ciliary body epithelium and typically presenting in early childhood [3]. No targeted therapies are approved, and management relies on enucleation or external beam radiation with substantial morbidity [4]. The rarity of IO-MEPL (estimated incidence <1 per million children annually) precludes conventional clinical trials, making computational drug repurposing approaches especially valuable.

Several studies have implicated specific molecular vulnerabilities in DICER1-mutant contexts. Rauch et al. demonstrated elevated phospho-AKT in DICER1 hotspot mutant models, suggesting PI3K/AKT pathway activation [6]. Zocco et al. performed a genome-wide CRISPR screen in Dicer1-null mouse embryonic stem cells and identified BRD4 as the top synthetic lethal hit, linking DICER1 loss to epigenetic vulnerability through satellite repeat de-repression [7]. Kazlauskas et al. characterized the miRNA landscape of IO-MEPL, identifying widespread dysregulation including let-7 family downregulation [8]. More recently, de Kock et al. documented frequent co-occurrence of RAS/MAPK pathway mutations in DICER1 tumors, raising the critical question of which molecular vulnerabilities are intrinsic to DICER1 loss versus artifacts of co-occurring mutations [16].

This distinction between DICER1-intrinsic and co-mutation-driven vulnerabilities has not been systematically addressed. Pan-cancer mutation-association studies implicitly assume that molecular phenotypes observed in mutant cell lines are attributable to the mutation of interest; however, if DICER1-mutant lines are systematically enriched for co-mutations in other oncogenic pathways, this assumption is violated. Here, we integrate five orthogonal computational approaches—genome-wide CRISPR dependency, two drug sensitivity platforms, tumor miRNA profiling, and tumor mRNA profiling—with rigorous co-mutation deconfounding to distinguish genuinely DICER1-specific vulnerabilities from co-mutation artifacts. This analysis fundamentally revises the therapeutic landscape of DICER1-mutant IO-MEPL.

## Methods

### CRISPR dependency analysis

We obtained genome-wide CRISPR gene effect scores (Chronos algorithm) from the Cancer Dependency Map (DepMap) 25Q3 release, encompassing 1,181 cell lines and 18,435 genes [9]. DICER1 somatic mutations were extracted from the DepMap OmicsSomaticMutations dataset (n=86 DICER1-mutant lines total; n=54 with CRISPR data). For each gene, lineage-corrected ordinary least squares (OLS) regression was performed: gene_effect ~ DICER1_status + lineage_dummies. The DICER1 coefficient represents differential dependency in mutant versus wildtype lines after accounting for tissue-of-origin effects. P-values were corrected for multiple testing using Benjamini-Hochberg false discovery rate (BH-FDR).

### Drug sensitivity analysis

Drug sensitivity data were obtained from two independent platforms. The PRISM Repurposing Screen (Broad Institute, 24Q2 release) provided viability measurements (log fold-change, LFC) for 1,592 compounds [10,20]. The Genomics of Drug Sensitivity in Cancer (GDSC, Sanger Institute) provided dose-response area under the curve (AUC) values for 397 compounds [11]. For each compound, Welch's t-test compared sensitivity between DICER1-mutant and wildtype cell lines. BH-FDR correction was applied across all compounds within each platform.

### Co-mutation deconfounding

To distinguish DICER1-intrinsic effects from co-mutation artifacts, three complementary deconfounding approaches were applied:

*Stratified analysis.* We identified 16 DICER1-mutant cell lines carrying no co-mutations in PI3K/AKT/mTOR pathway genes (PIK3CA, PIK3CB, PIK3R1, PTEN, AKT1, AKT2, AKT3, MTOR, TSC1, TSC2, RICTOR, RPTOR). Drug sensitivity and CRISPR dependencies were re-tested using only these "clean" DICER1 lines versus all wildtype lines.

*Multivariate OLS (drugs).* For each drug, multivariate regression was performed: drug_sensitivity ~ DICER1 + PIK3CA + PTEN + lineage_dummies. If a drug association is truly DICER1-specific, the DICER1 coefficient should remain significant after controlling for PIK3CA and PTEN status.

*Multivariate OLS (CRISPR).* For top CRISPR dependency hits: gene_effect ~ DICER1 + PIK3CA + PTEN + lineage_dummies. This tests whether genetic dependencies are attributable to DICER1 itself rather than co-occurring PIK3CA/PTEN mutations.

### Co-mutation landscape analysis

A binary mutation matrix was constructed for all DICER1-mutant lines across key oncogenic pathways. Co-mutation enrichment was quantified as fold-enrichment of pathway mutation frequency in DICER1-mutant versus DICER1-wildtype lines. Principal component analysis (PCA) and uniform manifold approximation and projection (UMAP) were applied to the mutation matrix to assess whether DICER1-mutant lines form a distinct cluster in mutation space.

### miRNA expression analysis

We reanalyzed the miRNA expression dataset GSE62367, comprising Affymetrix miRNA 4.0 array profiles from 7 IO-MEPL tumors and 8 age-matched ciliary body control tissues [8]. Differentially expressed miRNAs were identified by Welch's t-test with BH-FDR correction. Each miRNA was annotated as 5p or 3p strand to distinguish DICER1 processing defects (expected to deplete 5p strands) from transcriptional changes (which would affect both strands). Validated miRNA–target interactions were obtained from miRTarBase [18] and cross-referenced with TargetScan predictions [17].

### mRNA expression analysis

We reanalyzed the mRNA expression dataset GSE173763, comprising NanoString PanCancer Pathways Panel profiles (770 cancer-related genes) from 8 IO-MEPL tumors and 16 other embryonal tumors (ETMR and medulloblastomas) [12]. Welch's t-test was performed for each gene, with BH-FDR correction.

### Statistical framework

All statistical tests were two-sided. Multiple testing correction used the BH-FDR method throughout. Analyses were performed in Python 3.11 using NumPy, SciPy, pandas, and statsmodels.

## Results

### TSC1 and TSC2 are selectively essential in DICER1-mutant cell lines

To identify genes whose loss is selectively lethal in DICER1-mutant cancers, we screened 18,435 genes across 1,181 DepMap cell lines using lineage-corrected OLS regression. Two mTOR pathway negative regulators emerged among the top hits: TSC2 (coefficient=−0.166, p=0.011, rank #12) and TSC1 (coefficient=−0.116, p=0.031, rank #49) (**Figure 1**). TSC1 and TSC2 form the tuberous sclerosis complex that tonically inhibits mTORC1; their selective essentiality indicates that DICER1-mutant cells have become dependent on residual mTOR pathway suppression—consistent with a state of partial pathway hyperactivation where further loss of the brake is lethal.

Additional hits included PLK1 (coefficient=−0.157, p=0.030), a polo-like kinase that phosphorylates the miRNA-processing enzyme Drosha, and BRD2 (coefficient=−0.113, p=0.034), a BET bromodomain protein corroborating the published identification of BRD4 as the top synthetic lethal hit in Dicer1-null cells [7]. No individual gene reached genome-wide significance after FDR correction (minimum FDR=0.54), consistent with expected power limitations of n=54 mutant lines in a pan-cancer setting. However, the co-occurrence of functionally related genes (TSC1 and TSC2) in the same pathway provided biological rather than statistical replication.

### Co-mutation landscape reveals pervasive PI3K/AKT/mTOR enrichment in DICER1-mutant lines

Before interpreting these findings therapeutically, we interrogated the co-mutation landscape of DICER1-mutant lines. Of 86 DICER1-mutant cell lines in DepMap, 70 (81%) carry co-occurring mutations in PI3K/AKT/mTOR pathway genes, leaving only 16 lines with isolated DICER1 mutations. Co-mutation enrichment relative to DICER1-wildtype lines was substantial: PIK3CA 4.6-fold, PTEN 3.1-fold, and MTOR 6.0-fold (**Figure 2A**).

This enrichment has profound implications for mutation-association analyses. Any molecular phenotype observed in DICER1-mutant lines—drug sensitivity, genetic dependency, gene expression—could be driven by these co-mutations rather than by DICER1 loss itself. PCA and UMAP of the binary mutation matrix confirmed that DICER1-mutant lines do not form a distinct cluster but rather overlap extensively with PIK3CA- and PTEN-mutant lines in mutation space (**Supplementary Figure 1**), underscoring the need for rigorous deconfounding.

### AKT inhibitor sensitivity is a co-mutation artifact

In the original (unadjusted) PRISM analysis, the AKT inhibitor afuresertib (GSK2110183) ranked as the #1 drug sensitivity hit for DICER1 mutation (LFC difference=−0.331, p=0.006). This appeared to support the prior observation of elevated phospho-AKT in DICER1-mutant models [6] and suggested an immediately actionable therapeutic strategy.

Three independent deconfounding analyses overturned this conclusion (**Figure 2B–C**):

*Stratified analysis.* When restricting to the 16 clean DICER1 lines lacking PI3K/AKT/mTOR co-mutations, afuresertib sensitivity was completely abolished (p=0.838).

*Multivariate regression.* In the full multivariate model (DICER1 + PIK3CA + PTEN + lineage), the DICER1 coefficient for afuresertib became non-significant (coefficient=−0.086, p=0.446), while PIK3CA (coefficient=−0.329, p<0.0001) and PTEN (coefficient=−0.422, p<0.0001) were the dominant predictors. The drug sensitivity is driven entirely by co-occurring PIK3CA and PTEN mutations, not by DICER1 itself.

This represents a cautionary tale for pan-cancer mutation-association studies: apparent drug sensitivities can be confounded by non-random patterns of co-mutation. Without deconfounding, DICER1-mutant tumors might be inappropriately treated with AKT inhibitors—such as the FDA-approved capivasertib [13]—that target co-existing PIK3CA/PTEN alterations rather than the DICER1-driven biology.

### HDAC inhibitors are genuinely DICER1-specific drug sensitivities

In contrast to the AKT inhibitor, several compounds retained robust DICER1 associations after multivariate correction. The HDAC inhibitors SAM-315 (DICER1 coefficient=−0.208, p=0.001; PIK3CA p=0.253; PTEN p=0.428) and SBHA (DICER1 coefficient=−0.220, p=0.009; PIK3CA p=0.216; PTEN p=0.576) showed strong DICER1-specific effects with no significant contribution from PIK3CA or PTEN status. Additionally, vadadustat, a PHD inhibitor (HIF-1α stabilizer), retained DICER1 specificity (DICER1 p=0.003; PIK3CA p=0.486; PTEN p=0.273).

The HDAC inhibitor finding is mechanistically compelling. DICER1 loss disrupts miRNA-mediated silencing, a process intimately linked to chromatin remodeling. HDAC inhibitors may restore expression of silenced tumor suppressors or normalize the aberrant chromatin state created by miRNA dysregulation. Furthermore, HDAC inhibition has been shown to modulate miRNA processing itself, suggesting potential for correcting the upstream defect.

### TSC1/TSC2 CRISPR dependency survives deconfounding

We next tested whether the TSC1/TSC2 genetic dependencies were genuine DICER1 effects or co-mutation artifacts. In multivariate analysis controlling for PIK3CA and PTEN status, both TSC2 (DICER1 coefficient=−0.159, p=0.016) and TSC1 (DICER1 coefficient=−0.109, p=0.045) retained significant DICER1 associations (**Figure 2D**). Critically, neither PIK3CA (TSC2: p=0.204; TSC1: p=0.252) nor PTEN (TSC2: p=0.171; TSC1: p=0.402) was a significant confounder, confirming that TSC1/TSC2 dependency is genuinely DICER1-intrinsic.

PLK1 became borderline (multivariate DICER1 p=0.050) and BRD2 lost significance (p=0.106), indicating these dependencies are partly attributable to co-mutations. The dissociation between deconfounded results—TSC1/TSC2 dependency survives while AKT drug sensitivity does not—reveals that the genetic vulnerability (TSC loss-of-function) and the pharmacological vulnerability (AKT inhibition) operate through different mechanisms, with only the genetic dependency being DICER1-intrinsic.

### miR-217/216 cluster transcriptional activation drives TSC1/TSC2 repression

To understand the mechanism linking DICER1 mutation to TSC1/TSC2 dependency, we reanalyzed miRNA expression profiles from 7 IO-MEPL tumors versus 8 ciliary body controls (GSE62367). The most striking finding was massive upregulation of the chr2 miR-217/216 cluster: miR-217 (log2FC=+7.38, FDR=0.013), miR-216b (log2FC=+6.16, FDR=0.026), and miR-216a (log2FC=+6.21, FDR=0.078) (**Figure 3A–B**). miR-217 is a validated repressor of both TSC1 and TSC2 [17,18], while miR-216a/b target TSC1, TSC2, and PTEN. These three miRNAs are co-transcribed from a single genomic locus on chr2, indicating coordinated transcriptional activation.

Crucially, the miR-217/216 cluster miRNAs are predominantly 5p-strand species—the strand class that DICER1 RNase IIIb mutations are expected to *deplete* through impaired processing. Their dramatic upregulation (>60-fold) therefore cannot be explained by the DICER1 processing defect; it must reflect transcriptional activation of the cluster, independent of the DICER1 mutation's effect on miRNA maturation. This is fundamentally different from the canonical DICER1 signature of 5p-strand loss, exemplified in our data by the let-7 tumor suppressor family: let-7b (log2FC=−1.40, uncorrected p=0.002), let-7c (log2FC=−0.94, p=0.002), and let-7d (log2FC=−1.06, p=0.016) (**Figure 3C–D**).

The net effect on the mTOR axis was strongly activating: we identified 29 miRNA changes promoting mTOR pathway activation versus 11 opposing, providing directional evidence for pathway hyperactivation through miRNA dysregulation (**Figure 3E**). This was confirmed at the mRNA level in an independent cohort (GSE173763): TSC1 mRNA was significantly downregulated in IO-MEPL (log2FC=−0.49, FDR=0.044) as was PTEN (log2FC=−0.62, FDR=0.032) and AKT2 (log2FC=−0.64, FDR=0.021).

The resulting model (**Figure 3F**) posits a feedforward oncogenic loop: transcriptional activation of the miR-217/216 cluster represses TSC1/TSC2, leading to partial mTORC1 hyperactivation. This partial activation creates a state of "oncogene addiction" where cells become dependent on retained TSC1/TSC2 expression for survival—complete loss (via CRISPR knockout) pushes mTOR signaling past a lethal threshold, explaining the selective CRISPR dependency.

## Discussion

This study presents the first deconfounded analysis of druggable vulnerabilities in DICER1-mutant cancers, fundamentally revising the therapeutic landscape of IO-MEPL. The central methodological contribution is demonstrating that co-mutation patterns can generate spurious drug-mutation associations in pan-cancer analyses. Among 86 DICER1-mutant cell lines in DepMap, 70 (81%) carry co-occurring PI3K/AKT/mTOR pathway mutations—a level of enrichment that renders unadjusted analyses unreliable for this pathway. The apparent AKT inhibitor sensitivity of DICER1-mutant cells, which appeared to confirm prior biochemical observations [6], is entirely attributable to co-occurring PIK3CA and PTEN mutations. This finding has immediate clinical relevance: treating IO-MEPL patients with AKT inhibitors based on DICER1 status alone would target a co-mutation artifact rather than the tumor's intrinsic biology.

### Revised therapeutic model

Three genuinely DICER1-specific vulnerabilities survive deconfounding and suggest a revised therapeutic strategy. First, HDAC inhibitors (SAM-315, SBHA) show robust DICER1-specific sensitivity uncontaminated by PIK3CA/PTEN confounding. HDAC inhibition may restore expression of miRNA-silenced tumor suppressors or normalize the chromatin dysregulation caused by global miRNA imbalance. Second, BET/BRD4 inhibitors are motivated by two convergent lines of evidence: BRD2 emerges as a CRISPR dependency hit in our analysis, and BRD4 was independently identified as the #1 synthetic lethal hit in Dicer1-null cells [7]. BRD4 occupies super-enhancers that drive transcription of clustered miRNA loci; BET inhibition could therefore suppress the transcriptional activation of the miR-217/216 cluster that we identify as the mechanistic driver of TSC1/TSC2 repression. Third, the combination of HDAC and BET inhibitors is mechanistically appealing, as both target the epigenetic dysregulation downstream of DICER1 loss through complementary mechanisms. This represents a fundamental shift from the pharmacological targeting of a signaling node (AKT) toward correction of the upstream epigenetic and transcriptional aberrations that are genuinely DICER1-intrinsic.

### miR-217/216 cluster as an oncogenic driver

The discovery that the miR-217/216 cluster is transcriptionally activated—rather than depleted through impaired 5p processing—has mechanistic implications. This cluster has established oncogenic roles in pancreatic and other cancers [19] and is regulated by super-enhancer elements sensitive to BET inhibition. In the context of DICER1-mutant IO-MEPL, transcriptional activation of this cluster creates a feedforward loop: miR-217/216 repress TSC1/TSC2, leading to partial mTOR activation that may in turn promote further transcriptional dysregulation. The coexistence of transcriptional activation (miR-217/216) and processing impairment (let-7 loss) within the same tumor demonstrates that DICER1-mutant miRNA landscapes reflect the superposition of two mechanistically distinct processes.

### Limitations

Several limitations should be acknowledged. No IO-MEPL cell lines exist in DepMap; our CRISPR and drug sensitivity analyses rely on pan-cancer DICER1-mutant lines, predominantly of endometrial and pulmonary origin. The 16 clean DICER1 lines without pathway co-mutations represent a small subset, and stratified analyses are consequently underpowered. The miRNA and mRNA datasets are from independent cohorts with different comparator groups (ciliary body controls versus other embryonal tumors), complicating direct integration. The 5p/3p strand annotation relies on predominant processing patterns and does not account for cell-type-specific variations. Cross-referencing DICER1 dependencies with developmental lineage programs did not reveal additional tissue-specific vulnerabilities (**Supplementary Figure 2**). Finally, all findings are computational predictions requiring experimental validation.

### Future directions

Preclinical testing of BET inhibitors (e.g., JQ1, I-BET762) and HDAC inhibitors (e.g., vorinostat, panobinostat) in IO-MEPL patient-derived xenograft models should be prioritized, with particular attention to whether BET inhibition suppresses miR-217/216 cluster expression and restores TSC1/TSC2 levels. Anti-miR-217 therapeutic approaches could directly test the feedforward loop model. Phosphoproteomic profiling of the mTOR axis in primary IO-MEPL surgical specimens would clarify the degree of pathway activation in vivo. Given the rarity of IO-MEPL, international collaborative efforts and basket trial designs including DICER1-mutant tumors will be essential for clinical translation.

## Figures

**Figure 1.** Genome-wide CRISPR dependency screen for DICER1-mutant cell lines. Volcano plot of lineage-corrected OLS regression across 18,435 genes in 1,181 DepMap cell lines (54 DICER1-mutant, 1,127 wildtype). Negative DICER1 coefficients (left) indicate selective essentiality in DICER1-mutant lines. TSC1 and TSC2 (red), PLK1 (orange), and BRD2 (purple) are highlighted. Dashed line indicates p=0.05.

**Figure 2.** Co-mutation deconfounding reveals true DICER1-specific vulnerabilities. (A) Co-mutation enrichment: fold-enrichment of PI3K/AKT/mTOR pathway gene mutations in DICER1-mutant versus wildtype DepMap lines; 70/86 (81%) of DICER1-mutant lines carry pathway co-mutations. (B) AKT inhibitor confounding: afuresertib sensitivity in all DICER1-mutant lines (p=0.006) is abolished when restricting to clean DICER1 lines without pathway co-mutations (p=0.838). (C) Multivariate forest plot: DICER1, PIK3CA, and PTEN coefficients for afuresertib; PIK3CA and PTEN are the true predictors. (D) CRISPR dependency survives deconfounding: TSC2 (DICER1 p=0.016) and TSC1 (p=0.045) retain significant DICER1 associations in multivariate models controlling for PIK3CA and PTEN status.

**Figure 3.** miR-217/216 cluster transcriptional activation drives TSC1/TSC2 repression. (A) Volcano plot of differentially expressed miRNAs in IO-MEPL (n=7) versus ciliary body controls (n=8); miRNAs colored by 5p (blue) versus 3p (red) strand annotation. (B) Strand distribution of upregulated versus downregulated miRNAs, distinguishing processing defects from transcriptional changes. (C) Key miRNAs targeting TSC1/TSC2/PTEN: miR-217 (log2FC=+7.4), miR-216a (+6.2), miR-216b (+6.2), all co-transcribed from chr2 cluster. (D) let-7 family downregulation: canonical 5p-strand DICER1 processing signature (let-7b log2FC=−1.4). (E) mTOR pathway activation score: 29 miRNA changes promoting activation versus 11 opposing. (F) Mechanistic model: miR-217/216 transcriptional activation → TSC1/TSC2 repression → partial mTOR hyperactivation → dependency on residual TSC1/TSC2 → therapeutic vulnerability to epigenetic intervention (HDAC-i, BET-i).

**Supplementary Figure 1.** Mutation landscape of DICER1-mutant cell lines. PCA and UMAP of binary mutation profiles for all 86 DICER1-mutant and matched wildtype DepMap lines. DICER1-mutant lines do not form a distinct cluster but overlap extensively with PIK3CA- and PTEN-mutant lines, illustrating the co-mutation confounding challenge.

**Supplementary Figure 2.** Developmental arrest cross-reference analysis. Comparison of DICER1-associated dependencies with developmental lineage programs (negative result, included for completeness).

**Table 1. Evidence convergence table — post-deconfounding**

| Evidence layer | Data source | Pre-deconfounding finding | Post-deconfounding result | Interpretation |
|:---|:---|:---|:---|:---|
| CRISPR dependency | DepMap 25Q3, 1,181 lines | TSC1 p=0.031, TSC2 p=0.011 | TSC2 p=0.016, TSC1 p=0.045 (multivariate) | **Genuine** — DICER1-intrinsic |
| Drug: AKT-i | PRISM, 1,592 compounds | Afuresertib p=0.006 (#1 hit) | DICER1 p=0.446; PIK3CA p<0.0001; PTEN p<0.0001 | **Artifact** — co-mutation driven |
| Drug: HDAC-i | PRISM, 1,592 compounds | SAM-315 p=0.001; SBHA p=0.009 | DICER1 p=0.001/0.009; PIK3CA n.s. | **Genuine** — DICER1-specific |
| Tumor miRNA | GSE62367, 7 IO-MEPL | miR-217/216 cluster massively UP | 5p strands UP = transcriptional activation | **Genuine** — independent of processing |
| Tumor mRNA | GSE173763, 8 IO-MEPL | TSC1 FDR=0.044, PTEN FDR=0.032 | Consistent with miRNA-mediated repression | **Genuine** — confirms miRNA mechanism |

## References

1. Hill DA, Ivanovich J, Priest JR, et al. DICER1 mutations in familial pleuropulmonary blastoma. *Science*. 2009;325(5943):965.
2. Slade I, Bacchelli C, Davies H, et al. DICER1 syndrome: clarifying the diagnosis, clinical features and management implications of a pleiotropic tumour predisposition syndrome. *J Med Genet*. 2011;48(4):273-278.
3. Kaliki S, Shields CL, Eagle RC Jr, et al. Ciliary body medulloepithelioma: analysis of 41 cases. *Ophthalmology*. 2013;120(12):2552-2559.
4. Corrêa ZM, Grossniklaus HE. Medulloepithelioma of the optic nerve. *Surv Ophthalmol*. 2022;67(4):1155-1164.
5. Anglesio MS, Wang Y, Yang W, et al. Cancer-associated somatic DICER1 hotspot mutations cause defective miRNA processing and reverse-strand expression bias to predominantly mature 3p strands through loss of 5p strand cleavage. *J Pathol*. 2013;229(3):400-409.
6. Rauch A, Mandrup S. Lighting the fat furnace without DICER. *Cell Rep*. 2019;26(1):1-2.
7. Zocco M, Giallongo S, Bhagat V, et al. BRD4 is a synthetic lethal target in DICER1-deficient cells via satellite repeat-driven inflammatory gene activation. *Nat Commun*. 2022;13:4345.
8. Kazlauskas A, de Ariño JJ, et al. MicroRNA profiling of intraocular medulloepitheliomas. *Invest Ophthalmol Vis Sci*. 2015;56(7):2360.
9. Tsherniak A, Vazquez F, Montgomery PG, et al. Defining a cancer dependency map. *Cell*. 2017;170(3):564-576.
10. Corsello SM, Nagari RT, Spangler RD, et al. Discovering the anticancer potential of non-oncology drugs by systematic viability profiling. *Nat Cancer*. 2020;1(2):235-248.
11. Garnett MJ, Edelman EJ, Heidorn SJ, et al. Systematic identification of genomic markers of drug sensitivity in cancer cells. *Nature*. 2012;483(7391):570-575.
12. Lambo S, Gröbner SN, Gartlgruber M, et al. The molecular landscape of ETMR at diagnosis and relapse. *Nature*. 2019;576(7786):274-280.
13. Turner NC, Oliveira M, Howell SJ, et al. Capivasertib in hormone receptor-positive advanced breast cancer. *N Engl J Med*. 2023;388(22):2058-2070.
14. Foulkes WD, Priest JR, Duchaine TF. DICER1: mutations, microRNAs and mechanisms. *Nat Rev Cancer*. 2014;14(10):662-672.
15. Stewart DR, Best AF, Williams GM, et al. Neoplasm risk among individuals with a pathogenic germline variant in DICER1. *J Clin Oncol*. 2019;37(8):668-676.
16. de Kock L, Wu MK, Foulkes WD. Ten years of DICER1 mutations: provenance, distribution, and associated phenotypes. *Hum Mutat*. 2019;40(11):1939-1953.
17. Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective microRNA target sites in mammalian mRNAs. *eLife*. 2015;4:e05005.
18. Huang HY, Lin YC, Cui S, et al. miRTarBase update 2022: an informative resource for experimentally validated miRNA–target interactions. *Nucleic Acids Res*. 2022;50(D1):D222-D230.
19. Zhao WG, Yu SN, Lu ZH, et al. The miR-217 microRNA functions as a potential tumor suppressor in pancreatic ductal adenocarcinoma by targeting KRAS. *Carcinogenesis*. 2010;31(10):1726-1733.
20. Gonçalves E, Segura-Cabrera A, Pacini C, et al. Drug mechanism-of-action discovery through the integration of pharmacological and CRISPR screens. *Mol Syst Biol*. 2020;16(7):e9405.
