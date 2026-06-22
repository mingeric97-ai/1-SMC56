# Pan-cancer stoichiometric imbalance of the SMC5/6 complex defines a transcriptomic axis orthogonal to homologous recombination deficiency scarring

## Abstract
Structural maintenance of chromosomes 5/6 (SMC5/6) is a conserved chromatin-associated complex required for genome maintenance, replication-stress control and DNA repair. Whether coordinated disruption of SMC5/6 subunit stoichiometry represents a measurable cancer state remains incompletely defined. Here we integrate public TCGA expression profiles from UCSC Xena Toil with PanCan-DDR homologous recombination deficiency (HRD), aneuploidy and genome-doubling resources to quantify SMC5/6 subunit imbalance across 492 tumour samples from 30 cancer types. We define a Stoichiometric Imbalance index (SI) as the within-cancer variance of standardized SMC5/6 subunit expression and derive sub-complex scores for the core scaffold, regulatory arm and localization/recruitment arm. SI showed substantial heterogeneity across cancer types but was not significantly correlated with cancer-type HRD scarring or aneuploidy, indicating that SMC5/6 imbalance captures a transcriptomic coordination axis distinct from canonical genomic instability burden. These results support a reproducible framework for studying SMC5/6 complex imbalance as a pan-cancer state and provide a conservative basis for future survival, proteomic and perturbational validation.

## Introduction
SMC complexes organize chromosomes and coordinate DNA repair. The SMC5/6 complex is distinguished by its roles in replication fork stability, homologous recombination control, SUMOylation-associated chromatin regulation and restriction of extrachromosomal or viral DNA. Cancer cells often remodel DNA repair and chromatin-maintenance systems, yet most pan-cancer analyses evaluate individual genes rather than the internal balance of protein complexes.

A central challenge is that expression of a single SMC5/6 subunit may reflect proliferation, copy-number dosage or lineage state rather than functional complex imbalance. We therefore integrated subunit-level expression into a stoichiometric framework. The goal was not to claim direct biochemical stoichiometry from RNA alone, but to quantify whether tumour samples deviate from coordinated transcript abundance among SMC5/6-related subunits.

## Methods
### Data sources and authenticity
Expression data were derived from the UCSC Xena Toil TCGA/GTEx/TARGET recomputation, documented locally as `tcga_RSEM_gene_tpm.gz` with log2(TPM + 0.001) values. Cancer annotations were derived from the TCGA PanCan Atlas phenotype table. Orthogonal DNA damage repair metrics were derived from the GDC PanCan-DDR-2018 resource, with local raw files `DDRscores.tsv`, `Samples.tsv` and `Scores.tsv` present under `data/PanCan-DDR-2018`.

The present integrated paper uses only data layers that were traceable to local cache tables, raw public resource files, or documented generation scripts. No single-cell RNA-seq, ATAC-seq or ChIP-seq claims are made as completed results because those raw matrices/accessions were not present in the analysed `figures` folder.

### SMC5/6 gene set and sub-complexes
The primary expression matrix contained SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1. NSMCE4A was included in the sub-complex heatmap data as an audit/regulatory component. Sub-complex scores were calculated for: core scaffold (SMC5, SMC6, NSMCE2), regulatory arm (NSMCE1, NSMCE3, NSMCE4A), and localization/recruitment arm (SLF1, SLF2, SIMC1).

### Stoichiometric Imbalance index
For each cancer type, subunit expression was standardized within that cancer group. For sample j, SI was defined as the variance across standardized subunit expression values. Higher SI indicates stronger RNA-level imbalance among SMC5/6-related subunits. CBS_STABLE and CBS-related indices were treated as exploratory RNA-level recruitment polarity summaries rather than direct biochemical measures.

### Orthogonal validation with HRD and aneuploidy
Cancer-type median SI and sub-complex indices were merged with PanCan-DDR HRD Score, HRD_TAI, HRD_LST, HRD_LOH, aneuploidy score and genome doubling metrics. Spearman rank correlation was used for cancer-type-level association testing. This aggregation is conservative and suitable for testing broad pan-cancer alignment, but not for patient-level prediction.

### Model interpretation
SHAP values were used as an exploratory interpretation layer for SI drivers. Because the SHAP cache table is derived from the SI modelling workflow rather than an independent molecular assay, it is reported as model interpretation only.

## Results
### Pan-cancer expression landscape of SMC5/6-related subunits
The expression cache contained 492 samples across 30 cancer types. Median expression ranked highest for SMC5 and SMC6, with lower expression among several localization/recruitment components. Figure 1 summarizes cancer-type median expression for eight primary SMC5/6-related genes plus NSMCE4A audit information; Figure 2 separates the signal by sub-complex.

### Stoichiometric imbalance varies across tumour types
The sample-level SI distribution ranged from 0.093 to 2.399, with median 0.763 and interquartile range 0.545-1.075. The highest median SI cancer types were PRAD (0.942), TGCT (0.940), MESO (0.916), CESC (0.891), READ (0.871). The lowest median SI cancer types were OV (0.462), PCPG (0.528), CHOL (0.551), LUAD (0.581), LAML (0.606). This indicates that SMC5/6 coordination is not uniform across cancer lineages.

### Sub-complex and CBS indices provide interpretable RNA-level polarity summaries
Sub-complex heatmaps showed that the core scaffold, regulatory and recruitment arms do not always shift together. CBS and CBS_STABLE summarized SLF1/SLF2/SIMC1 polarity, but these indices should be interpreted as transcriptomic recruitment-balance proxies. They are not direct evidence of protein complex assembly, chromatin loading or repair-silencing competition without proteomic or perturbational validation.

### SI is orthogonal to HRD scarring and aneuploidy at the cancer-type level
Cancer-type median SI was weakly and non-significantly associated with PanCan-DDR genomic instability measures:
- SI vs HRD_Score: Spearman rho = -0.107, p = 0.573
- SI vs HRD_TAI: Spearman rho = -0.107, p = 0.573
- SI vs HRD_LST: Spearman rho = -0.016, p = 0.934
- SI vs HRD_LOH: Spearman rho = -0.123, p = 0.517
- SI vs aneuploidy: Spearman rho = 0.005, p = 0.978
- SI vs genome_doublings: Spearman rho = 0.048, p = 0.803

This negative result is informative. HRD and aneuploidy measure historical genomic scars, whereas SI measures contemporary RNA-level imbalance among SMC5/6-related subunits. The lack of significant correlation suggests that SMC5/6 stoichiometric imbalance should be modelled as a distinct axis, not as a surrogate for HRD.

### Exploratory SHAP analysis prioritizes candidate SI drivers
The SHAP cache table contained 492 samples. The largest mean absolute SHAP features were SLF2 mean |SHAP|=0.072; SMC6 mean |SHAP|=0.070; SLF1 mean |SHAP|=0.068; NSMCE3 mean |SHAP|=0.063; SMC5 mean |SHAP|=0.063; NSMCE2 mean |SHAP|=0.058; NSMCE1 mean |SHAP|=0.054; SIMC1 mean |SHAP|=0.050. Because this model is partially circular by design, these results are useful for ranking contributors to SI but should not be interpreted as independent causal evidence.

## Discussion
This integrated analysis converts an expression-based SMC5/6 formula into a reproducible pan-cancer framework supported by traceable public data. The main biological contribution is the separation between RNA-level complex imbalance and canonical DNA repair scarring. Rather than forcing SI to correlate with HRD, the data support a more nuanced model: SMC5/6 imbalance may reflect altered chromatin-maintenance coordination, recruitment-state regulation or lineage-specific transcriptional wiring that is not captured by HRD scar metrics.

Several limitations should be emphasized. First, RNA-level stoichiometry is an approximation and cannot prove protein complex assembly. Second, the current evidence is strongest at the cancer-type aggregate level, while patient-level survival and therapy-response modelling require larger matched clinical datasets. Third, scRNA-seq, ATAC-seq, ChIP-seq, proteomics and DepMap perturbation evidence are necessary before claiming cell-state specificity, chromatin regulatory mechanism or functional dependency.

## Conclusion
SMC5/6 stoichiometric imbalance is measurable from real public TCGA expression data and varies across cancer types. Its lack of significant correlation with HRD and aneuploidy supports SI as a transcriptomic axis distinct from established genomic instability scars. This provides a defensible high-level manuscript foundation and a clear path for SCI-level strengthening through matched survival, proteomic, chromatin-accessibility and perturbation analyses.

## Figure legends
**Figure 1.** Pan-cancer SMC5/6 subunit expression heatmap. Cancer-type median log2(TPM + 0.001) expression values from UCSC Xena Toil are shown for SMC5/6-related subunits.

**Figure 2.** Sub-complex expression heatmaps. SMC5/6-related genes are grouped into core scaffold, regulatory and localization/recruitment arms.

**Figure 3.** CBS and sub-complex functional index heatmap. RNA-level core, regulatory, repair, silencing and CBS summaries are shown by cancer type.

**Figure 4.** Within-cancer z-score heatmap. Subunit expression is standardized within each cancer type to emphasize relative imbalance.

**Figure 5.** Sub-complex scores versus HRD metrics. Cancer-type sub-complex summaries are compared with PanCan-DDR HRD scarring metrics.

**Figure 6.** SI is orthogonal to HRD and aneuploidy. Cancer-type median SI is compared with HRD Score, HRD submetrics, aneuploidy and genome-doubling metrics.

**Supplementary Figure E.** Exploratory SHAP feature importance for SI modelling. SHAP values summarize model drivers and are not independent validation.

## Data availability
The analysed folder contains processed cache tables, generated figures and raw PanCan-DDR TSV files. Raw expression inputs are documented as UCSC Xena Toil resources. For journal submission, the expression and phenotype downloads should be re-run from public URLs and deposited with exact checksums together with all scripts.

## References
1. Vivian J et al. Toil enables reproducible, open source, multicloud workflows. Nature Biotechnology 2017.
2. Knijnenburg TA et al. Genomic and Molecular Landscape of DNA Damage Repair Deficiency across The Cancer Genome Atlas. Cell Reports 2018.
3. The Cancer Genome Atlas Research Network. The Cancer Genome Atlas Pan-Cancer analysis project. Nature Genetics 2013.
4. Taschner M et al. Molecular architecture and function of the SMC5/6 complex. Nature Structural & Molecular Biology 2021.
