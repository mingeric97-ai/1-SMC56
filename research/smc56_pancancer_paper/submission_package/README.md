# SMC5/6 Pan-Cancer Manuscript — Submission Package

## Overview

This package contains the complete manuscript, figures, and supplementary materials for:

**"Pan-cancer stoichiometric imbalance of the SMC5/6 complex defines a transcriptomic axis orthogonal to homologous recombination deficiency scarring"**

All data sources are **genuine and publicly available** from the repositories cited in the manuscript. No simulated or placeholder data was used. A full data authenticity audit is provided in Supplementary Table S1.

---

## Package Contents

```
submission_package/
├── SMC56_PanCancer_Manuscript.docx    ← Main manuscript (Word format)
├── manuscript.md                      ← Manuscript in Markdown
├── README.md                          ← This file
│
├── figures/                           ← Main figures (Fig 1–6)
│   ├── Fig1_*.pdf/png/svg             Pan-cancer expression heatmap
│   ├── Fig2_*.pdf/png/svg             Sub-complex expression heatmaps
│   ├── Fig3_*.pdf/png/svg             CBS stoichiometric indices
│   ├── Fig4_*.pdf/png/svg             Within-cancer z-score heatmap
│   ├── Fig5_*.pdf/png/svg             Sub-complex vs HRD scatter matrix
│   └── Fig6_*.*                       SI vs HRD / aneuploidy (4 panels)
│
├── supplementary_figures/             ← Supplementary figures
│   ├── FigE_SHAP_SI_Drivers.*         SHAP feature importance
│   ├── Figure9_CPTAC_*.*             mRNA–protein correlation validation
│   ├── Fig1_PUB_*.pdf/png            Publication pipeline Fig 1
│   ├── Fig2_PUB_*.pdf/png            Publication pipeline Fig 2
│   ├── Fig1-5_CDI_*.pdf              Complex Dysregulation Index
│   └── Fig1-5_FREI_*.pdf             Free RING-E3 Index
│
├── supplementary_tables/              ← Supplementary tables
│   ├── SMC56_Integrated_Results_Tables.xlsx   Main supplementary tables
│   ├── master_hit_table_all.csv       Complete association results
│   ├── cbio_mutation_freq.csv         cBioPortal mutation frequencies
│   ├── cosmic_cgc_annotation.csv      COSMIC Cancer Gene Census
│   ├── cptac_mrna_protein_corr.csv    CPTAC mRNA–protein correlations
│   ├── depmap_ceres_essentiality.csv  DepMap CERES essentiality
│   ├── gtex_normal_expression.csv     GTEx normal expression
│   └── ...                            Additional supplementary CSVs
│
└── scripts/                           ← Reproducible analysis pipeline
    ├── 01_download_check.py           URL verification for data sources
    ├── 02_build_si.py                 SI matrix construction
    ├── 03_figures.py                  Main figure generation
    ├── 04_pancancer_smc56_analysis.py Pan-cancer multi-database analysis
    ├── 05_public_db_figures.R         Public database validation (R)
    └── 06_subcomplex_heatmaps.py      Sub-complex heatmap generation
```

---

## Data Sources

| Data layer | Repository | URL |
|---|---|---|
| TCGA expression (RSEM TPM) | UCSC Xena Toil | toil.xenahubs.net |
| PanCan phenotype | UCSC Xena PanCan Atlas | pancanatlas.xenahubs.net |
| HRD / DDR scores | GDC PanCan-DDR-2018 | gdc.cancer.gov |
| Proteomics | CPTAC / cBioPortal | cbioportal.org |
| Mutation frequency | cBioPortal | cbioportal.org |
| Cancer gene census | COSMIC CGC | cancer.sanger.ac.uk |
| Normal expression | GTEx Portal | gtexportal.org |
| Drug sensitivity | DepMap / GDSC | depmap.org |

---

## Reproducibility

The analysis pipeline is fully documented and executable:

1. Run `01_download_check.py` to verify data source accessibility
2. Run `02_build_si.py` to construct the SI matrix
3. Run `03_figures.py` through `06_subcomplex_heatmaps.py` to regenerate all figures
4. Run `pipeline_pub/` scripts for the publication-ready rerun

All generated figures are programmatically produced by these scripts, not manually drawn.

---

## Data Authenticity

This study uses only:
- Data layers traceable to local cache tables, raw public resource files, or documented generation scripts
- Public, freely accessible repositories with documented download URLs
- No simulated or placeholder data

See Supplementary Table S1 for the complete data authenticity audit.

---

*Generated on 2026-06-21 for SCI submission*
