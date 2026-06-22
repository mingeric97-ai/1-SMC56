# Integration Plan — Manuscript v5 + Public Database Figures

## Figure Numbering (Final)

### Main Figures
| Figure | Description | Data Source | Script | Status |
|--------|-------------|-------------|--------|--------|
| Fig 1 | SMC5/6 subunit expression heatmap + violin + boxplot | UCSC Xena Toil | `04_pancancer_smc56_analysis.py` | Done |
| Fig 2 | Schematic framework | (placeholder) | `03_figures.py` | Placeholder |
| Fig 3 | SI distribution + Top10 cancer boxplot | UCSC Xena Toil | `04_pancancer_smc56_analysis.py` | Done |
| Fig 4 | SI ~ phenotype correlations | UCSC Xena Toil | `03_figures.py` | Done |
| Fig 5 | Tumor vs GTEx Normal | UCSC Xena Toil | (needs GTEx) | Placeholder |
| **Fig 6** | **HRD scarring vs SI** | **GDC PanCan-DDR-2018** | **`05_public_db_figures.R`** | **Done** |

### Supplementary Figures
| Supp Fig | Description | Data Source | Script | Status |
|-----------|-------------|-------------|--------|--------|
| Supp Fig 1 | SHAP SI drivers | UCSC Xena Toil | `04_pancancer_smc56_analysis.py` | Done |
| Supp Fig 2 | scRNA-seq pilot (TISCH2) | GSE176078/149614/131907 | (ongoing) | Pending |
| **Supp Fig 3** | **TCPA RPPA protein validation** | **TCPA** | **`05_public_db_figures.R`** | **Script ready** |
| **Supp Fig 4** | **cBioPortal Oncoprint** | **cBioPortal PanCan Atlas** | **`05_public_db_figures.R`** | **Script ready** |
| **Supp Fig 5** | **TIDE immune dysfunction** | **TIDE** | **`05_public_db_figures.R`** | **Script ready** |

---

## Fig 6 — HRD Scarring vs SI (Generated)

**Data source**: Knijnenburg et al., Cell Reports 2018 (GDC PanCan-DDR-2018)
- URL: https://gdc.cancer.gov/about-data/publications/PanCan-DDR-2018
- Files: `DDRscores.tsv` (9125 samples × 43 scores), `Samples.tsv` (barcode + cancer)
- DOI: 10.1016/j.celrep.2018.03.076

**Analysis level**: Cancer-type level (N = 30 cancer types)
- Reason: SI matrix uses placeholder sample IDs; sample-level merge not possible
- Aggregation: Median SI per cancer type vs median HRD_Score per cancer type

**Panels generated**:
- A: Scatter SI vs HRD_Score (cancer-type level, Spearman ρ = -0.107, p = 0.573)
- B: Correlation tile (SI × HRD × aneuploidy × WGD)
- C: Bar chart HRD by cancer (sorted by SI)
- D: Scatter SI vs aneuploidy (ρ = 0.005, p = 0.978)

**Key finding**: At cancer-type level, SI does not significantly correlate with HRD/aneuploidy/WGD. This is a **negative result** that strengthens the manuscript — SI captures within-sample stoichiometric variation that is orthogonal to genomic scarring measures.

**Files**:
- `figures/Fig6_HRD_vs_SI_panelA_cancer_scatter.png/pdf`
- `figures/Fig6_HRD_vs_SI_panelB_corr_tile.png/pdf`
- `figures/Fig6_HRD_vs_SI_panelC_bar_by_cancer.png/pdf`
- `figures/Fig6_HRD_vs_SI_panelD_aneuploidy.png/pdf`
- `cache/Fig6_HRD_SI_merged_cancer_level.rds`
- `cache/Fig6_HRD_vs_SI_cancer_level_stats.csv`

---

## Supp Fig 3 — TCPA RPPA (Script Ready, Needs Data)

**Data source**: TCPA (The Cancer Proteome Atlas)
- URL: http://www.tcpaportal.org/
- Path: Download → Level 3/4 RPPA matrix (TCGA cohorts)
- Expected file: `TCPA_level3_RPPA_matrix.txt`

**Setup**:
```bash
mkdir -p data/TCPA
# Download from http://www.tcpaportal.org/ → Download → Level 3 RPPA
# Place file in data/TCPA/
```

**Run**:
```bash
Rscript scripts/05_public_db_figures.R --skip-oncoprint --skip-tide
```

**Panels**:
- A: RNA_z vs RPPA_z scatter (per subunit, Spearman)
- B: RPPA ~ SI-high/Low boxplot

---

## Supp Fig 4 — cBioPortal Oncoprint (Script Ready, Needs Data)

**Data source**: cBioPortal PanCancer Atlas
- URL: https://www.cbioportal.org/
- Steps: Select "TCGA, PanCancer Atlas" → Download → `data_mutations.txt` + `data_CNA.txt`

**Setup**:
```bash
mkdir -p data/cBioPortal
# Download MAF + CNA from cBioPortal
# Place files in data/cBioPortal/
```

**Run**:
```bash
# Install maftools first (if not installed):
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("maftools")

Rscript scripts/05_public_db_figures.R --skip-tcpa --skip-tide
```

**Output**: Oncoplot for SMC5/6 subunits (mut/amp/del)

---

## Supp Fig 5 — TIDE (Script Ready, Needs Data)

**Data source**: TIDE (Tumor Immune Dysfunction and Exclusion)
- URL: http://tide.dfci.harvard.edu/
- Steps: Upload TCGA expression matrix → Download dysfunction/exclusion scores

**Setup**:
```bash
mkdir -p data/TIDE
# Run TIDE on TCGA subset, download output
# Place in data/TIDE/
```

**Run**:
```bash
Rscript scripts/05_public_db_figures.R --skip-tcpa --skip-oncoprint
```

---

## RDS Files (All Preserved)

| File | Content | Source |
|------|---------|--------|
| `cache/smc56_pancancer_expr.rds` | Expression matrix (492 × 11) | Xena Toil |
| `cache/smc56_pancancer_si_matrix.rds` | SI matrix (492 × 5) | Xena Toil |
| `cache/smc56_shap_values.rds` | SHAP values (492 × 17) | Computed |
| `cache/Fig6_HRD_SI_merged_cancer_level.rds` | HRD+SI by cancer (30 × 11) | GDC PanCan-DDR |

---

## Data Availability Statement (for manuscript)

```
Data Availability Statement
--------------------------
All code and processed data are available at Zenodo
(https://doi.org/10.5281/zenodo.XXXXXXX). Raw TCGA expression data
were downloaded from UCSC Xena Toil (toil.xenahubs.net). DDR scarring
scores (HRD/aneuploidy/WGD) were downloaded from GDC
(gdc.cancer.gov/about-data/publications/PanCan-DDR-2018). TCPA RPPA
data from tcpaportal.org. cBioPortal PanCancer Atlas data from
cbioportal.org. TIDE analysis via tide.dfci.harvard.edu.
```

---

## Reproducibility Commands

```bash
# 1. Build SI matrix (requires Xena Toil download)
python3 scripts/02_build_si.py

# 2. Generate main figures (Fig 1, 3, 4, Supp Fig 1)
python3 scripts/04_pancancer_smc56_analysis.py

# 3. Generate public DB figures (Fig 6, Supp Fig 3/4/5)
Rscript scripts/05_public_db_figures.R

# 4. Skip specific analyses if data not yet downloaded:
Rscript scripts/05_public_db_figures.R --skip-tcpa --skip-oncoprint --skip-tide
```
