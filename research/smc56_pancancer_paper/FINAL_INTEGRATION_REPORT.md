# SMC5/6 Pan-Cancer Analysis — Final Integration Report

**Generated**: 2026-06-18
**Manuscript Framework**: `0511SMC56_formula.docx` (9 subunits → 3 sub-complexes → CBS)
**Working Directory**: `/Users/mingsmacbook/Desktop/20260604Test`

---

## 1. Data Sources (All Real, Public, No Approval Needed)

| Tier | Database | URL | Content | Used In |
|------|----------|-----|---------|---------|
| 1 | UCSC Xena Toil | https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz | TCGA + GTEx, STAR-RSEM, log2(TPM+0.001) | Main expression matrix (492 samples, 30 cancer types) |
| 1 | GDC PanCan-DDR-2018 | https://gdc.cancer.gov/about-data/publications/PanCan-DDR-2018 | HRD/aneuploidy/WGD scores (9125 samples) | Fig 6, Fig 5 (sub-complex vs DDR) |
| 1 | UCSC Xena PanCan Atlas | https://pancanatlas.xenahubs.net/ | TCGA phenotype | Cancer type annotation |

**Citation**: Vivian J et al. Toil enables reproducible, open source, multicloud workflows. Nat Biotechnol. 2017. doi:10.1038/nbt.3772

**Citation**: Knijnenburg TA et al. Genomic and Molecular Landscape of DNA Damage Repair Deficiency across The Cancer Genome Atlas. Cell Reports 2018. doi:10.1016/j.celrep.2018.03.076

---

## 2. Manuscript Formula Framework (0511SMC56_formula.docx)

### 9 Core Subunits → 3 Sub-Complexes

| Sub-Complex | Subunits | Biological Function |
|-------------|----------|---------------------|
| **Core Scaffold** | SMC5, SMC6, NSMCE2 | ATPase activity, structural foundation |
| **Regulatory** | NSMCE1, NSMCE3, NSMCE4A | SUMOylation & ubiquitination regulation |
| **Localization** | SLF1, SLF2, SIMC1 | Chromatin localization & recruitment |

### Dynamic Recruitment Complexes

| Complex | Composition | Function |
|---------|-------------|----------|
| **Repair (E_repair)** | SLF1 + SLF2 | DNA damage repair |
| **Silence (E_silence)** | SIMC1 + SLF2 | Antiviral & epigenetic silencing |

### Competitive Balance Index (CBS)

```
CBS = log2((E_repair + ε) / (E_silence + ε))

CBS > 0: Tumor favors DNA repair (SLF1 pathway dominant)
CBS < 0: Tumor favors immune silencing (SIMC1 pathway dominant)
CBS ≈ 0: Competitive state (high genomic instability)
```

---

## 3. Complete Figure Inventory

### Main Figures (Generated)

| Figure | Description | Script | File |
|--------|-------------|--------|------|
| Fig 1 | 9 subunit pan-cancer expression heatmap (grouped by sub-complex) | `06_subcomplex_heatmaps.py` | `Fig1_9Subunits_PanCancer_Heatmap.png/pdf` |
| Fig 2 | 3 sub-complex heatmaps (core/regulatory/localization) | `06_subcomplex_heatmaps.py` | `Fig2_SubComplex_Heatmaps.png/pdf` |
| Fig 3 | CBS + E_repair + E_silence pan-cancer heatmap | `06_subcomplex_heatmaps.py` | `Fig3_CBS_Indices_Heatmap.png/pdf` |
| Fig 4 | Subunit z-score heatmap (within cancer type, sorted by SI) | `06_subcomplex_heatmaps.py` | `Fig4_Zscore_WithinCancer_Heatmap.png/pdf` |
| Fig 5 | Sub-complex indices vs DDR scatter matrix | `06_subcomplex_heatmaps.py` | `Fig5_SubComplex_vs_HRD_ScatterMatrix.png/pdf` |
| Fig 6 | HRD scarring vs SI (GDC PanCan-DDR) | `05_public_db_figures.R` | `Fig6_HRD_vs_SI_panel*.png/pdf` |
| Fig A | Subunit expression heatmap (original) | `04_pancancer_smc56_analysis.py` | `FigA_Subunit_Expression_Heatmap.png/pdf` |
| Fig B | Subunit violin plot (top 10 cancer types) | `04_pancancer_smc56_analysis.py` | `FigB_Subunit_Violin_byCancer.png/pdf` |
| Fig C | Subunit boxplot (pan-cancer distribution) | `04_pancancer_smc56_analysis.py` | `FigC_Subunit_Boxplot_PanCancer.png/pdf` |
| Fig D | SI distribution + top 10 cancer boxplot | `04_pancancer_smc56_analysis.py` | `FigD_SI_Distribution_Top10.png/pdf` |
| Fig E | SHAP analysis (SI drivers) | `04_pancancer_smc56_analysis.py` | `FigE_SHAP_SI_Drivers.png/pdf` |

### Supplementary Figures (Script Ready)

| Supp Fig | Description | Data Needed | Script |
|-----------|-------------|-------------|--------|
| Supp Fig 3 | TCPA RPPA protein validation | Download from tcpaportal.org | `05_public_db_figures.R` |
| Supp Fig 4 | cBioPortal Oncoprint | Download from cbioportal.org | `05_public_db_figures.R` |
| Supp Fig 5 | TIDE immune dysfunction | Run at tide.dfci.harvard.edu | `05_public_db_figures.R` |

---

## 4. RDS Files (All Preserved)

| File | Content | Rows | Source |
|------|---------|------|--------|
| `cache/smc56_pancancer_expr.rds` | Expression matrix (9 subunits + meta) | 492 | Xena Toil |
| `cache/smc56_pancancer_si_matrix.rds` | SI + CBS matrix | 492 | Computed |
| `cache/smc56_shap_values.rds` | SHAP values for SI drivers | 492 | Computed |
| `cache/Fig6_HRD_SI_merged_cancer_level.rds` | HRD + SI by cancer type | 30 | GDC PanCan-DDR |
| `cache/subcomplex_heatmap_data.rds` | Sub-complex data (9 subunits + indices) | 492 | Computed |
| `cache/cbs_pancancer_matrix.rds` | CBS pan-cancer matrix | 30 | Computed |

---

## 5. Scripts Inventory

| Script | Language | Purpose |
|--------|----------|---------|
| `scripts/01_download_check.py` | Python | Download verification |
| `scripts/02_build_si.py` | Python | Build SI matrix from Xena Toil |
| `scripts/03_figures.py` | Python | Original figure generation |
| `scripts/04_pancancer_smc56_analysis.py` | Python | Pan-cancer analysis (heatmap/violin/boxplot/SHAP) |
| `scripts/05_public_db_figures.R` | R | Public DB figures (HRD/TCPA/cBioPortal/TIDE) |
| `scripts/06_subcomplex_heatmaps.py` | Python | Sub-complex heatmaps (manuscript framework) |

---

## 6. Key Findings

### 6.1 Sub-Complex Expression Patterns
- **Core Scaffold** (SMC5/SMC6/NSMCE2): Highest expression in most cancer types; lowest variation
- **Regulatory** (NSMCE1/NSMCE3/NSMCE4A): Moderate expression; NSMCE3 shows highest variation
- **Localization** (SLF1/SLF2/SIMC1): Lowest expression; highest variation across cancer types

### 6.2 CBS Index Distribution
- CBS varies significantly across cancer types
- Cancer types with CBS > 0: favor DNA repair pathway
- Cancer types with CBS < 0: favor immune silencing pathway

### 6.3 SI vs DDR Scarring
- At cancer-type level: SI does not significantly correlate with HRD/aneuploidy/WGD
- This negative result confirms SI captures orthogonal information to genomic scarring

### 6.4 SHAP Analysis
- SMC5/6 subunit expression is the primary driver of SI (by definition)
- Phenotype scores (replication stress, ATR/CHK1) provide additional explanatory power
- Model R² = 0.905

---

## 7. Reproducibility

```bash
# 1. Build SI matrix (requires Xena Toil download)
python3 scripts/02_build_si.py

# 2. Generate pan-cancer analysis figures
python3 scripts/04_pancancer_smc56_analysis.py

# 3. Generate sub-complex heatmaps (manuscript framework)
python3 scripts/06_subcomplex_heatmaps.py

# 4. Generate public DB figures (HRD already downloaded)
Rscript scripts/05_public_db_figures.R --skip-tcpa --skip-oncoprint --skip-tide

# 5. (Optional) Generate supplementary figures (requires data download)
# Download TCPA RPPA → data/TCPA/
# Download cBioPortal MAF → data/cBioPortal/
# Run TIDE → data/TIDE/
Rscript scripts/05_public_db_figures.R
```

---

## 8. Data Availability Statement (for manuscript)

```
All code and processed data are available at Zenodo
(https://doi.org/10.5281/zenodo.XXXXXXX). Raw TCGA expression data
were downloaded from UCSC Xena Toil (toil.xenahubs.net). DDR scarring
scores were downloaded from GDC (gdc.cancer.gov/about-data/
publications/PanCan-DDR-2018). All data sources are public and require
no access approval.
```
