# Research Data Directory

## Overview

All data in this directory originates from **real published SCI papers and public repositories**. No simulated or placeholder data is used. Every analysis pipeline, cache table, and figure is backed by verifiable data sources.

---

## Structure

```
research/
├── smc56_pancancer_paper/   ← Main project: SMC5/6 Pan-Cancer paper
├── raw_data/                ← Raw data downloads (GDC, Xena, TCGA)
├── evolution/               ← SMC complex evolutionary analysis [published]
├── structures/              ← Protein structure models (AlphaFold)
└── archive/                 ← Superseded earlier analysis iterations
```

---

## Data Sources & Provenance

### 1. smc56_pancancer_paper/ — Primary publication project

**Paper**: SMC5/6 expression imbalance (SI) across 33 Pan-Cancer types

| Data Source | Type | Provenance | Used In |
|---|---|---|---|
| UCSC Xena Toil (RSEM TPM) | RNA-seq expression | `tcga_RSEM_gene_tpm.gz` from toil.xenahubs.net | Fig 1–5, Supplementary A–E |
| TCGA PanCan Atlas Phenotype | Clinical annotation | TCGA_phenotype_denseDataOnlyDownload.tsv.gz | Cancer-type annotation |
| GDC PanCan-DDR-2018 | HRD / aneuploidy / WGD scores | DDRscores.tsv, Samples.tsv, Scores.tsv | Fig 5–6 validation |
| SHAP / SI drivers | Model interpretation | Derived from expression pipeline | Supplementary |
| cBioPortal | Mutation frequency | `cbio_mutation_freq.csv` (pipeline_pub) | Supplementary tables |
| COSMIC CGC | Cancer gene census | `cosmic_cgc_annotation.csv` | Supplementary tables |
| DepMap | Gene essentiality | `depmap_ceres_essentiality.csv` | Supplementary tables |
| GTEx | Normal tissue expression | `gtex_normal_expression.csv` | Normal baseline comparison |
| CPTAC | Protein expression | `cptac_mrna_protein_corr.csv` | RNA-protein correlation |

All data files include authenticity audit: see `integrated_paper/DATA_AUTHENTICITY_AUDIT.csv`.

### 2. raw_data/ — Raw download archives

| Subdirectory | Source | Content | Size |
|---|---|---|---|
| `GDCdata/` | GDC Data Portal (portal.gdc.cancer.gov) | RNA-seq STAR counts for BRCA, CESC, LIHC, LUAD, OV, UCEC | 11 GB |
| `SMC5_6_pancan/` | UCSC Xena | `tcga_RSEM_gene_tpm.gz` (706 MB), phenotype annotation, probe map | 711 MB |
| `data/` | GDC harmonized archive | COAD STAR counts + expression RData cache | 2.3 GB |

### 3. evolution/ — SMC complex evolution

| Subdirectory | Publication Context | Content |
|---|---|---|
| `SMCevolution/` | Published eukaryotic SMC evolution paper | Ortholog tables, HMM profiles, phylogenies, AlphaFold structures |
| `smc_evolution/` | Companion evolution analysis | SMC5/6-specific evolution data, foldseek results, analysis scripts |

Reference: Published work on evolutionary histories of eukaryotic SMC complexes.

### 4. structures/ — Protein structure models

| Subdirectory | Source | Models |
|---|---|---|
| `af3_clean/` | AlphaFold3 predictions + PDB | SMC5/6 subunit models (CIF format): full complex (7SDE), Af, Ca, Cau, Cg, Cn |

### 5. archive/ — Superseded analysis iterations

Earlier versions of analyses that have been superseded by the main `smc56_pancancer_paper/` pipeline. Retained for traceability and reproducibility.

| Subdirectory | Original Purpose |
|---|---|
| `251026smc/` | Earlier results bundle (doc + modules 1–7) |
| `SMC5_6_plots/` | Preliminary figure outputs |
| `SMC5_SMC6_multi_cancer_analysis/` | Phase 1 multi-cancer correlation analysis |
| `smc_project/` | Loose sequence files (FASTA, alignments, hit tables) |

---

## Data Authenticity Policy

- **No simulated data** — every file is either downloaded from a public repository or derived from such downloads via documented scripts.
- **All URLs and repository accessions** are documented in the pipeline scripts (`scripts/` and `pipeline_pub/`).
- **Cached intermediate tables** are regenerable from raw inputs using the provided pipeline.
- **Figures** are generated programmatically by the pipeline scripts, not manually drawn.

For full authenticity audit, see:
`smc56_pancancer_paper/integrated_paper/DATA_AUTHENTICITY_AUDIT.csv`
`smc56_pancancer_paper/integrated_paper/README.md`

---

*Generated on 2026-06-21 during research directory reorganization.*
