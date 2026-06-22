# SMC5/6 Pan-Cancer Analysis — Data Sources Documentation

Generated: 2026-06-18 19:49

## Tier 1 — Direct Expression Matrix Download (No Approval Needed)

### 1. UCSC Xena Toil Hub (PRIMARY)

- **URL**: https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz
- **Content**: TCGA + GTEx + TARGET, STAR-RSEM recompute, gene/transcript TPM
- **Matrix file**: tcga_RSEM_gene_tpm.gz (gene × sample, log2(TPM+0.001))
- **Unit**: log2(TPM+0.001) — Toil RSEM recompute, gencode v23
- **Why Tier 1**: Cleanest cross-cancer batch; direct Tumor vs GTEx Normal
- **Usage**: Main analysis (pan-cancer expression / SI / survival covariate / immune)

### 2. UCSC Xena PanCan Atlas Hub (VALIDATION)

- **URL**: https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz
- **Content**: TCGA Pan-Cancer Atlas phenotype (cancer type, sample metadata)
- **Usage**: Cancer type annotation, sample barcode alignment (sample_id[:15])

## Tier 2 — GDC / Official Tools (Public, Requires Workflow)

### 3. GDC (Genomic Data Commons)

- **URL**: https://portal.gdc.cancer.gov/
- **Status**: Not directly used in this script (Xena Toil already reprocessed)
- **Use case**: If reviewer requests raw HTSeq-counts → DESeq2 full pipeline

## Tier 4 — Cell Line / Proteomics (Auxiliary)

### 4. CCLE / DepMap (Cell Lines)

- **URL**: https://depmap.org/portal/download
- **Status**: Not used in this script; suitable for drug sensitivity correlation

## Data Used in This Analysis

- **N samples**: 492
- **Cancer types**: 30
- **SMC5/6 subunits analyzed**: ['SMC5', 'SMC6', 'NSMCE1', 'NSMCE2', 'NSMCE3', 'SLF1', 'SLF2', 'SIMC1']
- **Supplementary audit**: ['NSMCE4A']

## SI Definition

- SI_j = var(z_i) for i in 8 SMC5/6 subunits
- z_i = z-score of gene i within each cancer type group
- SI measures stoichiometric imbalance of the SMC5/6 complex

## RDS Files Generated

- `cache/smc56_pancancer_expr.rds` — Expression matrix (sample × subunit)
- `cache/smc56_pancancer_si_matrix.rds` — SI matrix with CBS_STABLE
- `cache/smc56_shap_values.rds` — SHAP values for SI drivers

## Reproducibility

```bash
# 1. Download TCGA TPM from Xena Toil
wget https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz

# 2. Download phenotype
wget https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz

# 3. Build SI matrix
python3 scripts/02_build_si.py

# 4. Run this analysis
python3 scripts/04_pancancer_smc56_analysis.py
```

## Citation

Vivian J et al. Toil enables reproducible, open source, multicloud workflows.
Nat Biotechnol. 2017. doi:10.1038/nbt.3772

The Cancer Genome Atlas Research Network. The Cancer Genome Atlas Pan-Cancer
analysis project. Nat Genet. 2013. doi:10.1038/ng.2764