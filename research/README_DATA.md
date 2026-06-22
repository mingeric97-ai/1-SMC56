# Data Availability & Download Guide

> **Note:** Large raw data files are excluded from this git repository to stay within GitHub's size limits.
> All data below can be freely re-downloaded from public databases. This document serves as the
> **Data Availability** reference for manuscript submission.

---

## 1. TCGA Gene Expression Data (GDC Portal)

### Files Excluded
- `research/raw_data/GDCdata/` (all cancer types, ~11 GB total)
  - TCGA-BRCA (4.4 GB)
  - TCGA-UCEC (2.3 GB)
  - TCGA-OV (1.7 GB)
  - TCGA-LIHC (1.7 GB)
  - TCGA-CESC (1.2 GB)
  - TCGA-LUAD (40 MB)

- `research/raw_data/data/TCGA_expression/COAD/` (~2.3 GB)
  - 524 sample-level `*_gene_counts.tsv` files
  - `tcga_coad_expression.RData` (288 MB, R serialized object)

### What These Are
Harmonized **STAR gene-level counts** from TCGA RNA-seq data (GDC workflow v28.0).
Each `.tsv` file contains gene expression counts for one tumor sample.

### How to Re-download

**Option A: GDC Data Portal (Web)**
1. Go to https://portal.gdc.cancer.gov/
2. Select "Repository" → Choose project (e.g., TCGA-BRCA)
3. Filter: Data Category = "Transcriptome Profiling", Data Type = "Gene Expression Quantification", Workflow Type = "HTSeq - Counts" or "STAR - Counts"
4. Add to Cart → Download with GDC Data Transfer Tool

**Option B: GDC Command-line Client (`gdc-client`)**
```bash
# Install gdc-client from https://gdc.cancer.gov/access-data/gdc-data-transfer-tool
# Example for TCGA-BRCA:
gdc-client download -m <manifest.txt>
```

**Option C: TCGAbiolinks (R package)**
```r
library(TCGAbiolinks)
query <- GDCquery(project = "TCGA-BRCA",
                  data.category = "Transcriptome Profiling",
                  data.type = "Gene Expression Quantification",
                  workflow.type = "STAR - Counts")
GDCdownload(query)
data <- GDCprepare(query)
```

### Reference
- GDC Documentation: https://docs.gdc.cancer.gov/Data_Portal/Users_guide/Getting_Started/

---

## 2. TCGA Pan-Cancer RSEM TPM Matrix

### File Excluded
- `research/raw_data/SMC5_6_pancan/tcga_RSEM_gene_tpm.gz` (706 MB)

### What This Is
Pan-cancer (33 TCGA cancer types) **RSEM-normalized TPM** (transcripts per million) matrix.
Rows = genes, Columns = samples.

### How to Re-download

**Source: UCSC Xena PanCanAtlas**
- Direct URL: https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.PANCAN.sample_map%2FHiSeqV2.gz
- Or browse: https://xenabrowser.net/datapages/ → TCGA Pan-Cancer Atlas

**Alternative: UCSC Xena command line**
```bash
wget https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.PANCAN.sample_map%2FHiSeqV2.gz -O tcga_RSEM_gene_tpm.gz
```

### Reference
- Weinhold et al., Pan-cancer analysis of advanced oncology clinical trials reveals the landscape of immune checkpoint inhibition. Nat Med. 2024.

---

## 3. TCGA Clinical Phenotype Table

### File Excluded
- `research/raw_data/SMC5_6_pancan/TCGA_phenotype_denseDataOnlyDownload.tsv.gz` (60 KB)

### Source
**UCSC Xena TCGA Phenotype**
- URL: https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.PANCAN.sample_map%2FSample_map.zip
- Alternative: https://tcga.xenahubs.net

---

## 4. GENCODE Annotation (Gene Probability Map)

### File Excluded
- `research/raw_data/SMC5_6_pancan/gencode.v23.annotation.gene.probemap` (3.1 MB)

### Source
**GENCODE v23 (GRCh38)**
- Main site: https://www.gencodegenes.org/human/release_23.html
- Direct FTP: ftp://ftp.ebi.ac.uk/pub/databases/gencode/GCODE_human/release_23/gencode.v23.annotation.gtf.gz
- The probemap can be generated from the GTF using RSEM's `rsem-generate-probemap` or similar tools.

---

## 5. Human Reference Proteome (NCBI GRCh38)

### File Excluded
- `research/evolution/smc_evolution/data/proteomes/GCF_000001405.39_GRCh38.p13_protein.faa` (82 MB)

### What This Is
NCBI RefSeq human protein sequences from **GRCh38.p13** release.
Used as reference database for phylogenetic and evolutionary analysis of SMC5/6 complex proteins.

### How to Re-download

**Source: NCBI Genome Database**
```bash
# NCBI Datasets CLI
datasets download genome accession GCF_000001405.39 --include protein
unzip ncbi_dataset.zip
# Or direct FTP:
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_protein.faa.gz
gunzip GCF_000001405.39_GRCh38.p13_protein.faa.gz
```

- Web: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.39/

### Reference
- NCBI Genome Assembly: GRCh38.p13 (human)

---

## 6. Nested Repository: SMCevolution

### Directory Excluded
- `research/evolution/SMCevolution/` (234 MB, independent git repo)

### Description
Contains phylogenetic analysis pipeline for SMC protein family evolution across eukaryotes.
Includes IQ-TREE alignments, HMM profiles, and intermediate results.

### Status
This is a standalone repository with its own `.git/`. It is excluded from the main repository
to avoid nested git issues. If needed, it can be managed independently or integrated via git submodule.

---

## Summary Table

| Data | Size | Source | License |
|------|------|--------|---------|
| GDC TCGA gene_counts (6 cancers) | ~11 GB | [GDC Portal](https://portal.gdc.cancer.gov/) | TCGA open access |
| TCGA-COAD expression (tsv + RData) | ~2.3 GB | [GDC Portal](https://portal.gdc.cancer.gov/) | TCGA open access |
| TCGA PanCan RSEM TPM matrix | 706 MB | [UCSC Xena](https://xenabrowser.net/) | Open access |
| TCGA phenotype table | 60 KB | [UCSC Xena](https://tcga.xenahubs.net) | Open access |
| GENCODE v23 probemap | 3.1 MB | [GENCODE](https://www.gencodegenes.org/) | Academic use |
| Human proteome GRCh38.p13 | 82 MB | [NCBI Genome](https://www.ncbi.nlm.nih.gov/genome/) | Public domain |

---

## Data Availability Statement (for manuscript)

> All code used in this study is publicly available at:
> https://github.com/mingeric97-ai/1-SMC56
>
> Raw genomic data (TCGA gene expression counts, Pan-Cancer matrices) were obtained from
> publicly available databases including the Genomic Data Commons (GDC) Portal
> (https://portal.gdc.cancer.gov/) and UCSC Xena (https://xenabrowser.net/).
> Detailed download instructions are provided in `research/README_DATA.md`.
> Protein sequence data were sourced from NCBI RefSeq (GRCh38.p13).
> No patient-identifiable information was used or generated in this study.
