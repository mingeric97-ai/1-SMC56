## ============================================================
## 01_fetch_tcga.R
## P0: Fetch TCGA pan-cancer data via TCGAbiolinks
## Sources:
##   - GDC Portal (https://portal.gdc.cancer.gov)
##   - TCGAbiolinks v2.x (Colaprico et al., Nucleic Acids Res 2016)
## ============================================================

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
})

BASE  <- "/Users/mingsmacbook/Desktop/20260604Test/pipeline_pub"
CACHE <- file.path(BASE, "output", "tcga_cache")
dir.create(CACHE, recursive=TRUE, showWarnings=FALSE)

SMC56_GENES <- c("SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1")

## TCGA cancer codes with n>=100 and OS typically available
CANCER_CODES <- c(
  "TCGA-BLCA","TCGA-BRCA","TCGA-CESC","TCGA-COAD","TCGA-ESCA",
  "TCGA-GBM", "TCGA-HNSC","TCGA-KIRC","TCGA-KIRP","TCGA-LAML",
  "TCGA-LGG", "TCGA-LIHC","TCGA-LUAD","TCGA-LUSC","TCGA-OV",
  "TCGA-PAAD","TCGA-PRAD","TCGA-READ","TCGA-SARC","TCGA-SKCM",
  "TCGA-STAD","TCGA-THCA","TCGA-UCEC","TCGA-UVM"
)

## ── fetch_tcga(): download expr + clinical + mut + CNA for one cancer ──────
fetch_tcga <- function(cancer_code, force_download=FALSE) {
  code_short <- sub("TCGA-","",cancer_code)
  out_file   <- file.path(CACHE, paste0(code_short, "_data.rds"))

  if (file.exists(out_file) && !force_download) {
    message(sprintf("  [%s] Loading from cache.", code_short))
    return(readRDS(out_file))
  }

  message(sprintf("\n[%s] Fetching from GDC …", code_short))
  result <- list(cancer=code_short)

  ## ── A. Expression (STAR counts → FPKM) ──────────────────────────────────
  tryCatch({
    q_expr <- GDCquery(
      project      = cancer_code,
      data.category= "Transcriptome Profiling",
      data.type    = "Gene Expression Quantification",
      workflow.type= "STAR - Counts",
      sample.type  = "Primary Tumor"
    )
    GDCdownload(q_expr, method="api", directory=file.path(CACHE,"GDCdata"))
    se <- GDCprepare(q_expr, directory=file.path(CACHE,"GDCdata"))

    # extract FPKM-UQ; fall back to counts if absent
    if ("fpkm_uq_unstrand" %in% names(assays(se))) {
      expr_mat <- assay(se, "fpkm_uq_unstrand")
    } else {
      expr_mat <- assay(se, "unstranded")
    }
    # subset to SMC5/6 genes
    gene_names <- rowData(se)$gene_name
    idx  <- which(gene_names %in% SMC56_GENES)
    expr_sub <- expr_mat[idx, , drop=FALSE]
    rownames(expr_sub) <- gene_names[idx]
    result$expr <- log2(expr_sub + 1)   # log2(FPKM+1) or log2(count+1)
    message(sprintf("  expr: %d genes × %d samples", nrow(expr_sub), ncol(expr_sub)))
  }, error=function(e) message(sprintf("  expr FAILED: %s", e$message)))

  ## ── B. Clinical (OS, PFS, age, stage, gender) ────────────────────────────
  tryCatch({
    q_clin <- GDCquery(
      project      = cancer_code,
      data.category= "Clinical",
      data.type    = "Clinical Supplement",
      data.format  = "BCR Biotab"
    )
    GDCdownload(q_clin, directory=file.path(CACHE,"GDCdata"))
    clin_list <- GDCprepare(q_clin, directory=file.path(CACHE,"GDCdata"))

    # pull patient-level table
    clin_df <- NULL
    for (nm in names(clin_list)) {
      df <- clin_list[[nm]]
      if (!is.null(df) && any(grepl("bcr_patient_barcode", colnames(df)))) {
        clin_df <- df; break
      }
    }
    if (!is.null(clin_df)) {
      keep_cols <- intersect(
        c("bcr_patient_barcode","vital_status","days_to_death",
          "days_to_last_followup","age_at_initial_pathologic_diagnosis",
          "clinical_stage","pathologic_stage","gender","race",
          "days_to_new_tumor_event_after_initial_treatment"),
        colnames(clin_df))
      clin_df <- clin_df[, keep_cols, drop=FALSE]
      # compute OS_time and OS_event
      clin_df$OS_time <- as.numeric(ifelse(
        !is.na(clin_df$days_to_death) & clin_df$days_to_death != "[Not Applicable]",
        clin_df$days_to_death, clin_df$days_to_last_followup))
      clin_df$OS_event <- as.integer(clin_df$vital_status == "Dead")
      clin_df <- clin_df[!is.na(clin_df$OS_time) & clin_df$OS_time > 0, ]
      result$clinical <- clin_df
      message(sprintf("  clinical: %d patients, OS missing=%.1f%%",
                      nrow(clin_df), mean(is.na(clin_df$OS_time))*100))
    }
  }, error=function(e) message(sprintf("  clinical FAILED: %s", e$message)))

  ## ── C. Somatic Mutations (MuTect2) ───────────────────────────────────────
  tryCatch({
    q_mut <- GDCquery(
      project      = cancer_code,
      data.category= "Simple Nucleotide Variation",
      data.type    = "Masked Somatic Mutation",
      workflow.type= "Aliquot Ensemble Somatic Variant Merging and Masking",
      sample.type  = "Primary Tumor"
    )
    GDCdownload(q_mut, directory=file.path(CACHE,"GDCdata"))
    mut_df <- GDCprepare(q_mut, directory=file.path(CACHE,"GDCdata"))
    # filter to SMC5/6 genes and PASS filter
    mut_sub <- mut_df %>%
      filter(Hugo_Symbol %in% SMC56_GENES,
             FILTER == "PASS" | is.na(FILTER)) %>%
      select(Tumor_Sample_Barcode, Hugo_Symbol,
             Variant_Classification, Variant_Type,
             HGVSp_Short, t_depth, t_alt_count,
             IMPACT, SIFT, PolyPhen) %>%
      mutate(patient = substr(Tumor_Sample_Barcode, 1, 12))
    result$mutations <- mut_sub
    message(sprintf("  mutations: %d SMC5/6 variants in %d patients",
                    nrow(mut_sub), n_distinct(mut_sub$patient)))
  }, error=function(e) message(sprintf("  mutations FAILED: %s", e$message)))

  ## ── D. CNA (GISTIC 2-level calls) ────────────────────────────────────────
  tryCatch({
    q_cna <- GDCquery(
      project      = cancer_code,
      data.category= "Copy Number Variation",
      data.type    = "Gene Level Copy Number",
      workflow.type= "ABSOLUTE LCN",
      sample.type  = "Primary Tumor"
    )
    GDCdownload(q_cna, directory=file.path(CACHE,"GDCdata"))
    cna_se <- GDCprepare(q_cna, directory=file.path(CACHE,"GDCdata"))
    cna_mat <- assay(cna_se)
    g_names <- rowData(cna_se)$gene_name
    cna_sub <- cna_mat[which(g_names %in% SMC56_GENES), , drop=FALSE]
    rownames(cna_sub) <- g_names[which(g_names %in% SMC56_GENES)]
    result$cna <- cna_sub
    message(sprintf("  CNA: %d genes × %d samples", nrow(cna_sub), ncol(cna_sub)))
  }, error=function(e) message(sprintf("  CNA FAILED: %s", e$message)))

  ## ── Skip if OS missing >30% ───────────────────────────────────────────────
  if (!is.null(result$clinical)) {
    pct_missing <- mean(is.na(result$clinical$OS_time))
    n_patients  <- nrow(result$clinical)
    if (n_patients < 100 || pct_missing > 0.30) {
      message(sprintf("  SKIP: n=%d, OS_missing=%.0f%%", n_patients, pct_missing*100))
      return(NULL)
    }
  }

  saveRDS(result, out_file)
  message(sprintf("  [%s] Saved to cache.", code_short))
  return(result)
}

## ── Run all cancers ──────────────────────────────────────────────────────────
if (!interactive()) {
  message("=== Fetching TCGA pan-cancer data ===")
  message("Source: GDC Portal (https://portal.gdc.cancer.gov)")
  message("Method: TCGAbiolinks::GDCquery/GDCdownload/GDCprepare")
  message(sprintf("Target genes: %s", paste(SMC56_GENES, collapse=", ")))
  message(sprintf("Cancer codes: %d", length(CANCER_CODES)))

  all_data <- list()
  for (cc in CANCER_CODES) {
    tryCatch(
      { all_data[[cc]] <- fetch_tcga(cc) },
      error=function(e) message(sprintf("  ERROR [%s]: %s", cc, e$message))
    )
  }
  valid <- Filter(Negate(is.null), all_data)
  message(sprintf("\nFetched %d/%d cancer types successfully", length(valid), length(CANCER_CODES)))
  saveRDS(valid, file.path(CACHE, "all_tcga_data.rds"))
}
