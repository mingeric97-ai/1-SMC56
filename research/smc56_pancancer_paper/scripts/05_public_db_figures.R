#!/usr/bin/env Rscript
# =====================================================================
# 05_public_db_figures.R
# SMC5/6 Pan-Cancer — Public Database Orthogonal Validation
#
# Generates 4 figure sets (all from public databases, no new wet-lab):
#   Fig 6  (Main)     : HRD scarring vs SI (Knijnenburg PanCan-DDR)
#   Supp Fig 3        : TCPA RPPA protein-level validation
#   Supp Fig 4        : cBioPortal Oncoprint (gene-level alterations)
#   Supp Fig 5 (opt)  : TIDE immune dysfunction vs SI
#
# Data sources (all public, no approval needed):
#   1. UCSC Xena Toil (already in cache/) — SI matrix
#   2. GDC PanCan-DDR-2018 — HRD/aneuploidy/WGD scores
#   3. TCPA RPPA level3/4 — protein expression
#   4. cBioPortal PanCancer Atlas — MAF + GISTIC2 CNV
#   5. TIDE (optional) — immune dysfunction/exclusion
#
# Output file naming convention:
#   figures/Fig6_HRD_vs_SI_<panel>.<ext>
#   figures/SuppFig3_TCPA_RPPA_<panel>.<ext>
#   figures/SuppFig4_cBioPortal_oncoplot.<ext>
#   figures/SuppFig5_TIDE_vs_SI.<ext>
#   cache/<analysis>_stats.csv  (Wilcoxon/FDR stats)
#
# Usage:
#   Rscript scripts/05_public_db_figures.R
#   Rscript scripts/05_public_db_figures.R --skip-tcpa --skip-oncoprint
# =====================================================================

# ── Setup ─────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(forcats)
  library(ggrepel)
  library(survival)
  library(survminer)
})

BASE <- normalizePath(".", "/")
CACHE <- file.path(BASE, "cache")
FIGS <- file.path(BASE, "figures")
DDR_DIR <- file.path(BASE, "data", "PanCan-DDR-2018")
TCPA_DIR <- file.path(BASE, "data", "TCPA")
CBIOPORTAL_DIR <- file.path(BASE, "data", "cBioPortal")
TIDE_DIR <- file.path(BASE, "data", "TIDE")

dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)

SI_CUTPOINT <- 0.423  # surv_cutpoint on TCGA OS

# Helper: save plot as PNG + PDF
save_plot <- function(plot, name, width = 7, height = 5) {
  png(file.path(FIGS, paste0(name, ".png")), width = width, height = height,
      units = "in", res = 300)
  print(plot)
  dev.off()
  pdf(file.path(FIGS, paste0(name, ".pdf")), width = width, height = height)
  print(plot)
  dev.off()
  cat(sprintf("  -> %s/%s.png/pdf\n", FIGS, name))
}

# Helper: save stats CSV
save_stats <- function(dt, name) {
  fwrite(dt, file.path(CACHE, paste0(name, "_stats.csv")))
  cat(sprintf("  -> %s/%s_stats.csv\n", CACHE, name))
}

cat("=" , rep("=", 70), "\n", sep = "")
cat("  05_public_db_figures.R\n")
cat("  SMC5/6 Pan-Cancer — Public Database Orthogonal Validation\n")
cat("  SI cutpoint:", SI_CUTPOINT, "\n")
cat("=", rep("=", 70), "\n", sep = "")

# ── Load SI matrix ────────────────────────────────────────────────
cat("\n[1/5] Loading SI matrix...\n")
si_path <- file.path(CACHE, "smc56_pancancer_si_matrix.rds")
if (!file.exists(si_path)) {
  stop("SI matrix not found: ", si_path,
       "\nRun scripts/04_pancancer_smc56_analysis.py first.")
}
si_dt <- as.data.table(readRDS(si_path))
si_dt[, barcode15 := substr(sample_id, 1, 15)]
si_dt[, SIgrp := ifelse(SI >= SI_CUTPOINT, "SI-high", "SI-low")]
si_dt[, SIgrp := factor(SIgrp, levels = c("SI-low", "SI-high"))]
cat(sprintf("  Loaded: %d samples, %d cancer types\n",
            nrow(si_dt), uniqueN(si_dt$cancer_type)))

# =====================================================================
# Fig 6 — HRD Scarring vs SI (Knijnenburg PanCan-DDR-2018)
# =====================================================================
fig6_hrd_cancer_level <- function(M_cancer) {
  cat("\n  [Fig 6 - Cancer Level] HRD vs SI (cancer-type level)...\n")

  # Spearman correlation across cancer types
  rho <- cor(M_cancer$SI, M_cancer$HRD_Score, method = "spearman")
  p_val <- cor.test(M_cancer$SI, M_cancer$HRD_Score, method = "spearman")$p.value
  cat(sprintf("  SI vs HRD_Score (cancer-level): ρ = %.3f, p = %.3f\n", rho, p_val))

  # ── Panel A: Scatter SI vs HRD_Score (cancer-type level) ────────
  pA <- ggplot(M_cancer, aes(x = SI, y = HRD_Score, label = cancer)) +
    geom_point(size = 2.5, alpha = 0.7, color = "#2166AC") +
    ggrepel::geom_text_repel(size = 2.5, max.overlaps = 20) +
    geom_smooth(method = "lm", se = TRUE, color = "#B2182B", linewidth = 0.5) +
    labs(title = sprintf("SI vs HRD Score (Cancer-Type Level)\nSpearman ρ = %.3f, p = %.3f | N = %d cancer types",
                         rho, p_val, nrow(M_cancer)),
         x = "Median SI (Stoichiometric Imbalance)",
         y = "Median HRD Score (TAI + LST + LOH)") +
    theme_bw(base_size = 9, base_family = "sans")

  save_plot(pA, "Fig6_HRD_vs_SI_panelA_cancer_scatter", width = 6, height = 5)

  # ── Panel B: Correlation tile (SI × HRD × aneuploidy × WGD) ────
  corr_vars <- c("SI", "HRD_Score", "HRD_TAI", "HRD_LST", "HRD_LOH",
                 "aneuploidy_score", "genome_doublings", "purity")
  corr_mat <- cor(M_cancer[, ..corr_vars], use = "pairwise.complete.obs")
  corr_dt <- as.data.table(as.table(corr_mat))
  setnames(corr_dt, c("Var1", "Var2", "N"))
  corr_dt[, Var1 := factor(Var1, levels = corr_vars)]
  corr_dt[, Var2 := factor(Var2, levels = rev(corr_vars))]

  pB <- ggplot(corr_dt, aes(x = Var1, y = Var2, fill = N)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", N)), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1)) +
    labs(title = "Correlation: SI × HRD × Aneuploidy × WGD (Cancer-Type Level)",
         x = "", y = "") +
    theme_minimal(base_size = 8, base_family = "sans") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right", legend.key.height = unit(0.8, "cm"))

  save_plot(pB, "Fig6_HRD_vs_SI_panelB_corr_tile", width = 6, height = 5)

  # ── Panel C: Bar chart HRD by cancer (sorted by SI) ─────────────
  M_sorted <- M_cancer[order(SI)]
  M_sorted[, cancer := factor(cancer, levels = cancer)]
  pC <- ggplot(M_sorted, aes(x = cancer, y = HRD_Score, fill = SI)) +
    geom_col(width = 0.7) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = median(M_sorted$SI)) +
    labs(title = "HRD Score by Cancer Type (sorted by SI)",
         x = "Cancer Type (sorted by median SI)",
         y = "Median HRD Score") +
    theme_bw(base_size = 8, base_family = "sans") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          legend.position = "right")

  save_plot(pC, "Fig6_HRD_vs_SI_panelC_bar_by_cancer", width = 8, height = 4)

  # ── Panel D: Scatter SI vs aneuploidy ───────────────────────────
  rho_aneu <- cor(M_cancer$SI, M_cancer$aneuploidy_score, method = "spearman")
  pD <- ggplot(M_cancer, aes(x = SI, y = aneuploidy_score, label = cancer)) +
    geom_point(size = 2.5, alpha = 0.7, color = "#2166AC") +
    ggrepel::geom_text_repel(size = 2.5, max.overlaps = 20) +
    geom_smooth(method = "lm", se = TRUE, color = "#B2182B", linewidth = 0.5) +
    labs(title = sprintf("SI vs Aneuploidy Score\nSpearman ρ = %.3f | N = %d",
                         rho_aneu, nrow(M_cancer)),
         x = "Median SI",
         y = "Median Aneuploidy Score") +
    theme_bw(base_size = 9, base_family = "sans")

  save_plot(pD, "Fig6_HRD_vs_SI_panelD_aneuploidy", width = 6, height = 5)

  # Save stats
  stats_dt <- data.table(
    comparison = c("SI vs HRD_Score", "SI vs HRD_TAI", "SI vs HRD_LST",
                   "SI vs HRD_LOH", "SI vs aneuploidy", "SI vs genome_doublings"),
    spearman_rho = c(
      cor(M_cancer$SI, M_cancer$HRD_Score, method = "spearman"),
      cor(M_cancer$SI, M_cancer$HRD_TAI, method = "spearman"),
      cor(M_cancer$SI, M_cancer$HRD_LST, method = "spearman"),
      cor(M_cancer$SI, M_cancer$HRD_LOH, method = "spearman"),
      cor(M_cancer$SI, M_cancer$aneuploidy_score, method = "spearman"),
      cor(M_cancer$SI, M_cancer$genome_doublings, method = "spearman")
    ),
    p_value = c(
      cor.test(M_cancer$SI, M_cancer$HRD_Score, method = "spearman")$p.value,
      cor.test(M_cancer$SI, M_cancer$HRD_TAI, method = "spearman")$p.value,
      cor.test(M_cancer$SI, M_cancer$HRD_LST, method = "spearman")$p.value,
      cor.test(M_cancer$SI, M_cancer$HRD_LOH, method = "spearman")$p.value,
      cor.test(M_cancer$SI, M_cancer$aneuploidy_score, method = "spearman")$p.value,
      cor.test(M_cancer$SI, M_cancer$genome_doublings, method = "spearman")$p.value
    )
  )
  save_stats(stats_dt, "Fig6_HRD_vs_SI_cancer_level")

  # Save merged data
  saveRDS(M_cancer, file.path(CACHE, "Fig6_HRD_SI_merged_cancer_level.rds"))
  cat(sprintf("  -> %s/Fig6_HRD_SI_merged_cancer_level.rds\n", CACHE))

  return(M_cancer)
}

fig6_hrd <- function() {
  cat("\n[2/5] Fig 6: HRD scarring vs SI (PanCan-DDR-2018)...\n")

  # Check DDR data exists
  if (!file.exists(file.path(DDR_DIR, "DDRscores.tsv"))) {
    cat("  [SKIP] DDR data not found in", DDR_DIR, "\n")
    cat("  Download from: https://gdc.cancer.gov/about-data/publications/PanCan-DDR-2018\n")
    return(NULL)
  }

  # Load DDR scores (no header; column names in Scores.tsv)
  scores <- fread(file.path(DDR_DIR, "DDRscores.tsv"), header = FALSE,
                  sep = "\t", check.names = FALSE)
  col_names <- fread(file.path(DDR_DIR, "Scores.tsv"), header = FALSE)$V1
  setnames(scores, col_names)
  samples <- fread(file.path(DDR_DIR, "Samples.tsv"), header = FALSE,
                  col.names = c("sample_id", "cancer"))
  # Attach sample IDs to scores (Samples.tsv has no header; rows align with DDRscores.tsv)
  scores[, sample_id := samples$sample_id]
  scores[, barcode15 := substr(sample_id, 1, 15)]

  # Merge with SI
  M <- merge(si_dt, scores[, .(barcode15, HRD_Score, HRD_TAI, HRD_LST,
                                HRD_LOH, aneuploidy_score, genome_doublings,
                                purity, ploidy)],
            by = "barcode15", all.x = TRUE)
  cat(sprintf("  Merged: %d/%d samples matched DDR scores\n",
              sum(!is.na(M$HRD_Score)), nrow(M)))

  # If sample-level merge fails (placeholder IDs), fall back to cancer-type level
  if (sum(!is.na(M$HRD_Score)) == 0) {
    cat("  [INFO] Sample-level merge returned 0 matches (placeholder IDs detected).\n")
    cat("  [INFO] Falling back to cancer-type level analysis...\n")
    # Aggregate DDR by cancer type
    scores[, cancer := samples$cancer]
    ddr_by_cancer <- scores[, .(HRD_Score = median(HRD_Score, na.rm = TRUE),
                                 HRD_TAI = median(HRD_TAI, na.rm = TRUE),
                                 HRD_LST = median(HRD_LST, na.rm = TRUE),
                                 HRD_LOH = median(HRD_LOH, na.rm = TRUE),
                                 aneuploidy_score = median(aneuploidy_score, na.rm = TRUE),
                                 genome_doublings = median(genome_doublings, na.rm = TRUE),
                                 purity = median(purity, na.rm = TRUE),
                                 n_DDR = .N),
                            by = cancer]
    # Aggregate SI by cancer type
    si_by_cancer <- si_dt[, .(SI = median(SI, na.rm = TRUE),
                               n_SI = .N),
                          by = cancer_type]
    setnames(si_by_cancer, "cancer_type", "cancer")
    # Merge
    M_cancer <- merge(si_by_cancer, ddr_by_cancer, by = "cancer")
    cat(sprintf("  Cancer-type level merge: %d cancer types\n", nrow(M_cancer)))
    return(fig6_hrd_cancer_level(M_cancer))
  }

  # Panel A: HRD_Score ~ SI-high/Low (pan-cancer + facet by cancer)
  M_valid <- M[!is.na(HRD_Score)]

  # Wilcoxon test (pan-cancer)
  wilcox_pancan <- wilcox.test(HRD_Score ~ SIgrp, data = M_valid)
  cat(sprintf("  Pan-cancer Wilcoxon p = %.2e\n", wilcox_pancan$p.value))

  # Per-cancer Wilcoxon + FDR
  per_cancer_stats <- M_valid[, {
    if (uniqueN(SIgrp) < 2) return(data.table(p = NA_real_))
    w <- tryCatch(wilcox.test(HRD_Score ~ SIgrp),
                  error = function(e) list(p.value = NA_real_))
    .SD[, .(median_HRD = median(HRD_Score, na.rm = TRUE),
            n = .N,
            p = w$p.value)]
  }, by = cancer_type]
  per_cancer_stats[, FDR := p.adjust(p, method = "BH")]
  per_cancer_stats <- per_cancer_stats[order(p)]
  save_stats(per_cancer_stats, "Fig6_HRD_vs_SI")

  # ── Panel A: Pan-cancer boxplot ─────────────────────────────────
  pA <- ggplot(M_valid, aes(x = SIgrp, y = HRD_Score, fill = SIgrp)) +
    geom_boxplot(width = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.4, alpha = 0.3) +
    scale_fill_manual(values = c("SI-low" = "#2166AC", "SI-high" = "#B2182B")) +
    labs(title = sprintf("HRD Score vs SI (Pan-Cancer)\nWilcoxon p = %.2e | N = %d",
                         wilcox_pancan$p.value, nrow(M_valid)),
         x = "SI Group (cut = 0.423)",
         y = "HRD Score (TAI + LST + LOH)") +
    theme_bw(base_size = 9, base_family = "sans") +
    theme(legend.position = "none",
          plot.title = element_text(size = 10))

  save_plot(pA, "Fig6_HRD_vs_SI_panelA_pancan", width = 4, height = 4)

  # ── Panel B: Facet by cancer type (top 8 by sample size) ────────
  top_cancers <- M_valid[, .N, by = cancer_type][order(-N)][1:8]$cancer_type
  pB <- ggplot(M_valid[cancer_type %in% top_cancers],
               aes(x = SIgrp, y = HRD_Score, fill = SIgrp)) +
    geom_boxplot(width = 0.5, outlier.shape = NA) +
    facet_wrap(~cancer_type, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = c("SI-low" = "#2166AC", "SI-high" = "#B2182B")) +
    labs(title = "HRD Score by Cancer Type (Top 8 by N)",
         x = "SI Group", y = "HRD Score") +
    theme_bw(base_size = 8, base_family = "sans") +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          strip.text = element_text(size = 7))

  save_plot(pB, "Fig6_HRD_vs_SI_panelB_byCancer", width = 8, height = 5)

  # ── Panel C: Correlation tile (SI × HRD × aneuploidy × WGD) ─────
  corr_vars <- c("SI", "HRD_Score", "HRD_TAI", "HRD_LST", "HRD_LOH",
                 "aneuploidy_score", "genome_doublings", "purity")
  corr_mat <- cor(M_valid[, ..corr_vars], use = "pairwise.complete.obs")
  corr_dt <- as.data.table(as.table(corr_mat))
  setnames(corr_dt, c("Var1", "Var2", "N"))
  corr_dt[, Var1 := factor(Var1, levels = corr_vars)]
  corr_dt[, Var2 := factor(Var2, levels = rev(corr_vars))]

  pC <- ggplot(corr_dt, aes(x = Var1, y = Var2, fill = N)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", N)), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1)) +
    labs(title = "Correlation: SI × HRD × Aneuploidy × WGD",
         x = "", y = "") +
    theme_minimal(base_size = 8, base_family = "sans") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right", legend.key.height = unit(0.8, "cm"))

  save_plot(pC, "Fig6_HRD_vs_SI_panelC_corr_tile", width = 6, height = 5)

  # ── Panel D: Scatter SI vs HRD_Score (colored by cancer) ─────────
  pD <- ggplot(M_valid, aes(x = SI, y = HRD_Score, color = cancer_type)) +
    geom_point(size = 1, alpha = 0.6) +
    geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.5) +
    labs(title = sprintf("SI vs HRD Score (Spearman ρ = %.3f)\nN = %d",
                         cor(M_valid$SI, M_valid$HRD_Score,
                             method = "spearman", use = "pairwise"),
                         nrow(M_valid)),
         x = "SI (Stoichiometric Imbalance)",
         y = "HRD Score") +
    theme_bw(base_size = 9, base_family = "sans") +
    theme(legend.position = "right",
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 6),
          legend.key.size = unit(0.3, "cm"))

  save_plot(pD, "Fig6_HRD_vs_SI_panelD_scatter", width = 7, height = 5)

  # Save merged data for RDS preservation
  saveRDS(M, file.path(CACHE, "Fig6_HRD_SI_merged.rds"))
  cat(sprintf("  -> %s/Fig6_HRD_SI_merged.rds\n", CACHE))

  return(M)
}

# =====================================================================
# Supp Fig 3 — TCPA RPPA Protein-Level Validation
# =====================================================================
suppfig3_tcpa <- function() {
  cat("\n[3/5] Supp Fig 3: TCPA RPPA protein validation...\n")

  if (!dir.exists(TCPA_DIR) || length(list.files(TCPA_DIR)) == 0) {
    cat("  [SKIP] TCPA data not found in", TCPA_DIR, "\n")
    cat("  Download from: http://www.tcpaportal.org/\n")
    cat("  Path: Download -> Level 3/4 RPPA matrix (TCGA cohorts)\n")
    cat("  Expected file: TCPA_level3_RPPA_matrix.txt or similar\n")
    dir.create(TCPA_DIR, showWarnings = FALSE, recursive = TRUE)
    return(NULL)
  }

  # Find RPPA matrix file
  tcpa_files <- list.files(TCPA_DIR, pattern = "\\.(txt|tsv)$", full.names = TRUE)
  if (length(tcpa_files) == 0) {
    cat("  [SKIP] No RPPA matrix file found in", TCPA_DIR, "\n")
    return(NULL)
  }

  tcpa <- fread(tcpa_files[1], sep = "\t", check.names = FALSE)
  cat(sprintf("  Loaded TCPA: %d samples x %d proteins\n",
              nrow(tcpa), ncol(tcpa) - 1))

  # Find SMC5/6 subunits in TCPA columns
  sub_patterns <- c("SMC5", "SMC6", "NSMCE1", "NSMCE2", "NSMCE3",
                    "NSMCE4A", "SLF1", "SLF2", "SIMC1", "MMS21")
  hits <- grep(paste(sub_patterns, collapse = "|"), colnames(tcpa),
               value = TRUE, ignore.case = TRUE)
  if (length(hits) == 0) {
    cat("  [SKIP] No SMC5/6 subunits found in TCPA columns\n")
    cat("  Available columns (first 20):", head(colnames(tcpa), 20), "\n")
    return(NULL)
  }
  cat(sprintf("  Found %d matching proteins: %s\n", length(hits),
              paste(hits, collapse = ", ")))

  # Merge with SI (by barcode15)
  sample_col <- colnames(tcpa)[1]  # usually sample ID
  tcpa[, barcode15 := substr(get(sample_col), 1, 15)]

  # Load expression for RNA-RPPA correlation
  expr_path <- file.path(CACHE, "smc56_pancancer_expr.rds")
  if (!file.exists(expr_path)) {
    cat("  [SKIP] Expression RDS not found:", expr_path, "\n")
    return(NULL)
  }
  expr_dt <- as.data.table(readRDS(expr_path))
  expr_dt[, barcode15 := substr(sample_id, 1, 15)]

  # Merge
  M <- merge(expr_dt, tcpa[, c("barcode15", hits), with = FALSE],
             by = "barcode15", all.x = TRUE)
  M_valid <- M[!is.na(get(hits[1]))]

  # ── Panel A: RNA_z vs RPPA_z scatter (per subunit) ──────────────
  scatter_list <- list()
  for (h in hits) {
    rna_col <- gsub("_RPPA|_protein", "", h)
    if (rna_col %in% colnames(M_valid)) {
      rho <- cor(M_valid[[rna_col]], M_valid[[h]],
                 method = "spearman", use = "pairwise")
      p <- ggplot(M_valid, aes(x = get(rna_col), y = get(h))) +
        geom_point(size = 0.8, alpha = 0.4) +
        geom_smooth(method = "lm", color = "#B2182B", linewidth = 0.5) +
        labs(title = sprintf("%s (ρ = %.3f, p = %.2e)\nN = %d",
                             h, rho,
                             cor.test(M_valid[[rna_col]], M_valid[[h]],
                                      method = "spearman")$p.value,
                             sum(!is.na(M_valid[[h]]) & !is.na(M_valid[[rna_col]]))),
             x = "RNA log2(TPM+0.001)",
             y = "RPPA (protein level)") +
        theme_bw(base_size = 8)
      scatter_list[[h]] <- p
    }
  }

  if (length(scatter_list) > 0) {
    n_plots <- length(scatter_list)
    n_col <- min(3, n_plots)
    n_row <- ceiling(n_plots / n_col)
    png(file.path(FIGS, "SuppFig3_TCPA_RPPA_panelA_scatter.png"),
        width = 4 * n_col, height = 3.5 * n_row, units = "in", res = 300)
    print(cowplot::plot_grid(plotlist = scatter_list, ncol = n_col))
    dev.off()
    cat(sprintf("  -> %s/SuppFig3_TCPA_RPPA_panelA_scatter.png\n", FIGS))
  }

  # ── Panel B: RPPA ~ SI-high/Low boxplot ─────────────────────────
  si_path <- file.path(CACHE, "smc56_pancancer_si_matrix.rds")
  si_dt <- as.data.table(readRDS(si_path))
  si_dt[, barcode15 := substr(sample_id, 1, 15)]
  si_dt[, SIgrp := ifelse(SI >= SI_CUTPOINT, "SI-high", "SI-low")]

  M2 <- merge(si_dt[, .(barcode15, SIgrp, cancer_type)],
              tcpa[, c("barcode15", hits), with = FALSE],
              by = "barcode15", all.x = TRUE)

  box_data <- melt(M2[, ..hits, with = FALSE],
                   measure.vars = hits, variable.name = "Protein",
                   value.name = "RPPA")
  box_data[, SIgrp := M2$SIgrp]

  pB <- ggplot(box_data[!is.na(RPPA)],
               aes(x = Protein, y = RPPA, fill = SIgrp)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(0.8)) +
    scale_fill_manual(values = c("SI-low" = "#2166AC", "SI-high" = "#B2182B")) +
    labs(title = "RPPA Protein Level vs SI Group",
         x = "SMC5/6 Subunit (Protein)",
         y = "RPPA Expression") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_plot(pB, "SuppFig3_TCPA_RPPA_panelB_boxplot", width = 6, height = 4)

  saveRDS(M2, file.path(CACHE, "SuppFig3_TCPA_merged.rds"))
  cat(sprintf("  -> %s/SuppFig3_TCPA_merged.rds\n", CACHE))

  return(M2)
}

# =====================================================================
# Supp Fig 4 — cBioPortal Oncoprint (Gene-level Alterations)
# =====================================================================
suppfig4_oncoprint <- function() {
  cat("\n[4/5] Supp Fig 4: cBioPortal Oncoprint...\n")

  if (!dir.exists(CBIOPORTAL_DIR) ||
      length(list.files(CBIOPORTAL_DIR, pattern = "data_mutations")) == 0) {
    cat("  [SKIP] cBioPortal MAF data not found in", CBIOPORTAL_DIR, "\n")
    cat("  Download from: https://www.cbioportal.org/\n")
    cat("  Steps:\n")
    cat("    1. Select 'TCGA, PanCancer Atlas' cohorts\n")
    cat("    2. Download -> data_mutations.txt (MAF format)\n")
    cat("    3. Download -> data_CNA.txt (GISTIC2 CNV)\n")
    cat("    4. Place files in:", CBIOPORTAL_DIR, "\n")
    dir.create(CBIOPORTAL_DIR, showWarnings = FALSE, recursive = TRUE)
    return(NULL)
  }

  if (!requireNamespace("maftools", quietly = TRUE)) {
    cat("  [SKIP] maftools package not installed. Install with:\n")
    cat("    if (!require(\"BiocManager\", quietly = TRUE)) install.packages(\"BiocManager\")\n")
    cat("    BiocManager::install(\"maftools\")\n")
    return(NULL)
  }

  library(maftools)

  # Find MAF file
  maf_file <- list.files(CBIOPORTAL_DIR, pattern = "data_mutations",
                         full.names = TRUE)[1]
  maf <- read.maf(maf = maf_file)

  # SMC5/6 subunit genes
  genes <- c("SMC5", "SMC6", "NSMCE1", "NSMCE2", "NSMCE4A", "SIMC1",
             "NSMCE3", "SLF1", "SLF2")
  genes_avail <- genes[genes %in% getGeneSummary(maf)$Hugo_Symbol]
  cat(sprintf("  Genes available in MAF: %s\n",
              paste(genes_avail, collapse = ", ")))

  if (length(genes_avail) == 0) {
    cat("  [SKIP] None of the SMC5/6 genes found in MAF\n")
    return(NULL)
  }

  # Oncoplot
  png(file.path(FIGS, "SuppFig4_cBioPortal_oncoplot.png"),
      width = 8, height = 5, units = "in", res = 300)
  oncoplot(maf = maf, genes = genes_avail,
           topBarplot = TRUE, rightBarplot = TRUE,
           draw_titv = FALSE)
  dev.off()
  cat(sprintf("  -> %s/SuppFig4_cBioPortal_oncoplot.png\n", FIGS))

  # Summary
  pdf(file.path(FIGS, "SuppFig4_cBioPortal_oncoplot.pdf"),
      width = 8, height = 5)
  oncoplot(maf = maf, genes = genes_avail,
           topBarplot = TRUE, rightBarplot = TRUE,
           draw_titv = FALSE)
  dev.off()

  # Save alteration summary
  alt_summary <- getGeneSummary(maf)[Hugo_Symbol %in% genes_avail]
  fwrite(alt_summary, file.path(CACHE, "SuppFig4_alteration_summary.csv"))
  cat(sprintf("  -> %s/SuppFig4_alteration_summary.csv\n", CACHE))

  return(alt_summary)
}

# =====================================================================
# Supp Fig 5 — TIDE Immune Dysfunction (Optional)
# =====================================================================
suppfig5_tide <- function() {
  cat("\n[5/5] Supp Fig 5: TIDE immune dysfunction (optional)...\n")

  if (!dir.exists(TIDE_DIR) || length(list.files(TIDE_DIR)) == 0) {
    cat("  [SKIP] TIDE data not found in", TIDE_DIR, "\n")
    cat("  Run TIDE at: http://tide.dfci.harvard.edu/\n")
    cat("  Upload TCGA expression matrix, download dysfunction/exclusion scores\n")
    cat("  Place output in:", TIDE_DIR, "\n")
    dir.create(TIDE_DIR, showWarnings = FALSE, recursive = TRUE)
    return(NULL)
  }

  tide_files <- list.files(TIDE_DIR, pattern = "\\.(txt|csv)$", full.names = TRUE)
  if (length(tide_files) == 0) {
    cat("  [SKIP] No TIDE output files found\n")
    return(NULL)
  }

  tide <- fread(tide_files[1])
  cat(sprintf("  Loaded TIDE: %d samples x %d cols\n", nrow(tide), ncol(tide)))

  # Find sample ID column
  sample_col <- grep("sample|barcode|TCGA", colnames(tide), value = TRUE,
                     ignore.case = TRUE)[1]
  if (is.na(sample_col)) sample_col <- colnames(tide)[1]
  tide[, barcode15 := substr(get(sample_col), 1, 15)]

  # Find dysfunction/exclusion columns
  dys_col <- grep("dysfunction|dys", colnames(tide), value = TRUE,
                  ignore.case = TRUE)[1]
  exc_col <- grep("exclusion|exc", colnames(tide), value = TRUE,
                  ignore.case = TRUE)[1]

  if (is.na(dys_col)) {
    cat("  [SKIP] No dysfunction column found in TIDE output\n")
    return(NULL)
  }

  # Merge with SI
  si_path <- file.path(CACHE, "smc56_pancancer_si_matrix.rds")
  si_dt <- as.data.table(readRDS(si_path))
  si_dt[, barcode15 := substr(sample_id, 1, 15)]
  si_dt[, SIgrp := ifelse(SI >= SI_CUTPOINT, "SI-high", "SI-low")]

  M <- merge(si_dt[, .(barcode15, SIgrp, SI, cancer_type)],
             tide[, c("barcode15", dys_col, exc_col), with = FALSE],
             by = "barcode15", all.x = TRUE)
  setnames(M, c(dys_col, exc_col), c("Dysfunction", "Exclusion"))

  # Wilcoxon
  w_dys <- wilcox.test(Dysfunction ~ SIgrp, data = M[!is.na(Dysfunction)])
  cat(sprintf("  Dysfunction Wilcoxon p = %.2e\n", w_dys$p.value))

  # Boxplot
  p <- ggplot(M[!is.na(Dysfunction)],
              aes(x = SIgrp, y = Dysfunction, fill = SIgrp)) +
    geom_boxplot(width = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.4, alpha = 0.3) +
    scale_fill_manual(values = c("SI-low" = "#2166AC", "SI-high" = "#B2182B")) +
    labs(title = sprintf("TIDE Dysfunction vs SI\nWilcoxon p = %.2e | N = %d",
                         w_dys$p.value, sum(!is.na(M$Dysfunction))),
         x = "SI Group (cut = 0.423)",
         y = "TIDE Dysfunction Score") +
    theme_bw(base_size = 9) +
    theme(legend.position = "none")

  save_plot(p, "SuppFig5_TIDE_dysfunction_vs_SI", width = 4, height = 4)
  saveRDS(M, file.path(CACHE, "SuppFig5_TIDE_merged.rds"))

  return(M)
}

# =====================================================================
# Run all
# =====================================================================
args <- commandArgs(trailingOnly = TRUE)
skip_tcpa <- "--skip-tcpa" %in% args
skip_oncoprint <- "--skip-oncoprint" %in% args
skip_tide <- "--skip-tide" %in% args

cat("\n=== Running analyses ===\n")
fig6_hrd()
if (!skip_tcpa) suppfig3_tcpa()
if (!skip_oncoprint) suppfig4_oncoprint()
if (!skip_tide) suppfig5_tide()

cat("\n", "=", rep("=", 70), "\n", sep = "")
cat("  Done! Outputs:\n")
cat("  Figures:", FIGS, "\n")
cat("  RDS/CSV:", CACHE, "\n")
cat("=", rep("=", 70), "\n", sep = "")
