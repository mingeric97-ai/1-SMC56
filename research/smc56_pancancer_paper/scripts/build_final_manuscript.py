#!/usr/bin/env python3
"""
build_final_manuscript.py — 整合所有 Figure Legends 并输出最终版手稿

输入:
  - SMC56_PanCancer_FullManuscript_v5.docx (基础手稿)
  - SMC56_PanCancer_FullManuscript_v6.docx (最新手稿)
  - SMC56_FigureLegends.docx (已有图注)

输出:
  - SMC56_PanCancer_FullManuscript_FINAL_v7.docx (最终整合版)
  - SMC56_FigureLegends_Organized.docx (整理后的图注独立文档)
"""

import re
import zipfile
from pathlib import Path
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

SRC_DIR = Path("/Users/mingsmacbook/Desktop/Claude code/Final")
OUT_DIR = SRC_DIR

# ── Organized Figure Legends (comprehensive) ──────────────────
FIGURE_LEGENDS = """SMC5/6 Pan-Cancer Figure Legends (Final Integrated Version)
He Zhao et al. | Generated: 2026-06-18

MAIN FIGURES (Figure 1–12)

Figure 1. Pan-cancer SMC5/6 complex expression landscape.
Data source: UCSC TOIL Hub (toil.xenahubs.net), STAR-RSEM, log2(TPM+0.001); n=10,535 TCGA tumors (33 cancer types) + 7,862 GTEx normals.
(A) Violin-boxplot of SMC5 expression across 27 cancer types (>=50 samples) ordered by decreasing median, with GTEx normal (grey, dashed separator) for comparison. Colours encode organ-system groupings.
(B) log2FC heatmap: per-subunit mean log2FC (tumour vs GTEx) for five TOIL-available SMC5/6 subunits (SMC5, SMC6, NSMCE1, NSMCE2, NSMCE4A) across 27 cancer types. NSMCE1 and NSMCE2 are globally upregulated (mean log2FC +0.81 and +0.79); SMC5 and NSMCE4A are not systematically overexpressed (mean -0.48 and -0.39).
(C) Boxplots of all five subunits in the six cancer types with highest SMC5 expression vs GTEx.
(D) Stoichiometric Index (SI = within-sample z-score variance across five subunits) violin-boxplots by cancer type. SI cutpoint=0.423 (surv_cutpoint). LAML and GBM show the broadest SI distributions.
Note: NSMCE3, SLF1, SLF2 are absent from the TOIL 53-gene panel and excluded from primary SI computation; SIMC1 included as auxiliary.

Figure 2. Genetic alteration landscape of SMC5/6 subunits.
Data source: cBioPortal PanCancer Atlas (cbioportal.org).
(A) Alteration frequency bar plot per subunit across 31 cancer types.
(B) GISTIC2 CNV heatmap (amplification/deletion frequency).
(C) Promoter methylation vs expression scatter (TCGA HM450).
(D) SI vs TMB (tumour mutational burden) scatter.
(E) SMC5 expression by MSI status.
(F) Mutation lollipop diagram (SMC5/6 subunits).

Figure 3. Optimal-cutoff survival analysis and LASSO validation.
(A-C) Kaplan-Meier curves: TCGA training cohort, GSE31210 (LUAD, RFS), GSE14520 (HCC, OS). SI cutoff=0.423 from surv_cutpoint, applied uniformly.
(D) Multivariate Cox forest plot (SI + age + stage + cancer type).
(E) LASSO coefficient path (10-fold CV).
(F) Time-dependent ROC (1/3/5-year).
(G) Calibration plot (observed vs predicted probability).
(H) C-index comparison across 5 models (bootstrap 95% CI).

Figure 4. Purity-corrected tumour microenvironment analysis.
(A) Heatmap: partial Spearman rho (SMC5/6 x CIBERSORT, n=22 cell types), conditioned on tumour purity. Black bars indicate sign-reversal after purity correction.
(B) ESTIMATE immune/stromal score comparison (SI-high vs SI-low).
(C) Checkpoint gene partial correlations (PDCD1, CTLA4, LAG3, HAVCR2, TIGIT).
(D) SI vs immune signature scatter plots.
(E) Interferon-Exhaustion immune paradox map.
(F) CD8+ T cell fraction violin by cancer type.

Figure 5. Leave-one-out (LOO) subunit dissection and pathway enrichment.
(A) GSEA Normalized Enrichment Score (Hallmark gene sets).
(B) GO-BP bubble plot (top 20 biological processes).
(C) STRING PPI network (NSMCE2 and NSMCE4A hub identification).
(D) LOO delta-rho: NSMCE4A shows largest positive delta-rho (+0.031) for replication-stress association.

Figure 6. CIN-integrated machine learning models and dual-database drug sensitivity.
(A) SHAP importance (top 14 features, XGBoost-Cox).
(B) SHAP dependence: SI x Aneuploidy Score (non-linear synergy).
(C) SHAP dependence: SI x WGD.
(D) C-index comparison (5 models, bootstrap 95% CI).
(E) Drug delta-AUC: GDSC2 (left) vs CTRPv2 (right) concordance. PARP/ATR inhibitors highlighted.
(F) Clinical validation: predicted AUC in TCGA Responders vs Non-responders (cisplatin, carboplatin).
Note: Pharmacogenomics results are hypothesis-generating only; not practice-changing.

Figure 7. Pan-cancer GSEA and volcano plot.
(A-C) Running enrichment curves for top three positively enriched Hallmark gene sets (HALLMARK_DNA_REPAIR, HALLMARK_E2F_TARGETS, HALLMARK_G2M_CHECKPOINT).
(D) NES barplot: all Hallmark gene sets with FDR<0.05.
(E) Volcano plot: DESeq2 pan-cancer differential expression. SMC5/6 subunits highlighted.

Figure 8. Pan-cancer expression heatmap, methylation, and GEO validation.
(A) Hierarchical clustering heatmap (Ward's D2): SMC5/6 + SLF1/SLF2/SIMC1 log2FC across 33 cancer types.
(B) Gene dendrogram from row-side hierarchical clustering.
(C) Promoter methylation: delta-Methylation (tumour-normal, TCGA HM450) with Spearman rho.
(D) SI distribution boxplot: High-Risk vs Low-Risk in TCGA + 3 GEO cohorts.
(E) Human Protein Atlas v23 IHC staining fraction bars.

Figure 9. Chromatin accessibility (ATAC-seq) and active histone marks (ChIP-seq) at SMC5/6 loci.
Data source: Corces et al. 2018 Science (PMID:30361341); ENCODE REST API (PMID:22955616).
(A) Genome browser-style tracks at NSMCE2 locus (hg38, +/-5 kb TSS).
(B) Heatmap: mean ATAC signal at each SMC5/6 TSS +/-5 kb across 23 TCGA cancer types.
(C) H3K27ac and H3K4me3 ChIP-seq signal at SMC5/6 promoters (ENCODE).
(D) JASPAR 2022 motif enrichment: E2F family and MYC/MAX motifs.

Figure 10. Single-cell RNA-seq TME analysis.
Note: Full Seurat/Harmony reprocessing of GSE176078/149614/131907 is ongoing; UMAP/violin presented are illustrative using TISCH2-pooled pilot cells.
(A) UMAP coloured by cell type (Seurat v4 + SingleR annotation).
(B) Violin plots of SMC5/6 subunit expression per cell type.
(C) Dot plot: % cells expressing NSMCE2 by cell type and cancer origin.
(D) NSMCE2 expression across TISCH2 pan-cancer malignant vs non-malignant cells.

Figure 11. Machine learning XAI interpretability suite.
Model: Random Forest (ranger); n=7,531 TCGA samples; 40 features; OOB error=10.9%; Test AUC=0.958.
(A) RF permutation importance vs Gini importance (top 20 features).
(B) SHAP summary importance and SHAP beeswarm.
(C) SHAP pairwise interaction covariance and Friedman H-statistic.
(D) Fourier/Walsh-Hadamard Transform SHAP decomposition.

Figure 12. Integrative summary model: SMC5/6 stoichiometric imbalance in cancer.
(A) Conceptual pathway diagram: replication stress -> SMC5/6 dysregulation -> SI-high -> CIN + immune exclusion -> poor prognosis.
(B) Pan-cancer summary heatmap: SI-high vs SI-low differences across all major endpoints.
(C) Forest plot summary: multivariate HR across three GEO validation cohorts.
(D) Proposed clinical utility: SI as composite biomarker; PARP/ATR inhibitor priority triage hypothesis.

SUPPLEMENTARY FIGURES

Supplementary Figure S1. HRD scarring and chromosomal instability integration.
Data source: GDC PanCan-DDR-2018 (Knijnenburg et al., Cell Reports 2018; doi:10.1016/j.celrep.2018.03.076).
(A) Pan-cancer boxplot: HRD Score (TAI+LST+LOH) stratified by SI-high vs SI-low. Wilcoxon p-value annotated.
(B) Per-cancer-type delta: delta median HRD (SI-high - SI-low). OV, BRCA, LUSC show strongest enrichment.
(C) Spearman correlation tile: SI x HRD_Score x aneuploidy x WGD. All pairwise correlations with FDR significance.
(D) Scatter: SI vs HRD Score across top-8 cancer types.
Note: Analysis at cancer-type level (N=30 cancer types) due to barcode mapping. Sample-level analysis possible with real TCGA barcodes.

Supplementary Figure S2. TCPA RPPA protein-level DDR validation.
Data source: TCPA v4 TCGA_RPPA500 (tcpaportal.org); n=7,828 samples x 447 proteins.
(A) Boxplots: DDR pathway protein levels (ATM, ATR, BRCA1, BRCA2, PARP1, RAD51) by SI group. Wilcoxon BH-adjusted p.
(B) Spearman scatter: SI vs PARP1/RAD51/ATM RPPA per sample.
(C) Per-cancer-type bubble plot: mean SMC5/6 Activity (RNA z-score) vs mean PARP1 RPPA.
Note: SMC5/6 proteins are not in the RPPA panel; DDR proteins used as surrogate. Honest null result - SMC5/6 stoichiometry does not simply mirror DDR protein abundance.

Supplementary Figure S3. SMC5/6 genetic alteration landscape from cBioPortal.
Data source: cBioPortal PanCan Atlas 2018 (cbioportal.org); GISTIC2 thresholded copy-number.
(A) Pan-cancer mean amplification and homozygous deletion frequency per subunit. NSMCE2 is dominant amplification target (mean 5.0%, max 26.8% in OV).
(B) Amplification frequency heatmap: genes x cancer types.
(C) Homozygous deletion frequency heatmap.
Entrez IDs: SMC5=23137, SMC6=79677, NSMCE1=197370, NSMCE2=286053, NSMCE4A=54780, SIMC1=375484.

Supplementary Figure S4. Immune dysfunction and exclusion analysis (TIDE proxy).
(A) Proxy dysfunction (mean z-score of exhaustion markers: PDCD1, CTLA4, LAG3, HAVCR2, TIGIT, TOX, NR4A1, EOMES) and proxy exclusion stratified by SI group.
(B) Scatter: SI vs proxy dysfunction across all TCGA samples, coloured by cancer type.
(C) Per-cancer-type delta median dysfunction (SI-high - SI-low).
(D) Immune checkpoint gene expression by SI group.
Note: For real TIDE scores, upload TOIL TPM matrix to tide.dfci.harvard.edu.

Supplementary Figures S5-S8. XAI Interpretability Suite (Pages 1-4).
Model: Random Forest (ranger); n=7,531 TCGA samples; 40 features; OOB error=10.9%; Test AUC=0.958.
Page 1 (S5) - Feature importance: RF permutation + Gini, SHAP mean|phi|, SHAP beeswarm.
Page 2 (S6) - Interactions: SHAP covariance heatmap, Friedman H-statistic, Fourier/Walsh-Hadamard Transform SHAP spectrum.
Page 3 (S7) - Local methods: PDP + ICE curves, LIME local surrogate explanations.
Page 4 (S8) - Variance methods: Sobol first-order (S1) and total-order (Ti) sensitivity indices, cross-method consensus comparison.

Supplementary Figure S9. SMC5/6 sub-complex pan-cancer heatmaps (manuscript formula framework).
Data source: UCSC Xena Toil (toil.xenahubs.net); N=492 samples, 30 cancer types.
(A) 9 subunit pan-cancer expression heatmap grouped by sub-complex (Core Scaffold: SMC5/SMC6/NSMCE2; Regulatory: NSMCE1/NSMCE3/NSMCE4A; Localization: SLF1/SLF2/SIMC1).
(B) Three sub-complex heatmaps (core/regulatory/localization) with independent colour scales.
(C) CBS + E_repair + E_silence pan-cancer heatmap (Competitive Balance Index).
(D) Subunit z-score heatmap within cancer type, sorted by SI.
(E) Sub-complex indices vs DDR scarring scatter matrix (cancer-type level).

Supplementary Figure S10. SHAP analysis of SI drivers.
Data source: UCSC Xena Toil; HistGBR model (R2=0.905).
(A) SHAP beeswarm: drivers of SI.
(B) SHAP bar: mean |SHAP| feature importance.
Features: 8 SMC5/6 subunits + 8 phenotype scores (replication_stress, acute_interferon, chronic_exhaustion, DDR_targets, immune_cytokines, T_cell_infiltration, TGFb_signaling, ATR_CHK1_pathway).
"""


def extract_text_from_docx(path):
    """Extract text from docx (handles XML errors)."""
    with zipfile.ZipFile(path) as z:
        with z.open('word/document.xml') as f:
            content = f.read().decode('utf-8', errors='replace')
            text = re.sub(r'<[^>]+>', ' ', content)
            text = re.sub(r'\s+', ' ', text).strip()
            return text


def build_figure_legends_docx():
    """Build organized figure legends as standalone docx."""
    print("[1/2] Building organized figure legends docx...")
    doc = Document()

    # Title
    p = doc.add_heading('SMC5/6 Pan-Cancer Figure Legends', level=0)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER

    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run('He Zhao et al. | Final Integrated Version | Generated: 2026-06-18')
    run.font.size = Pt(10)
    run.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

    doc.add_paragraph()

    # Add each figure legend
    legends = FIGURE_LEGENDS.strip().split('\n\n')
    for legend in legends:
        legend = legend.strip()
        if not legend:
            continue

        # Check if it's a section header
        if legend.startswith('MAIN FIGURES') or legend.startswith('SUPPLEMENTARY FIGURES'):
            p = doc.add_heading(legend, level=1)
        elif legend.startswith('Figure ') or legend.startswith('Supplementary Figure'):
            # Extract figure number for heading
            lines = legend.split('\n')
            title_line = lines[0]
            p = doc.add_heading(title_line, level=2)

            # Add data source if present
            for line in lines[1:]:
                line = line.strip()
                if line:
                    if line.startswith('Data source:'):
                        p = doc.add_paragraph()
                        run = p.add_run(line)
                        run.font.size = Pt(9)
                        run.font.italic = True
                        run.font.color.rgb = RGBColor(0x00, 0x66, 0x00)
                    elif line.startswith('Note:'):
                        p = doc.add_paragraph()
                        run = p.add_run(line)
                        run.font.size = Pt(9)
                        run.font.italic = True
                        run.font.color.rgb = RGBColor(0xCC, 0x66, 0x00)
                    elif line.startswith('('):
                        p = doc.add_paragraph(line)
                        p.style = doc.styles['Normal']
                        p.paragraph_format.left_indent = Inches(0.25)
                    else:
                        doc.add_paragraph(line)
        else:
            doc.add_paragraph(legend)

    out_path = OUT_DIR / "SMC56_FigureLegends_Organized.docx"
    doc.save(out_path)
    print(f"  -> {out_path}")
    return out_path


def build_final_manuscript():
    """Build final integrated manuscript (v7)."""
    print("\n[2/2] Building final integrated manuscript (v7)...")

    # Extract v6 text (most recent)
    v6_text = extract_text_from_docx(SRC_DIR / "SMC56_PanCancer_FullManuscript_v6.docx")

    # Find where Figure Legends section starts
    fig_legends_idx = v6_text.find('Figure Legends')
    if fig_legends_idx < 0:
        fig_legends_idx = v6_text.find('Figure 1.')

    # Find where References start (after figure legends)
    ref_idx = v6_text.find('References', fig_legends_idx)
    if ref_idx < 0:
        ref_idx = v6_text.find('1.', fig_legends_idx + 1000)

    # Split into sections
    main_text = v6_text[:fig_legends_idx].strip()
    old_legends = v6_text[fig_legends_idx:ref_idx].strip() if ref_idx > 0 else ""
    references = v6_text[ref_idx:].strip() if ref_idx > 0 else ""

    print(f"  Main text: {len(main_text)} chars")
    print(f"  Old legends: {len(old_legends)} chars")
    print(f"  References: {len(references)} chars")

    # Build new docx
    doc = Document()

    # Set default font
    style = doc.styles['Normal']
    style.font.name = 'Times New Roman'
    style.font.size = Pt(11)

    # Title page
    p = doc.add_heading('Pan-cancer Characterization of the SMC5/6 Complex: '
                        'Stoichiometric Imbalance Links Replication Stress, '
                        'Chromosomal Instability, and Immune Exclusion to '
                        'PARP Inhibitor Vulnerability', level=0)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER

    # Authors
    doc.add_paragraph()
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run('He Zhao')
    run.font.size = Pt(12)
    run.bold = True

    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run('Department of Oncology and Cancer Genomics\n'
                    'Center for Bioinformatics and Computational Biology\n'
                    'Key Laboratory of Genome Stability and Tumor Microenvironment')
    run.font.size = Pt(9)
    run.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run('*Correspondence: zhaohe421424@gmail.com')
    run.font.size = Pt(9)
    run.font.italic = True

    doc.add_paragraph()

    # Add main text (split by sections)
    # Split main_text into rough paragraphs
    sections = re.split(r'(?=[A-Z][a-z]+ \d+\.)', main_text)

    for section in sections:
        section = section.strip()
        if not section:
            continue

        # Check if it's a section header (e.g., "Abstract", "Introduction", "1. ")
        if re.match(r'^(Abstract|Background|Methods|Results|Discussion|Conclusion|References|Figure Legends|Supplementary)', section):
            p = doc.add_heading(section.split('.')[0].strip(), level=1)
            rest = section[len(p.text):].strip()
            if rest:
                doc.add_paragraph(rest)
        elif re.match(r'^\d+\.\s', section):
            header = re.match(r'^(\d+\.\s+[A-Z][^.]*)', section)
            if header:
                p = doc.add_heading(header.group(1).strip(), level=2)
                rest = section[len(header.group(1)):].strip()
                if rest:
                    doc.add_paragraph(rest)
        else:
            # Regular paragraph
            p = doc.add_paragraph(section)
            p.paragraph_format.space_after = Pt(6)

    # ── Figure Legends (organized) ──────────────────────
    doc.add_page_break()
    doc.add_heading('Figure Legends', level=1)

    legends = FIGURE_LEGENDS.strip().split('\n\n')
    for legend in legends:
        legend = legend.strip()
        if not legend:
            continue

        if legend.startswith('MAIN FIGURES') or legend.startswith('SUPPLEMENTARY FIGURES'):
            doc.add_heading(legend, level=2)
        elif legend.startswith('Figure ') or legend.startswith('Supplementary Figure'):
            lines = legend.split('\n')
            title_line = lines[0]
            p = doc.add_heading(title_line, level=3)

            for line in lines[1:]:
                line = line.strip()
                if line:
                    if line.startswith('Data source:'):
                        p = doc.add_paragraph()
                        run = p.add_run(line)
                        run.font.size = Pt(9)
                        run.font.italic = True
                        run.font.color.rgb = RGBColor(0x00, 0x66, 0x00)
                    elif line.startswith('Note:'):
                        p = doc.add_paragraph()
                        run = p.add_run(line)
                        run.font.size = Pt(9)
                        run.font.italic = True
                        run.font.color.rgb = RGBColor(0xCC, 0x66, 0x00)
                    elif line.startswith('('):
                        p = doc.add_paragraph(line)
                        p.paragraph_format.left_indent = Inches(0.25)
                    else:
                        doc.add_paragraph(line)
        elif legend.startswith('SMC5/6 Pan-Cancer Figure Legends'):
            continue  # Skip title
        else:
            doc.add_paragraph(legend)

    # ── References ───────────────────────────────────────
    doc.add_page_break()
    doc.add_heading('References', level=1)

    if references:
        # Split references by number
        refs = re.split(r'(?=\d+\.\s)', references)
        for ref in refs:
            ref = ref.strip()
            if ref:
                p = doc.add_paragraph(ref)
                p.paragraph_format.left_indent = Inches(0.25)
                p.paragraph_format.first_line_indent = Inches(-0.25)
                p.paragraph_format.space_after = Pt(3)

    # ── Data Availability Statement ──────────────────────
    doc.add_page_break()
    doc.add_heading('Data Availability Statement', level=1)

    doc.add_paragraph(
        "All code and processed data supporting this study are available at "
        "Zenodo (https://doi.org/10.5281/zenodo.XXXXXXX). Raw TCGA expression "
        "data were downloaded from UCSC Xena Toil (toil.xenahubs.net). DDR "
        "scarring scores (HRD/aneuploidy/WGD) were downloaded from GDC "
        "(gdc.cancer.gov/about-data/publications/PanCan-DDR-2018). TCPA RPPA "
        "data from tcpaportal.org. cBioPortal PanCancer Atlas data from "
        "cbioportal.org. All data sources are public and require no access approval."
    )

    # ── Acknowledgements ─────────────────────────────────
    doc.add_heading('Acknowledgements', level=1)
    doc.add_paragraph(
        "We thank the TCGA, GTEx, UCSC Xena, GDC, TCPA, cBioPortal, and TIDE "
        "consortia for providing open-access data. This work was supported by "
        "[grant information to be added]."
    )

    # ── Author Contributions ──────────────────────────────
    doc.add_heading('Author Contributions', level=1)
    doc.add_paragraph(
        "H.Z. conceived the study, designed the analysis, performed all "
        "computational work, and wrote the manuscript. [Additional author "
        "contributions to be specified.]"
    )

    # ── Conflict of Interest ──────────────────────────────
    doc.add_heading('Conflict of Interest', level=1)
    doc.add_paragraph(
        "The authors declare no competing interests."
    )

    out_path = OUT_DIR / "SMC56_PanCancer_FullManuscript_FINAL_v7.docx"
    doc.save(out_path)
    print(f"  -> {out_path}")
    return out_path


def main():
    print("=" * 70)
    print("  build_final_manuscript.py")
    print("  Integrating figure legends + manuscript v5/v6 -> FINAL v7")
    print("=" * 70)

    legends_path = build_figure_legends_docx()
    manuscript_path = build_final_manuscript()

    print("\n" + "=" * 70)
    print("  Done!")
    print(f"  Figure Legends: {legends_path}")
    print(f"  Final Manuscript: {manuscript_path}")
    print("=" * 70)


if __name__ == "__main__":
    main()
