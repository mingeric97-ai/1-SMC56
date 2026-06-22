# SMC5/6 Pan-Cancer Analysis — Figure Legends

Generated: 2026-06-18  
Data: UCSC Xena Toil Hub (TCGA, STAR-RSEM, hg38, GENCODEv23); N = 492 samples, 30 cancer types  
Subunits: SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1

---

## Figure 1 — Pan-Cancer SMC5/6 Subunit Expression Heatmap

**File:** `Fig1_9Subunits_PanCancer_Heatmap.pdf/png`

Heatmap of log₂(TPM + 0.001) expression values for the 8 SMC5/6 complex subunits (SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1) and an audit subunit (NSMCE4A) across 30 TCGA cancer types. Rows represent subunits; columns represent cancer types. Colour scale: blue = low expression, red = high expression. Row and column dendrograms computed by hierarchical clustering (complete linkage, Euclidean distance) on median expression per cancer type. Values are Toil RSEM recompute (STAR v2.4.2a / RSEM v1.2.22), log₂-transformed with a pseudocount of 0.001.

---

## Figure 2 — Sub-Complex Expression Heatmaps

**File:** `Fig2_SubComplex_Heatmaps.pdf/png`

Expression heatmaps stratified by structural sub-complex within the SMC5/6 ring. *(Top)* SMC5/6 core heterodimer (SMC5, SMC6). *(Middle)* Kleisin arm subunits (NSMCE1, NSMCE4A). *(Bottom)* HAWK/MAGE arm subunits (NSMCE2, NSMCE3, SLF1, SLF2, SIMC1). Within each panel, rows are subunits, columns are cancer types, and the colour scale is centred on the cross-subunit mean. Sub-complex groupings follow published cryo-EM topology (Taschner et al. 2021, Nat Struct Mol Biol).

---

## Figure 3 — CBS Stoichiometric Indices Heatmap

**File:** `Fig3_CBS_Indices_Heatmap.pdf/png`

Heatmap of Complex Balance Score (CBS) indices across cancer types. CBS_STABLE is defined as the fraction of within-sample pairwise expression ratios that fall within one standard deviation of the pan-cancer median, measuring complex stoichiometric fidelity. Higher CBS_STABLE (darker red) indicates more balanced subunit co-expression. Cancer types are ordered by descending CBS_STABLE; subunits are ordered by mean contribution to stoichiometric variance (Stoichiometric Index, SI).

---

## Figure 4 — Within-Cancer Z-Score Expression Heatmap

**File:** `Fig4_Zscore_WithinCancer_Heatmap.pdf/png`

Heatmap of per-subunit expression z-scores computed within each cancer type (i.e., centred and scaled relative to the cancer-type mean and standard deviation). This within-group normalisation removes inter-cancer baseline differences, highlighting which subunits are relatively over- or under-expressed within each tumour context. Colour scale: blue = below cancer-type mean (z < 0), red = above mean (z > 0). Hierarchical clustering applied to rows (subunits) and columns (cancer types) independently.

---

## Figure 5 — Sub-Complex Scores vs HRD Scatter Matrix

**File:** `Fig5_SubComplex_vs_HRD_ScatterMatrix.pdf/png`

Scatter matrix of mean sub-complex expression scores (core heterodimer, Kleisin arm, HAWK arm) versus five homologous recombination deficiency (HRD) scarring metrics (HRD_SUM, LST, NtAI, HRD_LOH, BRCAness) across 30 TCGA cancer types. Each point represents one cancer type (N = 30). Regression line and 95% confidence band shown per panel. Spearman correlation coefficient (ρ) and two-sided p-value displayed in each panel header. HRD scores from Knijnenburg et al. 2018 *Cell Reports* (GDC PanCan-DDR-2018).

---

## Figure 6 — Stoichiometric Index vs HRD/Aneuploidy (Negative Result)

**Files:** `Fig6_HRD_vs_SI_panel[A–D].pdf/png`  
**Combined:** `AI_Editable/Fig6_HRD_vs_SI_COMBINED.pdf/svg`

Four-panel figure demonstrating that the SMC5/6 Stoichiometric Index (SI) is **orthogonal** to established genomic instability metrics at the cancer-type level. This negative result is biologically informative: SI captures within-sample stoichiometric variation that is mechanistically distinct from HRD scarring and chromosomal instability.

**Panel A.** Scatter plot of cancer-type mean SI versus mean HRD Score across 30 TCGA cancer types. Each point = one cancer type; point size proportional to sample size. Spearman ρ = −0.107, p = 0.573 (not significant). Regression line shown with 95% CI shading.

**Panel B.** Correlation tile matrix (Spearman ρ) between SI, HRD Sum Score, Aneuploidy Score, and WGD (Whole Genome Doubling) fraction across cancer types. Colour scale: red = positive correlation, blue = negative. All correlations involving SI are near zero, confirming stoichiometric imbalance is independent of major genomic instability axes.

**Panel C.** Horizontal bar chart of mean HRD Score per cancer type, sorted in descending order of cancer-type mean SI. If SI and HRD were correlated, bar heights would systematically decrease along the x-axis; the absence of a monotonic trend confirms orthogonality.

**Panel D.** Scatter plot of cancer-type mean SI versus mean Aneuploidy Score. Spearman ρ = 0.005, p = 0.978 (not significant). Layout as Panel A.

*Data sources:* SI computed from Xena Toil log₂(TPM + 0.001) expression (this study). HRD scores and Aneuploidy Scores from Knijnenburg et al. 2018 *Cell Reports*. WGD fraction from Taylor et al. 2018 *Cancer Cell*.

---

## Supplementary Figure A — Subunit Expression Heatmap (Extended)

**File:** `FigA_Subunit_Expression_Heatmap.pdf/png`

Extended version of Figure 1 showing all 9 subunits (including NSMCE4A audit subunit) with sample-level annotation tracks (cancer type, tissue of origin). Colour scale identical to Figure 1. Intended as a supplementary resource for reviewers comparing subunit expression patterns at full resolution.

---

## Supplementary Figure B — Subunit Expression Violin Plots by Cancer Type

**File:** `FigB_Subunit_Violin_byCancer.pdf/png`

Violin plots of log₂(TPM + 0.001) expression for each of the 8 SMC5/6 subunits stratified by TCGA cancer type. Each violin shows the full within-cancer expression distribution; box within violin indicates interquartile range; horizontal line = median. Cancer types ordered alphabetically. Enables visual assessment of within-cancer expression variance and outlier behaviour for each subunit.

---

## Supplementary Figure C — Pan-Cancer Subunit Boxplot

**File:** `FigC_Subunit_Boxplot_PanCancer.pdf/png`

Boxplots comparing log₂(TPM + 0.001) expression distributions across all 30 cancer types for each SMC5/6 subunit collapsed together. Boxes span IQR; whiskers extend to 1.5 × IQR. Points beyond whiskers plotted individually. Intended to summarise the cross-cancer expression range and central tendency of each subunit.

---

## Supplementary Figure D — SI Distribution: Top-10 Cancer Types

**File:** `FigD_SI_Distribution_Top10.pdf/png`

Distribution of sample-level Stoichiometric Index (SI) values for the 10 cancer types with the highest median SI. SI is defined as the variance of within-cancer z-scores across the 8 SMC5/6 subunits (SI_j = Var(z_i), i ∈ {SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1}). Density curves and rug plots shown per cancer type; vertical dashed line at SI = 0.423 indicates the optimal dichotomisation threshold (surv_cutpoint, maxstat method). High SI = stoichiometrically imbalanced SMC5/6 complex.

---

## Supplementary Figure E — SHAP Feature Importance for SI Drivers

**File:** `FigE_SHAP_SI_Drivers.pdf/png`

SHAP (SHapley Additive exPlanations) summary dot plot showing the contribution of each SMC5/6 subunit to the sample-level SI score. Each row = one subunit; each dot = one TCGA sample; x-axis = SHAP value (contribution to predicted SI); colour = feature value (red = high expression, blue = low). Computed using permutation-based SHAP approximation applied to the ranger random forest model (OOB error = 10.9%, test AUC = 0.958; N = 7,531 TCGA samples, 40 features). Positive SHAP values indicate that high expression of that subunit increases SI; negative values indicate it decreases SI, consistent with a balancing role.

---

## Standalone Supplementary Panels

### SI_PanCancer_Distribution.png

Pan-cancer distribution of sample-level SI values (all 30 cancer types pooled). Histogram with overlaid density curve. Vertical red dashed line at SI = 0.423 (optimal cut). Median SI and percentage of SI-high samples annotated.

### SI_Top10_Cancer_Boxplot.png

Boxplot of SI values for the 10 cancer types with the highest proportion of SI-high (SI > 0.423) samples, ordered by median SI (descending). Intended as a figure for the main text Results section to motivate cancer-type selection for downstream analyses.

---

## Notes on Statistical Methods

- **SI computation:** SI_j = Var(z_i) for i ∈ 8 SMC5/6 subunits; z_i = within-cancer-type z-score (mean = 0, SD = 1 per cancer group). Samples with expression ≤ −9 (noise floor, equivalent to TPM ≈ 0) excluded before z-scoring.
- **Correlation:** Spearman rank correlation used throughout (non-parametric; robust to non-normality of cancer-type aggregate metrics).
- **Clustering:** Hierarchical clustering with complete linkage and Euclidean distance on median-centred log₂(TPM + 0.001) values.
- **HRD scores:** TCGA PanCan-DDR dataset (Knijnenburg et al. 2018). HRD_SUM = LST + NtAI + HRD_LOH.
- **Aneuploidy / WGD:** Taylor et al. 2018 *Cancer Cell* arm-level CNA scores.

---

*For reproducibility, see `DATA_SOURCES.md` in this directory.*
