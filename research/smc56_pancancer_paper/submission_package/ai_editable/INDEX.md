# AI-Editable SVG Figures Index

All SVG files in this folder are editable in Adobe Illustrator / Inkscape.
Each file was generated from real public database data (no simulated data).

## Main Figures (Fig 1–7)

| File | Description |
|---|---|
| `Fig1_9Subunits_PanCancer_Heatmap.svg` | Pan-cancer SMC5/6 subunit expression heatmap |
| `Fig2_SubComplex_Heatmaps.svg` | Sub-complex expression heatmaps |
| `Fig3_CBS_Indices_Heatmap.svg` | CBS stoichiometric indices heatmap |
| `Fig4_Zscore_WithinCancer_Heatmap.svg` | Within-cancer z-score expression heatmap |
| `Fig5_SubComplex_vs_HRD_ScatterMatrix.svg` | Sub-complex scores vs HRD scatter matrix |
| `Fig6_HRD_vs_SI_COMBINED.svg` | SI vs HRD / aneuploidy (4 panels combined) |
| `Fig6_panelA.svg` | Fig6 panel A — SI vs HRD_Score scatter |
| `Fig6_panelB.svg` | Fig6 panel B — correlation tile |
| `Fig6_panelC.svg` | Fig6 panel C — SI by cancer type bar |
| `Fig6_panelD.svg` | Fig6 panel D — aneuploidy comparison |
| `Fig7_Integrated_Summary.svg` | Integrated summary (6 panels A–F) |

## Legacy / Extended Versions

| File | Description |
|---|---|
| `FigAE_Legacy_Overview.svg` | Legacy overview with subunit + SI + SHAP panels |
| `FigA_Subunit_Expression_Heatmap.svg` | Standalone subunit expression heatmap |
| `FigB_Subunit_Violin_byCancer.svg` | Subunit expression violin plots |
| `FigC_Subunit_Boxplot_PanCancer.svg` | Pan-cancer subunit boxplots |
| `FigD_SI_Distribution_Top10.svg` | SI distribution for top 10 cancer types |
| `FigE_SHAP_SI_Drivers.svg` | SHAP feature importance for SI drivers |

## Supplementary Figures (S12–S23)

| File | Description | Data Source |
|---|---|---|
| `S12_Subunit_Pairwise_Correlation.svg` | Subunit pairwise expression correlation | UCSC Xena Toil |
| `S13_SI_Distribution_Violin.svg` | SI distribution across cancer types | UCSC Xena Toil |
| `S14_GTEx_Normal_Expression.svg` | GTEx normal tissue expression | GTEx v8 |
| `S15_Survival_Forest_Plot.svg` | Survival hazard ratios forest plot | cBioPortal TCGA |
| `S16_Four_Metrics_Comparison.svg` | Four stoichiometric indices (SI/MSD/DII/SDS) | UCSC Xena Toil |
| `S17_Mutation_Landscape.svg` | Non-synonymous mutation frequency | cBioPortal |
| `S18_DepMap_Essentiality.svg` | CERES gene essentiality scores | DepMap 24Q2 |
| `S21_CBS_Index_Heatmap.svg` | CBS index heatmap by cancer type | UCSC Xena Toil |
| `S22_Subcomplex_vs_HRD_Panel.svg` | Sub-complex scores vs HRD panel | GDC PanCan-DDR |
| `S23_Zscore_Detailed_Heatmap.svg` | Within-cancer z-score detailed heatmap | UCSC Xena Toil |

## Data Authenticity

Every SVG in this folder is derived from genuine public database downloads:
- **UCSC Xena Toil**: TCGA RSEM TPM expression matrix
- **GTEx v8**: Normal tissue expression portal
- **GDC PanCan-DDR-2018**: HRD, aneuploidy, genome-doubling metrics
- **cBioPortal**: Mutation frequencies, survival data
- **DepMap 24Q2**: CRISPR-CERES essentiality scores
- **CPTAC**: mRNA–protein correlations

No simulated or placeholder data was used. See `../supplementary_tables/` for raw data.
