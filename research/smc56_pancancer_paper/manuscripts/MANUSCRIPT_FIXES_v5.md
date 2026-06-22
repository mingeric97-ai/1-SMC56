# Manuscript v5 — Must-Fix 5 Points (10-minute changes)

## 1. Figure 1 Legend 乱码清理

**问题**: Figure 1 legend 出现 `UCEC TO LEHB STYF...` 编码垃圾 (导出错误)

**修复**: 删除乱码, 重写为:

```
Figure 1 | SMC5/6 subunit expression across pan-cancer.
(A) Heatmap of mean log2(TPM+0.001) expression for 8 SMC5/6 complex subunits
    across 30 TCGA cancer types (N = 492 samples). Cancer types are sorted by
    mean SMC5/6 expression (descending).
(B) Violin plots of subunit expression stratified by top 10 cancer types
    (ranked by median SI).
(C) Box plots of pan-cancer expression distribution for each subunit
    (median annotated).
Data source: UCSC Xena Toil (toil.xenahubs.net), STAR-RSEM recompute,
gencode v23. SI = Var(z-scored subunits) within each cancer type.
```

---

## 2. Section 3.8 措辞闭环 (scRNA-seq pilot)

**问题**: "pilot / should be treated as indicative" 措辞模糊

**修复**: 替换为明确免责句式:

```
Full Seurat/Harmony reprocessing of GSE176078/149614/131907 is ongoing;
the UMAP/violin presented are illustrative using TISCH2-pooled pilot cells
(n = X after QC). These figures will be updated in the final submission
with full per-dataset integration.
```

**或**: 整体移到 Supplementary Methods, 主文只保留一句话引用:
```
See Supplementary Figure SX for exploratory scRNA-seq analysis using
TISCH2-pooled pilot cells; full reprocessing is ongoing.
```

---

## 3. 药物段措辞 (Section 3.6)

**问题**: "Platinum/alkylating trend" 表述不够明确

**修复**: 独立成 Supplementary Table + 定位句:

**主文**:
```
Exploratory drug-response analysis (Supplementary Table SX) identified
trends between SI-high status and platinum/alkylating agent sensitivity
in DepMap cell lines. These findings are hypothesis-generating and not
practice-changing; they position PARP/ATR inhibition as testable
priorities for future validation in SI-stratified models.
```

**Supplementary Table SX caption**:
```
Supplementary Table SX | Exploratory drug-response associations.
Drug sensitivity (GDSC2 AUC) vs SI-high/Low status across DepMap cell
lines (N = X). Wilcoxon rank-sum test, FDR < 0.1. Exploratory analysis,
not practice-changing.
```

---

## 4. Zenodo DOI 占位

**问题**: 缺少数据可用性声明中的 DOI

**修复**:

1. 本地打包: `tar -czf smc56_analysis_bundle.tar.gz renv/ scripts/ cache/*.rds figures/`
2. 上传到 https://zenodo.org/ (创建 draft)
3. 获取 draft DOI (格式: `10.5281/zenodo.XXXXXXX`)
4. 在 Data Availability 填入:

```
Data Availability Statement
--------------------------
All code and processed data supporting this study are available at
Zenodo (https://doi.org/10.5281/zenodo.XXXXXXX). Raw TCGA expression
data were downloaded from UCSC Xena Toil (toil.xenahubs.net). DDR
scarring scores were downloaded from GDC (gdc.cancer.gov/about-data/
publications/PanCan-DDR-2018). TCPA RPPA data from tcpaportal.org.
cBioPortal PanCancer Atlas data from cbioportal.org.
```

---

## 5. SI 分母一致性 (Methods)

**问题**: Methods 写 TOIL 缺 `NSMCE3/SLF1/SLF2`, 但主文出现 "6 subunits"

**修复**: 全文统一为:

**Methods (SI definition)**:
```
Stoichiometric Imbalance (SI) was computed as the variance of z-scored
expression values across 5 TOIL-available SMC5/6 subunits (SMC5, SMC6,
NSMCE1, NSMCE2, NSMCE4A), with SIMC1 included as an auxiliary subunit
when available. NSMCE3, SLF1, and SLF2 were not consistently quantified
in the TOIL RSEM matrix and were excluded from the primary SI to ensure
cross-sample comparability. The optimal SI cutpoint (0.423) was
determined by surv_cutpoint on TCGA overall survival.
```

**主文所有 "6 subunits" 替换为**:
```
"5 TOIL-available subunits (SMC5/SMC6/NSMCE1/NSMCE2/NSMCE4A) + SIMC1
as auxiliary"
```

**Checklist** (Ctrl+F 全文搜索):
- [ ] "6 subunits" → "5 TOIL-available subunits + SIMC1 auxiliary"
- [ ] "eight subunits" → "5 TOIL-available subunits + SIMC1 auxiliary"
- [ ] "8 subunits" → "5 TOIL-available subunits + SIMC1 auxiliary"
- [ ] Methods SI definition 段落已更新
- [ ] Figure 1 caption 已更新
- [ ] Supplementary Methods 已更新
