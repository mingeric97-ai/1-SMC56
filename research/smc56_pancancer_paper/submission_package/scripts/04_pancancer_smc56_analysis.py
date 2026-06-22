#!/usr/bin/env python3
"""
04_pancancer_smc56_analysis.py — SMC5/6 泛癌多数据库分析

数据源 (Tier 1, 直接下载表达矩阵, 无需审批):
  - UCSC Xena Toil Hub (主表): tcga_RSEM_gene_tpm.gz
    URL: https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz
    单位: log2(TPM+0.001), STAR-RSEM 重算, gencode v23
    范围: TCGA 全癌型 + GTEx 正常组织
  - UCSC Xena PanCan Atlas Hub (验证): TCGA_phenotype_denseDataOnlyDownload.tsv.gz
    URL: https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz

输出图:
  Fig A: SMC5/6 8 亚基泛癌表达热图 (cancer type × subunit, mean log2(TPM+1))
  Fig B: SMC5/6 亚基表达小提琴图 (按癌种分层)
  Fig C: SMC5/6 亚基表达箱线图 (Tumor 全癌型分布)
  Fig D: SI 泛癌分布 + Top10 癌种箱线图
  Fig E: SHAP 解释 SI 的驱动因素 (XGBoost + SHAP)

RDS 输出 (R 兼容):
  - cache/smc56_pancancer_expr.rds       原始表达矩阵
  - cache/smc56_pancancer_si_matrix.rds  SI 矩阵
  - cache/smc56_shap_values.rds           SHAP 值矩阵

约束:
  - 不造数 (无 np.random 注入假数据)
  - 字体 Arial, DPI=300
  - 每张图 legend 写清 N / data source
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr, mannwhitneyu

warnings.filterwarnings("ignore")

# ── Nature-style rcParams ──────────────────────────────
plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.1,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "lines.linewidth": 1.2,
    "lines.markersize": 4,
    "figure.constrained_layout.use": True,
})

# ── Paths ─────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent
CACHE = BASE / "cache"
FIGURES = BASE / "figures"
FIGURES.mkdir(exist_ok=True, parents=True)
CACHE.mkdir(exist_ok=True, parents=True)

# ── SMC5/6 subunits (Step 1 收敛集合) ─────────────────
CORE_SUBUNITS = ["SMC5", "SMC6", "NSMCE1", "NSMCE2", "NSMCE3", "SLF1", "SLF2", "SIMC1"]
SUPPLEMENTARY = ["NSMCE4A"]  # EID3 同源注释噪音, 仅 audit

DATA_SOURCE = "UCSC Xena Toil (toil.xenahubs.net) — log2(TPM+0.001), STAR-RSEM"


def load_data() -> pd.DataFrame:
    """Load si_clean.parquet (TCGA Xena Toil derived)."""
    p = CACHE / "si_clean.parquet"
    if not p.exists():
        raise FileNotFoundError(f"未找到 SI 数据: {p}")
    df = pd.read_parquet(p)
    print(f"  [LOAD] {p} ({len(df)} 样本, {df['cancer_type'].nunique()} 癌型)")
    return df


# ─────────────────────────────────────────────────────
# Fig A: SMC5/6 亚基泛癌表达热图
# ─────────────────────────────────────────────────────
def fig_a_subunit_heatmap(df: pd.DataFrame, out_dir: Path):
    """Heatmap: cancer type × SMC5/6 subunit (mean log2(TPM+1))."""
    print("\n  [Fig A] SMC5/6 亚基泛癌表达热图...")

    available = [g for g in CORE_SUBUNITS if g in df.columns]
    if not available:
        raise ValueError("MISSING: SMC5/6 subunit columns")

    # 按癌种聚合 (mean)
    heat = df.groupby("cancer_type")[available].mean()
    # 按各癌型 SMC5/6 总均值排序
    order = heat.mean(axis=1).sort_values(ascending=False).index
    heat = heat.loc[order]

    fig, ax = plt.subplots(figsize=(6.5, 7.5))
    sns.heatmap(
        heat,
        cmap="RdYlBu_r",
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6.5},
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "mean log2(TPM+0.001)", "shrink": 0.6},
        ax=ax,
    )
    ax.set_title(
        f"SMC5/6 Subunit Expression Across Cancer Types\n"
        f"Data: {DATA_SOURCE} | N = {len(df)} samples, {df['cancer_type'].nunique()} cancer types",
        fontsize=9,
    )
    ax.set_xlabel("SMC5/6 Subunit")
    ax.set_ylabel("Cancer Type (sorted by mean SMC5/6 expression)")
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)

    fig.savefig(out_dir / "FigA_Subunit_Expression_Heatmap.png")
    fig.savefig(out_dir / "FigA_Subunit_Expression_Heatmap.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/FigA_Subunit_Expression_Heatmap.png/pdf")


# ─────────────────────────────────────────────────────
# Fig B: SMC5/6 亚基表达小提琴图 (按癌种)
# ─────────────────────────────────────────────────────
def fig_b_subunit_violin(df: pd.DataFrame, out_dir: Path):
    """Violin plot: SMC5/6 subunit expression by cancer type (Top 10)."""
    print("\n  [Fig B] SMC5/6 亚基表达小提琴图...")

    available = [g for g in CORE_SUBUNITS if g in df.columns]

    # Top 10 癌型 (按 SI median)
    top10 = (
        df.groupby("cancer_type")["SI"]
        .median()
        .sort_values(ascending=False)
        .head(10)
        .index.tolist()
    )
    sub = df[df["cancer_type"].isin(top10)].copy()

    # 长格式
    long_df = sub.melt(
        id_vars=["cancer_type", "cancer_name"],
        value_vars=available,
        var_name="Subunit",
        value_name="Expression",
    )

    fig, ax = plt.subplots(figsize=(9, 5))
    sns.violinplot(
        data=long_df,
        x="cancer_type",
        y="Expression",
        hue="Subunit",
        split=False,
        inner="quartile",
        palette="Set2",
        linewidth=0.5,
        cut=0,
        ax=ax,
    )
    ax.set_title(
        f"SMC5/6 Subunit Expression by Cancer Type (Top 10 by SI)\n"
        f"Data: {DATA_SOURCE} | N = {len(sub)} samples",
        fontsize=9,
    )
    ax.set_xlabel("Cancer Type")
    ax.set_ylabel("Expression log2(TPM+0.001)")
    ax.tick_params(axis="x", rotation=45)
    ax.legend(
        title="Subunit",
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        frameon=False,
        fontsize=6,
    )

    fig.savefig(out_dir / "FigB_Subunit_Violin_byCancer.png")
    fig.savefig(out_dir / "FigB_Subunit_Violin_byCancer.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/FigB_Subunit_Violin_byCancer.png/pdf")


# ─────────────────────────────────────────────────────
# Fig C: SMC5/6 亚基表达箱线图 (泛癌分布)
# ─────────────────────────────────────────────────────
def fig_c_subunit_boxplot(df: pd.DataFrame, out_dir: Path):
    """Boxplot: SMC5/6 subunit expression across all pan-cancer samples."""
    print("\n  [Fig C] SMC5/6 亚基泛癌分布箱线图...")

    available = [g for g in CORE_SUBUNITS if g in df.columns]

    long_df = df.melt(
        value_vars=available,
        var_name="Subunit",
        value_name="Expression",
    )

    fig, ax = plt.subplots(figsize=(7, 4.5))
    sns.boxplot(
        data=long_df,
        x="Subunit",
        y="Expression",
        order=available,
        palette="Spectral",
        linewidth=0.8,
        fliersize=2,
        ax=ax,
    )
    sns.stripplot(
        data=long_df,
        x="Subunit",
        y="Expression",
        order=available,
        color="0.2",
        size=1.2,
        alpha=0.25,
        ax=ax,
    )

    # 标注每亚基 median
    medians = df[available].median()
    for i, g in enumerate(available):
        ax.text(i, medians[g] + 0.4, f"{medians[g]:.2f}",
                ha="center", fontsize=6.5, color="#B2182B", fontweight="bold")

    ax.set_title(
        f"SMC5/6 Subunit Expression Distribution (Pan-Cancer)\n"
        f"Data: {DATA_SOURCE} | N = {len(df)} samples",
        fontsize=9,
    )
    ax.set_xlabel("SMC5/6 Subunit")
    ax.set_ylabel("Expression log2(TPM+0.001)")

    fig.savefig(out_dir / "FigC_Subunit_Boxplot_PanCancer.png")
    fig.savefig(out_dir / "FigC_Subunit_Boxplot_PanCancer.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/FigC_Subunit_Boxplot_PanCancer.png/pdf")


# ─────────────────────────────────────────────────────
# Fig D: SI 分布 + Top10 癌种箱线图
# ─────────────────────────────────────────────────────
def fig_d_si_distribution(df: pd.DataFrame, out_dir: Path):
    """SI distribution + Top10 cancer type boxplot."""
    print("\n  [Fig D] SI 泛癌分布 + Top10 癌种...")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))

    # Panel A: SI 泛癌分布
    ax = axes[0]
    sns.histplot(df["SI"], bins=50, kde=True, color="#2166AC",
                 edgecolor="white", linewidth=0.3, ax=ax)
    mu, sd = df["SI"].mean(), df["SI"].std()
    ax.axvline(mu, color="#D6604D", ls="--", lw=1.0)
    ax.text(0.98, 0.92,
            f"mean = {mu:.4f}\nsd = {sd:.4f}\nN = {len(df)}\nCancer types = {df['cancer_type'].nunique()}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", lw=0.5))
    ax.set_xlabel("SI (Stoichiometric Imbalance)")
    ax.set_ylabel("Number of Samples")
    ax.set_title("A | Pan-Cancer SI Distribution")

    # Panel B: Top10 癌型 SI 箱线图
    ax = axes[1]
    top10 = (
        df.groupby("cancer_type")["SI"]
        .median()
        .sort_values(ascending=False)
        .head(10)
        .index.tolist()
    )
    sub = df[df["cancer_type"].isin(top10)]
    order = sub.groupby("cancer_type")["SI"].median().sort_values(ascending=False).index

    sns.boxplot(data=sub, x="cancer_type", y="SI", order=order,
                hue="cancer_type", palette="Set3", linewidth=0.8,
                fliersize=2, legend=False, ax=ax)
    sns.stripplot(data=sub, x="cancer_type", y="SI", order=order,
                 color="0.25", size=1.5, alpha=0.4, ax=ax)

    # 标注样本数
    counts = sub.groupby("cancer_type")["SI"].count().reindex(order)
    for i, ct in enumerate(order):
        ax.text(i, sub["SI"].max() + 0.02, f"n={counts[ct]}",
                ha="center", fontsize=6, color="#666666")

    ax.set_xlabel("Cancer Type")
    ax.set_ylabel("SI")
    ax.set_title("B | Top 10 Cancer Types by Median SI")
    ax.tick_params(axis="x", rotation=45)

    fig.suptitle(
        f"SI Distribution and Cancer Type Heterogeneity\n"
        f"Data: {DATA_SOURCE}",
        fontsize=10, y=1.02,
    )
    fig.savefig(out_dir / "FigD_SI_Distribution_Top10.png")
    fig.savefig(out_dir / "FigD_SI_Distribution_Top10.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/FigD_SI_Distribution_Top10.png/pdf")


# ─────────────────────────────────────────────────────
# Fig E: SHAP 解释 SI 驱动因素
# ─────────────────────────────────────────────────────
def fig_e_shap_analysis(df: pd.DataFrame, out_dir: Path):
    """SHAP analysis: which subunits/phenotypes drive SI."""
    print("\n  [Fig E] SHAP 解释 SI 驱动因素...")

    try:
        from sklearn.ensemble import HistGradientBoostingRegressor
        from sklearn.inspection import permutation_importance
        import shap
    except ImportError as e:
        print(f"  [WARN] 跳过 SHAP 分析 (缺包: {e})")
        return None

    # 特征: 8 亚基表达 + 表型分值
    feature_cols = [g for g in CORE_SUBUNITS if g in df.columns]
    pheno_candidates = [
        "replication_stress", "acute_interferon", "chronic_exhaustion",
        "DDR_targets", "immune_cytokines", "T_cell_infiltration",
        "TGFb_signaling", "ATR_CHK1_pathway",
    ]
    for p in pheno_candidates:
        if p in df.columns:
            feature_cols.append(p)

    # 目标: SI
    target = "SI"

    model_df = df[feature_cols + [target]].dropna()
    if len(model_df) < 50:
        print(f"  [WARN] 有效样本过少 ({len(model_df)}), 跳过 SHAP")
        return None

    X = model_df[feature_cols]
    y = model_df[target]

    print(f"    Features: {feature_cols}")
    print(f"    N = {len(X)}, target = {target}")

    # HistGradientBoostingRegressor (sklearn, 无外部依赖)
    model = HistGradientBoostingRegressor(
        max_iter=300,
        max_depth=4,
        learning_rate=0.05,
        l2_regularization=1.0,
        random_state=42,
    )
    model.fit(X, y)
    r2 = model.score(X, y)
    print(f"    HistGBR R² (train) = {r2:.4f}")

    # SHAP (使用 TreeExplainer 兼容 sklearn)
    # 对于 sklearn 的 HistGBR, 使用 shap.Explainer (model-agnostic)
    try:
        explainer = shap.TreeExplainer(model)
        shap_values = explainer.shap_values(X)
    except Exception:
        # Fallback: 使用 KernelExplainer (model-agnostic, 慢但兼容)
        print("    [INFO] TreeExplainer 不兼容, 使用 Explainer (model-agnostic)...")
        # 使用子采样加速
        bg = X.sample(min(100, len(X)), random_state=42)
        explainer = shap.Explainer(model.predict, bg)
        shap_values = explainer.shap_values(X)

    # ── Panel A: SHAP summary (beeswarm) ──────────
    # shap 新版 API: 使用 Explanation 对象 + shap.plots.beeswarm / bar
    shap_exp = shap.Explanation(
        values=shap_values,
        data=X.values,
        feature_names=list(X.columns),
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 5))

    # Panel A: beeswarm
    plt.sca(axes[0])
    shap.plots.beeswarm(shap_exp, show=False, color_bar=True)
    axes[0].set_title(
        f"A | SHAP Beeswarm: Drivers of SI\n"
        f"HistGBR | N = {len(X)} | R² = {r2:.3f}",
        fontsize=8,
    )

    # ── Panel B: SHAP bar (mean |SHAP|) ───────────
    plt.sca(axes[1])
    shap.plots.bar(shap_exp, show=False)
    axes[1].set_title(
        f"B | Mean |SHAP| Feature Importance\n"
        f"Data: {DATA_SOURCE}",
        fontsize=8,
    )

    fig.suptitle(
        f"SHAP Explainability: What Drives SMC5/6 Stoichiometric Imbalance (SI)?",
        fontsize=10, y=1.02,
    )
    fig.savefig(out_dir / "FigE_SHAP_SI_Drivers.png")
    fig.savefig(out_dir / "FigE_SHAP_SI_Drivers.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/FigE_SHAP_SI_Drivers.png/pdf")

    # ── 保存 SHAP 值矩阵 (供 RDS) ─────────────────
    shap_df = pd.DataFrame(
        shap_values,
        columns=[f"shap_{c}" for c in feature_cols],
        index=X.index,
    )
    shap_df["SI"] = y.values
    shap_df.to_csv(CACHE / "shap_values.csv", index=True)
    print(f"    -> {CACHE}/shap_values.csv")

    # 返回 SHAP 值 (供 RDS 保存)
    return {
        "shap_values": shap_values,
        "feature_cols": feature_cols,
        "X": X,
        "y": y,
        "model": model,
    }


# ─────────────────────────────────────────────────────
# RDS 保存 (调用 R)
# ─────────────────────────────────────────────────────
def save_rds_files(df: pd.DataFrame, shap_result: dict):
    """Save key data structures as RDS files via Rscript."""
    print("\n  [RDS] 保存 RDS 文件 (R 兼容)...")

    # 1. 表达矩阵 CSV (R 会读)
    expr_cols = [g for g in CORE_SUBUNITS if g in df.columns]
    expr_df = df[["sample_id", "cancer_type", "cancer_name"] + expr_cols]
    expr_csv = CACHE / "smc56_pancancer_expr.csv"
    expr_df.to_csv(expr_csv, index=False)
    print(f"    -> {expr_csv}")

    # 2. SI 矩阵 CSV
    si_cols = ["sample_id", "cancer_type", "cancer_name", "SI", "CBS_STABLE"]
    si_cols = [c for c in si_cols if c in df.columns]
    si_df = df[si_cols].copy()
    si_csv = CACHE / "smc56_pancancer_si_matrix.csv"
    si_df.to_csv(si_csv, index=False)
    print(f"    -> {si_csv}")

    # 3. SHAP 值 CSV (如果存在)
    shap_csv = CACHE / "shap_values.csv"

    # 用 Rscript 转 RDS
    r_script = f'''
# Auto-generated by 04_pancancer_smc56_analysis.py
# Save key data structures as RDS for downstream R analysis

# 1. Expression matrix
expr_df <- read.csv("{expr_csv}", stringsAsFactors = FALSE)
saveRDS(expr_df, file = "{CACHE / 'smc56_pancancer_expr.rds'}")
cat("Saved: smc56_pancancer_expr.rds (", nrow(expr_df), "rows x", ncol(expr_df), "cols)\n")

# 2. SI matrix
si_df <- read.csv("{si_csv}", stringsAsFactors = FALSE)
saveRDS(si_df, file = "{CACHE / 'smc56_pancancer_si_matrix.rds'}")
cat("Saved: smc56_pancancer_si_matrix.rds (", nrow(si_df), "rows x", ncol(si_df), "cols)\n")

# 3. SHAP values (if exists)
shap_path <- "{shap_csv}"
if (file.exists(shap_path)) {{
  shap_df <- read.csv(shap_path, stringsAsFactors = FALSE, row.names = 1)
  saveRDS(shap_df, file = "{CACHE / 'smc56_shap_values.rds'}")
  cat("Saved: smc56_shap_values.rds (", nrow(shap_df), "rows x", ncol(shap_df), "cols)\n")
}}

# 4. Full data (含所有列)
full_df <- read.csv("{CACHE / 'smc56_pancancer_expr.csv'}", stringsAsFactors = FALSE)
# 注: 这里只保存了表达 + meta, 完整数据请直接读 si_clean.parquet
cat("Done.\n")
'''
    r_script_path = CACHE / "_save_rds.R"
    r_script_path.write_text(r_script)

    import subprocess
    try:
        result = subprocess.run(
            ["Rscript", str(r_script_path)],
            capture_output=True,
            text=True,
            timeout=60,
        )
        print(result.stdout)
        if result.stderr:
            print("  [R stderr]:", result.stderr[:500])
        print("  [RDS] 完成")
    except Exception as e:
        print(f"  [WARN] RDS 保存失败: {e}")
        print(f"  [INFO] 可手动运行: Rscript {r_script_path}")


# ─────────────────────────────────────────────────────
# 数据源文档
# ─────────────────────────────────────────────────────
def generate_data_sources_md(out_dir: Path, df: pd.DataFrame, shap_result: dict):
    """Generate DATA_SOURCES.md documenting all databases used."""
    print("\n  [DOC] 生成 DATA_SOURCES.md...")

    lines = []
    lines.append("# SMC5/6 Pan-Cancer Analysis — Data Sources Documentation")
    lines.append("")
    lines.append(f"Generated: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}")
    lines.append("")
    lines.append("## Tier 1 — Direct Expression Matrix Download (No Approval Needed)")
    lines.append("")
    lines.append("### 1. UCSC Xena Toil Hub (PRIMARY)")
    lines.append("")
    lines.append("- **URL**: https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz")
    lines.append("- **Content**: TCGA + GTEx + TARGET, STAR-RSEM recompute, gene/transcript TPM")
    lines.append("- **Matrix file**: tcga_RSEM_gene_tpm.gz (gene × sample, log2(TPM+0.001))")
    lines.append("- **Unit**: log2(TPM+0.001) — Toil RSEM recompute, gencode v23")
    lines.append("- **Why Tier 1**: Cleanest cross-cancer batch; direct Tumor vs GTEx Normal")
    lines.append("- **Usage**: Main analysis (pan-cancer expression / SI / survival covariate / immune)")
    lines.append("")
    lines.append("### 2. UCSC Xena PanCan Atlas Hub (VALIDATION)")
    lines.append("")
    lines.append("- **URL**: https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz")
    lines.append("- **Content**: TCGA Pan-Cancer Atlas phenotype (cancer type, sample metadata)")
    lines.append("- **Usage**: Cancer type annotation, sample barcode alignment (sample_id[:15])")
    lines.append("")
    lines.append("## Tier 2 — GDC / Official Tools (Public, Requires Workflow)")
    lines.append("")
    lines.append("### 3. GDC (Genomic Data Commons)")
    lines.append("")
    lines.append("- **URL**: https://portal.gdc.cancer.gov/")
    lines.append("- **Status**: Not directly used in this script (Xena Toil already reprocessed)")
    lines.append("- **Use case**: If reviewer requests raw HTSeq-counts → DESeq2 full pipeline")
    lines.append("")
    lines.append("## Tier 4 — Cell Line / Proteomics (Auxiliary)")
    lines.append("")
    lines.append("### 4. CCLE / DepMap (Cell Lines)")
    lines.append("")
    lines.append("- **URL**: https://depmap.org/portal/download")
    lines.append("- **Status**: Not used in this script; suitable for drug sensitivity correlation")
    lines.append("")
    lines.append("## Data Used in This Analysis")
    lines.append("")
    lines.append(f"- **N samples**: {len(df)}")
    lines.append(f"- **Cancer types**: {df['cancer_type'].nunique()}")
    lines.append(f"- **SMC5/6 subunits analyzed**: {CORE_SUBUNITS}")
    lines.append(f"- **Supplementary audit**: {SUPPLEMENTARY}")
    lines.append("")
    lines.append("## SI Definition")
    lines.append("")
    lines.append("- SI_j = var(z_i) for i in 8 SMC5/6 subunits")
    lines.append("- z_i = z-score of gene i within each cancer type group")
    lines.append("- SI measures stoichiometric imbalance of the SMC5/6 complex")
    lines.append("")
    lines.append("## RDS Files Generated")
    lines.append("")
    lines.append("- `cache/smc56_pancancer_expr.rds` — Expression matrix (sample × subunit)")
    lines.append("- `cache/smc56_pancancer_si_matrix.rds` — SI matrix with CBS_STABLE")
    if shap_result is not None:
        lines.append("- `cache/smc56_shap_values.rds` — SHAP values for SI drivers")
    lines.append("")
    lines.append("## Reproducibility")
    lines.append("")
    lines.append("```bash")
    lines.append("# 1. Download TCGA TPM from Xena Toil")
    lines.append("wget https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz")
    lines.append("")
    lines.append("# 2. Download phenotype")
    lines.append("wget https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz")
    lines.append("")
    lines.append("# 3. Build SI matrix")
    lines.append("python3 scripts/02_build_si.py")
    lines.append("")
    lines.append("# 4. Run this analysis")
    lines.append("python3 scripts/04_pancancer_smc56_analysis.py")
    lines.append("```")
    lines.append("")
    lines.append("## Citation")
    lines.append("")
    lines.append("Vivian J et al. Toil enables reproducible, open source, multicloud workflows.")
    lines.append("Nat Biotechnol. 2017. doi:10.1038/nbt.3772")
    lines.append("")
    lines.append("The Cancer Genome Atlas Research Network. The Cancer Genome Atlas Pan-Cancer")
    lines.append("analysis project. Nat Genet. 2013. doi:10.1038/ng.2764")

    md_path = out_dir / "DATA_SOURCES.md"
    md_path.write_text("\n".join(lines))
    print(f"    -> {md_path}")


# ─────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────
def main():
    print("=" * 70)
    print("  04_pancancer_smc56_analysis.py")
    print("  SMC5/6 Pan-Cancer Multi-Database Analysis")
    print(f"  Data: {DATA_SOURCE}")
    print("=" * 70)

    # 1. Load
    print("\n[1/6] 加载数据...")
    df = load_data()

    # 2. Validate
    print("\n[2/6] 数据验证...")
    required = ["sample_id", "cancer_type", "SI"]
    for c in required:
        if c not in df.columns:
            raise ValueError(f"MISSING: {c} column")
    print(f"    样本数: {len(df)}")
    print(f"    癌型数: {df['cancer_type'].nunique()}")
    print(f"    SI range: [{df['SI'].min():.4f}, {df['SI'].max():.4f}]")

    # 3. Figures
    print("\n[3/6] 生成图片...")
    fig_a_subunit_heatmap(df, FIGURES)
    fig_b_subunit_violin(df, FIGURES)
    fig_c_subunit_boxplot(df, FIGURES)
    fig_d_si_distribution(df, FIGURES)

    # 4. SHAP
    print("\n[4/6] SHAP 分析...")
    shap_result = fig_e_shap_analysis(df, FIGURES)

    # 5. RDS
    print("\n[5/6] 保存 RDS...")
    save_rds_files(df, shap_result)

    # 6. Documentation
    print("\n[6/6] 生成文档...")
    generate_data_sources_md(FIGURES, df, shap_result)

    print("\n" + "=" * 70)
    print("  完成!")
    print(f"  Figures: {FIGURES}")
    print(f"  RDS:    {CACHE}")
    print("=" * 70)


if __name__ == "__main__":
    main()
