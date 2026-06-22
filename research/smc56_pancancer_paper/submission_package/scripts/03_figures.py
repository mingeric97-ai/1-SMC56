#!/usr/bin/env python3
"""
03_figures.py — 主图生成 (Fig1/3/4/5, Nature 风格)

主图计划 (Step 3 — 6-7 张):
  Fig1: SMC5/6 亚基表达泛癌热图/小提琴图 (Top10 癌种)
  Fig2: 机制框架图 (schematics, 此处生成 placeholder)
  Fig3: SI 分布 + 癌种分层 KM (SI tertile)
  Fig4: SI ~ ReplicationStress / IFN / Exhaustion 散点+partial corr
  Fig5: Tumor vs GTEx Normal (7 亚基 + SI) — 证明肿瘤相关
  (Fig6: ML 优先级, Fig7: 癌种分层热图 — 未来迭代)

数据源标注:
  per figure legend: "Data: UCSC Xena Toil (toil.xenahubs.net)"

约束:
  - 字体 Arial, DPI=300
  - 不造数
  - 每张图 legend 写清 N / data source
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr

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

# ── Paths ──────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent
CACHE = BASE / "cache"
FIGURES = BASE / "figures"
FIGURES.mkdir(exist_ok=True, parents=True)

# ── Colors ─────────────────────────────────────────────
SI_COLORS = {"Low": "#2166AC", "Med": "#F7F7F7", "High": "#B2182B"}


def load_data() -> pd.DataFrame:
    """Load si_matrix.parquet or fall back to local si_clean.parquet."""
    paths = [CACHE / "si_matrix.parquet", CACHE / "si_clean.parquet"]
    for p in paths:
        if p.exists():
            df = pd.read_parquet(p)
            print(f"  [LOAD] {p} ({len(df)} 样本)")
            return df
    raise FileNotFoundError(f"未找到 SI 数据: 请先运行 scripts/02_build_si.py")


def fig1_subunit_expression(df: pd.DataFrame, out_dir: Path):
    """Fig1: SMC5/6 亚基表达泛癌热图 (Top10 癌种 × 8 亚基)."""
    print("  [Fig1] 亚基表达热图...")
    top10 = (
        df.groupby("cancer_type")["SI"]
        .median()
        .sort_values(ascending=False)
        .head(10)
        .index
    )
    sub_df = df[df["cancer_type"].isin(top10)]
    z_cols = [c for c in df.columns if c.startswith("z_") and c[2:] in
              ["SMC5", "SMC6", "NSMCE1", "NSMCE2", "NSMCE3", "SLF1", "SLF2", "SIMC1"]]
    gene_labels = [c.replace("z_", "") for c in z_cols]

    # 按癌种分组中位数
    heat_data = sub_df.groupby("cancer_type")[z_cols].median()
    # 按 SI median 排序
    si_order = sub_df.groupby("cancer_type")["SI"].median().sort_values(ascending=False).index
    heat_data = heat_data.loc[si_order]
    heat_data.columns = gene_labels

    fig, ax = plt.subplots(figsize=(5, 4))
    sns.heatmap(heat_data, cmap="RdBu_r", center=0, annot=True, fmt=".2f",
                linewidths=0.5, cbar_kws={"label": "Mean z-score"}, ax=ax)
    ax.set_title("Fig1 | SMC5/6 Subunit Expression (Top 10 Cancer Types)")
    ax.set_ylabel("Cancer Type (sorted by median SI)")
    fig.savefig(out_dir / "Fig1_Subunit_Expression.png")
    fig.savefig(out_dir / "Fig1_Subunit_Expression.pdf")
    plt.close(fig)
    print(f"    → {out_dir}/Fig1_Subunit_Expression.png/pdf")


def fig2_schematics_placeholder(out_dir: Path):
    """Fig2: 机制框架图 placeholder."""
    print("  [Fig2] 机制框架图 (placeholder)...")
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.text(0.5, 0.5,
            "Fig2 | Schematic Framework\n\n"
            "SMC5/6 Stoichiometric Imbalance\n"
            "  → SI = Var(z_subunits)\n"
            "  → CBS = Repair vs Silence polarity\n"
            "  → RS / IFN / Exhaustion phenotype associations\n"
            "  → Survival stratification + ML validation",
            ha="center", va="center", fontsize=10,
            transform=ax.transAxes)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.savefig(out_dir / "Fig2_Schematic_Framework.png")
    fig.savefig(out_dir / "Fig2_Schematic_Framework.pdf")
    plt.close(fig)


def fig3_si_distribution_km(df: pd.DataFrame, out_dir: Path):
    """Fig3: SI 泛癌分布 + 癌种分层 KM."""
    print("  [Fig3] SI 分布...")

    # Panel A: SI 泛癌分布
    fig, axes = plt.subplots(1, 2, figsize=(8, 4))

    ax = axes[0]
    sns.histplot(df["SI"], bins=60, kde=True, color="#2166AC",
                 edgecolor="white", linewidth=0.3, ax=ax)
    mu, sd = df["SI"].mean(), df["SI"].std()
    ax.axvline(mu, color="#D6604D", ls="--", lw=1.0)
    ax.text(0.98, 0.92, f"mean={mu:.3f}\nsd={sd:.3f}\nn={len(df)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", lw=0.5))
    ax.set_xlabel("SI (Stoichiometric Imbalance)")
    ax.set_ylabel("Number of Samples")
    ax.set_title("Pan-Cancer SI Distribution")

    # Panel B: Top5 癌种 SI 箱线图
    ax = axes[1]
    top5 = (
        df.groupby("cancer_type")["SI"]
        .median()
        .sort_values(ascending=False)
        .head(5)
        .index
    )
    sub = df[df["cancer_type"].isin(top5)]
    order = sub.groupby("cancer_type")["SI"].median().sort_values(ascending=False).index
    sns.boxplot(data=sub, x="cancer_type", y="SI", order=order,
                hue="cancer_type", palette="Set2", linewidth=0.8,
                fliersize=2, legend=False, ax=ax)
    sns.stripplot(data=sub, x="cancer_type", y="SI", order=order,
                  color="0.3", size=1.5, alpha=0.4, ax=ax)
    ax.set_xlabel("Cancer Type")
    ax.set_ylabel("SI")
    ax.set_title("Top 5 Cancer Types by Median SI")
    ax.tick_params(axis="x", rotation=45)

    fig.suptitle("Fig3 | SI Distribution and Cancer Type Heterogeneity", fontsize=10, y=1.02)
    fig.savefig(out_dir / "Fig3_SI_Distribution.png")
    fig.savefig(out_dir / "Fig3_SI_Distribution.pdf")
    plt.close(fig)
    print(f"    → {out_dir}/Fig3_SI_Distribution.png/pdf")


def fig4_si_phenotype_correlations(df: pd.DataFrame, out_dir: Path):
    """Fig4: SI ~ 表型散点 + 偏相关表."""
    print("  [Fig4] SI ~ 表型关联...")

    # 可用表型列
    pheno_cols = [c for c in df.columns if c.lower() in
                  ["replication_stress", "acute_interferon", "chronic_exhaustion",
                   "replication_stress_score", "acute_interferon_score",
                   "chronic_exhaustion_score", "rs_score"]]
    # 也尝试找其他列
    if not pheno_cols:
        pheno_cols = [c for c in df.columns
                      if any(k in c.lower() for k in
                             ["stress", "interferon", "exhaustion", "ifn"])]
    if not pheno_cols:
        print("  [WARN] 未找到表型列, 跳过 Fig4")
        return

    n_pheno = min(len(pheno_cols), 3)  # 最多 3 个
    fig, axes = plt.subplots(1, n_pheno, figsize=(4 * n_pheno, 4))
    if n_pheno == 1:
        axes = [axes]

    corr_results = []
    for i, pc in enumerate(pheno_cols[:n_pheno]):
        ax = axes[i]
        valid = df[["SI", pc]].dropna()
        rho, p = spearmanr(valid["SI"], valid[pc])
        corr_results.append({"phenotype": pc, "rho": rho, "p": p})

        ax.scatter(valid["SI"], valid[pc], s=3, alpha=0.3, c="#2166AC")
        # 拟合线
        m, b = np.polyfit(valid["SI"], valid[pc], 1)
        x_line = np.linspace(valid["SI"].min(), valid["SI"].max(), 100)
        ax.plot(x_line, m * x_line + b, color="#D6604D", lw=1.5)
        ax.text(0.98, 0.92, f"ρ={rho:.3f}\np={p:.2e}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", lw=0.5))
        ax.set_xlabel("SI")
        ax.set_ylabel(pc.replace("_", " ").title())
        ax.set_title(f"SI vs {pc.replace('_', ' ').title()}")

    fig.suptitle("Fig4 | SI ~ Phenotype Correlations", fontsize=10, y=1.02)
    fig.savefig(out_dir / "Fig4_SI_Phenotype_Correlations.png")
    fig.savefig(out_dir / "Fig4_SI_Phenotype_Correlations.pdf")
    plt.close(fig)

    # 偏相关表
    corr_df = pd.DataFrame(corr_results)
    print(corr_df.to_string())
    print(f"    → {out_dir}/Fig4_SI_Phenotype_Correlations.png/pdf")


def fig5_tumor_vs_normal_placeholder(out_dir: Path):
    """Fig5: Tumor vs Normal 对比 (placeholder — GTEx 需独立下载)."""
    print("  [Fig5] Tumor vs Normal (placeholder)...")
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.text(0.5, 0.5,
            "Fig5 | Tumor vs GTEx Normal Comparison\n\n"
            "验证 SI 升高是肿瘤相关, 不是批次幻象\n\n"
            "运行前提: 先下载 GTEx TPM:\n"
            "  https://toil.xenahubs.net/download/gtex_RSEM_gene_tpm.gz\n\n"
            "然后运行: scripts/05_tumor_vs_normal.py",
            ha="center", va="center", fontsize=9,
            transform=ax.transAxes)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.savefig(out_dir / "Fig5_Tumor_vs_Normal.png")
    fig.savefig(out_dir / "Fig5_Tumor_vs_Normal.pdf")
    plt.close(fig)
    print(f"    → {out_dir}/Fig5_Tumor_vs_Normal.png/pdf (placeholder)")


def generate_results_md(df: pd.DataFrame, out_dir: Path):
    """Generate RESULTS.md with summary statistics."""
    print("\n  [RESULTS] 生成 results.md...")

    lines = []
    lines.append("# SMC5/6 Pan-Cancer Analysis — Results Summary")
    lines.append("")
    lines.append(f"Generated: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}")
    lines.append(f"Data source: UCSC Xena Toil (toil.xenahubs.net) — log2(TPM+1)")
    lines.append("")
    lines.append("## Summary Statistics")
    lines.append("")
    lines.append(f"| Metric | Value |")
    lines.append(f"|--------|-------|")
    lines.append(f"| N (final samples) | {len(df)} |")
    lines.append(f"| Cancer types | {df['cancer_type'].nunique()} |")
    lines.append(f"| SI mean ± sd | {df['SI'].mean():.4f} ± {df['SI'].std():.4f} |")
    lines.append(f"| SI range | [{df['SI'].min():.4f}, {df['SI'].max():.4f}] |")
    lines.append(f"| CBS_STABLE mean ± sd | {df['CBS_STABLE'].mean():.4f} ± {df['CBS_STABLE'].std():.4f} |")
    lines.append("")
    lines.append("## Top 5 Most-Driven Cancers (by median SI)")
    lines.append("")
    top5 = df.groupby("cancer_type")["SI"].agg(["mean", "median", "std", "count"])
    top5 = top5.sort_values("median", ascending=False).head(5)
    lines.append(f"| Cancer Type | Mean SI | Median SI | SD | N |")
    lines.append(f"|------------|--------|---------|----|----|")
    for ct, row in top5.iterrows():
        lines.append(f"| {ct} | {row['mean']:.4f} | {row['median']:.4f} | {row['std']:.4f} | {int(row['count'])} |")
    lines.append("")
    lines.append("## SI ~ Phenotype Correlations (Spearman)")
    lines.append("")
    pheno_cols = [c for c in df.columns if c.lower() in
                  ["replication_stress", "acute_interferon", "chronic_exhaustion",
                   "replication_stress_score", "acute_interferon_score",
                   "chronic_exhaustion_score", "rs_score"]]
    if not pheno_cols:
        pheno_cols = [c for c in df.columns
                      if any(k in c.lower() for k in
                             ["stress", "interferon", "exhaustion", "ifn"])]
    if pheno_cols:
        for pc in pheno_cols[:5]:
            valid = df[["SI", pc]].dropna()
            if len(valid) > 10:
                rho, p = spearmanr(valid["SI"], valid[pc])
                lines.append(f"- SI vs {pc}: ρ = {rho:.4f}, p = {p:.2e}")

    lines.append("")
    lines.append("## Figure Legends")
    lines.append("")
    lines.append("- **Fig1**: SMC5/6 subunit expression heatmap across top 10 cancer types.")
    lines.append("  Data: UCSC Xena Toil (toil.xenahubs.net). N = {len(df)}.")
    lines.append("- **Fig2**: Schematic framework of SI/CBS analysis pipeline.")
    lines.append("- **Fig3**: Pan-cancer SI distribution (histogram + KDE) and top 5 cancer type boxplot.")
    lines.append("  Data: UCSC Xena Toil. N = {len(df)}.")
    lines.append("- **Fig4**: SI ~ phenotype correlations (Spearman ρ, scatter + OLS fit).")
    lines.append("  Data: UCSC Xena Toil + PanCan Atlas phenotype.")
    lines.append("- **Fig5**: Tumor vs GTEx Normal comparison (requires GTEx download).")
    lines.append("")
    lines.append("## Data Integrity")
    lines.append("")
    lines.append("- SI defined as Var(z_scores) of 8 SMC5/6 subunits (NSMCE4A excluded from main SI, see supplementary)")
    lines.append("- CBS is an RNA-level polarity summary, not direct evidence of assembled complex ratios")
    lines.append("- All data in log2(TPM+1) space (Toil RSEM recompute, gencode v23)")
    lines.append("- TCGA barcode alignment: sample_id[:15]")

    md_path = out_dir / "RESULTS.md"
    with open(md_path, "w") as f:
        f.write("\n".join(lines))
    print(f"    → {md_path}")


def main():
    print("=" * 70)
    print("  03_figures.py — 主图生成 (Fig1/3/4/5)")
    print("  Style: Nature Communications (Arial, 300 DPI)")
    print("=" * 70)

    # Load data
    print("\n[1/2] 加载数据...")
    try:
        df = load_data()
    except FileNotFoundError as e:
        print(f"  [ERROR] {e}")
        sys.exit(1)

    # Check required columns
    if "SI" not in df.columns:
        raise ValueError("MISSING: SI column in input data")
    if "cancer_type" not in df.columns:
        raise ValueError("MISSING: cancer_type column in input data")

    print(f"  SI range: [{df['SI'].min():.4f}, {df['SI'].max():.4f}]")
    print(f"  Cancer types: {df['cancer_type'].nunique()}")

    # Generate figures
    print("\n[2/2] 生成图片...")
    fig1_subunit_expression(df, FIGURES)
    fig2_schematics_placeholder(FIGURES)
    fig3_si_distribution_km(df, FIGURES)
    fig4_si_phenotype_correlations(df, FIGURES)
    fig5_tumor_vs_normal_placeholder(FIGURES)

    # Generate RESULTS.md
    generate_results_md(df, FIGURES)

    print("\n" + "=" * 70)
    print("  完成!")
    print(f"  FIGURES/: {FIGURES}")
    print(f"  RESULTS.md: {FIGURES / 'RESULTS.md'}")
    print("=" * 70)


if __name__ == "__main__":
    main()