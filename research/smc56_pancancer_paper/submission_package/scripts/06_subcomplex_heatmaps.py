#!/usr/bin/env python3
"""
06_subcomplex_heatmaps.py — SMC5/6 亚复合物泛癌热图

依据手稿 0511SMC56_formula.docx 的公式体系:
  - 9 个核心亚基 → 3 个基础亚复合物 + 2 个动态招募复合物
  - 核心支架 (Core scaffold): SMC5, SMC6, NSMCE2
  - 调控复合物 (Regulatory): NSMCE1, NSMCE3, NSMCE4A
  - 定位复合物 (Localization): SLF1, SLF2, SIMC1
  - 修复型 (Repair): SLF1 + SLF2 → E_repair
  - 沉默型 (Silence): SIMC1 + SLF2 → E_silence
  - CBS = log2((E_repair + ε) / (E_silence + ε))

数据源 (真实):
  - UCSC Xena Toil: tcga_RSEM_gene_tpm.gz (log2(TPM+0.001), STAR-RSEM)
    URL: https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz
  - GDC PanCan-DDR-2018: DDRscores.tsv (HRD/aneuploidy)
    URL: https://gdc.cancer.gov/about-data/publications/PanCan-DDR-2018

输出图:
  Fig1: 9 亚基泛癌表达热图 (cancer × subunit, 全景)
  Fig2: 3 亚复合物分别热图 (core / regulatory / localization)
  Fig3: CBS + E_repair + E_silence 泛癌热图
  Fig4: 亚基 z-score 热图 (within cancer type)
  Fig5: 亚复合物活性 vs HRD 散点矩阵

RDS 输出:
  cache/subcomplex_heatmap_data.rds
  cache/cbs_pancancer_matrix.rds
"""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")

# ── Nature-style rcParams ──────────────────────────────
plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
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
    "figure.constrained_layout.use": True,
})

BASE = Path(__file__).resolve().parent.parent
CACHE = BASE / "cache"
FIGS = BASE / "figures"
FIGS.mkdir(exist_ok=True, parents=True)

# ── Manuscript-defined sub-complexes ──────────────────
SUBCOMPLEXES = {
    "Core Scaffold\n(SMC5/SMC6/NSMCE2)": ["SMC5", "SMC6", "NSMCE2"],
    "Regulatory\n(NSMCE1/NSMCE3/NSMCE4A)": ["NSMCE1", "NSMCE3", "NSMCE4A"],
    "Localization\n(SLF1/SLF2/SIMC1)": ["SLF1", "SLF2", "SIMC1"],
}
ALL_SUBUNITS = ["SMC5", "SMC6", "NSMCE2", "NSMCE1", "NSMCE3", "NSMCE4A",
                "SLF1", "SLF2", "SIMC1"]

DATA_SOURCE = "UCSC Xena Toil (toil.xenahubs.net) — log2(TPM+0.001), STAR-RSEM"


def load_data():
    """Load SI matrix with all subunits and computed indices."""
    df = pd.read_parquet(CACHE / "si_clean.parquet")
    print(f"  [LOAD] {len(df)} samples, {df['cancer_type'].nunique()} cancer types")
    return df


# ─────────────────────────────────────────────────────
# Fig 1: 9 亚基泛癌表达热图 (全景)
# ─────────────────────────────────────────────────────
def fig1_all_subunits_heatmap(df, out_dir):
    """Heatmap: cancer type × 9 subunits (mean log2(TPM+0.001))."""
    print("\n  [Fig 1] 9 亚基泛癌表达热图...")

    available = [g for g in ALL_SUBUNITS if g in df.columns]
    heat = df.groupby("cancer_type")[available].mean()
    # Sort by total mean expression
    order = heat.mean(axis=1).sort_values(ascending=False).index
    heat = heat.loc[order]

    fig, ax = plt.subplots(figsize=(7, 8))
    sns.heatmap(
        heat,
        cmap="RdYlBu_r",
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6},
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "mean log2(TPM+0.001)", "shrink": 0.6},
        ax=ax,
    )
    # Add sub-complex group annotations on top
    group_colors = {
        "Core Scaffold\n(SMC5/SMC6/NSMCE2)": "#2166AC",
        "Regulatory\n(NSMCE1/NSMCE3/NSMCE4A)": "#D6604D",
        "Localization\n(SLF1/SLF2/SIMC1)": "#4DAF4A",
    }
    for i, (name, genes) in enumerate(SUBCOMPLEXES.items()):
        start = available.index(genes[0])
        end = available.index(genes[-1]) + 1
        ax.add_patch(plt.Rectangle((start, -0.3), end - start, 0.3,
                                   facecolor=group_colors[name], clip_on=False))
        ax.text((start + end) / 2, -0.6, name.split("\n")[0],
                ha="center", va="top", fontsize=6, color=group_colors[name],
                fontweight="bold")

    ax.set_title(
        f"SMC5/6 Complex: 9 Subunit Expression Across Pan-Cancer\n"
        f"Data: {DATA_SOURCE} | N = {len(df)} samples, {df['cancer_type'].nunique()} cancer types",
        fontsize=9,
    )
    ax.set_xlabel("Subunit (grouped by sub-complex)")
    ax.set_ylabel("Cancer Type (sorted by mean expression)")
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)

    fig.savefig(out_dir / "Fig1_9Subunits_PanCancer_Heatmap.png")
    fig.savefig(out_dir / "Fig1_9Subunits_PanCancer_Heatmap.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/Fig1_9Subunits_PanCancer_Heatmap.png/pdf")


# ─────────────────────────────────────────────────────
# Fig 2: 3 亚复合物分别热图
# ─────────────────────────────────────────────────────
def fig2_subcomplex_heatmaps(df, out_dir):
    """3 panel heatmaps: core / regulatory / localization."""
    print("\n  [Fig 2] 3 亚复合物分别热图...")

    fig, axes = plt.subplots(1, 3, figsize=(14, 7))
    palettes = ["Blues", "Reds", "Greens"]

    for ax, (name, genes), pal in zip(axes, SUBCOMPLEXES.items(), palettes):
        available = [g for g in genes if g in df.columns]
        heat = df.groupby("cancer_type")[available].mean()
        order = heat.mean(axis=1).sort_values(ascending=False).index
        heat = heat.loc[order]

        sns.heatmap(
            heat,
            cmap=pal,
            annot=True,
            fmt=".2f",
            annot_kws={"size": 6.5},
            linewidths=0.3,
            linecolor="white",
            cbar_kws={"label": "log2(TPM+0.001)", "shrink": 0.5},
            ax=ax,
        )
        ax.set_title(f"{name}\nN = {len(df)} samples", fontsize=8)
        ax.set_xlabel("Subunit")
        ax.set_ylabel("Cancer Type" if ax == axes[0] else "")
        ax.tick_params(axis="x", rotation=30)
        ax.tick_params(axis="y", rotation=0)

    fig.suptitle(
        f"SMC5/6 Sub-Complex Expression Heatmaps\n"
        f"Data: {DATA_SOURCE}",
        fontsize=10, y=1.02,
    )
    fig.savefig(out_dir / "Fig2_SubComplex_Heatmaps.png")
    fig.savefig(out_dir / "Fig2_SubComplex_Heatmaps.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/Fig2_SubComplex_Heatmaps.png/pdf")


# ─────────────────────────────────────────────────────
# Fig 3: CBS + E_repair + E_silence 泛癌热图
# ─────────────────────────────────────────────────────
def fig3_cbs_heatmap(df, out_dir):
    """Heatmap: cancer type × CBS indices."""
    print("\n  [Fig 3] CBS + E_repair + E_silence 泛癌热图...")

    indices = ["C_core_scaffold", "C_regulatory", "E_repair", "E_silence", "CBS"]
    indices = [c for c in indices if c in df.columns]
    if not indices:
        print("  [WARN] CBS indices not found")
        return

    heat = df.groupby("cancer_type")[indices].mean()
    order = heat["CBS"].sort_values(ascending=False).index if "CBS" in indices else heat.mean(axis=1).sort_values(ascending=False).index
    heat = heat.loc[order]

    fig, ax = plt.subplots(figsize=(6.5, 7.5))
    sns.heatmap(
        heat,
        cmap="RdBu_r",
        center=0,
        annot=True,
        fmt=".3f",
        annot_kws={"size": 6.5},
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "Index value", "shrink": 0.6},
        ax=ax,
    )
    ax.set_title(
        f"SMC5/6 Functional Indices Across Pan-Cancer\n"
        f"C_core (scaffold) | C_reg (regulatory) | E_repair | E_silence | CBS\n"
        f"Data: {DATA_SOURCE} | N = {len(df)} samples",
        fontsize=9,
    )
    ax.set_xlabel("Functional Index")
    ax.set_ylabel("Cancer Type (sorted by CBS)")
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)

    fig.savefig(out_dir / "Fig3_CBS_Indices_Heatmap.png")
    fig.savefig(out_dir / "Fig3_CBS_Indices_Heatmap.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/Fig3_CBS_Indices_Heatmap.png/pdf")


# ─────────────────────────────────────────────────────
# Fig 4: 亚基 z-score 热图 (within cancer type)
# ─────────────────────────────────────────────────────
def fig4_zscore_heatmap(df, out_dir):
    """Heatmap: cancer type × subunit z-scores (within cancer type)."""
    print("\n  [Fig 4] 亚基 z-score 热图 (within cancer type)...")

    z_cols = [f"{g}_z" for g in ALL_SUBUNITS if f"{g}_z" in df.columns]
    if not z_cols:
        # Compute z-scores within cancer type
        for g in ALL_SUBUNITS:
            if g in df.columns:
                df[f"{g}_z"] = df.groupby("cancer_type")[g].transform(
                    lambda x: (x - x.mean()) / x.std()
                )
        z_cols = [f"{g}_z" for g in ALL_SUBUNITS if f"{g}_z" in df.columns]

    heat = df.groupby("cancer_type")[z_cols].mean()
    # Sort by SI (variance of z-scores)
    si_vals = df.groupby("cancer_type")["SI"].mean().sort_values(ascending=False)
    heat = heat.loc[si_vals.index]

    fig, ax = plt.subplots(figsize=(7, 8))
    sns.heatmap(
        heat,
        cmap="RdBu_r",
        center=0,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6},
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "mean z-score (within cancer type)", "shrink": 0.6},
        ax=ax,
    )
    ax.set_title(
        f"SMC5/6 Subunit Z-Score Heatmap (Within Cancer Type)\n"
        f"Sorted by mean SI (descending) | N = {len(df)} samples\n"
        f"Data: {DATA_SOURCE}",
        fontsize=9,
    )
    ax.set_xlabel("Subunit (z-scored)")
    ax.set_ylabel("Cancer Type (sorted by SI)")
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)

    fig.savefig(out_dir / "Fig4_Zscore_WithinCancer_Heatmap.png")
    fig.savefig(out_dir / "Fig4_Zscore_WithinCancer_Heatmap.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/Fig4_Zscore_WithinCancer_Heatmap.png/pdf")


# ─────────────────────────────────────────────────────
# Fig 5: 亚复合物活性 vs HRD 散点矩阵
# ─────────────────────────────────────────────────────
def fig5_subcomplex_vs_hrd(df, out_dir):
    """Scatter matrix: sub-complex indices vs HRD scores."""
    print("\n  [Fig 5] 亚复合物活性 vs HRD 散点矩阵...")

    ddr_dir = BASE / "data" / "PanCan-DDR-2018"
    if not (ddr_dir / "DDRscores.tsv").exists():
        print("  [SKIP] DDR data not found")
        return

    # Load DDR scores
    scores = pd.read_csv(ddr_dir / "DDRscores.tsv", sep="\t", header=None)
    col_names = pd.read_csv(ddr_dir / "Scores.tsv", header=None)[0].tolist()
    scores.columns = col_names
    samples = pd.read_csv(ddr_dir / "Samples.tsv", sep="\t", header=None,
                          names=["sample_id", "cancer"])
    scores["cancer"] = samples["cancer"].values

    # Aggregate by cancer type
    ddr_by_cancer = scores.groupby("cancer").agg({
        "HRD_Score": "median",
        "aneuploidy_score": "median",
        "genome_doublings": "median",
    }).reset_index()

    # Aggregate SI indices by cancer type
    indices = ["SI", "C_core_scaffold", "C_regulatory", "E_repair", "E_silence", "CBS"]
    indices = [c for c in indices if c in df.columns]
    si_by_cancer = df.groupby("cancer_type")[indices].median().reset_index()
    si_by_cancer.rename(columns={"cancer_type": "cancer"}, inplace=True)

    # Merge
    M = si_by_cancer.merge(ddr_by_cancer, on="cancer", how="inner")
    print(f"  Merged: {len(M)} cancer types")

    if len(M) < 5:
        print("  [WARN] Too few cancer types for scatter matrix")
        return

    # Scatter matrix
    plot_cols = ["SI", "C_core_scaffold", "C_regulatory", "E_repair", "E_silence", "CBS",
                 "HRD_Score", "aneuploidy_score"]
    plot_cols = [c for c in plot_cols if c in M.columns]

    fig, axes = plt.subplots(len(plot_cols), len(plot_cols), figsize=(14, 14))
    for i, row_var in enumerate(plot_cols):
        for j, col_var in enumerate(plot_cols):
            ax = axes[i, j]
            if i == j:
                ax.hist(M[row_var], bins=15, color="#4DAF4A", edgecolor="white", linewidth=0.3)
            elif i > j:
                ax.scatter(M[col_var], M[row_var], s=20, alpha=0.7, c="#2166AC")
                if len(M) > 3:
                    rho, p = spearmanr(M[col_var], M[row_var], nan_policy="omit")
                    ax.set_title(f"ρ={rho:.2f}, p={p:.2f}", fontsize=6)
                # Add cancer labels
                for _, r in M.iterrows():
                    ax.annotate(r["cancer"], (r[col_var], r[row_var]),
                                fontsize=4, alpha=0.6)
            else:
                ax.set_visible(False)
            if i == len(plot_cols) - 1:
                ax.set_xlabel(col_var, fontsize=6)
            if j == 0:
                ax.set_ylabel(row_var, fontsize=6)
            ax.tick_params(labelsize=5)

    fig.suptitle(
        f"SMC5/6 Sub-Complex Indices vs DDR Scarring (Cancer-Type Level)\n"
        f"Data: {DATA_SOURCE} + GDC PanCan-DDR-2018 | N = {len(M)} cancer types",
        fontsize=10, y=1.01,
    )
    fig.savefig(out_dir / "Fig5_SubComplex_vs_HRD_ScatterMatrix.png")
    fig.savefig(out_dir / "Fig5_SubComplex_vs_HRD_ScatterMatrix.pdf")
    plt.close(fig)
    print(f"    -> {out_dir}/Fig5_SubComplex_vs_HRD_ScatterMatrix.png/pdf")

    # Save merged data
    M.to_csv(CACHE / "subcomplex_hrd_merged.csv", index=False)
    print(f"    -> {CACHE}/subcomplex_hrd_merged.csv")


# ─────────────────────────────────────────────────────
# Save RDS
# ─────────────────────────────────────────────────────
def save_rds(df):
    """Save key data as RDS via R."""
    print("\n  [RDS] 保存亚复合物数据...")

    # Save CSV for R
    sub_cols = ["sample_id", "cancer_type", "cancer_name"] + ALL_SUBUNITS
    sub_cols += [c for c in ["SI", "C_core_scaffold", "C_regulatory",
                              "E_repair", "E_silence", "CBS", "CBS_STABLE"]
                 if c in df.columns]
    sub_df = df[sub_cols]
    csv_path = CACHE / "subcomplex_heatmap_data.csv"
    sub_df.to_csv(csv_path, index=False)

    # Cancer-type aggregated matrix
    heat_data = df.groupby("cancer_type")[ALL_SUBUNITS].mean()
    heat_csv = CACHE / "cbs_pancancer_matrix.csv"
    heat_data.to_csv(heat_csv)

    r_script = f'''
sub_df <- read.csv("{csv_path}", stringsAsFactors = FALSE)
saveRDS(sub_df, file = "{CACHE / "subcomplex_heatmap_data.rds"}")
cat("Saved: subcomplex_heatmap_data.rds (", nrow(sub_df), "rows)\n")

heat_df <- read.csv("{heat_csv}", stringsAsFactors = FALSE, row.names = 1)
saveRDS(heat_df, file = "{CACHE / "cbs_pancancer_matrix.rds"}")
cat("Saved: cbs_pancancer_matrix.rds (", nrow(heat_df), "rows)\n")
'''
    r_path = CACHE / "_save_subcomplex_rds.R"
    r_path.write_text(r_script)

    import subprocess
    try:
        result = subprocess.run(["Rscript", str(r_path)],
                                capture_output=True, text=True, timeout=30)
        print(result.stdout)
        if result.stderr:
            print("  [R stderr]:", result.stderr[:300])
    except Exception as e:
        print(f"  [WARN] RDS save failed: {e}")


# ─────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────
def main():
    print("=" * 70)
    print("  06_subcomplex_heatmaps.py")
    print("  SMC5/6 Sub-Complex Pan-Cancer Heatmaps")
    print("  Framework: 0511SMC56_formula.docx")
    print(f"  Data: {DATA_SOURCE}")
    print("=" * 70)

    df = load_data()

    print("\n[Generating Figures...]")
    fig1_all_subunits_heatmap(df, FIGS)
    fig2_subcomplex_heatmaps(df, FIGS)
    fig3_cbs_heatmap(df, FIGS)
    fig4_zscore_heatmap(df, FIGS)
    fig5_subcomplex_vs_hrd(df, FIGS)

    print("\n[Saving RDS...]")
    save_rds(df)

    print("\n" + "=" * 70)
    print("  Done!")
    print(f"  Figures: {FIGS}")
    print(f"  RDS:    {CACHE}")
    print("=" * 70)


if __name__ == "__main__":
    main()
