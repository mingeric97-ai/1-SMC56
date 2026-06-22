#!/usr/bin/env python3
"""
build_si.py — 最小可运行 SI 构建脚本
功能:
  1) 合并三表 (SMC56_Core_Metrics + Clinical_Data + Phenotype_Scores)
  2) QC 过滤 (OS_time≥30, age 18–90, dropna)
  3) 重算 CBS_STABLE
  4) 输出 cache/si_clean.parquet + 2 张图 (SI 泛癌分布 / Top10 SI 箱线图)

用法:
  cd 20260604Test && python scripts/build_si.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# ── Nature-style rcParams ────────────────────────────────────────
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

# ── Paths ─────────────────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent
ANALYSIS = BASE / "analysis_results"
CACHE = BASE / "cache"
FIGURES = BASE / "figures"
CACHE.mkdir(exist_ok=True, parents=True)
FIGURES.mkdir(exist_ok=True, parents=True)

# ── 1. Load CSVs ─────────────────────────────────────────────────
print("=" * 60)
print("  build_si.py — SI 构建流水线")
print("=" * 60)

print("\n[1/5] 加载 CSV 文件...")

core = pd.read_csv(ANALYSIS / "SMC56_Core_Metrics.csv")
print(f"  SMC56_Core_Metrics: {core.shape}")

# Clinical_Data.csv: 优先尝试 OS_time/OS_status 版本
clin_path = ANALYSIS / "Clinical_Data.csv"
if clin_path.exists():
    clin = pd.read_csv(clin_path)
    print(f"  Clinical_Data:      {clin.shape}")
else:
    # 后备方案: 使用 Survival_Data.csv 并重命名列
    print(f"  [INFO] Clinical_Data.csv 不存在, 使用 Survival_Data.csv")
    clin = pd.read_csv(ANALYSIS / "Survival_Data.csv")
    clin = clin.rename(columns={"survival_time": "OS_time", "event": "OS_status"})
    # survival_time 是年 → 转为天
    clin["OS_time"] = clin["OS_time"] * 365.0
    print(f"  Survival_Data (→Clinical): {clin.shape}")

pheno = pd.read_csv(ANALYSIS / "Phenotype_Scores.csv")
print(f"  Phenotype_Scores:   {pheno.shape}")

# ── 2. Merge ──────────────────────────────────────────────────────
print("\n[2/5] 合并三表 (sample_id inner join)...")

merged = core.merge(clin, on="sample_id", how="inner")
merged = merged.merge(pheno, on="sample_id", how="inner")
print(f"  合并后: {merged.shape}")

# 处理可能因重复列名产生的 _x/_y 后缀
dup_cols = [c for c in merged.columns if c.endswith("_x") or c.endswith("_y")]
if dup_cols:
    for c in dup_cols:
        base = c.rsplit("_", 1)[0]
        if c.endswith("_y"):                # 优先保留 _y (phenotype 表)
            merged[base] = merged[c]
        merged.drop(columns=[c], inplace=True)
    print(f"  清理重复列: {dup_cols}")

# ── 3. QC ─────────────────────────────────────────────────────────
print("\n[3/5] QC 过滤...")

n_before = len(merged)

# OS_time ≥ 30 天
mask_os = merged["OS_time"] >= 30
merged = merged[mask_os]
print(f"  OS_time≥30: {mask_os.sum()} / {n_before} 保留")

# age 18–90
mask_age = merged["age"].between(18, 90, inclusive="both")
merged = merged[mask_age]
print(f"  age 18–90:  {mask_age.sum()} / {n_before} 保留")

# dropna (关键列)
na_cols = ["SI", "E_repair", "E_silence", "OS_time", "OS_status", "age"]
n_na = merged[na_cols].isna().any(axis=1).sum()
merged = merged.dropna(subset=na_cols)
print(f"  dropna:     {n_na} 行移除, 剩余 {len(merged)}")

print(f"  QC 后 shape: {merged.shape}")

# ── 4. 重算 CBS_STABLE ──────────────────────────────────────────
print("\n[4/5] 重算 CBS_STABLE...")

# 公式: (E_repair - E_silence) / (|E_repair| + |E_silence| + 1e-6)
merged["CBS_STABLE"] = (
    (merged["E_repair"] - merged["E_silence"])
    / (merged["E_repair"].abs() + merged["E_silence"].abs() + 1e-6)
).clip(-1.0, 1.0)

print(f"  CBS_STABLE range: [{merged['CBS_STABLE'].min():.4f}, "
      f"{merged['CBS_STABLE'].max():.4f}]")
print(f"  CBS_STABLE mean±std: {merged['CBS_STABLE'].mean():.4f} ± "
      f"{merged['CBS_STABLE'].std():.4f}")

# ── 5. 输出 ───────────────────────────────────────────────────────
# Parquet
out_path = CACHE / "si_clean.parquet"
merged.to_parquet(out_path, index=False)
print(f"\n[5/5] 写入: {out_path} (n={len(merged)})")

# ── 6. 两张图 ──────────────────────────────────────────────────────
print("\n  生成图片...")

# --- 图1: SI 泛癌分布直方图 ---
fig, ax = plt.subplots(figsize=(5, 4))
sns.histplot(merged["SI"], bins=60, kde=True,
             color="#2166AC", edgecolor="white", linewidth=0.3, ax=ax)
ax.set_xlabel("Stoichiometric Imbalance (SI)")
ax.set_ylabel("Number of Samples")
ax.set_title("Pan-Cancer SI Distribution")
# 标注均值和标准差
mu, sd = merged["SI"].mean(), merged["SI"].std()
ax.axvline(mu, color="#D6604D", ls="--", lw=1.0)
ax.text(0.98, 0.92, f"mean={mu:.3f}\nsd={sd:.3f}\nn={len(merged)}",
        transform=ax.transAxes, ha="right", va="top", fontsize=7,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", lw=0.5))
fig1_path = FIGURES / "SI_PanCancer_Distribution.png"
fig.savefig(fig1_path)
plt.close(fig)
print(f"  → {fig1_path}")

# --- 图2: Top10 癌种 SI 箱线图 ---
top10 = (
    merged.groupby("cancer_type")["SI"]
    .median()
    .sort_values(ascending=False)
    .head(10)
    .index
)
df_top = merged[merged["cancer_type"].isin(top10)]
# 按中位数排序
order = (
    df_top.groupby("cancer_type")["SI"]
    .median()
    .sort_values(ascending=False)
    .index
)

fig, ax = plt.subplots(figsize=(6, 4))
sns.boxplot(data=df_top, x="cancer_type", y="SI", order=order, hue="cancer_type",
            palette="Set2", linewidth=0.8, fliersize=2, legend=False, ax=ax)
sns.stripplot(data=df_top, x="cancer_type", y="SI", order=order,
              color="0.3", size=1.5, alpha=0.4, ax=ax)
ax.set_xlabel("Cancer Type")
ax.set_ylabel("SI")
ax.set_title("Top 10 Cancer Types by Median SI")
ax.tick_params(axis="x", rotation=45)
fig2_path = FIGURES / "SI_Top10_Cancer_Boxplot.png"
fig.savefig(fig2_path)
plt.close(fig)
print(f"  → {fig2_path}")

print("\n" + "=" * 60)
print("  完成!")
print(f"  Parquet: {out_path}")
print(f"  图片 1:  {fig1_path}")
print(f"  图片 2:  {fig2_path}")
print("=" * 60)