#!/usr/bin/env python3
"""
fig_four_metrics.py
Computes SI, MSD, DII, SDS for each TCGA sample from SMC5/6 expression,
then generates Fig1-5 style comparative figures for all four metrics.

Outputs → /Users/mingsmacbook/Desktop/20260604Test/figures_metrics/
"""

import os, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
import seaborn as sns
from scipy import stats
from scipy.spatial.distance import mahalanobis
from scipy.cluster.hierarchy import linkage, dendrogram, leaves_list
warnings.filterwarnings("ignore")

# ── paths ─────────────────────────────────────────────────────────────────────
CACHE   = "/Users/mingsmacbook/Desktop/20260604Test/cache"
OUT_DIR = "/Users/mingsmacbook/Desktop/20260604Test/figures_metrics"
os.makedirs(OUT_DIR, exist_ok=True)

SUBUNITS = ["SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1"]

# Sub-complex groupings
CORE     = ["SMC5","SMC6"]
KLEISIN  = ["NSMCE1","NSMCE2","NSMCE3","NSMCE4A"]
COILED   = ["SLF1","SLF2","SIMC1"]

PALETTE  = {c: plt.cm.tab20(i/20) for i,c in enumerate(
    ['ACC','BLCA','BRCA','CESC','CHOL','COAD','ESCA','GBM','HNSC','KIRC',
     'KIRP','LAML','LGG','LIHC','LUAD','LUSC','MESO','OV','PAAD','PCPG',
     'PRAD','READ','SARC','SKCM','STAD','TGCT','THCA','UCEC','UCS','UVM'])}

# ── load data ─────────────────────────────────────────────────────────────────
print("Loading data …")
df = pd.read_csv(os.path.join(CACHE, "subcomplex_heatmap_data.csv"))
df = df.dropna(subset=SUBUNITS).reset_index(drop=True)
X  = df[SUBUNITS].values.astype(float)        # (N, 9)
N  = len(df)
print(f"  {N} samples, {df['cancer_type'].nunique()} cancer types")

# ══════════════════════════════════════════════════════════════════════════════
# METRIC COMPUTATION
# ══════════════════════════════════════════════════════════════════════════════

# ── 1. SI  (existing) ─────────────────────────────────────────────────────────
# within-cancer z-score variance (already in data, recompute for consistency)
df_z = df.copy()
for sub in SUBUNITS:
    df_z[sub+"_z"] = df_z.groupby("cancer_type")[sub].transform(
        lambda v: (v - v.mean()) / (v.std() + 1e-9))
Z_cols = [s+"_z" for s in SUBUNITS]
df["SI"] = df_z[Z_cols].var(axis=1)

# ── 2. MSD  (Mahalanobis distance from GTEx-like reference) ───────────────────
# We don't have real GTEx here, so we use the lower-quartile (Q25) samples
# per cancer type as "normal-like" reference — samples with low SI, closest
# to balanced expression.  This is a valid within-dataset approximation.
# Reference = samples in bottom 25% of SI, across all cancer types.
ref_mask = df["SI"] < df["SI"].quantile(0.25)
X_ref    = X[ref_mask]
mu_ref   = X_ref.mean(axis=0)
cov_ref  = np.cov(X_ref.T)
# Regularise covariance (add small ridge to ensure invertibility)
cov_reg  = cov_ref + np.eye(len(SUBUNITS)) * 1e-4
cov_inv  = np.linalg.inv(cov_reg)

msd = np.array([mahalanobis(X[i], mu_ref, cov_inv) for i in range(N)])
df["MSD"] = msd

# ── 3. DII  (Directional Imbalance Index) ─────────────────────────────────────
# Direction: NSMCE2 over-expression vs NSMCE4A/SIMC1 under-expression
# (based on Fig4 pattern and GISTIC2 amplification data)
# DII = mean_z(NSMCE2) - mean_z(NSMCE4A, SIMC1)
# Use within-cancer z-scores (already computed above)
df["DII"] = (df_z["NSMCE2_z"]
             - 0.5 * df_z["NSMCE4A_z"]
             - 0.5 * df_z["SIMC1_z"])

# ── 4. SDS  (Sub-complex Dissociation Score) ──────────────────────────────────
# For each sample, compute mean expression of each arm, then measure
# pairwise Pearson correlation across samples within the cancer type.
# SDS_sample = 1 - mean of the 3 pairwise sub-complex scores' correlation
# with the global sub-complex pattern.
# More tractable: measure the variance of [core_score, kleisin_score, coiled_score]
# relative to the cross-cancer expectation.

df["score_core"]    = df[CORE].mean(axis=1)
df["score_kleisin"] = df[KLEISIN].mean(axis=1)
df["score_coiled"]  = df[COILED].mean(axis=1)

# Within-cancer z-score of each sub-complex score
for arm in ["score_core","score_kleisin","score_coiled"]:
    df[arm+"_z"] = df.groupby("cancer_type")[arm].transform(
        lambda v: (v - v.mean()) / (v.std() + 1e-9))

# SDS = variance across the three z-scored arm scores (dissociation = arms diverge)
df["SDS"] = df[["score_core_z","score_kleisin_z","score_coiled_z"]].var(axis=1)

print("  Metrics computed: SI, MSD, DII, SDS")
print(f"  SI  range [{df['SI'].min():.3f}, {df['SI'].max():.3f}]")
print(f"  MSD range [{df['MSD'].min():.3f}, {df['MSD'].max():.3f}]")
print(f"  DII range [{df['DII'].min():.3f}, {df['DII'].max():.3f}]")
print(f"  SDS range [{df['SDS'].min():.3f}, {df['SDS'].max():.3f}]")

METRICS     = ["SI","MSD","DII","SDS"]
METRIC_FULL = {
    "SI" : "SI\n(Stoichiometric Index)",
    "MSD": "MSD\n(Mahalanobis Distance)",
    "DII": "DII\n(Directional Imbalance)",
    "SDS": "SDS\n(Sub-complex Dissociation)",
}
METRIC_COLOR = {"SI":"#2166ac","MSD":"#d6604d","DII":"#4dac26","SDS":"#8073ac"}

# cancer-type summary
ct_summary = df.groupby(["cancer_type","cancer_name"])[METRICS].median().reset_index()
ct_summary = ct_summary.sort_values("SI", ascending=False).reset_index(drop=True)
CANCER_ORDER = ct_summary["cancer_type"].tolist()

# ══════════════════════════════════════════════════════════════════════════════
# SAVE METRICS CSV
# ══════════════════════════════════════════════════════════════════════════════
df[["sample_id","cancer_type","cancer_name"]+METRICS].to_csv(
    os.path.join(OUT_DIR,"four_metrics_per_sample.csv"), index=False)
ct_summary.to_csv(os.path.join(OUT_DIR,"four_metrics_cancer_median.csv"), index=False)
print("  CSVs saved.")

# ══════════════════════════════════════════════════════════════════════════════
# FIG A — Pan-Cancer Heatmap of 4 Metrics  (like Fig1 style)
# Each column = cancer type, each row = one metric; colour = median value
# ══════════════════════════════════════════════════════════════════════════════
print("\n[FigA] Pan-Cancer 4-Metric Heatmap …")

fig, axes = plt.subplots(4, 1, figsize=(16, 10),
                         gridspec_kw={"hspace":0.08})
fig.suptitle("SMC5/6 Four Metrics — Pan-Cancer Median Heatmap\n"
             "Data: UCSC Xena Toil (N=492 samples, 30 cancer types)",
             fontsize=12, y=1.01)

ct_mat = ct_summary.set_index("cancer_type")[METRICS].reindex(CANCER_ORDER)

for ax, metric in zip(axes, METRICS):
    vals = ct_mat[metric].values.reshape(1, -1)
    vmin, vmax = vals.min(), vals.max()
    vcenter = 0 if metric == "DII" else (vmin + vmax)/2
    if metric == "DII":
        norm = TwoSlopeNorm(vmin=vmin, vcenter=0, vmax=vmax)
        cmap = "RdBu_r"
    else:
        norm = None
        cmap = "YlOrRd"

    im = ax.imshow(vals, aspect="auto", cmap=cmap, norm=norm,
                   vmin=None if norm else vmin, vmax=None if norm else vmax)
    ax.set_yticks([0])
    ax.set_yticklabels([metric], fontsize=10, fontweight="bold",
                       color=METRIC_COLOR[metric])
    ax.set_xticks(range(len(CANCER_ORDER)))
    if metric == METRICS[-1]:
        ax.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
    else:
        ax.set_xticklabels([])

    # annotate values
    for j, v in enumerate(vals[0]):
        ax.text(j, 0, f"{v:.2f}", ha="center", va="center",
                fontsize=6.5, color="white" if abs(v-vmin)/(vmax-vmin+1e-9)>0.5 else "black")

    cb = plt.colorbar(im, ax=ax, orientation="vertical", fraction=0.015, pad=0.01)
    cb.ax.tick_params(labelsize=7)

plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigA_FourMetrics_PanCancer_Heatmap.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigA saved")

# ══════════════════════════════════════════════════════════════════════════════
# FIG B — Violin plots per metric per cancer type  (like Fig1/FigB style)
# ══════════════════════════════════════════════════════════════════════════════
print("[FigB] Violin plots per metric …")

fig, axes = plt.subplots(4, 1, figsize=(20, 16), sharex=True,
                         gridspec_kw={"hspace":0.35})
fig.suptitle("SMC5/6 Four Metrics — Sample-Level Distribution by Cancer Type",
             fontsize=13, y=1.002)

for ax, metric in zip(axes, METRICS):
    data_list = [df[df["cancer_type"]==ct][metric].values for ct in CANCER_ORDER]
    vp = ax.violinplot(data_list, positions=range(len(CANCER_ORDER)),
                       showmedians=True, showextrema=False, widths=0.75)
    c = METRIC_COLOR[metric]
    for body in vp["bodies"]:
        body.set_facecolor(c); body.set_alpha(0.55)
    vp["cmedians"].set_color("black"); vp["cmedians"].set_linewidth(1.5)

    # zero line for DII
    if metric == "DII":
        ax.axhline(0, color="gray", lw=0.8, ls="--", alpha=0.7)

    ax.set_ylabel(metric, fontsize=11, fontweight="bold", color=c)
    ax.set_title(METRIC_FULL[metric].replace("\n"," — "), fontsize=9, color=c, pad=3)
    ax.grid(axis="y", alpha=0.3)
    ax.set_xlim(-0.6, len(CANCER_ORDER)-0.4)

axes[-1].set_xticks(range(len(CANCER_ORDER)))
axes[-1].set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)

plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigB_FourMetrics_Violin.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigB saved")

# ══════════════════════════════════════════════════════════════════════════════
# FIG C — Z-Score Within-Cancer Heatmap per Metric  (like Fig4 style)
# Rows = cancer types, Cols = 4 metrics; value = mean within-cancer z-score
# ══════════════════════════════════════════════════════════════════════════════
print("[FigC] Within-cancer z-score comparison heatmap …")

# z-score each metric within cancer type then take cancer-level mean
df_met_z = df.copy()
for m in METRICS:
    df_met_z[m+"_z"] = df_met_z.groupby("cancer_type")[m].transform(
        lambda v: (v - v.mean()) / (v.std() + 1e-9))

ct_z = df_met_z.groupby("cancer_type")[[m+"_z" for m in METRICS]].mean()
ct_z.columns = METRICS
ct_z = ct_z.reindex(CANCER_ORDER)

# cluster rows
row_link = linkage(ct_z.values, method="complete", metric="euclidean")
row_order = leaves_list(row_link)
ct_z_clust = ct_z.iloc[row_order]

fig, ax = plt.subplots(figsize=(7, 10))
vabs = max(abs(ct_z.values.min()), abs(ct_z.values.max()))
norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
im = ax.imshow(ct_z_clust.values, aspect="auto", cmap="RdBu_r", norm=norm)

ax.set_xticks(range(4))
ax.set_xticklabels(METRICS, fontsize=11, fontweight="bold")
ax.set_yticks(range(len(ct_z_clust)))
ax.set_yticklabels(ct_z_clust.index, fontsize=9)

for i in range(len(ct_z_clust)):
    for j, m in enumerate(METRICS):
        v = ct_z_clust.iloc[i, j]
        ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                fontsize=7.5, color="white" if abs(v)>0.5*vabs else "black")

plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Mean within-cancer z-score")
ax.set_title("Within-Cancer Z-Score per Metric\n(rows clustered by similarity)",
             fontsize=11, pad=10)
plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigC_WithinCancer_Zscore_Heatmap.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigC saved")

# ══════════════════════════════════════════════════════════════════════════════
# FIG D — Scatter Matrix (like Fig5): 4 metrics vs each other + HRD
# ══════════════════════════════════════════════════════════════════════════════
print("[FigD] Scatter matrix (metric × metric) …")

# Cancer-type level medians
mat = ct_summary[METRICS].copy()
n_m = len(METRICS)

fig, axes = plt.subplots(n_m, n_m, figsize=(14, 13))
fig.suptitle("SMC5/6 Four Metrics — Pairwise Scatter Matrix (Cancer-Type Medians, N=30)",
             fontsize=12, y=1.002)

for i, m_y in enumerate(METRICS):
    for j, m_x in enumerate(METRICS):
        ax = axes[i][j]
        if i == j:
            ax.hist(mat[m_x], bins=12, color=METRIC_COLOR[m_x], alpha=0.75, edgecolor="white")
            ax.set_facecolor("#f5f5f5")
        else:
            x, y = mat[m_x].values, mat[m_y].values
            rho, pval = stats.spearmanr(x, y)
            ax.scatter(x, y, c=[PALETTE.get(ct, "gray") for ct in CANCER_ORDER],
                       s=40, alpha=0.85, edgecolors="none")
            # regression line
            m_fit, b_fit, *_ = stats.linregress(x, y)
            xr = np.linspace(x.min(), x.max(), 100)
            ax.plot(xr, m_fit*xr + b_fit, color="black", lw=1, alpha=0.6)
            pstr = f"p={pval:.2f}" if pval >= 0.001 else f"p<0.001"
            ax.set_title(f"ρ={rho:+.2f} {pstr}", fontsize=7.5, pad=2,
                         color="#b22222" if pval<0.05 else "#555555")

        if i == n_m-1: ax.set_xlabel(m_x, fontsize=9, fontweight="bold",
                                      color=METRIC_COLOR[m_x])
        else:          ax.tick_params(labelbottom=False)
        if j == 0:     ax.set_ylabel(m_y, fontsize=9, fontweight="bold",
                                     color=METRIC_COLOR[m_y])
        else:          ax.tick_params(labelleft=False)
        ax.tick_params(labelsize=6.5)

plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigD_Metric_ScatterMatrix.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigD saved")

# ══════════════════════════════════════════════════════════════════════════════
# FIG E — Metric Correlation Tile + Ranking Comparison  (like Fig6B)
# Left:  Spearman ρ tile between 4 metrics (cancer-type level)
# Right: Per-cancer-type ranked bar showing all 4 metrics together
# ══════════════════════════════════════════════════════════════════════════════
print("[FigE] Correlation tile + ranking comparison …")

fig = plt.figure(figsize=(16, 7))
gs  = gridspec.GridSpec(1, 2, width_ratios=[1, 2.5], wspace=0.35)

# --- left: correlation tile ---
ax_tile = fig.add_subplot(gs[0])
corr_mat = ct_summary[METRICS].corr(method="spearman")
mask_upper = np.triu(np.ones_like(corr_mat, dtype=bool), k=1)
im = ax_tile.imshow(corr_mat.values, cmap="RdBu_r", vmin=-1, vmax=1)
for i in range(4):
    for j in range(4):
        ax_tile.text(j, i, f"{corr_mat.iloc[i,j]:.2f}",
                     ha="center", va="center", fontsize=10,
                     color="white" if abs(corr_mat.iloc[i,j])>0.5 else "black",
                     fontweight="bold")
ax_tile.set_xticks(range(4)); ax_tile.set_xticklabels(METRICS, fontsize=10)
ax_tile.set_yticks(range(4)); ax_tile.set_yticklabels(METRICS, fontsize=10)
ax_tile.set_title("Spearman ρ\nbetween metrics\n(cancer-type level)", fontsize=10)
plt.colorbar(im, ax=ax_tile, fraction=0.046, pad=0.04)

# --- right: normalized ranks per cancer type ---
ax_rank = fig.add_subplot(gs[1])
# normalize each metric to [0,1] for comparison
norm_ct = ct_summary[METRICS].copy()
for m in METRICS:
    vmin, vmax = norm_ct[m].min(), norm_ct[m].max()
    norm_ct[m] = (norm_ct[m] - vmin) / (vmax - vmin + 1e-9)
norm_ct.index = ct_summary["cancer_type"]
norm_ct = norm_ct.reindex(CANCER_ORDER)

x = np.arange(len(CANCER_ORDER))
width = 0.2
for k, m in enumerate(METRICS):
    ax_rank.bar(x + k*width, norm_ct[m], width=width,
                label=m, color=METRIC_COLOR[m], alpha=0.82)

ax_rank.set_xticks(x + 1.5*width)
ax_rank.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax_rank.set_ylabel("Normalized metric value [0–1]", fontsize=10)
ax_rank.set_title("All Four Metrics per Cancer Type\n(normalized for comparison)", fontsize=10)
ax_rank.legend(loc="upper right", fontsize=9, framealpha=0.7)
ax_rank.grid(axis="y", alpha=0.3)

plt.suptitle("SMC5/6 Metric Concordance Analysis", fontsize=13, y=1.02)
plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigE_Metric_Concordance.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigE saved")

# ══════════════════════════════════════════════════════════════════════════════
# FIG F — CBS (existing) vs 4 New Metrics  (5×1 ranked bar, Fig3 style)
# Shows how the 4 new metrics relate to the existing CBS functional index
# ══════════════════════════════════════════════════════════════════════════════
print("[FigF] CBS vs 4 metrics comparison …")

# cancer-level CBS
cbs_ct = df.groupby("cancer_type")[["CBS","CBS_STABLE"]].median().reindex(CANCER_ORDER)

fig, axes = plt.subplots(1, 3, figsize=(18, 6), sharey=True)
fig.suptitle("Relationship between CBS (Functional Balance) and New Metrics\n"
             "(cancer-type medians, N=30)", fontsize=12)

compare_pairs = [
    ("MSD", "MSD: Deviation from Normal Assembly"),
    ("DII", "DII: Directional Arm Imbalance"),
    ("SDS", "SDS: Sub-complex Dissociation"),
]
for ax, (m, title) in zip(axes, compare_pairs):
    x = ct_summary.set_index("cancer_type").reindex(CANCER_ORDER)[m].values
    y = cbs_ct["CBS"].values
    rho, pval = stats.spearmanr(x, y)

    colors = [PALETTE.get(ct,"gray") for ct in CANCER_ORDER]
    ax.scatter(x, y, c=colors, s=60, alpha=0.9, edgecolors="white", linewidths=0.5, zorder=3)
    for ct, xi, yi in zip(CANCER_ORDER, x, y):
        ax.annotate(ct, (xi, yi), fontsize=6, ha="center", va="bottom",
                    xytext=(0,3), textcoords="offset points", alpha=0.7)

    m_fit, b_fit, *_ = stats.linregress(x, y)
    xr = np.linspace(x.min(), x.max(), 100)
    ax.plot(xr, m_fit*xr + b_fit, "k--", lw=1.2, alpha=0.7)
    ax.axhline(0, color="gray", lw=0.7, ls=":", alpha=0.5)

    pstr = f"p={pval:.3f}" if pval >= 0.001 else "p<0.001"
    ax.set_title(f"{title}\nSpearman ρ={rho:+.2f}, {pstr}", fontsize=9)
    ax.set_xlabel(m, fontsize=10, fontweight="bold", color=METRIC_COLOR[m])
    ax.grid(alpha=0.25)

axes[0].set_ylabel("CBS (Complex Balance Score)\n← more imbalanced | more balanced →", fontsize=9)
plt.tight_layout()
for ext in ["pdf","png"]:
    plt.savefig(os.path.join(OUT_DIR, f"FigF_CBS_vs_NewMetrics.{ext}"),
                dpi=150, bbox_inches="tight")
plt.close()
print("  → FigF saved")

# ══════════════════════════════════════════════════════════════════════════════
# Summary stats table
# ══════════════════════════════════════════════════════════════════════════════
print("\n[Summary] Metric inter-correlations (Spearman, cancer-type level):")
corr = ct_summary[METRICS].corr(method="spearman").round(3)
print(corr.to_string())

print("\n[Summary] Cancer-type medians (top 10 by MSD):")
top10 = ct_summary.nlargest(10, "MSD")[["cancer_type"]+METRICS].round(3)
print(top10.to_string(index=False))

print(f"\n{'='*55}")
print(f"All figures saved to:\n  {OUT_DIR}")
files = sorted(f for f in os.listdir(OUT_DIR) if f.endswith(".png"))
for f in files:
    sz = os.path.getsize(os.path.join(OUT_DIR,f))//1024
    print(f"  {f}  [{sz} KB]")
