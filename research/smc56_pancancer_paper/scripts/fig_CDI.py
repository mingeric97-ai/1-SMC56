#!/usr/bin/env python3
"""
fig_CDI.py  —  Complex Dysregulation Index (CDI)
CDI = mean percentile rank of [SI, MSD, SDS], normalized to [0,1]
Generates Fig1–5 style panels for CDI.
Output → /Users/mingsmacbook/Desktop/20260604Test/figures_CDI/
"""

import os, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm
import seaborn as sns
from scipy import stats
from scipy.spatial.distance import mahalanobis
from scipy.cluster.hierarchy import linkage, leaves_list
warnings.filterwarnings("ignore")

CACHE   = "/Users/mingsmacbook/Desktop/20260604Test/cache"
OUT_DIR = "/Users/mingsmacbook/Desktop/20260604Test/figures_CDI"
os.makedirs(OUT_DIR, exist_ok=True)

SUBUNITS = ["SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1"]
CORE     = ["SMC5","SMC6"]
KLEISIN  = ["NSMCE1","NSMCE2","NSMCE3","NSMCE4A"]
COILED   = ["SLF1","SLF2","SIMC1"]

CANCER_FULL = {
    'ACC':'Adrenocortical Ca','BLCA':'Bladder Ca','BRCA':'Breast Ca',
    'CESC':'Cervical Ca','CHOL':'Cholangiocarcinoma','COAD':'Colon Ca',
    'ESCA':'Esophageal Ca','GBM':'Glioblastoma','HNSC':'Head & Neck SCC',
    'KIRC':'Kidney Clear Cell','KIRP':'Kidney Papillary','LAML':'AML',
    'LGG':'Low-Grade Glioma','LIHC':'Hepatocellular Ca','LUAD':'Lung Adeno',
    'LUSC':'Lung SCC','MESO':'Mesothelioma','OV':'Ovarian Ca',
    'PAAD':'Pancreatic Ca','PCPG':'Pheochromocytoma','PRAD':'Prostate Ca',
    'READ':'Rectal Ca','SARC':'Sarcoma','SKCM':'Melanoma',
    'STAD':'Stomach Ca','TGCT':'Testicular GCT','THCA':'Thyroid Ca',
    'UCEC':'Uterine Ca','UCS':'Uterine CS','UVM':'Uveal Melanoma'
}
CDI_COLOR = "#c0392b"

# ── load & compute ────────────────────────────────────────────────────────────
print("Loading data & computing CDI …")
df = pd.read_csv(os.path.join(CACHE,"subcomplex_heatmap_data.csv"))
df = df.dropna(subset=SUBUNITS).reset_index(drop=True)
X  = df[SUBUNITS].values.astype(float)
N  = len(df)

# SI
df_z = df.copy()
for s in SUBUNITS:
    df_z[s+"_z"] = df_z.groupby("cancer_type")[s].transform(
        lambda v:(v-v.mean())/(v.std()+1e-9))
df["SI"] = df_z[[s+"_z" for s in SUBUNITS]].var(axis=1)

# MSD (Mahalanobis from low-SI reference)
ref_mask = df["SI"] < df["SI"].quantile(0.25)
mu_ref   = X[ref_mask].mean(axis=0)
cov_inv  = np.linalg.inv(np.cov(X[ref_mask].T) + np.eye(9)*1e-4)
df["MSD"] = [mahalanobis(X[i], mu_ref, cov_inv) for i in range(N)]

# SDS
df["sc_core"]    = df[CORE].mean(axis=1)
df["sc_kleisin"] = df[KLEISIN].mean(axis=1)
df["sc_coiled"]  = df[COILED].mean(axis=1)
for arm in ["sc_core","sc_kleisin","sc_coiled"]:
    df[arm+"_z"] = df.groupby("cancer_type")[arm].transform(
        lambda v:(v-v.mean())/(v.std()+1e-9))
df["SDS"] = df[["sc_core_z","sc_kleisin_z","sc_coiled_z"]].var(axis=1)

# CDI = mean percentile rank of SI, MSD, SDS  → [0,1]
for m in ["SI","MSD","SDS"]:
    df[m+"_rank"] = df[m].rank(pct=True)
df["CDI"] = df[["SI_rank","MSD_rank","SDS_rank"]].mean(axis=1)

# cancer-type medians, sorted by CDI desc
ct = df.groupby(["cancer_type","cancer_name"])["CDI"].median().reset_index()
ct["CDI_sd"] = df.groupby("cancer_type")["CDI"].std().values
ct = ct.sort_values("CDI", ascending=False).reset_index(drop=True)
CANCER_ORDER = ct["cancer_type"].tolist()
ct["label"] = ct["cancer_type"].map(lambda x: f"{x}\n{CANCER_FULL.get(x,'')}")

df.to_csv(os.path.join(OUT_DIR,"CDI_per_sample.csv"), index=False)
ct.to_csv(os.path.join(OUT_DIR,"CDI_cancer_median.csv"), index=False)
print(f"  N={N}, CDI range [{df['CDI'].min():.3f}, {df['CDI'].max():.3f}]")
print(f"  Top-3 cancers: {ct.head(3)['cancer_type'].tolist()}")
print(f"  Bot-3 cancers: {ct.tail(3)['cancer_type'].tolist()}")

# ── shared style ──────────────────────────────────────────────────────────────
plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,
                     "axes.spines.right":False,"figure.dpi":150})

def save(name):
    for ext in ["pdf","png"]:
        plt.savefig(os.path.join(OUT_DIR,f"{name}.{ext}"),
                    dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  → {name}.png saved")

# ══════════════════════════════════════════════════════════════════════════════
# Fig1-style:  Pan-Cancer CDI Heatmap  (1 row × 30 cols + subunit rows below)
# ══════════════════════════════════════════════════════════════════════════════
print("\n[Fig1-CDI] Pan-Cancer heatmap …")

# cancer-type mean expression per subunit (same order as CANCER_ORDER)
ct_expr = df.groupby("cancer_type")[SUBUNITS].median().reindex(CANCER_ORDER)
ct_cdi  = ct.set_index("cancer_type")["CDI"].reindex(CANCER_ORDER).values

fig = plt.figure(figsize=(17, 8))
gs  = gridspec.GridSpec(2, 1, height_ratios=[1.6, 4], hspace=0.05)

# top: CDI bar
ax_top = fig.add_subplot(gs[0])
bars = ax_top.bar(range(len(CANCER_ORDER)), ct_cdi, color=CDI_COLOR,
                  alpha=0.85, width=0.7, zorder=3)
ax_top.set_xlim(-0.5, len(CANCER_ORDER)-0.5)
ax_top.set_ylim(0, 1)
ax_top.set_ylabel("CDI", fontsize=11, fontweight="bold", color=CDI_COLOR)
ax_top.set_xticks([]); ax_top.grid(axis="y", alpha=0.3, zorder=0)
for i, v in enumerate(ct_cdi):
    ax_top.text(i, v+0.01, f"{v:.2f}", ha="center", va="bottom",
                fontsize=6.5, color=CDI_COLOR, fontweight="bold")
ax_top.set_title(
    "CDI (Complex Dysregulation Index) — Pan-Cancer Overview\n"
    "CDI = mean percentile rank of SI + MSD + SDS  |  "
    "Data: UCSC Xena Toil, N=492 TCGA samples, 30 cancer types",
    fontsize=10, pad=6)

# bottom: subunit expression heatmap (same cancer order)
ax_bot = fig.add_subplot(gs[1])
vmin, vmax = ct_expr.values.min(), ct_expr.values.max()
im = ax_bot.imshow(ct_expr.T.values, aspect="auto",
                   cmap="RdYlBu_r", vmin=vmin, vmax=vmax)
ax_bot.set_yticks(range(len(SUBUNITS)))
ax_bot.set_yticklabels(SUBUNITS, fontsize=9)
ax_bot.set_xticks(range(len(CANCER_ORDER)))
ax_bot.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax_bot.set_ylabel("Subunit", fontsize=10)

for i, sub in enumerate(SUBUNITS):
    for j, ct_name in enumerate(CANCER_ORDER):
        v = ct_expr.iloc[j, i]
        ax_bot.text(j, i, f"{v:.1f}", ha="center", va="center",
                    fontsize=5.5,
                    color="white" if (v-vmin)/(vmax-vmin)>0.65 else "#333")

cb = plt.colorbar(im, ax=ax_bot, orientation="vertical",
                  fraction=0.015, pad=0.01, label="log₂(TPM+0.001)")
cb.ax.tick_params(labelsize=7)

save("Fig1_CDI_PanCancer_Overview")

# ══════════════════════════════════════════════════════════════════════════════
# Fig2-style:  CDI by sub-complex contribution  (stacked decomposition)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig2-CDI] Sub-complex decomposition …")

# Per cancer type: median SI_rank, MSD_rank, SDS_rank (stacked = CDI composition)
ct_comp = df.groupby("cancer_type")[["SI_rank","MSD_rank","SDS_rank"]].median()
ct_comp = ct_comp.reindex(CANCER_ORDER)
comp_norm = ct_comp.div(ct_comp.sum(axis=1), axis=0)  # fractional contribution

fig, axes = plt.subplots(2, 1, figsize=(16, 9), gridspec_kw={"hspace":0.4})

# top: stacked bar of fractional contribution
ax = axes[0]
bottom = np.zeros(len(CANCER_ORDER))
colors = {"SI_rank":"#2166ac","MSD_rank":"#d6604d","SDS_rank":"#8073ac"}
labels = {"SI_rank":"SI (internal variance)","MSD_rank":"MSD (deviation from normal)",
          "SDS_rank":"SDS (arm dissociation)"}
for col in ["SI_rank","MSD_rank","SDS_rank"]:
    ax.bar(range(len(CANCER_ORDER)), comp_norm[col], bottom=bottom,
           color=colors[col], label=labels[col], alpha=0.85, width=0.7)
    bottom += comp_norm[col].values
ax.set_xlim(-0.5, len(CANCER_ORDER)-0.5)
ax.set_xticks(range(len(CANCER_ORDER)))
ax.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax.set_ylabel("Fractional contribution to CDI", fontsize=10)
ax.set_title("CDI Decomposition — Which Component Drives Dysregulation?", fontsize=11)
ax.legend(loc="upper right", fontsize=9, framealpha=0.7)
ax.axhline(1/3, color="white", lw=0.8, ls="--", alpha=0.6)
ax.axhline(2/3, color="white", lw=0.8, ls="--", alpha=0.6)

# bottom: absolute values per component
ax2 = axes[1]
x = np.arange(len(CANCER_ORDER))
w = 0.26
for k, col in enumerate(["SI_rank","MSD_rank","SDS_rank"]):
    ax2.bar(x + k*w, ct_comp[col]*100, width=w,
            color=colors[col], label=labels[col], alpha=0.85)
ax2.set_xticks(x + w)
ax2.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax2.set_ylabel("Median percentile rank (%)", fontsize=10)
ax2.set_title("Absolute Component Ranks per Cancer Type", fontsize=11)
ax2.legend(fontsize=9, framealpha=0.7)
ax2.grid(axis="y", alpha=0.3)

save("Fig2_CDI_SubComplex_Decomposition")

# ══════════════════════════════════════════════════════════════════════════════
# Fig3-style:  CDI heatmap sorted + CBS overlay
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig3-CDI] CDI heatmap + CBS comparison …")

ct_cbs = df.groupby("cancer_type")[["CBS","CBS_STABLE","SI","MSD","SDS","CDI"]].median()
ct_cbs = ct_cbs.reindex(CANCER_ORDER)

fig, axes = plt.subplots(1, 2, figsize=(14, 8), gridspec_kw={"wspace":0.35})

# left: CDI & component heatmap
ax = axes[0]
heat_data = ct_cbs[["CDI","SI","MSD","SDS"]].T.values
vabs = max(abs(heat_data.min()), abs(heat_data.max()))
im = ax.imshow(heat_data, aspect="auto", cmap="YlOrRd",
               vmin=0, vmax=1)
ax.set_yticks(range(4))
ax.set_yticklabels(["CDI","SI","MSD*","SDS*"], fontsize=10,
                   fontweight="bold")
ax.set_xticks(range(len(CANCER_ORDER)))
ax.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax.set_title("CDI + Components\n(cancer-type median, sorted by CDI)", fontsize=10)
for i in range(4):
    for j in range(len(CANCER_ORDER)):
        v = heat_data[i,j]
        ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                fontsize=5.8, color="white" if v>0.6 else "#222")
plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
ax.text(0, -0.7, "* SI/MSD/SDS shown as raw median (not rank) for reference",
        fontsize=7, transform=ax.transData, color="gray")

# right: CDI vs CBS scatter
ax2 = axes[1]
x = ct_cbs["CDI"].values
y = ct_cbs["CBS"].values
rho, pval = stats.spearmanr(x, y)
scatter_colors = plt.cm.RdYlBu_r(x)
sc = ax2.scatter(x, y, c=x, cmap="YlOrRd", s=70,
                 alpha=0.9, edgecolors="white", linewidths=0.5, zorder=3)
for ct_name, xi, yi in zip(CANCER_ORDER, x, y):
    ax2.annotate(ct_name, (xi, yi), fontsize=7, ha="left",
                 xytext=(4,0), textcoords="offset points", alpha=0.8)
m_fit, b_fit, *_ = stats.linregress(x, y)
xr = np.linspace(x.min(), x.max(), 100)
ax2.plot(xr, m_fit*xr+b_fit, "k--", lw=1.2, alpha=0.7)
ax2.axhline(0, color="#aaa", lw=0.7, ls=":")
pstr = f"p={pval:.3f}" if pval>=0.001 else "p<0.001"
ax2.set_title(f"CDI vs CBS (Complex Balance Score)\nSpearman ρ={rho:+.2f}, {pstr}",
              fontsize=10)
ax2.set_xlabel("CDI", fontsize=11, fontweight="bold", color=CDI_COLOR)
ax2.set_ylabel("CBS (←imbalanced | balanced→)", fontsize=10)
plt.colorbar(sc, ax=ax2, fraction=0.04, pad=0.02, label="CDI")

save("Fig3_CDI_vs_CBS")

# ══════════════════════════════════════════════════════════════════════════════
# Fig4-style:  Within-cancer CDI distribution  (violin + boxplot)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig4-CDI] Within-cancer distribution …")

fig, ax = plt.subplots(figsize=(18, 6))
data_list = [df[df["cancer_type"]==ct_name]["CDI"].values for ct_name in CANCER_ORDER]
medians   = [np.median(d) for d in data_list]
vp = ax.violinplot(data_list, positions=range(len(CANCER_ORDER)),
                   showmedians=True, showextrema=False, widths=0.75)

# colour by CDI level
norm_med = plt.Normalize(min(medians), max(medians))
cmap_v   = plt.cm.YlOrRd
for i, (body, med) in enumerate(zip(vp["bodies"], medians)):
    body.set_facecolor(cmap_v(norm_med(med)))
    body.set_alpha(0.75)
vp["cmedians"].set_color("black"); vp["cmedians"].set_linewidth(2)

# CDI = 0.5 reference line
ax.axhline(0.5, color="#555", lw=1, ls="--", alpha=0.6, label="CDI = 0.5 (median)")

# annotate top-3 and bottom-3
for rank_idx, (idx, label) in enumerate(
        [(0,"Top"), (1,""), (2,""), (len(CANCER_ORDER)-1,"Bot"),
         (len(CANCER_ORDER)-2,""), (len(CANCER_ORDER)-3,"")]):
    if label:
        ax.text(idx, max(data_list[idx])+0.02, label,
                ha="center", fontsize=8, color=CDI_COLOR, fontweight="bold")

ax.set_xticks(range(len(CANCER_ORDER)))
ax.set_xticklabels(
    [f"{ct_name}\n{CANCER_FULL.get(ct_name,'')}" for ct_name in CANCER_ORDER],
    rotation=45, ha="right", fontsize=7.5)
ax.set_ylabel("CDI", fontsize=12, fontweight="bold", color=CDI_COLOR)
ax.set_title(
    "CDI Sample-Level Distribution by Cancer Type  (sorted by median CDI)\n"
    "Each violin = all TCGA samples in that cancer type; line = median",
    fontsize=11, pad=8)
ax.set_xlim(-0.5, len(CANCER_ORDER)-0.5)
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.25)

sm = plt.cm.ScalarMappable(cmap="YlOrRd", norm=norm_med)
sm.set_array([])
plt.colorbar(sm, ax=ax, orientation="vertical", fraction=0.012, pad=0.01,
             label="Median CDI")

save("Fig4_CDI_Distribution_ByCancer")

# ══════════════════════════════════════════════════════════════════════════════
# Fig5-style:  CDI vs HRD/genomic instability  (critical validation)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig5-CDI] CDI vs HRD / genomic instability …")

hrd_path = os.path.join(CACHE,"subcomplex_hrd_merged.csv")
hrd_available = os.path.exists(hrd_path)

if hrd_available:
    hrd = pd.read_csv(hrd_path)
    ct_cdi_val = df.groupby("cancer_type")["CDI"].median().reset_index()
    ct_cdi_val.columns = ["cancer_type","CDI"]
    # find HRD columns
    hrd_cols = [c for c in hrd.columns if any(k in c.lower()
                for k in ["hrd","loh","lst","ntai","aneuploidy","wgd","brca"])]
    # column may be named "cancer" not "cancer_type"
    if "cancer_type" not in hrd.columns and "cancer" in hrd.columns:
        hrd = hrd.rename(columns={"cancer":"cancer_type"})
    hrd_ct   = hrd.groupby("cancer_type")[hrd_cols].median().reset_index()
    merged   = ct_cdi_val.merge(hrd_ct, on="cancer_type", how="inner")
    print(f"    HRD merge: {len(merged)} cancer types, columns: {hrd_cols[:5]}")
else:
    # use CBS and component ranks as proxy for validation
    merged = ct_cbs.reset_index()[["cancer_type","CDI","CBS","SI","MSD","SDS"]]
    hrd_cols = ["CBS","SI","MSD","SDS"]
    print("    No HRD file found — using CBS/component validation")

fig, axes = plt.subplots(2, 3, figsize=(15, 9))
axes = axes.flatten()
fig.suptitle(
    "CDI vs Genomic Instability / Functional Balance Metrics\n"
    "(cancer-type level, N=30; red border = p<0.05)",
    fontsize=12, y=1.01)

plot_cols = hrd_cols[:6] if len(hrd_cols)>=6 else hrd_cols + ["CDI"]*(6-len(hrd_cols))

for ax, col in zip(axes, plot_cols[:6]):
    if col not in merged.columns or col == "CDI":
        ax.axis("off"); continue
    x = merged["CDI"].values
    y = merged[col].values
    valid = ~(np.isnan(x)|np.isnan(y))
    x, y = x[valid], y[valid]
    labels_v = merged["cancer_type"].values[valid] if "cancer_type" in merged else []

    rho, pval = stats.spearmanr(x, y)
    sig = pval < 0.05
    sc = ax.scatter(x, y, c=x, cmap="YlOrRd", s=55,
                    alpha=0.9, edgecolors="white", zorder=3)
    for i, (xi, yi) in enumerate(zip(x, y)):
        if len(labels_v): ax.annotate(labels_v[i], (xi,yi), fontsize=6,
                                       xytext=(3,0), textcoords="offset points",alpha=0.75)
    if len(x)>2:
        m_fit, b_fit, *_ = stats.linregress(x, y)
        xr = np.linspace(x.min(), x.max(), 100)
        ax.plot(xr, m_fit*xr+b_fit, "k-" if sig else "k--", lw=1.1, alpha=0.7)
    pstr = f"p={pval:.3f}" if pval>=0.001 else "p<0.001"
    border_c = "#c0392b" if sig else "#aaaaaa"
    for spine in ax.spines.values():
        spine.set_edgecolor(border_c); spine.set_linewidth(1.8 if sig else 0.8)
    ax.set_title(f"CDI vs {col}\nρ={rho:+.2f}, {pstr}",
                 fontsize=9, color="#c0392b" if sig else "#444")
    ax.set_xlabel("CDI", fontsize=9, color=CDI_COLOR, fontweight="bold")
    ax.set_ylabel(col, fontsize=9)
    ax.grid(alpha=0.2)

plt.tight_layout()
save("Fig5_CDI_vs_HRD_Validation")

# ══════════════════════════════════════════════════════════════════════════════
# Summary printout
# ══════════════════════════════════════════════════════════════════════════════
print(f"\n{'='*55}")
print("CDI SUMMARY — Cancer-type medians")
print(f"{'='*55}")
summary_out = ct[["cancer_type","cancer_name","CDI"]].copy()
summary_out["CDI_percentile"] = (summary_out["CDI"].rank(pct=True)*100).round(1)
print(summary_out.to_string(index=False))

print(f"\nAll figures → {OUT_DIR}")
for f in sorted(os.listdir(OUT_DIR)):
    if f.endswith(".png"):
        print(f"  {f}  [{os.path.getsize(os.path.join(OUT_DIR,f))//1024} KB]")
