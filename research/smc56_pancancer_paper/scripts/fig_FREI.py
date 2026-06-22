#!/usr/bin/env python3
"""
fig_FREI.py  —  Free RING-E3 Index (FREI)

Biological rationale:
  The SMC5/6 complex assembles as a 1:1:1:1:1 stoichiometry of
  SMC5 : SMC6 : NSMCE1 : NSMCE2 : NSMCE4A.
  NSMCE2 is the sole RING-domain E3 ubiquitin ligase in the complex.
  When NSMCE2 is amplified/overexpressed beyond the complex assembly
  capacity (= min of the other four core subunits), the excess NSMCE2
  cannot be incorporated and exists as a free E3 ligase — capable of
  aberrant ubiquitination and genome destabilisation.

  FREI = log2(NSMCE2) − min(log2(SMC5), log2(SMC6), log2(NSMCE1), log2(NSMCE4A))

  In log2-expression space this equals log2(NSMCE2_TPM / min_cap_TPM).
  FREI > 0  →  free NSMCE2 exists (excess E3 ligase)
  FREI = 0  →  perfect stoichiometry
  FREI < 0  →  NSMCE2 is the limiting subunit (complex under-assembled)

Output → /Users/mingsmacbook/Desktop/20260604Test/figures_FREI/
"""

import os, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyArrowPatch
from matplotlib.colors import TwoSlopeNorm
import seaborn as sns
from scipy import stats
warnings.filterwarnings("ignore")

CACHE   = "/Users/mingsmacbook/Desktop/20260604Test/cache"
OUT_DIR = "/Users/mingsmacbook/Desktop/20260604Test/figures_FREI"
os.makedirs(OUT_DIR, exist_ok=True)

CORE_CAP = ["SMC5","SMC6","NSMCE1","NSMCE4A"]   # complex capacity subunits
TARGET   = "NSMCE2"                              # the free E3 ligase candidate
ALL_SUBS = ["SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1"]

CANCER_FULL = {
    'ACC':'Adrenocortical Ca','BLCA':'Bladder Ca','BRCA':'Breast Ca',
    'CESC':'Cervical Ca','CHOL':'Cholangiocarcinoma','COAD':'Colon Ad.',
    'ESCA':'Esophageal Ca','GBM':'Glioblastoma','HNSC':'Head/Neck SCC',
    'KIRC':'Kidney Clear Cell','KIRP':'Kidney Papillary','LAML':'AML',
    'LGG':'Low-Grade Glioma','LIHC':'Hepatocellular Ca','LUAD':'Lung Adeno',
    'LUSC':'Lung SCC','MESO':'Mesothelioma','OV':'Ovarian Ca',
    'PAAD':'Pancreatic Ca','PCPG':'Pheochromocytoma','PRAD':'Prostate Ca',
    'READ':'Rectal Ad.','SARC':'Sarcoma','SKCM':'Melanoma',
    'STAD':'Gastric Ca','TGCT':'Testicular GCT','THCA':'Thyroid Ca',
    'UCEC':'Uterine Ca','UCS':'Uterine CS','UVM':'Uveal Melanoma'
}

plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,
                     "axes.spines.right":False})

def save(name):
    for ext in ["pdf","png"]:
        plt.savefig(os.path.join(OUT_DIR,f"{name}.{ext}"),
                    dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  → {name}.png")

# ── load ──────────────────────────────────────────────────────────────────────
print("Loading data …")
df = pd.read_csv(os.path.join(CACHE,"subcomplex_heatmap_data.csv"))
df = df.dropna(subset=ALL_SUBS).reset_index(drop=True)

# ── compute FREI ──────────────────────────────────────────────────────────────
df["complex_capacity"] = df[CORE_CAP].min(axis=1)       # min of 4 cap subunits
df["FREI"] = df[TARGET] - df["complex_capacity"]         # log2 space subtraction
df["FREI_positive"] = (df["FREI"] > 0).astype(int)       # binary: free E3 exists
df["free_E3_pct"] = df["FREI"].clip(lower=0)             # only positive part

# cancer-type summary
ct = (df.groupby(["cancer_type","cancer_name"])
       .agg(FREI_median=("FREI","median"),
            FREI_mean=("FREI","mean"),
            FREI_q75=("FREI", lambda x: x.quantile(0.75)),
            pct_positive=("FREI_positive","mean"),
            n=("FREI","count"))
       .reset_index()
       .sort_values("FREI_median", ascending=False)
       .reset_index(drop=True))
CANCER_ORDER = ct["cancer_type"].tolist()

# load HRD data
hrd = pd.read_csv(os.path.join(CACHE,"subcomplex_hrd_merged.csv"))
if "cancer" in hrd.columns:
    hrd = hrd.rename(columns={"cancer":"cancer_type"})

# merge
merged = ct.merge(hrd[["cancer_type","HRD_Score","aneuploidy_score"]],
                  on="cancer_type", how="left")

# load CNA data if available
cna_path = os.path.join(CACHE,"..","cache","cBioPortal_SMC56_CNA.csv")
cna_path2 = "/Users/mingsmacbook/Desktop/Claude code/Final/pipeline/data/cBioPortal_SMC56_CNA.csv"

df.to_csv(os.path.join(OUT_DIR,"FREI_per_sample.csv"), index=False)
ct.to_csv(os.path.join(OUT_DIR,"FREI_cancer_summary.csv"), index=False)

print(f"  N={len(df)} samples, {df['cancer_type'].nunique()} cancer types")
print(f"  FREI range [{df['FREI'].min():.3f}, {df['FREI'].max():.3f}]")
print(f"  FREI > 0 (free E3) : {df['FREI_positive'].mean()*100:.1f}% of all samples")
print(f"  Top cancer (FREI)  : {ct.iloc[0]['cancer_type']} ({ct.iloc[0]['FREI_median']:.3f})")
print(f"  Bot cancer (FREI)  : {ct.iloc[-1]['cancer_type']} ({ct.iloc[-1]['FREI_median']:.3f})")

# colour: red=high FREI (bad), blue=low/negative (good)
FREI_CMAP = "RdBu_r"

# ══════════════════════════════════════════════════════════════════════════════
# Fig 1 — FREI Overview: mechanism diagram + pan-cancer bar
# ══════════════════════════════════════════════════════════════════════════════
print("\n[Fig1] FREI overview …")

fig = plt.figure(figsize=(18, 10))
gs  = gridspec.GridSpec(2, 2, width_ratios=[1,2.5], height_ratios=[1,1],
                        hspace=0.55, wspace=0.35)

# Panel A — mechanism schematic (text-based diagram)
ax_mech = fig.add_subplot(gs[:,0])
ax_mech.axis("off")
ax_mech.set_xlim(0,10); ax_mech.set_ylim(0,14)

ax_mech.text(5,13.3,"FREI: Free RING-E3 Index",ha="center",va="top",
             fontsize=12,fontweight="bold",color="#c0392b")
ax_mech.text(5,12.6,"Biological Rationale",ha="center",fontsize=10,
             color="#555",style="italic")

# Normal cell
ax_mech.add_patch(plt.Rectangle((0.5,9.2),9,2.3,fc="#d5e8d4",ec="#82b366",lw=1.5,
                                  zorder=1))
ax_mech.text(5,11.2,"NORMAL CELL",ha="center",fontsize=9,fontweight="bold",color="#2d6a2d")
ax_mech.text(5,10.75,"NSMCE2 ≈ min(SMC5, SMC6, NSMCE1, NSMCE4A)",
             ha="center",fontsize=8.5,color="#2d6a2d")
ax_mech.text(5,10.3,"All NSMCE2 incorporated into complex",
             ha="center",fontsize=8,color="#2d6a2d",style="italic")
ax_mech.text(5,9.7,"FREI ≈ 0  →  No free E3 ligase",
             ha="center",fontsize=9,fontweight="bold",color="#2d6a2d")

# Arrow
ax_mech.annotate("",xy=(5,8.8),xytext=(5,9.2),
    arrowprops=dict(arrowstyle="->",color="#c0392b",lw=2))
ax_mech.text(5.3,9.0,"Cancer / CNA amplification",fontsize=7.5,color="#c0392b",
             style="italic")

# Cancer cell
ax_mech.add_patch(plt.Rectangle((0.5,6.2),9,2.3,fc="#f8cecc",ec="#b85450",lw=1.5,
                                  zorder=1))
ax_mech.text(5,8.2,"CANCER CELL",ha="center",fontsize=9,fontweight="bold",color="#8b0000")
ax_mech.text(5,7.75,"NSMCE2 ↑↑  >  min(SMC5, SMC6, NSMCE1, NSMCE4A)",
             ha="center",fontsize=8.5,color="#8b0000")
ax_mech.text(5,7.3,"Excess NSMCE2 CANNOT enter complex",
             ha="center",fontsize=8,color="#8b0000",style="italic")
ax_mech.text(5,6.7,"FREI > 0  →  Free E3 ubiquitin ligase",
             ha="center",fontsize=9,fontweight="bold",color="#8b0000")

# Formula box
ax_mech.add_patch(plt.Rectangle((0.5,3.8),9,2.2,fc="#fff2cc",ec="#d6b656",lw=1.5))
ax_mech.text(5,5.7,"FREI Formula",ha="center",fontsize=9,fontweight="bold",color="#7d5a00")
ax_mech.text(5,5.1,"FREI = log₂(NSMCE2) − min(log₂(SMC5),",
             ha="center",fontsize=9,family="monospace",color="#333")
ax_mech.text(5,4.65,"              log₂(SMC6), log₂(NSMCE1), log₂(NSMCE4A))",
             ha="center",fontsize=9,family="monospace",color="#333")
ax_mech.text(5,4.1,"= log₂[ NSMCE2_TPM / Complex_Capacity_TPM ]",
             ha="center",fontsize=8.5,color="#7d5a00",style="italic")

# Interpretation legend
ax_mech.text(1,3.2,"FREI > 0",fontsize=9,color="#c0392b",fontweight="bold")
ax_mech.text(3.8,3.2,"→ Free oncogenic E3 ligase",fontsize=9,color="#c0392b")
ax_mech.text(1,2.7,"FREI = 0",fontsize=9,color="#27ae60",fontweight="bold")
ax_mech.text(3.8,2.7,"→ Stoichiometrically balanced",fontsize=9,color="#27ae60")
ax_mech.text(1,2.2,"FREI < 0",fontsize=9,color="#2980b9",fontweight="bold")
ax_mech.text(3.8,2.2,"→ NSMCE2 is limiting subunit",fontsize=9,color="#2980b9")

ax_mech.set_title("A", loc="left", fontsize=14, fontweight="bold", pad=8)

# Panel B — Pan-cancer FREI bar + % positive overlay
ax_bar = fig.add_subplot(gs[0,1])
colors_bar = ["#c0392b" if v>0 else "#2980b9" for v in ct["FREI_median"]]
bars = ax_bar.bar(range(len(CANCER_ORDER)), ct["FREI_median"],
                  color=colors_bar, alpha=0.85, width=0.7, zorder=3)
ax_bar.axhline(0, color="black", lw=1.2, zorder=4)
ax_bar.set_xticks(range(len(CANCER_ORDER)))
ax_bar.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)
ax_bar.set_ylabel("Median FREI\n(log₂ ratio)", fontsize=10)
ax_bar.set_title("B  —  FREI per Cancer Type (sorted by median)",
                 loc="left", fontsize=10, fontweight="bold")
ax_bar.grid(axis="y", alpha=0.3, zorder=0)

ax_bar2 = ax_bar.twinx()
ax_bar2.plot(range(len(CANCER_ORDER)), ct["pct_positive"]*100,
             "ko-", ms=4, lw=1.5, alpha=0.65, label="% samples FREI>0")
ax_bar2.set_ylabel("% samples with Free E3", fontsize=9, color="#333")
ax_bar2.set_ylim(0, 115)
ax_bar2.legend(loc="upper right", fontsize=8)

# Panel C — FREI distribution histogram across all samples
ax_hist = fig.add_subplot(gs[1,1])
frei_vals = df["FREI"].values
ax_hist.hist(frei_vals[frei_vals<0], bins=40, color="#2980b9", alpha=0.75,
             label=f"FREI<0 (NSMCE2 limiting): {(frei_vals<0).mean()*100:.1f}%")
ax_hist.hist(frei_vals[frei_vals>=0], bins=40, color="#c0392b", alpha=0.75,
             label=f"FREI≥0 (free E3 exists): {(frei_vals>=0).mean()*100:.1f}%")
ax_hist.axvline(0, color="black", lw=1.5)
ax_hist.axvline(frei_vals.mean(), color="#e67e22", lw=1.5, ls="--",
                label=f"Mean FREI={frei_vals.mean():.3f}")
ax_hist.set_xlabel("FREI value", fontsize=10)
ax_hist.set_ylabel("Sample count", fontsize=10)
ax_hist.set_title("C  —  Pan-cancer FREI distribution (N=492 TCGA samples)",
                  loc="left", fontsize=10, fontweight="bold")
ax_hist.legend(fontsize=8.5)

fig.suptitle("FREI (Free RING-E3 Index) — SMC5/6 Complex Assembly Capacity\n"
             "Data: UCSC Xena Toil Hub | TCGA | N=492 samples | 30 cancer types",
             fontsize=12, y=1.01)
save("Fig1_FREI_Overview")

# ══════════════════════════════════════════════════════════════════════════════
# Fig 2 — Violin + boxplot per cancer type (Fig4-style)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig2] Per-cancer violin …")

fig, ax = plt.subplots(figsize=(19, 7))
data_list  = [df[df["cancer_type"]==c]["FREI"].values for c in CANCER_ORDER]
medians    = ct["FREI_median"].values
pct_pos    = ct["pct_positive"].values

norm_col = TwoSlopeNorm(vmin=medians.min(), vcenter=0, vmax=medians.max())
cmap_v   = plt.cm.RdBu_r

vp = ax.violinplot(data_list, positions=range(len(CANCER_ORDER)),
                   showmedians=True, showextrema=False, widths=0.78)
for body, med in zip(vp["bodies"], medians):
    body.set_facecolor(cmap_v(norm_col(med)))
    body.set_alpha(0.8)
    body.set_edgecolor("white"); body.set_linewidth(0.5)
vp["cmedians"].set_color("black"); vp["cmedians"].set_linewidth(2)

ax.axhline(0, color="black", lw=1.2, ls="-", label="FREI=0 (stoichiometric balance)")
ax.fill_between([-0.5, len(CANCER_ORDER)-0.5], 0, ax.get_ylim()[1] if ax.get_ylim()[1]>0 else 3,
                color="#c0392b", alpha=0.04, zorder=0)
ax.fill_between([-0.5, len(CANCER_ORDER)-0.5], ax.get_ylim()[0] if ax.get_ylim()[0]<0 else -3, 0,
                color="#2980b9", alpha=0.04, zorder=0)

# annotate % FREI>0
for i, (pct, med) in enumerate(zip(pct_pos, medians)):
    color = "#c0392b" if med > 0 else "#2980b9"
    ax.text(i, max(data_list[i])+0.08, f"{pct*100:.0f}%",
            ha="center", fontsize=6.5, color=color, fontweight="bold")

ax.set_xticks(range(len(CANCER_ORDER)))
ax.set_xticklabels(
    [f"{c}\n{CANCER_FULL.get(c,'')}" for c in CANCER_ORDER],
    rotation=45, ha="right", fontsize=7.5)
ax.set_ylabel("FREI  [log₂(NSMCE2 / Complex Capacity)]", fontsize=11)
ax.set_title("FREI Distribution by Cancer Type  (sorted by median FREI)\n"
             "Numbers above violin = % samples with free E3 ligase (FREI>0)",
             fontsize=11, pad=8)
ax.set_xlim(-0.5, len(CANCER_ORDER)-0.5)
ax.legend(fontsize=9, loc="upper right")
ax.grid(axis="y", alpha=0.25)

sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=norm_col)
sm.set_array([])
plt.colorbar(sm, ax=ax, fraction=0.012, pad=0.01,
             label="Median FREI  (red=free E3, blue=NSMCE2 limiting)")
save("Fig2_FREI_Violin_ByCancer")

# ══════════════════════════════════════════════════════════════════════════════
# Fig 3 — FREI vs SI vs CDI: which is more cancer-biased?
# Comparison: effect size, discriminability, cross-cancer range
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig3] FREI vs SI comparison …")

# compute SI and simple CDI for comparison
df_z = df.copy()
for s in ["SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1"]:
    df_z[s+"_z"] = df_z.groupby("cancer_type")[s].transform(
        lambda v:(v-v.mean())/(v.std()+1e-9))
df["SI"] = df_z[[s+"_z" for s in ["SMC5","SMC6","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","SLF1","SLF2","SIMC1"]]].var(axis=1)

ct_compare = df.groupby("cancer_type")[["FREI","SI"]].median().reindex(CANCER_ORDER)

fig, axes = plt.subplots(1, 3, figsize=(17, 6))
fig.suptitle("FREI vs SI — Which Better Reveals Cancer-Associated Bias?",
             fontsize=12, y=1.02)

# Panel A: cross-cancer range (coefficient of variation)
ax = axes[0]
metrics = {"FREI": ct_compare["FREI"].values,
           "SI":   ct_compare["SI"].values}
ranges = {m: (v.max()-v.min()) for m,v in metrics.items()}
cvs    = {m: v.std()/abs(v.mean()) for m,v in metrics.items()}
colors_m = {"FREI":"#c0392b","SI":"#2166ac"}

x = np.array([0, 1])
ax.bar(x, [ranges["FREI"], ranges["SI"]], color=[colors_m["FREI"],colors_m["SI"]],
       alpha=0.8, width=0.5)
ax.set_xticks(x); ax.set_xticklabels(["FREI","SI"], fontsize=12)
ax.set_ylabel("Cross-cancer range (max − min)", fontsize=10)
ax.set_title("A  —  Dynamic Range\n(larger = more discriminating)", fontsize=10)
for xi, (m, rv) in zip(x, ranges.items()):
    ax.text(xi, rv+0.01, f"{rv:.3f}", ha="center", fontsize=11, fontweight="bold",
            color=colors_m[m])

# Panel B: scatter FREI vs SI per cancer type
ax2 = axes[1]
x_s = ct_compare["SI"].values
y_f = ct_compare["FREI"].values
rho, pval = stats.spearmanr(x_s, y_f)
sc = ax2.scatter(x_s, y_f, c=y_f, cmap="RdBu_r",
                 norm=TwoSlopeNorm(vmin=y_f.min(),vcenter=0,vmax=y_f.max()),
                 s=70, alpha=0.9, edgecolors="white", zorder=3)
for ct_name, xi, yi in zip(CANCER_ORDER, x_s, y_f):
    ax2.annotate(ct_name, (xi,yi), fontsize=6.5, ha="left",
                 xytext=(3,0), textcoords="offset points", alpha=0.8)
ax2.axhline(0, color="gray", lw=0.8, ls="--", alpha=0.6)
pstr = f"p={pval:.3f}" if pval>=0.001 else "p<0.001"
ax2.set_title(f"B  —  FREI vs SI (cancer-type medians)\nSpearman ρ={rho:+.2f}, {pstr}",
              fontsize=10)
ax2.set_xlabel("SI (Stoichiometric Index)", fontsize=10, color="#2166ac")
ax2.set_ylabel("FREI (Free RING-E3 Index)", fontsize=10, color="#c0392b")
ax2.grid(alpha=0.2)
plt.colorbar(sc, ax=ax2, fraction=0.05, label="FREI")

# Panel C: ranked comparison — both metrics normalized, side by side
ax3 = axes[2]
frei_rank = ct_compare["FREI"].rank(pct=True).values
si_rank   = ct_compare["SI"].rank(pct=True).values
diff      = frei_rank - si_rank  # positive = FREI ranks it higher

bar_cols = ["#c0392b" if d>0 else "#2166ac" for d in diff]
ax3.barh(range(len(CANCER_ORDER)), diff, color=bar_cols, alpha=0.8, height=0.7)
ax3.axvline(0, color="black", lw=1)
ax3.set_yticks(range(len(CANCER_ORDER)))
ax3.set_yticklabels(CANCER_ORDER, fontsize=8)
ax3.set_xlabel("FREI rank − SI rank\n(red=FREI scores this cancer higher)", fontsize=9)
ax3.set_title("C  —  Rank Divergence\n(FREI vs SI disagreement)", fontsize=10)
ax3.grid(axis="x", alpha=0.3)

plt.tight_layout()
save("Fig3_FREI_vs_SI_Comparison")

# ══════════════════════════════════════════════════════════════════════════════
# Fig 4 — FREI vs HRD / aneuploidy  (critical test of independence)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig4] FREI vs HRD …")

fig, axes = plt.subplots(1, 2, figsize=(13, 6))
fig.suptitle("FREI vs Genomic Instability — Is Free E3 Associated with HRD?\n"
             "(cancer-type level, N=30; red frame = p<0.05)",
             fontsize=12, y=1.03)

for ax, (col, ylabel) in zip(axes,
    [("HRD_Score","HRD Scarring Score\n(Knijnenburg 2018, Cell Reports)"),
     ("aneuploidy_score","Aneuploidy Score\n(Taylor 2018, Cancer Cell)")]):
    if col not in merged.columns:
        ax.axis("off"); continue
    x = merged["FREI_median"].values
    y = merged[col].values
    valid = ~(np.isnan(x)|np.isnan(y))
    x, y, labs = x[valid], y[valid], merged["cancer_type"].values[valid]
    rho, pval = stats.spearmanr(x, y)
    sig = pval < 0.05

    sc = ax.scatter(x, y,
                    c=x, cmap="RdBu_r",
                    norm=TwoSlopeNorm(vmin=min(x.min(),-0.01),vcenter=0,vmax=max(x.max(),0.01)),
                    s=70, alpha=0.9, edgecolors="white", zorder=3)
    for xi, yi, lab in zip(x, y, labs):
        ax.annotate(lab,(xi,yi),fontsize=7,xytext=(4,0),
                    textcoords="offset points",alpha=0.85)
    m_fit,b_fit,*_ = stats.linregress(x,y)
    xr = np.linspace(x.min(),x.max(),100)
    ax.plot(xr,m_fit*xr+b_fit,"k--",lw=1.2,alpha=0.7)
    ax.axvline(0,color="gray",lw=0.8,ls=":",alpha=0.5)

    border_c = "#c0392b" if sig else "#aaa"
    for spine in ax.spines.values():
        spine.set_edgecolor(border_c); spine.set_linewidth(2 if sig else 0.8)
        spine.set_visible(True)

    pstr = f"p={pval:.3f}" if pval>=0.001 else "p<0.001"
    ax.set_title(f"FREI vs {col}\nSpearman ρ={rho:+.2f}, {pstr}",
                 fontsize=10, color="#c0392b" if sig else "#444")
    ax.set_xlabel("Median FREI  [log₂(NSMCE2/Capacity)]",
                  fontsize=10, color="#c0392b", fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=9)
    ax.grid(alpha=0.2)
    plt.colorbar(sc, ax=ax, fraction=0.05, label="FREI")

plt.tight_layout()
save("Fig4_FREI_vs_HRD")

# ══════════════════════════════════════════════════════════════════════════════
# Fig 5 — FREI heatmap: subunit contributions + FREI per cancer
# (Fig3/Fig5 style — mechanistic breakdown)
# ══════════════════════════════════════════════════════════════════════════════
print("[Fig5] FREI mechanistic heatmap …")

ct_sub = df.groupby("cancer_type")[ALL_SUBS+["FREI","complex_capacity"]].median()
ct_sub = ct_sub.reindex(CANCER_ORDER)

# which capacity subunit is limiting?
ct_sub["lim_subunit"] = df.groupby("cancer_type").apply(
    lambda g: g[CORE_CAP].median().idxmin())

fig = plt.figure(figsize=(18, 10))
gs  = gridspec.GridSpec(1, 2, width_ratios=[2,1], wspace=0.4)

# left: heatmap of all subunits + FREI row
ax_heat = fig.add_subplot(gs[0])
plot_data = ct_sub[ALL_SUBS].T.values
vmin, vmax = plot_data.min(), plot_data.max()

im = ax_heat.imshow(plot_data, aspect="auto", cmap="RdYlBu_r",
                    vmin=vmin, vmax=vmax)
ax_heat.set_yticks(range(len(ALL_SUBS)))
ax_heat.set_yticklabels(ALL_SUBS, fontsize=9.5)
ax_heat.set_xticks(range(len(CANCER_ORDER)))
ax_heat.set_xticklabels(CANCER_ORDER, rotation=45, ha="right", fontsize=8)

# NSMCE2 row highlighted
ax_heat.add_patch(plt.Rectangle((-0.5, 2.5), len(CANCER_ORDER), 1,
                                 fc="none", ec="#c0392b", lw=2.5, zorder=5))
ax_heat.text(-1.2, 3, "↑ NSMCE2\n(E3 target)", ha="right", fontsize=8,
             color="#c0392b", fontweight="bold", va="center")

for i, sub in enumerate(ALL_SUBS):
    for j in range(len(CANCER_ORDER)):
        v = ct_sub[sub].iloc[j]
        ax_heat.text(j, i, f"{v:.1f}", ha="center", va="center",
                     fontsize=5.5, color="white" if (v-vmin)/(vmax-vmin)>0.65 else "#222")

# add FREI as extra row below
ax_heat.set_ylim(-1.5, len(ALL_SUBS)-0.5)
frei_vals_ct = ct_sub["FREI"].values
frei_norm = TwoSlopeNorm(vmin=frei_vals_ct.min(),vcenter=0,vmax=frei_vals_ct.max())
frei_colors = plt.cm.RdBu_r(frei_norm(frei_vals_ct))
for j, (fv, fc) in enumerate(zip(frei_vals_ct, frei_colors)):
    ax_heat.add_patch(plt.Rectangle((j-0.5,-1.45),1,0.9,
                                     fc=fc, ec="white", lw=0.3, zorder=3))
    ax_heat.text(j, -1.0, f"{fv:.2f}", ha="center", va="center",
                 fontsize=5.5, color="white" if abs(fv)>0.3 else "#222",
                 fontweight="bold")
ax_heat.text(-0.6,-1.0,"FREI",ha="right",fontsize=9,fontweight="bold",
             color="#c0392b",va="center")
ax_heat.axhline(-0.5, color="#c0392b", lw=1.5, ls="--", alpha=0.6)

plt.colorbar(im, ax=ax_heat, fraction=0.015, pad=0.01,
             label="log₂(TPM+0.001)")
ax_heat.set_title("Subunit Expression + FREI per Cancer Type\n"
                  "Red box = NSMCE2 (E3 ligase);  FREI row = free E3 signal",
                  fontsize=10, pad=8)

# right: FREI waterfall
ax_wf = fig.add_subplot(gs[1])
frei_sorted_idx = np.argsort(ct_sub["FREI"].values)[::-1]
frei_sorted_vals = ct_sub["FREI"].values[frei_sorted_idx]
frei_sorted_labs = [CANCER_ORDER[i] for i in frei_sorted_idx]
bar_cols_wf = ["#c0392b" if v>0 else "#2980b9" for v in frei_sorted_vals]

ax_wf.barh(range(len(CANCER_ORDER)), frei_sorted_vals,
           color=bar_cols_wf, alpha=0.85, height=0.75)
ax_wf.axvline(0, color="black", lw=1.2)
ax_wf.set_yticks(range(len(CANCER_ORDER)))
ax_wf.set_yticklabels(
    [f"{lab}  {CANCER_FULL.get(lab,'')}" for lab in frei_sorted_labs],
    fontsize=8)
ax_wf.set_xlabel("Median FREI\n[log₂(NSMCE2/Complex_Capacity)]", fontsize=9)
ax_wf.set_title("FREI Waterfall\n(red = free E3 signal)", fontsize=10)
ax_wf.grid(axis="x", alpha=0.3)

# shade regions
ylim = ax_wf.get_ylim()
ax_wf.fill_betweenx(ylim, 0, max(frei_sorted_vals)*1.1,
                    color="#c0392b", alpha=0.06)
ax_wf.fill_betweenx(ylim, min(frei_sorted_vals)*1.1, 0,
                    color="#2980b9", alpha=0.06)

plt.suptitle("FREI Mechanistic Decomposition — Subunit-Level Assembly Analysis",
             fontsize=12, y=1.01)
save("Fig5_FREI_Mechanistic_Heatmap")

# ══════════════════════════════════════════════════════════════════════════════
# Summary
# ══════════════════════════════════════════════════════════════════════════════
print(f"\n{'='*58}")
print("FREI SUMMARY")
print(f"{'='*58}")
summary = ct[["cancer_type","FREI_median","pct_positive","n"]].copy()
summary["pct_positive"] = (summary["pct_positive"]*100).round(1)
summary.columns = ["Cancer","FREI_median","% FREI>0","N"]
summary["FREI_median"] = summary["FREI_median"].round(4)
print(summary.to_string(index=False))

print(f"\nHRD correlations:")
for col in ["HRD_Score","aneuploidy_score"]:
    if col in merged.columns:
        rho,pval = stats.spearmanr(merged["FREI_median"],merged[col],nan_policy="omit")
        print(f"  FREI vs {col}: ρ={rho:+.3f}, p={pval:.3f}")

print(f"\nFiles → {OUT_DIR}")
for f in sorted(os.listdir(OUT_DIR)):
    if f.endswith(".png"):
        print(f"  {f}  [{os.path.getsize(os.path.join(OUT_DIR,f))//1024} KB]")
