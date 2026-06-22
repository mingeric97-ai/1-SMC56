# ======================================================================
#  Functional Annotation Script (PyMOL)
#  用法: pymol -cq step3d_functional_annotation.pml
#  前提: 所有结构已按 NSE6 core 对齐
# ======================================================================

# -- 定义功能区域颜色 --
set_color func_dna,       [0.2, 0.8, 0.2]   # green  — DNA binding
set_color func_smc56,     [0.8, 0.2, 0.2]   # red    — SMC5/6 recruitment
set_color func_insertion, [0.9, 0.6, 0.1]   # gold   — species-specific
set_color func_cterm,     [0.6, 0.2, 0.8]   # purple — C-term extension

# -- 加载结构 --
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_albicans_predicted.pdb, pred_ca
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_gabrata_predicted.pdb, pred_cg
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_auris_predicted.pdb, pred_cu
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_A_fumigatus_predicted.pdb, pred_af
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_neoformans_predicted.pdb, pred_cn
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_S_cerevisiae_predicted.pdb, pred_sc

# -- NSE6 core 对齐 --
align pred_ca and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cg and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cu and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_af and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cn and chain B and b>70, pred_sc and chain B and b>70, cycles=0

# ==================================================================
#  Panel 1: 功能区域标注 (S. cerevisiae 参考)
# ==================================================================

disable all
enable pred_sc
show cartoon, pred_sc
show surface, pred_sc
set transparency, 0.25, pred_sc

# --- DNA binding site (需根据实际结构确认位置) ---
# 正电荷表面 patch: 选择暴露的 K/R 密集区
# (以下选择表达式需根据实际结构调整)
# select dna_site, (pred_sc and chain A and (resn lys or resn arg) and b>70)
# color func_dna, dna_site
# show sticks, dna_site

# --- SMC5/6 recruitment (二聚体核心界面) ---
select core_iface, (byres ((pred_sc and chain A) within 5 of (pred_sc and chain B)))
color func_smc56, core_iface

viewport 240, 240
center pred_sc
zoom pred_sc, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_functional_annotation_SC.png, dpi=300, ray=1

# ==================================================================
#  Panel 2: 跨物种功能区域对比
# ==================================================================

# 重点: C. neoformans NSE6 C-terminal extension (1419 aa!)
# vs 其他物种的正常长度 NSE6
disable all
enable pred_cn, pred_sc

# C. neoformans — 全部显示
show cartoon, pred_cn
color nse5_cn, pred_cn and chain A
color nse6_cn, pred_cn and chain B

# SC — 灰色对照
show cartoon, pred_sc
color grey60, pred_sc
set cartoon_transparency, 0.5, pred_sc

png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_Cneoformans_Cterm_ext.png, dpi=300, ray=1

# ==================================================================
#  Panel 3: Species-specific structural features
# ==================================================================

# 逐一检查每种病原真菌的独特结构特征
# --- C. albicans specific features ---
disable all
enable pred_sc, pred_ca
color grey70, pred_sc; set cartoon_transparency, 0.6, pred_sc
color nse5_ca, pred_ca and chain A
color nse6_ca, pred_ca and chain B
center pred_ca
zoom pred_ca, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_func_C_albicans.png, dpi=300, ray=1

# --- C. glabrata specific features ---
disable all
enable pred_sc, pred_cg
color grey70, pred_sc; set cartoon_transparency, 0.6, pred_sc
color nse5_cg, pred_cg and chain A
color nse6_cg, pred_cg and chain B
center pred_cg
zoom pred_cg, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_func_C_gabrata.png, dpi=300, ray=1

# --- C. auris specific features ---
disable all
enable pred_sc, pred_cu
color grey70, pred_sc; set cartoon_transparency, 0.6, pred_sc
color nse5_cu, pred_cu and chain A
color nse6_cu, pred_cu and chain B
center pred_cu
zoom pred_cu, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_func_C_auris.png, dpi=300, ray=1

# --- A. fumigatus specific features ---
disable all
enable pred_sc, pred_af
color grey70, pred_sc; set cartoon_transparency, 0.6, pred_sc
color nse5_af, pred_af and chain A
color nse6_af, pred_af and chain B
center pred_af
zoom pred_af, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_func_A_fumigatus.png, dpi=300, ray=1

# --- C. neoformans specific features ---
disable all
enable pred_sc, pred_cn
color grey70, pred_sc; set cartoon_transparency, 0.6, pred_sc
color nse5_cn, pred_cn and chain A
color nse6_cn, pred_cn and chain B
center pred_cn
zoom pred_cn, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_func_C_neoformans.png, dpi=300, ray=1


# ==================================================================
#  Panel 4: Summary Figure (all species + functional labels)
# ==================================================================

disable all
enable pred_ca
enable pred_cg
enable pred_cu
enable pred_af
enable pred_cn
enable pred_sc
set transparency, 0.25, all

# 标注核心界面 (SMC5/6 recruitment — 最保守)
# (使用 SC 的界面定义应用到所有结构)
select all_core_iface, none
select all_core_iface, all_core_iface or (byres ((pred_ca and chain A) within 5 of (pred_ca and chain B)))
select all_core_iface, all_core_iface or (byres ((pred_cg and chain A) within 5 of (pred_cg and chain B)))
select all_core_iface, all_core_iface or (byres ((pred_cu and chain A) within 5 of (pred_cu and chain B)))
select all_core_iface, all_core_iface or (byres ((pred_af and chain A) within 5 of (pred_af and chain B)))
select all_core_iface, all_core_iface or (byres ((pred_cn and chain A) within 5 of (pred_cn and chain B)))
select all_core_iface, all_core_iface or (byres ((pred_sc and chain A) within 5 of (pred_sc and chain B)))
color func_smc56, all_core_iface

viewport 360, 280
center pred_sc
zoom pred_sc, complete=1, buffer=3
turn x, -20; turn y, 10
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4D_summary_functional.png, dpi=300, ray=1

echo ""
echo "=== Functional Annotation Complete ==="
echo "Key findings to report:"
echo "  1. SMC5/6 recruitment interface: conservation level"
echo "  2. DNA binding site: presence/absence per species"
echo "  3. Species-specific extensions (esp. C. neoformans NSE6)"
echo "  4. Pathogen-specific surface variations"