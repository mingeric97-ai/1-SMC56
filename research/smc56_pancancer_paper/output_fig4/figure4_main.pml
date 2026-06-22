# ======================================================================
#  Figure 4 — Fungal NSE5–NSE6 Structural Comparison (PyMOL)
#  用法: pymol -cq figure4_main.pml
#  
#  前提条件:
#    1. 所有 AF3 预测结果已放入 af3_results/
#    2. PDB 7SDE 已下载 (作为参照)
#    3. 已通过 Step 3 验证
# ======================================================================

# ── 全局设置 ──
bg_color white
set val_size, 0.5
set label_size, 12
set ray_shadows, off
set ray_opaque_background, on
set antialias, 3

# ── 定义配色方案 (参考 Vasso Fig 1) ──
# NSE5 亚基: 暖色调
set_color nse5_ca,  [0.90, 0.34, 0.10]   # C. albicans
set_color nse5_cg,  [0.85, 0.45, 0.10]   # C. glabrata
set_color nse5_cu,  [0.80, 0.55, 0.15]   # C. auris
set_color nse5_af,  [0.60, 0.35, 0.20]   # A. fumigatus
set_color nse5_cn,  [0.45, 0.25, 0.35]   # C. neoformans
set_color nse5_sc,  [0.70, 0.70, 0.70]   # S. cerevisiae (control)

# NSE6 亚基: 冷色调
set_color nse6_ca,  [0.10, 0.45, 0.80]   # C. albicans
set_color nse6_cg,  [0.15, 0.55, 0.75]   # C. glabrata
set_color nse6_cu,  [0.20, 0.50, 0.70]   # C. auris
set_color nse6_af,  [0.25, 0.35, 0.60]   # A. fumigatus
set_color nse6_cn,  [0.30, 0.25, 0.55]   # C. neoformans
set_color nse6_sc,  [0.50, 0.50, 0.55]   # S. cerevisiae (control)

# ── 加载所有结构 ──
# Candida albicans
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_albicans_predicted.pdb, pred_ca
# Candida glabrata
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_gabrata_predicted.pdb, pred_cg
# Candidozyma auris
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_auris_predicted.pdb, pred_cu
# Aspergillus fumigatus
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_A_fumigatus_predicted.pdb, pred_af
# Cryptococcus neoformans
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_neoformans_predicted.pdb, pred_cn
# Saccharomyces cerevisiae
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_S_cerevisiae_predicted.pdb, pred_sc

# ── 预处理: 统一化 ──
remove solvent
remove hydrogens

show cartoon, all
hide everything, all
show cartoon, all

# ── 图 4A: pLDDT 置信度着色 (S. cerevisiae) ──
# AF3 B-factor = pLDDT score
alter pred_sc, b=b
spectrum b, blue_white_red, minimum=50, maximum=100, selection=pred_sc

viewport 240, 240
center pred_sc
zoom pred_sc, complete=1, buffer=2
orient
turn x, -30
turn y, 20

png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4A_pLDDT_SC.png, dpi=300, ray=1, width=2400, height=2400

# ── 图 4B: 六物种结构叠合对比 ──
# 以 S. cerevisiae 为参照进行多结构叠合
align pred_ca, pred_sc, cycles=0, object=aln_ca
align pred_cg, pred_sc, cycles=0, object=aln_cg
align pred_cu, pred_sc, cycles=0, object=aln_cu
align pred_af, pred_sc, cycles=0, object=aln_af
align pred_cn, pred_sc, cycles=0, object=aln_cn

# 设置叠合后的显示模式
# S. cerevisiae: 半透明灰色轮廓
color grey80, pred_sc
set cartoon_transparency, 0.6, pred_sc

# 5种病原真菌: 各自定义颜色
color nse5_ca, pred_ca and chain A
color nse6_ca, pred_ca and chain B
color nse5_cg, pred_cg and chain A
color nse6_cg, pred_cg and chain B
color nse5_cu, pred_cu and chain A
color nse6_cu, pred_cu and chain B
color nse5_af, pred_af and chain A
color nse6_af, pred_af and chain B
color nse5_cn, pred_cn and chain A
color nse6_cn, pred_cn and chain B

# 调整视角 (最佳观察二聚体界面)
viewport 320, 280
center pred_sc
zoom pred_sc, complete=1, buffer=3
turn x, -25
turn y, 15

png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4B_multispecies_superposition.png, dpi=300, ray=1, width=3200, height=2800

# ── 图 4C: 界面细节放大 ──
viewport 200, 200
zoom (pred_sc within 8 of (chain A and pred_sc)), buffer=1.5
turn x, -45
turn y, 30

png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4C_interface_detail.png, dpi=300, ray=1, width=2000, height=2000

# ── 图 4D: 单物种面板 (supplement) ──
# --- C. albicans ---
disable all
enable pred_ca
color nse5_ca, pred_ca and chain A
color nse6_ca, pred_ca and chain B
center pred_ca
zoom pred_ca, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_C_albicans.png, dpi=300, ray=1, width=1800, height=1800

# --- C. glabrata ---
disable all
enable pred_cg
color nse5_cg, pred_cg and chain A
color nse6_cg, pred_cg and chain B
center pred_cg
zoom pred_cg, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_C_gabrata.png, dpi=300, ray=1, width=1800, height=1800

# --- C. auris ---
disable all
enable pred_cu
color nse5_cu, pred_cu and chain A
color nse6_cu, pred_cu and chain B
center pred_cu
zoom pred_cu, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_C_auris.png, dpi=300, ray=1, width=1800, height=1800

# --- A. fumigatus ---
disable all
enable pred_af
color nse5_af, pred_af and chain A
color nse6_af, pred_af and chain B
center pred_af
zoom pred_af, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_A_fumigatus.png, dpi=300, ray=1, width=1800, height=1800

# --- C. neoformans ---
disable all
enable pred_cn
color nse5_cn, pred_cn and chain A
color nse6_cn, pred_cn and chain B
center pred_cn
zoom pred_cn, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_C_neoformans.png, dpi=300, ray=1, width=1800, height=1800

# --- S. cerevisiae ---
disable all
enable pred_sc
color nse5_sc, pred_sc and chain A
color nse6_sc, pred_sc and chain B
center pred_sc
zoom pred_sc, complete=1, buffer=2
turn x, -30; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4_panel_S_cerevisiae.png, dpi=300, ray=1, width=1800, height=1800
