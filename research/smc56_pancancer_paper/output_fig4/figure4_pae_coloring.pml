# ======================================================================
#  PAE-based coloring in PyMOL
#  将 PAE 值映射到 B-factor 用于着色
#  用法: pymol -cq figure4_pae_coloring.pml
# ======================================================================

# 加载所有物种
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_albicans_predicted.pdb, pred_ca
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_gabrata_predicted.pdb, pred_cg
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_auris_predicted.pdb, pred_cu
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_A_fumigatus_predicted.pdb, pred_af
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_neoformans_predicted.pdb, pred_cn
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_S_cerevisiae_predicted.pdb, pred_sc

# 对每个结构: 用 PAE max-per-residue 替代 B-factor 着色
# (需要先运行 Python 脚本生成 pae_bfactor 文件)

# 以 S. cerevisiae 为例:
# load pae_bfactor_SC.txt  # 格式: residue_number  pae_value
# alter pred_sc, b=$2  # 从 PAE 文件加载

# 或者直接使用 AF3 自带的 pLDDT (B-factor) + PAE JSON 联合分析:
bg_color white

# Panel: pLDDT 着色 (per-residue confidence)
disable all
enable pred_sc
alter pred_sc, b=b
spectrum b, blue_white_red, min=50, max=100, selection=pred_sc
viewport 200, 200
zoom pred_sc, complete=1, buffer=2
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig_panel_pLDDT_SC.png, dpi=300, ray=1

# Panel: 多物种叠合 (以 NSE6 core 对齐)
align pred_ca and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cg and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cu and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_af and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cn and chain B and b>70, pred_sc and chain B and b>70, cycles=0

color grey80, pred_sc; set cartoon_transparency, 0.6, pred_sc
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

viewport 320, 280
center pred_sc
zoom pred_sc, complete=1, buffer=3
turn x, -25; turn y, 15
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4B_multispecies_nse6core_align.png, dpi=300, ray=1