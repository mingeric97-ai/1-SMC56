# ======================================================================
#  Interface Conservation Analysis (PyMOL)
#  用法: pymol -cq step3c_interface_analysis.pml
# ======================================================================

# -- 加载所有结构 (已按 NSE6 core 对齐) --
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_albicans_predicted.pdb, pred_ca
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_gabrata_predicted.pdb, pred_cg
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_auris_predicted.pdb, pred_cu
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_A_fumigatus_predicted.pdb, pred_af
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_C_neoformans_predicted.pdb, pred_cn
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_S_cerevisiae_predicted.pdb, pred_sc

# -- 预处理 --
remove solvent
remove hydrogens

# ==================================================================
#  Part 1: 界面残基识别 (以 S. cerevisiae 为参考)
# ==================================================================

# 定义界面: NSE5 与 NSE6 之间距离 < 5Å 的残基对
select nse5_sc, pred_sc and chain A
select nse6_sc, pred_sc and chain B

# 方法: 利用 PyMOL 的 find_pairs / distance 检测
# 界面残基 (NSE5 侧)
select iface_nse5, byres (nse5_sc within 5 of nse6_sc)
# 界面残基 (NSE6 侧)
select iface_nse6, byres (nse6_sc within 5 of nse5_sc)

echo "=== S. cerevisiae Interface Statistics ==="
echo "NSE5 interface residues: " + count_atoms(iface_nse5)
echo "NSE6 interface residues: " + count_atoms(iface_nse6)

# 高亮显示界面
color red, iface_nse5
color blue, iface_nse6
show sticks, (iface_nse5 or iface_nse6)
set stick_radius, 0.15, (iface_nse5 or iface_nse6)

# 界面视角
center (iface_nse5 or iface_nse6)
zoom (iface_nse5 or iface_nse6), buffer=2
turn x, -45; turn y, 30
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4C_interface_residues_SC.png, dpi=300, ray=1

# 导出界面残基列表
save {fig_dir_str}/SC_interface_residues.pdb, (iface_nse5 or iface_nse6)

# ==================================================================
#  Part 2: 跨物种界面保守性对比
# ==================================================================

# 将其他物种叠合到 SC (NSE6 core 对齐)
align pred_ca and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cg and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cu and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_af and chain B and b>70, pred_sc and chain B and b>70, cycles=0
align pred_cn and chain B and b>70, pred_sc and chain B and b>70, cycles=0

# 对每个病原真菌, 检测其相对于 SC 的界面变化

# 显示模式: SC 灰色轮廓 + 各物种依次高亮
color grey80, pred_sc; set cartoon_transparency, 0.7, pred_sc

# C. albicans vs SC 界面差异
disable all
enable pred_sc, pred_ca
color orange, pred_ca
show surface, (pred_ca within 3 of (pred_ca and chain A within 5 of (pred_ca and chain B)))
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4C_iface_CA.png, dpi=300, ray=1

# 所有物种界面叠合对比
disable all
enable pred_sc
color grey80, pred_sc; set cartoon_transparency, 0.5, pred_sc
enable pred_ca
color nse5_ca, pred_ca and chain A
color nse6_ca, pred_ca and chain B
enable pred_cg
color nse5_cg, pred_cg and chain A
color nse6_cg, pred_cg and chain B
enable pred_cu
color nse5_cu, pred_cu and chain A
color nse6_cu, pred_cu and chain B
enable pred_af
color nse5_af, pred_af and chain A
color nse6_af, pred_af and chain B
enable pred_cn
color nse5_cn, pred_cn and chain A
color nse6_cn, pred_cn and chain B

# 仅显示各物种的界面区域 (差异最明显的部分)
viewport 300, 260
center pred_sc
zoom (iface_nse5 or iface_nse6), buffer=1.5
turn x, -35; turn y, 20
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4C_interface_conservation.png, dpi=300, ray=1

# ==================================================================
#  Part 3: Species-specific Insertion 检测
# ==================================================================

# 通过比较跨物种结构中 SC 没有对应位置的突出 loop/区域
# 来推断 species-specific insertion

# 方法: 对每个物种, 找出超出 SC 结构包络的区域
# 使用 envelope/rmsd_cur 逐残基检测

echo ""
echo "=== Species-Specific Insertions/Divergence ==="
# --- C. albicans ---
# 计算与 SC 的逐残基偏差
# (需手动检查或用 script 量化)
echo "C. albicans: check visually for protruding loops beyond SC envelope"
# --- C. glabrata ---
# 计算与 SC 的逐残基偏差
# (需手动检查或用 script 量化)
echo "C. glabrata: check visually for protruding loops beyond SC envelope"
# --- C. auris ---
# 计算与 SC 的逐残基偏差
# (需手动检查或用 script 量化)
echo "C. auris: check visually for protruding loops beyond SC envelope"
# --- A. fumigatus ---
# 计算与 SC 的逐残基偏差
# (需手动检查或用 script 量化)
echo "A. fumigatus: check visually for protruding loops beyond SC envelope"
# --- C. neoformans ---
# 计算与 SC 的逐残基偏差
# (需手动检查或用 script 量化)
echo "C. neoformans: check visually for protruding loops beyond SC envelope"

# 最终叠加视图 (全部物种)
disable all
enable pred_ca
enable pred_cg
enable pred_cu
enable pred_af
enable pred_cn
enable pred_sc
set transparency, 0.3, all
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/fig4C_all_species_overlay.png, dpi=300, ray=1

echo ""
echo "=== Interface Analysis Complete ==="