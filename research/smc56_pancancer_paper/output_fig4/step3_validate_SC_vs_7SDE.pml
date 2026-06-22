# ======================================================================
#  PyMOL Validation: SC AF3 vs PDB 7SDE
#  对齐策略: NSE6 core domain 锚点对齐
#  用法: pymol -cq step3_validate_SC_vs_7SDE.pml
# ======================================================================

# -- 加载结构 --
load /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/AF3_S_cerevisiae_predicted.pdb, af3_pred
load 7SDE.pdb, ref_7sde

# -- 预处理 --
remove solvent
remove hydrogens
remove (resn HOH)

# -- 确认 Chain 信息 --
echo "=== AF3 预测 Chains ==="
print "AF3 chains:", get_chains(af3_pred)
echo "=== PDB 7SDE Chains ==="
print "7SDE chains:", get_chains(ref_7sde)

# ==================================================================
#  核心对齐策略: NSE6 (chain B) core domain 作为锚点
# ==================================================================
#
#  NSE6 core 定义:
#    - 排除 N端 (~1-50) 和 C端 无序/低复杂度区域
#    - 排除内部超长 loop (>15aa 无二级结构)
#    - 保留: 与 NSE5 形成界面的核心 beta-sheet + alpha-helices
#
#  实现方式: 使用 pLDDT>70 区域作为 core proxy
#           或手动指定残基范围 (需根据实际结构调整)


# -- 方案 A: NSE6 high-confidence region 对齐 --
# 选择 pLDDT > 70 的 NSE6 残基作为核心锚点
select nse6_core_pred, af3_pred and chain B and b>70
select nse6_core_ref,  ref_7sde and chain <NSE6_CHAIN> and b>70

# NSE6 core 对齐
align nse6_core_pred, nse6_core_ref, cycles=0, object=aln_nse6core
print "NSE6-core alignment RMSD:", rms_cur(aln_nse6core, ref_7sde)

# -- 方案 B: 全局叠合 (对比参照) --
align af3_pred, ref_7sde, cycles=0, object=aln_global
print "Global alignment RMSD:", rms_cur(aln_global, ref_7sde)

# -- 分亚基 RMSD 报告 --
# NSE5 (在 NSE6-core 对齐框架下)
select nse5_pred, af3_pred and chain A
select nse5_ref,  ref_7sde and chain <NSE5_CHAIN>
rms_cur nse5_pred, nse5_ref

# NSE6 (core region only)
rms_cur nse6_core_pred, nse6_core_ref

# -- pLDDT 分析 --
alter af3_pred, b=b
spectrum b, blue_white_red, minimum=50, maximum=100, selection=af3_pred

# pLDDT 统计
select hi,  af3_pred and b>90
select med, af3_pred and b>70 and b<90
select lo,  af3_pred and b>50 and b<70
select vlo, af3_pred and b<50

echo ""
echo "=== pLDDT 置信度统计 ==="
echo "Very High (>90):  " + count_atoms(hi)
echo "High (70-90):      " + count_atoms(med)
echo "Low (50-70):       " + count_atoms(lo)
echo "Very Low (<50):    " + count_atoms(vlo)

# 按 NSE5 / NSE6 分别统计
select hi_nse5,  af3_pred and chain A and b>90
select med_nse5, af3_pred and chain A and b>70 and b<90
select lo_nse5,  af3_pred and chain A and b>50 and b<70
echo ""
echo "--- NSE5 (NSMCE3) ---"
echo "High conf: " + (count_atoms(hi_nse5)+count_atoms(med_nse5)) + " / " + count_atoms(af3_pred and chain A)

select hi_nse6,  af3_pred and chain B and b>90
select med_nse6, af3_pred and chain B and b>70 and b<90
select lo_nse6,  af3_pred and chain B and b>50 and b<70
echo "--- NSE6 (NSMCE4) ---"
echo "High conf: " + (count_atoms(hi_nse6)+count_atoms(med_nse6)) + " / " + count_atoms(af3_pred and chain B)

# -- 可视化输出 --
bg_color white
set cartoon_transparency, 0.3
show cartoon, af3_pred
color atomic, ref_7sde; set cartoon_transparency, 0.5, ref_7sde

png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/validation_SC_AF3_vs_7SDE.png, dpi=300, ray=1
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/validation_SC_pLDDT.png, dpi=300, ray=1

# -- 单独 NSE6 core 视角 --
disable all
enable aln_nse6core
center nse6_core_pred
zoom nse6_core_pred, buffer=1
png /Users/mingsmacbook/Desktop/20260604Test/output_fig4/figures/validation_NSE6_core_alignment.png, dpi=300, ray=1

# -- 保存叠合坐标 --
save /Users/mingsmacbook/Desktop/20260604Test/output_fig4/af3_results/SC_superposed_nse6core.pdb, af3_pred

echo ""
echo "=== 验证完成 ==="
echo "关键检查项:"
echo "  1. NSE6-core RMSD (预期 < 2.0 Å)"
echo "  2. NSE5 在 NSE6-core 对齐后的偏差 (预期 < 3.0 Å)"
echo "  3. 二聚体界面几何是否合理"
echo "  4. pLDDT: 核心 >70, 界面 >60"