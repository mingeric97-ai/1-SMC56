#!/usr/bin/env python3
"""Figure 4 辅助统计图表: pLDDT 分布 + RMSD 对比"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')

# ── 配置 ──
plt.rcParams.update({
    'font.family': 'Arial',
    'font.size': 10,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'axes.linewidth': 1.0,
})

SPECIES_NAMES = [
    ('C_albicans', 'C. albicans', '#e65c00'),
    ('C_gabrata', 'C. glabrata', '#d97300'),
    ('C_auris', 'C. auris', '#cc8c19'),
    ('A_fumigatus', 'A. fumigatus', '#995a33'),
    ('C_neoformans', 'C. neoformans', '#734061'),
    ('S_cerevisiae', 'S. cerevisiae', '#808080'),
]

# pLDDT 色标定义
PLDDT_COLORS = {
    'very_high': '#00008B',  # 深蓝 >90
    'high':      '#4169E1',  # 70-90
    'medium':    '#FFD700',  # 50-70
    'low':       '#FF4500',  # <50
}


def plot_plddt_histogram(plddt_values, species_name, output_path):
    """绘制单物种 pLDDT 分布直方图"""
    fig, ax = plt.subplots(figsize=(5, 3.5))
    
    bins = [0, 50, 70, 90, 100]
    colors = ['#FF4500', '#FFD700', '#4169E1', '#00008B']
    
    counts, edges, patches = ax.hist(plddt_values, bins=bins, edgecolor='white', linewidth=0.8)
    
    for patch, color in zip(patches, colors):
        patch.set_facecolor(color)
    
    total = len(plddt_values)
    ax.set_xlabel('pLDDT Score')
    ax.set_ylabel('Residue Count')
    ax.set_title(f'{species_name} – pLDDT Distribution')
    
    # 添加百分比标注
    for i, (count, patch) in enumerate(zip(counts, patches)):
        pct = count / total * 100
        if pct > 1:
            ax.text(patch.get_x() + patch.get_width()/2., patch.get_height() + 0.5,
                   f'{pct:.1f}%', ha='center', va='bottom', fontsize=8)
    
    # 添加阈值线
    ax.axvline(x=70, color='gray', linestyle='--', alpha=0.5, linewidth=0.8)
    ax.axvline(x=50, color='gray', linestyle=':', alpha=0.5, linewidth=0.8)
    
    # 图例
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#00008B', label='Very High (>90)'),
        Patch(facecolor='#4169E1', label='High (70-90)'),
        Patch(facecolor='#FFD700', label='Medium (50-70)'),
        Patch(facecolor='#FF4500', label='Low (<50)'),
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=7)
    
    plt.tight_layout()
    plt.savefig(output_path, bbox_inches='tight')
    plt.close()


def plot_rmsd_comparison(rmsd_dict, output_path):
    """绘制跨物种 RMSD 对比柱状图 (vs S. cerevisiae)"""
    fig, ax = plt.subplots(figsize=(7, 4))
    
    species_ids = list(rmsd_dict.keys())
    rmsd_vals = [rmsd_dict[s] for s in species_ids]
    bar_colors = [dict(SPECIES_NAMES)[s] for s in species_ids]
    
    bars = ax.bar(range(len(species_ids)), rmsd_vals, color=bar_colors, edgecolor='black', linewidth=0.5)
    
    ax.set_xticks(range(len(species_ids)))
    ax.set_xticklabels([dict(SPECIES_NAMES)[s][1] for s in species_ids], rotation=30, ha='right')
    ax.set_ylabel('RMSD to S. cerevisiae (Å)')
    ax.set_title('Figure 4: Cross-species Structural Divergence of NSE5–NSE6')
    
    # 标注数值
    for bar, val in zip(bars, rmsd_vals):
        ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 0.02,
               f'{val:.2f}', ha='center', va='bottom', fontsize=8)
    
    # 参考线
    ax.axhline(y=2.0, color='green', linestyle='--', alpha=0.5, label='Good (<2Å)')
    ax.axhline(y=4.0, color='red', linestyle='--', alpha=0.5, label='Poor (>4Å)')
    ax.legend(fontsize=8)
    
    ax.set_ylim(0, max(rmsd_vals) * 1.2 + 0.5)
    plt.tight_layout()
    plt.savefig(output_path, bbox_inches='tight')
    plt.close()


if __name__ == "__main__":
    # 示例用法 (需替换为实际解析的 pLDDT 数据)
    import sys
    print("Usage: python figure4_stats.py <af3_results_dir>")
    print("This script needs actual AF3 output files to generate real plots.")
    print("Run after obtaining all 6 AF3 predictions.")
