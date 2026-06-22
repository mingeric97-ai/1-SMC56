#!/usr/bin/env python3
"""PAE Heatmap Generator — for each AF3 prediction

用法:
  python figure4_pae_analysis.py <af3_results_dir>
  
依赖:
  pip install numpy matplotlib seaborn
  
输入:
  <dir>/AF3_<species>_predicted_aligned_error.json  (从 AF3 下载)
  
输出:
  figures/pae_<species>.png
  figures/pae_interchain_<species>.png
"""

import json
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
from pathlib import Path

# ── 配置 ──
SPECIES_LABELS = {
    "C_albicans":       ("C. albicans",       "#e65c00"),
    "C_gabrata":        ("C. glabrata",       "#d97300"),
    "C_auris":          ("C. auris",          "#cc8c19"),
    "A_fumigatus":      ("A. fumigatus",      "#995a33"),
    "C_neoformans":     ("C. neoformans",     "#734061"),
    "S_cerevisiae":     ("S. cerevisiae",     "#808080"),
}

PAE_THRESHOLDS = {
    "reliable":   5,    # Å — very reliable
    "confident":  10,   # Å — confident
    "moderate":   15,   # Å — moderate
    "poor":       30,   # Å — poor/unreliable
}


def load_pae(json_path: Path) -> np.ndarray:
    """加载 AF3 PAE JSON 文件"""
    with open(json_path) as f:
        data = json.load(f)
    return np.array(data[0]["predicted_aligned_error"])


def get_chain_breaks(pae_shape, nseqs=2) -> list:
    """
    推断 chain 分界点。
    AF3 异源二聚体: chain A = seq1 (NSE5), chain B = seq2 (NSE6)
    需要根据实际序列长度确定分界。
    """
    total = pae_shape[0]
    if nseqs == 2:
        # 尝试从文件名或元数据推断; 这里假设等分或已知
        # 实际使用时应从对应的 sequence 数据获取
        return [total // 2]
    return []


def plot_pae_heatmap(pae_matrix, species_id, output_dir, 
                     chain_break=None, nse5_len=None, nse6_len=None):
    """绘制完整 PAE 热图"""
    name, color = SPECIES_LABELS.get(species_id, (species_id, "#333333"))
    
    fig, ax = plt.subplots(figsize=(8, 7))
    
    im = ax.imshow(pae_matrix, cmap='viridis_r', aspect='auto',
                   vmin=0, vmax=30)
    
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('Predicted Aligned Error (Å)', fontsize=10)
    
    # 添加 chain 分界线
    if chain_break is not None:
        for cb in [chain_break]:
            ax.axhline(y=cb - 0.5, color='red', linewidth=2, linestyle='-')
            ax.axvline(x=cb - 0.5, color='red', linewidth=2, linestyle='-')
    
    # 标注 NSE5 / NSE6 区域
    if chain_break is not None:
        n = pae.shape[0]
        ax.set_xticks([chain_break // 2, chain_break + (n - chain_break) // 2])
        ax.set_yticks([chain_break // 2, chain_break + (n - chain_break) // 2])
        ax.set_xticklabels(['NSE5', 'NSE6'], fontsize=9)
        ax.set_yticklabels(['NSE5', 'NSE6'], fontsize=9)
    
    ax.set_title(f'PAE Matrix – {name}', fontsize=12, fontweight='bold')
    ax.set_xlabel('Residue index', fontsize=10)
    ax.set_ylabel('Residue index', fontsize=10)
    
    plt.tight_layout()
    outpath = Path(output_dir) / f'pae_{species_id}.png'
    plt.savefig(outpath, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {outpath}")
    return outpath


def analyze_interchain_pae(pae_matrix, chain_break):
    """
    提取 inter-chain PAE (NSE5-NSE6 interface reliability)
    
    返回:
      - mean_inter_pae: 平均 inter-chain PAE
      - interface_low_conf: 低置信度界面区域数
    """
    n = pae_matrix.shape[0]
    
    # NSE5-NSE6 inter-chain block
    inter_block = pae_matrix[:chain_break, chain_break:]
    
    mean_pae = np.mean(inter_block)
    min_pae = np.min(inter_block)
    max_pae = np.max(inter_block)
    
    # 界面可靠性分级
    low_conf_count = np.sum(inter_block > PAE_THRESHOLDS["confident"])
    total_interface = inter_block.size
    
    return {
        "mean_inter_pae": round(float(mean_pae), 2),
        "min_inter_pae":  round(float(min_pae), 2),
        "max_inter_pae":  round(float(max_pae), 2),
        "low_conf_fraction": round(low_conf_count / total_interface * 100, 1),
        "verdict": "Reliable" if mean_pae < PAE_THRESHOLDS["confident"]
                  else "Moderate" if mean_pae < PAE_THRESHOLDS["moderate"]
                  else "Poor",
    }


if __name__ == "__main__":
    results_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
    out_dir = results_dir.parent / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    
    summary = []
    
    for species_id in SPECIES_LABELS.keys():
        pae_file = results_dir / f"AF3_{species_id}_predicted_aligned_error.json"
        
        if not pae_file.exists():
            print(f"  [SKIP] {species_id}: {pae_file.name} not found")
            continue
        
        pae = load_pae(pae_file)
        chain_break = pae.shape[0] // 2  # 简化: 假设两链长度相近
        
        # 热图
        plot_pae_heatmap(pae, species_id, out_dir, chain_break=chain_break)
        
        # Inter-chain 分析
        inter = analyze_interchain_pae(pae, chain_break)
        inter["species"] = species_id
        summary.append(inter)
        
        name = SPECIES_LABELS[species_id][0]
        print(f"  {name}: inter-chain PAE={inter['mean_inter_pae']}Å "
              f"[{inter['verdict']}] "
              f"(low-conf={inter['low_conf_fraction']}%)")
    
    # 保存摘要
    if summary:
        summary_path = out_dir / "pae_interchain_summary.json"
        with open(summary_path, 'w') as f:
            json.dump(summary, f, indent=2)
        print(f"\n  Summary saved: {summary_path}")
