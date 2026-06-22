#!/usr/bin/env python3
"""Step 3B: PAE Analysis & Heatmap — Inter-chain/intra-chain PAE patterns across species."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from pathlib import Path
from typing import Tuple, Optional

BASE_DIR = Path(__file__).resolve().parent.parent.parent
AF3_DIR = BASE_DIR / 'af3_results'
FIG_DIR = BASE_DIR / 'output_fig4' / 'figures'
FIG_DIR.mkdir(parents=True, exist_ok=True)

SPECIES_CONFIG = {
    'Sc': {'name': 'Saccharomyces_cerevisiae', 'nse5_len': 556, 'nse6_len': 464},
    'Ca': {'name': 'Candida_albicans', 'nse5_len': 686, 'nse6_len': 527},
    'Cg': {'name': 'Candida_glabrata', 'nse5_len': 554, 'nse6_len': 361},
    'Cau': {'name': 'Candidozyma_auris', 'nse5_len': 647, 'nse6_len': 530},
    'Af': {'name': 'Aspergillus_fumigatus', 'nse5_len': 556, 'nse6_len': 689},
    'Cn': {'name': 'Cryptococcus_neoformans', 'nse5_len': 719, 'nse6_len': 1421},
}

PAE_LOW, PAE_MEDIUM, PAE_HIGH = 5.0, 15.0, 30.0


def load_pae_matrix(species_code) -> Optional[Tuple]:
    """Load PAE matrix from AF3 output."""
    p = AF3_DIR / species_code / f'Fig4_{species_code}_NSE56_AF3/predicted_aligned_error.json'
    if not p.exists(): return None
    with open(p) as f: data = json.load(f)
    m = np.array(data.get('predicted_aligned_error', []))
    cfg = SPECIES_CONFIG.get(species_code, {})
    return m, cfg.get('nse5_len', len(m)//2), cfg.get('nse6_len', len(m)//2)


def plot_single_pae_heatmap(species_code, ax=None):
    """Plot PAE heatmap for a single species."""
    result = load_pae_matrix(species_code)
    if result is None: return None
    matrix, n5, n6 = result; name = SPECIES_CONFIG.get(species_code,{}).get('name', species_code)
    own_ax = ax is None
    if own_ax: fig, ax = plt.subplots(figsize=(10,8))
    colors_list = ['#2166AC','#67A9CF','#D1E5F0','#F7F7F7','#FDDBC7','#EF8A62','#B2182B']
    cmap = mcolors.LinearSegmentedColormap.from_list('pae_cmap', colors_list)
    im = ax.imshow(matrix, cmap=cmap, vmin=0, vmax=30, aspect='auto', interpolation='nearest')
    ax.axhline(y=n5-0.5, color='black', linewidth=2)
    ax.axvline(x=n5-0.5, color='black', linewidth=2)
    mid_n5, mid_n6 = n5//2, n5+n6//2
    ax.text(mid_n5, mid_n5, 'NSE5 intra', ha='center', va='center', fontsize=10, color='white', fontweight='bold', bbox=dict(boxstyle='round',facecolor='black',alpha=0.5))
    ax.text(mid_n6, mid_n6, 'NSE6 intra', ha='center', va='center', fontsize=10, color='white', fontweight='bold', bbox=dict(boxstyle='round',facecolor='black',alpha=0.5))
    ax.text(mid_n5, mid_n6, 'Inter-chain\n(NSE5-NSE6)', ha='center', va='center', fontsize=9, color='white', fontweight='bold', bbox=dict(boxstyle='round',facecolor='darkred',alpha=0.5))
    ax.text(mid_n6, mid_n5, 'Inter-chain\n(NSE6-NSE5)', ha='center', va='center', fontsize=9, color='white', fontweight='bold', bbox=dict(boxstyle='round',facecolor='darkred',alpha=0.5))
    ax.set_xlabel('Residue index'); ax.set_ylabel('Residue index')
    ax.set_title(f'{name} PAE Matrix\n(NSE5: 1-{n5}, NSE6: {n5+1}-{n5+n6})', fontsize=11)
    cbar = plt.colorbar(im, ax=ax, shrink=0.8); cbar.set_label('PAE (A)')
    if own_ax:
        plt.tight_layout(); out = FIG_DIR / f'step3b_pae_{species_code}.png'
        fig.savefig(out, dpi=250, bbox_inches='tight'); plt.close(); print(f'Saved: {out}')
    return matrix


def analyze_interface_pae(species_code) -> dict:
    """Analyze inter-chain PAE specifically for NSE5-NSE6 interface."""
    result = load_pae_matrix(species_code)
    if result is None: return {}
    matrix, n5, n6 = result
    ic = matrix[n5:, :n5]; ic_sym = matrix[:n5, n5:]; ic_avg = (ic + ic_sym.T)/2.0
    return {'species': species_code, 'inter_chain_mean': round(float(np.mean(ic_avg)),2),
        'inter_chain_median': round(float(np.median(ic_avg)),2),
        'inter_chain_min': round(float(np.min(ic_avg)),2),
        'inter_chain_max': round(float(np.max(ic_avg)),2),
        'pct_interface_low_pae': round(100*float(np.mean(ic_avg<PAE_LOW)),1),
        'pct_interface_high_pae': round(100*float(np.mean(ic_avg>PAE_HIGH)),1),
        'nse5_intra_mean': round(float(np.mean(matrix[:n5,:n5])),2),
        'nse6_intra_mean': round(float(np.mean(matrix[n5:,n5:])),2)}


def main():
    print("\nGenerating individual PAE heatmaps...")
    for code in ['Sc','Ca','Cg','Cau','Af','Cn']: plot_single_pae_heatmap(code)
    print("\nGenerating combined PAE grid...")
    fig, axes = plt.subplots(2,3, figsize=(24,14)); axes = axes.flatten()
    for idx, code in enumerate(['Sc','Ca','Cg','Cau','Af','Cn']): plot_single_pae_heatmap(code, ax=axes[idx])
    plt.suptitle('Figure 4 — PAE Matrices Across Fungal Species\n(NSE5-NSE6 Heterodimers)', fontsize=15, fontweight='bold', y=1.01)
    plt.tight_layout(); out_grid = FIG_DIR / 'step3b_pae_all_species_grid.png'
    fig.savefig(out_grid, dpi=250, bbox_inches='tight'); print(f'Grid saved: {out_grid}')
    plt.close()
    print("\nAnalyzing interface PAE...")
    interface_stats = []
    for code in ['Sc','Ca','Cg','Cau','Af','Cn']:
        s = analyze_interface_pae(code)
        if s: interface_stats.append(s)
    if interface_stats:
        fig2, (ax1, ax2) = plt.subplots(1,2, figsize=(14,5))
        labels = [s['species'] for s in interface_stats]; x = np.arange(len(labels))
        means = [s['inter_chain_mean'] for s in interface_stats]
        cb = ['#2ecc71' if m < PAE_LOW else '#f39c12' if m < PAE_MEDIUM else '#e74c3c' for m in means]
        bars = ax1.bar(x, means, color=cb, edgecolor='black', alpha=0.85)
        ax1.axhline(y=PAE_LOW, color='green', ls=':', lw=1.5, label=f'Good (<{PAE_LOW} A)')
        ax1.axhline(y=PAE_HIGH, color='red', ls=':', lw=1.5, label=f'Poor (>{PAE_HIGH} A)')
        ax1.set_xticks(x); ax1.set_xticklabels(labels); ax1.set_ylabel('Mean Inter-chain PAE (A)')
        ax1.set_title('NSE5-NSE6 Interface Confidence'); ax1.legend(fontsize=8)
        for b,v in zip(bars,means): ax1.text(b.get_x()+b.get_width()/2., v+0.3, f'{v:.1f}', ha='center', va='bottom', fontsize=9)
        n5i = [s['nse5_intra_mean'] for s in interface_stats]
        n6i = [s['nse6_intra_mean'] for s in interface_stats]; w = 0.35
        ax2.bar(x-w/2, n5i, w, label='NSE5 intra', color='#e74c3c', alpha=0.8)
        ax2.bar(x+w/2, n6i, w, label='NSE6 intra', color='#3498db', alpha=0.8)
        ax2.set_xticks(x); ax2.set_xticklabels(labels); ax2.set_ylabel('Mean Intra-chain PAE (A)')
        ax2.set_title('Intra-chain Confidence (NSE5 vs NSE6)'); ax2.legend()
        plt.suptitle('Figure 4 — PAE Summary Comparison Across Species', fontsize=13, fontweight='bold')
        plt.tight_layout(); oc = FIG_DIR / 'step3b_pae_comparison.png'
        fig2.savefig(oc, dpi=250, bbox_inches='tight'); print(f'Comparison chart: {oc}')
        plt.close(); jp = FIG_DIR / 'step3b_pae_statistics.json'; jp.write_text(json.dumps(interface_stats, indent=2)); print(f'Statistics: {jp}')


if __name__ == '__main__': main()
