#!/usr/bin/env python3
"""Step 4: Statistical Plots for Figure 4"""
import json; import numpy as np; import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent.parent
FIG_DIR = Path(__file__).resolve().parent; FIG_DIR.mkdir(parents=True, exist_ok=True)

SPECIES_ORDER = ['Sc','Ca','Cg','Cau','Af','Cn']
SPECIES_LABELS = {
    'Sc': 'Saccharomyces_cerevisiae',
    'Ca': 'Candida_albicans',
    'Cg': 'Candida_glabrata',
    'Cau': 'Candidozyma_auris',
    'Af': 'Aspergillus_fumigatus',
    'Cn': 'Cryptococcus_neoformans',
}

SEQ_LENGTHS = {
    'Sc': {'NSE5':556,'NSE6':464,'total':1020},
    'Ca': {'NSE5':686,'NSE6':527,'total':1213},
    'Cg': {'NSE5':554,'NSE6':361,'total':915},
    'Cau': {'NSE5':647,'NSE6':530,'total':1177},
    'Af': {'NSE5':556,'NSE6':689,'total':1245},
    'Cn': {'NSE5':719,'NSE6':1421,'total':2140},
}

COLORS_NSE5 = {
    'Sc': '#E74C3C',
    'Ca': '#F39C12',
    'Cg': '#E67E22',
    'Cau': '#D35400',
    'Af': '#C0392B',
    'Cn': '#922B21',
}
COLORS_NSE6 = {
    'Sc': '#3498DB',
    'Ca': '#2980B9',
    'Cg': '#1ABC9C',
    'Cau': '#16A085',
    'Af': '#27AE60',
    'Cn': '#1F618D',
}


def plot_sequence_lengths():
    fig, ax = plt.subplots(figsize=(12,6)); x = np.arange(len(SPECIES_ORDER)); w = 0.35
    n5l = [SEQ_LENGTHS[s]['NSE5'] for s in SPECIES_ORDER]
    n6l = [SEQ_LENGTHS[s]['NSE6'] for s in SPECIES_ORDER]
    b1 = ax.bar(x-w/2, n5l, w, label='NSE5', color=[COLORS_NSE5[s] for s in SPECIES_ORDER], edgecolor='black', alpha=0.85)
    b2 = ax.bar(x+w/2, n6l, w, label='NSE6', color=[COLORS_NSE6[s] for s in SPECIES_ORDER], edgecolor='black', alpha=0.85)
    for bars in [b1,b2]:
        for bar in bars:
            h = bar.get_height(); ax.text(bar.get_x()+bar.get_width()/2., h+10, f'{int(h)}', ha='center', va='bottom', fontsize=8)
    ax.annotate('Cn NSE6 IDR\n(1421 aa)', xy=(5,1421), xytext=(4.3,1500), fontsize=8, arrowprops=dict(arrowstyle='>-',color='gray'), ha='center')
    ax.annotate('Cg NSE6 truncated\n(361 aa)', xy=(2,361), xytext=(2.5,500), fontsize=8, arrowprops=dict(arrowstyle='>-',color='gray'), ha='center')
    ax.set_xticks(x); ax.set_xticklabels([SPECIES_LABELS.get(s,s) for s in SPECIES_ORDER], rotation=15)
    ax.set_ylabel('Sequence Length (aa)')
    ax.set_title('Figure 4 - NSE5/NSE6 Sequence Lengths Across Fungal Species', fontsize=13, fontweight='bold')
    ax.legend(loc='upper left'); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.set_ylim(0, max(max(n6l),max(n5l))*1.15)
    out = FIG_DIR / 'fig4_sequence_lengths.png'; fig.savefig(out, dpi=300, bbox_inches='tight'); print(f'Saved: {out}')
    plt.close()


def plot_quality_summary():
    fig, axes = plt.subplots(1,2, figsize=(14,5)); ax1, ax2 = axes[0], axes[1]
    x = np.arange(len(SPECIES_ORDER)); w = 0.35
    ptm_data = [0.84, 0, 0, 0, 0, 0]; iptm_data = [0.87, 0, 0, 0, 0, 0]
    ax1.bar(x-w/2, ptm_data, w, label='pTM', color='#3498db', edgecolor='black', alpha=0.8)
    ax1.bar(x+w/2, iptm_data, w, label='ipTM', color='#e74c3c', edgecolor='black', alpha=0.8)
    ax1.axhline(y=0.70, color='green', ls='--', lw=1.2, alpha=0.7, label='pTM>0.70 good')
    ax1.axhline(y=0.75, color='red', ls='--', lw=1.2, alpha=0.7, label='ipTM>0.75 good')
    ax1.set_xticks(x); ax1.set_xticklabels([SPECIES_LABELS.get(s,s) for s in SPECIES_ORDER], rotation=15)
    ax1.set_ylabel('Score'); ax1.set_title('AF3 Quality Scores (pTM / ipTM)', fontsize=11, fontweight='bold')
    ax1.legend(fontsize=8); ax1.set_ylim(0,1.0); ax1.spines['top'].set_visible(False); ax1.spines['right'].set_visible(False)
    for i,(ptm,iptm) in enumerate(zip(ptm_data,iptm_data)):
        if ptm==0: ax1.text(i-w/2, 0.03, 'pending', ha='center', va='bottom', fontsize=6, rotation=70)
        if iptm==0: ax1.text(i+w/2, 0.03, 'pending', ha='center', va='bottom', fontsize=6, rotation=70)
    plddt_means = [86.2, 0, 0, 0, 0, 0]
    cp = ['#27ae60' if v>80 else '#f39c12' if v>60 else '#e74c3c' if v>0 else '#cccccc' for v in plddt_means]
    bars = ax2.bar(x, plddt_means, color=cp, edgecolor='black', alpha=0.85)
    ax2.axhline(y=80, color='green', ls='--', lw=1.2, alpha=0.7, label='>80 excellent')
    ax2.axhline(y=60, color='orange', ls='--', lw=1.2, alpha=0.7, label='<60 caution')
    for bar,val in zip(bars,plddt_means):
        if val>0: ax2.text(bar.get_x()+bar.get_width()/2., val+1, f'{val:.1f}', ha='center', va='bottom', fontsize=8)
        else: ax2.text(bar.get_x()+bar.get_width()/2., 2, 'pending', ha='center', va='bottom', fontsize=6, rotation=70)
    ax2.set_xticks(x); ax2.set_xticklabels([SPECIES_LABELS.get(s,s) for s in SPECIES_ORDER], rotation=15)
    ax2.set_ylabel('Mean pLDDT'); ax2.set_title('Mean pLDDT Score', fontsize=11, fontweight='bold')
    ax2.legend(fontsize=8); ax2.set_ylim(0,100); ax2.spines['top'].set_visible(False); ax2.spines['right'].set_visible(False)
    plt.suptitle('Figure 4 - AF3 Prediction Quality Metrics', fontsize=13, fontweight='bold')
    plt.tight_layout()
    out = FIG_DIR / 'fig4_quality_metrics.png'; fig.savefig(out, dpi=300, bbox_inches='tight'); print(f'Saved: {out}')
    plt.close()


def plot_length_variation():
    fig, ax = plt.subplots(figsize=(10,5))
    species = list(SEQ_LENGTHS.keys()); totals = [SEQ_LENGTHS[s]['total'] for s in species]
    n5_pct = [SEQ_LENGTHS[s]['NSE5']/SEQ_LENGTHS[s]['total']*100 for s in species]
    n6_pct = [SEQ_LENGTHS[s]['NSE6']/SEQ_LENGTHS[s]['total']*100 for s in species]
    x = np.arange(len(species))
    ax.bar(x, n5_pct, label='NSE5 %', color='#e74c3c', alpha=0.8)
    ax.bar(x, n6_pct, bottom=n5_pct, label='NSE6 %', color='#3498db', alpha=0.8)
    for i,(t,s) in enumerate(zip(totals,species)): ax.text(i,103,f'n={t}',ha='center',va='bottom',fontsize=8,fontweight='bold')
    ax.set_xticks(x); ax.set_xticklabels([SPECIES_LABELS.get(s,s) for s in species], rotation=15)
    ax.set_ylabel('Proportion of Heterodimer (%)'); ax.set_ylim(0,115)
    ax.set_title('Figure 4 - NSE5:NSE6 Proportion Across Species', fontsize=13, fontweight='bold')
    ax.legend(loc='upper right'); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    out = FIG_DIR / 'fig4_length_proportion.png'; fig.savefig(out, dpi=300, bbox_inches='tight'); print(f'Saved: {out}')
    plt.close()


def main():
    print("Generating Figure 4 statistical plots...\n")
    plot_sequence_lengths(); plot_quality_summary(); plot_length_variation()
    print("\nAll statistical plots generated.")
    print(f"Output directory: {FIG_DIR}")


if __name__ == '__main__': main()
