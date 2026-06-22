#!/usr/bin/env python3
"""Step 3: pLDDT Distribution Plot — Per-species histograms + summary statistics."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from typing import Optional

BASE_DIR = Path(__file__).resolve().parent.parent.parent
AF3_DIR = BASE_DIR / 'af3_results'
FIG_DIR = BASE_DIR / 'output_fig4' / 'figures'
FIG_DIR.mkdir(parents=True, exist_ok=True)

SPECIES_COLORS = {
    'Sc': '#3498DB',
    'Ca': '#2980B9',
    'Cg': '#1ABC9C',
    'Cau': '#16A085',
    'Af': '#27AE60',
    'Cn': '#1F618D',
}
SPECIES_NAMES = {
    'Sc': 'Saccharomyces_cerevisiae',
    'Ca': 'Candida_albicans',
    'Cg': 'Candida_glabrata',
    'Cau': 'Candidozyma_auris',
    'Af': 'Aspergillus_fumigatus',
    'Cn': 'Cryptococcus_neoformans',
}

def load_plddt(species_code):
    """Load pLDDT scores from AF3 confidence JSON."""
    p = AF3_DIR / species_code / f'Fig4_{species_code}_NSE56_AF3/confidence_scores.json'
    if not p.exists(): return None
    with open(p) as f: conf = json.load(f)
    vals = []
    for ci in conf.get('chain_confidence_scores', []):
        vals.extend(ci.get('residue_confidence_scores', []))
    return np.array(vals)


def plot_distributions():
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    axes = axes.flatten()
    stats_summary = []
    for idx, code in enumerate(['Sc','Ca','Cg','Cau','Af','Cn']):
        ax = axes[idx]; plddt = load_plddt(code)
        if plddt is None:
            ax.text(0.5, 0.5, f"{code}\nNo data yet", ha="center", va="center", fontsize=14)
            ax.set_title(SPECIES_NAMES.get(code, code)); continue
        bins = np.arange(0, 105, 5); counts, _, patches = ax.hist(
            plddt, bins=bins, color=SPECIES_COLORS.get(code,'steelblue'), edgecolor='white', alpha=0.85)
        ax.axvline(x=80, color='green', ls='--', lw=1.5, label='>80 good')
        ax.axvline(x=50, color='red', ls='--', lw=1.5, label='<50 poor')
        mean_val = np.mean(plddt); median_val = np.median(plddt)
        pct_above_80 = 100*np.mean(plddt > 80); pct_below_50 = 100*np.mean(plddt < 50)
        stats_summary.append({'species': code, 'mean': round(float(mean_val),1),
            'median': round(float(median_val),1), 'pct_gt80': round(pct_above_80,1),
            'pct_lt50': round(pct_below_50,1), 'n_residues': len(plddt)})
        ax.set_xlabel('pLDDT Score'); ax.set_ylabel('Residue Count')
        ax.set_title(f"{SPECIES_NAMES.get(code, code)}\nmean={mean_val:.1f}, %>80={pct_above_80:.0f}%", fontsize=11)
        ax.legend(fontsize=8); ax.set_xlim(0,105)
    plt.suptitle('Figure 4 — Per-Species pLDDT Distribution (AF3 Predictions)', fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    out = FIG_DIR / 'step3_plddt_distribution.png'; fig.savefig(out, dpi=300, bbox_inches='tight')
    print(f"Saved: {out}")
    plt.close()
    sp = FIG_DIR / 'step3_plddt_statistics.json'; sp.write_text(json.dumps(stats_summary, indent=2))
    print(f"Stats: {sp}")


if __name__ == '__main__': plot_distributions()
