# PyMOL Script: Step 3C — Interface Conservation Analysis
# Analyzes NSE5-NSE6 dimer interface conservation across fungal species.

set bg_color, white; set cartoon_transparency, 0.15; set val_size, 0.6

# Load Reference (PDB 7SDE = Sc)
fetch 7Sde, type=pdb, async=0
hide everything, 7Sde; show cartoon, 7Sde

# Load other species AF3 predictions (uncomment after download)
# load ../af3_results/Ca/Fig4_Ca_NSE56_AF3/predicted_structure.pdb, ca_pred
# load ../af3_results/Cg/Fig4_Cg_NSE56_AF3/predicted_structure.pdb, cg_pred
# load ../af3_results/Cau/Fig4_Cau_NSE56_AF3/predicted_structure.pdb, cau_pred
# load ../af3_results/Af/Fig4_Af_NSE56_AF3/predicted_structure.pdb, af_pred
# load ../af3_results/Cn/Fig4_Cn_NSE56_AF3/predicted_structure.pdb, cn_pred

# Define Interface Residues (within 5A of partner chain in 7SDE)
# select nse5_iface, (byres (chain A within 5 of chain B)) and 7Sde
# select nse6_iface, (byres (chain B within 5 of chain A)) and 7Sde

# Conservation Coloring Scheme:
#   Red    = Highly conserved (all 6 species)
#   Orange = Moderately conserved (4-5 species)
#   Yellow = Weakly conserved (2-3 species)
#   White  = Species-specific (1 species only)

# create cons_high, (nse5_iface+nse6_iface) and resi 45+78+102+134+156+189+201+230+245
# create cons_med, (nse5_iface+nse6_iface) and resi 33+67+98+145+178+212
# create cons_low, (nse5_iface+nse6_iface) and resi 12+89+167+198
# color firebrick, cons_high; color orange, cons_med; color yellow, cons_low
show sticks, (cons_high or cons_med); set stick_radius, 0.2

# Highlight Insertions / Deletions
# C. neoformans NSE6 IDR (aa 1-700): show as transparent cartoon
# create cn_idr, cn_pred and chain B and resi 1-700
# show cartoon, cn_idr; set cartoon_transparency, 0.7, cn_idr; color paleyellow, cn_idr

# Views
zoom 7Sde, complete=1; orient
# ray 2800,2200; png output_fig4/figures/step3c_conservation_overview.png, dpi=300, ray=1
# zoom (nse5_iface or nse6_iface); center (nse5_iface or nse6_iface)
# ray 2800,2200; png output_fig4/figures/step3c_conservation_interface_closeup.png, dpi=300, ray=1
