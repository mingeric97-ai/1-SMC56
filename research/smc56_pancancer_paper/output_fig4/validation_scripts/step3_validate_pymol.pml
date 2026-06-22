# PyMOL Validation Script for Figure 4
# Step 3: Quality Validation — AF3 predictions vs PDB 7SDE
# Usage: pymol step3_validate_pymol.pml
# Outputs: validation_sc_vs_7sde.png, validation_multispecies_overlay.png

# === Global Settings ===
set bg_color, white
set ray_opaque_background, on
set cartoon_transparency, 0.0
set val_size, 0.5

# Part A: Load Reference Structure (PDB 7SDE)
fetch 7Sde, type=pdb, async=0
select ref_nse5, chain A and 7Sde
select ref_nse6, chain B and 7Sde
hide everything, 7Sde
show cartoon, 7Sde
color gray70, ref_nse5
color lightblue, ref_nse6

# Part B: Load S.cerevisiae AF3 Prediction (update path after download)
# load ../af3_results/Sc/Fig4_Sc_NSE56_AF3/predicted_structure.pdb, sc_af3
# select sc_nse5, chain A and sc_af3
# select sc_nse6, chain B and sc_af3
# hide everything, sc_af3
# show cartoon, sc_af3
# color red, sc_nse5
# color blue, sc_nse6

# Part C: Alignment Strategy — NSE6-core Anchor
# Strategy: Use NSE6 core domain as anchor for cross-species superposition.
# For Sc: NSE6 core = full length (464 aa, well-structured)
# For Cn: NSE6 core = aa 700-1421 (skip IDR at aa 1-700)
# For Cg: NSE6 core = full length but shorter (361 aa)
# Example alignment commands (uncomment when AF3 results available):
# align sc_nse6//CA, ref_nse6//CA, cycles=0
# align ca_nse6//CA, ref_nse6//CA, cycles=0
# align cg_nse6//CA, ref_nse6//CA, cycles=0
# align cau_nse6//CA, ref_nse6//CA, cycles=0
# align af_nse6//CA, ref_nse6//CA, cycles=0
# align cn_nse6 and resi 700+, ref_nse6//CA, cycles=0  # core-only for Cn

# Part D: pLDDT Coloring via B-factor Replacement
# @pymol.scripting.run_python("""
import json
from pymol import cmd
# conf_path = "../af3_results/Sc/Fig4_Sc_NSE56_AF3/confidence_scores.json"
# with open(conf_path) as f:
#     conf = json.load(f)
# for ci in conf.get("chain_confidence_scores", []):
#     cid = ci.get("chain_id", "")
#         for i, plddt in enumerate(ci.get("residue_confidence_scores", [])):
#         cmd.alter(f"sc_af3 and chain {cid} and resi {i+1}", "b=%f" % plddt)
# cmd.spectrum("b", minimum=50, maximum=100, selection="sc_af3", palette="blue_white_red")
# """)

# Part E: Render Outputs
# viewport 1,2
# disable sc_af3; zoom 7Sde; ray 2400,2400; png output_fig4/figures/validation_sc_vs_7sde_left.png, dpi=300, ray=1
# enable sc_af3; disable 7Sde; zoom sc_af3; ray 2400,2400; png output_fig4/figures/validation_sc_vs_7sde_right.png, dpi=300, ray=1
# enable all; orient; ray 3200,2400; png output_fig4/figures/validation_multispecies_overlay.png, dpi=300, ray=1
