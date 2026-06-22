# ====================================================================
# PyMOL Script: Figure 4 - Main Publication Render
# Layout: Multi-panel (A: reference, B: overlay, C: pLDDT, D: interface)
# Color scheme: Vasso Fig 1 (NSE5 warm, NSE6 cool)
# Usage: pymol -cq step4_figure4_render.pml
# ====================================================================

# Global Settings (Publication Quality)
set bg_color, white; set ray_opaque_background, on; set ray_shadows, on
set ray_trace_mode, 1; set antialias, 3; set cartoon_transparency, 0.0
set cartoon_smooth_loops, 1; set ribbon_width, 2.5; set val_size, 0.5
set sphere_scale, 0.3; set stick_radius, 0.15; set label_size, 12; set label_font_id, 6
reinitialize

# === PANEL A: Reference Structure (PDB 7SDE) ===
fetch 7Sde, type=pdb, async=0, zoom=0
hide everything, 7Sde; show cartoon, 7Sde
select nse5_ref, chain A and 7Sde; select nse6_ref, chain B and 7Sde
color tv_red, nse5_ref; color tv_blue, nse6_ref
show spheres, (nse5_ref and resi 1-30); set sphere_transparency, 0.3, (nse5_ref and resi 1-30)
orient; turn x, -15; turn y, 25; zoom 7Sde, complete=1, buffer=2
# ray 2400,2000; png output_fig4/figures/fig4_panelA_reference.png, dpi=300, ray=1

# === PANEL B: Multi-Species Overlay (NSE6-Core Aligned) ===
# load ../af3_results/Ca/Fig4_Ca_NSE56_AF3/predicted_structure.pdb, pred_ca
# hide everything, pred_ca; show cartoon, pred_ca
# load ../af3_results/Cg/Fig4_Cg_NSE56_AF3/predicted_structure.pdb, pred_cg
# hide everything, pred_cg; show cartoon, pred_cg
# load ../af3_results/Cau/Fig4_Cau_NSE56_AF3/predicted_structure.pdb, pred_cau
# hide everything, pred_cau; show cartoon, pred_cau
# load ../af3_results/Af/Fig4_Af_NSE56_AF3/predicted_structure.pdb, pred_af
# hide everything, pred_af; show cartoon, pred_af
# load ../af3_results/Cn/Fig4_Cn_NSE56_AF3/predicted_structure.pdb, pred_cn
# hide everything, pred_cn; show cartoon, pred_cn

# color #F39C12, (pred_ca and chain A)  # NSE5 warm
# color #2980B9, (pred_ca and chain B)  # NSE6 cool
# color #E67E22, (pred_cg and chain A)  # NSE5 warm
# color #1ABC9C, (pred_cg and chain B)  # NSE6 cool
# color #D35400, (pred_cau and chain A)  # NSE5 warm
# color #16A085, (pred_cau and chain B)  # NSE6 cool
# color #C0392B, (pred_af and chain A)  # NSE5 warm
# color #27AE60, (pred_af and chain B)  # NSE6 cool
# color #922B21, (pred_cn and chain A)  # NSE5 warm
# color #1F618D, (pred_cn and chain B)  # NSE6 cool

# Alignment (NSE6-core anchor strategy)
# align pred_ca//B, nse6_ref//CA, cycles=0
# align pred_cg//B, nse6_ref//CA, cycles=0
# align pred_cau//B, nse6_ref//CA, cycles=0
# align pred_af//B, nse6_ref//CA, cycles=0
# align pred_cn//B and resi 700+, nse6_ref//CA, cycles=0  # core-only for Cn
# enable pred_ca, pred_cg, pred_cau, pred_af, pred_cn
# set cartoon_transparency, 0.3, pred_*
orient; turn x, -20; turn y, 15; zoom 7Sde, complete=1, buffer=3
# ray 2800,2000; png output_fig4/figures/fig4_panelB_overlay.png, dpi=300, ray=1

# === PANEL C: pLDDT-Colored Confidence Map ===
# disable pred_*; enable sc_af3
# @pymol.scripting.run_python("""
import json; from pymol import cmd
# conf_file = "../af3_results/Sc/Fig4_Sc_NSE56_AF3/confidence_scores.json"
# try:
#     with open(conf_file) as f: conf = json.load(f)
#     for ci in conf.get("chain_confidence_scores", []):
#         cid = ci.get("chain_id", "")
#         for i, plddt in enumerate(ci.get("residue_confidence_scores", [])):
#             cmd.alter("sc_af3 and chain " + cid + " and resi " + str(i+1), "b=%f" % plddt)
#     cmd.spectrum("b", selection="sc_af3", minimum=50, maximum=100, palette="blue_white_red")
# except Exception as e:
#     print(f"[WARN] Could not load pLDDT: {{e}}")
# """)
orient; # ray 2400,2000; png output_fig4/figures/fig4_panelC_plddt.png, dpi=300, ray=1

# === PANEL D: Interface Close-Up with Conservation ===
# select iface_region, (byres (chain A within 5 of chain B) or byres (chain B within 5 of chain A)) and 7Sde
# show sticks, iface_region; set stick_radius, 0.2, iface_region
# hide cartoon, (not iface_region) and 7Sde; set cartoon_transparency, 0.7, 7Sde
# color firebrick, cons_high; color orange, cons_med; color yellow, cons_low
# center iface_region; zoom iface_region, buffer=6; turn x, 10; turn y, -20
# ray 2400,2000; png output_fig4/figures/fig4_panelD_interface.png, dpi=300, ray=1
