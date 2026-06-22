# PyMOL Script: Step 4 - Multi-Species Overlay
# Renders all 6 species aligned on NSE6 core domain.
set bg_color, white; set ray_opaque_background, on; set antialias, 3
set cartoon_transparency, 0.25

fetch 7Sde, type=pdb, async=0; hide everything, 7Sde; show cartoon, 7Sde; color gray80, 7Sde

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

# Apply color scheme (Vasso Fig 1): NSE5 warm, NSE6 cool
# Sc (reference): gray80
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

# Align all to NSE6 core of reference
# align pred_ca//B, 7Sde and chain B, cycles=0
# align pred_cg//B, 7Sde and chain B, cycles=0  # shorter NSE6
# align pred_cau//B, 7Sde and chain B, cycles=0
# align pred_af//B, 7Sde and chain B, cycles=0
# align pred_cn//B and resi 700+, 7Sde and chain B, cycles=0  # core-only

# Enable all for overlay view
# enable pred_ca
# enable pred_cg
# enable pred_cau
# enable pred_af
# enable pred_cn

orient; turn x, -20; turn y, 15; zoom 7Sde, complete=1, buffer=3
# ray 3200,2400; png output_fig4/figures/fig4_multispecies_overlay.png, dpi=300, ray=1
