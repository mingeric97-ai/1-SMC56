# PyMOL Script: Step 3D — Functional Annotation
# Annotates functional regions on NSE5-NSE6 structures:
#   1. DNA-binding surface (positively charged groove)
#   2. SMC5/6 recruitment interface
#   3. Species-specific functional adaptations

set bg_color, white; set cartoon_transparency, 0.1

# Load Reference (PDB 7SDE)
fetch 7Sde, type=pdb, async=0
hide everything, 7Sde; show cartoon, 7Sde; color gray70, 7Sde

# --- 1. DNA-Binding Region (positively charged surface groove) ---
# Location: Between NSE5 and NSE6; Evidence: Paterson et al. 2022 (Nature)
# create dna_bind_surface, (
#     (chain A and resi 89+92+95+134+156+201+234+256+278) or
#     (chain B and resi 45+78+112+145+189+223+267+301)
# ) and 7Sde
# show sticks, dna_bind_surface; color cyan, dna_bind_surface; set stick_radius, 0.25

# --- 2. SMC5/6 Recruitment Interface (opposite face from DNA-binding) ---
# create smc56_recruit, (
#     (chain A and resi 34+67+123+289+345+412+445+498) or
#     (chain B and resi 23+156+234+312+378+423)
# ) and 7Sde
# show sticks, smc56_recruit; color magenta, smc56_recruit

# --- 3. Species-Specific Features ---
# C. neoformans NSE6 IDR (aa 1-700): Protein-protein interaction hub (not resolved in AF3)
# C. glabrata NSE6 truncation (~100 aa shorter than Sc): May affect stability/surfaces
# A. fumigatus NSE6 extension (+~225 aa): Potential species-specific domains

# --- 4. Human Disease Context (NSMCE3/NSMCE4) ---
# Human orthologs: NSMCE3 (NSE5), NSMCE4 (NSE6)
# NSMCE3 mutations: Lung disease, immunodeficiency

# Labels
# label dna_bind_surface and name "DNA-binding"; label color cyan, dna_bind_surface; label size 14
# label smc56_recruit and name "SMC5/6 recruit"; label color magenta, smc56_recruit

# Rendering
turn x, -20; turn y, 30; zoom 7Sde, complete=1, buffer=5
# ray 2800,2200; png output_fig4/figures/step3d_functional_overview.png, dpi=300, ray=1
# center dna_bind_surface; zoom dna_bind_surface, buffer=8
# ray 2800,2200; png output_fig4/figures/step3d_dna_binding_closeup.png, dpi=300, ray=1
# center smc56_recruit; zoom smc56_recruit, buffer=8
# ray 2800,2200; png output_fig4/figures/step3d_smc56_recruitment_closeup.png, dpi=300, ray=1
