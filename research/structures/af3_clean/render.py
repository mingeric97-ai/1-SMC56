# ChimeraX render script – Figure 4  (stable model-ID version)
# runscript ~/af3_clean/render.py

from chimerax.core.commands import run
from chimerax.geometry import Place
import os

OUT = os.path.expanduser('~/af3_clean/out')
os.makedirs(OUT, exist_ok=True)

# Camera matrix calibrated on 7SDE-only session
CAM = Place(matrix=[
    [-0.030597331355292044, 0.16779714047491973,  0.9853466000793096,  352.30490519941077],
    [ 0.7532349272955232,  -0.644147500591559,    0.1330832089636734,  175.05504386913282],
    [ 0.6570395320777803,   0.7462694661987084,  -0.10668147239709849, 121.3189758115929 ],
])

ZOOM = 0.9

# C. neoformans 专用视角
CAM_CN = Place(matrix=[
    [ 0.8508048741702572,  -0.5185023916730733,  -0.08536000426292407,  124.98916514908288],
    [-0.2575101833072889,  -0.26979618290482754, -0.9278461720873007,  -167.69978853861   ],
    [ 0.4580606574462259,   0.8113971187002675,  -0.3630635543744902,    17.826141844887218],
])

def setcam(cn=False):
    """Set fixed camera – all structures share world coords after matchmaker."""
    session.main_view.camera.position = CAM_CN if cn else CAM
    run(session, f'zoom {ZOOM}')

def savepng(name):
    p = os.path.join(OUT, name)
    run(session, f'save "{p}" width 3000 height 2200 supersample 4 transparentBackground false')
    print(f'  ✓ {name}')

def label2d(text):
    run(session, f'2dlabel text "{text}" xpos 0.02 ypos 0.93 size 28 color black bold true')

def open_and_get_id(path):
    """Open a file and return the ChimeraX model ID string (e.g. '2', '3'…)"""
    before = set(m.id_string for m in session.models)
    run(session, f'open {path}')
    after  = set(m.id_string for m in session.models)
    new_ids = after - before
    # pick the top-level model (shortest id string, e.g. '3' not '3.1')
    new_id = sorted(new_ids, key=lambda x: (len(x), x))[0]
    return new_id

# ── 1. Open 7SDE as permanent reference ─────────────────────────────────────
run(session, 'close session')
run(session, 'set bgColor white')
ref_id = open_and_get_id('~/af3_clean/7SDE.cif')
run(session, f'delete solvent')
run(session, f'delete ~protein')
run(session, f'cartoon')
run(session, f'lighting soft')
run(session, f'~label')
run(session, f'view orient')
setcam()
print(f'7SDE loaded as #{ref_id}')

# ── 2. Panel A: 7SDE chain colours ──────────────────────────────────────────
run(session, f'color #{ref_id}/A #C579A1')   # NSE5 粉紫
run(session, f'color #{ref_id}/B #8787DD')   # NSE6 蓝紫
label2d('A   S. cerevisiae 7SDE (cryo-EM)')
setcam(); savepng('panelA_7SDE.png')
run(session, '2dlabel delete')

# ── 3. AF3 panels B-F ────────────────────────────────────────────────────────
AF3 = [
    ('~/af3_clean/Ca_model_0.cif',  'panelB_Calbicans.png',   'B   C. albicans AF3'),
    ('~/af3_clean/Cg_model_0.cif',  'panelC_Cglabrata.png',   'C   C. glabrata AF3'),
    ('~/af3_clean/Cau_model_0.cif', 'panelD_Cauris.png',      'D   C. auris AF3'),
    ('~/af3_clean/Af_model_0.cif',  'panelE_Afumigatus.png',  'E   A. fumigatus AF3'),
    ('~/af3_clean/Cn_model_0.cif',  'panelF_Cneoformans.png', 'F   C. neoformans AF3'),
]

for cif, fname, species in AF3:
    # C. neoformans 无序度53%，用更高阈值隐藏更多尾巴
    hide_thresh = 50   # 统一阈值，Cn 也保留黄色区域
    mid = open_and_get_id(cif)
    print(f'  opened {cif} as #{mid}')
    run(session, f'matchmaker #{mid}/A to #{ref_id}/A pairing ss')
    run(session, f'hide #{ref_id} models')
    run(session, f'color bfactor #{mid} palette alphafold')
    run(session, f'hide #{mid} & @@bfactor<{hide_thresh} ribbons')
    run(session, f'~label')
    label2d(species)
    setcam(cn='Cn' in cif); savepng(fname)
    run(session, '2dlabel delete')
    run(session, f'close #{mid}')
    run(session, f'show #{ref_id} models')

# ── 4. Overlay 1: 7SDE(gray) + C.glabrata ───────────────────────────────────
cg_id = open_and_get_id('~/af3_clean/Cg_model_0.cif')
run(session, f'matchmaker #{cg_id}/A to #{ref_id}/A pairing ss')
run(session, f'color #{ref_id} #888888')
run(session, f'color #{cg_id}/A #C579A1')
run(session, f'color #{cg_id}/B #7BA8C9')
label2d('S. cerevisiae vs C. glabrata')
setcam(); savepng('overlay_Sc_Cg.png')
run(session, '2dlabel delete')
run(session, f'close #{cg_id}')

# restore 7SDE colour
run(session, f'color #{ref_id}/A #C579A1')
run(session, f'color #{ref_id}/B #7BA8C9')

# ── 5. Overlay 2: C.albicans(gray) + C.auris ────────────────────────────────
ca_id  = open_and_get_id('~/af3_clean/Ca_model_0.cif')
cau_id = open_and_get_id('~/af3_clean/Cau_model_0.cif')
run(session, f'matchmaker #{ca_id}/A  to #{ref_id}/A pairing ss')
run(session, f'matchmaker #{cau_id}/A to #{ref_id}/A pairing ss')
run(session, f'hide #{ref_id} models')
run(session, f'color #{ca_id} #888888')
run(session, f'color #{cau_id}/A #C579A1')
run(session, f'color #{cau_id}/B #7BA8C9')
label2d('C. albicans vs C. auris')
setcam(); savepng('overlay_Ca_Cau.png')
run(session, '2dlabel delete')

print('\nAll 8 panels saved to ~/af3_clean/out/')
