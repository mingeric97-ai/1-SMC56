from chimerax.core.commands import run
from chimerax.geometry import Place
import os

OUT = os.path.expanduser('~/af3_clean/out')

CAM = Place(matrix=[
    [-0.030597331355292044, 0.16779714047491973,  0.9853466000793096,  352.30490519941077],
    [ 0.7532349272955232,  -0.644147500591559,    0.1330832089636734,  175.05504386913282],
    [ 0.6570395320777803,   0.7462694661987084,  -0.10668147239709849, 121.3189758115929 ],
])

run(session, 'hide models')
run(session, 'show #1 models')
run(session, 'color #1/A #C579A1')
run(session, 'color #1/B #8787DD')
run(session, '~label')
session.main_view.camera.position = CAM
run(session, 'zoom 0.7')

out = os.path.join(OUT, 'panelA_7SDE.png')
run(session, f'save "{out}" width 3000 height 2200 supersample 4 transparentBackground false')
print(f'Saved: {out}')
