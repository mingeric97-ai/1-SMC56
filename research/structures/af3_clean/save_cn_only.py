from chimerax.core.commands import run
from chimerax.geometry import Place
import os

CAM_CN = Place(matrix=[
    [ 0.8508048741702572,  -0.5185023916730733,  -0.08536000426292407,  124.98916514908288],
    [-0.2575101833072889,  -0.26979618290482754, -0.9278461720873007,  -167.69978853861   ],
    [ 0.4580606574462259,   0.8113971187002675,  -0.3630635543744902,    17.826141844887218],
])

# 先恢复显示所有 ribbons，再统一按 <50 隐藏（和其他面板一致）
run(session, 'show #2 cartoons')
run(session, 'hide #2 & @@bfactor<50 cartoons')
session.main_view.camera.position = CAM_CN
run(session, 'zoom 0.9')
run(session, '2dlabel text "F   C. neoformans AF3" xpos 0.02 ypos 0.93 size 28 color black bold true')
out = os.path.expanduser('~/af3_clean/out/panelF_Cneoformans.png')
run(session, f'save "{out}" width 3000 height 2200 supersample 4 transparentBackground false')
run(session, '2dlabel delete')
print(f'✓ saved {out}')
