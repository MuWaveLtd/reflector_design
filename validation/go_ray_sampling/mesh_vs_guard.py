"""Guard-point maximum (min_power objective) vs ray mesh, OC 35 m cases."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import view3d
F = ROOT + "/designs/compare35_newphysics/offset_cassegrain"
ent = view3d._entry(F); des = view3d._design(F, ent); geo = des.geo
print("rect.target", des.rect.target)
for i, (row, case) in enumerate(zip(des.rows, des.cases)):
    s = view3d._setting(des, row); T = (s[0], 0.0, s[1])
    g = [des.wrap(geo.aperture_field(T, nmesh=nm), case).guard(case) for nm in (101, 801)]
    print(i, g, None if g[0] is None else g[0] / g[1] - 1)
