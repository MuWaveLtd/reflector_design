"""Rectenna densities and least horn power vs ray mesh, all 5 OC 35 m cases (each at its saved sub setting)."""
import os, sys, time
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import view3d
F = ROOT + "/designs/compare35_newphysics/offset_cassegrain"
ent = view3d._entry(F); des = view3d._design(F, ent); geo = des.geo
for i, (row, case) in enumerate(zip(des.rows, des.cases)):
    s = view3d._setting(des, row); T = (s[0], 0.0, s[1])
    out = []
    for nm in (101, 201, 401, 801):
        t = time.time()
        f = geo.aperture_field(T, nmesh=nm)
        v = des.densities(des.wrap(f, case), case)
        out.append((nm, des.least_power(v), v, time.time() - t))
    ref = out[-1][2]
    vprod = des.densities(des.field(s, case), case)
    print(f"case {i} R {case.R:.0f}  saved horn_W {row['horn_W']:.0f}  production field least P {des.least_power(vprod):.0f}")
    for nm, P, v, dt in out:
        print(f"   nmesh {nm}: least horn P {P:9.1f} W ({100*(P/out[-1][1]-1):+.2f} % vs 801), density rms diff vs 801 {100*np.sqrt(np.mean((v/ref-1)**2)):.3f} %, max {100*np.max(abs(v/ref-1)):.3f} %  ({dt:.0f}s)", flush=True)
