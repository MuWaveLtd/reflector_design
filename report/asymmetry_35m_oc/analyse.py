"""Spot asymmetry of the 35 m offset Cassegrain Phase 3 grids (see oc35_asymmetry.html).

Usage (repo root):
  python report/asymmetry_35m_oc/analyse.py grids <csv> [<csv> ...]   # raw / shape asymmetry of delivered CSVs
  python report/asymmetry_35m_oc/analyse.py model                     # widths and asymmetry vs sub move (design model)
"""
import json, math, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)


def load(path):
    lines = open(path).read().split("#POWER DATA")[1].strip().splitlines()
    return np.array([[float(v) for v in l.split(",") if v.strip()] for l in lines if l.strip() and not l.startswith("#")])


def grids(paths):
    for f in paths:
        A = load(f)
        n = A.shape[0]
        x = (np.arange(n) - n // 2) * 0.1
        pk = A.max()
        raw = np.abs(A - A[:, ::-1]).max() / pk * 100        # mirror about the aim point (x = 0)
        best = (1e9, 0.0)
        for s in np.arange(-2.5, 2.51, 0.05):                  # mirror about x = s: shape asymmetry
            B = np.array([np.interp(2 * s - x, x, row, left=np.nan, right=np.nan) for row in A[::5]])
            v = np.nanmax(np.abs(A[::5] - B)) / pk * 100
            if v < best[0]:
                best = (v, s)
        ymir = np.abs(A - A[::-1, :]).max() / pk * 100
        print("%s  raw %.1f %%  shape %.1f %% about x = %+.2f m  y-mirror %.2f %%" % (os.path.basename(f), raw, best[0], best[1], ymir))


def model():
    from reflector_design.beamdesign.designer import Spec, infer_choice
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    from reflector_design.beamdesign.nearfield import fresnel_map
    d = json.load(open(os.path.join(ROOT, "designs/range15_30/offset_cassegrain/design.json")))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__})
    spec.dish_diameter_m = d["dish_diameter_m"]
    spec = spec.validate()
    geo, fp, info = og.make(spec, d["dish_diameter_m"], infer_choice(d), sigma=-1)
    ua = og.sub_move_axis(geo, R=math.sqrt(15000.0 * 30000.0))
    print("F %.3f m, move axis %.2f deg" % (geo.f, math.degrees(math.atan2(ua[2], ua[0]))))
    g = np.arange(-45, 45.01, 0.5)

    def xcut(T, R):
        return np.array([r[0] for r in fresnel_map(*geo.aperture_field(T), R, list(geo.H + g), [0.0])])

    def ycut(T, R):
        r = fresnel_map(*geo.aperture_field(T), R, [geo.H], list(g))
        return np.array([row[0] for row in r]) if len(r) == len(g) else np.array(r[0])

    def w3(v):
        m = v >= v.max() / 2
        return g[m].max() - g[m].min()
    for R in (15000.0, 20000.0, 30000.0):
        for t in (-0.45, -0.35, -0.25, -0.15, -0.085, 0.0, 0.1, 0.2, 0.3):
            T = (t * ua[0], 0.0, t * ua[2])
            vx, vy = xcut(T, R), ycut(T, R)
            asym = np.abs(vx - vx[::-1]).max() / vx.max() * 100
            print("R %5.0f m  move %+5.0f mm  w3 x %5.1f  y %5.1f m  x-cut asym %4.1f %%  peak %.3g"
                  % (R, 1000 * t, w3(vx), w3(vy), asym, vx.max()))


if __name__ == "__main__":
    if sys.argv[1] == "grids":
        grids(sys.argv[2:])
    else:
        model()
