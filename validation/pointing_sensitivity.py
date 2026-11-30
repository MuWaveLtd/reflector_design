"""Coverage vs pointing error: the rectenna moved across the beam by a lateral offset (equivalently the beam
mispointed by offset / range), at each case's operating power.

Phase 3 (fixed-focus design, slant cases): uses the saved beam-plane maps (GO + Fresnel at fixed focus, the validated
regime) and the rectenna cells projected into the beam plane; offsets along the beam-plane x and y axes.
Phase 1: vector PO on the rectenna for the given sub setting (horn mouth source), offsets along x and y.

    python -m validation.pointing_sensitivity phase3 <design folder>
    python -m validation.pointing_sensitivity phase1 <design folder> <R> <dx_mm> <dz_mm> <horn_W>
"""
import json, math, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna

OFFSETS_P3 = (0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0)
OFFSETS_P1 = (0.0, 0.05, 0.1, 0.15, 0.2, 0.3)


def phase3(folder):
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    rect = Rectenna.from_spec(spec)
    cases = spec.cases()
    print("design %s, D %.0f m, band %g-%g W/m^2" % (folder, d["dish_diameter_m"], spec.s_lo, spec.s_hi))
    for case, r in zip(cases, d["operating"]):
        m = r["map"].get("wide") or r["map"]          # the full-beam map (the rectenna map is only a few m wide)
        x, y = np.asarray(m["x_m"]), np.asarray(m["y_m"])
        S = np.asarray(m["S_W_m2"], dtype=float)
        S = S if S.shape == (len(x), len(y)) else S.T
        f = RegularGridInterpolator((x, y), S, bounds_error=False, fill_value=0.0)
        P = np.asarray(rect.project(case))
        out = []
        for ax in (0, 1):
            for o in OFFSETS_P3:
                Q = P.copy()
                Q[:, ax] += o
                s = f(Q)
                out.append(round(100 * float(np.mean((s >= spec.s_lo) & (s <= spec.s_hi))), 1))
        n = len(OFFSETS_P3)
        mrad = [1e3 * o / r["range_m"] for o in OFFSETS_P3]
        print("  %.0f kft (R %.1f km): offsets %s m = %s mrad | along x: %s | along y: %s"
              % (r.get("altitude_m", 0) / 0.3048 / 1e3, r["range_m"] / 1e3, list(OFFSETS_P3),
                 [round(v, 3) for v in mrad], out[:n], out[n:]))


def phase1(folder, R, dx, dz, pw):
    from reflector_design.validation.phase1_dual_po import _setup
    d, spec, geo, fp, rect, lossC, ua, po_dual, em_ = _setup(folder)
    feed = po_dual.horn_feed(fp)
    X, Y = rect.points(0.0, 0.0)
    Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
    mask = np.asarray(rect.mask).ravel()
    res = {}
    for ax in (0, 1):
        for o in OFFSETS_P1:
            sx, sy = (o, 0.0) if ax == 0 else (0.0, o)
            pts = np.stack([geo.H + Xg.ravel() + sx, Yg.ravel() + sy, np.full(Xg.size, geo.z_ap + R)], axis=-1)
            E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", pts, (dx / 1e3, 0.0, dz / 1e3), source="aperture", fp=fp)
            s = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * lossC * pw)[mask]
            res[("x", "y")[ax], o] = round(100 * float(np.mean((s >= spec.s_lo) & (s <= spec.s_hi))), 1)
    print("design %s at %.0f m: offsets %s m = %s deg" % (folder, R, list(OFFSETS_P1), [round(math.degrees(o / R), 2) for o in OFFSETS_P1]))
    for a in ("x", "y"):
        print("  along %s: %s" % (a, [res[a, o] for o in OFFSETS_P1]))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "phase3":
        phase3(a[1])
    else:
        phase1(a[1], float(a[2]), float(a[3]), float(a[4]), float(a[5]))
