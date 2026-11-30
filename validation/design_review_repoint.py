"""Design review: the 35 m offset Cassegrain's low-altitude wing-across cases WITH mount re-pointing.

Same method as validation/lowalt_asymmetry/repoint_robust.py (branch claude/project-thread-9k3qpi, 7 Nov 2026): over
a 2-D grid of sub settings in the walk-free frame (along -0.35..+0.05 m, across -0.25..+0.05 m, 25 mm steps) the
beam aim is re-pointed along x (offset plane, `PlanarField.shifted`) to the shift that minimises the least power
(and, separately, the robust +-0.25 dB power), i.e. the mount absorbs the beam walk of an off-line sub move. Cases:
55/60/65 kft x 0/10/20 deg slant x both headings (site 1300 m). GO + Fresnel design model, as the sweeps.

    python -m validation.design_review_repoint [workers]  ->  designs/design_review/repoint/repoint.json
"""
import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from reflector_design.beamdesign import robust

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                          # noqa: E402
from reflector_design.validation import design_review_sweeps as drs                            # noqa: E402

ALTS = [55, 60, 65]
SLANTS = [0.0, 20.0]
G = {}


def init(psi, D=None, choice=None):
    warnings.simplefilter("ignore")
    d = json.load(open(os.path.join(ROOT, trade.DESIGNS["offset_cassegrain"], "design.json"), encoding="utf-8"))
    R = [drs.range_m(a, psi) for a in ALTS]
    D = D or d["dish_diameter_m"]
    spec = trade.envelope_spec(d["spec"], D, ranges=R, angles=[psi], headings=[0.0, 90.0])
    ad, rect, cases = trade.build(spec, D, choice or d["choice"])
    G.update(spec=spec, ad=ad, rect=rect, cases=cases, line=10 ** (spec.line_loss_db / 10))


def _pr(f, c, sh):
    spec, ad = G["spec"], G["ad"]
    v = np.asarray(f.shifted(sh, 0.0).values(c)) * ad.lossf * c.factor
    p = trade.case_power(spec, v)[0]
    pr = robust.score(v, spec.s_lo, spec.s_hi, spec.coverage_target_pct / 100, trade.ROBUST_DB)["p_min_tol_w"]
    return p, pr * G["line"]


def work(u):
    ad, rect, cases = G["ad"], G["rect"], G["cases"]
    s = ad.u_to_setting(u)
    f = ad.field(s)
    if f is None:
        return None
    f.rect = rect
    f.cx, f.cy = ad.centre(cases[0])
    out = []
    for c in cases:
        p0, r0 = _pr(f, c, 0.0)
        bl, br = (p0, 0.0), (r0, 0.0)
        c0 = -370.0 * u[1]
        for sh in np.arange(c0 - 24, c0 + 24.1, 3.0):
            p, r = _pr(f, c, sh)
            if p < bl[0]:
                bl = (p, sh)
            if r < br[0]:
                br = (r, sh)
        for b in (bl[1], br[1]):
            for sh in np.arange(b - 2, b + 2.01, 0.5):
                p, r = _pr(f, c, sh)
                if p < bl[0]:
                    bl = (p, sh)
                if r < br[0]:
                    br = (r, sh)
        out.append((p0, r0, bl[0], bl[1], br[0], br[1]))
    return u, s, out


def by_diameter(workers=4, diameters=(30.0, 32.5, 37.5, 40.0), psi=20.0):
    """Re-pointed least / robust power of the OC (35 m horn and geometry fractions) at other diameters, 20 deg."""
    U = [(float(a), float(b)) for a in np.arange(-0.35, 0.051, 0.025) for b in np.arange(-0.25, 0.051, 0.025)]
    out = []
    for D in diameters:
        U_D = [(a * D / 35.0, b * D / 35.0) for a, b in U]       # sub moves scale with the geometry
        with ProcessPoolExecutor(workers, initializer=init, initargs=(psi, D)) as ex:
            res = [r for r in ex.map(work, U_D, chunksize=8) if r]
        init(psi, D)
        for ci, c in enumerate(G["cases"]):
            out.append(dict(D=D, alt_kft=round((c.R * math.cos(c.psi) + drs.SITE_M) / drs.FT / 1e3, 1), slant_deg=psi,
                            heading_deg=round(math.degrees(c.phi)),
                            repoint_least_kW=min(r[2][ci][2] for r in res) / 1e3,
                            repoint_robust_kW=min(r[2][ci][4] for r in res) / 1e3))
            print(out[-1], flush=True)
    json.dump(out, open(os.path.join(drs.OUT, "repoint", "repoint_by_D.json"), "w"), indent=1, default=float)


def main(workers=4):
    U = [(float(a), float(b)) for a in np.arange(-0.35, 0.051, 0.025) for b in np.arange(-0.25, 0.051, 0.025)]
    rows, t = [], time.time()
    for psi in SLANTS:
        with ProcessPoolExecutor(workers, initializer=init, initargs=(psi,)) as ex:
            res = [r for r in ex.map(work, U, chunksize=8) if r]
        init(psi)
        for ci, c in enumerate(G["cases"]):
            def arg(j):
                return min(range(len(res)), key=lambda i: res[i][2][ci][j])
            a0, a1, a2, a4 = arg(0), arg(1), arg(2), arg(4)
            rows.append(dict(alt_kft=round((c.R * math.cos(c.psi) + drs.SITE_M) / drs.FT / 1e3, 1), slant_deg=psi,
                             heading_deg=round(math.degrees(c.phi)), range_km=round(c.R / 1e3, 3),
                             grid_least_kW=res[a0][2][ci][0] / 1e3, grid_robust_kW=res[a1][2][ci][1] / 1e3,
                             repoint_least_kW=res[a2][2][ci][2] / 1e3, repoint_least_shift_m=res[a2][2][ci][3],
                             repoint_least_mm=[round(1e3 * x, 1) for x in res[a2][1]],
                             repoint_robust_kW=res[a4][2][ci][4] / 1e3, repoint_robust_shift_m=res[a4][2][ci][5],
                             repoint_robust_mm=[round(1e3 * x, 1) for x in res[a4][1]]))
            print(rows[-1], flush=True)
    os.makedirs(os.path.join(drs.OUT, "repoint"), exist_ok=True)
    json.dump(dict(rows=rows, secs=round(time.time() - t)), open(os.path.join(drs.OUT, "repoint", "repoint.json"), "w"),
              indent=1, default=float)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "diameter":
        by_diameter()
    else:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
