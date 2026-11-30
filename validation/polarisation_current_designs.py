"""Polarisation through the whole chain at the rectenna for the current Phase 1-3 designs, with each feed of
validation/dualmode_designs.py (conical / dual-mode analytic / dual-mode with the mode-matching pattern).

Each variant is redesigned exactly as in dualmode_designs (horn pinned, everything else re-optimised); then
  feed      AR of the horn pattern (boresight, cone edge, max within 30 deg)
  aperture  GO vector trace feed -> sub -> main (PEC reflections), cross/co ratio Q on the aperture grid
  rectenna  co field (the package's aperture field, the row's own sub move T) and cross field A*Q, both
            Fresnel-propagated to every rectenna cell; AR per cell
with a polariser defect of 0, 0.5 and 1 dB on-axis AR (the hardware term).
Q is traced through each row's moved sub (pol.trace with T).

    python -m validation.polarisation_current_designs [p1|p2|p3 ...]   -> validation/polarisation_current_designs.json
"""
import json, math, os, sys
import numpy as np
from reflector_design.beamdesign import polarisation as pol
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.geometries.common import case_values
from reflector_design.beamdesign import design, designer
from reflector_design.validation.dualmode_designs import CASES, VARIANTS, variant_spec


def stats(ar):
    ar = np.asarray(ar)
    return dict(mean=round(float(ar.mean()), 3), max=round(float(ar.max()), 3), p95=round(float(np.percentile(ar, 95)), 3),
                frac_below_3dB=round(float(np.mean(ar < 3.0)), 4))


def horn_stats(fp, cone_deg):
    th = np.arange(0, 60.01, 0.5)
    a = pol.feed_ar_db(fp, th)
    return dict(boresight=round(float(a[0]), 3), at_cone_edge=round(float(np.interp(cone_deg, th, a)), 3), cone_deg=round(cone_deg, 2),
                max_within_30deg=round(float(a[th <= 30].max()), 3))


def run_case(name):
    label, folder, S_dm = CASES[name]
    out = dict(case=label, folder=folder, variants={})
    for var in VARIANTS:
        spec, kind = variant_spec(name, var)
        d = design(spec, verbose=False)
        geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
        rect = Rectenna.from_spec(spec)
        cone = math.degrees(geo.theta_e)
        res = dict(choice=d["choice"], feed_source=getattr(fp, "source", "analytic"), horn=horn_stats(fp, cone), rectenna={})
        rows = {round(r["range_m"], 1): (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3) for r in d["operating"]}
        fields = {}
        for case in spec.cases():
            T = rows[round(case.R, 1)]
            f = geo.aperture_field(T)
            fields[case.R] = (np.asarray(f[0]), np.asarray(f[1]), np.asarray(f[2], complex), f[3])
        for pol_ar in (0.0, 0.5, 1.0):
            rr = []
            for i, case in enumerate(spec.cases()):
                field = fields[case.R]
                Q, hand, _ = pol.aperture_ratio("offset_gregorian", geo, fp, field[0], field[1], cone * 1.02, w=pol.polariser(pol_ar),
                                                T=rows[round(case.R, 1)])
                ar, co, xp = pol.rectenna_ar(case_values, rect, field, Q, case, geo.H)
                s = stats(ar)
                s.update(range_m=round(case.R, 1), cross_dB_power_weighted=round(float(10 * np.log10(np.sum(xp) / np.sum(co))), 2))
                rr.append(s)
                if pol_ar == 0.0 and i == 0:
                    A = np.abs(field[2]) ** 2
                    res["aperture_hand"] = hand
                    res["aperture_cross_dB_power_weighted"] = round(float(10 * np.log10(np.sum(A * np.abs(Q) ** 2) / np.sum(A))), 2)
            res["rectenna"]["polariser_AR_%gdB" % pol_ar] = rr
        out["variants"][var] = res
        print(name, var, json.dumps(res)[:900], flush=True)
    return name, out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    names = sys.argv[1:] or list(CASES)
    path = os.path.join("validation", "polarisation_current_designs.json")
    allr = json.load(open(path)) if os.path.exists(path) else {}
    with ProcessPoolExecutor(max_workers=len(names)) as ex:
        for n, o in ex.map(run_case, names):
            allr[n] = o
    json.dump(allr, open(path, "w"), indent=1, default=float)
