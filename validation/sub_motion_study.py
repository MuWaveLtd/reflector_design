"""Phase 3 sub-reflector travel, step size and surface tolerances for the two 35 m Cassegrains (Nov 2026).

Designs (the trade study's points, report/TRADE_RESULTS.md, rebuilt exactly as validation/trade_study.py builds them):
  OC  offset_cassegrain_H2              choice [14, 12, 0.12, 18]          (the Phase 3 baseline)
  CA  cassegrain_fd0.40_sub2.0m_H2      choice [equal_blockage, 0, 38, 16, 0.12], sub 2.0 m (the "regular" one)
Envelope: 15-24 km x 0-30 deg slant x wing headings 0 / 90 deg (140 cases), 5.8 GHz, 0.75 dB line, 25-40 W/m^2,
80 % of the wing, 85 kW cap; main 0.5 mm / sub 0.3 mm rms in the loss budget (trade_study.FIXED).

    python -m validation.sub_motion_study matrix <OC|CA> <least_power|robust> [workers]
        trade.power_matrix -> designs/sub_motion/<key>/matrix_<objective>.json (F2 = the per-case optimum)
"""
import json
import os
import sys
import time

from reflector_design.beamdesign import robust, search

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                   # noqa: E402
from reflector_design.validation import trade_study as ts                                      # noqa: E402

OUT = os.path.join(ROOT, "designs", "sub_motion")
POINTS = {
    "OC": (dict(antenna="offset_cassegrain", horn="H2", fd=None, sub=None), [14.0, 12.0, 0.12, 18]),
    "CA": (dict(antenna="cassegrain", horn="H2", fd=0.40, sub=2.0), ["equal_blockage", 0.0, 38.0, 16.0, 0.12]),
}


def spec_choice(key, ranges=trade.RANGES_M, angles=trade.ANGLES_DEG, headings=trade.HEADINGS_DEG):
    p, ch = POINTS[key]
    p = dict(p, key=ts.point_key(p))
    sd, ch = ts.freeze(p, ts.spec_dict(p, ranges, angles, headings), ch)
    return sd, ch


def write_design(key):
    """designs/sub_motion/<key>/design.json, the minimal saved design tolerance.Design re-builds."""
    sd, ch = spec_choice(key)
    folder = os.path.join(OUT, key)
    os.makedirs(folder, exist_ok=True)
    json.dump(dict(spec=sd, choice=ch, dish_diameter_m=ts.D_M), open(os.path.join(folder, "design.json"), "w"),
              indent=1)
    return folder


def matrix(key, objective, workers=4):
    folder = write_design(key)
    sd, ch = spec_choice(key)
    t0 = time.time()
    m = trade.power_matrix(ts.make_spec(sd), ts.D_M, ch, workers=workers, objective=objective)
    F = trade.focusing(m)
    json.dump(dict(matrix=m, focusing=F), open(os.path.join(folder, "matrix_%s.json" % objective), "w"), default=float)
    print(trade.table("%s %s" % (key, objective), m, F), flush=True)
    print("done in %.0f s" % (time.time() - t0), flush=True)




# ---------------------------------------------------------------------------------------------------------------
# Sub position sensitivity (sets the step size): power vs a small sub translation along the dish x / y / z axes
# ---------------------------------------------------------------------------------------------------------------
import math                                                                    # noqa: E402

import numpy as np                                                             # noqa: E402

from reflector_design.beamdesign import tolerance                              # noqa: E402

SENS_RANGES_KM = (15.0, 17.0, 20.0, 24.0)
CA_GRID = 256          # to_grid size: at 128 the 15 km robust knife edge reads inf (report/TRADE_ROBUST.md §3)
SENS_ANGLES = (0.0, 30.0)
DELTAS_MM = dict(OC=dict(x=(0.5, 1, 2, 5, 10, 20), y=(0.5, 1, 2, 5, 10, 20), z=(0.25, 0.5, 1, 2, 5)),
                 CA=dict(x=(0.5, 1, 2, 5, 10, 20, 50), y=(0.5, 1, 2, 5, 10, 20, 50), z=(0.1, 0.2, 0.5, 1, 2, 5)))


def design(key):
    """tolerance.Design of the point over the 140 envelope cases (overrides only re-states 5.8 GHz, so the loss
    budget is the re-built adapter's)."""
    return tolerance.Design(os.path.join(OUT, key), dict(freq_hz=5.8e9))


def f2_settings(key, objective):
    """Per-case F2 setting (tuple, m) and source kW from designs/sub_motion/<key>/matrix_<objective>.json."""
    r = json.load(open(os.path.join(OUT, key, "matrix_%s.json" % objective)))
    m, F = r["matrix"], r["focusing"]["F2"]
    S = [tuple(s) for s in m["settings"]]
    return m["labels"], [S[i] for i in F["setting_index"]], F["per_case_kW"]


def ca_lateral_table(geo, dz):
    """Axisymmetric Cassegrain: per main-aperture radius r, g(r) = (k_in - k_out) . r_hat at the sub, where k_in is the
    feed -> sub ray direction and k_out the sub -> main direction. A small sub translation delta changes each ray's
    path by delta . (k_in - k_out) to first order (Fermat: the ray-path change itself is second order), so a lateral
    move (dx, dy) adds the aperture path (dx cos phi + dy sin phi) g(r). The same formula for an axial move,
    dz (k_in - k_out)_z, matches CassGeom.trace's exact path change to 2e-4 mm at 1 mm (validation in the report)."""
    rows = []
    for th in np.linspace(1e-4, geo.theta0 * 1.3, 600):
        p = []
        r = geo.trace(th, dz, p)
        if r is None:
            continue
        (r0, z0), (r1, z1), (r2, z2), _ = p
        kin = np.array([r1 - r0, z1 - z0]) / math.hypot(r1 - r0, z1 - z0)
        kout = np.array([r2 - r1, z2 - z1]) / math.hypot(r2 - r1, z2 - z1)
        rows.append((r[0], kin[0] - kout[0]))
    rows.sort()
    return np.array(rows)


def perturbed(d, key, case, s, axis, delta_m, table=None):
    """PlanarField of setting s with the sub moved a further delta_m along the dish axis 'x', 'y' or 'z'."""
    if key == "OC":
        T = [s[0], 0.0, s[1]]
        T["xyz".index(axis)] += delta_m
        return d.wrap(d.geo.aperture_field(tuple(T)), case)
    if axis == "z":
        return d.field((s[0] + delta_m,), case, CA_GRID)
    f = d.field(s, case, CA_GRID)
    xs, ys = np.asarray(f.f[0]), np.asarray(f.f[1])
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    rho = np.hypot(X, Y)
    g = np.interp(rho, table[:, 0], table[:, 1], right=0.0)
    proj = np.where(rho > 0, (X if axis == "x" else Y) / np.maximum(rho, 1e-12), 0.0)
    return f.with_path(delta_m * proj * g)


def reaim(f0, f, case):
    """f re-pointed so its paraxial spot centroid (tolerance.aperture_tilt: x_c(R) = x_c(0) + R theta) is back where
    f0's is: the tracking loop takes the beam steer out, leaving the shape change. Field.shifted(a) moves the spot by
    -a, so a = the centroid shift."""
    t0, t1 = tolerance.aperture_tilt(f0), tolerance.aperture_tilt(f)
    ax = (t1[2] - t0[2]) + case.R * (t1[0] - t0[0])
    ay = (t1[3] - t0[3]) + case.R * (t1[1] - t0[1])
    return f.shifted(ax, ay), (ax, ay)


def powers(d, f, case, k):
    v = d.densities(f, case) * k
    lp = search.least_power_w(v, d.frac, d.lo, d.hi) * d.line
    rb = robust.score(v, d.lo, d.hi, d.frac, 0.25)["p_min_tol_w"] * d.line
    return lp / 1e3, rb / 1e3


def sensitivity(key):
    d = design(key)
    k = tolerance._nominal(d)                      # the designer's scaling (nominal surface items back in)
    labels, s_rob, p_rob = f2_settings(key, "robust")
    _, s_lp, p_lp = f2_settings(key, "least_power")
    out = []
    t0 = time.time()
    for ci, case in enumerate(d.cases):
        assert case.label == labels[ci]
        rk, psi = case.R / 1e3, math.degrees(case.psi)
        if not (any(abs(rk - r) < 1e-6 for r in SENS_RANGES_KM) and any(abs(psi - a) < 1e-6 for a in SENS_ANGLES)):
            continue
        for objective, s in (("robust", s_rob[ci]), ("least_power", s_lp[ci])):
            table = ca_lateral_table(d.geo, s[0]) if key == "CA" else None
            f0 = d.field(s, case, CA_GRID) if key == "CA" else d.wrap(d.geo.aperture_field((s[0], 0.0, s[1])), case)
            base = powers(d, f0, case, k)
            res = dict(label=case.label, objective=objective, setting_mm=[round(1e3 * x, 2) for x in s],
                       least_kW=base[0], robust_kW=base[1], moves={})
            for axis, deltas in DELTAS_MM[key].items():
                rows = []
                for dm in deltas:
                    for sgn in ((1,) if axis == "y" else (1, -1)):
                        f = perturbed(d, key, case, s, axis, sgn * dm / 1e3, table)
                        if f is None:
                            continue
                        fa, (ax, ay) = reaim(f0, f, case)
                        a = powers(d, f, case, k)
                        b = powers(d, fa, case, k)
                        rows.append(dict(delta_mm=sgn * dm, least_kW=a[0], robust_kW=a[1], least_reaim_kW=b[0],
                                         robust_reaim_kW=b[1], spot_shift_m=[ax, ay],
                                         steer_mdeg=[1e3 * math.degrees(ax / case.R), 1e3 * math.degrees(ay / case.R)]))
                res["moves"][axis] = rows
            out.append(res)
            print("%-42s %-11s setting %s  least %.2f  robust %.2f kW  (%.0f s)" % (
                case.label, objective, res["setting_mm"], base[0], base[1], time.time() - t0), flush=True)
    json.dump(out, open(os.path.join(OUT, key, "sensitivity.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "matrix":
        matrix(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 4)
    elif cmd == "sensitivity":
        sensitivity(sys.argv[2])
