"""Tolerance (robustness) analysis of one saved design, per altitude, with the beam it actually uses (each row's own
sub move). Densities include the design's loss budget and the slant factor.

  level errors   beamdesign.robust: margin (dB) = band width - spread of the 80 % window; the horn power that keeps the
                 target for any common error within +-DELTA dB (transmitter power, gain, atmosphere, magnetron phase
                 error, Ruze loss of surface errors: all scale the whole beam), and the coverage that survives it
  pointing       aim error delta: the spot moves R delta in the beam plane, along the offset plane (x, the span) and
                 across it (y); coverage at that robust power
  sub position   the sub misplaced by +-1 and +-3 mm in x and z on top of its setting
  heading        the wing turned in the beam frame by 30 / 60 / 90 deg (aircraft not circling the transmitter, or crab)
Each altitude is analysed twice: with the design's own sub setting (least power for the target: it can sit on the
target with no margin), and re-tuned for the largest margin whose robust power stays within the worst altitude's
nominal power (an altitude that does not set the power has headroom to spend on margin). The re-tune is the shared
dense search (beamdesign.search.dense: line scans over the adapter's search frame - the walk-free (along, across) frame
of the offset duals - then a pattern search) under search.robust with p_budget, the constrained objective (most margin
subject to operating power <= budget); ported in refactor task T7 from this script's own 41 x 5 grid about the setting.

    python -m validation.robust_design <design folder> [delta_dB]     -> <design folder>/robustness.json
"""
import dataclasses, json, math, os, sys
import numpy as np
from reflector_design.beamdesign import tolerance
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.geometries.common import case_values
from reflector_design.beamdesign import robust, search

POINT_DEG = (0.005, 0.01, 0.02)
SUB_MM = (1.0, 3.0)
HEADINGS = (0.0, 30.0, 60.0, 90.0)


def coverage(v, p, s_lo, s_hi):
    s = np.asarray(v) * p
    return float(np.mean((s >= s_lo) & (s <= s_hi)))


def main(folder, delta=0.25):
    TD = tolerance.Design(folder)           # design.json re-built (frequency, horn, geometry) with its core adapter
    d, spec, geo, ad = TD.d, TD.spec, TD.geo, TD.ad
    lossf = 10 ** (-d["loss_budget"]["total_db"] / 10)
    ad.lossf = lossf                        # the search objective scales by the SAVED budget, as vals() below does
    line = 10 ** (spec.line_loss_db / 10)
    frac = spec.coverage_target_pct / 100
    lo, hi = spec.s_lo, spec.s_hi
    rect = Rectenna.from_spec(spec)
    cap_horn = 85e3 / line                                     # magnetron upper limit at the horn

    def vals(case, T, cx=0.0, cy=0.0, rct=rect):
        f = geo.aperture_field(T)
        return np.asarray(case_values(rct, f, case, geo.H + cx, cy)) * lossf * case.factor

    def retune(case, T0, p_budget):
        """Sub setting with the largest margin whose robust (or centred) power fits p_budget (horn W), by search.dense
        from T0 under the constrained robust objective; None if no setting fits the budget."""
        obj = search.robust(rect, spec, delta, p_budget)
        scored = {}
        s = search.dense(ad, case, obj, start=(T0[0], T0[2]), scored=scored)
        if scored[s] is None or not scored[s][1]["feasible"]:
            return None
        return (s[0], 0.0, s[1]), scored[s][1]

    def analyse(ci, case, r, T, label):
        v0 = vals(case, T)
        sc = robust.score(v0, lo, hi, frac, delta)
        p_nom = r["source_W"] / line
        p_op = sc["p_min_tol_w"] if math.isfinite(sc["p_min_tol_w"]) else sc["p_centre_w"]     # operating power
        res = dict(setting=label, sub_move_mm=[round(1e3 * T[0], 1), round(1e3 * T[2], 1)],
                   margin_db=round(sc["margin_db"], 3), spread_db=round(sc["spread_db"], 3),
                   source_kW_nominal=round(r["source_W"] / 1e3, 2),
                   source_kW_operating=round(p_op * line / 1e3, 2), operating="robust" if math.isfinite(sc["p_min_tol_w"]) else "centred",
                   coverage_nominal=round(coverage(v0, p_nom, lo, hi), 4), coverage_operating=round(coverage(v0, p_op, lo, hi), 4),
                   coverage_level_minus_plus=[round(coverage(v0, p_op * 10 ** (s_ / 10), lo, hi), 4) for s_ in (-delta, delta)])
        res["pointing"] = {"%g deg (%.1f m)" % (deg, case.R * math.radians(deg)): dict(
            x_plus=round(coverage(vals(case, T, case.R * math.radians(deg), 0.0), p_op, lo, hi), 4),
            x_minus=round(coverage(vals(case, T, -case.R * math.radians(deg), 0.0), p_op, lo, hi), 4),
            y=round(coverage(vals(case, T, 0.0, case.R * math.radians(deg)), p_op, lo, hi), 4)) for deg in POINT_DEG}
        res["sub_error"] = {"%g mm" % m_: dict(
            x_plus=round(coverage(vals(case, (T[0] + m_ / 1e3, 0, T[2])), p_op, lo, hi), 4),
            x_minus=round(coverage(vals(case, (T[0] - m_ / 1e3, 0, T[2])), p_op, lo, hi), 4),
            z_plus=round(coverage(vals(case, (T[0], 0, T[2] + m_ / 1e3)), p_op, lo, hi), 4),
            z_minus=round(coverage(vals(case, (T[0], 0, T[2] - m_ / 1e3)), p_op, lo, hi), 4)) for m_ in SUB_MM}
        hd = {}
        for h in HEADINGS:
            sp = dataclasses.replace(spec, rectenna_orientation="custom", rectenna_heading_deg=h)
            c = sp.cases()[ci]                     # same case order (index, not a rounded range: REFACTOR_PLAN §5)
            vh = vals(c, T, rct=Rectenna.from_spec(sp))
            hd["%g" % h] = dict(coverage=round(coverage(vh, p_op, lo, hi), 4), margin_db=round(robust.score(vh, lo, hi, frac, delta)["margin_db"], 3))
        res["heading"] = hd
        return res, sc

    p_budget = d["performance"]["required_source_W"] / line            # the worst altitude's nominal horn power
    out, per, per_rt = [], [], []
    for ci, (case, r) in enumerate(zip(TD.cases, TD.rows)):       # Design checks that cases and rows match
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        a, sc = analyse(ci, case, r, T, "as designed")
        bt = retune(case, T, p_budget)
        b, sc2 = analyse(ci, case, r, bt[0], "max margin within %.1f kW" % (p_budget * line / 1e3)) if bt else (None, sc)
        per.append(sc); per_rt.append(sc2)
        row = dict(altitude_kft=round(r["altitude_m"] / 0.3048 / 1e3), range_m=round(case.R, 1), as_designed=a, retuned=b)
        out.append(row)
        print(json.dumps(row), flush=True)
    ds, ds2 = robust.design_score(per, cap_horn, spec.line_loss_db, delta), robust.design_score(per_rt, cap_horn, spec.line_loss_db, delta)
    summary = dict(design=folder, band_W_m2=[lo, hi], target_pct=spec.coverage_target_pct, level_tolerance_db=delta,
                   source_kW_nominal=round(d["performance"]["required_source_W"] / 1e3, 2),
                   as_designed=dict(margin_db=round(ds["margin_db"], 3), source_kW_robust=round(ds["p_source_tol_max_w"] / 1e3, 2)),
                   retuned=dict(margin_db=round(ds2["margin_db"], 3), source_kW_robust=round(ds2["p_source_tol_max_w"] / 1e3, 2)),
                   rows=out)
    json.dump(summary, open(os.path.join(folder, "robustness.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}))
    return summary


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 0.25)
