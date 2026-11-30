"""Phase 1 re-plan: similarity numbers for candidate Phase 1 offset Cassegrains against the Phase 3 35 m design.

For each dish D (scale s = D / 35 m) at the same 5.79 GHz:
  * Fresnel-matched ranges R1 = R3 s^2 (N = (D/2)^2 / (lambda R) unchanged) for the five Phase 3 operating rows;
  * the source power for the same density, P1 = P3 s^2 (the spot scales with D at fixed N);
  * the exact replica (Phase 3 geometry scaled by s, same horn, as validation/phase3_scaled_po.py builds it):
    its sub in wavelengths, its Phase 3 sub move relative to the sub (the move is fixed in mm, since the aperture
    phase error of a move depends on T / lambda), and whether the horn or feed line blocks the ray bundles;
  * the tool's own offset Cassegrain at D with the Phase 3 horn (first clear geometry trial).

    python -m validation.phase1_replan_geometry  > validation/phase1_replan_geometry.log
"""
import json, math
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import designer

P3 = "designs/compare35_newphysics/offset_cassegrain"


def main():
    d = json.load(open(P3 + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    lam = em.cfg.lam
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    ops = d["operating"]
    N = [(geo.D / 2) ** 2 / (lam * r["range_m"]) for r in ops]
    print("Phase 3: D %.1f m, sub chord %.0f lam, Fresnel N %.3f-%.3f, source %.0f-%.0f kW, wing span %.1f m"
          % (geo.D, geo.Ds_major / lam, min(N), max(N), min(r["source_W"] for r in ops) / 1e3,
             max(r["source_W"] for r in ops) / 1e3, d["rectenna"]["span_m"]))
    for r in ops:
        T = math.hypot(r["sub_dx_mm"], r["sub_dz_mm"])
        print("  R %.0f m: move |T| %.0f mm = %.1f lam = %.1f %% of the sub" % (r["range_m"], T, T / 1e3 / lam, 100 * T / 1e3 / geo.Ds_major))
    for D in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
        s = D / geo.D
        g = og.OffsetGregorian(D, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
        Tmax = max(math.hypot(r["sub_dx_mm"], r["sub_dz_mm"]) for r in ops) / 1e3
        Tmin = min(math.hypot(r["sub_dx_mm"], r["sub_dz_mm"]) for r in ops) / 1e3
        try:
            gt, _, it = designer._build(spec, D, tuple(d["choice"][:3]))
            tool = "tool OC: sub %.1f lam (%.0f %% of D), clearance %.2f m, psie %.0f" % (gt.Ds_major / lam, 100 * gt.Ds_major / D, it["clearance"], it["psie"])
        except RuntimeError as exc:
            tool = "tool OC: none (%s)" % str(exc)[:80]
        row = dict(D_m=D, scale=round(s, 4), R1_m=[round(r["range_m"] * s * s, 1) for r in ops],
                   P1_W=[round(r["source_W"] * s * s) for r in ops], wing_span_scaled_m=round(d["rectenna"]["span_m"] * s, 2),
                   wing_chord_scaled_mm=round(1e3 * d["rectenna"]["chord_extent_m"] * s, 1),
                   replica_sub_lam=round(g.Ds_major / lam, 1),
                   replica_move_over_sub_pct=[round(100 * Tmin / g.Ds_major), round(100 * Tmax / g.Ds_major)],
                   replica_blockage=og.clearance_issues(g, fp) or "clear", tool=tool)
        print(json.dumps(row, default=str), flush=True)
    # self-check: N is unchanged by the scaling
    s = 2.0 / geo.D
    assert abs((1.0) ** 2 / (lam * ops[0]["range_m"] * s * s) - N[0]) < 1e-9


if __name__ == "__main__":
    main()
