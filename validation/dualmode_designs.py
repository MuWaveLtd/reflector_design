"""The current Phase 1-3 designs rerun with the LHCP-compliant dual-mode horns (validation/horn_phase_designs.json),
same dish, everything else pinned; three feeds per design:
  conical       the original conical TE11 horn (full analytic physics)
  dual          the dual-mode replacement, analytic pattern (TE11 + alpha TM11, spherical phase)
  dual_mm       the same horn with Spec.feed_model = mode_matching (horn_mm pattern), so the whole reflector
                chain (aperture field, spillover, phase centre, near field) uses the full-wave feed pattern
The design tool's own clearance check runs on the larger dual-mode horn (a blocked geometry trial is rejected).

    python -m validation.dualmode_designs [p1|p2|p3 ...]     -> validation/dualmode_designs_<case>.json
"""
import json, os, sys
from reflector_design.beamdesign import horn
from reflector_design.beamdesign import Spec, design, em

CASES = {
    "p1": ("Phase 1: 0.7 m offset Gregorian, 200 W, 20 m", "designs/req_oct8/p1_200W_20m", 0.12),
    "p2": ("Phase 2: 5 m offset Gregorian, 160 m", "designs/presentation_oct/phase2_offset_gregorian_5m_160m", 0.12),
    "p3": ("Phase 3: 35 m offset Gregorian, refocused, 25-40 W/m^2", "designs/tradeoff_25-40/offset_gregorian_refocus_35m", 0.08),
}
# P2 is fixed focus and must spread the spot over a 2.24 m rectenna at 160 m: the conical horn's own phase error
# defocuses it, the dual-mode horn does not, so the dual-mode variants get their own taper search
DUAL_TAPERS = {"p2": [22.0, 26.0, 30.0]}
VARIANTS = ("conical", "dual", "dual_mm")


def variant_spec(name, var):
    """The Spec for one feed variant of a case (dual_mm: the dual-mode horn with Spec.feed_model = mode_matching)."""
    label, folder, S_dm = CASES[name]
    d0 = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    th0, tp, S0 = d0["choice"][:3]
    kind, S, tapers = ("conical", S0, [tp]) if var == "conical" else ("dual_mode", S_dm, DUAL_TAPERS.get(name, [tp]))
    sd = {k: v for k, v in d0["spec"].items() if k in Spec.__dataclass_fields__}
    sd.update(dish_diameter_m=d0["dish_diameter_m"], dish_candidates_m=None, horn_type=kind, horn_theta0_deg=[th0],
              horn_tapers_db=tapers, horn_S=[S], workers=1,
              feed_model="mode_matching" if var == "dual_mm" else "analytic")
    spec = Spec(**sd).validate()
    em.set_frequency(spec.freq_hz)
    horn.use_physics("full")
    horn.use(kind, spec.feed_model)
    return spec, kind


def run_case(name):
    label, folder, S_dm = CASES[name]
    d0 = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    out = dict(case=label, folder=folder, original_choice=d0["choice"], variants={})
    for var in VARIANTS:
        spec, kind = variant_spec(name, var)
        try:
            d = design(spec, verbose=False)
        except Exception as e:
            out["variants"][var] = dict(error=repr(e))
            print(name, var, "ERROR", e, flush=True)
            continue
        p = d["performance"]
        ops = sorted(d["operating"], key=lambda r: r.get("altitude_m", r["range_m"]))
        chk = d.get("horn_fullwave_check") or {}
        horn.use(kind, spec.feed_model)
        feed_source = horn.feed(*d["choice"][:3]).source
        out["variants"][var] = dict(
            choice=d["choice"], feed_source=feed_source, required_source_W=p.get("required_source_W"), meets_target=p.get("meets_target"),
            mean_inband_pct=p["mean_inband_pct"], worst_inband_pct=p.get("worst_inband_pct"),
            aperture_efficiency_pct=p["aperture_efficiency_pct"], gain_dBic=p["gain_dBic"],
            per_row_source_kW=[round(r["source_W"] / 1e3, 3) for r in ops], per_row_inband=[r["inband_pct"] for r in ops],
            horn=dict(aperture_radius=d["horn"].get("aperture_radius"), flare_length=d["horn"].get("flare_length"),
                      phase_centre=d["horn"].get("phase_centre_behind_mouth")),
            horn_fullwave=dict(ar_30_above_m20db=chk.get("mode_matching", {}).get("ar_max_30_above_m20db"),
                               ar_cone=chk.get("mode_matching", {}).get("ar_max_cone_db"),
                               xpol=chk.get("mode_matching", {}).get("xpol_peak_db"), s11=chk.get("s11_db")))
        print(name, var, json.dumps(out["variants"][var]), flush=True)
    json.dump(out, open(os.path.join("validation", "dualmode_designs_%s.json" % name), "w"), indent=1)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    names = sys.argv[1:] or list(CASES)
    with ProcessPoolExecutor(max_workers=len(names)) as ex:
        list(ex.map(run_case, names))
