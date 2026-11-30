"""Phase 3, 35 m: offset Cassegrain vs axisymmetric Cassegrain vs offset Gregorian vs axisymmetric (ring-focus)
Gregorian, redesigned under the current physics (full horn model, LHCP dual-mode horns with a mode-matched step).

Common requirement (designs/tradeoff_25-40/offset_cassegrain_refocus_35m): wing-panel rectenna, 55-75 kft at 2 km
offset, 25-40 W/m^2 on >= 80 % of the panels at every altitude, least source power; refocus per altitude by moving
the subreflector only (ring focus: fixed_feed, no horn move). Per antenna:
  1. full design with the horn search (dual-mode horns; flare S 0.05 / 0.08 / 0.12)
  2. LHCP check of the chosen horn by mode matching (AR < 3 dB within +-30 deg, co-pol above -20 dB); if it fails,
     the design is redone with that horn's cone and taper at the next gentler flare
  3. the same design re-evaluated with the horn's mode-matching pattern in place of the analytic one (dual_mm)

    python -m validation.compare35 [offset_cassegrain cassegrain offset_gregorian ring_focus]
        -> designs/compare35_newphysics/<antenna>/ (design folders) and designs/compare35_newphysics/summary.json
"""
import json, os, sys
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.writer import write
from reflector_design.beamdesign import Spec, design, designer, em

BASE = "designs/tradeoff_25-40/offset_cassegrain_refocus_35m"
OUT = os.path.join("designs", "compare35_newphysics")
THETA0 = {"offset_cassegrain": [14.0, 18.0, 22.0], "cassegrain": [26.0, 32.0, 38.0], "offset_gregorian": [26.0, 32.0, 38.0],
          "ring_focus": [26.0, 32.0, 38.0]}
S_ALL = [0.05, 0.08, 0.12]


def spec_for(ant, theta0=None, tapers=None, S=None, model="analytic"):
    d0 = json.load(open(os.path.join(BASE, "design.json"), encoding="utf-8"))
    sd = {k: v for k, v in d0["spec"].items() if k in Spec.__dataclass_fields__}
    sd.update(antenna=ant, dish_diameter_m=35.0, dish_candidates_m=None, horn_type="dual_mode", fixed_focus=False,
              fixed_feed=True, horn_theta0_deg=theta0 or THETA0[ant], horn_tapers_db=tapers or [10.0, 14.0, 18.0, 22.0],
              horn_S=S or S_ALL, workers=3, feed_model=model)
    spec = Spec(**sd).validate()
    em.set_frequency(spec.freq_hz)
    horn.use_physics("full")
    horn.use("dual_mode", model)
    return spec


def lhcp(choice, spec):
    th0, tp, S = designer.horn_of(spec, choice)
    fp = horn.feed(th0, tp, S, "dual_mode", "analytic")     # mm_check compares this model with mode matching
    chk = horn.mm_check(fp, horn.horn_geometry(fp))
    m = chk["mode_matching"]
    return (th0, tp, S), dict(ar_30_above_m20db=m["ar_max_30_above_m20db"], ar_cone=m["ar_max_cone_db"], xpol=m["xpol_peak_db"],
                              s11_db=chk["s11_db"], gain_dbic=m["gain_dbic"])


def summary(d):
    p = d["performance"]
    ops = sorted(d["operating"], key=lambda r: r["altitude_m"])
    moves = [{k: r[k] for k in r if k.startswith("sub_d") or k.startswith("dz_")} for r in ops]
    return dict(choice=d["choice"], required_source_W=p.get("required_source_W"), meets_target=p.get("meets_target"),
                worst_inband_pct=p.get("worst_inband_pct"), aperture_efficiency_pct=p["aperture_efficiency_pct"],
                gain_dBic=p["gain_dBic"], per_row_source_kW=[round(r["source_W"] / 1e3, 2) for r in ops],
                per_row_inband=[r["inband_pct"] for r in ops], moves=moves, loss_budget_dB=d["loss_budget"]["total_db"],
                loss_items={i["item"]: i["loss_dB"] for i in d["loss_budget"]["items"]},
                horn=dict(aperture_diameter_mm=round(2 * d["horn"]["aperture_radius"]["mm"], 1),
                          flare_length_mm=round(d["horn"]["flare_length"]["mm"], 1)),
                warnings=d.get("warnings"))


def run(ant):
    out = dict(antenna=ant)
    spec = spec_for(ant)
    d = design(spec, verbose=False)
    tried = []
    while True:
        h, ar = lhcp(d["choice"], spec)
        tried.append(dict(horn=h, **ar))
        if ar["ar_30_above_m20db"] < 3.0:
            break
        lower = [s for s in S_ALL if s < h[2]]
        if not lower:
            out["lhcp_failed"] = True
            break
        spec = spec_for(ant, [h[0]], [h[1]], [max(lower)])
        d = design(spec, verbose=False)
    out["lhcp_horn_checks"] = tried
    out["analytic_feed"] = summary(d)
    write(d, os.path.join(OUT, ant))
    # the same horn with its mode-matching pattern
    th0, tp, S = tried[-1]["horn"]
    spec = spec_for(ant, [th0], [tp], [S], model="mode_matching")
    try:
        out["mm_feed"] = summary(design(spec, verbose=False))
    except Exception as e:
        out["mm_feed"] = dict(error=repr(e))
    print(ant, json.dumps(out)[:1500], flush=True)
    return ant, out


if __name__ == "__main__":
    # one process per antenna (each design runs its own worker pool); each writes its own summary file
    os.makedirs(OUT, exist_ok=True)
    for a in sys.argv[1:] or list(THETA0):
        _, o = run(a)
        json.dump(o, open(os.path.join(OUT, "summary_%s.json" % a), "w"), indent=1, default=str)
