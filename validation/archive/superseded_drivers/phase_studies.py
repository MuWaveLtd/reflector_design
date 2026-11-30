"""Phase 1 and Phase 3 design studies (run from the repository root; results go to designs/<study>/ for the GUI).

    python validation/phase_studies.py phase1            # 80 W, 5-10 m, 1 m^2: every antenna x efficiency band
    python validation/phase_studies.py phase3            # wing panels, dish sweep, least power, every dual reflector
    python validation/phase_studies.py phase3_refine ANT D [D ...]   # horn search on chosen dishes
    python validation/phase_studies.py phase3_targets ANT D [D ...]  # coverage-target sensitivity (fixed horn)
    python validation/phase_studies.py summary           # print the tables from the saved designs
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from reflector_design.beamdesign import Spec, design, write

ROOT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "designs")
WORKERS = max(1, (os.cpu_count() or 2) - 1)
ANTENNAS = ("cassegrain", "cassegrain_vertex", "cassegrain_shaped", "ring_focus", "offset", "offset_gregorian",
            "offset_cassegrain", "offset_fanbeam")
DUALS = ("cassegrain", "cassegrain_vertex", "cassegrain_shaped", "ring_focus", "offset_gregorian", "offset_cassegrain")

P1 = dict(study="phase1_80W_5-10m", title="Phase 1: 80 W source, 1 m² rectenna, 5–10 m", phase=1,
          bands=((10, 20), (15, 25), (20, 30), (25, 35)), dishes=[0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2])
P3 = dict(study="phase3_wing_dish_vs_power", title="Phase 3: wing panels, dish size vs RF power (2 km offset)", phase=3,
          dishes=[6.0, 8.0, 10.0, 12.0, 15.0, 18.0, 21.0, 25.0, 30.0, 35.0, 40.0])
P3_SPEC = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[], geometry="slant",
               altitudes_m=[16764.0, 18288.0, 19812.0, 21336.0, 22860.0], site_altitude_m=1400.0, ground_offsets_m=[2000.0],
               s_lo=25.0, s_hi=40.0, sizing_objective="min_power", coverage_target_pct=80.0)


def _study_meta(study, title, phase):
    os.makedirs(os.path.join(ROOT, study), exist_ok=True)
    with open(os.path.join(ROOT, study, "study.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(title=title, phase=phase, status="current"), fh, indent=1)


def _run(study, name, label, **spec):
    out = os.path.join(ROOT, study, name)
    if os.path.exists(os.path.join(out, "design.json")):
        print("skip (done):", name, flush=True)
        return
    t = time.time()
    try:
        d = design(Spec(workers=WORKERS, **spec), verbose=False)
    except Exception as exc:                  # an infeasible type must not stop the study
        print("FAILED %s: %s" % (name, exc), flush=True)
        return
    write(d, out)
    with open(os.path.join(out, "gui_meta.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(label=label, created=time.time(), kind="run"), fh, indent=1)
    p = d["performance"]
    print("%-44s D %5.2f m  mean %5.1f%%  worst %5.1f%%  source %s  (%.0f s)" % (
        name, d["dish_diameter_m"], p["mean_inband_pct"], p.get("worst_inband_pct", float("nan")),
        "%.4g W" % p["required_source_W"] if "required_source_W" in p else "-", time.time() - t), flush=True)


def phase1():
    _study_meta(P1["study"], P1["title"], P1["phase"])
    for lo, hi in P1["bands"]:
        for ant in ANTENNAS:
            _run(P1["study"], "%s_%d-%dWm2" % (ant, lo, hi), "%s · 80 W · %d–%d W/m² · 5–10 m" % (ant, lo, hi),
                 power_w=80.0, freq_hz=5.79e9, distances_m=[5.0, 6.0, 7.0, 8.0, 9.0, 10.0], antenna=ant,
                 s_lo=float(lo), s_hi=float(hi), dish_candidates_m=P1["dishes"])


P1FF = dict(study="phase1_dual_fixed_focus", title="Phase 1: dual reflectors at fixed focus, one design per range", phase=1,
            antennas=("offset_gregorian", "offset_cassegrain", "cassegrain", "cassegrain_vertex", "cassegrain_shaped"),
            dishes=[0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 2.0],
            cases=[(200.0, (25, 35), [5.0, 10.0, 15.0, 20.0, 25.0])]
            + [(80.0, b, [5.0, 7.5, 10.0]) for b in ((25, 35), (20, 30), (15, 25), (10, 20))])


def phase1_ff():
    _study_meta(P1FF["study"], P1FF["title"], P1FF["phase"])
    for P, (lo, hi), ranges in P1FF["cases"]:
        for R in ranges:
            for ant in P1FF["antennas"]:
                _run(P1FF["study"], "%s_%dW_%d-%dWm2_%gm" % (ant, P, lo, hi, R),
                     "%s · %d W · %d–%d W/m² · %g m · fixed focus" % (ant, P, lo, hi, R),
                     power_w=P, freq_hz=5.79e9, distances_m=[R], antenna=ant, s_lo=float(lo), s_hi=float(hi),
                     dish_candidates_m=P1FF["dishes"], fixed_focus=True)


def phase3():
    _study_meta(P3["study"], P3["title"], P3["phase"])
    for ant in DUALS:
        _run(P3["study"], "%s_sweep_t80" % ant, "%s · wing panels · dish sweep · least power for 80 %%" % ant,
             antenna=ant, dish_candidates_m=P3["dishes"], horn_search=False, **P3_SPEC)


def phase3_refine(ant, dishes):
    for D in dishes:
        _run(P3["study"], "%s_D%g_hornsearch_t80" % (ant, D), "%s · D %g m · horn search · least power for 80 %%" % (ant, D),
             antenna=ant, dish_diameter_m=D, horn_search=True, **P3_SPEC)


def phase3_targets(ant, dishes):
    for t in (60.0, 70.0, 90.0):
        _run(P3["study"], "%s_sweep_t%d" % (ant, t), "%s · wing panels · dish sweep · least power for %d %%" % (ant, t),
             antenna=ant, dish_candidates_m=dishes, horn_search=False, **dict(P3_SPEC, coverage_target_pct=t))


def summary():
    for study in (P1["study"], P1FF["study"], P3["study"]):
        folder = os.path.join(ROOT, study)
        if not os.path.isdir(folder):
            continue
        print("\n==", study)
        for name in sorted(os.listdir(folder)):
            path = os.path.join(folder, name, "design.json")
            if not os.path.exists(path):
                continue
            d = json.load(open(path))
            p = d["performance"]
            print("%-44s chosen D %5.2f  mean %5.1f%%  worst %s  source %s" % (
                name, d["dish_diameter_m"], p["mean_inband_pct"], p.get("worst_inband_pct"),
                "%.4g W" % p["required_source_W"] if "required_source_W" in p else "-"))
            if study == P3["study"]:
                print("    D:      " + "  ".join("%7g" % r["D"] for r in d["sizing"]))
                print("    kW:     " + "  ".join("%7.1f" % (r["required_source_W"] / 1e3) for r in d["sizing"]))
                print("    worst%: " + "  ".join("%7.1f" % r["worst_inband_pct"] for r in d["sizing"]))
                print("    tau kW: " + "  ".join("%7.1f" % (r["tau_floor_source_W"] / 1e3) for r in d["sizing"]))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "summary"
    if cmd == "phase1":
        phase1()
    elif cmd == "phase1_ff":
        phase1_ff()
    elif cmd == "phase1_ff":
        phase1_ff()
    elif cmd == "phase3":
        phase3()
    elif cmd == "phase3_refine":
        phase3_refine(sys.argv[2], [float(v) for v in sys.argv[3:]])
    elif cmd == "phase3_targets":
        phase3_targets(sys.argv[2], [float(v) for v in sys.argv[3:]])
    else:
        summary()
