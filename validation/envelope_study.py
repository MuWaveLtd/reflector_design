"""Phase 3 operating envelope, evaluated type-agnostically for several saved designs (refactor task T7).

The envelope is 10 propagation ranges x 7 beam angles = 70 cases (15-24 km in 1 km steps, 0-30 deg from vertical in
5 deg steps; one rectenna heading), built through Spec's envelope lists (slant_ranges_m x slant_angles_deg), at the
fixed Phase 3 inputs: 5.8 GHz, 0.75 dB feed line (report/FEED_LINE.md), the design's rectenna, band and target.

Every design goes through the same designer path, designer._operate (its geometry module's core.Adapter, core.evaluate
and, for settings_search "refine" / "dense", search.make_search): nothing here knows the reflector type. Each design
is run with settings_search "coarse" (the adapter's seeds) and "dense" (line scans over the adapter's search frame,
then a pattern search; for the axisymmetric Cassegrain a scan of its one axis, the sub's axial move dz).

Defaults: the two 35 m designs of designs/compare35_newphysics, the offset Cassegrain (the comparison baseline, same
horn/sub choice as designs/slant_scan) and the axisymmetric Cassegrain, re-built at 5.8 GHz (they were sized at
5.79 GHz / 0.94 dB).

Parallelism: the angles are split over worker processes; every job keeps all ranges, so an adapter calibrated on the
case ranges (the offset duals' walk-free axis, at sqrt(min R x max R)) is the same in every job, and each case's
setting depends only on its own case (core.evaluate keeps the best seed per case). Only (spec dict, D, choice) crosses
the process boundary. Rows are joined back by case label (REFACTOR_PLAN §5: never by a rounded range).

    python -m validation.envelope_study [workers] [modes]   -> designs/envelope_study/<design>_<mode>.json, summary.txt
    workers: default 4; modes: comma list, default coarse,dense
"""
import math
import os
import sys
import time

from reflector_design.beamdesign import horn
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer, em
from reflector_design.validation._common import load_json, pmap, save_json
from reflector_design.validation._specs import PHASE3_ANGLES_DEG, PHASE3_FIXED, PHASE3_RANGES_M, SOURCE_CAP_W

DESIGNS = dict(offset_cassegrain="designs/compare35_newphysics/offset_cassegrain",
               cassegrain="designs/compare35_newphysics/cassegrain")
OUT = "designs/envelope_study"
RANGES_M = PHASE3_RANGES_M
ANGLES_DEG = PHASE3_ANGLES_DEG
CAP_W = SOURCE_CAP_W               # source power cap (CLAUDE.md fixed decisions)
PHASE3 = {k: PHASE3_FIXED[k] for k in ("freq_hz", "line_loss_db")}


def envelope_spec(d, mode, angles=ANGLES_DEG):
    """Spec of saved design dict d over the envelope (ranges x angles) with the Phase 3 inputs and settings_search."""
    sd = dict(d["spec"], **PHASE3, geometry="slant", altitudes_m=None, ground_offsets_m=None,
              slant_ranges_m=RANGES_M, slant_angles_deg=list(angles), rectenna_headings_deg=None,
              settings_search=mode, dish_diameter_m=d["dish_diameter_m"])
    return Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()


def job(args):
    """One worker job: the operating table of (spec, D, choice). Returns (rows keyed by case label, setting columns,
    seconds)."""
    spec_dict, D, choice = args
    t = time.time()
    spec = Spec(**spec_dict).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    _, _, _, ad, ev = designer._operate(spec, D, tuple(choice))
    labels = [c.label for c in spec.cases()]
    assert len(labels) == len(ev["rows"]), "one row per case"
    return dict(zip(labels, ev["rows"])), [a[1] for a in ad.axes], time.time() - t


def run(name, folder, mode, workers):
    """Evaluate one design over the envelope with one settings_search mode. Returns the result dict (also saved)."""
    d = load_json(os.path.join(folder, "design.json"))
    full = envelope_spec(d, mode)
    n = max(1, min(workers, len(ANGLES_DEG)))
    groups = [ANGLES_DEG[i::n] for i in range(n)]
    jobs = [(envelope_spec(d, mode, g).to_dict(), d["dish_diameter_m"], d["choice"]) for g in groups]
    t0 = time.time()
    parts = pmap(job, jobs, workers=n)
    wall = time.time() - t0
    by_label = {}
    for rows, _, _ in parts:
        by_label.update(rows)
    keys = parts[0][1]
    rows = []
    for i, c in enumerate(full.cases()):          # the full envelope's case order (range, then angle)
        r = by_label[c.label]
        rows.append(dict(case=i, label=c.label, range_km=round(c.R / 1e3, 3), psi_deg=round(math.degrees(c.psi), 3),
                         source_kW=round(r["source_W"] / 1e3, 2), inband_pct=r["inband_pct"],
                         settings={k: r[k] for k in keys}))
    worst = max(rows, key=lambda r: r["source_kW"])
    res = dict(design=name, folder=folder, mode=mode, freq_hz=full.freq_hz, line_loss_db=full.line_loss_db,
               n_cases=len(rows), wall_s=round(wall, 1), cpu_s=round(sum(p[2] for p in parts), 1), workers=n,
               worst=dict(label=worst["label"], source_kW=worst["source_kW"]),
               over_cap=sum(r["source_kW"] > CAP_W / 1e3 for r in rows),
               below_target=sum(r["inband_pct"] < full.coverage_target_pct for r in rows), rows=rows)
    save_json(res, os.path.join(OUT, "%s_%s.json" % (name, mode)))
    return res


def table(name, results):
    """Compact text table of one design: per case the source kW / in-band % of every mode and the last mode's
    settings, then the summary lines."""
    modes = list(results)
    last = results[modes[-1]]
    lines = ["%s (%s)" % (name, last["folder"]),
             "case  label                                " + "".join("%-18s" % ("%s kW / in-band" % m) for m in modes)
             + "settings (%s, mm)" % modes[-1]]
    for i, r in enumerate(last["rows"]):
        cells = "".join("%7.2f / %5.1f %%   " % (results[m]["rows"][i]["source_kW"], results[m]["rows"][i]["inband_pct"])
                        for m in modes)
        lines.append("%4d  %-36s %s%s" % (r["case"], r["label"], cells,
                                          ", ".join("%s %g" % kv for kv in r["settings"].items())))
    for m in modes:
        x = results[m]
        lines.append("%-6s: worst %.2f kW at %s; %d of %d cases over %.0f kW; %d below the target; %.0f s wall "
                     "(%.0f s CPU, %d workers)" % (m, x["worst"]["source_kW"], x["worst"]["label"], x["over_cap"],
                                                     x["n_cases"], CAP_W / 1e3, x["below_target"], x["wall_s"],
                                                     x["cpu_s"], x["workers"]))
    return "\n".join(lines)


def main(workers=4, modes=("coarse", "dense")):
    text = []
    for name, folder in DESIGNS.items():
        results = {m: run(name, folder, m, workers) for m in modes}
        text.append(table(name, results))
        print(text[-1] + "\n", flush=True)
    with open(os.path.join(OUT, "summary.txt"), "w") as fh:
        fh.write("\n\n".join(text) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4,
         tuple(sys.argv[2].split(",")) if len(sys.argv) > 2 else ("coarse", "dense"))
