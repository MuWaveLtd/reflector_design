"""Dense sub-setting search for the slant table (designs/slant_scan): the designer's coarse sub-move search clusters on
a few move sizes and can miss (15 km 0 deg went to +233 mm). Here every case is scored by the shared dense search
(beamdesign.search.dense) in the offset Cassegrain adapter's walk-free (along, across) frame: a 5 mm line scan along
the walk-free axis, a line scan across it through the best point, then the pattern search down to 1 mm. At 5.8 GHz,
0.75 dB feed line, same rectenna, band and 80 % target; the objective is the least source power incl. the surface
loss items (search.least_power with the design's full loss budget, as the designer reports it).

Ported onto core/search in refactor task T7 (REFACTOR_PLAN §4). The former script ran its own loops (line -600..300 mm
along at 5 mm, then a +-6 mm x +-4 mm grid at 1 mm) and wrote designs/slant_scan/dense.json; this one writes
dense_v2.json in the same format next to it and prints the change against dense.json. Rows carry the case index and
label (REFACTOR_PLAN §5: never key rows by a rounded range).

    python -m validation.slant_dense_scan [ranges_km]   -> designs/slant_scan/dense_v2.json (log: redirect stdout)
    ranges_km: optional comma list, e.g. 15,16,17 (default 15..24)
"""
import dataclasses
import functools
import json
import math
import os
import sys
import time

import reflector_design.beamdesign as beamdesign
from reflector_design.beamdesign import tolerance
from reflector_design.beamdesign import search

BASE = "designs/range15_30/offset_cassegrain/design.json"
FOLDER = "designs/slant_scan/base_5p8"
OUT = "designs/slant_scan/dense_v2.json"
OLD = "designs/slant_scan/dense.json"
RANGES_KM = list(range(15, 25))
ANGLES = (0, 5, 10, 15, 20, 25, 30)
LINE_MM = range(-600, 301, 20)          # the along line saved per case (line_kW), as the former script saved it


def base():
    """The 35 m offset Cassegrain at 5.8 GHz / 0.75 dB (re-evaluated once from BASE), as a tolerance.Design. Its single
    20 km case calibrates the adapter's walk-free axis, the axis the former script read from design.json."""
    if not os.path.exists(os.path.join(FOLDER, "design.json")):
        old = json.load(open(BASE, encoding="utf-8"))
        d = beamdesign.evaluate_existing(old, dict(freq_hz=5.8e9, line_loss_db=0.75,
                                                   altitudes_m=[old["spec"]["site_altitude_m"] + 20000.0], ground_offsets_m=[0.0]))
        beamdesign.write(d, FOLDER)
    return tolerance.Design(FOLDER)


def main(ranges_km=RANGES_KM):
    D = base()
    ad = D.ad
    # the envelope through Spec's lists: case at altitude site + R cos psi, offset R sin psi (the former case())
    env = dataclasses.replace(D.spec, altitudes_m=None, ground_offsets_m=None,
                              slant_ranges_m=[1e3 * k for k in ranges_km], slant_angles_deg=list(ANGLES)).validate()
    cases = env.cases()
    obj = search.least_power(D.rect, D.spec)          # key -p_horn (W), with ad.lossf = the full loss budget
    # one field cache for all cases: every case's along scan runs at across = 0 from the centre of the bounds, so the
    # 632 along fields are traced once (0.15 MB each on the 98 x 98 grid; 4096 fields <= ~0.6 GB)
    fld = functools.lru_cache(maxsize=4096)(ad.field)
    to_kw = D.line / 1e3                               # horn W -> source kW
    out, t0 = [], time.time()
    for i, c in enumerate(cases):
        scored = {}
        s = search.dense(ad, c, obj, scored=scored, field=fld)
        q = -scored[s][0]
        al, ac = (1e3 * x for x in ad.setting_to_u(s))
        line = {}
        for x in LINE_MM:
            r = obj(ad, c, fld(search.round_key(ad.u_to_setting((x / 1e3, 0.0)))))
            if r is not None and math.isfinite(r[0]):
                line[str(x)] = round(-r[0] * to_kw, 2)
        k, psi = round(c.R / 1e3), round(math.degrees(c.psi))
        out.append(dict(case=i, label=c.label, range_km=k, psi_deg=psi, source_kW=round(q * to_kw, 2),
                        along_mm=round(al, 1), across_mm=round(ac, 1),
                        sub_dx_mm=round(1e3 * s[0], 1), sub_dz_mm=round(1e3 * s[1], 1), line_kW=line))
        print("%2d %-36s %6.2f kW at along %7.1f mm, across %+6.1f mm  (%.0f s)"
              % (i, c.label, q * to_kw, al, ac, time.time() - t0), flush=True)
    json.dump(dict(freq_hz=5.8e9, search="search.dense, least_power, walk-free (along, across) frame", cases=out),
              open(OUT, "w"), indent=1)

    # change against the former dense.json (same case set by (range_km, psi_deg): one heading, so unique)
    if os.path.exists(OLD):
        old = {(r["range_km"], r["psi_deg"]): r for r in json.load(open(OLD))["cases"]}
        print("\ncase  label                                 old kW   new kW   delta   along old/new mm  across old/new mm")
        worst = None
        for r in out:
            o = old.get((r["range_km"], r["psi_deg"]))
            if o is None:
                continue
            dl = 100 * (r["source_kW"] / o["source_kW"] - 1)
            worst = dl if worst is None else max(worst, dl)
            print("%4d  %-36s %7.2f  %7.2f  %+6.2f %%  %7.0f / %7.1f   %5.0f / %6.1f"
                  % (r["case"], r["label"], o["source_kW"], r["source_kW"], dl, o["along_mm"], r["along_mm"],
                     o["across_mm"], r["across_mm"]))
        if worst is not None:
            print("worst delta vs dense.json: %+.2f %% (gate: <= +1 %%)" % worst)
    print("%d cases in %.0f s" % (len(out), time.time() - t0))


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else RANGES_KM)
