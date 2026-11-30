"""TSP6: full-scale vector PO check of the trade-study leader (35 m offset Gregorian H2) on chosen matrix cases.

Same method as trade_study.po_check (TS4's OC check): GO design-model densities vs po_dual.near_field at all wing
cells, each case at its own F2 setting from the matrix, PO scaled by the loss budget without 'sub diffraction'.
po_check is fixed to one (km, deg) at both headings and writes into the screening folder, so this runs a case list
and writes one JSON per case under designs/trade_po/<key>/ (resumable: finished cases are skipped).

    python validation/trade_po_og.py [design_folder] [km:deg:heading ...]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reflector_design.beamdesign import core, po_dual, search
import reflector_design.validation.trade_study as ts                                                      # noqa: E402
from reflector_design.beamdesign import trade                          # noqa: E402
from reflector_design.validation._common import DESIGNS                                       # noqa: E402

DEFAULT = str(DESIGNS / "trade" / "offset_gregorian_H2")
# worst short-range cases first, then the OG's matrix worst case
CASES = [(15, 30, 90), (15, 0, 0), (24, 30, 90), (15, 30, 0), (15, 0, 90)]


def run(folder, cases):
    key = os.path.basename(os.path.normpath(folder))
    out = os.path.join(ts.ROOT, "designs", "trade_po", key)
    os.makedirs(out, exist_ok=True)
    sav = json.load(open(os.path.join(folder, "design.json")))
    m = json.load(open(os.path.join(folder, "matrix.json")))
    F = json.load(open(os.path.join(folder, "point.json")))["focusing"]
    spec = ts.make_spec(sav["spec"])
    ad, rect, all_cases = trade.build(spec, ts.D_M, sav["choice"])
    geo = ad.geo
    diff = next((it["loss_dB"] for it in ad.budget["items"] if it["item"] == "sub diffraction"), 0.0)
    po_scale = ad.lossf * 10 ** (diff / 10)
    feed = po_dual.horn_feed(ad.fp)
    lo, hi = spec.s_lo, spec.s_hi
    for km, deg, heading in cases:
        tag = "R%g_psi%g_h%g" % (km, deg, heading)
        fn = os.path.join(out, tag + ".json")
        if os.path.exists(fn):
            continue
        t0 = time.time()
        i = ts._case_index(m, km, deg, heading)
        case, s = all_cases[i], tuple(m["settings"][F["F2"]["setting_index"][i]])
        field = ad.field(s)
        field.rect = rect
        core._aim(ad, field, case)
        v_go = np.asarray(field.values(case), float) * ad.lossf * case.factor
        z = geo.z_ap + case.R
        obs = np.array([[field.cx + x, field.cy + y, z] for x, y in rect.project(case)])
        E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", obs, (s[0], 0.0, s[1]))
        v_po = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * po_scale * case.factor
        p_go, _ = trade.case_power(spec, v_go)
        p_po, _ = trade.case_power(spec, v_po)
        np.savez(os.path.join(out, tag + ".npz"), v_go=v_go, v_po=v_po)
        p_h = p_go / 10 ** (spec.line_loss_db / 10)   # horn W at the GO source power
        r = dict(case=case.label, heading_deg=heading, setting_mm=[round(1e3 * x, 2) for x in s],
                 matrix_kW=F["F2"]["per_case_kW"][i], go_kW=round(p_go / 1e3, 3), po_kW=round(p_po / 1e3, 3),
                 po_over_go_power=round(p_po / p_go, 4),
                 po_inband_at_go_power_pct=round(100 * float(np.mean((v_po * p_h >= lo) & (v_po * p_h <= hi))), 2),
                 po_best_inband_pct=round(100 * search.best_coverage(v_po, lo, hi), 2),
                 go_best_inband_pct=round(100 * search.best_coverage(v_go, lo, hi), 2),
                 mean_density_ratio_po_go=round(float(v_po.mean() / v_go.mean()), 4),
                 peak_ratio_po_go=round(float(v_po.max() / v_go.max()), 4),
                 rms_diff_pct=round(100 * float(np.sqrt(np.mean((v_po - v_go) ** 2)) / v_go.mean()), 2),
                 n_cells=len(v_go), po_samples=n, diffraction_item_dB=diff, time_s=round(time.time() - t0, 1))
        json.dump(r, open(fn, "w"), indent=1)
        print(json.dumps(r), flush=True)
    open(os.path.join(out, "done"), "w").write("ok\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    folder = a.pop(0) if a and not a[0][0].isdigit() else DEFAULT
    run(folder, [tuple(float(x) for x in c.split(":")) for c in a] or CASES)
