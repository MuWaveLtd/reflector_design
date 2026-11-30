"""Design review: wing coverage (% of cells in 25-40 W/m^2) against source power for the 35 m offset Cassegrain at
its worst review-envelope cases, at each case's least-power (F2) sub setting from the type sweep
(designs/design_review/type/OC_H2_least_power.json). Shows how much power above the least power buys coverage.

    python -m validation.design_review_covpower  ->  designs/design_review/covpower/covpower.json
"""
import json, os, sys, warnings
import numpy as np

from reflector_design.validation import design_review_sweeps as drs
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                   # noqa: E402
from reflector_design.validation import trade_study as ts          # noqa: E402

CASES = [(75, 20.0), (75, 0.0), (65, 10.0), (55, 0.0)]


def main():
    warnings.simplefilter("ignore")
    t = json.load(open(os.path.join(drs.OUT, "type", "OC_H2_least_power.json")))
    P = np.arange(40e3, 140.01e3, 0.2e3)
    out = []
    for alt, psi in CASES:
        sd = ts.spec_dict(dict(drs.OC, horn="H2"), [drs.range_m(alt, psi)], [psi], drs.HEADINGS)
        spec = ts.make_spec(sd)
        ad, rect, cases = trade.build(spec, 35.0, drs.BASE_OC)
        line = 10 ** (spec.line_loss_db / 10)
        for c in cases:
            h = round(np.degrees(c.phi))
            row = [r for r in t["rows"] if r["alt_kft"] == alt and r["slant_deg"] == psi and r["heading_deg"] == h][0]
            f = ad.field(tuple(x / 1e3 for x in row["setting_mm"]))
            v = trade._densities(ad, rect, f, c)
            cov = [100.0 * np.mean((p / line * v >= spec.s_lo) & (p / line * v <= spec.s_hi)) for p in P]
            out.append(dict(alt_kft=alt, slant_deg=psi, heading_deg=h, least_kW=row["kW"], setting_mm=row["setting_mm"],
                            P_kW=list(P / 1e3), coverage_pct=cov))
            print(alt, psi, h, row["kW"], max(cov), flush=True)
    os.makedirs(os.path.join(drs.OUT, "covpower"), exist_ok=True)
    json.dump(out, open(os.path.join(drs.OUT, "covpower", "covpower.json"), "w"), default=float)


if __name__ == "__main__":
    main()
