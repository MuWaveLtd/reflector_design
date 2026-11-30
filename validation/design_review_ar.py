"""Design review: axial ratio (AR) on the wing rectenna for the chosen 35 m offset Cassegrain (dual-mode 14 deg / 12 dB)
at 20 deg slant, 55-75 kft, both headings, at each case's least-power sub setting (re-pointed settings and aim at
55-65 kft wing-across, from designs/design_review/repoint/repoint.json). Method as validation/POLARISATION.md: GO vector
trace feed -> moved sub -> main (PEC reflections) gives the aperture cross/co ratio Q; co field A and cross field A*Q are
Fresnel-propagated to every wing cell; AR per cell. Polariser defect 0 and 0.5 dB.

    python -m validation.design_review_ar  ->  designs/design_review/ar/ar.json
"""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import polarisation as pol
from reflector_design.validation import design_review_sweeps as drs
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                              # noqa: E402
from reflector_design.beamdesign.geometries.common import case_values                         # noqa: E402
from reflector_design.validation import trade_study as ts         # noqa: E402


def main():
    warnings.simplefilter("ignore")
    t = json.load(open(os.path.join(drs.OUT, "type", "OC_H2_least_power.json")))["rows"]
    rep = {(round(r["alt_kft"]), r["heading_deg"]): r for r in json.load(open(os.path.join(drs.OUT, "repoint", "repoint.json")))["rows"]
           if r["slant_deg"] == 20.0}
    out = []
    for alt in (55, 60, 65, 70, 75):
        sd = ts.spec_dict(dict(drs.OC, horn="H2"), [drs.range_m(alt, 20.0)], [20.0], drs.HEADINGS)
        spec = ts.make_spec(sd)
        ad, rect, cases = trade.build(spec, 35.0, drs.BASE_OC)
        geo, fp = ad.geo, ad.fp
        cone = math.degrees(geo.theta_e)
        for c in cases:
            h = round(math.degrees(c.phi))
            row = [r for r in t if r["alt_kft"] == alt and r["slant_deg"] == 20.0 and r["heading_deg"] == h][0]
            s, shift = [x / 1e3 for x in row["setting_mm"]], 0.0
            if h == 90 and (alt, 90) in rep:                       # re-pointed design
                rr = rep[(alt, 90)]
                s, shift = [x / 1e3 for x in rr["repoint_least_mm"]], rr["repoint_least_shift_m"]
            T = (s[0], 0.0, s[1])
            f = geo.aperture_field(T)
            field = (np.asarray(f[0]), np.asarray(f[1]), np.asarray(f[2], complex), f[3])
            cx, cy = ad.centre(c)
            res = dict(alt_kft=alt, heading_deg=h, setting_mm=[round(1e3 * x, 1) for x in s], aim_shift_m=shift)
            for pdb in (0.0, 0.5):
                Q, hand, _ = pol.aperture_ratio("offset_gregorian", geo, fp, field[0], field[1], cone * 1.02,
                                                w=pol.polariser(pdb), T=T)
                ar, co, xp = pol.rectenna_ar(case_values, rect, field, Q, c, cx + shift, cy)
                ar = np.asarray(ar)
                res["pol%.1f" % pdb] = dict(mean=float(ar.mean()), max=float(ar.max()), p95=float(np.percentile(ar, 95)),
                                            cross_dB=float(10 * np.log10(np.sum(xp) / np.sum(co))))
            out.append(res)
            print(res, flush=True)
    os.makedirs(os.path.join(drs.OUT, "ar"), exist_ok=True)
    json.dump(out, open(os.path.join(drs.OUT, "ar", "ar.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
