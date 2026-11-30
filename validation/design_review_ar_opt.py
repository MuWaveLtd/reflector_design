"""Axial ratio (AR) of the output beam on the wing rectenna for the optimised 35 m designs of the design review
(validation/design_review_optimised.py): each type's cached horn (designs/design_review_opt/horn/<type>_35.json),
corner ranges (55 / 75 kft over the 1300 m site) at slant 0 / 20 / 30 deg, both wing headings, at each case's
least-power setting (settings_search "global", re-pointing on the offset types).

Method as validation/POLARISATION.md (beamdesign/polarisation.py): GO vector trace feed -> (sub) -> main with PEC
reflections (Balanis 15.4.1) gives the aperture cross/co ratio Q; co field A and cross field A*Q are Fresnel-propagated
to every wing cell; AR per cell (Balanis 2-66/2-67). Polariser defect 0 and 0.5 dB. Requirement (Gabriel, 10 Nov 2026):
AR < 3 dB on the output beam at the rectenna.

    python -m validation.design_review_ar_opt [type ...]     env BEAMDESIGN_OUT as design_review_optimised
Output: <OUT>/ar/<type>.json (rows per case) and a printed table.
"""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import designer, em
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import polarisation as pol                      # noqa: E402
from reflector_design.beamdesign.horn import use as horn_use                                    # noqa: E402
from reflector_design.beamdesign.geometries.common import case_values                           # noqa: E402
from reflector_design.beamdesign.tolerance import GRID_N                                        # noqa: E402
from reflector_design.validation import design_review_optimised as dro                          # noqa: E402

ANGLES = (0.0, 20.0, 30.0)
KIND = {"offset_cassegrain": "offset_gregorian", "offset_gregorian": "offset_gregorian",
        "cassegrain": "cassegrain", "gregorian": "gregorian"}


def run(ant, D=35.0):
    best = json.load(open(os.path.join(dro.OUT, "horn", "%s_%g.json" % (ant, D))))["best"]
    choice = tuple(best["choice"])
    out = []
    for ang in ANGLES:
        spec = dro.make_spec(ant, ranges=[dro.range_m(k, ang) for k in (55, 75)], angles=[ang])
        em.set_frequency(spec.freq_hz)
        horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
        geo, fp, info, ad, ev = designer._operate(spec, D, choice)
        _, _, _, _, rect, cases = designer.build_adapter(spec, D, choice)
        keys = [a[1] for a in ad.axes]
        cone = math.degrees(getattr(geo, "theta_e", None) or math.radians(choice[0]))
        th = np.arange(0, 30.01, 0.5); fa = pol.feed_ar_db(fp, th)
        for c, r in zip(cases, ev["rows"]):
            s = tuple(r[k] if k.endswith("_m") else r[k] / 1e3 for k in keys)
            sd = dict(zip(keys, s))
            if KIND[ant] == "offset_gregorian":
                T = (sd["sub_dx_mm"], 0.0, sd["sub_dz_mm"]); aim = sd.get("aim_dx_m", 0.0)
                f = geo.aperture_field(T); field = (np.asarray(f[0]), np.asarray(f[1]), np.asarray(f[2], complex), f[3])
                cx, cy = ad.centre(c)
            else:
                T, aim = None, 0.0
                f = ad.field(s); f.rect = rect; g = f.to_grid(GRID_N)
                field = (np.asarray(g.f[0]), np.asarray(g.f[1]), np.asarray(g.f[2], complex), g.f[3]); cx, cy = ad.centre(c)
            res = dict(antenna=ant, D=D, slant_deg=ang, range_m=round(c.R, 1), heading_deg=round(math.degrees(c.phi)),
                       horn_ar_edge_dB=float(np.interp(cone, th, fa)), horn_ar_max30_dB=float(fa.max()),
                       horn_ar_first_over_3dB_deg=float(th[fa > 3][0]) if (fa > 3).any() else None, source_kW=r["source_W"] / 1e3)
            for p in (0.0, 0.5):
                Q, hand, _ = pol.aperture_ratio(KIND[ant], geo, fp, field[0], field[1], cone * 1.02, w=pol.polariser(p), T=T)
                ar, co, xp = pol.rectenna_ar(case_values, rect, field, Q, c, cx + aim, cy)
                ar = np.asarray(ar)
                res["pol%.1f" % p] = dict(mean=float(ar.mean()), max=float(ar.max()), p95=float(np.percentile(ar, 95)),
                                          cross_dB=float(10 * np.log10(xp.sum() / co.sum())))
            out.append(res)
            print("%-17s slant %2.0f R %6.0f h%2d | AR mean %.2f max %.2f (0.5 dB polariser max %.2f) cross %.1f dB | horn edge %.1f dB"
                  % (ant, ang, res["range_m"], res["heading_deg"], res["pol0.0"]["mean"], res["pol0.0"]["max"],
                     res["pol0.5"]["max"], res["pol0.0"]["cross_dB"], res["horn_ar_edge_dB"]), flush=True)
    os.makedirs(os.path.join(dro.OUT, "ar"), exist_ok=True)
    json.dump(out, open(os.path.join(dro.OUT, "ar", "%s.json" % ant), "w"), indent=1)
    return out


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for a in (sys.argv[1:] or list(dro.TYPES)):
        run(a)
