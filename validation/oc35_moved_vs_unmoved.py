"""Optimised 35 m offset Cassegrain at one range (default 16.5 km, 55 kft at 20 deg slant): the density profile with the sub
moved to focus that range (the design's own setting) against the sub not moved (focus at infinity), each normalised to its own
peak, plus the absolute peak densities. Same model as validation/oc35_beam_radius.py (GO aperture field + Fresnel, heading 0).

    python -m validation.oc35_moved_vs_unmoved     -> <OUT>/beam_radius/oc35_moved_vs_unmoved.json
"""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import designer
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import em                                                # noqa: E402
from reflector_design.beamdesign.horn import use as horn_use                                        # noqa: E402
from reflector_design.validation import design_review_optimised as dro                              # noqa: E402
from reflector_design.validation.oc35_density_profile import cuts                                   # noqa: E402

ALT_KFT, ANG = float(os.environ.get("MV_ALT", "55")), 20.0


def run(D=35.0):
    best = json.load(open(os.path.join(dro.OUT, "horn", "offset_cassegrain_%g.json" % D)))["best"]
    choice = tuple(best["choice"])
    spec = dro.make_spec("offset_cassegrain", ranges=[dro.range_m(ALT_KFT, ANG)], angles=[ANG])
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    geo, fp, info, ad, ev = designer._operate(spec, D, choice)
    _, _, _, _, rect, cases = designer.build_adapter(spec, D, choice)
    keys = [a[1] for a in ad.axes]
    lam = em.cfg.lam
    out = []
    for c, r in zip(cases, ev["rows"]):
        if round(math.degrees(c.phi)) != 0:
            continue
        sd = dict(zip(keys, (r[k] if k.endswith("_m") else r[k] / 1e3 for k in keys)))
        cx, cy = ad.centre(c)
        for label, T, aim in (("sub moved to focus (dx %.0f, dz %.0f mm)" % (sd["sub_dx_mm"] * 1e3, sd["sub_dz_mm"] * 1e3),
                               (sd["sub_dx_mm"], 0.0, sd["sub_dz_mm"]), sd.get("aim_dx_m", 0.0)),
                              ("sub not moved (focus at infinity)", (0.0, 0.0, 0.0), 0.0)):
            f = geo.aperture_field(T)
            xs, ys, A, h = np.asarray(f[0], float), np.asarray(f[1], float), np.asarray(f[2], complex), f[3]
            res = cuts(xs, ys, A, h, c.R, cx + aim, cy, lam, D)
            res.update(label=label, range_km=c.R / 1e3, T_mm=[1e3 * v for v in T], source_W_row=r["source_W"],
                       inband_pct_row=r["inband_pct"])
            out.append(res)
            print(label, "r(-3 dB) %.2f m, peak %.4g W/m2 per W" % (res["r_m"], res["peak_W_m2_per_W"]), flush=True)
    os.makedirs(os.path.join(dro.OUT, "beam_radius"), exist_ok=True)
    json.dump(dict(D=D, curves=out), open(os.path.join(dro.OUT, "beam_radius", "oc35_moved_vs_unmoved.json"), "w"))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    run()
