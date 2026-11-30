"""Power-density profile of the optimised 35 m offset Cassegrain, normalised to the peak, at each focus setting's own range.

Same settings and model as validation/oc35_beam_radius.py (20 deg slant, 55 / 60 / 65 / 70 / 75 kft focus settings,
heading 0, GO aperture field + Fresnel). Cuts through the density peak along the dish x and y axes at the range each
setting is focused for, S / S_peak versus lateral offset from the peak; the unmoved sub is shown at the 75 kft range.

    python -m validation.oc35_density_profile     -> <OUT>/beam_radius/oc35_density_profile.json
"""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import designer, em
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import nearfield                                     # noqa: E402
from reflector_design.beamdesign.horn import use as horn_use                                        # noqa: E402
from reflector_design.validation import design_review_optimised as dro                              # noqa: E402
from reflector_design.validation.oc35_beam_radius import radius_at, ALTS_KFT                        # noqa: E402

HALF = 60.0          # half-length of the cut, m


def cuts(xs, ys, A, h, R, x0, y0, lam, D):
    r = radius_at(xs, ys, A, h, R, x0, y0, lam, D)
    px, py = r["peak_x"], r["peak_y"]
    u = np.linspace(-HALF, HALF, 481)
    sx = nearfield.fresnel_grid(xs, ys, A, h, R, px + u, [py])[:, 0]
    sy = nearfield.fresnel_grid(xs, ys, A, h, R, [px], py + u)[0, :]
    pk = max(sx.max(), sy.max(), r["peak"])
    return dict(u_m=u.tolist(), sx=(sx / pk).tolist(), sy=(sy / pk).tolist(), peak_W_m2_per_W=float(pk), r_m=r["r_m"])


def run(D=35.0):
    best = json.load(open(os.path.join(dro.OUT, "horn", "offset_cassegrain_%g.json" % D)))["best"]
    choice = tuple(best["choice"])
    ang = 20.0
    spec = dro.make_spec("offset_cassegrain", ranges=[dro.range_m(k, ang) for k in ALTS_KFT], angles=[ang])
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    geo, fp, info, ad, ev = designer._operate(spec, D, choice)
    _, _, _, _, rect, cases = designer.build_adapter(spec, D, choice)
    keys = [a[1] for a in ad.axes]
    lam = em.cfg.lam
    out = []
    items = []
    for c, r in zip(cases, ev["rows"]):
        if round(math.degrees(c.phi)) != 0:
            continue
        sd = dict(zip(keys, (r[k] if k.endswith("_m") else r[k] / 1e3 for k in keys)))
        cx, cy = ad.centre(c)
        items.append(dict(alt=round((c.R * math.cos(math.radians(ang)) + dro.SITE_M) / dro.FT / 1e3), R=c.R,
                          T=(sd["sub_dx_mm"], 0.0, sd["sub_dz_mm"]), aim=sd.get("aim_dx_m", 0.0), cx=cx, cy=cy))
    last = items[-1]
    items.append(dict(alt=None, R=last["R"], T=(0.0, 0.0, 0.0), aim=0.0, cx=last["cx"], cy=last["cy"]))
    for it in items:
        f = geo.aperture_field(it["T"])
        xs, ys, A, h = np.asarray(f[0], float), np.asarray(f[1], float), np.asarray(f[2], complex), f[3]
        c = cuts(xs, ys, A, h, it["R"], it["cx"] + it["aim"], it["cy"], lam, D)
        c.update(label=("focus %.1f km (%g kft)" % (it["R"] / 1e3, it["alt"])) if it["alt"] else "sub not moved, at %.1f km" % (it["R"] / 1e3),
                 range_km=it["R"] / 1e3, T_mm=[1e3 * v for v in it["T"]])
        out.append(c)
        print(c["label"], "r(-3dB) %.1f m" % c["r_m"], flush=True)
    os.makedirs(os.path.join(dro.OUT, "beam_radius"), exist_ok=True)
    json.dump(dict(D=D, curves=out), open(os.path.join(dro.OUT, "beam_radius", "oc35_density_profile.json"), "w"))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    run()
