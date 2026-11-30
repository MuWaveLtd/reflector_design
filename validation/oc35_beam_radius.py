"""-3 dB beam radius versus propagation distance for the optimised 35 m offset Cassegrain, one curve per focus setting.

Focus settings = the design's per-range sub moves (and mount re-pointing), heading 0, default: 55, 60, 65, 70, 75 kft over
the 1300 m site at 20 deg slant (16.5 ... 22.9 km; env BR_SLANTS / BR_ALTS change the set), plus the unmoved sub.
For every setting the design's aperture field (geo.aperture_field(T), GO) is propagated with the package's Fresnel model
(nearfield.fresnel_grid, the model of the design search) to a set of distances R on a plane normal to the beam axis. The
-3 dB region is the set of points with density >= half the peak density of that plane; the radius is that of the circle of
equal area, sqrt(A / pi), and the half-widths along the dish x and y axes are reported too. The peak is located on a
coarse grid then refined (the sub move steers the beam slightly).

    python -m validation.oc35_beam_radius     -> <OUT>/beam_radius/oc35_beam_radius.json
"""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import designer, em
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import nearfield                                     # noqa: E402
from reflector_design.beamdesign.horn import use as horn_use                                        # noqa: E402
from reflector_design.validation import design_review_optimised as dro                              # noqa: E402

DISTS_KM = list(np.arange(3.0, 41.0, 0.5))
SLANTS = [float(a) for a in os.environ.get("BR_SLANTS", "20").split(",")]       # default: the 20 deg slant case
ALTS_KFT = [float(a) for a in os.environ.get("BR_ALTS", "55,60,65,70,75").split(",")]


def radius_at(xs, ys, A, h, R, x0, y0, lam, D):
    """(peak density, equal-area -3 dB radius, half-width x, half-width y, peak x, peak y) at distance R.

    Three passes: a coarse grid finds the peak (the sub move steers the beam), a medium grid sizes the beam, and a fine
    grid of ~r/80 cells measures the -3 dB area. The area is counted with sub-cell edge weights (each cell contributes
    the fraction of it above half the peak, estimated from the local gradient), so it varies smoothly with R."""
    n = 81
    L = 400.0
    X = x0 + np.linspace(-L, L, n)
    Y = y0 + np.linspace(-L, L, n)
    S = nearfield.fresnel_grid(xs, ys, A, h, R, X, Y)
    i, j = np.unravel_index(np.argmax(S), S.shape)
    px, py = X[i], Y[j]
    r_est = 0.9 * lam * R / D * 1.0 + 3.0
    for _ in range(3):
        L = 3.0 * r_est
        X = px + np.linspace(-L, L, 121)
        Y = py + np.linspace(-L, L, 121)
        S = nearfield.fresnel_grid(xs, ys, A, h, R, X, Y)
        i, j = np.unravel_index(np.argmax(S), S.shape)
        px, py = X[i], Y[j]
        m = S >= 0.5 * S.max()
        r_est = max(math.sqrt(m.sum() * (X[1] - X[0]) * (Y[1] - Y[0]) / math.pi), 1.0)
        if not (m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any()):
            break
    L = 2.2 * r_est
    n = 241
    X = px + np.linspace(-L, L, n)
    Y = py + np.linspace(-L, L, n)
    S = nearfield.fresnel_grid(xs, ys, A, h, R, X, Y)
    S = S / S.max()
    dx, dy = X[1] - X[0], Y[1] - Y[0]
    gx, gy = np.gradient(S, dx, dy)
    g = np.maximum(np.hypot(gx * dx, gy * dy), 1e-9)               # change of S across one cell
    w = np.clip((S - 0.5) / g + 0.5, 0.0, 1.0)
    w[S < 0.5 - g] = 0.0
    w[S > 0.5 + g] = 1.0
    area = w.sum() * dx * dy
    m = S >= 0.5
    ix = np.where(m.any(axis=1))[0]
    iy = np.where(m.any(axis=0))[0]
    return dict(R_km=R / 1e3, peak=float(nearfield.fresnel_grid(xs, ys, A, h, R, [px], [py])[0, 0]),
                r_m=float(math.sqrt(area / math.pi)), hx_m=float((ix[-1] - ix[0]) * dx / 2),
                hy_m=float((iy[-1] - iy[0]) * dy / 2), peak_x=float(px), peak_y=float(py))


def run(D=35.0):
    best = json.load(open(os.path.join(dro.OUT, "horn", "offset_cassegrain_%g.json" % D)))["best"]
    choice = tuple(best["choice"])
    settings = []
    for ang in SLANTS:
        spec = dro.make_spec("offset_cassegrain", ranges=[dro.range_m(k, ang) for k in ALTS_KFT], angles=[ang])
        em.set_frequency(spec.freq_hz)
        horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
        geo, fp, info, ad, ev = designer._operate(spec, D, choice)
        _, _, _, _, rect, cases = designer.build_adapter(spec, D, choice)
        keys = [a[1] for a in ad.axes]
        for c, r in zip(cases, ev["rows"]):
            if round(math.degrees(c.phi)) != 0:
                continue
            sd = dict(zip(keys, (r[k] if k.endswith("_m") else r[k] / 1e3 for k in keys)))
            cx, cy = ad.centre(c)
            settings.append(dict(label="focus %.1f km (%.0f° slant, %g kft)" % (c.R / 1e3, ang, round((c.R * math.cos(math.radians(ang)) + dro.SITE_M) / dro.FT / 1e3)), range_km=c.R / 1e3, slant=ang,
                                 T=(sd["sub_dx_mm"], 0.0, sd["sub_dz_mm"]), aim=sd.get("aim_dx_m", 0.0), cx=cx, cy=cy))
        gref = geo
    settings.append(dict(label="sub not moved (focus at infinity)", range_km=None, slant=None, T=(0.0, 0.0, 0.0), aim=0.0,
                         cx=settings[0]["cx"], cy=settings[0]["cy"]))
    lam = em.cfg.lam
    out = []
    for st in sorted(settings, key=lambda s: (s["range_km"] is None, s["range_km"] or 0)):
        f = gref.aperture_field(st["T"])
        xs, ys, A, h = np.asarray(f[0], float), np.asarray(f[1], float), np.asarray(f[2], complex), f[3]
        rows = [radius_at(xs, ys, A, h, R * 1e3, st["cx"] + st["aim"], st["cy"], lam, D) for R in DISTS_KM]
        out.append(dict(label=st["label"], range_km=st["range_km"], slant=st["slant"], T_mm=[1e3 * v for v in st["T"]],
                        aim_m=st["aim"], rows=rows))
        print(st["label"], "r(-3dB) at 5/10/15/20/25/30/40 km:", [round(r["r_m"], 1) for r in rows if r["R_km"] in (5, 10, 15, 20, 25, 30, 40)], flush=True)
    os.makedirs(os.path.join(dro.OUT, "beam_radius"), exist_ok=True)
    json.dump(dict(D=D, choice=list(choice), curves=out), open(os.path.join(dro.OUT, "beam_radius", "oc35_beam_radius.json"), "w"), indent=1)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    run()
