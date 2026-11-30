"""Axial ratio (AR) of the radiated beam versus angle off the main beam boresight, 0-30 deg, for the optimised
35 m offset Cassegrain (horn and settings of designs/design_review_opt: horn/offset_cassegrain_35.json, global focus
search, re-pointing), one curve per swept range (55 / 75 kft x slant 0 / 20 / 30 deg, heading 0).

Method (approximate: scalar, no obliquity factor; the project's GO polarisation model, validation/POLARISATION.md):
  * co field A = geo.aperture_field(T) (the design's own aperture field, focused by the sub move T);
    cross field A*Q with Q the traced cross/co ratio of the circular components (polarisation.aperture_ratio);
  * both are interpolated to lambda/1.4 spacing (the design grid is 7 lambda, which aliases beyond ~4 deg) and
    summed in the far field, E(kx, ky) = sum A exp(j (kx x + ky y)), along the two principal cuts through the beam peak;
  * AR = (|E_co| + |E_x|) / | |E_co| - |E_x| |  (Milligan Sec. 1-11), < 3 dB required.
Accuracy: GO aperture field (no edge diffraction), so sidelobe and far-out levels are indicative; the main beam and
first sidelobes are reliable. Beyond ~10 deg the interpolated aperture and the missing obliquity factor matter.

    python -m validation.oc35_ar_vs_angle      -> <OUT>/ar/oc35_ar_vs_angle.json
"""
import json, math, os, sys, warnings
import numpy as np
import numba

from reflector_design.beamdesign import designer, em
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from scipy.interpolate import RegularGridInterpolator                                  # noqa: E402
from reflector_design.beamdesign import polarisation as pol                               # noqa: E402
from reflector_design.beamdesign.horn import use as horn_use                                            # noqa: E402
from reflector_design.validation import design_review_optimised as dro                                  # noqa: E402

UP = 8
TH = np.unique(np.concatenate([np.arange(0.0, 2.0, 0.01), np.arange(2.0, 30.0001, 0.05)]))


def upsample(xs, ys, F, up=UP):
    x2 = np.linspace(xs[0], xs[-1], (len(xs) - 1) * up + 1)
    y2 = np.linspace(ys[0], ys[-1], (len(ys) - 1) * up + 1)
    X, Y = np.meshgrid(x2, y2, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel()], -1)
    re = RegularGridInterpolator((xs, ys), F.real, bounds_error=False, fill_value=0.0)(pts)
    im = RegularGridInterpolator((xs, ys), F.imag, bounds_error=False, fill_value=0.0)(pts)
    return x2, y2, (re + 1j * im).reshape(X.shape)


@numba.njit(parallel=True, fastmath=False, cache=False)
def _sphere_sum(x, y, A, B, px, py, pz, k, sgn):
    """E_A, E_B at points (px, py, pz) = sum A exp(sgn j k rho) / rho over the aperture grid (z = 0), rho = |P - r|."""
    n = len(px)
    oa = np.zeros(n, np.complex128)
    ob = np.zeros(n, np.complex128)
    for i in numba.prange(n):
        sa = 0j
        sb = 0j
        for ix in range(len(x)):
            dx = px[i] - x[ix]
            for iy in range(len(y)):
                dy = py[i] - y[iy]
                rho = math.sqrt(dx * dx + dy * dy + pz[i] * pz[i])
                e = np.exp(sgn * 1j * k * rho) / rho
                sa += A[ix, iy] * e
                sb += B[ix, iy] * e
        oa[i] = sa
        ob[i] = sb
    return oa, ob


def curves(x, y, Aco, Axp, k, R, xc, yc, geom_up):
    """AR versus angle on the sphere of radius R about the aperture centre (xc, yc), per principal cut, with the focus
    sign chosen as the one that focuses (larger on-axis co field)."""
    t = np.radians(TH)
    res = dict(cuts={})
    # focus sign and beam-peak direction from a small angular map (the beam at its focus is ~ 10 m wide)
    g = np.radians(np.linspace(-1.2, 1.2, 49))
    best = None
    for sgn in (-1.0, 1.0):
        pts = [(xc + R * math.sin(a), yc + R * math.sin(b), R * math.sqrt(max(1 - math.sin(a) ** 2 - math.sin(b) ** 2, 0)))
               for a in g for b in g]
        P = np.array(pts)
        co, _ = _sphere_sum(x, y, Aco, Axp, P[:, 0], P[:, 1], P[:, 2], k, sgn)
        m = np.abs(co).max()
        if best is None or m > best[0]:
            best = (m, sgn, np.unravel_index(np.argmax(np.abs(co)), (49, 49)))
    _, sgn, (i, j) = best
    a0, b0 = g[i], g[j]
    res["peak_offset_deg"] = [math.degrees(a0), math.degrees(b0)]
    res["sign"] = sgn
    for name, (dx, dy) in (("x", (1.0, 0.0)), ("y", (0.0, 1.0))):
        sx, sy = math.sin(a0) + np.sin(t) * dx, math.sin(b0) + np.sin(t) * dy
        P = np.stack([xc + R * sx, yc + R * sy, R * np.sqrt(np.maximum(1 - sx ** 2 - sy ** 2, 0))], -1)
        co, xp = _sphere_sum(x, y, Aco, Axp, P[:, 0], P[:, 1], P[:, 2], k, sgn)
        a_, b_ = np.abs(co), np.abs(xp)
        with np.errstate(divide="ignore", invalid="ignore"):
            ar = np.where(np.abs(a_ - b_) > 0, (a_ + b_) / np.abs(a_ - b_), np.inf)
        res["cuts"][name] = dict(ar_dB=(20 * np.log10(ar)).tolist(), co_rel_dB=(20 * np.log10(a_ / a_[0])).tolist(),
                                 xp_rel_dB=(20 * np.log10(np.maximum(b_, 1e-30) / a_[0])).tolist())
    return res


def run(D=35.0):
    best = json.load(open(os.path.join(dro.OUT, "horn", "offset_cassegrain_%g.json" % D)))["best"]
    choice = tuple(best["choice"])
    out = []
    for ang in (0.0, 20.0, 30.0):
        spec = dro.make_spec("offset_cassegrain", ranges=[dro.range_m(k, ang) for k in (55, 75)], angles=[ang])
        em.set_frequency(spec.freq_hz)
        horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
        geo, fp, info, ad, ev = designer._operate(spec, D, choice)
        _, _, _, _, rect, cases = designer.build_adapter(spec, D, choice)
        keys = [a[1] for a in ad.axes]
        cone = math.degrees(geo.theta_e)
        for c, r in zip(cases, ev["rows"]):
            if round(math.degrees(c.phi)) != 0:
                continue
            sd = dict(zip(keys, (r[k] if k.endswith("_m") else r[k] / 1e3 for k in keys)))
            T = (sd["sub_dx_mm"], 0.0, sd["sub_dz_mm"])
            f = geo.aperture_field(T)
            xs, ys = np.asarray(f[0], float), np.asarray(f[1], float)
            A = np.asarray(f[2], complex)
            Q, hand, _ = pol.aperture_ratio("offset_gregorian", geo, fp, xs, ys, cone * 1.02, T=T)
            x, y, Aco = upsample(xs, ys, A)
            _, _, Axp = upsample(xs, ys, A * Q)
            res = curves(x, y, Aco, Axp, 2 * math.pi / em.cfg.lam, c.R, 0.5 * (xs[0] + xs[-1]), 0.5 * (ys[0] + ys[-1]), UP)
            res.update(range_km=round(c.R / 1e3, 2), slant_deg=ang, alt_kft=55 if c.R == min(cc.R for cc in cases) else 75)
            out.append(res)
            print("R %.1f km slant %.0f: peak offset %s deg; AR dB at 0/0.05/0.1/1/5/10/30 deg (x cut): %s" % (
                res["range_km"], ang, [round(v, 3) for v in res["peak_offset_deg"]],
                [round(res["cuts"]["x"]["ar_dB"][int(np.argmin(abs(TH - a)))], 1) for a in (0, 0.05, 0.1, 1, 5, 10, 30)]), flush=True)
    os.makedirs(os.path.join(dro.OUT, "ar"), exist_ok=True)
    json.dump(dict(theta_deg=TH.tolist(), rows=out), open(os.path.join(dro.OUT, "ar", "oc35_ar_vs_angle.json"), "w"))
    return out


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    run()
