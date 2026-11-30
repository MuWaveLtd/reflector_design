"""ALMA near-field holography benchmark (Baars, Lucas, Mangum, Lopez-Perez, IEEE AP Magazine 49(5), 2007;
arXiv:0710.4244): a 12 m prime-focus-fed paraboloid (f/D 0.4) focused on a 104.02 GHz transmitter at R = 315 m
(302 m for the AEC prototype), well inside 2D^2/lambda = 104 km, by an axial feed shift.

Published (Sec. II-B, Fig. 3, Fig. 4):
  * axial feed defocus that focuses the antenna on the tower: delta_f ~ 96-98 mm (Fig. 3 scans 96-102 mm)
  * residual path error over the aperture after that refocus: about +-3 mm (R = 315 m)
Reproduced here, independently of the paper's series expansions:
  1. exact geometry: path from the tower to each dish point and on to the displaced feed (no expansion), the feed
     shift minimising the illumination-weighted rms path error, and the residual error's peak-to-peak
  2. wave optics (a prediction, not in the paper): received power at the feed versus delta_f by reciprocity: the GO
     aperture field of the displaced feed (exact path, the paper's Eq. 18 geometry), propagated to the tower by an
     exact Rayleigh-Sommerfeld sum and by the package's Fresnel propagator (beamdesign.nearfield.fresnel_map). With
     a residual of about +-1 wavelength the beam is aberrated: the power peak is not at the least-path-error shift
     (the paper picks the latter and removes the residual in software), so this checks the propagator, not delta_f
  3. the Fresnel approximation's own error at this range: the r^4 / 8 R^3 term
(The paper's eps map, Fig. 4, needs its scan angle, which the text does not give, so it is not compared.)
The feed illumination is the paper's: 6 dB feed taper at the rim plus 2.5 dB free-space taper (Sec. III-C1).
R is taken from the aperture plane through the focus; a 5 m ambiguity in that reference moves delta_f by ~1 mm.

    python -m validation.alma_holography      -> validation/alma_holography.json
"""
import json, math, os
import numpy as np
from reflector_design.beamdesign import em
from reflector_design.beamdesign.nearfield import fresnel_map

D, F = 12.0, 4.8
FREQ = 104.02e9
CASES = {"VertexRSI": 315.0, "AEC": 302.0}
FEED_TAPER_DB = 6.0
REF = dict(delta_f_mm=(96.0, 98.0), residual_pp_mm=6.0)


def feed_amp(th, te):
    """Feed field amplitude: cos^q giving FEED_TAPER_DB at the rim angle te."""
    n = math.log(10 ** (-FEED_TAPER_DB / 20)) / math.log(math.cos(te))
    return np.cos(np.minimum(th, math.pi / 2 - 1e-6)) ** n


def path_error(r, df, R):
    """Exact one-way path tower -> dish point (radius r) -> feed at (0, 0, F + df), minus its value at r = 0;
    tower on the axis at R beyond the focal plane z = F."""
    z = r * r / (4 * F)
    L = np.hypot(r, F + R - z) + np.hypot(r, F + df - z)
    L0 = (F + R) + (F + df)
    return L - L0


def geometry(R):
    """Feed shift minimising the illumination-weighted rms path error (piston removed), and its residual."""
    r = np.linspace(0, D / 2, 4001)
    te = 2 * math.atan(D / (4 * F))
    th = 2 * np.arctan(r / (2 * F))
    w = (feed_amp(th, te) * np.cos(th / 2) ** 2) ** 2 * r          # aperture power weight (space attenuation)
    best = None
    for df in np.arange(0.060, 0.130, 0.0001):
        e = path_error(r, df, R)
        e = e - np.sum(w * e) / np.sum(w)
        rms = math.sqrt(np.sum(w * e * e) / np.sum(w))
        if best is None or rms < best[1]:
            best = (df, rms, float(e.max() - e.min()))
    return dict(delta_f_mm=round(1e3 * best[0], 2), weighted_rms_mm=round(1e3 * best[1], 3), residual_pp_mm=round(1e3 * best[2], 2),
                paraxial_f2_over_R_minus_f_mm=round(1e3 * F * F / (R - F), 2))


def aperture_field(df, h, lam):
    """GO aperture field in the focal plane z = F for the feed at (0, 0, F + df): amplitude from the feed pattern and
    space attenuation, phase from the exact feed -> dish -> aperture-plane path (the paper's Eq. 18 geometry)."""
    n = int(D / h)
    xs = (np.arange(n) - (n - 1) / 2) * h
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    r = np.hypot(X, Y)
    z = r * r / (4 * F)
    te = 2 * math.atan(D / (4 * F))
    rho = np.hypot(r, F + df - z)                         # feed to dish point
    th = np.arccos(np.clip((F + df - z) / rho, -1, 1))
    k = 2 * math.pi / lam
    A = np.where(r <= D / 2, feed_amp(th, te) / rho * np.exp(-1j * k * (rho + (F - z))), 0)
    return xs, A


def received(df, R, lam, h, method):
    """|field|^2 at the tower (on the axis, R beyond the focal plane), up to a constant."""
    xs, A = aperture_field(df, h, lam)
    k = 2 * math.pi / lam
    if method == "rs":                                     # exact Rayleigh-Sommerfeld (far from the aperture: 1/r, no Fresnel)
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        rr = np.sqrt(X * X + Y * Y + R * R)
        return float(abs(np.sum(A * np.exp(-1j * k * rr) * (R / rr) / rr)) ** 2)
    em.set_frequency(299792458.0 / lam)
    m = fresnel_map(xs.tolist(), xs.tolist(), A.tolist(), h, R, [0.0], [0.0])
    return float(m[0][0])


def wave(R, lam, h):
    out = {}
    dfs = np.arange(0.070, 0.1201, 0.002)
    for method in ("rs", "fresnel"):
        p = np.array([received(df, R, lam, h, method) for df in dfs])
        out[method] = dict(peak_delta_f_mm=round(1e3 * float(dfs[int(np.argmax(p))]), 1),
                           curve_dB=[round(10 * math.log10(v / p.max()), 3) for v in p])
    out["delta_f_scan_mm"] = [round(1e3 * v) for v in dfs]
    out["rs_vs_fresnel_max_dB"] = round(max(abs(a - b) for a, b in zip(out["rs"]["curve_dB"], out["fresnel"]["curve_dB"])), 4)
    return out


def fresnel_error(R, lam):
    quartic = (D / 2) ** 4 / (8 * R ** 3)
    return dict(quartic_term_um=round(1e6 * quartic, 2), quartic_term_lambda=round(quartic / lam, 5))


def main(h=0.02):
    lam = 299792458.0 / FREQ
    res = dict(reference=REF, frequency_GHz=FREQ / 1e9, lambda_mm=round(1e3 * lam, 4), far_field_km=round(2 * D * D / lam / 1e3, 1), cases={})
    for name, R in CASES.items():
        res["cases"][name] = dict(R_m=R, geometry=geometry(R), wave=wave(R, lam, h), fresnel=fresnel_error(R, lam))
        print(name, json.dumps(res["cases"][name]), flush=True)
    json.dump(res, open(os.path.join("validation", "alma_holography.json"), "w"), indent=1)
    return res


if __name__ == "__main__":
    main()
