"""Benchmark against Balanis, Antenna Theory 3rd ed., Fig. 15.28 (Sec. 15.4.1 H, "Feed Design", p. 927).

Fig. 15.28, "Optimum pyramidal horn dimensions versus f/d ratio for various horn lengths" (after Truman and Balanis,
IEEE Trans. AP-22, pp. 585-586, 1974): horn width a1 (H-plane) and height b1 (E-plane) in wavelengths that maximise the
aperture efficiency of a front-fed paraboloid, against f/d = 0.25-1.2, for horn lengths rho = 2, 3, 4 lambda and infinity.

The chart is for a PYRAMIDAL (TE10) horn; beamdesign has a CONICAL (TE11) horn. So the benchmark has two parts:

C1  Chart vs an independent pyramidal model: Balanis's pyramidal-horn far field (Eqs. 13-46, 1 + cos(theta) Huygens
    factor, no cross-pol) for rho = infinity, run through the general (phi-dependent) aperture-efficiency integral,
    Eq. (15-55) form. Compares optimum a1, b1 and, since the optimum is flat, the efficiency of the chart's horn against
    the model maximum.
C2  Chart vs beamdesign's conical TE11 horn (horn.principal_patterns, S = 0 to match rho = infinity): the optimum
    aperture diameter for each f/d, compared with the chart through the Table 12.1 / 12.2 beamwidth equivalence
    (a conical horn of diameter d has the E-plane HPBW of a uniform b = (50.6/58.4) d and the H-plane HPBW of a
    cosine a = (68.8/74.0) d). Also cross-checks the package's own efficiency route (axisym_rays + aperture_efficiency
    x practical-phase-centre PEL) against the direct integral.
C3  The Phase 1 horns (32 deg half-angle, f/d_eq = 0.872): 22 dB / S 0.08 / 127.7 mm and 18 dB / S 0.12 / 121 mm,
    against the max-efficiency horn.

    python validation/balanis_fig15_28.py
"""
import math, pathlib, sys
import numpy as np

from reflector_design.beamdesign import em
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency

# ------------------------------------------------------------------ digitized chart
# Read from the embedded figure image (PDF page index 883, 1096 x 1143 px) by pixel centre-line extraction, calibrated
# on the axis ticks (y: 2.8 ... 0.4 at px 16.5 ... 914.3, ~374 px per lambda; x: 0 ... 1.25 at px 102.5 ... 1037.5,
# ~747 px per unit f/d), piecewise-linear between ticks to absorb scan distortion. Curves are 5-8 px wide.
# Uncertainty: +/-0.02 lambda on a1, +/-0.015 lambda on b1 (line width, tick placement +/-2 px, x placement +/-0.005
# f/d times the slope); +/-0.03 lambda where the rho = 4 lambda / infinity curves overlap (a1: f/d 0.70-0.90,
# b1: f/d 0.70-1.05; the infinity value is taken from the outer edge of the merged line).
# f/d : (a1, b1) for rho1 = rho2 = infinity
CHART_INF = {
    0.25: (0.967, 0.690), 0.30: (1.027, 0.736), 0.35: (1.093, 0.784), 0.40: (1.165, 0.833), 0.45: (1.248, 0.885),
    0.50: (1.337, 0.940), 0.55: (1.430, 0.997), 0.60: (1.531, 1.060), 0.65: (1.629, 1.124), 0.70: (1.733, 1.190),
    0.75: (1.837, 1.263), 0.80: (1.951, 1.343), 0.85: (2.064, 1.419), 0.90: (2.182, 1.490), 0.95: (2.301, 1.566),
    1.00: (2.414, 1.639), 1.05: (2.528, 1.713), 1.10: (2.636, 1.785), 1.15: (2.749, 1.855), 1.18: (2.810, 1.897)}
U_A, U_B = 0.02, 0.015
# finite horn lengths, where the curves are separated (f/d >= 1.0); (rho = 4, 3, 2 lambda)
CHART_FINITE_A1 = {1.00: (2.382, 2.276, 2.142), 1.05: (2.461, 2.349, 2.197), 1.10: (2.529, 2.413, 2.247),
                   1.15: (2.589, 2.474, 2.291), 1.18: (2.621, 2.508, 2.312)}
CHART_FINITE_B1 = {1.10: (1.743, 1.663, 1.574), 1.15: (1.788, 1.705, 1.609), 1.18: (1.812, 1.729, 1.628)}

# Balanis Table 12.1 (TE10 rectangular, a, b >> lambda) and Table 12.2 (TE11 circular, radius a >> lambda) HPBW (deg)
K_E_RECT, K_H_RECT = 50.6, 68.8            # x lambda / b, x lambda / a
K_E_CIRC, K_H_CIRC = 2 * 29.2, 2 * 37.0    # x lambda / d
D_PER_B1 = K_E_CIRC / K_E_RECT             # conical d with the E-plane HPBW of a pyramidal b1: d = 1.154 b1
D_PER_A1 = K_H_CIRC / K_H_RECT             # conical d with the H-plane HPBW of a pyramidal a1: d = 1.076 a1

TWO_PI = 2 * math.pi


def theta0_of(fd):
    """Paraboloid rim half-angle, Balanis (15-24) in the equivalent form tan(theta0/2) = 1/(4 f/d)."""
    return 2 * math.atan(1 / (4 * fd))


def chart_inf(fd):
    ks = sorted(CHART_INF)
    return (float(np.interp(fd, ks, [CHART_INF[k][0] for k in ks])), float(np.interp(fd, ks, [CHART_INF[k][1] for k in ks])))


def chart_equivalent_d(fd):
    """Conical-horn diameter bracket implied by the chart's horn via the HPBW equivalence: (from b1, geo-mean, from a1)."""
    a1, b1 = chart_inf(fd)
    lo, hi = D_PER_B1 * b1, D_PER_A1 * a1
    return lo, math.sqrt(lo * hi), hi


# ------------------------------------------------------------------ C1 independent pyramidal model (lengths in lambda)
def _i1(a1, kx):
    """H-plane factor, cos(pi x / a1) over |x| < a1/2 (Balanis 13-46 with rho2 -> infinity), normalised to 1 at kx = 0."""
    X = kx * a1 / 2
    d = (math.pi / 2) ** 2 - X ** 2
    small = np.abs(d) < 1e-9
    return np.where(small, math.pi / 4, (math.pi / 2) ** 2 * np.cos(X) / np.where(small, 1.0, d))


def _i2(b1, ky):
    return np.sinc(ky * b1 / TWO_PI)        # uniform over |y| < b1/2


class PyramidalModel:
    """Y-polarised TE10 aperture a1 x b1 with the Huygens (1 + cos theta) factor in every plane (Balanis 13-46), so the
    Ludwig-3 cross-pol is zero. Efficiency, Eq. (15-55) general form:
        eps_ap = cot^2(theta0/2) / (4 pi^2) |int_0^2pi int_0^theta0 sqrt(Gf) tan(theta/2) dtheta dphi|^2,
    Gf = 4 pi |F|^2 / P with P over the whole sphere (the Kirchhoff aperture radiates a little behind itself)."""

    def __init__(self, theta0, nt=120, nf=24, ntp=240):
        self.t0 = theta0
        self.t = (np.arange(nt) + 0.5) * theta0 / nt
        self.tp = (np.arange(ntp) + 0.5) * math.pi / ntp
        f = (np.arange(nf) + 0.5) * (math.pi / 2) / nf          # quarter range: F is even in kx and ky
        self.df = (math.pi / 2) / nf
        self.st = np.outer(np.sin(self.t), np.ones(nf)), np.cos(f), np.sin(f)
        self.stp = np.outer(np.sin(self.tp), np.ones(nf))

    def _F(self, a1, b1, st, cf, sf, ct):
        return ((1 + ct) / 2)[:, None] * _i1(a1, TWO_PI * st * cf) * _i2(b1, TWO_PI * st * sf)

    def eff(self, a1, b1):
        st, cf, sf = self.st
        Fn = self._F(a1, b1, st, cf, sf, np.cos(self.t))
        Fp = self._F(a1, b1, self.stp, cf, sf, np.cos(self.tp))
        P = 4 * np.sum(Fp ** 2 * np.sin(self.tp)[:, None]) * (math.pi / len(self.tp)) * self.df
        num = 4 * np.sum(Fn * np.tan(self.t / 2)[:, None]) * (self.t0 / len(self.t)) * self.df
        return float(num ** 2 * 4 * math.pi / P / math.tan(self.t0 / 2) ** 2 / (4 * math.pi ** 2))


def pyramidal_optimum(fd, plateau=0.005):
    m = PyramidalModel(theta0_of(fd))
    A, B = np.arange(0.6, 3.4001, 0.05), np.arange(0.4, 2.6001, 0.05)
    E = np.array([[m.eff(a, b) for b in B] for a in A])
    i, j = np.unravel_index(int(E.argmax()), E.shape)
    fa = np.clip(A[i] + np.arange(-0.05, 0.0501, 0.005), A[0], A[-1])
    fb = np.clip(B[j] + np.arange(-0.05, 0.0501, 0.005), B[0], B[-1])
    Ef = np.array([[m.eff(a, b) for b in fb] for a in fa])
    k, l = np.unravel_index(int(Ef.argmax()), Ef.shape)
    emax = float(Ef.max())
    near = E >= emax - plateau
    edge = A[i] in (A[0], A[-1]) or B[j] in (B[0], B[-1])        # optimum runs off the searched range
    return dict(a1=float(fa[k]), b1=float(fb[l]), eff=emax, at_bound=bool(edge),
                a1_range=(float(A[near.any(1)].min()), float(A[near.any(1)].max())),
                b1_range=(float(B[near.any(0)].min()), float(B[near.any(0)].max())), model=m)


# ------------------------------------------------------------------ C2 beamdesign conical TE11 horn
_TH = np.arange(0.0, 180.0001, 0.25)
_T = np.radians(_TH)
_DT = np.gradient(_T)


def conical_patterns(d_lam, S):
    """beamdesign's TE11 principal-plane patterns (Huygens obliquity, Milligan 7-17/7-18) over the whole sphere;
    co / cross = (E +/- H)/2, which for linear polarisation are the phi-averages of Ludwig-3 co-pol (E cos^2 + H sin^2)
    and give the same total power, so the efficiency below holds for LP and CP alike."""
    E, H = horn.principal_patterns(d_lam * em.cfg.lam / 2, S, _TH.tolist(), nr=80)
    E, H = np.asarray(E), np.asarray(H)
    return (E + H) / 2, (E - H) / 2


def conical_eff(co, xp, theta0, hemisphere=False):
    """Eq. (15-55) with the complex co-pol pattern (phase included) and the feed's axial position at the focus
    optimised (practical phase centre); total power includes the cross-pol, so eps = spill x taper x phase x pol."""
    lam, k = em.cfg.lam, em.cfg.k
    m = _TH <= (90.0 if hemisphere else 180.0)
    P = np.sum(((np.abs(co) ** 2 + np.abs(xp) ** 2) * np.sin(_T) * _DT)[m])
    w = np.where(_T <= theta0, _DT, 0.0)
    g = np.sqrt(2 / P) * co * np.tan(_T / 2) * w             # sqrt(Gf) e^{j psi} tan(theta/2) dtheta, Gf = 2|co|^2/P
    best = (-1.0, 0.0)
    for step in (0.02, 0.001):
        c = best[1]
        dl = np.arange(-1.0, 1.5001, step) * lam if step == 0.02 else c + np.arange(-0.02, 0.0201, step) * lam
        v = np.abs(np.exp(1j * k * np.outer(dl, np.cos(_T))) @ g) ** 2 / math.tan(theta0 / 2) ** 2
        i = int(v.argmax())
        best = (float(v[i]), float(dl[i]))
    return best[0], best[1] / lam


def conical_optimum(fd, S=0.0, lo=0.9, hi=4.0):
    t0 = theta0_of(fd)
    f = lambda d: conical_eff(*conical_patterns(d, S), t0)[0]
    ds = np.arange(lo, hi + 1e-9, 0.05)
    v = [f(d) for d in ds]
    i = int(np.argmax(v))
    a, b = ds[max(i - 1, 0)], ds[min(i + 1, len(ds) - 1)]
    g = (math.sqrt(5) - 1) / 2
    c, e = b - g * (b - a), a + g * (b - a)
    fc, fe = f(c), f(e)
    while b - a > 0.002:
        if fc > fe:
            b, e, fe = e, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, e, fe
            e = a + g * (b - a)
            fe = f(e)
    dopt = 0.5 * (a + b)
    emax = f(dopt)
    near = [d for d, x in zip(ds, v) if x >= emax - 0.005]
    return dict(d=dopt, eff=emax, d_range=(min(near), max(near)))


def package_route_eff(d_lam, S, theta0):
    """beamdesign's own route, as used in the reflector models: FeedPattern (0-90 deg) through the GO ray-tube mapping
    of a prime-focus paraboloid (axisym_rays, Milligan 8-84) and aperture_efficiency, times the practical-phase-centre
    phase efficiency fp.pel (Milligan 8-7)."""
    fp = horn.FeedPattern(d_lam * em.cfg.lam / 2, S, dth=0.25, theta0_deg=math.degrees(theta0))
    f = 1.0
    trace = lambda th: (2 * f * math.tan(th / 2), 2 * f) if th <= theta0 else None
    rays = axisym_rays(trace, fp, theta0, 0.0, nray=3000)
    return aperture_efficiency(rays, 4 * f * math.tan(theta0 / 2)) * fp.pel


def co_level_db(co, theta0):
    """Feed co-pol level at the rim relative to boresight (beamdesign's 'taper' definition, no space loss)."""
    return 20 * math.log10(abs(np.interp(math.degrees(theta0), _TH, np.abs(co))) / abs(co[0]))


# ------------------------------------------------------------------ report
FD_BENCH = (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.18)     # horns >= ~1 lambda: where the aperture models are meaningful
FD_LOW = (0.25, 0.35)

if __name__ == "__main__":
    em.set_frequency(5.79e9)
    lam = em.cfg.lam
    print("## C1  Fig. 15.28 (rho = infinity) vs independent pyramidal model (Balanis 13-46 + 15-55)\n")
    print("| f/d | theta0 (deg) | chart a1 | model a1 | diff | model a1 within 0.5 pt | chart b1 | model b1 | diff | "
          "model b1 within 0.5 pt | model max eff | eff at chart horn | loss (pts) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for fd in FD_LOW + FD_BENCH:
        a1c, b1c = chart_inf(fd)
        o = pyramidal_optimum(fd)
        ec = o["model"].eff(a1c, b1c)
        print("| %.2f | %.1f | %.3f | %.3f | %+.3f | %.2f-%.2f | %.3f | %.3f | %+.3f | %.2f-%.2f | %.4f | %.4f | %.2f |" % (
            fd, math.degrees(theta0_of(fd)), a1c, o["a1"], o["a1"] - a1c, *o["a1_range"], b1c, o["b1"], o["b1"] - b1c,
            *o["b1_range"], o["eff"], ec, 100 * (o["eff"] - ec)))

    print("\n## C2  Fig. 15.28 (rho = infinity) vs beamdesign conical TE11 horn, S = 0\n")
    print("| f/d | theta0 (deg) | chart-equivalent d: from b1 / geo-mean / from a1 (lambda) | beamdesign d_opt (lambda) | "
          "d_opt within 0.5 pt | d_opt - geo-mean | in bracket | max eff (direct) | direct, 0-90 deg power | package route | "
          "eff at geo-mean d | rim co-pol level (dB) | + space loss (dB) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for fd in FD_BENCH:
        t0 = theta0_of(fd)
        lo, gm, hi = chart_equivalent_d(fd)
        o = conical_optimum(fd)
        co, xp = conical_patterns(o["d"], 0.0)
        e_pkg = package_route_eff(o["d"], 0.0, t0)
        e_hemi = conical_eff(co, xp, t0, hemisphere=True)[0]
        e_gm = conical_eff(*conical_patterns(gm, 0.0), t0)[0]
        lvl = co_level_db(co, t0)
        print("| %.2f | %.1f | %.3f / %.3f / %.3f | %.3f | %.2f-%.2f | %+.3f | %s | %.4f | %.4f | %.4f | %.4f | %.1f | %.1f |" % (
            fd, math.degrees(t0), lo, gm, hi, o["d"], *o["d_range"], o["d"] - gm,
            "yes" if lo - D_PER_B1 * U_B <= o["d"] <= hi + D_PER_A1 * U_A else "NO", o["eff"], e_hemi, e_pkg, e_gm, lvl,
            lvl + 40 * math.log10(math.cos(t0 / 2))))

    print("\n## C3  Phase 1 horns vs the max-efficiency horn at theta0 = 32 deg (f/d_eq = %.3f)\n" % (1 / (4 * math.tan(math.radians(16)))))
    fd = 1 / (4 * math.tan(math.radians(16)))
    t0 = math.radians(32.0)
    lo, gm, hi = chart_equivalent_d(fd)
    a1c, b1c = chart_inf(fd)
    print("Chart (rho = infinity) at this f/d: a1 = %.2f lambda, b1 = %.2f lambda -> conical equivalent %.2f / %.2f / %.2f "
          "lambda (%.0f / %.0f / %.0f mm)\n" % (a1c, b1c, lo, gm, hi, lo * lam * 1e3, gm * lam * 1e3, hi * lam * 1e3))
    print("| Horn | S | aperture d (mm) | d (lambda) | rim co-pol level (dB) | eps_ap (direct) | vs best (pts) |")
    print("|---|---|---|---|---|---|---|")
    rows = []
    for S in (0.0, 0.08, 0.12):
        o = conical_optimum(fd, S)
        rows.append(("max-efficiency, S = %.2f" % S, S, o["d"]))
    for name, taper, S in (("Phase 1, 22 dB taper", 22.0, 0.08), ("compact, 18 dB taper", 18.0, 0.12)):
        rows.append((name, S, 2 * horn.horn_for_taper(32.0, -taper, S) / lam))
    best = None
    for name, S, d in rows:
        co, xp = conical_patterns(d, S)
        e = conical_eff(co, xp, t0)[0]
        best = best or e
        print("| %s | %.2f | %.1f | %.3f | %.1f | %.4f | %.1f |" % (name, S, d * lam * 1e3, d, co_level_db(co, t0), e, 100 * (e - best)))

    print("\n## Finite horn length (chart only, not modelled): rho = 4 / 3 / 2 lambda\n")
    print("| f/d | a1 (inf / 4 / 3 / 2) | b1 (inf / 4 / 3 / 2) |")
    print("|---|---|---|")
    for fd in sorted(CHART_FINITE_A1):
        bs = CHART_FINITE_B1.get(fd)
        print("| %.2f | %.3f / %s | %s |" % (fd, CHART_INF[fd][0], " / ".join("%.3f" % v for v in CHART_FINITE_A1[fd]),
                                           ("%.3f / " % CHART_INF[fd][1] + " / ".join("%.3f" % v for v in bs)) if bs else "merged"))
