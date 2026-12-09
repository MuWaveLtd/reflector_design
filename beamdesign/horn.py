"""Smooth-wall conical TE11 horn (Milligan, Modern Antenna Design 2e, Sec. 7-2), the smooth-wall dual-mode
(Potter) horn (Milligan Sec. 7-9, Balanis Sec. 13.8) and single-mode circular waveguide sizing.

Dual-mode horn: a step in the circular guide adds a TM11 mode, phased at the aperture so that its E-plane edge
field cancels the TE11 one. With E_rho = J1(u)/u sin(phi), E_phi = J1'(u) cos(phi) for TE11 (u = X11 rho/a) and
E_rho = alpha J1'(v) sin(phi), E_phi = alpha J1(v)/v cos(phi) for TM11 (v = X11_TM rho/a), the E-plane aperture
field E_y(a, 90 deg) vanishes for alpha = (J1(X11)/X11) / |J1'(X11_TM)| = 0.785. The aperture E-field is
transformed exactly like the TE11 one (the azimuthal integrals give J0 and J2 terms); the TM11 part adds to the
E-plane and cancels in the H-plane (exactly without aperture phase error; with S > 0 a residual remains, 0.11 of
its E-plane peak at S = 0.05). This equalises the E- and H-plane patterns, lowers the
E-plane sidelobes and cross-polarisation and brings the two phase centres together (Sec. 7-9). Exact edge
cancellation over-broadens the E-plane of a finite horn, so for a CP feed alpha is chosen per horn to minimise
the cross-polarised power within the illuminated cone (equal E/H patterns), see dual_mode_alpha().

Aperture field: TE11 (Eq. 7-16) with quadratic phase exp(-j2piS(rho/a)^2),
S = a^2/(2 lambda R). Principal-plane patterns via Eqs. 7-17/7-18 with the
azimuthal integral done analytically; CP co/cross = (E +/- H)/2. Validated
against Table 7-4 (10 dB k-space values to 4 decimals) and Table 7-5.
"""
import cmath
import functools
import math
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, replace
from . import em
from .em import j0, j1

X11 = 1.841183781
X01_TM = 2.404825558
X11_TM = 3.831705970
HORN_KINDS = ("conical", "dual_mode")
FEED_MODELS = ("analytic", "mode_matching")


@dataclass(frozen=True)
class _Configuration:
    kind: str = "conical"
    model: str = "analytic"
    guide_radius: float | None = None
    physics: str = "full"


_CONFIGURATION = ContextVar("beamdesign_horn_configuration", default=_Configuration())


def _configuration():
    return _CONFIGURATION.get()


def use(kind, model="analytic", guide_radius=None):
    """Select, for this process, the horn kind used by feed(): 'conical' (TE11) or 'dual_mode' (Potter TE11 + TM11),
    and the pattern model: 'analytic' (aperture-field model) or 'mode_matching' (the same physical horn solved by
    horn_mm, so the whole reflector chain uses the full-wave feed pattern).

    guide_radius (m): the horn's input circular guide (e.g. WC175, 44.418 mm diameter -> 0.022209). None keeps the
    default single-mode sizing of circular_waveguide() (f/f_c = 1.17). The radius is carried on every FeedPattern
    feed() returns, so horn_geometry() and the HFSS build sheet use it. It does not change the analytic pattern
    (the aperture field depends only on a, S and alpha); it changes the conical flare length and, with
    model='mode_matching', the solved conical horn (its profile starts at the guide)."""
    if kind not in HORN_KINDS:
        raise ValueError("horn kind must be one of %s" % (HORN_KINDS,))
    if model not in FEED_MODELS:
        raise ValueError("feed model must be one of %s" % (FEED_MODELS,))
    if guide_radius is not None and not guide_radius > 0:
        raise ValueError("guide radius must be > 0 m")
    _CONFIGURATION.set(replace(_configuration(), kind=kind, model=model, guide_radius=guide_radius))


PHYSICS = ("full", "legacy")


def use_physics(mode):
    """'full' (default): exact spherical aperture phase from the flare apex, per-mode obliquity (TE11 y = beta/k,
    TM11 y = k/beta, as horn_mm.radiate), practical phase centre searched to 40 lambda, dual-mode step and phasing
    section set by mode matching (horn_mm). 'legacy': the model before Oct 2026 (quadratic phase, one Huygens
    obliquity, phase-centre search capped at 3 lambda, first-order step), so old results reproduce exactly."""
    if mode not in PHYSICS:
        raise ValueError("horn physics must be one of %s" % (PHYSICS,))
    _CONFIGURATION.set(replace(_configuration(), physics=mode))


def legacy():
    return _configuration().physics == "legacy"


@contextmanager
def configuration_context(kind="conical", model="analytic", guide_radius=None, physics="full"):
    """Temporarily configure horn calculations in this thread or async context."""
    if kind not in HORN_KINDS:
        raise ValueError("horn kind must be one of %s" % (HORN_KINDS,))
    if model not in FEED_MODELS:
        raise ValueError("feed model must be one of %s" % (FEED_MODELS,))
    if guide_radius is not None and not guide_radius > 0:
        raise ValueError("guide radius must be > 0 m")
    if physics not in PHYSICS:
        raise ValueError("horn physics must be one of %s" % (PHYSICS,))
    token = _CONFIGURATION.set(_Configuration(kind, model, guide_radius, physics))
    try:
        yield
    finally:
        _CONFIGURATION.reset(token)


def _snapshot_context():
    return _configuration()


def _restore_context(configuration):
    _CONFIGURATION.set(configuration)


def _y(chi, a, te):
    """Normalised wave admittance eta*Y of the circular-guide mode at the aperture radius (1 if cut off)."""
    b = _beta(chi, a)
    if b <= 0:
        return 1.0
    k = em.cfg.k
    return b / k if te else k / b


FEED_GUIDE_LAMBDA = 0.3   # length of the input-guide section ahead of the step / flare in horn_mm profiles (wavelengths)
PC_SEARCH_LAMBDA = (-2.0, 40.0)   # full-physics practical phase-centre search range behind the aperture (wavelengths)
PC_SEARCH_POINTS = 8401   # points of the coarse phase-centre grid (then refined between its neighbours)
STEP_RS = 1.25        # step radius / TM11 cutoff radius (below TE12 at 1.39)


def step_radius():
    """Radius of the dual-mode step section (TM11 propagates, TE12 does not)."""
    return STEP_RS * X11_TM / em.cfg.k


def potter_alpha():
    """TM11/TE11 amplitude ratio (in the normalisation above) that cancels the E-plane aperture edge field."""
    j1p_tm = j0(X11_TM) - j1(X11_TM) / X11_TM
    return (j1(X11) / X11) / abs(j1p_tm)


def te11_ab(rho, a):
    """TE11 aperture-field coefficients (A, B) at radii rho (numpy array) of a guide of radius a, in the form
    E_y = A + B cos(2 phi), E_x = B sin(2 phi)."""
    u = X11 * rho / a
    j1u = em.j1_np(u)
    j1p = em.j0_np(u) - j1u / u
    return 0.5 * (j1u / u + j1p), 0.5 * (j1u / u - j1p)


def tm11_ab(rho, a):
    """TM11 counterpart of te11_ab (same form, TM11 radial variable v = X11_TM rho / a)."""
    v = X11_TM * rho / a
    j1v = em.j1_np(v)
    j1p = em.j0_np(v) - j1v / v
    return 0.5 * (j1p + j1v / v), -0.5 * (j1v / v - j1p)


def principal_patterns(a, S, thetas_deg, nr=100, obliquity=True, alpha=0.0):
    """E- and H-plane patterns of the TE11 (+ alpha TM11, dual-mode) aperture with phase error S = a^2/(2 lambda R)
    (R the slant length from the flare apex): exact spherical phase and per-mode obliquity, or the legacy
    quadratic phase and Huygens obliquity (use_physics)."""
    if not legacy():
        return _principal_patterns_full(a, S, thetas_deg, nr, obliquity, alpha)
    return _principal_patterns_np(a, S, thetas_deg, nr, obliquity, alpha)


def _principal_patterns_np(a, S, thetas_deg, nr, obliquity, alpha=0.0):
    """numpy version of principal_patterns (same aperture quadrature and Bessel coefficients)."""
    import numpy as np
    k = em.cfg.k
    rho = (np.arange(nr) + 0.5) * (a / nr)
    A, B = te11_ab(rho, a)
    if alpha:
        At, Bt = tm11_ab(rho, a)
        A, B = A + alpha * At, B + alpha * Bt
    arg = 2 * math.pi * S * (rho / a) ** 2
    wgt = rho * (np.cos(arg) - 1j * np.sin(arg))
    t = np.radians(np.asarray(thetas_deg, dtype=float))
    W = k * np.outer(np.sin(t), rho)
    a0 = em.j0_np(W) * A[None, :]
    b2 = em.j2_np(W) * B[None, :]
    fe = (a0 - b2) @ wgt
    fh = (a0 + b2) @ wgt
    ob = (1 + np.cos(t)) / 2 if obliquity else np.ones_like(t)
    return (fe * ob).tolist(), (fh * ob).tolist()


def _principal_patterns_full(a, S, thetas_deg, nr, obliquity, alpha=0.0):
    """Principal-plane patterns with the exact aperture phase k (sqrt(R0^2 + rho^2) - R0) of a spherical wave from
    the apex (R0 = sqrt(R^2 - a^2) the axial apex distance, R = a^2/(2 lambda S) the slant) and each mode radiated
    with its own obliquity: E-plane (1 + y cos th)/2, H-plane (y + cos th)/2 (Love, both currents; horn_mm.radiate)."""
    import numpy as np
    k, lam = em.cfg.k, em.cfg.lam
    rho = (np.arange(nr) + 0.5) * (a / nr)
    modes = [(*te11_ab(rho, a), _y(X11, a, True), 1.0)]
    if alpha:
        modes.append((*tm11_ab(rho, a), _y(X11_TM, a, False), alpha))
    if S > 0:
        R = a * a / (2 * lam * S)
        R0 = math.sqrt(max(R * R - a * a, 0.0))
        arg = k * (np.sqrt(R0 * R0 + rho * rho) - R0)
    else:
        arg = np.zeros_like(rho)
    wgt = rho * np.exp(-1j * arg)
    t = np.radians(np.asarray(thetas_deg, dtype=float))
    W = k * np.outer(np.sin(t), rho)
    J0, J2 = em.j0_np(W), em.j2_np(W)
    c = np.cos(t)
    E = H = 0
    for A, B, y, amp in modes:
        fe = (J0 * A[None, :] - J2 * B[None, :]) @ wgt
        fh = (J0 * A[None, :] + J2 * B[None, :]) @ wgt
        if obliquity:
            fe, fh = fe * (1 + y * c) / 2, fh * (y + c) / 2
        E, H = E + amp * fe, H + amp * fh
    return E.tolist(), H.tolist()


def phase_center(thetas, pat, max_level_db=-12.0):
    """Axial phase-centre offset (m) behind the aperture (amplitude-weighted LSQ)."""
    k = em.cfg.k
    p0 = abs(pat[0])
    xs, ys, ws = [], [], []
    ref = pat[0]
    last = 0.0
    for t, p in zip(thetas, pat):
        lv = 20 * math.log10(max(abs(p) / p0, 1e-12))
        if lv < max_level_db:
            break
        ph = math.atan2((p / ref).imag, (p / ref).real)
        while ph - last > math.pi:
            ph -= 2 * math.pi
        while ph - last < -math.pi:
            ph += 2 * math.pi
        last = ph
        xs.append(k * (1 - math.cos(math.radians(t))))
        ys.append(ph)
        ws.append(abs(p) / p0)
    sw = sum(ws)
    mx = sum(w * x for w, x in zip(ws, xs)) / sw
    my = sum(w * y for w, y in zip(ws, ys)) / sw
    num = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys))
    den = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
    return num / den


def horn_for_taper(theta0_deg, taper_db, S, alpha=0.0):
    """Smallest aperture radius giving CP co-pol level taper_db (negative) at theta0.

    With aperture phase error (large S) the level at theta0 is not monotonic in the aperture size (the pattern
    develops shoulders), so a plain bisection over the whole range can land on a later, larger root. Scan up in
    0.05 lambda steps to the first crossing, then bisect inside that step."""
    lam = em.cfg.lam

    def lvl(a):
        E, H = principal_patterns(a, S, [0.0, theta0_deg], nr=60, alpha=alpha)
        co = [(e + h) / 2 for e, h in zip(E, H)]
        return 20 * math.log10(abs(co[1]) / abs(co[0]))
    lo = 0.4 * lam if not alpha else 1.05 * step_radius()          # dual mode: the flare starts at the step radius
    step = 0.05 * lam
    hi = lo
    while hi < 8 * lam:
        hi = lo + step
        if lvl(hi) <= taper_db:
            break
        lo = hi
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if lvl(mid) > taper_db:
            lo = mid
        else:
            hi = mid
    a = 0.5 * (lo + hi)
    if abs(lvl(a) - taper_db) > 0.5:
        raise ValueError("no horn gives %.1f dB at %.1f deg (S %.2f%s): the nearest gives %.1f dB"
                         % (taper_db, theta0_deg, S, ", dual mode" if alpha else "", lvl(a)))
    return a


def practical_phase_center(thetas_deg, pat, theta_max_deg):
    """Milligan Sec. 8-4 'practical phase centre': the axial point (m behind the
    aperture) that maximises the phase-error efficiency PEL of Eq. (8-7) when it
    is placed at the focus of a reflector subtending theta_max (tan(psi/2) weight). Full physics: searched over
    -2..40 lambda (the Wade 6 lambda horn has its phase centre 6 lambda inside); legacy: -0.2..3 lambda."""
    k = em.cfg.k
    if not legacy():
        import numpy as np
        t = np.radians(np.asarray(thetas_deg, float))
        p = np.asarray(pat, complex)
        m = (t > 0) & (t <= math.radians(theta_max_deg))
        t, w = t[m], p[m] * np.tan(t[m] / 2)
        den = np.sum(np.abs(w)) ** 2
        pel_v = lambda ds: np.abs(np.exp(1j * k * np.outer(np.atleast_1d(ds), np.cos(t))) @ w) ** 2 / den
        lam = em.cfg.lam
        ds = np.linspace(PC_SEARCH_LAMBDA[0] * lam, PC_SEARCH_LAMBDA[1] * lam, PC_SEARCH_POINTS)
        i = int(np.argmax(pel_v(ds)))
        f = np.linspace(ds[max(0, i - 1)], ds[min(len(ds) - 1, i + 1)], 201)
        v = pel_v(f)
        j = int(np.argmax(v))
        return float(f[j]), float(v[j])
    rows = [(math.radians(t), p) for t, p in zip(thetas_deg, pat) if 0 < t <= theta_max_deg]
    den = sum(abs(p) * math.tan(t / 2) for t, p in rows)

    def pel(d):
        # pattern re-referenced to a point d behind the aperture: E e^{+jkd cos(theta)}
        s = sum(p * math.tan(t / 2) * complex(math.cos(k * d * math.cos(t)), math.sin(k * d * math.cos(t)))
                for t, p in rows)
        return abs(s) ** 2 / den ** 2
    grid = [-0.2 * em.cfg.lam + i * 0.02 * em.cfg.lam for i in range(161)]
    vals = [pel(d) for d in grid]
    i = max(range(len(grid)), key=lambda j: vals[j])
    lo, hi = grid[max(0, i - 1)], grid[min(len(grid) - 1, i + 1)]
    g = (math.sqrt(5) - 1) / 2
    c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    for _ in range(50):
        if pel(c) > pel(d):
            hi = d
        else:
            lo = c
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    best = 0.5 * (lo + hi)
    return best, pel(best)


class FeedPattern:
    """Tabulated CP horn pattern (theta 0..90 deg).

    pc  : practical phase centre (Eq. 8-7) over the cone theta0 the horn
          illuminates (falls back to the -12 dB LSQ fit if theta0 is None)
    pc_lsq, pc_E, pc_H : least-squares phase centres (co-pol, E-plane, H-plane)
    """
    source = "analytic"          # "mode_matching" for feed(model="mode_matching")
    guide_radius = None          # input guide radius (m) for horn_geometry(); None = circular_waveguide() default

    def __init__(self, a, S, dth=0.25, theta0_deg=None, kind="conical", alpha=0.0):
        self.a, self.S, self.kind, self.alpha = a, S, kind, alpha
        n = int(90.0 / dth) + 1
        self.th = [i * dth for i in range(n)]
        self.E, self.H = principal_patterns(a, S, self.th, nr=80, alpha=alpha)
        self._derive(dth, theta0_deg)

    @classmethod
    def from_mm(cls, result, theta0_deg=None, dth=0.25):
        """FeedPattern of a mode-matching solution (horn_mm.HornResult): its E/H-plane patterns 0..90 deg, with
        alpha the aperture TM11/TE11 ratio and S None (the aperture phase is whatever the modes carry)."""
        import numpy as np
        self = cls.__new__(cls)
        self.a, self.S, self.kind, self.alpha = result.a, None, "mode_matching", result.tm11_te11()
        self.th = [i * dth for i in range(int(90.0 / dth) + 1)]
        th = np.asarray(result.th, float)
        self.E = list(np.interp(self.th, th, result.E.real) + 1j * np.interp(self.th, th, result.E.imag))
        self.H = list(np.interp(self.th, th, result.H.real) + 1j * np.interp(self.th, th, result.H.imag))
        self._derive(dth, theta0_deg)
        return self

    def _derive(self, dth, theta0_deg):
        self.co = [(e + h) / 2 for e, h in zip(self.E, self.H)]
        self.xp = [(e - h) / 2 for e, h in zip(self.E, self.H)]
        self.dth = dth
        self.total = sum((abs(c) ** 2 + abs(x) ** 2) * math.sin(math.radians(t))
                         for c, x, t in zip(self.co, self.xp, self.th)) * math.radians(dth)
        self.pc_lsq = phase_center(self.th, self.co, -12.0)
        self.pc_E = phase_center(self.th, self.E, -12.0)
        self.pc_H = phase_center(self.th, self.H, -12.0)
        self.theta0_deg = theta0_deg
        if theta0_deg:
            self.pc, self.pel = practical_phase_center(self.th, self.co, theta0_deg)
        else:
            self.pc, self.pel = self.pc_lsq, None

    def co_pow(self, theta_rad):
        x = math.degrees(theta_rad) / self.dth
        i = int(x)
        if i >= len(self.th) - 1 or i < 0:
            return 0.0
        w = x - i
        return ((1 - w) * abs(self.co[i]) ** 2 + w * abs(self.co[i + 1]) ** 2) / self.total

    def xol(self):
        """Co-polar share of the radiated power (the rest is cross-polar)."""
        return self.frac_within(math.inf)

    def frac_within(self, theta_deg):
        """Co-polar power within theta_deg of the axis, as a fraction of the total radiated power."""
        num = sum(abs(c) ** 2 * math.sin(math.radians(t)) for c, t in zip(self.co, self.th) if t <= theta_deg)
        return num * math.radians(self.dth) / self.total

    def gain_dbic(self):
        return 10 * math.log10(2 * self.co_pow(0.0))


_CACHE = {}


def _xpol_in_cone(a, S, theta0_deg, alpha):
    """Cross-polarised fraction of the CP power radiated within theta0 (BOR1 feed: co/cross = (E +/- H)/2)."""
    n = max(1, int(round(2 * theta0_deg)))
    th = [(i + 0.5) * theta0_deg / n for i in range(n)]
    E, H = principal_patterns(a, S, th, nr=60, alpha=alpha)
    co = sum(abs(e + h) ** 2 * math.sin(math.radians(t)) for e, h, t in zip(E, H, th))
    xp = sum(abs(e - h) ** 2 * math.sin(math.radians(t)) for e, h, t in zip(E, H, th))
    return xp / (co + xp)


def dual_mode_alpha(theta0_deg, taper_db, S):
    """TM11/TE11 amplitude (0..1.2) minimising the cross-polarised power within theta0, the aperture re-solved for
    the taper at each alpha (coarse 0.05 grid, then golden refinement). Returns (alpha, aperture radius)."""
    best = None
    for i in range(25):
        al = 0.05 * i
        try:
            a = horn_for_taper(theta0_deg, taper_db, S, al)
        except ValueError:                  # this TM11 level cannot give the taper with a flare above the step
            continue
        x = _xpol_in_cone(a, S, theta0_deg, al)
        if best is None or x < best[0]:
            best = (x, al, a)
    if best is None:
        raise ValueError("no dual-mode horn gives %.1f dB at %.1f deg (S %.2f)" % (taper_db, theta0_deg, S))
    lo, hi = max(0.0, best[1] - 0.05), best[1] + 0.05
    g = (math.sqrt(5) - 1) / 2
    memo = {}

    def f(al):
        if al not in memo:
            try:
                memo[al] = _xpol_in_cone(horn_for_taper(theta0_deg, taper_db, S, al), S, theta0_deg, al)
            except ValueError:
                memo[al] = float("inf")
        return memo[al]
    c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    for _ in range(12):
        if f(c) < f(d):
            hi = d
        else:
            lo = c
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    al = 0.5 * (lo + hi)
    if f(al) == float("inf"):
        al = best[1]
    return al, horn_for_taper(theta0_deg, taper_db, S, al)


def feed(theta0_deg, taper_db, S, kind=None, model=None):
    """Cached FeedPattern for a horn giving taper_db at theta0 (current frequency; kind, model and input guide radius:
    current use()). The guide radius is part of the key and is stored on the pattern (fp.guide_radius)."""
    config = _configuration()
    kind, model = kind or config.kind, model or config.model
    key = (round(em.cfg.freq), theta0_deg, taper_db, S, kind, config.physics, model, config.guide_radius)
    if key not in _CACHE:
        if model == "mode_matching":
            from . import horn_mm
            fp = feed(theta0_deg, taper_db, S, kind, "analytic")
            res = horn_mm.solve(horn_profile(horn_geometry(fp)), em.cfg.freq, n_evan=8)
            m = FeedPattern.from_mm(res, theta0_deg=theta0_deg)
            m.a, m.S, m.kind, m.alpha = fp.a, fp.S, fp.kind, fp.alpha      # the same physical horn (geometry, clearances)
            m.source = "mode_matching"
            m.guide_radius = fp.guide_radius
            _CACHE[key] = m
        elif kind == "dual_mode":
            al, a = dual_mode_alpha(theta0_deg, -abs(taper_db), S)
            _CACHE[key] = FeedPattern(a, S, theta0_deg=theta0_deg, kind=kind, alpha=al)
        else:
            _CACHE[key] = FeedPattern(horn_for_taper(theta0_deg, -abs(taper_db), S), S, theta0_deg=theta0_deg)
        if config.guide_radius is not None:
            _CACHE[key].guide_radius = config.guide_radius
    return _CACHE[key]


def circular_waveguide(f_over_fc=1.17, radius=None):
    """Circular guide feeding the horn: by default single-mode TE11 at f/fc = f_over_fc (below the TM01 cutoff);
    with `radius` (m) a given guide, e.g. WC175 (radius 0.022209 m: TE11 fc = X11 c / (2 pi a) = 3.956 GHz).
    A given guide may be overmoded: WC175 passes TM01 above 5.17 GHz. TM01 (m = 0) is not excited by TE11 (m = 1)
    in an axisymmetric horn, so this is a warning, not an error."""
    lam = em.cfg.lam
    if radius is None:
        radius = f_over_fc * X11 * lam / (2 * math.pi)
    fc_te11 = X11 * em.C0 / (2 * math.pi * radius)
    fc_tm01 = X01_TM * em.C0 / (2 * math.pi * radius)
    if fc_te11 >= em.cfg.freq:
        raise ValueError("guide radius %.4f m: TE11 is cut off at %.3f GHz (fc %.3f GHz)"
                         % (radius, em.cfg.freq / 1e9, fc_te11 / 1e9))
    if fc_tm01 < em.cfg.freq:
        import warnings
        warnings.warn("horn input guide radius %.4f m passes TM01 (fc %.3f GHz < %.3f GHz); harmless only while the "
                      "feed chain stays axisymmetric" % (radius, fc_tm01 / 1e9, em.cfg.freq / 1e9))
    lam_g = lam / math.sqrt(1 - (fc_te11 / em.cfg.freq) ** 2)
    return dict(radius=radius, fc_te11_hz=fc_te11, fc_tm01_hz=fc_tm01,
                tm01_margin_pct=100 * (fc_tm01 - em.cfg.freq) / em.cfg.freq, lambda_g=lam_g)


def _beta(chi, r):
    """Propagation constant of a circular-guide mode with cutoff root chi at radius r (0 if cut off)."""
    k = em.cfg.k
    kc = chi / r
    return math.sqrt(k * k - kc * kc) if kc < k else 0.0


def tm11_power_fraction(alpha, n=400, a=None):
    """Share of the aperture power in TM11 for amplitude alpha (both modes in the normalisation above). Without
    `a` it is the |E_t|^2-weighted share; with the aperture radius a the mode wave admittances are included
    (TE: beta/k, TM: k/beta), i.e. the share of the power the two modes actually carry."""
    def mode_power(fr, fphi):
        tot = 0.0
        for i in range(n):
            x = (i + 0.5) / n
            tot += (fr(x) ** 2 + fphi(x) ** 2) * x / n
        return tot
    te = mode_power(lambda x: j1(X11 * x) / (X11 * x), lambda x: j0(X11 * x) - j1(X11 * x) / (X11 * x))
    tm = mode_power(lambda x: j0(X11_TM * x) - j1(X11_TM * x) / (X11_TM * x), lambda x: j1(X11_TM * x) / (X11_TM * x))
    if a is not None:
        k = em.cfg.k
        b_te, b_tm = _beta(X11, a), _beta(X11_TM, a)
        if b_te > 0 and b_tm > 0:
            te *= b_te / k
            tm *= k / b_tm
    return alpha ** 2 * tm / (te + alpha ** 2 * tm)


def _overlap(r1, rs, n=600):
    """First-order mode matching at a step from radius r1 to rs (> r1): the small guide's TE11 field projected on the
    large guide's TE11 and TM11 modes; returns the TM11/TE11 amplitude ratio in the normalisation above."""
    def te(rho, R):
        u = X11 * rho / R
        return j1(u) / u, j0(u) - j1(u) / u                   # (E_rho/sin, E_phi/cos)
    def tm(rho, R):
        v = X11_TM * rho / R
        return j0(v) - j1(v) / v, j1(v) / v
    c_te = c_tm = n_te = n_tm = 0.0
    for i in range(n):
        rho = (i + 0.5) * rs / n
        w = rho * rs / n
        e1 = te(rho, r1) if rho < r1 else (0.0, 0.0)
        bt, bm = te(rho, rs), tm(rho, rs)
        c_te += (e1[0] * bt[0] + e1[1] * bt[1]) * w
        c_tm += (e1[0] * bm[0] + e1[1] * bm[1]) * w
        n_te += (bt[0] ** 2 + bt[1] ** 2) * w
        n_tm += (bm[0] ** 2 + bm[1] ** 2) * w
    return (c_tm / n_tm) / (c_te / n_te)


_MM_STEP = {}


def dual_mode_section(fp, wg, R, ang, mm=True):
    """Step and phasing section of a dual-mode horn. Full physics: the first-order values below are only the start;
    the pre-step radius r1 (sets |TM11/TE11|) and phasing length Lp (sets its phase, d(phase)/dLp = beta_TE11 -
    beta_TM11) are iterated with full mode matching of the whole horn (horn_mm: steps, evanescent modes, step
    phase, flare- and junction-generated TM11 all included) until the aperture TM11/TE11 equals fp.alpha."""
    d = _first_order_section(fp, wg, R, ang)
    if legacy() or not mm:                        # mm=False: first-order values (fast; search-loop size checks)
        return d
    key = (round(em.cfg.freq), fp.a, fp.S, complex(fp.alpha))
    if key not in _MM_STEP:
        _MM_STEP[key] = _mm_step(fp, d["step_radius"], d["flare_from_step_length"], d["phasing_length"], d["pre_step_radius"])
    r1, Lp, z, s11, n = _MM_STEP[key]
    d.update(pre_step_radius=r1, phasing_length=Lp, tm11_amplitude_from_step=round(abs(z), 4),
             tm11_phase_at_aperture_deg=round(math.degrees(cmath.phase(z)), 2), s11_db=round(s11, 2), mm_solves=n,
             method="mode matching (horn_mm): r1 and Lp iterated until the aperture TM11/TE11 equals the target",
             note="feed guide: radius r1 (TE11 only) for 0.3 lambda, then the step to r_s, the phasing section Lp and "
                  "the flare; the smooth taper from the input guide to r1 is not modelled (TE11 only, small "
                  "reflection). Narrowband: about +/-20 deg of TM11 phase drift over +/-1.5 %.")
    return d


@functools.lru_cache(maxsize=None)
def _leggauss(n):
    import numpy as np
    return np.polynomial.legendre.leggauss(n)


def _cyl_projection(a, S, n=400):
    """2x2 projections P[i, j] = <cylindrical mode i | aperture mode j with the spherical aperture phase> at radius a
    (i, j: 0 = TE11, 1 = TM11, horn.py normalisation) and the cylindrical mode norms. A spherical TE11 wavefront has
    TM11 content in the cylindrical-mode basis horn_mm uses at the mouth; this maps between the two bases."""
    import numpy as np
    k, lam = em.cfg.k, em.cfg.lam
    x, w = _leggauss(n)
    rho, w = 0.5 * a * (x + 1), 0.5 * a * w
    u, v = X11 * rho / a, X11_TM * rho / a
    j1u, j1v = em.j1_np(u), em.j1_np(v)
    fg = [(j1u / u, em.j0_np(u) - j1u / u), (em.j0_np(v) - j1v / v, j1v / v)]      # (E_rho/sin, E_phi/cos)
    if S > 0:
        R = a * a / (2 * lam * S)
        R0 = math.sqrt(max(R * R - a * a, 0.0))
        ph = np.exp(-1j * k * (np.sqrt(R0 * R0 + rho * rho) - R0))
    else:
        ph = np.ones_like(rho)
    P = np.array([[np.sum((fg[i][0] * fg[j][0] + fg[i][1] * fg[j][1]) * ph * rho * w) for j in range(2)] for i in range(2)])
    nrm = np.sqrt([np.sum((fg[i][0] ** 2 + fg[i][1] ** 2) * rho * w) for i in range(2)])
    return P, nrm


def cyl_from_alpha(a, S, alpha):
    """Aperture TM11/TE11 in the cylindrical-mode basis (as horn_mm.HornResult.tm11_te11 reports it) of the analytic
    aperture field TE11 + alpha TM11 with the spherical phase S."""
    P, nrm = _cyl_projection(a, S)
    c_te = (P[0, 0] + alpha * P[0, 1]) / nrm[0]
    c_tm = (P[1, 0] + alpha * P[1, 1]) / nrm[1]
    return complex((c_tm / nrm[1]) / (c_te / nrm[0]))


def alpha_from_cyl(a, S, ratio):
    """Inverse of cyl_from_alpha: the analytic-model alpha (spherical aperture) whose cylindrical-basis TM11/TE11 is
    `ratio` (e.g. a mode-matching result)."""
    P, nrm = _cyl_projection(a, S)
    r = ratio * nrm[1] ** 2 / nrm[0] ** 2               # c_tm / c_te in projection units
    return complex((r * P[0, 0] - P[1, 0]) / (P[1, 1] - r * P[0, 1]))


def _mm_step(fp, r_s, L_fl, Lp, r1, tol_deg=1.0, tol_mag=0.01, it_max=12, fallback=True):
    """(r1, Lp, aperture TM11/TE11, S11 dB, solves) with mode matching so that the aperture TM11/TE11 equals that of
    the analytic target field (fp.alpha with fp's spherical phase), both in the cylindrical-mode basis."""
    from . import horn_mm
    f, lam = em.cfg.freq, em.cfg.lam
    target = cyl_from_alpha(fp.a, fp.S, fp.alpha)
    # r1 may exceed the TM11 cutoff radius: a symmetric TE11 feed does not excite TM11 before the step, and TE12 stays
    # cut off below r_s; mode matching shows the flare junction already adds TM11, so small steps are often needed
    lo_r, hi_r = 1.02 * X11 / em.cfg.k, 0.98 * r_s
    l_in = FEED_GUIDE_LAMBDA * lam
    n = [0]

    def run(r1_, Lp_):
        n[0] += 1
        res = horn_mm.solve([(0.0, r1_), (l_in, r1_), (l_in, r_s), (l_in + Lp_, r_s), (l_in + Lp_ + L_fl, fp.a)],
                            f, n_evan=6, thetas=[0.0])
        return res.tm11_te11(), 20 * math.log10(abs(res.s11) + 1e-30)
    period = 2 * math.pi / (_beta(X11, r_s) - _beta(X11_TM, r_s))
    z, s11 = run(r1, Lp)
    z2, _ = run(r1, Lp + 0.05 * period)                        # sign of d(phase)/dLp from the solver itself
    sgn = 1.0 if (cmath.phase(z2 / z) % (2 * math.pi)) < math.pi else -1.0
    prev = None
    for _ in range(it_max):
        ph = cmath.phase(z / target)
        err = abs(z) / abs(target) - 1
        if abs(math.degrees(ph)) < tol_deg and abs(err) < tol_mag:
            break
        Lp = (Lp - sgn * ph / (2 * math.pi) * period) % period
        if prev is None:
            r1_new = min(hi_r, max(lo_r, r1 - 0.01 * lam * math.copysign(1.0, err)))   # smaller r1 -> more TM11
        else:
            slope = (abs(z) - prev[1]) / (r1 - prev[0]) if r1 != prev[0] else 0.0
            r1_new = r1 - (abs(z) - abs(target)) / slope if slope else r1
            r1_new = min(hi_r, max(lo_r, r1_new))
        prev = (r1, abs(z))
        r1 = r1_new
        z, s11 = run(r1, Lp)
    if fallback and (abs(math.degrees(cmath.phase(z / target))) > tol_deg or abs(abs(z) / abs(target) - 1) > tol_mag):
        import numpy as np
        # r1 and Lp are not separable here (flare-junction TM11 comparable to the step's: the target may need the step's
        # TM11 partly cancelling it): coarse 2-D search, then the 1-D iteration again from the best point
        best = None
        for r in np.linspace(lo_r, hi_r, 7):
            for L in np.linspace(0, period, 8, endpoint=False):
                zz, ss = run(r, L)
                if best is None or abs(zz - target) < best[0]:
                    best = (abs(zz - target), r, L, zz, ss)
        _, r1, Lp, z, s11 = best
        r1b, Lpb, zb, sb, nb = _mm_step(fp, r_s, L_fl, Lp, r1, tol_deg, tol_mag, it_max, fallback=False)
        n[0] += nb
        if abs(zb - target) < abs(z - target):
            r1, Lp, z, s11 = r1b, Lpb, zb, sb
    return r1, Lp, z, s11, n[0]


def _pattern_metrics(fp, half_ar=30.0, cone=None):
    """Gain (dBic), -10 dB widths E/H/co (deg), peak cross-pol (dB re co peak), max AR within +-half_ar (dB), within
    +-half_ar where co-pol is within 20 dB of peak, and within the illuminated cone +-cone (a co-pol null inside
    half_ar makes the plain +-30 deg AR meaningless) of a FeedPattern-like object (th, E, H, co, xp)."""
    import numpy as np
    th = np.asarray(fp.th)
    E, H, co, xp = (np.asarray(v) for v in (fp.E, fp.H, fp.co, fp.xp))

    def w10(p):
        d = 20 * np.log10(np.abs(p) / abs(p[0]) + 1e-30)
        i = int(np.argmax(d < -10))
        return float(2 * (th[i - 1] + (d[i - 1] + 10) / (d[i - 1] - d[i]) * (th[i] - th[i - 1]))) if i else float("nan")
    def ar(lim):
        m = th <= lim
        c, x = np.abs(co[m]), np.abs(xp[m])
        return round(float(np.max(20 * np.log10((c + x) / np.maximum(c - x, 1e-30)))), 3)
    m20 = (th <= half_ar) & (np.abs(co) >= 0.1 * abs(co[0]))        # co-pol within 20 dB of peak
    ar20 = round(float(np.max(20 * np.log10((np.abs(co[m20]) + np.abs(xp[m20])) / np.maximum(np.abs(co[m20]) - np.abs(xp[m20]), 1e-30)))), 3)
    return dict(ar_max_cone_db=ar(cone or half_ar), ar_max_30_above_m20db=ar20, gain_dbic=round(fp.gain_dbic(), 3), bw10_E=round(w10(E), 2), bw10_H=round(w10(H), 2),
                bw10_co=round(w10(co), 2), xpol_peak_db=round(float(20 * np.log10(np.abs(xp).max() / abs(co[0]))), 2),
                ar_max_db=ar(half_ar))


def horn_profile(hg):
    """Wall profile [(z, r)] (m) of a horn_geometry() result for horn_mm: 0.3 lambda of feed guide, then the flare
    (conical) or the step, phasing section and flare (dual mode)."""
    lam = em.cfg.lam
    l_in = FEED_GUIDE_LAMBDA * lam
    dm = hg.get("dual_mode")
    if dm:
        r1, rs, Lp, Lf = dm["pre_step_radius"], dm["step_radius"], dm["phasing_length"], dm["flare_from_step_length"]
        return [(0.0, r1), (l_in, r1), (l_in, rs), (l_in + Lp, rs), (l_in + Lp + Lf, hg["aperture_radius"])]
    return [(0.0, hg["waveguide_radius"]), (l_in, hg["waveguide_radius"]), (l_in + hg["flare_length"], hg["aperture_radius"])]


def mm_check(fp, hg=None):
    """Full-wave (mode-matching) verification of a horn: the horn_geometry() profile solved with horn_mm and compared
    with the analytic FeedPattern - gain, S11, -10 dB widths, cross-pol, AR within +-30 deg, phase centre."""
    from . import horn_mm
    hg = hg or horn_geometry(fp)
    lam = em.cfg.lam
    res = horn_mm.solve(horn_profile(hg), em.cfg.freq, n_evan=8)
    th0 = fp.theta0_deg or _pattern_metrics(fp)["bw10_co"] / 2
    mm = FeedPattern.from_mm(res, theta0_deg=th0)
    a, b = _pattern_metrics(fp, cone=th0), _pattern_metrics(mm, cone=th0)
    a["phase_centre_lam"], b["phase_centre_lam"] = round(fp.pc / lam, 3), round(mm.pc / lam, 3)
    b["gain_dbic_aperture_power"] = round(res.gain_dbi(), 3)       # exact power bookkeeping incl. input mismatch
    return dict(model=a, mode_matching=b, s11_db=round(20 * math.log10(abs(res.s11) + 1e-30), 2),
                tm11_te11_aperture=round(abs(res.tm11_te11()), 4), theta0_deg=round(th0, 2),
                delta={k: round(b[k] - a[k], 3) for k in a},
                note="mode matching of the horn_geometry profile (matched mouth, no rim/outer-wall currents)")


def _first_order_section(fp, wg, R, ang):
    """Step and phasing section of a dual-mode (Potter) horn (Milligan Sec. 7-9): the guide steps from the input
    radius to r_s, where TM11 propagates (r_s = 1.15 x its cutoff radius, below the TE12 cutoff); TM11 and TE11
    then travel at different speeds, through a cylindrical phasing section of length Lp and the flare, and must
    arrive in phase at the aperture: (beta_TE11 - beta_TM11) Lp + integral over the flare of the same = 2 pi n.
    Milligan notes that the step ratio (which sets the TM11 amplitude) and the phasing are completed empirically,
    so these are starting values to tune in HFSS."""
    k = em.cfg.k
    r_s = step_radius()
    flare_phase, n = 0.0, 400
    r0 = max(r_s, 1e-6)
    L_fl = (fp.a - r0) / math.tan(ang) if fp.a > r0 else 0.0
    for i in range(n):
        r = r0 + (fp.a - r0) * (i + 0.5) / n
        flare_phase += (_beta(X11, r) - _beta(X11_TM, r)) * L_fl / n
    db = _beta(X11, r_s) - _beta(X11_TM, r_s)
    m = math.ceil(flare_phase / (2 * math.pi) + 1e-9)
    Lp = (2 * math.pi * m - flare_phase) / db if db > 0 else 0.0
    al = fp.alpha
    # the step sets the TM11 level: alpha just after the step from r1 to r_s (mode matching), carried to the aperture
    # with each mode's power conserved: alpha_ap = alpha_step sqrt(b_TE b_TM (a) / b_TE b_TM (r_s))
    carry = math.sqrt(_beta(X11, fp.a) * _beta(X11_TM, fp.a) / (_beta(X11, r_s) * _beta(X11_TM, r_s)))
    lo_r, hi_r = 1.02 * X11 / k, 0.995 * X11_TM / k           # TE11 propagates, TM11 is cut off before the step
    target = al / carry
    if _overlap(lo_r, r_s) < target:
        r1 = lo_r
    elif _overlap(hi_r, r_s) > target:
        r1 = hi_r
    else:
        for _ in range(40):
            mid = 0.5 * (lo_r + hi_r)
            if _overlap(mid, r_s) > target:
                lo_r = mid
            else:
                hi_r = mid
        r1 = 0.5 * (lo_r + hi_r)
    alpha_got = _overlap(r1, r_s) * carry
    return dict(step_radius=r_s, pre_step_radius=r1, input_taper_from=wg["radius"], phasing_length=Lp,
                flare_from_step_length=L_fl,
                tm11_te11_amplitude=round(al, 4), tm11_amplitude_from_step=round(alpha_got, 4),
                tm11_edge_cancel_amplitude=round(potter_alpha(), 4),
                tm11_power_fraction=round(tm11_power_fraction(al, a=fp.a), 4),
                tm11_power_fraction_E2=round(tm11_power_fraction(al), 4),
                differential_phase_flare_deg=round(math.degrees(flare_phase), 2),
                note="the input guide tapers smoothly (TE11 only) to radius r1, then steps to r_s, where TM11 is "
                     "generated: the step ratio r1/r_s sets the TM11 level (first-order mode matching, carried to the "
                     "aperture with each mode's power conserved); Lp sets the TM11/TE11 phase at the aperture (flare "
                     "differential phase included). Not modelled: the step's own TM11 phase shift (Milligan Sec. 7-9) and "
                     "TM11 generated at the cylinder-to-cone junction - so r1 and Lp are starting values to tune in HFSS "
                     "for equal E/H beamwidths. Narrowband: about +/-20 deg of TM11 phase drift over +/-1.5 %.")


def horn_geometry(fp, wall=0.003, wg=None, wg_length_fraction=0.25, mm_step=True):
    """Physical horn dimensions for a FeedPattern (metres/degrees): conical TE11, or dual mode (step + phasing
    section + flare from the step radius)."""
    lam = em.cfg.lam
    wg = wg or circular_waveguide(radius=getattr(fp, "guide_radius", None))   # the guide the pattern was made for
    R = fp.a ** 2 / (2 * lam * fp.S)
    ang = math.asin(min(1.0, fp.a / R))
    if fp.a <= wg["radius"]:
        raise ValueError("horn aperture radius %.4f m is not larger than the input guide radius %.4f m"
                         % (fp.a, wg["radius"]))
    L = (fp.a - wg["radius"]) / math.tan(ang)
    Lw = wg_length_fraction * wg["lambda_g"]
    dm = None
    if getattr(fp, "kind", "conical") == "dual_mode":
        dm = dual_mode_section(fp, wg, R, ang, mm=mm_step)
        L = dm["flare_from_step_length"] + dm["phasing_length"]          # step -> aperture
    return dict(kind=getattr(fp, "kind", "conical"), dual_mode=dm,
                aperture_radius=fp.a, flare_half_angle_deg=math.degrees(ang), flare_length=L,
                slant_radius=R, waveguide_radius=wg["radius"], waveguide_length=Lw, wall=wall,
                phase_centre_behind_mouth=fp.pc, phase_centre_E=fp.pc_E, phase_centre_H=fp.pc_H,
                phase_centre_lsq=fp.pc_lsq, phase_error_efficiency=fp.pel,
                quadratic_phase_S=fp.S, gain_dbic=fp.gain_dbic(), cross_pol_loss_db=-em.db10(fp.xol()),
                waveguide=wg)
