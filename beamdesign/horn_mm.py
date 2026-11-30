"""Full-wave mode-matching analysis of axisymmetric circular horns (smooth-wall, stepped, dual-mode, multi-flare,
profiled and corrugated), azimuthal order m = 1 (the only order a TE11-fed BOR horn excites).

Method (Wexler 1967; English 1973; Olver, Clarricoats, Kishk & Shafai, "Microwave Horns and Feeds", ch. 4 & 8;
the generalised-scattering-matrix method used by CHAMP, CORRUG and similar mode-matching codes):

* The wall profile r(z) is replaced by a staircase of uniform circular-guide sections (dz << lambda).
* In each section the field is a sum of TE1n and TM1n modes with cutoffs below a common kc_max, so the mode count
  scales with radius (keeps the relative-convergence ratio N2/N1 = b/a at every step, Mittra et al.).
* At each step the tangential E is matched over the large cross-section (it vanishes on the annular wall) and the
  tangential H over the small one, giving that junction's generalised scattering matrix; sections are joined with
  the Redheffer star product, which is stable with evanescent modes.
* Wall loss (optional): textbook per-mode attenuation of a circular guide with surface resistance Rs.
* Radiation: the aperture field is the sum of the modes reaching the mouth. Each mode is radiated with its own
  E and H aperture fields (H = Y z x E, Love's equivalence with both currents, Balanis 12-10), which gives the
  per-mode obliquity factors (1 + y cos th) in the E-plane and (y + cos th) in the H-plane, with y = eta Y
  (TE: beta/k, TM: k/beta). y = 1 recovers the Huygens (1 + cos th)/2 factor of the legacy model.

Not modelled: reflection from the mouth (the aperture is treated as matched, good for 2a > ~1.5 lambda), currents on
the outside of the horn wall / rim diffraction (affect the far side lobes and back lobe, not the main beam).

All lengths in metres; patterns are complex principal-plane functions E(th) (E-plane) and H(th) (H-plane) of a
BOR1 horn. For an ideal CP excitation co = (E + H)/2, cross = (E - H)/2.
"""
import functools
import math
from dataclasses import dataclass, field

import numpy as np
from scipy.special import jv, jvp, jn_zeros, jnp_zeros

C0 = 299_792_458.0
ETA0 = 376.730313668
MU0 = 4e-7 * math.pi

_TE_ROOTS = jnp_zeros(1, 400)
_TM_ROOTS = jn_zeros(1, 400)


# ------------------------------------------------------------------------------------------------------ modes
class Modes:
    """TE1n / TM1n modes of a circular guide of radius r with cutoff wavenumber below kc_max."""

    def __init__(self, r, k, kc_max):
        te = _TE_ROOTS[_TE_ROOTS < kc_max * r]
        tm = _TM_ROOTS[_TM_ROOTS < kc_max * r]
        if len(te) == 0:
            te = _TE_ROOTS[:1]
        chi = np.concatenate([te, tm])
        is_te = np.concatenate([np.ones(len(te), bool), np.zeros(len(tm), bool)])
        o = np.argsort(chi, kind="stable")
        self.r, self.k = r, k
        self.chi, self.is_te = chi[o], is_te[o]
        self.kc = self.chi / r
        b2 = k * k - self.kc ** 2
        self.beta = np.where(b2 > 0, np.sqrt(np.abs(b2)), -1j * np.sqrt(np.abs(b2)))   # e^{-j beta z}
        self.prop = b2 > 0
        # normalised wave admittance y = eta * Y: TE beta/k, TM k/beta
        self.y = np.where(self.is_te, self.beta / k, k / self.beta)
        self.n = len(self.chi)
        self.norm = self._norm()

    def fg(self, rho):
        """Unnormalised (f, g) = (E_rho / sin phi, E_phi / cos phi) of each mode at radii rho: arrays (n, len(rho))."""
        rho = np.asarray(rho, float)
        u = np.outer(self.kc, rho)
        u = np.where(u == 0, 1e-30, u)
        j1u = jv(1, u) / u
        j1p = jvp(1, u)
        te = self.is_te[:, None]
        return np.where(te, j1u, j1p), np.where(te, j1p, j1u)

    def _norm(self):
        # closed forms of pi * int_0^r (f^2 + g^2) rho d rho  (Marcuvitz): TE: pi/(2 kc^2) (chi'^2 - 1) J1(chi')^2,
        # TM: pi/(2 kc^2) chi^2 J1'(chi)^2
        c = self.chi
        te = math.pi / (2 * self.kc ** 2) * (c ** 2 - 1) * jv(1, c) ** 2
        tm = math.pi / (2 * self.kc ** 2) * c ** 2 * jvp(1, c) ** 2
        return np.sqrt(np.where(self.is_te, te, tm))

    def fg_n(self, rho):
        f, g = self.fg(rho)
        return f / self.norm[:, None], g / self.norm[:, None]

    def attenuation(self, rs):
        """Wall-loss attenuation (Np/m) of each propagating mode for surface resistance rs (ohm)."""
        if not rs:
            return np.zeros(self.n)
        q = np.where(self.prop, np.sqrt(np.clip(1 - (self.kc / self.k) ** 2, 1e-12, None)), np.inf)
        base = rs / (self.r * ETA0 * q)
        te = base * ((self.kc / self.k) ** 2 + 1.0 / (self.chi ** 2 - 1.0))
        return np.where(self.prop, np.where(self.is_te, te, base), 0.0)


@functools.lru_cache(maxsize=None)
def _leggauss(n):
    """Gauss-Legendre nodes and weights; cached because the O(n^3) eigenvalue solve dominates every `solve`."""
    return np.polynomial.legendre.leggauss(n)


def _gl(n, a):
    x, w = _leggauss(n)
    return 0.5 * a * (x + 1), 0.5 * a * w


def coupling(m1, m2):
    """X[j, i] = int_{S1} e1_i . e2_j dS (normalised modes, guide 1 radius <= guide 2 radius)."""
    a = m1.r
    n = int(3 * max(m2.kc.max(), m1.kc.max()) * a / math.pi) * 8 + 64
    rho, w = _gl(n, a)
    f1, g1 = m1.fg_n(rho)
    f2, g2 = m2.fg_n(rho)
    return math.pi * ((f2 * w * rho) @ f1.T + (g2 * w * rho) @ g1.T)


def junction(m1, m2):
    """GSM of a step from guide 1 (radius a, port 1) to the coaxial larger guide 2 (radius b >= a, port 2).
    Amplitudes are of the normalised modes (power |c|^2 Re(y)/(2 eta)); port 1 waves travel +z into the step,
    port 2 waves travel -z into it."""
    X = coupling(m1, m2)                                   # (n2, n1)
    Y1, Y2 = np.diag(m1.y), np.diag(m2.y)
    XtY2 = X.T @ Y2
    F = np.linalg.inv(Y1 + XtY2 @ X)
    S11 = F @ (Y1 - XtY2 @ X)
    S12 = 2 * F @ XtY2
    S21 = X @ (np.eye(m1.n) + S11)
    S22 = X @ S12 - np.eye(m2.n)
    return [S11, S12, S21, S22]


@functools.lru_cache(maxsize=2048)
def _modes(r, k, kc_max):
    """Modes(r, k, kc_max), shared between solves (the _mm_step iteration re-solves the same sections many times).
    Treat the result as read-only."""
    return Modes(r, k, kc_max)


@functools.lru_cache(maxsize=4096)     # > the ~800 steps of a long flared horn: _mm_step re-solves the same flare
def _junction(r1, r2, k, kc_max):           # (only r1 and Lp change), and an LRU smaller than one solve never hits
    """GSM of the step between guides of radii r1 and r2 (either order), cached on (r1, r2, k, kc_max). The
    matrices are shared: callers must not modify them in place (star() and flip() do not)."""
    if r2 >= r1:
        return tuple(junction(_modes(r1, k, kc_max), _modes(r2, k, kc_max)))
    return tuple(flip(junction(_modes(r2, k, kc_max), _modes(r1, k, kc_max))))


def flip(S):
    return [S[3], S[2], S[1], S[0]]


def line(m, L, rs=0.0):
    P = np.diag(np.exp(-(1j * m.beta + m.attenuation(rs)) * L))
    Z = np.zeros((m.n, m.n), complex)
    return [Z, P, P, Z]


def star(A, B):
    """Redheffer star product (A then B)."""
    A11, A12, A21, A22 = A
    B11, B12, B21, B22 = B
    I = np.eye(A22.shape[0])
    D = np.linalg.inv(I - B11 @ A22)
    E = np.linalg.inv(I - A22 @ B11)
    return [A11 + A12 @ D @ B11 @ A21, A12 @ D @ B12, B21 @ E @ A21, B22 + B21 @ E @ A22 @ B12]


# ------------------------------------------------------------------------------------------------------ profile
def staircase(profile, dz):
    """Uniform sections [(radius, length)] approximating a piecewise-linear wall profile [(z, r), ...]. Two points at
    the same z make a step (corrugations, dual-mode steps). Sloped segments are cut into pieces <= dz with the radius
    taken at each piece's midpoint."""
    secs = []
    for (z0, r0), (z1, r1) in zip(profile[:-1], profile[1:]):
        L = z1 - z0
        if L <= 0:
            continue
        n = max(1, int(math.ceil(L / dz))) if r1 != r0 else 1
        for i in range(n):
            r = r0 + (r1 - r0) * (i + 0.5) / n
            if secs and abs(secs[-1][0] - r) < 1e-12:
                secs[-1] = (r, secs[-1][1] + L / n)
            else:
                secs.append((r, L / n))
    return secs


# ------------------------------------------------------------------------------------------------------ solve
@dataclass
class HornResult:
    freq: float
    k: float
    a: float
    modes: Modes
    amp: np.ndarray                 # forward amplitudes of the aperture modes (TE11 in = 1)
    s11: complex                    # TE11 reflection at the input
    refl_power: float               # all reflected power (fraction of input)
    loss_power: float               # wall loss (fraction of input)
    th: np.ndarray = field(default=None)
    E: np.ndarray = field(default=None)
    H: np.ndarray = field(default=None)

    # ---- derived
    @property
    def co(self):
        return (self.E + self.H) / 2

    @property
    def xp(self):
        return (self.E - self.H) / 2

    def tm11_te11(self):
        """Complex TM11/TE11 amplitude ratio at the aperture in the legacy horn.py normalisation (fields of the
        unnormalised (f, g) at the same radius), so it can be compared with FeedPattern.alpha."""
        m = self.modes
        i_te = int(np.where(m.is_te)[0][0])
        tms = np.where(~m.is_te)[0]
        if len(tms) == 0:
            return 0j
        i_tm = int(tms[0])
        return complex(self.amp[i_tm] / m.norm[i_tm] / (self.amp[i_te] / m.norm[i_te]))

    def directivity_dbi(self):
        """From the integrated pattern over the full sphere (0..180 deg)."""
        t = np.radians(self.th)
        tot = np.trapezoid((np.abs(self.E) ** 2 + np.abs(self.H) ** 2) * np.sin(t), t)
        return 10 * math.log10(4 * abs(self.E[0]) ** 2 / tot)

    def directivity_ap_dbi(self):
        """From the power the propagating aperture modes carry (aperture-power method)."""
        m = self.modes
        p = np.sum(np.abs(self.amp) ** 2 * np.real(m.y) * m.prop)
        # |E_th| = (k / r) |E| (E holds the 1/2 of the obliquity and drops 2 pi), U = r^2 |E_th|^2 / (2 eta),
        # P = sum |c|^2 Re(y) / (2 eta)  ->  D = 4 pi k^2 |E(0)|^2 / sum |c|^2 Re(y)
        return 10 * math.log10(4 * math.pi * self.k ** 2 * abs(self.E[0]) ** 2 / p)

    def gain_dbi(self):
        """Aperture-power directivity (exact power bookkeeping) less wall loss and input mismatch."""
        return self.directivity_ap_dbi() + 10 * math.log10(max(1 - self.loss_power - self.refl_power, 1e-12))

    def width_deg(self, pat, level_db):
        """Full width (deg) where |pat| first falls to level_db below boresight."""
        d = 20 * np.log10(np.abs(pat) / abs(pat[0]) + 1e-30)
        i = int(np.argmax(d < level_db))
        if i == 0:
            return float("nan")
        th = self.th
        return float(2 * (th[i - 1] + (d[i - 1] - level_db) / (d[i - 1] - d[i]) * (th[i] - th[i - 1])))

    def sidelobe_db(self, pat):
        """Highest lobe beyond the first null (dB rel. peak), within 0..90 deg."""
        d = 20 * np.log10(np.abs(pat) / abs(pat[0]) + 1e-30)
        m = self.th <= 90
        d = d[m]
        i = 1
        while i < len(d) - 1 and not (d[i] < d[i - 1] and d[i] <= d[i + 1]):
            i += 1
        return float(d[i:].max()) if i < len(d) - 1 else float("-inf")

    def xpol_peak_db(self, th_max=90.0):
        """Peak cross-polar level (45-deg plane for linear pol = CP cross level) re co-pol peak."""
        m = self.th <= th_max
        return float(20 * np.log10(np.max(np.abs(self.xp[m])) / abs(self.co[0]) + 1e-30))

    def ar_db(self):
        c, x = np.abs(self.co), np.abs(self.xp)
        return 20 * np.log10((c + x) / np.maximum(c - x, 1e-30))

    def phase_centre(self, half_deg, pat=None, dmin=None, dmax=None, n=6001):
        """Practical phase centre (m behind the aperture; negative = in front): the axial reference point maximising
        the phase efficiency over 0..half_deg (Milligan Eq. 8-7 weighting), searched over a wide range."""
        pat = self.co if pat is None else pat
        lam = 2 * math.pi / self.k
        m = (self.th > 0) & (self.th <= half_deg)
        t, p = np.radians(self.th[m]), pat[m]
        w = np.abs(p) * np.tan(t / 2)
        dmin = -2 * lam if dmin is None else dmin
        dmax = 40 * lam if dmax is None else dmax
        ds = np.linspace(dmin, dmax, n)
        ph = np.exp(1j * self.k * np.outer(ds, np.cos(t)))
        pel = np.abs(ph @ (p * np.tan(t / 2))) ** 2 / np.sum(w) ** 2
        i = int(np.argmax(pel))
        return float(ds[i]), float(pel[i])

    def summary(self, half_deg=None):
        lam = 2 * math.pi / self.k
        bw10 = self.width_deg(self.co, -10)
        h = half_deg or max(bw10 / 2, 5.0)
        pc, pel = self.phase_centre(h)
        return dict(directivity_dbi=round(self.directivity_dbi(), 3), directivity_ap_dbi=round(self.directivity_ap_dbi(), 3),
                    gain_dbi=round(self.gain_dbi(), 3), s11_db=round(20 * math.log10(abs(self.s11) + 1e-30), 2),
                    hpbw_E=round(self.width_deg(self.E, -3), 2), hpbw_H=round(self.width_deg(self.H, -3), 2),
                    bw10_E=round(self.width_deg(self.E, -10), 2), bw10_H=round(self.width_deg(self.H, -10), 2),
                    bw10_co=round(bw10, 2), sll_E=round(self.sidelobe_db(self.E), 2), sll_H=round(self.sidelobe_db(self.H), 2),
                    xpol_peak_db=round(self.xpol_peak_db(), 2), pc_lam=round(pc / lam, 3), pel=round(pel, 4),
                    tm11_te11=self.tm11_te11())


def solve(profile, freq, n_evan=10, dz=None, sigma=None, thetas=None, sections=None):
    """Mode-matching analysis of a BOR horn with wall profile [(z, r)] (m), fed by TE11 in the first section.

    n_evan : evanescent modes per family kept at the aperture (kc_max = k + n_evan pi / a_ap)
    dz     : staircase step (default lambda/40)
    sigma  : wall conductivity (S/m) for wall loss, None = PEC
    """
    k = 2 * math.pi * freq / C0
    lam = C0 / freq
    dz = dz or lam / 40
    secs = sections or staircase(profile, dz)
    a_ap = secs[-1][0]
    r_max = max(r for r, _ in secs)
    kc_max = k + n_evan * math.pi / r_max
    rs = math.sqrt(2 * math.pi * freq * MU0 / (2 * sigma)) if sigma else 0.0
    m_prev = _modes(secs[0][0], k, kc_max)
    m_in = m_prev
    S = line(m_prev, secs[0][1], rs)
    for r, L in secs[1:]:
        m = _modes(r, k, kc_max)
        S = star(S, list(_junction(m_prev.r, r, k, kc_max)))
        S = star(S, line(m, L, rs))
        m_prev = m
    m_ap = m_prev
    i0 = 0                                                  # TE11 of the input guide (lowest cutoff)
    b = S[2][:, i0]
    r = S[0][:, i0]
    p_in = float(np.real(m_in.y[i0]))
    p_ref = float(np.sum(np.abs(r) ** 2 * np.real(m_in.y) * m_in.prop)) / p_in
    p_out = float(np.sum(np.abs(b) ** 2 * np.real(m_ap.y) * m_ap.prop)) / p_in
    res = HornResult(freq=freq, k=k, a=a_ap, modes=m_ap, amp=b, s11=complex(r[i0]), refl_power=p_ref,
                     loss_power=max(0.0, 1 - p_ref - p_out) if rs else 0.0)
    radiate(res, thetas)
    return res


# ------------------------------------------------------------------------------------------------------ radiation
def mode_patterns(m, k, thetas_deg, nq=None):
    """Per-mode E- and H-plane aperture transforms PE, PH (n_modes, n_theta) for normalised modes of guide m:
    int_0^a rho (A J0(w) -/+ B J2(w)) d rho with A = (f+g)/2, B = (f-g)/2, w = k rho sin th."""
    a = m.r
    nq = nq or int(2 * (m.kc.max() + k) * a) + 96
    rho, w = _gl(nq, a)
    f, g = m.fg_n(rho)
    A, B = (f + g) / 2, (f - g) / 2
    st = np.sin(np.radians(np.asarray(thetas_deg, float)))
    W = k * np.outer(rho, st)                               # (nq, nt)
    J0, J2 = jv(0, W), jv(2, W)
    Aw, Bw = A * (w * rho), B * (w * rho)
    return Aw @ J0 - Bw @ J2, Aw @ J0 + Bw @ J2


def radiate(res, thetas=None, obliquity="mode"):
    """Principal-plane far fields of the aperture modes (2 pi / common factors dropped, consistent with
    directivity_dbi / directivity_ap_dbi). obliquity: 'mode' (per-mode y), 'huygens' (y = 1) or 'none' (E only)."""
    th = np.arange(0, 180.0001, 0.25) if thetas is None else np.asarray(thetas, float)
    m = res.modes
    PE, PH = mode_patterns(m, res.k, th)
    c = np.cos(np.radians(th))
    if obliquity == "mode":
        y = np.where(m.prop, m.y, 1.0)
    else:
        y = np.ones(m.n)
    if obliquity == "none":
        fe = np.ones((m.n, len(th))) * 2
        fh = fe
    else:
        fe = 1 + np.outer(y, c)
        fh = np.outer(y, np.ones_like(c)) + c
    res.th = th
    res.E = (res.amp[:, None] * fe * PE).sum(0) / 2
    res.H = (res.amp[:, None] * fh * PH).sum(0) / 2
    return res


def aperture_field_pattern(a, freq, coeffs, thetas=None, obliquity="mode"):
    """Radiate an aperture of radius a carrying given mode amplitudes {('TE'|'TM', n): amp} (normalised modes)."""
    k = 2 * math.pi * freq / C0
    m = Modes(a, k, k + 12 * math.pi / a)
    amp = np.zeros(m.n, complex)
    for (kind, n), v in coeffs.items():
        idx = np.where(m.is_te == (kind == "TE"))[0][n - 1]
        amp[idx] = v
    res = HornResult(freq=freq, k=k, a=a, modes=m, amp=amp, s11=0j, refl_power=0.0, loss_power=0.0)
    return radiate(res, thetas, obliquity)
