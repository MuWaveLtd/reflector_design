"""Independent physical-optics (PO) check of the subreflector spillover + diffraction loss.

The design code traces geometric-optics (GO) rays and adds a subreflector "diffraction loss" from Milligan,
Modern Antenna Design 2e, Table 8-4 (losses.diffraction_loss). This script computes the same quantity by
vector PO, the method of Milligan Sec. 2-4 / 8-13.2 (Rusch) and Balanis Antenna Theory 3e Sec. 15.4.1 B/E
(induced-current method):

  1. incident field on the sub from the CP horn (time convention e^{jwt}, fields ~ e^{-jkr});
  2. PO current J = 2 n x H_inc on the lit side of the sub (n towards the feed);
  3. J radiated with the full free-space dyadic Green's function (all 1/R, 1/R^2, 1/R^3 terms) to points
     on the main reflector, which is in the sub's near field;
  4. power delivered to the main dish = flux of the scattered Poynting vector into the paraboloid surface,
     per watt radiated by the feed; and the main-dish PO current 2 N x H_s integrated to the boresight
     co-polar far field gives the aperture efficiency, which is what Table 8-4 actually lumps together
     ("main-reflector spillover, cross-polarized subreflector reflections, phase error losses and additional
     amplitude taper losses", Milligan p. 413).

Feed models (the sub is at only 0.4-0.8 x 2D^2/lambda of the horn, so the far-field assumption is checked):
  ff0   far-field principal-plane patterns (horn.FeedPattern E/H) as a BOR1 CP point source at the practical
        phase centre, with the co-pol pattern phase removed: exactly the source the GO code assumes, so
        PO(ff0) - GO isolates the subreflector diffraction;
  ff    the same with the horn's residual pattern phase kept (adds the feed phase-error loss);
  nf    the horn's TE11 aperture field with its quadratic flare phase (horn.py's aperture model, Huygens
        source J = n x H, M = -n x E with H = z x E / eta) radiated with the same near-field kernel: no
        far-field or phase-centre assumption at all.

    python validation/po_subreflector.py            # validation checks + all cases (~25 min)
    python validation/po_subreflector.py --checks   # validation checks only (~22 min; V4 at 24 lambda is ~5 min)
    python validation/po_subreflector.py --checks --quick   # V1-V3, V5 only (~2 min)
    python validation/po_subreflector.py --cases    # design cases only (~3 min)

Results and discussion: validation/PO_SUBREFLECTOR.md.
"""
import argparse, math, pathlib, sys, time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import em                                           # noqa: E402
from reflector_design.beamdesign.horn import feed, X11                               # noqa: E402
from reflector_design.beamdesign.losses import diffraction_loss                      # noqa: E402

ETA = 4e-7 * math.pi * em.C0                                        # free-space impedance (ohm)
FREQ = 5.79e9


# ============================================================== radiation kernel
def radiate(obs, src, J=None, M=None, k=None, max_pairs=1_500_000):
    """Fields at points obs (m,3) of electric / magnetic surface currents at src (n,3).

    J, M: (K, n, 3) complex, already multiplied by the quadrature area weight (A m or V m); K current sets
    sharing the same source points are radiated in one pass. Exact free-space dyadic Green's function:
      E_J = -jk eta/4pi sum G [J a1 - Rh (Rh.J) a2],  a1 = 1 - j/kR - 1/(kR)^2,  a2 = 1 - 3j/kR - 3/(kR)^2
      H_J =  1/4pi      sum (jk + 1/R) G (J x Rh)
      E_M = -1/4pi      sum (jk + 1/R) G (M x Rh)
      H_M = -jk/(4pi eta) sum G [M a1 - Rh (Rh.M) a2]                          (G = e^{-jkR}/R)
    The sums over sources are done as matrix products: sum_n w_n (R_n . J_n) R_n = o sum(w RJ) - (w RJ) @ s,
    sum_n w_n J_n x R_n = (w @ J) x o - w @ (J x s). Returns E, H of shape (K, m, 3)."""
    k = em.cfg.k if k is None else k
    c0 = src.mean(axis=0)
    O, S = obs - c0, src - c0
    sets = J if J is not None else M
    K, m = sets.shape[0], len(O)
    E = np.zeros((K, m, 3), complex)
    H = np.zeros((K, m, 3), complex)
    prep = []
    for C in (J, M):
        if C is None:
            prep.append(None)
        else:
            prep.append((C, np.cross(C, S[None]), np.einsum("nc,knc->kn", S, C)))
    cE, cHM = -1j * k * ETA / (4 * math.pi), -1j * k / (4 * math.pi * ETA)
    step = max(1, max_pairs // len(S))
    for i0 in range(0, m, step):
        o = O[i0:i0 + step]
        dx = o[:, 0:1] - S[None, :, 0]
        dy = o[:, 1:2] - S[None, :, 1]
        dz = o[:, 2:3] - S[None, :, 2]
        R = np.sqrt(dx * dx + dy * dy + dz * dz)
        del dx, dy, dz
        iR = 1.0 / R
        q = iR / k                                     # 1/(kR)
        kR = k * R
        G = (np.cos(kR) - 1j * np.sin(kR)) * iR
        del kR, R
        W1 = G * (1 - 1j * q - q * q)
        W2 = G * (1 - 3j * q - 3 * q * q) * (iR * iR)
        HF = G * (1j * k + iR) * iR
        del G, q, iR
        sl = slice(i0, i0 + len(o))
        for which, pr in enumerate(prep):
            if pr is None:
                continue
            C, CxS, SdC = pr
            for kk in range(K):
                RC = o @ C[kk].T - SdC[kk][None, :]   # (o - s) . C for every pair
                Q = W2 * RC
                dyad = W1 @ C[kk] - (o * Q.sum(axis=1)[:, None] - Q @ S)
                curl = (np.cross(HF @ C[kk], o) - HF @ CxS[kk]) / (4 * math.pi)
                if which == 0:                         # electric current
                    E[kk, sl] += cE * dyad
                    H[kk, sl] += curl
                else:                                  # magnetic current
                    H[kk, sl] += cHM * dyad
                    E[kk, sl] -= curl
    return E, H


def poynting(E, H):
    return 0.5 * np.real(np.cross(E, np.conj(H)))


# ============================================================== quadrature helpers
def disk_rule(R_phys, h, nmin=6):
    """Polar quadrature on the unit disk: Gauss-Legendre in rho (rim exactly at rho = 1), midpoint in phi with
    ring-dependent counts so the physical spacing is <= h for a disk of physical radius R_phys.
    Returns rho, phi, w (the weight for d rho d phi; the area Jacobian is added by the caller)."""
    nr = max(nmin, int(math.ceil(0.5 * math.pi * R_phys / h)))
    x, wx = np.polynomial.legendre.leggauss(nr)
    x, wx = 0.5 * (x + 1), 0.5 * wx
    rho, phi, w = [], [], []
    for xi, wi in zip(x, wx):
        n = max(2 * nmin, int(math.ceil(2 * math.pi * xi * R_phys / h)))
        p = (np.arange(n) + 0.5) * 2 * math.pi / n
        rho.append(np.full(n, xi)); phi.append(p); w.append(np.full(n, wi * 2 * math.pi / n))
    return np.concatenate(rho), np.concatenate(phi), np.concatenate(w)


def param_surface(X, rho, phi, w, toward, d=1e-6):
    """Mesh of a surface X(rho, phi) (vectorised, returns (n,3)). Area element |X_rho x X_phi| from central
    differences; unit normal oriented towards the point `toward` (the source). Returns pts, nrm, dA."""
    P = X(rho, phi)
    Xr = (X(rho + d, phi) - X(rho - d, phi)) / (2 * d)
    Xp = (X(rho, phi + d) - X(rho, phi - d)) / (2 * d)
    N = np.cross(Xr, Xp)
    dA = np.linalg.norm(N, axis=1)
    n = N / dA[:, None]
    flip = np.einsum("nc,nc->n", n, np.asarray(toward)[None, :] - P) < 0
    n[flip] *= -1
    return P, n, dA * w


def frame(ax):
    """Feed frame (x', y', z') = (p1, p2, ax), with x' in the xz-plane (as OffsetGregorian._p1/_p2)."""
    ax = np.asarray(ax, float) / np.linalg.norm(ax)
    p1 = np.cross(ax, [0.0, 1.0, 0.0])
    p1 /= np.linalg.norm(p1)
    return p1, np.cross(ax, p1), ax


# ============================================================== feed models
class PatternFeed:
    """BOR1 circularly polarised point source from the FeedPattern principal-plane patterns (theta <= 90 deg).

    x-pol: E = E_E(th) cos(ph) th^ - E_H(th) sin(ph) ph^; y-pol: E_E sin(ph) th^ + E_H cos(ph) ph^; CP = (x + j s y)/sqrt2
    = e^{j s ph} [E_E th^ + j s E_H ph^]/sqrt2, so |E|^2 ~ (|E_E|^2 + |E_H|^2)/2 = |co|^2 + |xp|^2, co/xp = (E_E +/- E_H)/2
    as horn.py. Normalised to 1 W over theta <= 90 deg (the same total as FeedPattern.total):
    E = sqrt(2 eta) e(th, ph) e^{-jkr}/r, H = r^ x E / eta.
    mode: 'ff0' phase-stripped (co-pol phase removed, origin at the phase centre: the GO code's source),
          'ff'  pattern phase re-referenced from the mouth to the phase centre (P e^{+jk pc cos th}),
          'mouth' the pattern as computed (referenced to the aperture centre), origin at the mouth."""

    def __init__(self, fp, Fp, ax, sense=1, mode="ff0"):
        k = em.cfg.k
        self.p1, self.p2, self.ax = frame(ax)
        self.th = np.radians(np.array(fp.th))
        EE, HH = np.array(fp.E, complex), np.array(fp.H, complex)
        if mode == "mouth":
            self.origin = np.asarray(Fp, float) + fp.pc * self.ax
        else:
            self.origin = np.asarray(Fp, float)
            sh = np.exp(1j * k * fp.pc * np.cos(self.th))
            EE, HH = EE * sh, HH * sh
            if mode == "ff0":
                ph = np.exp(-1j * np.angle(0.5 * (EE + HH)))
                EE, HH = EE * ph, HH * ph
        nrm = 1.0 / math.sqrt(2 * math.pi * fp.total)
        self.EE, self.HH, self.s = EE * nrm, HH * nrm, sense

    def _interp(self, tab, th):
        return np.interp(th, self.th, tab.real, right=0.0) + 1j * np.interp(th, self.th, tab.imag, right=0.0)

    def fields(self, P):
        k = em.cfg.k
        d = P - self.origin
        r = np.linalg.norm(d, axis=1)
        x, y, z = d @ self.p1, d @ self.p2, d @ self.ax
        th = np.arccos(np.clip(z / r, -1, 1))
        ph = np.arctan2(y, x)
        eE, eH = self._interp(self.EE, th), self._interp(self.HH, th)
        ct, st, cp, sp = np.cos(th), np.sin(th), np.cos(ph), np.sin(ph)
        p1, p2, ax = self.p1[None], self.p2[None], self.ax[None]
        th_h = (ct * cp)[:, None] * p1 + (ct * sp)[:, None] * p2 - st[:, None] * ax
        ph_h = -sp[:, None] * p1 + cp[:, None] * p2
        e = (np.exp(1j * self.s * ph) / math.sqrt(2))[:, None] * (eE[:, None] * th_h + 1j * self.s * eH[:, None] * ph_h)
        E = math.sqrt(2 * ETA) * e * (np.exp(-1j * k * r) / r)[:, None]
        H = np.cross(d / r[:, None], E) / ETA
        return E, H


class ApertureFeed:
    """Near-field horn model: horn.py's TE11 aperture field with the flare's quadratic phase
    exp(-j 2 pi S (rho/a)^2) (Milligan Eq. 7-16) on the mouth, as Huygens currents J = -E_t/eta, M = E_t x z'
    (n = z', H_t = z' x E_t / eta: the source whose far field is horn.py's patterns with the (1+cos)/2 factor),
    radiated with the exact kernel. Normalised to 1 W over the whole sphere (computed numerically)."""

    def __init__(self, fp, Fp, ax, sense=1, h=None):
        lam = em.cfg.lam
        h = h or lam / 12
        self.p1, self.p2, self.ax = frame(ax)
        self.mouth = np.asarray(Fp, float) + fp.pc * self.ax
        a = fp.a
        rho, phi, w = disk_rule(a, h)
        r = rho * a
        u = X11 * rho
        j1u = em.j1_np(u)
        j1p = em.j0_np(u) - j1u / u
        A, B = 0.5 * (j1u / u + j1p), 0.5 * (j1u / u - j1p)
        q = np.exp(-2j * math.pi * fp.S * rho ** 2)
        c2, s2 = np.cos(2 * phi), np.sin(2 * phi)
        ex = (A + B * c2 + 1j * sense * B * s2) / math.sqrt(2) * q          # (x-pol + j s y-pol)/sqrt2
        ey = (B * s2 + 1j * sense * (A - B * c2)) / math.sqrt(2) * q
        self.src = self.mouth[None] + (r * np.cos(phi))[:, None] * self.p1[None] + (r * np.sin(phi))[:, None] * self.p2[None]
        Et = ex[:, None] * self.p1[None] + ey[:, None] * self.p2[None]
        dA = w * a * r                                                      # d(area) = a^2 rho drho dphi
        self.J = (-Et / ETA * dA[:, None])[None]
        self.M = (np.cross(Et, self.ax[None]) * dA[:, None])[None]
        P, self.fwd = self._power()
        self.J /= math.sqrt(P)
        self.M /= math.sqrt(P)
        self.fwd_fraction = self.fwd / P

    def far(self, th, ph, Rf=None):
        Rf = Rf or 2000 * em.cfg.lam
        d = (np.sin(th) * np.cos(ph))[:, None] * self.p1[None] + (np.sin(th) * np.sin(ph))[:, None] * self.p2[None] \
            + np.cos(th)[:, None] * self.ax[None]
        E, H = radiate(self.mouth[None] + Rf * d, self.src, J=self.J, M=self.M)
        return E[0], H[0], Rf

    def _power(self):
        x, wx = np.polynomial.legendre.leggauss(120)
        nph = 8
        th = np.repeat(np.arccos(x), nph)
        ph = np.tile((np.arange(nph) + 0.5) * 2 * math.pi / nph, len(x))
        E, _, Rf = self.far(th, ph)
        U = np.sum(np.abs(E) ** 2, axis=1) * Rf ** 2 / (2 * ETA)
        wt = np.repeat(wx, nph) * 2 * math.pi / nph
        return float(np.sum(U * wt)), float(np.sum((U * wt)[np.repeat(x, nph) > 0]))

    def fields(self, P):
        E, H = radiate(P, self.src, J=self.J, M=self.M)
        return E[0], H[0]


def make_feed(model, fp, Fp, ax, sense):
    return ApertureFeed(fp, Fp, ax, sense) if model == "nf" else PatternFeed(fp, Fp, ax, sense, model)


def cone_fraction(fp, theta_rad):
    """Fraction of the feed's power (co + cross, per FeedPattern.total) inside the cone theta (GO intercept)."""
    th = np.radians(np.array(fp.th))
    p = (np.abs(np.array(fp.co)) ** 2 + np.abs(np.array(fp.xp)) ** 2) * np.sin(th)
    fine = np.linspace(0, theta_rad, 4001)
    return float(np.trapezoid(np.interp(fine, th, p), fine) / (fp.total))


# ============================================================== geometry meshes
def og_sub_mesh(geo, h):
    """Offset-Gregorian ellipsoid: the section seen from F inside the cone psie about -u0 (the code's sub rim)."""
    u0 = np.array(geo.u0)
    p1, p2, ax = frame(-u0)
    F, Fp = np.array(geo.F), np.array(geo.Fp)
    d = Fp - F
    tq = math.tan(geo.psie / 2)

    def X(rho, phi):
        ang = 2 * np.arctan(rho * tq)
        w = np.cos(ang)[:, None] * ax[None] + (np.sin(ang) * np.cos(phi))[:, None] * p1[None] \
            + (np.sin(ang) * np.sin(phi))[:, None] * p2[None]
        t = (4 * geo.a ** 2 - d @ d) / (4 * geo.a - 2 * (w @ d))
        return F[None] + w * t[:, None]
    rim = np.array(geo.rim)
    per = np.sum(np.linalg.norm(np.roll(rim, -1, 0) - rim, axis=1))
    rho, phi, w = disk_rule(per / (2 * math.pi), h)
    return param_surface(X, rho, phi, w, Fp)


def cass_sub_mesh(geo, h):
    """Cassegrain hyperboloid z = z_hc + a sqrt(1 + r^2/b^2), r <= Ds_phys/2 (feed focus at z_feed below it)."""
    Rs = geo.Ds_phys / 2

    def X(rho, phi):
        r = rho * Rs
        return np.stack([r * np.cos(phi), r * np.sin(phi), geo.z_hc + geo.a * np.sqrt(1 + (r / geo.b) ** 2)], axis=1)
    rho, phi, w = disk_rule(Rs, h)
    return param_surface(X, rho, phi, w, np.array([0.0, 0.0, geo.z_feed]))


def main_mesh(f, xc, D, h):
    """Paraboloid x^2 + y^2 = 4 f z over the projected disk centre (xc, 0), diameter D. Returns points and the
    area-weighted normal N dA = (-x/2f, -y/2f, 1) dx dy (pointing to the concave, illuminated side)."""
    rho, phi, w = disk_rule(D / 2, h)
    r = rho * D / 2
    x, y = xc + r * np.cos(phi), r * np.sin(phi)
    P = np.stack([x, y, (x * x + y * y) / (4 * f)], axis=1)
    dxdy = w * (D / 2) ** 2 * rho
    N = np.stack([-x / (2 * f), -y / (2 * f), np.ones_like(x)], axis=1) * dxdy[:, None]
    return P, N


# ============================================================== one PO evaluation
def cone_points(apex, axis, half_angle, Rf, nth=64, nph=128):
    """Far-field sphere cap (radius Rf about apex, half-angle about axis): points, outward unit dirs, weights."""
    p1, p2, ax = frame(axis)
    x, wx = np.polynomial.legendre.leggauss(nth)
    c0 = math.cos(half_angle)
    ct = c0 + (1 - c0) * 0.5 * (x + 1)
    w = (1 - c0) * 0.5 * wx
    ph = (np.arange(nph) + 0.5) * 2 * math.pi / nph
    CT, PH = np.repeat(ct, nph), np.tile(ph, nth)
    ST = np.sqrt(1 - CT ** 2)
    d = (ST * np.cos(PH))[:, None] * p1[None] + (ST * np.sin(PH))[:, None] * p2[None] + CT[:, None] * ax[None]
    return np.asarray(apex)[None] + Rf * d, d, np.repeat(w, nph) * (2 * math.pi / nph) * Rf ** 2


def po_dual(sub, main, D, feeds, cone=None):
    """sub = (pts, nrm, dA); main = (pts, NdA); feeds = list of feed objects. For each feed returns
    dict(p_sub = incident power on the sub, p_main = scattered power into the main dish,
         eta_co = boresight (+z) co-polar aperture efficiency from the main-dish PO currents, xpd_db)."""
    k, lam = em.cfg.k, em.cfg.lam
    sp, sn, sa = sub
    Js, psub = [], []
    for fd in feeds:
        Ei, Hi = fd.fields(sp)
        psub.append(-float(np.sum(np.einsum("nc,nc->n", poynting(Ei, Hi), sn) * sa)))
        Js.append(2 * np.cross(sn, Hi) * sa[:, None])
    mp, mN = main
    E, H = radiate(mp, sp, J=np.array(Js))
    out = []
    for kk in range(len(feeds)):
        pmain = -float(np.sum(poynting(E[kk], H[kk]) * mN))
        Jm = 2 * np.cross(mN, H[kk])                                          # PO current x dA on the main dish
        F = -1j * k * ETA / (4 * math.pi) * np.sum(Jm[:, :2] * np.exp(1j * k * mp[:, 2])[:, None], axis=0)
        cps = [abs(F[0] - 1j * s * F[1]) ** 2 / 2 for s in (1, -1)]           # F . conj((x + j s y)/sqrt2)
        U = max(cps) / (2 * ETA)
        eta = 4 * math.pi * U * lam ** 2 / (4 * math.pi * math.pi * (D / 2) ** 2)
        # same with the aperture phase removed point by point: eta_amp/eta_co is the PO phase-error loss and
        # eta_GO/eta_amp the amplitude (power + taper) part of the PO-GO gain difference
        s_co = 1 if cps[0] >= cps[1] else -1
        a = (Jm[:, 0] - 1j * s_co * Jm[:, 1]) / math.sqrt(2)
        eta_amp = eta * (np.sum(np.abs(a)) / abs(np.sum(a * np.exp(1j * k * mp[:, 2])))) ** 2
        out.append(dict(p_sub=psub[kk], p_main=pmain, eta_co=eta, eta_amp=eta_amp,
                        xpd_db=10 * math.log10(max(cps) / max(min(cps), 1e-30))))
    if cone is not None:
        # alternative (far-field) estimate: sub's scattered far field from the virtual focus, integrated over the
        # cone that the main rim subtends there
        cp_, cd, cw = cone_points(*cone, Rf=3000 * em.cfg.lam)
        Ec, Hc = radiate(cp_, sp, J=np.array(Js))
        for kk in range(len(feeds)):
            out[kk]["p_cone_ff"] = float(np.sum(np.einsum("nc,nc->n", poynting(Ec[kk], Hc[kk]), cd) * cw))
    return out


def db(x):
    return 10 * math.log10(x)


# ============================================================== design cases
def spec_():
    from reflector_design.beamdesign.spec import Spec
    return Spec(power_w=200, freq_hz=FREQ, distances_m=[10.0], antenna="offset_gregorian").validate()


def og_case(choice, D=0.9, h_sub=None, h_main=None, models=("ff0", "ff", "mouth", "nf"), senses=(1, -1), geo_fp=None,
            cone=True):
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    lam = em.cfg.lam
    geo, fp, info = geo_fp or og.make(spec_(), D, choice)
    t = time.time()
    sub = og_sub_mesh(geo, h_sub or lam / 12)
    main = main_mesh(geo.f, geo.H, geo.D, h_main or lam / 2.5)
    feeds, tags = [], []
    for m in models:
        for s in (senses if m == "ff0" else senses[:1]):
            feeds.append(make_feed(m, fp, geo.Fp, geo.feed_axis, s)); tags.append((m, s))
    res = po_dual(sub, main, geo.D, feeds, cone=(np.array(geo.F), np.array(geo.u0), geo.psie) if cone else None)
    feff = 1 / (4 * math.tan(math.radians(info["theta0"]) / 2))
    t84 = diffraction_loss(info["Ds"], feff, info["taper"], "Gregorian (ellipsoid)")
    dist = [math.dist(P, geo.Fp) for P in geo.rim]
    return dict(name="offset Gregorian D %.2f m, horn %g/%g/%g" % ((geo.D,) + tuple(choice)), D=geo.D,
                ds_lam=geo.Ds_major / lam, ds_minor_lam=geo.Ds_minor / lam,
                go_frac=cone_fraction(fp, geo.theta_e), go_eta=abs(geo.aperture_integral()) ** 2 / (math.pi * (geo.D / 2) ** 2),
                t84=t84, ff_ratio=(min(dist), max(dist)), ff_dist=2 * (2 * fp.a) ** 2 / lam,
                nf_fwd=next((f.fwd_fraction for f in feeds if isinstance(f, ApertureFeed)), None),
                res=dict(zip(tags, res)), n_sub=len(sub[0]), n_main=len(main[0]), secs=time.time() - t)


def cass_case(D, args=("equal_blockage", 0.0, 38.0, 10.0, 0.08, 0.35), h_sub=None, h_main=None,
              models=("ff0", "ff", "mouth", "nf"), senses=(1,), geo=None):
    from reflector_design.beamdesign.geometries import cassegrain as cg
    from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
    lam = em.cfg.lam
    if geo is None:
        geo, fp, info = cg.make_raised(spec_(), D, *args)
    else:                                   # explicit geometry (Table 8-4 benchmark): horn from args
        fp, info = feed(args[2], args[3], args[4]), dict(taper=args[3])
    t = time.time()
    sub = cass_sub_mesh(geo, h_sub or lam / 12)
    main = main_mesh(geo.f, 0.0, geo.D, h_main or lam / 2.5)
    Fp, ax = np.array([0.0, 0.0, geo.z_feed]), np.array([0.0, 0.0, 1.0])
    feeds, tags = [], []
    for m in models:
        for s in (senses if m == "ff0" else senses[:1]):
            feeds.append(make_feed(m, fp, Fp, ax, s)); tags.append((m, s))
    res = po_dual(sub, main, geo.D, feeds, cone=(np.array([0.0, 0.0, geo.f]), np.array([0.0, 0.0, -1.0]), geo.psi0))
    feff = 1 / (4 * math.tan(geo.theta0 / 2))
    t84 = diffraction_loss(geo.Ds_phys, feff, info["taper"], "cassegrain")
    rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, 0.0)
    rim = math.hypot(geo.Ds / 2, geo.z_hc + geo.a * math.sqrt(1 + (geo.Ds / 2 / geo.b) ** 2) - geo.z_feed)
    return dict(name="%s Cassegrain D %.1f m, horn %g/%g/%g" % ("raised" if args[0] else "Table 8-4 benchmark", D, args[2], args[3], args[4]), D=D,
                ds_lam=geo.Ds_phys / lam, go_frac=cone_fraction(fp, geo.theta0), go_eta=aperture_efficiency(rays, D),
                t84=t84, ff_ratio=(geo.z_subvertex - geo.z_feed, rim), ff_dist=2 * (2 * fp.a) ** 2 / lam,
                nf_fwd=next((f.fwd_fraction for f in feeds if isinstance(f, ApertureFeed)), None),
                res=dict(zip(tags, res)), n_sub=len(sub[0]), n_main=len(main[0]), secs=time.time() - t)


def report_case(c):
    lam = em.cfg.lam
    print("\n== %s  (sub %.2f lambda; %d sub x %d main points, %.0f s)" % (c["name"], c["ds_lam"], c["n_sub"], c["n_main"], c["secs"]))
    r0, r1 = c["ff_ratio"]
    print("   horn far-field distance 2D^2/lambda = %.2f lambda; feed -> sub %.2f..%.2f lambda = %.2f..%.2f x 2D^2/lambda"
          % (c["ff_dist"] / lam, r0 / lam, r1 / lam, r0 / c["ff_dist"], r1 / c["ff_dist"]))
    if c["nf_fwd"] is not None:
        print("   nf horn model: %.4f of its power in the forward hemisphere (pattern models: 1 by construction)" % c["nf_fwd"])
    print("   GO: feed power in sub cone %.4f (spillover %.3f dB); GO aperture efficiency (co-pol, code) %.4f"
          % (c["go_frac"], -db(c["go_frac"]), c["go_eta"]))
    print("   Table 8-4 (code): %.3f dB  [%s]" % (c["t84"]["loss_db"], c["t84"]["note"] or "in table range"))
    print("   %-8s %9s %9s %9s %9s %11s %9s %11s %11s %8s" % ("model", "P_sub", "P_main", "P_cone_ff", "eta_PO", "PO-GO pow", "spill",
                                                           "PO-GO gain", "(phase)", "XPD"))
    for (m, s), r in c["res"].items():
        print("   %-8s %9.4f %9.4f %9.4f %9.4f %9.3f dB %6.3f dB %8.3f dB %8.3f dB %6.1f dB"
              % ("%s%s" % (m, "+" if s > 0 else "-"), r["p_sub"], r["p_main"], r.get("p_cone_ff", float("nan")), r["eta_co"],
                 db(c["go_frac"] / r["p_main"]), -db(r["p_main"] / r["p_sub"]), db(c["go_eta"] / r["eta_co"]),
                 db(r["eta_amp"] / r["eta_co"]), min(r["xpd_db"], 99.9)))


# ============================================================== validation checks
def check_dipole():
    """V1: kernel vs the closed-form Hertzian electric and magnetic dipole fields (all near-field terms) and the
    radiated power through a sphere of radius lambda/4 (Balanis Eqs. 4-8, 4-10a-c, 4-16)."""
    k, lam = em.cfg.k, em.cfg.lam
    rng = np.random.default_rng(1)
    n = 400
    v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    r = lam * np.exp(rng.uniform(np.log(0.05), np.log(20), n))
    P = v * r[:, None]
    th = np.arccos(v[:, 2]); ph = np.arctan2(v[:, 1], v[:, 0])
    rh = v
    thh = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], 1)
    phh = np.stack([-np.sin(ph), np.cos(ph), 0 * ph], 1)
    kr = k * r
    e = np.exp(-1j * kr)
    Il = 1e-3
    Er = ETA * Il * np.cos(th) / (2 * math.pi * r ** 2) * (1 + 1 / (1j * kr)) * e
    Et = 1j * ETA * k * Il * np.sin(th) / (4 * math.pi * r) * (1 + 1 / (1j * kr) - 1 / kr ** 2) * e
    Hp = 1j * k * Il * np.sin(th) / (4 * math.pi * r) * (1 + 1 / (1j * kr)) * e
    Ea = Er[:, None] * rh + Et[:, None] * thh
    Ha = Hp[:, None] * phh
    src = np.zeros((1, 3))
    E, H = radiate(P, src, J=np.array([[[0, 0, Il]]], complex))
    errE = np.max(np.linalg.norm(E[0] - Ea, axis=1) / np.linalg.norm(Ea, axis=1))
    errH = np.max(np.linalg.norm(H[0] - Ha, axis=1) / np.linalg.norm(Ha, axis=1))
    # magnetic dipole by duality: H_M = E_J/eta^2 pattern, E_M = -eta H_J
    Em, Hm = radiate(P, src, M=np.array([[[0, 0, Il * ETA]]], complex))
    errM = max(np.max(np.linalg.norm(Hm[0] - Ea / ETA, axis=1) / np.linalg.norm(Ea / ETA, axis=1)),
               np.max(np.linalg.norm(Em[0] + ETA * Ha, axis=1) / np.linalg.norm(ETA * Ha, axis=1)))
    # power through a sphere of radius lambda/4 (reactive near field)
    x, wx = np.polynomial.legendre.leggauss(40)
    nph = 16
    ct = np.repeat(x, nph); phs = np.tile((np.arange(nph) + 0.5) * 2 * math.pi / nph, len(x))
    st = np.sqrt(1 - ct ** 2)
    d = np.stack([st * np.cos(phs), st * np.sin(phs), ct], 1)
    Rs = lam / 4
    E2, H2 = radiate(Rs * d, src + 1e-9, J=np.array([[[0, 0, Il]]], complex))
    Pn = float(np.sum(np.einsum("nc,nc->n", poynting(E2[0], H2[0]), d) * np.repeat(wx, nph) * (2 * math.pi / nph) * Rs ** 2))
    Pa = ETA * math.pi / 3 * (Il / lam) ** 2
    print("V1 dipole kernel: max rel. error E %.1e, H %.1e (0.05-20 lambda); magnetic dipole %.1e; "
          "power through r = lambda/4 sphere / analytic = %.6f" % (errE, errH, errM, Pn / Pa))
    return dict(errE=errE, errH=errH, errM=errM, power_ratio=Pn / Pa)


def check_plate(fp, Rp_lam, h_lam, models=("ff0",), h=None, near=True, far_n=(90, 360)):
    """V2: PO energy conservation on a flat disk (radius Rp) under the horn (height h, pointing down).
    The PO sheet radiates mirror-image fields on its two sides and tangential H of the scattered field vanishes
    on the plane outside the disk, so the scattered flux through ANY hemisphere above the disk is the reflected
    power; it must equal the incident power on the disk (GO: the feed's power inside atan(Rp/h)) up to edge
    diffraction, and the near and far hemispheres must agree exactly (free-space conservation of the kernel)."""
    lam = em.cfg.lam
    Rp, hh = Rp_lam * lam, h_lam * lam
    Fp, ax = np.array([0.0, 0.0, hh]), np.array([0.0, 0.0, -1.0])

    def X(rho, phi):
        return np.stack([rho * Rp * np.cos(phi), rho * Rp * np.sin(phi), 0 * rho], 1)
    rho, phi, w = disk_rule(Rp, h or lam / 10)
    sp, sn, sa = param_surface(X, rho, phi, w, Fp)
    out = []
    for m in models:
        fd = make_feed(m, fp, Fp, ax, 1)
        Ei, Hi = fd.fields(sp)
        pinc = -float(np.sum(np.einsum("nc,nc->n", poynting(Ei, Hi), sn) * sa))
        J = (2 * np.cross(sn, Hi) * sa[:, None])[None]
        row = dict(model=m, go=cone_fraction(fp, math.atan(Rp / hh)), pinc=pinc)
        for tag, Rh, nth in (("far", 3000 * lam, far_n[0]), ("near", 1.2 * math.hypot(Rp, hh), None)):
            if tag == "near" and not near:
                continue
            nth = nth or int(math.ceil(0.5 * math.pi * Rh / (0.4 * lam)))
            x, wx = np.polynomial.legendre.leggauss(nth)
            x, wx = 0.5 * (x + 1), 0.5 * wx                     # cos(theta) in (0, 1): upper hemisphere
            pts, wts = [], []
            for ci, wi in zip(x, wx):
                nph = max(16, int(math.ceil(2 * math.pi * Rh * math.sqrt(1 - ci * ci) / (0.4 * lam))))
                if tag == "far":
                    nph = max(16, min(nph, far_n[1]))
                p = (np.arange(nph) + 0.5) * 2 * math.pi / nph
                s = math.sqrt(1 - ci * ci)
                pts.append(np.stack([s * np.cos(p), s * np.sin(p), np.full(nph, ci)], 1))
                wts.append(np.full(nph, wi * 2 * math.pi / nph))
            d, wt = np.concatenate(pts), np.concatenate(wts)
            E, H = radiate(Rh * d, sp, J=J)
            row[tag] = float(np.sum(np.einsum("nc,nc->n", poynting(E[0], H[0]), d) * wt) * Rh ** 2)
        out.append(row)
        print("V2 flat disk %.0f lambda dia., horn %.1f lambda above (%s): GO cone %.4f, PO incident %.4f, "
              "PO reflected far %.4f%s -> reflected/incident %.4f (%.3f dB)"
              % (2 * Rp_lam, h_lam, m, row["go"], pinc, row["far"],
                 ", near (R = %.1f lambda) %.4f" % (1.2 * math.hypot(Rp_lam, h_lam), row["near"]) if near else "",
                 row["far"] / pinc, db(row["far"] / pinc)))
    return out


def check_horn_far_field(fp):
    """V5: far field of the nf aperture model vs horn.FeedPattern (normalised |E|^2 of the CP field)."""
    af = ApertureFeed(fp, np.zeros(3), np.array([0.0, 0.0, 1.0]))
    th = np.radians(np.arange(0, 91, 2.0))
    out = []
    for ph0 in (0.0, math.pi / 2):
        E, _, Rf = af.far(th, np.full(len(th), ph0))
        U = np.sum(np.abs(E) ** 2, axis=1)
        ref = np.interp(np.degrees(th), fp.th, (np.abs(np.array(fp.E)) ** 2 + np.abs(np.array(fp.H)) ** 2) / 2)
        a, b = 10 * np.log10(U / U[0]), 10 * np.log10(ref / ref[0])
        m = b > -30
        out.append(float(np.max(np.abs(a - b)[m])))
    print("V5 nf horn model far field vs horn.FeedPattern: max |difference| %.3f dB (above -30 dB, theta 0-90 deg); "
          "forward-hemisphere power fraction %.4f" % (max(out), af.fwd_fraction))
    return max(out)


def check_prime_focus(D=2.0, f_over_D=0.35, horn=(60.0, 12.0, 0.08), h_main=None):
    """V6: the main-dish half of the method alone. Feed (ff0) at the focus of an on-axis paraboloid; the PO
    current 2 N x H_inc integrated to the boresight co-pol far field must reproduce the GO aperture-integration
    efficiency eta = |2 pi int sqrt(U_co(psi) sin(psi) r dr/dpsi) dpsi|^2 / (pi R^2), r = 2 f tan(psi/2)
    (Milligan Sec. 8-2 / Balanis Sec. 15.4.1: the two methods agree for the boresight gain of a large dish)."""
    lam, k = em.cfg.lam, em.cfg.k
    f = f_over_D * D
    fp = feed(*horn)
    fd = PatternFeed(fp, np.array([0.0, 0.0, f]), np.array([0.0, 0.0, -1.0]), 1, "ff0")
    mp, mN = main_mesh(f, 0.0, D, h_main or lam / 2.5)
    _, H = fd.fields(mp)
    Jm = 2 * np.cross(mN, H)
    F = -1j * k * ETA / (4 * math.pi) * np.sum(Jm[:, :2] * np.exp(1j * k * mp[:, 2])[:, None], axis=0)
    U = max(abs(F[0] - 1j * s * F[1]) ** 2 / 2 for s in (1, -1)) / (2 * ETA)
    eta_po = U * lam ** 2 / (math.pi * (D / 2) ** 2)
    psi0 = 2 * math.atan(D / (4 * f))
    psi = np.linspace(0, psi0, 20001)[1:]
    th = np.radians(np.array(fp.th))
    Uco = np.interp(psi, th, np.abs(np.array(fp.co)) ** 2) / (2 * math.pi * fp.total)
    r = 2 * f * np.tan(psi / 2)
    integrand = np.sqrt(Uco * np.sin(psi) * r * f / np.cos(psi / 2) ** 2)
    eta_go = (2 * math.pi * np.trapezoid(integrand, psi)) ** 2 / (math.pi * (D / 2) ** 2)
    print("V6 prime-focus paraboloid D %.0f lambda, f/D %.2f, horn %g/%g/%g at the focus: PO-on-main eta %.5f, "
          "GO aperture integration %.5f -> %.4f dB" % (D / lam, f_over_D, *horn, eta_po, eta_go, db(eta_go / eta_po)))
    return eta_po, eta_go


def check_table84(quick=False):
    """V7: reproduce Table 8-4's own parameters: on-axis Cassegrain, f_eff/D = 1.0 (theta0 = 28.07 deg), 10 lambda
    sub, CP feed with 10 dB and 15 dB taper at theta0 (book: 0.58 and 0.45 dB)."""
    from reflector_design.beamdesign.geometries import cassegrain as cg
    lam = em.cfg.lam
    th0 = math.degrees(2 * math.atan(0.25))
    rows = []
    for taper, book in ((10.0, 0.58), (15.0, 0.45)):
        geo = cg.CassGeom.for_sub_diameter(3.0, 0.35, th0, 10 * lam)
        c = cass_case(3.0, args=(None, 0.0, th0, taper, 0.08, 0.35), h_sub=lam / 10, h_main=lam / 2,
                      models=("ff0",), geo=geo)
        r = c["res"][("ff0", 1)]
        rows.append((taper, db(c["go_eta"] / r["eta_co"]), db(c["go_frac"] / r["p_main"]), c["t84"]["loss_db"], book))
        print("V7 Table 8-4 benchmark (f_eff/D 1.0, sub 10 lambda, %2.0f dB CP feed, D 58 lambda): PO-GO gain %.3f dB, "
              "PO-GO power %.3f dB; Table 8-4 %.2f dB (losses.py %.3f)  (%.0f s)"
              % (taper, rows[-1][1], rows[-1][2], book, rows[-1][3], c["secs"]))
    return rows


def aperture_profile(scales=(1, 2, 3)):
    """V4b diagnostic: azimuthally averaged PO / GO aperture-field magnitude across the Phase 1 offset Gregorian
    aperture (ff0 feed) for the frequency-scaled geometry of V4. GO is the equivalent paraboloid (Mizugutch
    geometry: feed angle theta maps to r = 2 f_eq tan(theta/2)), amplitude sqrt(U_co(theta)) cos^2(theta/2).
    Shows where the PO-GO gain difference sits (the sub-edge Fresnel ripple) and how it narrows with size."""
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    em.set_frequency(FREQ)
    geo, _, _ = og.make(spec_(), 0.9, (32.0, 22.0, 0.08))
    print("V4b PO/GO aperture-field magnitude, azimuthal mean in bins of 0.05 r/R (normalised to r < 0.3):")
    for s in scales:
        em.set_frequency(FREQ * s)
        lam = em.cfg.lam
        fp = feed(32.0, 22.0, 0.08)
        sp, sn, sa = og_sub_mesh(geo, lam / 8)
        mp, mN = main_mesh(geo.f, geo.H, geo.D, lam / 2)
        _, Hi = PatternFeed(fp, np.array(geo.Fp), np.array(geo.feed_axis), 1, "ff0").fields(sp)
        _, H = radiate(mp, sp, J=(2 * np.cross(sn, Hi) * sa[:, None])[None])
        Jm = 2 * np.cross(mN, H[0])
        a = max((Jm[:, 0] - 1j * Jm[:, 1], Jm[:, 0] + 1j * Jm[:, 1]), key=lambda v: np.abs(v).sum())
        r = np.hypot(mp[:, 0] - geo.H, mp[:, 1]) / (geo.D / 2)
        t = 2 * np.arctan(r * math.tan(geo.theta_e / 2))
        ratio = np.abs(a) / mN[:, 2] / (np.sqrt(np.array([fp.co_pow(x) for x in t])) * np.cos(t / 2) ** 2)
        ratio /= np.median(ratio[r < 0.3])
        bins = [np.mean(ratio[(r >= lo) & (r < lo + 0.05)]) for lo in np.arange(0, 1, 0.05)]
        print("   s = %d (sub %4.1f lambda): %s" % (s, geo.Ds_major / lam, " ".join("%.3f" % b for b in bins)))
    em.set_frequency(FREQ)


def run_checks(quick=False):
    em.set_frequency(FREQ)
    lam = em.cfg.lam
    print("=" * 100 + "\nVALIDATION CHECKS")
    check_dipole()
    fp = feed(32.0, 22.0, 0.08)
    check_horn_far_field(fp)
    check_plate(fp, 3.0, 4.8, models=("ff0",))
    if not quick:
        check_plate(fp, 6.0, 9.6, models=("ff0",), near=False)
        check_plate(fp, 12.0, 19.2, models=("ff0",), h=lam / 8, near=False)
    # V3 mesh convergence and V4 GO limit, on the Phase 1 offset Gregorian
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    built = og.make(spec_(), 0.9, (32.0, 22.0, 0.08))
    print("V3 mesh convergence (Phase 1 offset Gregorian, ff0, LHCP+RHCP):")
    for hs, hm in ((8, 2.0), (12, 2.5), (16, 2.5), (12, 4.0)):
        c = og_case((32.0, 22.0, 0.08), h_sub=lam / hs, h_main=lam / hm, models=("ff0",), geo_fp=built)
        r = c["res"][("ff0", 1)]
        print("   sub lambda/%-3d main lambda/%.1f: P_sub %.6f P_main %.6f eta %.6f  (%d x %d pts, %.1f s)"
              % (hs, hm, r["p_sub"], r["p_main"], r["eta_co"], c["n_sub"], c["n_main"], c["secs"]))
    print("   GO cone fraction %.5f (P_sub must equal it for the pattern feed)" % c["go_frac"])
    if quick:
        return
    check_prime_focus()
    check_table84()
    print("V4 GO limit: same physical Phase 1 offset Gregorian at f x s (sub 6 s lambda), same angular horn pattern:")
    geo = built[0]
    for s in (1, 2, 3, 4):
        em.set_frequency(FREQ * s)
        fps = feed(32.0, 22.0, 0.08)
        c = og_case((32.0, 22.0, 0.08), h_sub=em.cfg.lam / (10 if s < 3 else 8), h_main=em.cfg.lam / 2,
                    models=("ff0",), senses=(1,), geo_fp=(geo, fps, built[2]), cone=False)
        r = c["res"][("ff0", 1)]
        print("   s = %d: sub %.1f lambda  PO/GO power %.3f dB, gain %.3f dB (= phase %.3f + amplitude %.3f), "
              "Table 8-4 %.3f dB  (%.0f s)"
              % (s, c["ds_lam"], db(c["go_frac"] / r["p_main"]), db(c["go_eta"] / r["eta_co"]), db(r["eta_amp"] / r["eta_co"]),
                 db(c["go_eta"] / r["eta_amp"]), c["t84"]["loss_db"], c["secs"]))
    em.set_frequency(FREQ)
    aperture_profile()


def run_cases():
    em.set_frequency(FREQ)
    print("=" * 100 + "\nDESIGN CASES  (P_ = power per W radiated by the feed; PO-GO pow = 10log(GO cone / P_main);"
          "\n spill = power lost between sub and main dish in PO = 10log(P_sub/P_main); PO-GO gain = 10log(eta_GO/eta_PO))")
    cases = [og_case((32.0, 22.0, 0.08)), og_case((32.0, 18.0, 0.12)), cass_case(2.0), cass_case(5.0, h_sub=em.cfg.lam / 10,
                                                                                                    h_main=em.cfg.lam / 2)]
    for c in cases:
        report_case(c)
    print("\nSUMMARY (ff0 = the GO code's own feed model; nf = near-field horn aperture)")
    print("(nf* = nf with its power normalised to the forward hemisphere, as the code's FeedPattern.total is)")
    print("| Case | Sub (lambda) | GO fraction | PO fraction ff0 | PO-GO power (dB) | PO-GO gain ff0 (dB) | PO-GO gain nf* (dB) "
          "| Table 8-4 (dB) |")
    for c in cases:
        r, n = c["res"][("ff0", 1)], c["res"].get(("nf", 1))
        print("| %s | %.2f | %.4f | %.4f | %.3f | %.3f | %s | %.3f |"
              % (c["name"], c["ds_lam"], c["go_frac"], r["p_main"], db(c["go_frac"] / r["p_main"]), db(c["go_eta"] / r["eta_co"]),
                 "%.3f" % db(c["go_eta"] * c["nf_fwd"] / n["eta_co"]) if n else "-", c["t84"]["loss_db"]))
    return cases


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--checks", action="store_true")
    ap.add_argument("--cases", action="store_true")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    if a.checks or not a.cases:
        run_checks(a.quick)
    if a.cases or not a.checks:
        run_cases()
    print("\ntotal %.0f s" % (time.time() - t0))
