"""Independent exact GO trace of the offset Gregorian with a physically translated
subreflector, plus Fresnel and exact Rayleigh-Sommerfeld near-field propagation.

Built only from geometry numbers taken out of beamdesign (F, Fp, a, foci, rim cone,
paraboloid f, H, D) and the horn power pattern. No beamdesign field code is reused.
"""
import sys, math
import numpy as np
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.geometries import offset_gregorian as og

em.set_frequency(5.79e9)
k, lam = em.cfg.k, em.cfg.lam


def build(D=0.85):
    spec = Spec(power_w=200, freq_hz=5.79e9, distances_m=[5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25],
                antenna="offset_gregorian").validate()
    geo, fp, info = og.make(spec, D)
    return spec, geo, fp, info


class Exact:
    def __init__(self, geo, fp):
        self.g, self.fp = geo, fp
        self.F = np.array(geo.F); self.Fp = np.array(geo.Fp)
        self.a = geo.a; self.f = geo.f; self.H = geo.H; self.D = geo.D; self.zap = geo.z_ap
        self.u0 = np.array(geo.u0); self.psie = geo.psie
        self.ax = np.array(geo.feed_axis)
        p1 = np.cross(self.ax, [0.0, 1.0, 0.0]); p1 /= np.linalg.norm(p1)
        self.p1, self.p2 = p1, np.cross(self.ax, p1)
        th = np.radians(np.array(fp.th)); pw = np.array([abs(c) ** 2 for c in fp.co]) / fp.total
        self._th, self._pw = th, pw

    def U(self, th):          # feed co-pol power per steradian, per watt
        return np.interp(th, self._th, self._pw, right=0.0) / (2 * np.pi)

    def dirs(self, th, ph):
        return (np.cos(th)[..., None] * self.ax + (np.sin(th) * np.cos(ph))[..., None] * self.p1
                + (np.sin(th) * np.sin(ph))[..., None] * self.p2)

    def trace(self, th, ph, T, feed_shift=np.zeros(3)):
        """Feed at Fp+feed_shift radiating along (th, ph) about the feed axis; sub moved by T."""
        T = np.asarray(T, float)
        F1, F2 = self.F + T, self.Fp + T
        S0 = self.Fp + feed_shift
        d = self.dirs(th, ph)
        # ray / translated ellipsoid: |X-F1|+|X-F2| = 2a, X = S0 + t d (bisection, vectorised)
        lo = np.full(th.shape, 1e-5); hi = np.full(th.shape, 3.0)
        for _ in range(64):
            mid = 0.5 * (lo + hi)
            X = S0 + mid[..., None] * d
            gval = np.linalg.norm(X - F1, axis=-1) + np.linalg.norm(X - F2, axis=-1) - 2 * self.a
            neg = gval < 0
            lo = np.where(neg, mid, lo); hi = np.where(neg, hi, mid)
        t1 = 0.5 * (lo + hi)
        X = S0 + t1[..., None] * d
        e1 = X - F1; e1 /= np.linalg.norm(e1, axis=-1)[..., None]
        e2 = X - F2; e2 /= np.linalg.norm(e2, axis=-1)[..., None]
        on_sub = np.arccos(np.clip(e1 @ (-self.u0), -1, 1)) <= self.psie      # physical sub rim (moves with sub)
        n = e1 + e2; n /= np.linalg.norm(n, axis=-1)[..., None]
        r = d - 2 * np.sum(d * n, -1)[..., None] * n
        # ray / paraboloid x^2+y^2 = 4 f z: A s^2 + B s + C = 0
        A = r[..., 0] ** 2 + r[..., 1] ** 2
        B = 2 * (X[..., 0] * r[..., 0] + X[..., 1] * r[..., 1]) - 4 * self.f * r[..., 2]
        C = X[..., 0] ** 2 + X[..., 1] ** 2 - 4 * self.f * X[..., 2]
        disc = np.sqrt(np.maximum(B * B - 4 * A * C, 0))
        s_a = (-B - disc) / (2 * A); s_b = (-B + disc) / (2 * A)
        s = np.where(s_a > 1e-6, s_a, s_b)
        P = X + s[..., None] * r
        on_main = (P[..., 0] - self.H) ** 2 + P[..., 1] ** 2 <= (self.D / 2) ** 2
        nm = np.stack([-P[..., 0] / (2 * self.f), -P[..., 1] / (2 * self.f), np.ones(th.shape)], -1)
        nm /= np.linalg.norm(nm, axis=-1)[..., None]
        r2 = r - 2 * np.sum(r * nm, -1)[..., None] * nm
        s2 = (self.zap - P[..., 2]) / r2[..., 2]
        Q = P + s2[..., None] * r2
        L = t1 + s + s2
        return Q, L, on_sub & on_main & (disc > 0), dict(X=X, P=P, r2=r2)

    def aperture_rays(self, T, nth=220, nph=240, thmax=math.radians(48), feed_shift=np.zeros(3)):
        """Ray samples on the aperture plane: (Qx, Qy, weight = A*dA*e^{-jkL}) with ray-tube amplitude."""
        dth, dph = thmax / nth, 2 * np.pi / nph
        th = (np.arange(nth) + 0.5) * dth; ph = np.arange(nph) * dph
        TH, PH = np.meshgrid(th, ph, indexing="ij")
        Q, L, ok, _ = self.trace(TH, PH, T, feed_shift)
        eps = 1e-5
        Qt, _, _, _ = self.trace(TH + eps, PH, T, feed_shift)
        Qp, _, _, _ = self.trace(TH, PH + eps, T, feed_shift)
        J = np.abs((Qt[..., 0] - Q[..., 0]) * (Qp[..., 1] - Q[..., 1]) - (Qt[..., 1] - Q[..., 1]) * (Qp[..., 0] - Q[..., 0])) / eps ** 2
        # A dA = sqrt(U sin(th) J) dth dph  (power in ray tube conserved; dA = J dth dph)
        w = np.sqrt(self.U(TH) * np.sin(TH) * J) * dth * dph * np.exp(-1j * k * L)
        w = np.where(ok, w, 0)
        return Q[..., 0][ok], Q[..., 1][ok], w[ok], L[ok], TH[ok], PH[ok]


def fresnel(qx, qy, w, R, X, Y):
    """Fresnel kernel, same convention as beamdesign.fresnel_map: |k/(2 pi R) sum w e^{-jk rho^2/2R}|^2."""
    out = np.zeros((len(X), len(Y)))
    for i, x in enumerate(X):
        ph = np.exp(-1j * k * ((x - qx[None, :]) ** 2 + (np.asarray(Y)[:, None] - qy[None, :]) ** 2) / (2 * R))
        out[i] = np.abs(k / (2 * np.pi * R) * ph @ w) ** 2
    return out


def rayleigh_sommerfeld(qx, qy, w, R, X, Y, zap=0.0):
    """Exact first RS integral for a planar aperture field: E = (jk/2pi) int A e^{-jkr}/r cos(chi) (1 + 1/(jkr)) dA."""
    out = np.zeros((len(X), len(Y)))
    Y = np.asarray(Y)
    for i, x in enumerate(X):
        dx = x - qx[None, :]; dy = Y[:, None] - qy[None, :]
        r = np.sqrt(dx * dx + dy * dy + R * R)
        ker = np.exp(-1j * k * r) / r * (R / r) * (1 + 1 / (1j * k * r))
        out[i] = np.abs(k / (2 * np.pi) * ker @ w) ** 2
    return out
