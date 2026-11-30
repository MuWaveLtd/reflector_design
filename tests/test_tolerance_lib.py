"""beamdesign/tolerance.py and core.AxisymField.to_grid (refactor task T5, report/archive/REFACTOR_PLAN.md §3 and §4).

Every check is against an independent value, never against the module's own earlier output:
  * Ruze: the mean on-axis gain loss of random Gaussian-correlated surfaces on a uniform circular aperture against
    Milligan, Modern Antenna Design 2nd ed., Sec. 8-7, Eq. (8-21) exp(-(4 pi eps / lambda)^2), within the Monte Carlo
    standard error plus the higher-order correlation terms of Eq. (8-19) (see the test for why n = 1 is absent).
  * zero perturbation: a zero path map, a zero pointing shift and a Monte Carlo of unperturbed draws give the
    unperturbed densities exactly.
  * pointing: a linear aperture path theta x moves the Fresnel beam by exactly R theta (completing the square in the
    Fresnel kernel exp(-jk (X - x)^2 / 2R)), so with_path(theta x) must equal shifted(-R theta, 0).
  * best-fit removal: the fit is a weighted projection, so piston/tilt/defocus added to a map leave the residual
    unchanged, and the residual is |A|-orthogonal to those shapes.
  * grid vs radial (REFACTOR_PLAN §3 gate) on the 35 m Cassegrain (designs/compare35_newphysics/cassegrain): the
    rasterised field against the radial Hankel evaluation of the same rays, rms density difference <= 0.5 %, least
    power within 1 %, in-band within +-1 cell, at every operating case; plus a null test (the same rays with the central
    blockage filled in must FAIL the rms gate, so the gate can see a blockage-sized error).
"""
import math, os, unittest
from types import SimpleNamespace

import numpy as np

from reflector_design.beamdesign import core, em, search
from reflector_design.tests.helpers import ROOT
from reflector_design.beamdesign import tolerance as TL

CASS = "designs/compare35_newphysics/cassegrain"


def rel_rms(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.sqrt(np.mean((a - b) ** 2) / np.mean(b ** 2)))


@unittest.skipUnless(os.path.isdir(os.path.join(ROOT, CASS)), "35 m Cassegrain design not present")
class Tolerance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # the saved design re-built through its core adapter (geometries/cassegrain.adapter): s = (dz_sub,)
        cls.des = TL.Design(os.path.join(ROOT, CASS))
        cls.spec, cls.rect, cls.cases, cls.rows = cls.des.spec, cls.des.rect, cls.des.cases, cls.des.rows
        cls.lossf = cls.des.ad.lossf
        cls.case = cls.cases[0]
        cls.af = cls.radial(cls.rows[0])
        cls.g = cls.af.to_grid(TL.GRID_N)

    @classmethod
    def radial(cls, row):
        """AxisymField (radial rays) of the saved setting of an operating row."""
        af = cls.des.ad.field(cls.des.setting(row))
        af.rect = cls.rect
        return af

    # --- Ruze ----------------------------------------------------------------------------------------------
    def test_ruze_random_surface_gain_loss(self):
        """Uniform circular aperture D = 10 m, correlation c = D/20, delta^2 = 0.25: the mean of
        |sum A exp(-jk 2 eps)|^2 / |sum A|^2 over 300 surfaces against Milligan Eq. (8-21) exp(-delta^2).

        Eq. (8-19) adds exp(-d2) (2c/D)^2 sum_n d2^n / (n n!) for the correlation (eta = 1, uniform). Its n = 1 term
        is the boresight power of the error pattern's aperture mean, (2c/D)^2 d2 = <|sum A phi|^2> / |sum A|^2 for
        the correlation exp(-r^2/c^2); random_surface removes the mean of every map (zero piston), so that term is
        absent and the result must equal exp(-d2) within the statistical error plus the n >= 2 terms (1.3e-4 here).
        The full Eq. (8-19) with n = 1 (+2.0e-3) must NOT fit: the test can tell the two apart."""
        k = em.cfg.k
        Dap, c, d2, N = 10.0, 0.5, 0.25, 300
        sigma = math.sqrt(d2) / (2 * k)                    # delta = 2 k eps (to and from the surface)
        h = Dap / 100
        xs = (np.arange(140) - 69.5) * h                  # 1.4 D wide: the FFT filter is periodic
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        on = np.hypot(X, Y) <= Dap / 2
        f = core.PlanarField((xs, xs, on.astype(complex), h), 0.0)
        g0 = abs(f.integral()) ** 2
        rng = np.random.default_rng(7)
        r = np.array([abs(f.with_path(2 * TL.random_surface(rng, X, on, sigma, c, h)).integral()) ** 2 / g0
                      for _ in range(N)])
        se = r.std(ddof=1) / math.sqrt(N)
        corr = math.exp(-d2) * (2 * c / Dap) ** 2
        higher = corr * sum(d2 ** n / (n * math.factorial(n)) for n in range(2, 30))
        self.assertLess(abs(r.mean() - math.exp(-d2)), 3 * se + higher, (r.mean(), math.exp(-d2), se))
        self.assertGreater(abs(r.mean() - math.exp(-d2) - corr * d2 - higher), 3 * se)

    # --- zero perturbation ---------------------------------------------------------------------------------
    def test_zero_perturbation_is_exact(self):
        v0 = self.g.values(self.case)
        zero = np.zeros(np.shape(self.g.f[2]))
        self.assertEqual(self.g.with_path(zero).values(self.case), v0)
        self.assertEqual(self.g.shifted(0.0, 0.0).values(self.case), v0)
        X, Y = np.meshgrid(self.g.f[0], self.g.f[1], indexing="ij")
        self.assertTrue(np.all(TL.remove_best_fit(zero, X, Y, np.abs(self.g.f[2]), self.g.D) == 0.0))
        des = SimpleNamespace(densities=lambda fld, case: np.asarray(fld.values(case)))
        for v in TL.run(des, self.case, lambda rng: self.g, 3, 1):
            self.assertTrue(np.array_equal(v, np.asarray(v0)))

    # --- pointing ------------------------------------------------------------------------------------------
    def test_linear_phase_equals_pointing_shift(self):
        """Fresnel identity: path theta x moves the beam to +R theta, i.e. the rectenna sits at -R theta from it."""
        theta = 2e-5                                       # 0.31 m at 15.6 km, about 1/3 of the -3 dB spot radius
        X, _ = np.meshgrid(self.g.f[0], self.g.f[1], indexing="ij")
        a = np.asarray(self.g.with_path(theta * X).values(self.case))
        b = np.asarray(self.g.shifted(-self.case.R * theta, 0.0).values(self.case))
        self.assertLess(np.max(np.abs(a - b)) / np.max(b), 1e-9)
        self.assertGreater(rel_rms(a, self.g.values(self.case)), 1e-3)     # the shift is not a no-op

    # --- best-fit removal ----------------------------------------------------------------------------------
    def test_best_fit_removal_is_a_projection(self):
        X, Y = np.meshgrid(self.g.f[0], self.g.f[1], indexing="ij")
        w, D = np.abs(self.g.f[2]), self.g.D
        rng = np.random.default_rng(3)
        rough = TL.random_surface(rng, X, w > 0, 1e-3, 2.0, self.g.f[3])
        u, v = X / (D / 2), Y / (D / 2)
        low = 3e-3 + 2e-3 * u - 1e-3 * v + 4e-3 * (2 * (u * u + v * v) - 1)
        r1, r2 = TL.remove_best_fit(rough + low, X, Y, w, D), TL.remove_best_fit(rough, X, Y, w, D)
        self.assertLess(np.max(np.abs(r1 - r2)[w > 0]), 1e-12)
        for shape in (np.ones_like(u), u, v, 2 * (u * u + v * v) - 1):
            self.assertLess(abs(np.sum(w * r1 * shape)) / np.sum(w * np.abs(r1 * shape)), 1e-10)
        # a pure tilt is taken out completely: the beam returns to the unperturbed densities
        tilt = 2e-5 * X
        a = np.asarray(self.g.with_path(TL.remove_best_fit(tilt, X, Y, w, D, modes=("tilt",))).values(self.case))
        self.assertLess(rel_rms(a, self.g.values(self.case)), 1e-9)

    # --- grid vs radial gate -------------------------------------------------------------------------------
    def gate_numbers(self, af, case, n):
        """(rms density difference, least-power ratio - 1, in-band difference in cells) of af.to_grid(n) vs af."""
        vr = np.asarray(af.values(case)) * self.lossf * case.factor
        g = af.to_grid(n)
        vg = np.asarray(g.values(case)) * self.lossf * case.factor
        band = (self.spec.coverage_target_pct / 100, self.spec.s_lo, self.spec.s_hi)
        dp = search.least_power_w(vg, *band) / search.least_power_w(vr, *band) - 1
        # in-band as the designer scores it (Rectenna.eval_values at the power it chooses), radial at the exact radii
        er = core.Field.score(af, self.rect, self.spec, case, self.lossf)[1]
        eg = g.score(self.rect, self.spec, case, self.lossf)[1]
        cells = round((eg["f_band"] - er["f_band"]) * len(self.rect.cells))
        return rel_rms(vg, vr), dp, cells

    def test_grid_vs_radial_gate(self):
        for case, row in zip(self.cases, self.rows):
            af = self.radial(row)
            for n in (64, TL.GRID_N):                    # convergence: both well inside the gate (n=48..384 checked)
                rms, dp, cells = self.gate_numbers(af, case, n)
                with self.subTest(R=round(case.R), n=n):
                    self.assertLessEqual(rms, 0.005)
                    self.assertLessEqual(abs(dp), 0.01)
                    self.assertLessEqual(abs(cells), 1)
        # the cell integral equals the ring sum 2 pi sum(weight) (two discretisations of one integral)
        self.assertLess(abs(self.g.integral() / self.af.integral() - 1), 1e-3)
        # Design.field gives the same grid for an axisymmetric design (type-agnostic perturbation path)
        f = self.des.field(self.des.setting(self.rows[0]), self.case)
        self.assertEqual(f.values(self.case), self.g.values(self.case))

    def test_grid_gate_sees_the_blockage(self):
        """Null test: the same rays with the central blockage filled in (inner rings at the first ring's amplitude
        density) differ from the true field by more than the 0.5 % gate, so the gate resolves a blockage."""
        rays = self.af.rays
        (r0, w0), dr = rays[0], rays[1][0] - rays[0][0]
        filled = [(r0 - i * dr, w0 * (r0 - i * dr) / r0) for i in range(int(r0 / dr) - 1, 0, -1)] + list(rays)
        vg = core.AxisymField(filled, self.rect).to_grid(TL.GRID_N).values(self.case)
        self.assertGreater(rel_rms(vg, self.af.values(self.case)), 0.005)
