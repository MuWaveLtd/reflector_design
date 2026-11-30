"""T2e: one scoring contract for every reflector type (report/archive/REFACTOR_PLAN.md §7, report/REFACTOR_CHANGES.md).

core.AxisymField now scores like core.PlanarField: the density at the exact beam-plane radius of every rectenna cell
(nearfield.density_profile, the radial Hankel form of the Fresnel integral) and at the planar guard points, into one
Rectenna.eval_values call. Before T2e it interpolated a profile sampled on Rectenna.rhos. These tests check the new
values against independent references, never against the code's own earlier output:

  identity     on-axis density of a uniform circular aperture against the closed form of the Fresnel integral
  far field    every cell against Balanis Eq. (12-60), the uniform circular aperture's Airy pattern
  cross-solver values and guard against the 2-D Fresnel sum (nearfield.fresnel_map, a separate code path) of the same
               aperture sampled on a grid
  null         the cached unique-radius evaluation equals a cell-by-cell evaluation; a zero field gives zero density
"""
import math
import unittest
from types import SimpleNamespace

import numpy as np
from scipy.special import j1

from reflector_design.beamdesign import em
from reflector_design.beamdesign.nearfield import Rectenna, density_profile
from reflector_design.beamdesign import core

FREQ = 5.8e9


def uniform_rays(a, n=2000):
    """Uniform circular aperture of radius a carrying 1 W: |A|^2 pi a^2 = 1, rays (r, A r dr) (midpoint rule)."""
    dr = a / n
    A0 = 1 / math.sqrt(math.pi * a * a)
    return [((i + 0.5) * dr, A0 * (i + 0.5) * dr * dr) for i in range(n)]


def free_space(R):
    """A square-to-the-beam, free-space case as core needs it (R, no ground reflection, not slant)."""
    return SimpleNamespace(R=R, mp=None, slant=False, factor=1.0)


class UniformAperture(unittest.TestCase):
    def setUp(self):
        em.set_frequency(FREQ)

    def test_on_axis_closed_form(self):
        """Identity. The Fresnel integral (Milligan Eq. 2-21) of a uniform circular aperture on axis integrates in
        closed form: int_0^a exp(-j k r^2 / 2R) r dr = (R / jk)(1 - exp(-j k a^2 / 2R)), so with |A|^2 = P / (pi a^2)
            S(0) = (k/R)^2 |A|^2 |R / jk|^2 |1 - exp(-j k a^2 / 2R)|^2 = 4 P / (pi a^2) sin^2(k a^2 / 4R).
        Its maximum 4 P / A is the near-field limit of FCC OET Bulletin 65 Sec. 2 (16 P / pi D^2). The rectenna has
        21 x 21 cells, so its centre cell sits on the axis; R covers the last maximum (k a^2 / 4R = pi / 2) and
        ranges either side."""
        a, lam = 0.5, em.cfg.lam
        rect = Rectenna(side=1.0, ncell=21)
        i0 = min(range(len(rect.cells)), key=lambda i: rect.cell_r[i])
        self.assertLess(rect.cell_r[i0], 1e-12)
        f = core.AxisymField(uniform_rays(a), rect)
        for R in (a * a / lam * q for q in (0.6, 1.0, 1.7, 4.0)):
            got = f.values(free_space(R))[i0]
            ana = 4 / (math.pi * a * a) * math.sin(em.cfg.k * a * a / (4 * R)) ** 2
            self.assertAlmostEqual(got / ana, 1.0, delta=1e-3, msg="R = %.2f m" % R)

    def test_far_field_airy(self):
        """Far field (R = 20 x 2 D^2 / lambda): every cell against Balanis Eq. (12-60),
            D(theta) = (2 pi a / lambda)^2 [2 J1(k a sin theta) / (k a sin theta)]^2,  S = P D(theta) / (4 pi R^2),
        with sin theta = rho / R (the Fresnel kernel's paraxial angle; theta < 5 deg here). The 80 m rectenna reaches
        past the first null (k a sin theta = 3.83). J1 from scipy, independent of the package's Bessel code."""
        a, lam, k = 0.5, em.cfg.lam, em.cfg.k
        R = 20 * 2 * (2 * a) ** 2 / lam
        rect = Rectenna(side=80.0, ncell=41)
        got = np.array(core.AxisymField(uniform_rays(a), rect).values(free_space(R)))
        v = k * a * np.array(rect.cell_r) / R
        airy = np.where(v > 1e-12, 2 * j1(v) / np.where(v > 1e-12, v, 1.0), 1.0) ** 2
        ana = (2 * math.pi * a / lam) ** 2 * airy / (4 * math.pi * R * R)
        self.assertGreater(v.max(), 3.83)
        self.assertLess(np.max(np.abs(got - ana)) / ana.max(), 2e-4)          # measured 3.2e-5

    def test_against_2d_fresnel_sum(self):
        """Cross-solver: the same 1 W uniform aperture sampled on a 2-D grid (h = a / 120) and evaluated by
        PlanarField (nearfield.fresnel_map, the offset types' solver) gives the same cell values and the same guard
        maximum (min_power objective, target set) as the radial AxisymField, in the radiating near field
        (R = 5 m, 2 D^2 / lambda = 39 m). Measured: cells within 2.2e-4 of the peak, guard ratio 1.0010 (the
        grid's staircase rim)."""
        a, R = 0.5, 5.0
        rect = Rectenna(side=1.0, target=0.8)
        n = 120
        h = a / n
        xs = [(i + 0.5) * h - a for i in range(2 * n)]
        A0 = 1 / math.sqrt(math.pi * a * a)
        A = np.array([[A0 if x * x + y * y <= a * a else 0.0 for y in xs] for x in xs], dtype=complex)
        A *= 1 / math.sqrt(float(np.sum(np.abs(A) ** 2)) * h * h)        # exactly 1 W on the grid too
        planar = core.PlanarField((xs, xs, A, h), 0.0, 0.0, rect=rect, D=2 * a)
        radial = core.AxisymField(uniform_rays(a), rect, D=2 * a)
        case = free_space(R)
        p, r = np.array(planar.values(case)), np.array(radial.values(case))
        self.assertLess(np.max(np.abs(p - r)) / r.max(), 1e-3)
        gp, gr = planar.guard(case), radial.guard(case)
        self.assertAlmostEqual(gr / gp, 1.0, delta=3e-3)
        # and no guard without a target, as for the planar field
        self.assertIsNone(core.AxisymField(uniform_rays(a), Rectenna(side=1.0)).guard(case))


class NullTests(unittest.TestCase):
    def setUp(self):
        em.set_frequency(FREQ)

    def test_unique_radius_cache_is_cell_by_cell(self):
        """The cache evaluates each distinct radius once (rounded to 1 nm) and maps it back to the cells; the result
        equals density_profile at every cell's own radius, for a square-to-beam and a tilted (slant, panel) case."""
        from reflector_design.beamdesign.spec import Spec
        rays = uniform_rays(0.5, 600)
        rect = Rectenna(side=1.0)
        case = free_space(7.0)
        got, ref = np.array(core.AxisymField(rays, rect).values(case)), np.array(density_profile(rays, 7.0, rect.cell_r))
        self.assertLess(np.max(np.abs(got - ref)) / ref.max(), 1e-8)
        spec = Spec(power_w=1.0, distances_m=[15000.0], freq_hz=FREQ, antenna="cassegrain", geometry="slant",
                    rectenna_shape="panels",
                    slant_ranges_m=[15000.0], slant_angles_deg=[25.0], rectenna_headings_deg=[30.0]).validate()
        prect, sc = Rectenna.from_spec(spec), spec.cases()[0]
        self.assertTrue(sc.slant)
        from reflector_design.beamdesign.geometries.common import case_radii
        got = np.array(core.AxisymField(rays, prect).values(sc))
        ref = np.array(density_profile(rays, sc.R, case_radii(prect, sc)))
        self.assertLess(np.max(np.abs(got - ref)) / ref.max(), 1e-8)

    def test_zero_field(self):
        rect = Rectenna(side=1.0, target=0.8)
        f = core.AxisymField([(r, 0j) for r, _ in uniform_rays(0.5, 200)], rect)
        self.assertEqual(max(f.values(free_space(5.0))), 0.0)
        self.assertEqual(f.guard(free_space(5.0)), 0.0)
