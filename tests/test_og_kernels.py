"""The compiled offset-dual ray trace and deposit (beamdesign/geometries/_og_kernels.py) and the cached Fresnel kernel
(nearfield._fresnel_kernel) are speed-ups only: they must give exactly the numbers of the numpy code they replace.

These are identity tests (bit for bit, not to a tolerance), on random sub moves, for both sub types (offset Gregorian:
ellipsoid; offset Cassegrain: hyperboloid), a tilted sub (6-number move), a sub surface error (sub_path) and a
main-dish surface map (main_map)."""
import math
import random
import unittest

import numpy as np

from reflector_design.beamdesign import nearfield
from reflector_design.beamdesign.geometries import _og_kernels as K
from reflector_design.beamdesign.geometries import offset_cassegrain as oc
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.surface_map import SurfaceMap
from reflector_design.beamdesign import Spec, em


def _geometries():
    em.set_frequency(5.8e9)
    out = []
    for mod, ant in ((og, "offset_gregorian"), (oc, "offset_cassegrain")):
        spec = Spec(power_w=1e9, freq_hz=5.8e9, distances_m=[160], antenna=ant).validate()
        geo, fp, info = mod.make(spec, 5.0, (18.0, 14.0, 0.12))
        out.append(geo)
    return out


def _both(fn):
    """fn() with the compiled kernels, then with numpy."""
    saved = K.HAVE_NUMBA
    try:
        K.HAVE_NUMBA = True
        a = fn()
        K.HAVE_NUMBA = False
        b = fn()
    finally:
        K.HAVE_NUMBA = saved
    return a, b


def _same(a, b):
    return all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(a, b))


@unittest.skipUnless(K.HAVE_NUMBA, "numba not installed (or BEAMDESIGN_NO_NUMBA=1)")
class CompiledTrace(unittest.TestCase):
    def setUp(self):
        self.geos = _geometries()
        self.moves = [(0.0, 0.0, 0.0)]
        rnd = random.Random(7)
        for _ in range(4):
            self.moves.append(tuple(rnd.uniform(-0.03, 0.03) for _ in range(3)))
        self.moves.append((0.01, 0.0, 0.02, -0.01, 0.0, 0.03))          # tilted sub: each focus moves on its own

    def test_ray_arrays_identical(self):
        for geo in self.geos:
            for T in self.moves:
                for nmesh in (61, 101):
                    with self.subTest(sigma=geo.sigma, T=T, nmesh=nmesh):
                        (ra, wa), (rb, wb) = _both(lambda: geo._ray_arrays(T, nmesh))
                        self.assertEqual(wa, wb)
                        self.assertGreater(len(ra[0]), 100)
                        self.assertTrue(_same(ra, rb))

    def test_aperture_field_identical(self):
        for geo in self.geos:
            for T in self.moves:
                with self.subTest(sigma=geo.sigma, T=T):
                    a, b = _both(lambda: geo.aperture_field(T))
                    self.assertTrue(_same(a, b))

    def test_surface_errors_identical(self):
        sub_path = lambda X, c: 1e-3 * np.sin(5 * X[..., 0]) * c            # any smooth sub error
        for geo in self.geos:
            geo.main_map = SurfaceMap(geo.D, geo.H, geo.f, zernike={"coma x": 1.0})
            try:
                for T in self.moves[:2]:
                    with self.subTest(sigma=geo.sigma, T=T):
                        a, b = _both(lambda: geo.aperture_field(T, sub_path=sub_path))
                        self.assertTrue(_same(a, b))
            finally:
                geo.main_map = None


class FresnelKernelCache(unittest.TestCase):
    def test_cached_columns_equal_direct(self):
        em.set_frequency(5.8e9)
        k, R = em.cfg.k, 18000.0
        rnd = np.random.default_rng(3)
        P = np.sort(rnd.uniform(-1.0, 1.0, 40))
        grid = -17.5 + (np.arange(120) + 0.5) * 0.36
        for i0, i1 in ((0, 120), (3, 117), (5, 110), (0, 60)):          # trimmed grids share their columns
            xs = grid[i0:i1]
            direct = np.exp(-1j * k * (P[:, None] - xs[None, :]) ** 2 / (2 * R))
            self.assertTrue(np.array_equal(nearfield._fresnel_kernel(P, xs, k, R), direct))

    def test_fresnel_map_unchanged(self):
        """fresnel_map = the separable sum written out (independent double loop)."""
        em.set_frequency(5.8e9)
        k, R, h = em.cfg.k, 500.0, 0.05
        xs, ys = np.arange(6) * h, np.arange(5) * h
        A = np.exp(1j * np.add.outer(np.arange(6), 2 * np.arange(5)))
        X, Y = [0.1, 0.3], [-0.2, 0.0, 0.2]
        got = nearfield.fresnel_map(xs, ys, A, h, R, X, Y)
        for a, x in enumerate(X):
            for b, y in enumerate(Y):
                E = sum(A[i, j] * np.exp(-1j * k * ((x - xs[i]) ** 2 + (y - ys[j]) ** 2) / (2 * R))
                        for i in range(6) for j in range(5)) * k / (2 * math.pi * R) * h * h
                self.assertAlmostEqual(got[a][b], abs(E) ** 2, delta=1e-12 * abs(E) ** 2)


if __name__ == "__main__":
    unittest.main()
