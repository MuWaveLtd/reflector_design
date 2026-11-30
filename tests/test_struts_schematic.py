"""Analytic checks of beamdesign/struts.py (Bessel kernels against scipy, closed-form strut blockage of a uniform
aperture) and beamdesign/schematic.py (profiles against their defining equations, reflection law of the drawn rays)."""
import math

import numpy as np
import pytest
from scipy import special

from reflector_design.beamdesign import struts
from reflector_design.beamdesign.geometries import offset as of
from reflector_design.beamdesign import em, schematic
from reflector_design.beamdesign.geometries import cassegrain as cg
from reflector_design.tests.helpers import phase1_spec


@pytest.mark.parametrize("x", [0.05, 1.0, 3.8317, 7.5, 12.0])
def test_bessel_kernels_against_scipy(x):
    J, Y = struts._bessel_sets(6, x)
    for n in range(7):
        assert J[n] == pytest.approx(special.jv(n, x), abs=1e-12)
        assert Y[n] == pytest.approx(special.yv(n, x), rel=1e-8, abs=1e-9)


def test_strut_blockage_of_a_uniform_aperture_is_its_area_fraction():
    """Optically large struts (IFR = 1) over a uniform aperture: field blocked = area fraction a, so the gain loss is
    -20 log10(1 - a), with a = n d (D/2 - r_in) / (pi (D/2)^2) (Eq. 8-73)."""
    em.set_frequency(5.8e9)
    D, r_in, n, d, nr = 10.0, 1.0, 3, 0.7, 4000
    dr = (D / 2) / nr
    rays = [((i + 0.5) * dr, (i + 0.5) * dr * dr) for i in range(nr)]          # A = 1: w = A r dr
    out = struts.strut_blockage(rays, D, r_in, n, d)
    a = n * d * (D / 2 - r_in) / (math.pi * (D / 2) ** 2)
    assert out["area_fraction"] == pytest.approx(a, rel=1e-12)
    assert out["ifr"] == 1.0
    assert out["loss_db"] == pytest.approx(-20 * math.log10(1 - a), abs=2e-3)


def test_no_struts_no_loss():
    assert struts.strut_blockage([(0.1, 1.0)], 1.0, 0.0, 0, 0.05)["loss_db"] == 0.0


def test_parabola_hit_from_the_focus():
    f = 0.7
    assert schematic._parab_hit((0.0, 0.0, f), (1.0, 0.0, 0.0), f) == pytest.approx(2 * f, rel=1e-12)   # z = f at x = 2f
    assert schematic._parab_hit((0.0, 0.0, f), (0.0, 0.0, -1.0), f) == pytest.approx(f, rel=1e-12)     # down: the vertex


def _pts(part):
    return np.asarray(part["pts"]) / 1e3                                    # mm -> m, columns (x, z)


def test_offset_schematic_rays_obey_the_reflection_law():
    spec = phase1_spec(distances_m=[25], antenna="offset").validate()
    geo, fp, info = of.make(spec, 0.8)
    sch = schematic.build("offset", geo, fp, info)
    dish = _pts(next(p for p in sch["parts"] if p["name"] == "offset reflector"))
    np.testing.assert_allclose(dish[:, 1], dish[:, 0] ** 2 / (4 * geo.f), atol=2e-5)    # z = x^2 / 4f (0.01 mm rounding)
    assert len(sch["rays"]) == 5
    for F, P, Q in (np.asarray(r) / 1e3 for r in sch["rays"]):
        d1 = (P - F) / np.linalg.norm(P - F)
        n = np.array([-P[0] / (2 * geo.f), 1.0])
        n /= np.linalg.norm(n)
        refl = d1 - 2 * (d1 @ n) * n
        np.testing.assert_allclose(refl, [0.0, 1.0], atol=1e-4)               # a ray from the focus leaves along the axis


def test_cassegrain_schematic_profiles_match_their_equations():
    spec = phase1_spec(distances_m=[25], antenna="cassegrain").validate()
    geo, fp, info = cg.make_vertex(spec, 1.0, 24, 8, 0.16)
    sch = schematic.build("cassegrain_vertex", geo, fp, info)
    main = np.vstack([_pts(p) for p in sch["parts"] if p["name"] == "main reflector"])
    np.testing.assert_allclose(main[:, 1], main[:, 0] ** 2 / (4 * geo.f), atol=2e-5)
    sub = _pts(next(p for p in sch["parts"] if p["name"] == "subreflector"))
    h = ((sub[:, 1] - geo.z_hc) / geo.a) ** 2 - (sub[:, 0] / geo.b) ** 2          # hyperbola: (z-zc)^2/a^2 - r^2/b^2 = 1
    np.testing.assert_allclose(h, 1.0, atol=1e-3)


def test_schematic_never_breaks_a_design():
    out = schematic.build("offset", object(), object(), {})
    assert out["parts"] == [] and out["note"].startswith("schematic unavailable")
