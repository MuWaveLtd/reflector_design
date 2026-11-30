"""The GUI's 3-D view (beamdesign/view3d.py): surfaces against their defining equations, GO rays against the
Cassegrain focal property, the beam outline against an analytic Gaussian, and the beam model against the saved design
(same aperture field and Fresnel solver, so the beam comparison is a consistency check of the 3-D sampling, not physics
validation)."""
import json
import math
import os

import numpy as np
import pytest

from reflector_design.beamdesign import view3d
from reflector_design.tests.helpers import api_server

NAMES = ("offset", "offset_cassegrain", "cassegrain")


@pytest.fixture(scope="module")
def f(saved_designs):
    return {a: saved_designs[a] for a in NAMES}


def _mm(x):
    return x["mm"] / 1e3


def _d(folder):
    with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
        return json.load(fh)


def _el(sc, role):
    e = next(e for e in sc["elements"] if e["role"] == role)
    return np.stack([np.asarray(e[k]) for k in "xyz"], -1).reshape(-1, 3)


@pytest.mark.parametrize("a,fkey", [("offset", "focal_length"), ("offset_cassegrain", "main_focal_length")])
def test_offset_main_is_the_paraboloid_section(f, a, fkey):
    d = _d(f[a])
    g = d["geometry"]
    foc, H, D = _mm(g[fkey]), _mm(g["centre_offset"]), d["dish_diameter_m"]
    P = _el(view3d.scene(f[a]), "main")
    np.testing.assert_allclose(P[:, 2], (P[:, 0] ** 2 + P[:, 1] ** 2) / (4 * foc), atol=1e-4)   # z = r^2 / 4f
    rr = np.hypot(P[:, 0] - H, P[:, 1])
    assert rr.max() <= D / 2 + 1e-4                                                             # inside the rim circle
    assert rr.max() > D / 2 - 1e-3


def test_hyperboloid_sub_and_rays(f):
    sc = view3d.scene(f["offset_cassegrain"])
    pts = {p["label"].split()[0]: np.asarray(p["xyz"]) for p in sc["points"]}
    F, Fp = pts["F"], pts["F′"]
    S = _el(sc, "sub")
    diff = np.linalg.norm(S - F, axis=1) - np.linalg.norm(S - Fp, axis=1)                    # | |XF| - |XF'| | = 2a
    assert np.ptp(np.abs(diff)) < 5e-4                                                       # coordinates rounded to 0.1 mm
    assert len(sc["rays"]) > 10
    for r in sc["rays"]:
        Fr, Xs, Pm, top = (np.asarray(p) for p in r)
        np.testing.assert_allclose(Fr, Fp, atol=1e-4)
        u = (Pm - Xs) / np.linalg.norm(Pm - Xs)                                                  # reflected ray comes
        off = (F - Xs) - ((F - Xs) @ u) * u                                                      # from the main focus
        assert np.linalg.norm(off) < 2e-3
        assert top[0] == pytest.approx(Pm[0], abs=1e-6) and top[1] == pytest.approx(Pm[1], abs=1e-6)


def test_axisymmetric_revolved_from_schematic(f):
    sc = view3d.scene(f["cassegrain"])
    assert sorted(e["role"] for e in sc["elements"]) == ["feed", "main", "sub"]
    P = _el(sc, "main")
    assert np.hypot(P[:, 0], P[:, 1]).max() == pytest.approx(0.5, abs=1e-3)                  # D = 1 m


def test_outline_of_a_gaussian():
    w, X = 2.0, np.linspace(-5, 5, 201)
    GX, GY = np.meshgrid(X, X, indexing="ij")
    m = np.exp(-2 * (GX ** 2 + GY ** 2) / w ** 2)
    for L in (-3.0, -10.0):
        r = view3d._outline(m, X, X, (0.0, 0.0), 10 ** (L / 10))
        exact = w * math.sqrt(-math.log(10 ** (L / 10)) / 2)                                     # exp(-2r^2/w^2) = level
        np.testing.assert_allclose(r, exact, atol=X[1] - X[0])



def test_envelope_radii_of_analytic_beams():
    """Power-share radii (the Dish & site envelope) against closed forms: a uniform disk of radius a holds the share f
    inside a sqrt(f); a Gaussian exp(-2 r^2 / w^2) holds f inside w sqrt(-ln(1 - f) / 2). An elliptical Gaussian
    (w_x = 2 w_y) gives the same per-azimuth radii scaled by the ellipse."""
    x = np.linspace(-30, 30, 601)
    GX, GY = np.meshgrid(x, x, indexing="ij")
    dA = (x[1] - x[0]) ** 2
    disk = (np.hypot(GX - 1.5, GY) <= 20.0).astype(float)
    c, rr, frac = view3d._env_radii(GX, GY, disk, disk.sum() * dA)
    assert c == pytest.approx([1.5, 0.0], abs=0.05)
    for key, f in view3d.ENV_FRACS:
        assert np.mean(rr[key]) == pytest.approx(20.0 * math.sqrt(f), rel=0.01)
    wx, wy = 8.0, 4.0
    g = np.exp(-2 * (GX ** 2 / wx ** 2 + GY ** 2 / wy ** 2))
    c, rr, frac = view3d._env_radii(GX, GY, g, g.sum() * dA)
    ph = np.linspace(0, 2 * math.pi, view3d.ENV_AZ, endpoint=False)
    for key, f in view3d.ENV_FRACS:
        s = math.sqrt(-math.log(1 - f) / 2)
        want = s / np.hypot(np.cos(ph) / wx, np.sin(ph) / wy)      # the ellipse x^2/(s wx)^2 + y^2/(s wy)^2 = 1
        assert np.asarray(rr[key]) == pytest.approx(want, rel=0.02)

@pytest.mark.parametrize("a", NAMES)
def test_beam_matches_the_saved_design(f, a):
    row = _d(f[a])["operating"][0]
    b = view3d.beam(f[a], 0)
    pl = next(p for p in b["planes"] if abs(p["z"] - b["R"]) < 1e-3)
    assert pl["peak"] == pytest.approx(row["beam"]["s_peak_W_m2"], abs=0.01 * row["beam"]["s_peak_W_m2"])
    n = len(pl["r3"])
    assert pl["r3"][0] + pl["r3"][n // 2] == pytest.approx(row["beam"]["bw3_x_m"], abs=0.06 * row["beam"]["bw3_x_m"])
    # the design's y cut runs through the rectenna centre; ours through the beam's centroid: compare only when
    # the two coincide (the 1 m offset Cassegrain's beam sits 0.19 m off its rectenna centre at 10 m)
    if math.hypot(pl["c"][0] - pl["aim"][0], pl["c"][1] - pl["aim"][1]) < 0.05 * row["beam"]["bw3_x_m"]:
        assert pl["r3"][n // 4] + pl["r3"][3 * n // 4] == pytest.approx(row["beam"]["bw3_y_m"], abs=0.06 * row["beam"]["bw3_y_m"])
    assert b["rect"]["inband_pct"] == pytest.approx(row["inband_pct"], abs=2.0)
    assert b["z_near"] >= b["z_fresnel"] - 1e-6
    assert all(len(p["map"]) == 33 for p in b["planes"])


@pytest.mark.gui
def test_api(saved_designs, f):
    with api_server(saved_designs.root) as call:
        code, sc = call("/api/view3d?id=designs/t/offset")
        assert code == 200
        assert sc["beam_available"]
        code, b = call("/api/view3d/beam?id=designs/t/offset&case=0")
        assert (code, b["i"]) == (200, 0)
        assert call("/api/view3d/beam?id=designs/t/offset&case=5")[0] == 501
        assert call("/api/view3d?id=designs/nope")[0] == 404
