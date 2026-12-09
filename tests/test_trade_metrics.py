"""beamdesign.trade_metrics (TS3): every check is against an independent value (closed form or published table) or an
energy identity between two different computations; never against numbers copied from the code's own output."""
import json
import math
import os

import numpy as np
import pytest

from beamdesign import trade_metrics as tm
from beamdesign.nearfield import density_profile, fresnel_map
from beamdesign import em

LAM = 0.05
D = 100 * LAM          # 100 lambda aperture
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DESIGNS = os.path.join(HERE, "designs", "compare35_newphysics")


def _rays(taper_n=0, n=2000, phase=None):
    """Radial ray list [(r, A r dr)] of a circular aperture with A = (1 - (r/a)^2)^n (Balanis Eq. 7-46)."""
    a, dr = D / 2, D / 2 / n
    out = []
    for i in range(n):
        r = (i + 0.5) * dr
        A = (1 - (r / a) ** 2) ** taper_n * (1 if phase is None else np.exp(1j * phase(r)))
        out.append((r, complex(A) * r * dr))
    return out


# ---- first sidelobe: Airy and tapered circular apertures -------------------------------------------------------
@pytest.mark.parametrize("n, sll", [(0, -17.57), (1, -24.6), (2, -30.6)])
def test_far_field_sidelobe_circular_tapers(n, sll):
    """Milligan Eq. 4-88b (uniform: 17.57 dB) and Balanis 3rd ed. Table 7.2 ((1-(r/a)^2)^n: -17.6, -24.6, -30.6 dB)."""
    u, F = tm.far_field_axisym(_rays(n), LAM, D)
    first, pos, peak, _ = tm.first_sidelobe_db(u, F)
    assert first == pytest.approx(sll, abs=0.06)
    assert peak == pytest.approx(first, abs=1e-9)             # the first sidelobe is the largest
    if n == 0:   # Airy: first sidelobe at k a sin(theta) = 5.1356 (the maximum of 2 J1(x)/x after its first zero)
        assert abs(pos) == pytest.approx(5.1356 / math.pi * LAM / D, rel=0.01)


def test_far_field_planar_airy():
    """The planar radiation integral on a sampled uniform disc (4 x 4 sub-cell coverage) gives the Airy -17.57 dB."""
    N = 160
    h = D / N
    xs = (np.arange(N) + 0.5) * h - D / 2
    sub = ((np.arange(4) + 0.5) / 4 - 0.5) * h
    q = (xs[:, None] + sub[None, :]).ravel()
    A = (np.hypot(q[:, None], q[None, :]) <= D / 2).astype(float).reshape(N, 4, N, 4).mean(axis=(1, 3))
    u, cx, cy = tm.far_field_planar((xs, xs, A.astype(complex), h), LAM, D)
    for c in (cx, cy):
        assert tm.first_sidelobe_db(u, c)[0] == pytest.approx(-17.57, abs=0.1)


def test_near_field_focused_airy():
    """An aperture focused at R (phase +k r^2 / 2R) has the Airy pattern in the plane at R (Fresnel focal plane): the
    near-field cuts of both near-field paths (radial Hankel and 2-D Fresnel) give -17.57 dB."""
    em.set_frequency(5.8e9)
    lam = em.cfg.lam
    R = 2 * D ** 2 / lam / 4               # inside the far-field distance
    k = 2 * math.pi / lam
    rays = _rays(0, phase=lambda r: k * r * r / (2 * R))
    span = 8 * lam * R / D
    rho = np.linspace(0, span, 801)
    p = np.array(density_profile(rays, R, list(rho)))
    first = tm.first_sidelobe_db(np.concatenate((-rho[:0:-1], rho)), np.concatenate((p[:0:-1], p)))[0]
    assert first == pytest.approx(-17.57, abs=0.1)
    N = 120
    h = D / N
    xs = (np.arange(N) + 0.5) * h - D / 2
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    A = np.where(np.hypot(X, Y) <= D / 2, np.exp(1j * k * (X * X + Y * Y) / (2 * R)), 0)
    g = np.linspace(-span, span, 801)
    cut = np.array(fresnel_map(xs, xs, A, h, R, list(g), [0.0]))[:, 0]
    assert tm.first_sidelobe_db(g, cut)[0] == pytest.approx(-17.57, abs=0.3)   # staircase rim of the sampled disc


# ---- spillover: Milligan Eq. 8-12 -------------------------------------------------------------------------------
class _CosFeed:
    """FeedPattern stand-in: co-polar power cos^{2N}(theta/2) over the whole sphere, no cross-polar, with the
    normalisation FeedPattern._derive uses (total = sum (|co|^2 + |xp|^2) sin theta dtheta)."""

    def __init__(self, N, dth=0.02):
        self.th = list(np.arange(0, 180 + dth / 2, dth))
        self.co = [math.cos(math.radians(t) / 2) ** N for t in self.th]
        self.xp = [0.0] * len(self.th)
        self.dth = dth
        self.total = sum(abs(c) ** 2 * math.sin(math.radians(t)) for c, t in zip(self.co, self.th)) * math.radians(dth)


@pytest.mark.parametrize("N, theta_e", [(5, 60.0), (20, 30.0), (184, 7.0)])
def test_spillover_cos_feed(N, theta_e):
    """Milligan Sec. 8-3, Eq. 8-12: spillover efficiency 1 - u^{2(N+1)}, u = cos(psi0/2), for the feed pattern
    cos^{2N}(psi/2); so the spilled fraction is u^{2(N+1)}."""
    spilled = 1 - tm.feed_fraction(_CosFeed(N), math.radians(theta_e))
    assert spilled == pytest.approx(math.cos(math.radians(theta_e) / 2) ** (2 * (N + 1)), rel=2e-4, abs=1e-7)


# ---- full designs (need the saved designs, as tests/test_golden_designs.py) -------------------------------------
def _spec(kind, R=15000.0, slant=0.0):
    from beamdesign.spec import Spec
    from beamdesign.designer import infer_choice
    d = json.load(open(os.path.join(DESIGNS, kind, "design.json")))
    sd = dict(d["spec"])
    sd.update(freq_hz=5.8e9, line_loss_db=0.75, horn_input_radius_m=0.022209, altitudes_m=None, ground_offsets_m=None,
              slant_ranges_m=[R], slant_angles_deg=[slant], horn_search=False)
    return Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate(), d["dish_diameter_m"], \
        infer_choice(d)


need_offset = pytest.mark.skipif(
    not os.path.isfile(os.path.join(DESIGNS, "offset_cassegrain", "design.json")),
    reason="needs designs/compare35_newphysics/offset_cassegrain/design.json (gitignored)",
)
need_cassegrain = pytest.mark.skipif(
    not os.path.isfile(os.path.join(DESIGNS, "cassegrain", "design.json")),
    reason="needs designs/compare35_newphysics/cassegrain/design.json (gitignored)",
)


@need_offset
def test_offset_sub_spill_mesh_vs_cone():
    """Offset Cassegrain, sub unmoved: the sub rim is the feed cone theta_e (circularity error ~0), so the
    stereographic-mesh ray count of the spill (OffsetGregorian.ray, 2-D quadrature) must equal the 1-D cone
    integral of the same pattern (Eq. 8-8). Two different integrations of the same physics."""
    spec, Dd, ch = _spec("offset_cassegrain")
    geo, fp, info, ad = tm.build_adapter(spec, Dd, ch)
    assert geo.circ_err < math.radians(0.05)
    sp = tm._spill_offset(geo, fp, (0.0, 0.0, 0.0), n=201)
    assert sp["spill_sub"] == pytest.approx(1 - tm.feed_fraction(fp, geo.theta_e), abs=1.5e-3)
    assert sp["spill_main"] < 2e-3                    # GO: the unmoved sub's rim maps onto the main rim


@need_cassegrain
def test_axisym_power_bookkeeping():
    """Cassegrain: the co-polar feed power the theta classification puts on the aperture equals the power the
    adapter's ray list carries (ray-tube energy conservation, Milligan Eq. 8-84: |a|^2 2 pi r dr summed over the
    rays of common.axisym_rays), and spill + blocked + aperture = 1."""
    spec, Dd, ch = _spec("cassegrain")
    geo, fp, info, ad = tm.build_adapter(spec, Dd, ch)
    sp = tm._spill_axisym(ad, 0.0)
    assert sp["spill_sub"] + sp["spill_main"] + sp["blocked"] + sp["on_aperture"] == pytest.approx(1.0, abs=1e-9)
    rays = ad.field((0.0,)).rays
    r = np.array([v[0] for v in rays])
    w = np.array([v[1] for v in rays])
    dr = np.gradient(r)
    p_rays = float(np.sum(np.abs(w) ** 2 * 2 * math.pi / (r * dr)))
    assert sp["beam_co"] == pytest.approx(p_rays, rel=5e-3)


@need_cassegrain
def test_wing_fractions_and_parseval():
    """Power on + outside the wing = 1, and the Fresnel density integrated over a +-12 lambda R / D window equals the
    beam power within the sidelobe power beyond it (Parseval for the Fresnel transform: the plane integral of
    |E|^2 equals the aperture power)."""
    spec, Dd, ch = _spec("cassegrain", 24000.0, 30.0)
    m = tm.physical_metrics(spec, Dd, ch, (0.0,), spec.cases()[0])
    w = m["wing"]
    assert w["on_wing_fraction"] + w["outside_wing_fraction"] == pytest.approx(1.0, abs=2e-5)
    assert 0.98 < w["window_check"] < 1.005
    assert m["spillover"]["power_check"] == pytest.approx(1.0, abs=1e-5)
    assert m["sub"]["diameter_lambda"] > 30 and not m["warnings"]
