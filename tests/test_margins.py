"""Margins arithmetic (beamdesign/margins.py, tolerance.common_power / pointing_metric, search.least_power_w) on a
synthetic beam whose answers are closed forms, so nothing is compared with the code's own output.

Beam: n cells log-uniform over w = 1.2 dB (levels L_i = w i/(n-1) dB above the weakest). Band [lo, hi] = [25, 40] W/m2
(B = 10 log10(hi/lo) = 2.04 dB), target share f = 0.8. A power P (dB) puts cell i in band when lo <= P + L_i <= hi.
  least power   the top k = ceil(f n) cells fit the band when the weakest of them sits on the lower edge:
                P_least = lo - L_(n-k)
  level hold    for every common level error |e| <= delta a window of k cells must sit in the band, so the band's lower
                edge moves up by delta: P = P_least + delta (feasible while f w <= B - 2 delta)
  moved beam    a beam that is d dB weaker (sub moved, pointing error) raises the required power by d."""
import math

import numpy as np
import pytest

from reflector_design.beamdesign import tolerance
from reflector_design.beamdesign import margins, robust, search

LO, HI, FRAC, W, N = 25.0, 40.0, 0.8, 1.2, 2000
DB = lambda x: 10 * math.log10(x)
L = np.linspace(0.0, W, N)                      # dB above the weakest cell
K = math.ceil(FRAC * N)
P_LEAST_DB = DB(LO) - L[N - K]                  # dB(W per W/m2 per horn watt), see the module docstring
STEP_DB = 0.002 + 1e-3                          # common_power's power grid step, plus rounding


def beam(shift_db=0.0):
    return 10 ** ((L + shift_db) / 10)          # density per horn watt, cells log-uniform


def to_db(p):
    return DB(p)


def test_least_power_closed_form():
    assert to_db(search.least_power_w(beam(), FRAC, LO, HI)) == pytest.approx(P_LEAST_DB, abs=1e-9)


@pytest.mark.parametrize("delta", [0.1, 0.25, 0.4])
def test_level_hold_and_robust_power_add_delta(delta):
    v = beam()
    hold = tolerance.common_power([v], FRAC, LO, HI, delta)
    assert to_db(hold) == pytest.approx(P_LEAST_DB + delta, abs=STEP_DB)
    # one fixed set of cells (robust.score) is as strict as this beam allows: the same power here
    rob = robust.score(v, LO, HI, FRAC, delta)["p_min_tol_w"]
    assert to_db(rob) == pytest.approx(P_LEAST_DB + delta, abs=1e-6)
    assert hold <= rob * (1 + 1e-3)


def test_level_hold_is_looser_than_a_fixed_set_of_cells():
    """delta = 0.6 dB: one fixed set of cells cannot stay in band (f w = 0.96 > B - 2 delta = 0.84), but the in-band
    cells may change with the error, so the level hold still exists (the module docstring's inequality, strict)."""
    assert math.isinf(robust.score(beam(), LO, HI, FRAC, 0.6)["p_min_tol_w"])
    assert to_db(tolerance.common_power([beam()], FRAC, LO, HI, 0.6)) == pytest.approx(P_LEAST_DB + 0.6, abs=STEP_DB)


def test_coverage_curve_rises_to_a_plateau_then_falls():
    P = P_LEAST_DB + np.arange(-1.0, 3.0, 0.05)
    _, cov = robust.coverage_vs_shift(beam(), 10 ** (P_LEAST_DB / 10), LO, HI, shifts_db=P - P_LEAST_DB)
    top = int(np.argmax(cov))
    assert cov[top] == 1.0 and np.all(np.diff(cov[:top + 1]) >= -1e-12) and np.all(np.diff(cov[top:]) <= 1e-12)
    at = lambda db: cov[int(np.argmin(abs(P - P_LEAST_DB - db)))]
    assert at(-0.05) < FRAC <= at(0.0) + 1e-3                                         # the knife edge
    assert at(3.0 - 0.05) < 0.5 and at(-1.0) < FRAC


class _Beam:
    """Stand-in field: a log-uniform beam, `droop_db` weaker (a moved sub or a pointing error)."""
    def __init__(self, droop_db=0.0):
        self.droop_db = droop_db

    def shifted(self, dx, dy):
        return _Beam(self.droop_db + 2.0 * math.hypot(dx, dy))      # 2 dB per metre of pointing offset


class _Design:
    """Stand-in tolerance.Design with the attributes margins.sub_margin / tolerance.pointing_metric read."""
    frac, lo, hi, line, surface_items_db = FRAC, LO, HI, 1.0, 0.0
    ad = type("Ad", (), dict(axes=[("dz_sub", "dz_sub_mm", 0, 0)]))

    def field(self, s, case):
        return _Beam(0.1 * abs(s[0]) * 1e3)                          # 0.1 dB per mm of sub move

    def densities(self, f, case):
        return beam(-f.droop_db)

    def coverage(self, v, p):
        return float(np.mean((p * v >= LO) & (p * v <= HI)))


CASE = type("C", (), dict(R=1000.0, psi=0.0, label="synthetic"))()


def test_sub_margin_grows_with_the_move_and_matches_the_closed_form():
    out = margins.sub_margin(_Design(), CASE, (0.0,), beam(), (0.5, 1.0, 2.0, 30.0), 0.25)["dz_sub"]
    for mm in (0.5, 1.0, 2.0):                                         # beams 0 and 0.1 mm dB weaker: P_least + delta + d
        assert to_db(out[mm]) == pytest.approx(P_LEAST_DB + 0.25 + 0.1 * mm, abs=STEP_DB)
    assert out[0.5] < out[1.0] < out[2.0]
    assert math.isinf(out[30.0])                                       # 3 dB weaker: no power holds the target in band


def test_pointing_power_is_monotone_in_mdeg_and_matches_the_closed_form():
    mdeg = (2.5, 5.0)
    res = tolerance.pointing_metric(_Design(), [CASE], [(0.0,)], mdeg, 8, 0.25, 1e9)["cases"][0]
    p = res["p_point_kW"]
    assert p[2.5] <= p[5.0]
    for m in mdeg:
        droop = 2.0 * CASE.R * math.tan(math.radians(m / 1e3))          # beam-plane offset R tan(theta) x 2 dB/m
        assert to_db(p[m] * 1e3) == pytest.approx(P_LEAST_DB + 0.25 + droop, abs=STEP_DB)
    assert res["p_robust_kW"] * 1e3 <= p[2.5] * 1e3 * (1 + 1e-9)
