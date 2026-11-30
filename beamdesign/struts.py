"""Support-strut blockage, Milligan Sec. 8-14.

The induced field ratio (IFR, Kay) of a round PEC strut is found from the
canonical closed-form solution for a plane wave on an infinite circular
cylinder (the "canonical problem" route to Eqs. 8-70 / 8-71). The forward-
scattered field is normalised to the field radiated by an aperture of the
strut's projected width w = 2a:

    IFR = (1/(ka)) * sum_n eps_n T_n,   T_n = J_n/H_n (TM), J_n'/H_n' (TE), H = H^(2)

For CP the mean IFR_M = (IFR_E + IFR_H)/2 is used (Eq. 8-72 text). The
effective blocked area is IFR x projected strut area and the loss follows
from Eq. (4-111) evaluated on the actual aperture distribution.
"""
import math
from . import em

_EULER = 0.5772156649015329


def _jn_series(n, x):
    s, term, k = 0.0, (x / 2) ** n / math.factorial(n), 0
    while True:
        s += term
        k += 1
        term *= -(x / 2) ** 2 / (k * (k + n))
        if abs(term) < 1e-17 * max(1.0, abs(s)) and k > 5:
            return s


def _y0_y1(x):
    """Y0, Y1 from their ascending series (accurate for x < ~12)."""
    j0, j1 = _jn_series(0, x), _jn_series(1, x)
    lg = math.log(x / 2) + _EULER
    # Y0 = (2/pi)[lg J0 + sum_{k>=1} (-1)^{k+1} H_k (x/2)^{2k}/(k!)^2]
    s0, term, Hk, k = 0.0, 1.0, 0.0, 0
    while True:
        k += 1
        term *= (x / 2) ** 2 / (k * k)
        Hk += 1.0 / k
        add = (-1) ** (k + 1) * Hk * term
        s0 += add
        if abs(add) < 1e-17 and k > 5:
            break
    y0 = 2 / math.pi * (lg * j0 + s0)
    # Y1 = (2/pi)(lg J1 - 1/x) - (1/pi) sum_{k>=0} (-1)^k (H_k + H_{k+1}) (x/2)^{2k+1}/(k!(k+1)!)
    s1, k, Hk, Hk1 = 0.0, 0, 0.0, 1.0
    term = x / 2
    while True:
        add = (-1) ** k * (Hk + Hk1) * term
        s1 += add
        k += 1
        Hk += 1.0 / k
        Hk1 += 1.0 / (k + 1)
        term *= (x / 2) ** 2 / (k * (k + 1))
        if abs(add) < 1e-17 and k > 5:
            break
    y1 = 2 / math.pi * (lg * j1 - 1 / x) - s1 / math.pi
    return y0, y1


def _bessel_sets(N, x):
    J = [_jn_series(n, x) for n in range(N + 2)]
    y0, y1 = _y0_y1(x)
    Y = [y0, y1]
    for n in range(1, N + 1):
        Y.append(2 * n / x * Y[n] - Y[n - 1])
    return J, Y


def ifr_round(radius, incidence_deg=90.0):
    """(IFR_E, IFR_H) of a round PEC strut, radius `radius` (m), with the plane
    wave at `incidence_deg` to the strut axis (90 = broadside)."""
    k = em.cfg.k * math.sin(math.radians(incidence_deg))
    x = k * radius
    if x > 12.0:                      # optically large: classic shadow, IFR -> 1
        return 1.0 + 0j, 1.0 + 0j
    N = int(x + 4 * x ** (1 / 3) + 8)
    J, Y = _bessel_sets(N, x)
    sE = sH = 0j
    for n in range(N + 1):
        eps = 1 if n == 0 else 2
        H = complex(J[n], -Y[n])                      # H_n^(2)
        Jp = -J[1] if n == 0 else 0.5 * (J[n - 1] - J[n + 1])
        Yp = -Y[1] if n == 0 else 0.5 * (Y[n - 1] - Y[n + 1])
        Hp = complex(Jp, -Yp)
        sE += eps * J[n] / H
        sH += eps * Jp / Hp
    # normalised so that an optically large strut gives IFR -> +1 (a full shadow)
    return sE / x, sH / x


def ifr_cp(radius, incidence_deg=90.0):
    e, h = ifr_round(radius, incidence_deg)
    return (e + h) / 2


def strut_blockage(rays, D, r_inner, n_struts, strut_diameter, incidence_deg=90.0):
    """Gain loss (dB) of n round struts crossing the aperture radially from
    r_inner to the rim (D/2), Eq. (8-73) area x IFR with Eq. (4-111).

    rays: [(r, w)] with w = A e^{jPhi} r dr (axisymmetric GO aperture).
    Rim attachment (the book's recommendation) puts the strut on the ray from
    the virtual focus to the rim, so it casts no extra spherical-wave shadow.
    """
    if n_struts <= 0 or strut_diameter <= 0:
        return dict(loss_db=0.0, ifr=0j, area_fraction=0.0)
    ifr = ifr_cp(strut_diameter / 2, incidence_deg)
    total = sum(w for _, w in rays) * 2 * math.pi
    blocked = 0j
    for r, w in rays:
        if r >= r_inner:
            # field per unit radius = w/(r dr) * r ; strut width covers w_s of the 2 pi r ring
            blocked += w * (strut_diameter / (2 * math.pi * r)) * 2 * math.pi
    blocked *= n_struts * ifr
    eff = abs(1 - blocked / total) ** 2
    area = n_struts * strut_diameter * (D / 2 - r_inner) / (math.pi * (D / 2) ** 2)
    return dict(loss_db=-10 * math.log10(eff), ifr=ifr, area_fraction=area)
