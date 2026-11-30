"""Benchmark beamdesign against Balanis, Antenna Theory: Analysis and Design, 3rd ed. (Wiley 2005).

Every expected value is computed from a Balanis equation or table, never from beamdesign output.

    python validation/balanis_benchmarks.py        (writes validation/balanis_results.json)

B1  Conical horn directivity, Eq. (13-59): D = 10 log10 (C/lambda)^2 - L(s), L(s) = 0.8 - 1.71 s + 26.25 s^2 - 17.79 s^3,
    s = d^2/(8 lambda l) [= Milligan's S = a^2/(2 lambda R) used by beamdesign.horn]
B2  TE11 circular aperture, Table 12.2 (a >> lambda): HPBW_E = 29.2/(a/lambda) deg, HPBW_H = 37.0/(a/lambda) deg,
    D0 = 0.836 (2 pi a / lambda)^2
B3  Paraboloid aperture efficiency for cos^n feeds, Eqs. (15-55), (15-59a-d), and the maximum of 82-83 %
B4  Example 15.3: f/d = 0.5, Gf = 6 cos^2: eps_ap = 0.75, eps_s = 0.784, eps_t = 0.9566 (Eqs. 15-59a, 15-61, 15-62)
B5  Random surface error, Eq. (15-68): D = D_ideal exp(-(4 pi sigma / lambda)^2)
B6  Phase-error bound, Eq. (15-65): D/D0 >= (1 - m^2/2)^2 for a peak deviation m
B7  Field regions, Eqs. (4-53)/(4-55), and Friis / far-field power density, Eq. (2-118) form S = P G / (4 pi R^2)
"""
import json, math, pathlib, sys

from reflector_design.beamdesign import em
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
from reflector_design.beamdesign.losses import surface_loss_db
from reflector_design.beamdesign.nearfield import density_profile


def report(key, rows):
    out[key] = rows
    print("\n" + key)
    for r in rows:
        print("  ", r)


# ---------------------------------------------------------------- B1 conical horn directivity (13-59)
def balanis_horn_db(a, s):
    C = 2 * math.pi * a
    return 10 * math.log10((C / LAM) ** 2) - (0.8 - 1.71 * s + 26.25 * s ** 2 - 17.79 * s ** 3)

# ---------------------------------------------------------------- B2 TE11 aperture, Table 12.2


def hpbw(th, pat):
    p0 = abs(pat[0]) ** 2
    for i in range(1, len(th)):
        if abs(pat[i]) ** 2 < 0.5 * p0:
            a, b = abs(pat[i - 1]) ** 2 / p0, abs(pat[i]) ** 2 / p0
            return 2 * (th[i - 1] + (a - 0.5) / (a - b) * (th[i] - th[i - 1]))
    return None

# ---------------------------------------------------------------- B3/B4 paraboloid efficiency for cos^n feeds


class CosFeed:
    """Balanis (15-56): Gf = 2(n+1) cos^n for theta < 90 deg (directivity). beamdesign's feed interface:
    co_pow(theta) = 2 pi U = 2 pi Gf / (4 pi) = Gf / 2."""
    def __init__(self, n):
        self.n = n

    def co_pow(self, t):
        return (self.n + 1) * math.cos(t) ** self.n if t < math.pi / 2 else 0.0


def eps_balanis(n, t0):
    h = t0 / 2
    c2 = 1 / math.tan(h) ** 2
    if n == 2:
        return 24 * (math.sin(h) ** 2 + math.log(math.cos(h))) ** 2 * c2
    if n == 4:
        return 40 * (math.sin(h) ** 4 + math.log(math.cos(h))) ** 2 * c2
    if n == 6:
        return 14 * (2 * math.log(math.cos(h)) + (1 - math.cos(t0)) ** 3 / 3 + 0.5 * math.sin(t0) ** 2) ** 2 * c2
    if n == 8:
        return 18 * ((1 - math.cos(t0) ** 4) / 4 - 2 * math.log(math.cos(h)) - (1 - math.cos(t0)) ** 3 / 3 - 0.5 * math.sin(t0) ** 2) ** 2 * c2


def eps_code(n, t0, nray=4000):
    """Prime-focus paraboloid through beamdesign's GO ray-tube mapping (Eq. 8-84) and aperture integral."""
    f = 1.0
    D = 4 * f * math.tan(t0 / 2)                         # rim at r = 2 f tan(theta0/2)
    trace = lambda th: (2 * f * math.tan(th / 2), 2 * f) if th <= t0 else None
    rays = axisym_rays(trace, CosFeed(n), t0, 0.0, nray=nray)
    return aperture_efficiency(rays, D)


def main():
    global LAM, a, i, n, out, rays, rows, s, t, t0, th
    em.set_frequency(5.79e9)
    LAM = em.cfg.lam
    out = {}


    rows = []
    for a_lam in (1.0, 1.5, 2.34, 3.0, 5.0):
        for s in (0.0, 0.08, 0.12, 0.2, 0.3, 0.375):
            fp = horn.FeedPattern(a_lam * LAM, s, dth=0.25)
            d_code = fp.gain_dbic()
            d_bal = balanis_horn_db(a_lam * LAM, s)
            rows.append(dict(a_lambda=a_lam, s=s, code_dBi=round(d_code, 3), balanis_dBi=round(d_bal, 3), diff_dB=round(d_code - d_bal, 3)))
    report("B1_conical_horn_directivity", rows)

    # B1b: horn loss figure (uniform-aperture directivity minus horn directivity) vs Milligan Table 7-4 (ATL + PEL)
    # and Balanis L(s); large aperture (5 lambda) so the loss depends on S only
    MILLIGAN_GF = {0.0: 0.77, 0.04: 0.80, 0.08: 0.86, 0.12: 0.96, 0.16: 1.11, 0.20: 1.30, 0.24: 1.54, 0.28: 1.82, 0.32: 2.15, 0.36: 2.53}
    rows = []
    for S, gf in MILLIGAN_GF.items():
        a = 5 * LAM
        loss = 20 * math.log10(2 * math.pi * a / LAM) - horn.FeedPattern(a, S, dth=0.1).gain_dbic()
        rows.append(dict(S=S, code_loss_dB=round(loss, 3), milligan_GF_dB=gf, balanis_L_dB=round(0.8 - 1.71 * S + 26.25 * S ** 2 - 17.79 * S ** 3, 3),
                         code_minus_milligan=round(loss - gf, 3)))
    report("B1b_horn_loss_figure_vs_milligan_7_4_and_balanis_13_59b", rows)


    rows = []
    for a_lam in (5.0, 10.0):
        th = [i * 0.02 for i in range(int(12 / 0.02) + 1)]
        E, H = horn.principal_patterns(a_lam * LAM, 0.0, th, nr=200)
        fp = horn.FeedPattern(a_lam * LAM, 0.0, dth=0.05)
        rows.append(dict(a_lambda=a_lam, hpbw_E_deg=round(hpbw(th, E), 3), balanis_E=round(29.2 / a_lam, 3),
                         hpbw_H_deg=round(hpbw(th, H), 3), balanis_H=round(37.0 / a_lam, 3),
                         D0_dB=round(fp.gain_dbic(), 3), balanis_D0_dB=round(10 * math.log10(0.836 * (2 * math.pi * a_lam) ** 2), 3)))
    report("B2_TE11_aperture_table_12_2", rows)


    rows = []
    for n in (2, 4, 6, 8):
        for t0d in (30, 45, 53.13, 60, 70, 80):
            t0 = math.radians(t0d)
            e_c, e_b = eps_code(n, t0), eps_balanis(n, t0)
            rows.append(dict(n=n, theta0_deg=t0d, code=round(e_c, 4), balanis=round(e_b, 4), diff=round(e_c - e_b, 4)))
        grid = [math.radians(10 + 0.5 * i) for i in range(160)]
        mx = max((eps_balanis(n, t), t) for t in grid)
        rows.append(dict(n=n, balanis_max=round(mx[0], 4), at_theta0_deg=round(math.degrees(mx[1]), 1),
                         code_at_that_theta0=round(eps_code(n, mx[1]), 4)))
    report("B3_paraboloid_cos_n_efficiency", rows)

    fd = 0.5
    t0 = math.atan(0.5 * fd / (fd ** 2 - 1 / 16))          # Balanis (15-24): theta0 = atan[(f/d)/2 / ((f/d)^2 - 1/16)] = 53.13 deg
    fe = CosFeed(2)
    num = lambda lim: sum(fe.co_pow((i + 0.5) * lim / 20000) * math.sin((i + 0.5) * lim / 20000) for i in range(20000)) * lim / 20000
    eps_s = num(t0) / num(math.pi / 2)                      # spillover, Eq. (15-61)
    eps_ap = eps_code(2, t0)
    report("B4_example_15_3", [dict(theta0_deg=round(math.degrees(t0), 3), eps_ap_code=round(eps_ap, 4), balanis_eps_ap=0.75,
                                    eps_s_code=round(eps_s, 4), balanis_eps_s=0.784, eps_t_code=round(eps_ap / eps_s, 4), balanis_eps_t=0.9566)])

    # ---------------------------------------------------------------- B5 Ruze (15-68)
    rows = []
    for sig_mm in (0.3, 0.5, 1.0, 2.0):
        s = sig_mm / 1e3
        rows.append(dict(sigma_mm=sig_mm, code_dB=round(surface_loss_db(s, 1.0), 4),
                         balanis_dB=round(-10 * math.log10(math.exp(-(4 * math.pi * s / LAM) ** 2)), 4)))
    report("B5_ruze_15_68", rows)

    # ---------------------------------------------------------------- B6 phase-error bound (15-65)
    rows = []
    for m in (math.pi / 8, math.pi / 4, math.pi / 2):
        n = 2000
        a = 1.0
        dr = a / n
        # uniform circular aperture with a quadratic phase of peak deviation m about its mean
        ph = lambda r: m * ((r / a) ** 2 - 0.5) / 0.5
        s0 = sum((i + 0.5) * dr * dr for i in range(n))
        s1 = sum((i + 0.5) * dr * dr * complex(math.cos(ph((i + 0.5) * dr)), math.sin(ph((i + 0.5) * dr))) for i in range(n))
        ratio = abs(s1) ** 2 / s0 ** 2
        rows.append(dict(m_rad=round(m, 4), D_over_D0=round(ratio, 4), balanis_lower_bound=round((1 - m * m / 2) ** 2, 4),
                         bound_holds=ratio >= (1 - m * m / 2) ** 2 - 1e-9))
    report("B6_phase_error_bound_15_65", rows)

    # ---------------------------------------------------------------- B7 field regions + far-field (Friis) power density
    rows = []
    a = 0.5
    n = 1500
    dr = a / n
    A0 = 1 / math.sqrt(math.pi * a * a)
    rays = [((i + 0.5) * dr, A0 * (i + 0.5) * dr * dr) for i in range(n)]
    G = (math.pi * 2 * a / LAM) ** 2                        # uniform aperture: (pi d / lambda)^2 (Balanis Table 12.2)
    ff = 2 * (2 * a) ** 2 / LAM
    for R in (0.62 * math.sqrt((2 * a) ** 3 / LAM), 0.25 * ff, 0.5 * ff, ff, 2 * ff, 5 * ff, 20 * ff):
        s_axis = density_profile(rays, R, [0.0])[0]
        rows.append(dict(R_m=round(R, 2), R_over_2D2_lambda=round(R / ff, 3), S_axis_per_W=round(s_axis, 6),
                         friis_S_per_W=round(G / (4 * math.pi * R * R), 6), ratio=round(s_axis / (G / (4 * math.pi * R * R)), 4)))
    report("B7_far_field_friis_transition", rows)

    json.dump(out, open(pathlib.Path(__file__).with_name("balanis_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
