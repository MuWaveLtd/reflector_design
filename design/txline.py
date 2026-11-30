"""Transmission-line loss budget between the solid-state source and the horn.

WR159 conductor loss is computed from the TE10 formula (Pozar, Microwave
Engineering, Eq. 3.96):
    alpha_c = Rs / (eta b sqrt(1-(fc/f)^2)) * (1 + 2 b/a (fc/f)^2)   [Np/m]
Component insertion losses are typical catalogue values for WR159/C-band
high-power parts; three columns give an optimistic / typical / pessimistic
budget. Adjust LINE_LENGTH_M and the component tables when parts are chosen.
"""
import math
from reflector_design.design.rfmath import FREQ, C0

ETA0 = 376.730
MU0 = 4e-7 * math.pi
WR159_A, WR159_B = 0.040386, 0.020193


def wr159_db_per_m(sigma=3.5e7, roughness=1.25):
    fc = C0 / (2 * WR159_A)
    rs = math.sqrt(math.pi * FREQ * MU0 / sigma)
    x = (fc / FREQ) ** 2
    a = rs / (ETA0 * WR159_B * math.sqrt(1 - x)) * (1 + 2 * WR159_B / WR159_A * x)
    return 8.686 * a * roughness


LINE_LENGTH_M = 1.5

# name: (best, typical, worst) insertion loss in dB
COMPONENTS = {
    "WR159 waveguide (1.5 m, aluminium)": None,  # computed
    "Circulator #1 (source protection)": (0.15, 0.25, 0.35),
    "Circulator #2 / isolator": (0.15, 0.25, 0.35),
    "Polariser (septum / iris, inline)": (0.10, 0.15, 0.30),
    "WR159 -> circular transition": (0.03, 0.05, 0.10),
    "Flanges (approx. 8 joints)": (0.04, 0.08, 0.16),
    "Mismatch (cumulative VSWR ~1.25)": (0.02, 0.05, 0.10),
    "Polarisation mismatch (AR 1-3 dB at rectenna)": (0.00, 0.01, 0.06),
}


def budget():
    wg = wr159_db_per_m() * LINE_LENGTH_M
    rows = []
    for k, v in COMPONENTS.items():
        if v is None:
            v = (wg * 0.8, wg, wg * 1.5)
        rows.append((k, v))
    tot = tuple(sum(r[1][i] for r in rows) for i in range(3))
    return rows, tot


if __name__ == "__main__":
    print("WR159 loss %.4f dB/m (fc = %.3f GHz)" % (wr159_db_per_m(), C0 / (2 * WR159_A) / 1e9))
    rows, tot = budget()
    for k, v in rows:
        print("%-46s %5.2f %5.2f %5.2f" % ((k,) + v))
    print("%-46s %5.2f %5.2f %5.2f" % (("TOTAL",) + tot))
    for P in (100, 200):
        print(P, "W source ->", ["%.1f W" % (P * 10 ** (-t / 10)) for t in tot], "at the horn")
