"""Smooth-wall conical (TE11) horn model -- Milligan, Modern Antenna Design 2e, Sec. 7-2.

The aperture field is the TE11 mode (Eq. 7-16) with a quadratic phase error
exp(-j 2 pi S (rho/a)^2), S = a^2 / (2 lambda R_slant) (Fig. 7-5/7-6 caption).
The far field (Eqs. 7-17, 7-18) is evaluated in the principal planes with the
azimuthal integral done analytically:

    Ex = 1/2 [J1(u)/u + J1'(u)] + 1/2 [J1(u)/u - J1'(u)] cos 2phi_c ,  u = x11 rho / a
    f(theta, plane) = 2 pi Int rho e^{-j2piS(rho/a)^2} { A(u) J0(w) -/+ B(u) J2(w) } d rho
                      (- for E-plane, + for H-plane), w = k rho sin(theta)

The Huygens obliquity factor (1+cos theta)/2 is applied as in the text.
For a circularly polarised feed (TE11 excited in phase quadrature) the
co-polar and cross-polar patterns are (E + H)/2 and (E - H)/2.
"""
import math
from reflector_design.design.rfmath import K, LAM, j0, j1, j2

X11 = 1.841183781


def principal_patterns(a, S, thetas_deg, nr=160, obliquity=True):
    """Return lists of complex E-plane and H-plane far fields (arbitrary scale).
    Phase reference: centre of the aperture plane."""
    E, H = [], []
    drho = a / nr
    rows = []
    for i in range(nr):
        rho = (i + 0.5) * drho
        u = X11 * rho / a
        j1u = j1(u)
        j1p = j0(u) - j1u / u
        A = 0.5 * (j1u / u + j1p)
        B = 0.5 * (j1u / u - j1p)
        ph = complex(math.cos(2 * math.pi * S * (rho / a) ** 2),
                     -math.sin(2 * math.pi * S * (rho / a) ** 2))
        rows.append((rho, A, B, ph))
    for th in thetas_deg:
        t = math.radians(th)
        st = math.sin(t)
        fe = fh = 0j
        for rho, A, B, ph in rows:
            w = K * rho * st
            a0 = A * j0(w)
            b2 = B * j2(w)
            fe += rho * ph * (a0 - b2)
            fh += rho * ph * (a0 + b2)
        ob = (1 + math.cos(t)) / 2 if obliquity else 1.0
        E.append(fe * ob)
        H.append(fh * ob)
    return E, H


def slant_from_S(a, S):
    return a * a / (2 * LAM * S)


def cp_patterns(a, S, thetas_deg, nr=160):
    E, H = principal_patterns(a, S, thetas_deg, nr)
    co = [(e + h) / 2 for e, h in zip(E, H)]
    xp = [(e - h) / 2 for e, h in zip(E, H)]
    return co, xp, E, H


def level_crossing(thetas, pat, level_db):
    """First angle where |pat|/|pat[0]| falls to level_db (linear interp)."""
    p0 = abs(pat[0])
    prev_t, prev_v = thetas[0], 0.0
    for t, p in zip(thetas[1:], pat[1:]):
        v = 20 * math.log10(max(abs(p) / p0, 1e-12))
        if v <= level_db:
            return prev_t + (level_db - prev_v) * (t - prev_t) / (v - prev_v)
        prev_t, prev_v = t, v
    return float('nan')


def phase_center(thetas, pat, max_level_db=-10.0):
    """Axial phase-centre offset d (m) *behind* the aperture plane that best
    flattens the pattern phase out to max_level_db (amplitude weighted LSQ).
    A source at z=-d gives extra phase +k d (1 - cos theta) relative to the
    aperture centre, so phase(theta) ~ phi0 + k d (1-cos theta)."""
    p0 = abs(pat[0])
    xs, ys, ws = [], [], []
    ref = pat[0]
    unwrap = 0.0
    last = 0.0
    for t, p in zip(thetas, pat):
        lv = 20 * math.log10(max(abs(p) / p0, 1e-12))
        if lv < max_level_db:
            break
        ph = math.atan2((p / ref).imag, (p / ref).real)
        while ph - last > math.pi:
            ph -= 2 * math.pi
        while ph - last < -math.pi:
            ph += 2 * math.pi
        last = ph
        xs.append(K * (1 - math.cos(math.radians(t))))
        ys.append(ph)
        ws.append(abs(p) / p0)
    sw = sum(ws)
    mx = sum(w * x for w, x in zip(ws, xs)) / sw
    my = sum(w * y for w, y in zip(ws, ys)) / sw
    num = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys))
    den = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
    return num / den  # d (m)


if __name__ == "__main__":
    # Validation against Milligan Table 7-4 (no obliquity) and Table 7-5.
    a = 3.0 * LAM
    th = [i * 0.05 for i in range(0, 900)]
    print(" S    3dB-E   3dB-H   10dB-E  10dB-H   (book k-space)   Lph/R H  E")
    book = {0.0: (1.6163, 2.0376, 2.7314, 3.5189), 0.12: (1.6273, 2.0410, 2.7835, 3.5393),
            0.20: (1.6486, 2.0477, 2.8982, 3.5799), 0.24: (1.6647, 2.0527, 3.0024, 3.6115)}
    pc_book = {0.12: (0.042, 0.109), 0.20: (0.117, 0.305), 0.24: (0.171, 0.416)}
    for S, ref in book.items():
        E, H = principal_patterns(a, S, th, obliquity=False)
        ks = lambda deg: K * a * math.sin(math.radians(deg))
        vals = [ks(level_crossing(th, E, -3)), ks(level_crossing(th, H, -3)),
                ks(level_crossing(th, E, -10)), ks(level_crossing(th, H, -10))]
        pc = ""
        if S > 0:
            R = slant_from_S(a, S)
            pc = "%.3f %.3f (book %s)" % (phase_center(th, H) / R, phase_center(th, E) / R, pc_book[S])
        print("%.2f " % S + " ".join("%7.4f" % v for v in vals), " ", ref, pc)
