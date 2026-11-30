"""Benchmark of the offset Gregorian geometry against Granet (2002).

C. Granet, "Designing Classical Offset Cassegrain or Gregorian Dual-Reflector Antennas from Combinations of
Prescribed Geometric Parameters", IEEE Antennas Propag. Mag. 44(3), June 2002, pp. 114-123.

1. Appendix A closed form (Option 1: Dm, F, h, Ds_x, beta given) reproduces the four Table 5 examples
   (checks the transcription of Eqs. 1-39).
2. Our OffsetGregorian built with Granet's Gregorian examples (No. 2 and No. 4: same main dish, e, beta = g,
   f = c) is compared parameter by parameter: Mizugutch feed tilt alpha, feed cone theta_e, central-ray
   lengths Ls / Lm, sub rim points P1 / P2, projected sub aperture Ds_x / Ds_y and its centre C_sr, and the
   clearances d_f-mr / d_sr-mr.
3. Our numerical Mizugutch solve (circular feed cone, then e for the wanted theta_e) recovers Granet's e and beta.
4. GO aperture gain with Granet's "theoretical Gaussian feed with a -12 dB taper at theta_e" vs his quoted
   (PO) gains, 48.7 dBi (No. 2) and 36.1 dBi (No. 4).

Run: python -m validation.granet_benchmark
Granet's dimensions are in wavelengths; we build at the project frequency with D = Dm * lambda.
Angle convention (Granet Sec. 2): counter-clockwise about y positive, theta measured so that the main-dish
points have negative theta; sigma = -1 Cassegrain, +1 Gregorian.
"""
import math
from reflector_design.beamdesign import em
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.em import sub, dot, unit

D2R = math.pi / 180
KIND = {-1: "Cassegrain", 1: "Gregorian"}

# Table 5 (inputs for Option 1 and the published outputs)
TABLE5 = {
    1: dict(sigma=-1, Dm=100.0, F=107.3, h=79.4, beta=10.1, Dsx=15.0,
            out=dict(theta0=-40.608, thetaU=-62.1785, thetaL=-15.6018, theta_e=11.8767, e=2.52016, a=6.8966,
                     f=17.3805, Dsy=12.1380, alpha=23.1295, Ls=28.0096, Lm=107.772, dsr_mr=10.9297, df_mr=35.4959,
                     Lt=95.539, Ht=126.365, xC=12.3933, zC=-8.6475), gain=48.3),
    2: dict(sigma=1, Dm=100.0, F=82.8, h=58.7, beta=5.4, Dsx=15.0,
            out=dict(theta0=-39.0356, thetaU=-66.5619, thetaL=-6.01468, theta_e=11.9131, e=0.492772, a=28.6477,
                     f=14.1168, Dsy=16.7281, alpha=-15.8030, Ls=41.2498, Lm=109.249, dsr_mr=10.2326, df_mr=11.3570,
                     Lt=97.1173, Ht=125.967, xC=-10.395, zC=11.9214), gain=48.7),
    3: dict(sigma=-1, Dm=45.0, F=38.0, h=40.0, beta=6.0, Dsx=10.0,
            out=dict(theta0=-55.51708, thetaU=-78.8656, thetaL=-25.93417, theta_e=10.32476, e=1.84393, a=6.42302,
                     f=11.84361, Dsy=7.9488, alpha=20.03109, Ls=21.04870, Lm=40.32365, dsr_mr=4.51682,
                     df_mr=19.97599, Lt=33.42990, Ht=59.87143, xC=8.17916, zC=-3.5292), gain=40.9),
    4: dict(sigma=1, Dm=24.0, F=18.0, h=18.0, beta=5.6, Dsx=10.0,
            out=dict(theta0=-53.13010, thetaU=-79.61115, thetaL=-18.92464, theta_e=11.50497, e=0.54461, a=21.04264,
                     f=11.46003, Dsy=11.9600, alpha=-18.83789, Ls=30.54596, Lm=34.03933, dsr_mr=9.20998,
                     df_mr=8.23661, Lt=26.86245, Ht=43.92561, xC=-9.1083, zC=6.56358), gain=36.1),
}


def granet_option1(sigma, Dm, F, h, beta, Dsx):
    """Granet Appendix A, Option 1 order (Table 4a). Angles in degrees out, lengths in the input unit."""
    b = beta * D2R
    th0 = -2 * math.atan(h / (2 * F))                                         # (1)
    thU = -2 * math.atan((2 * h + Dm) / (4 * F))                              # (2)
    thL = -2 * math.atan((2 * h - Dm) / (4 * F))                              # (4)
    s = math.sqrt(math.tan(b / 2) / math.tan((b - th0) / 2))
    e = (1 - sigma * s) / (1 + sigma * s)                                     # (5)
    al = 2 * math.atan((e + 1) / (e - 1) * math.tan(b / 2))                   # (6)
    the = -sigma * (2 * math.atan((1 - e) / (1 + e) * math.tan((thU - b) / 2)) - al)   # (7)
    q = lambda t: (e * e - 1) / (e * math.cos(b - t) + 1)
    a = -sigma * Dsx / (q(thU) * math.sin(b - thU) / 1 - q(thL) * math.sin(b - thL))    # (18)
    f = a * e                                                                 # (15)
    Ls = a * (2 + q(th0))                                                     # (8)
    Lm = -a * q(th0) - h / math.sin(th0)                                      # (9)
    df_mr = h - Dm / 2 + 2 * f * math.sin(b)                                  # (10)
    sm, sp = (sigma - 1) / 2, (sigma + 1) / 2
    dsr_mr = h - Dm / 2 - a * sm * q(thU) * math.sin(thU) + a * sp * q(thL) * math.sin(thL)        # (11)
    Lt = (-a * sp * q(thL) * math.cos(thL) + a * sm * q(thU) * math.cos(thU)
          - (2 * h - Dm) ** 2 / (16 * F) + F)                                 # (12)
    Ht = h + Dm / 2 - a * sm * q(thL) * math.sin(thL) + a * sp * q(thU) * math.sin(thU)            # (13)
    OP1, OP2 = -sigma * a * q(thL), -sigma * a * q(thU)                       # (33), (34)
    F0P1, F0P2 = 2 * a - sigma * OP1, 2 * a - sigma * OP2                     # (30)  # noqa: F841 (documents the equation)
    # (38) pairs ||F0P1|| with alpha + theta_e, which holds for the Gregorian (the sub inverts the rays) but not
    # the Cassegrain (Table 5 Nos. 1 and 3 are then 15% off). Using the rim radius rho(phi) of Sec. 3.2 at
    # phi = 0 and pi reproduces all four examples.
    rho = lambda ph: a * (e * e - 1) / (e * (-math.sin(al) * math.sin(the) * math.cos(ph) + math.cos(al) * math.cos(the)) - 1)
    xC = (rho(0.0) * math.sin(al + the) + rho(math.pi) * math.sin(al - the)) / 2
    # Eq. 38 is printed with -a; the sub surface of Sec. 3.2 (z = a sqrt(1 + r^2/(f^2 - a^2)) - f) and all four
    # Table 5 values need +a, so the printed sign is taken as a typo.
    zC = a * math.sqrt(1 + xC * xC / (f * f - a * a)) - f
    Dsy = max(2 * a * (e * e - 1) * math.sin(the) * math.sin(p)
              / (e * (-math.sin(al) * math.sin(the) * math.cos(p) + math.cos(al) * math.cos(the)) - 1)
              for p in [2 * math.pi * k / 7200 for k in range(7201)])        # (39)
    return dict(theta0=th0 / D2R, thetaU=thU / D2R, thetaL=thL / D2R, theta_e=the / D2R, e=e, a=a, f=f, Dsy=Dsy,
                alpha=al / D2R, Ls=Ls, Lm=Lm, dsr_mr=dsr_mr, df_mr=df_mr, Lt=Lt, Ht=Ht, xC=xC, zC=zC,
                OP1=OP1, OP2=OP2, OP0=-sigma * a * q(th0))


class GaussianFeed:
    """Granet's theoretical feed: power pattern 10^(-T/10 (theta/theta_e)^2), co-polar only, duck-typed for
    OffsetGregorian (th in degrees, co = field samples, total = integral of |co|^2 sin(theta) dtheta)."""
    def __init__(self, theta_e_deg, taper_db=12.0, dth=0.02):
        self.th = [i * dth for i in range(int(180 / dth) + 1)]
        self.co = [10 ** (-taper_db / 20 * (t / theta_e_deg) ** 2) for t in self.th]
        self.total = sum(abs(c) ** 2 * math.sin(t * D2R) for c, t in zip(self.co, self.th)) * dth * D2R
        self.pc, self.theta_e = 0.0, theta_e_deg

    def co_pow(self, th):
        return 10 ** (-1.2 * (math.degrees(th) / self.theta_e) ** 2) / self.total


def build_ours(ex, g, lam, fp=None):
    """Our OffsetGregorian with Granet's main dish and sub (e, beta = g, f = c), all in metres."""
    p = TABLE5[ex]
    psie = (g["thetaL"] - g["thetaU"]) / 2           # half-angle of the main-rim cone from the focus
    og.PSIE_MAIN = psie
    D, clear = p["Dm"] * lam, (p["h"] - p["Dm"] / 2) * lam
    o = og.OffsetGregorian(D, clear, g["e"], p["beta"], g["f"] * lam, fp, p["sigma"])
    return o, psie


def compare_geometry(ex, lam):
    p, g = TABLE5[ex], granet_option1(**{k: TABLE5[ex][k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
    o, psie = build_ours(ex, g, lam)
    O = o.F                                                 # Granet's origin is the main focus
    G = lambda P: tuple((P[i] - O[i]) / lam for i in range(3))
    b, al = p["beta"] * D2R, g["alpha"] * D2R
    zf_granet = (math.sin(al + b), 0.0, math.cos(al + b))    # feed axis: z_f = R_y(beta) R_y(alpha) z
    ang = lambda u, v: math.degrees(math.acos(max(-1.0, min(1.0, dot(unit(u), unit(v))))))
    # central ray: feed axis -> sub (P0) -> main (Q0)
    t = o.ray(0.0, 0.0)
    from reflector_design.beamdesign.em import add, mul
    d = o.feed_axis
    w = sub(o.Fp, o.F)
    # P0 on the sub along the feed axis from Fp: |X-F| + |X-Fp| = 2a or |X-Fp| - |X-F| = 2a give the same t
    tt = (4 * o.a ** 2 - dot(w, w)) / (4 * o.a + 2 * dot(d, w))
    P0 = add(o.Fp, mul(d, tt))
    Ls = tt / lam
    Q0x = t[0] / lam
    zq0 = (p["h"] * lam) ** 2 / (4 * o.f)
    Lm = math.dist(P0, (p["h"] * lam, 0.0, zq0)) / lam
    rim = [G(P) for P in o.rim]
    # P1 / P2: rim points in the plane of symmetry for the lower / upper main-rim rays (theta_L / theta_U);
    # the Gregorian sub inverts the rays, so its P1 has the larger x
    sym = sorted((r for r in rim if abs(r[1]) < 1e-9), key=lambda r: r[0])
    P1, P2 = (sym[-1], sym[0]) if p["sigma"] > 0 else (sym[0], sym[-1])
    # projected sub aperture on the (x_sr, y_sr) plane (z_sr = sub axis, rotated beta from the main axis)
    xs_ax = (math.cos(b), 0.0, -math.sin(b))
    px = [dot(r, xs_ax) for r in rim]
    py = [r[1] for r in rim]
    Dsx, Dsy = max(px) - min(px), max(py) - min(py)
    xC = 0.5 * (max(px) + min(px))
    G1 = dict(theta_e=math.degrees(o.theta_e), circ_err=math.degrees(o.circ_err),
              feed_axis_err=ang(o.feed_axis, zf_granet), Ls=Ls, Lm=Lm, Q0x_minus_h=Q0x - p["h"],
              Dsx=Dsx, Dsy=Dsy, xC=xC, F=o.f / lam, P1=P1, P2=P2,
              df_mr=(p["h"] - p["Dm"] / 2) - G(o.Fp)[0],
              dsr_mr=(p["h"] - p["Dm"] / 2) - max(r[0] for r in rim))
    return p, g, o, G1, psie


def solve_like_make(ex, lam):
    """Given Granet's main dish and theta_e: ((e, beta) from the closed-form solve make() uses,
    (e, beta) from the numerical circular-cone search it replaced)."""
    p = TABLE5[ex]
    g = granet_option1(**{k: p[k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
    og.PSIE_MAIN = (g["thetaL"] - g["thetaU"]) / 2
    D, clear = p["Dm"] * lam, (p["h"] - p["Dm"] / 2) * lam
    target, sg = g["theta_e"], p["sigma"]
    closed = og.mizugutch_solve(D, clear, target, sg)

    def theta_err(e):
        gg = og._circular_tilt(D, clear, e, None, lo=1.0, hi=30.0, sigma=sg)
        o = og.OffsetGregorian(D, clear, e, gg, 0.1, None, sg)
        return math.degrees(o.theta_e) - target, gg
    lo, hi = (0.2, 0.8) if sg > 0 else (1.2, 4.0)
    flo = theta_err(lo)[0]
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        fm = theta_err(mid)[0]
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    e = 0.5 * (lo + hi)
    return closed, (e, theta_err(e)[1])


def gain_dbi(ex, lam):
    """GO gain, uniform-aperture gain, and the Table 8-4 sub diffraction loss our loss budget would charge
    (same call as offset_gregorian.evaluate: our sub size Ds_major, f_eff from the feed cone, 12 dB taper)."""
    from reflector_design.beamdesign.losses import diffraction_loss
    p = TABLE5[ex]
    g = granet_option1(**{k: p[k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
    fp = GaussianFeed(g["theta_e"])
    o, _ = build_ours(ex, g, lam, fp)
    s = o.aperture_integral()
    feff = 1 / (4 * math.tan(math.radians(g["theta_e"]) / 2))
    dl = diffraction_loss(o.Ds_major, feff, 12.0, "Gregorian (ellipsoid)" if p["sigma"] > 0 else "cassegrain")
    return (10 * math.log10(4 * math.pi / lam ** 2 * abs(s) ** 2), 10 * math.log10((math.pi * p["Dm"]) ** 2),
            dl["loss_db"], o.Ds_major / lam)


def main():
    lam = em.cfg.lam
    print("1. Granet Appendix A (Option 1) vs Table 5 (max relative error over all 17 outputs)")
    for ex, p in TABLE5.items():
        g = granet_option1(**{k: p[k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
        errs = {k: abs(g[k] - v) / max(abs(v), 1e-9) for k, v in p["out"].items()}
        k = max(errs, key=errs.get)
        print("   Example %d (%s): worst %s %.2e" % (ex, "Gregorian" if p["sigma"] > 0 else "Cassegrain", k, errs[k]))
    psie_saved = og.PSIE_MAIN
    try:
        for ex in (1, 2, 3, 4):
            p, g, o, G1, psie = compare_geometry(ex, lam)
            out = p["out"]
            print("\n2. Example %d (%s): our OffsetGregorian(sigma = %+d) with Granet's e = %.6f, beta = %.4f deg, "
                  "f = %.4f lambda (main rim cone %.4f deg)" % (ex, KIND[p["sigma"]], p["sigma"], g["e"], p["beta"], g["f"], psie))
            rows = [("main focal length F (lambda)", G1["F"], p["F"]),
                    ("feed cone theta_e (deg)", G1["theta_e"], out["theta_e"]),
                    ("feed-cone non-circularity (deg)", G1["circ_err"], 0.0),
                    ("feed axis vs Granet z_f (deg)", G1["feed_axis_err"], 0.0),
                    ("central ray hits aperture centre: Q0x - h (lambda)", G1["Q0x_minus_h"], 0.0),
                    ("Ls (lambda)", G1["Ls"], out["Ls"]), ("Lm (lambda)", G1["Lm"], out["Lm"]),
                    ("Ds_x projected (lambda)", G1["Dsx"], p["Dsx"]), ("Ds_y (lambda)", G1["Dsy"], out["Dsy"]),
                    ("C_sr x (lambda)", G1["xC"], out["xC"]),
                    ("d_f-mr (lambda)", G1["df_mr"], out["df_mr"]), ("d_sr-mr (lambda)", G1["dsr_mr"], out["dsr_mr"])]
            for name, ours, ref in rows:
                print("   %-52s ours %11.5f   Granet %11.5f   diff %9.2e" % (name, ours, ref, ours - ref))
            P1g = (p["sigma"] * g["OP1"] * math.sin(out["thetaL"] * D2R), p["sigma"] * g["OP1"] * math.cos(out["thetaL"] * D2R))
            P2g = (p["sigma"] * g["OP2"] * math.sin(out["thetaU"] * D2R), p["sigma"] * g["OP2"] * math.cos(out["thetaU"] * D2R))
            for nm, P, Pg in (("P1", G1["P1"], P1g), ("P2", G1["P2"], P2g)):
                print("   sub rim %s (x, z) lambda: ours (%.4f, %.4f)  Granet Table 2 (%.4f, %.4f)"
                      % (nm, P[0], P[2], Pg[0], Pg[1]))
        print()
        for ex in (1, 2, 3, 4):
            g = granet_option1(**{k: TABLE5[ex][k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
            (ec, bc), (en, bn) = solve_like_make(ex, lam)
            print("3. Example %d, theta_e %.4f deg: closed form e %.6f beta %.4f; numerical circular-cone search "
                  "e %.6f beta %.4f; Granet e %.6f beta %.4f" % (ex, g["theta_e"], ec, bc, en, bn, g["e"], TABLE5[ex]["beta"]))
        print()
        for ex in (1, 2, 3, 4):
            gd, gmax, dl, ds = gain_dbi(ex, lam)
            print("4. Example %d: GO gain with Gaussian -12 dB feed %.2f dBi (aperture efficiency %.1f%%); minus "
                  "Table 8-4 sub diffraction %.2f dB (sub %.1f lambda) = %.2f dBi; Granet PO %.1f dBi"
                  % (ex, gd, 100 * 10 ** ((gd - gmax) / 10), dl, ds, gd - dl, TABLE5[ex]["gain"]))
    finally:
        og.PSIE_MAIN = psie_saved


if __name__ == "__main__":
    main()
