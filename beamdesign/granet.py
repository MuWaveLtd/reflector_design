"""Classical offset Cassegrain / Gregorian geometry in closed form (Granet 2002).

C. Granet, "Designing Classical Offset Cassegrain or Gregorian Dual-Reflector Antennas from Combinations of
Prescribed Geometric Parameters", IEEE Antennas Propag. Mag. 44(3), June 2002, pp. 114-123.

The antenna is fully described by 21 parameters (Granet Table 1). Five of them are prescribed (Table 3, twelve
options, always including Dm and beta) and the other 16 follow in closed form from Appendix A (Eqs. 1-39) in the
order of Tables 4a/4b. Every design satisfies the Mizugutch condition (no cross-polarisation in GO, no CP squint).

Conventions (Granet Sec. 2): coordinates (O, x, y, z) with O the main focus, main reflector
z = (x^2 + y^2)/(4F) - F with its circular aperture centred on x = h; angles positive counter-clockwise about y
(theta_0, theta_U, theta_L < 0 for the main reflector), theta_e > 0; sigma = -1 Cassegrain (hyperboloid sub),
+1 Gregorian (ellipsoid sub). Lengths are in any consistent unit; angles here are in degrees.

Two corrections to the printed Eq. 38 (sub-aperture centre C_sr), both checked against all four Table 5 examples:
z_Csr takes +a (as the sub surface of Sec. 3.2), not -a; and x_Csr is evaluated with the rim radius rho(phi) of
Sec. 3.2 at phi = 0 and pi, because the printed pairing of ||F0P1|| with alpha + theta_e only holds for the
Gregorian. Eq. 14 (Ht = Dm + d_sr-mr + Ds_x cos(beta)) is not used: it disagrees with Eq. 13 and Table 5 by
about 0.6 lambda, and the procedures of Tables 4a/4b use Eq. 13.
"""
import math

D2R = math.pi / 180
CASSEGRAIN, GREGORIAN = -1, 1

# Table 3: the five prescribed parameters of each option
OPTIONS = {
    1: ("Dm", "F", "h", "Dsx", "beta"),
    2: ("Dm", "F", "h", "Ls", "beta"),
    3: ("Dm", "F", "h", "df_mr", "beta"),
    4: ("Dm", "F", "h", "Lt", "beta"),
    5: ("Dm", "F", "h", "Ht", "beta"),
    6: ("Dm", "F", "h", "dsr_mr", "beta"),
    7: ("Dm", "theta0", "df_mr", "Ls", "beta"),
    8: ("Dm", "theta0", "theta_e", "Ls", "beta"),
    9: ("Dm", "theta0", "theta_e", "Dsx", "beta"),
    10: ("Dm", "theta0", "theta_e", "dsr_mr", "beta"),
    11: ("Dm", "theta0", "theta_e", "Lt", "beta"),
    12: ("Dm", "theta0", "theta_e", "Ht", "beta"),
}
PARAMETERS = ("Dm", "F", "h", "theta0", "thetaU", "thetaL", "beta", "theta_e", "e", "a", "f", "Dsx", "Dsy", "alpha",
              "Ls", "Lm", "dsr_mr", "df_mr", "Lt", "Ht", "xC", "zC")
DESCRIPTIONS = dict(
    Dm="main-reflector aperture diameter (projected on the xy plane)", F="main-reflector focal length",
    h="main-reflector offset (aperture centre Q0 from the z axis)", theta0="offset angle of the main reflector",
    thetaU="offset angle of the top of the main reflector", thetaL="offset angle of the bottom of the main reflector",
    beta="tilt between the sub axis z_sr and the main axis z_mr", theta_e="feed half-angle to the sub edge",
    e="sub eccentricity", a="sub surface parameter", f="half the interfocal distance (f = a e)",
    Dsx="sub aperture, axis parallel to x_sr (rim projected on the plane normal to the sub axis)",
    Dsy="sub aperture, axis parallel to y_sr", alpha="tilt between the feed axis z_f and the sub axis z_sr",
    Ls="feed phase centre F0 to the sub along the central ray", Lm="sub to the main reflector along the central ray",
    dsr_mr="min. distance along x between the sub edges and the main-reflector lower edge Q1",
    df_mr="min. distance along x between the feed F0 and the main-reflector lower edge Q1",
    Lt="max. length (along z) of the two-reflector combination", Ht="max. height (along x) of the combination",
    xC="sub-aperture centre C_sr, x in the sub coordinate system", zC="sub-aperture centre C_sr, z in the sub system")


def _q(e, b, t):
    return (e * e - 1) / (e * math.cos(b - t) + 1)


def mizugutch(sigma, beta_deg, theta0_deg):
    """Eqs. 5 and 6: sub eccentricity e and feed tilt alpha (deg) for a sub tilt beta and main offset theta0."""
    b, t0 = beta_deg * D2R, theta0_deg * D2R
    s = math.sqrt(math.tan(b / 2) / math.tan((b - t0) / 2))
    e = (1 - sigma * s) / (1 + sigma * s)
    alpha = 2 * math.atan((e + 1) / (e - 1) * math.tan(b / 2))
    return e, alpha / D2R


def theta_e_of(sigma, e, alpha_deg, beta_deg, thetaU_deg):
    """Eq. 7: feed half-angle to the sub edge (deg)."""
    b, al = beta_deg * D2R, alpha_deg * D2R
    return -sigma * (2 * math.atan((1 - e) / (1 + e) * math.tan((thetaU_deg * D2R - b) / 2)) - al) / D2R


def main_angles(Dm, F, h):
    """Eqs. 1, 2, 4: theta0, thetaU, thetaL (deg)."""
    return (-2 * math.atan(h / (2 * F)) / D2R, -2 * math.atan((2 * h + Dm) / (4 * F)) / D2R,
            -2 * math.atan((2 * h - Dm) / (4 * F)) / D2R)


def solve_beta(sigma, Dm, F, h, theta_e_deg, lo=0.05, hi=89.0, n=600):
    """beta (deg) giving the feed half-angle theta_e for a prescribed main reflector (Dm, F, h): the closed-form
    counterpart of a numerical Mizugutch search (Eqs. 1-2, 5-7 with a 1-D root in beta). Returns the root whose
    sub is physical (Gregorian 0 < e < 1, Cassegrain e > 1) with the smallest beta, or None."""
    t0, tU, _ = main_angles(Dm, F, h)

    def err(b):
        try:
            e, al = mizugutch(sigma, b, t0)
        except (ValueError, ZeroDivisionError):
            return None
        if not (0 < e < 1 if sigma > 0 else e > 1):
            return None
        return theta_e_of(sigma, e, al, b, tU) - theta_e_deg
    bs = [lo + (hi - lo) * i / n for i in range(n + 1)]
    vals = [err(b) for b in bs]
    for b1, b2, f1, f2 in zip(bs, bs[1:], vals, vals[1:]):
        if f1 is None or f2 is None or (f1 > 0) == (f2 > 0):
            continue
        for _ in range(80):
            bm = 0.5 * (b1 + b2)
            fm = err(bm)
            if fm is None:
                break
            if (fm > 0) == (f1 > 0):
                b1, f1 = bm, fm
            else:
                b2 = bm
        return 0.5 * (b1 + b2)
    return None


def design(sigma, option, **given):
    """All 21 Granet parameters from the five prescribed ones of an option (Table 3). Angles in degrees.
    Raises ValueError (with the offending parameters) for a non-physical design (Granet Sec. 4: F, e, a, f, Dsx,
    Dsy, Ht, Lt, Ls, Lm and h must be positive)."""
    if sigma not in (CASSEGRAIN, GREGORIAN):
        raise ValueError("sigma must be -1 (Cassegrain) or +1 (Gregorian)")
    if option not in OPTIONS:
        raise ValueError("option must be 1-12")
    need = OPTIONS[option]
    missing = [k for k in need if k not in given]
    if missing:
        raise ValueError("option %d needs %s" % (option, ", ".join(need)))
    p = dict((k, float(given[k])) for k in need)
    Dm, beta = p["Dm"], p["beta"]
    b = beta * D2R
    sm, sp = (sigma - 1) / 2, (sigma + 1) / 2
    if option <= 6:
        F, h = p["F"], p["h"]
        th0, thU, thL = main_angles(Dm, F, h)                                   # (1), (2), (4)
        e, al = mizugutch(sigma, beta, th0)                                     # (5), (6)
        the = theta_e_of(sigma, e, al, beta, thU)                               # (7)
    else:
        th0 = p["theta0"]
        e, al = mizugutch(sigma, beta, th0)                                     # (5), (6)
    t0 = th0 * D2R
    q0 = _q(e, b, t0)
    if option == 7:
        a = p["Ls"] / (2 + q0)                                                  # (8) solved for a, i.e. (22)
        f = a * e                                                               # (15)
        h = p["df_mr"] + Dm / 2 - 2 * f * math.sin(b)                           # (24)
        F = h / (2 * math.tan(-t0 / 2))                                         # (25)
        _, thU, thL = main_angles(Dm, F, h)                                     # (2), (4)
        the = theta_e_of(sigma, e, al, beta, thU)                               # (7)
    elif option >= 8:
        the = p["theta_e"]
        thU = (2 * math.atan((1 + e) / (1 - e) * math.tan((al * D2R - sigma * the * D2R) / 2)) + b) / D2R   # (3)
        tU = thU * D2R
        F = Dm / (4 * (math.tan(-tU / 2) - math.tan(-t0 / 2)))                  # (26)
        h = 2 * F * math.tan(-t0 / 2)                                           # (23)
        thL = -2 * math.atan((2 * h - Dm) / (4 * F)) / D2R                      # (4)
    tU, tL = thU * D2R, thL * D2R
    qU, qL = _q(e, b, tU), _q(e, b, tL)
    if option != 7:
        if "Dsx" in p:
            a = -sigma * p["Dsx"] / (qU * math.sin(b - tU) - qL * math.sin(b - tL))              # (18)
        elif "Ls" in p:
            a = p["Ls"] / (2 + q0)                                                               # (22)
        elif "df_mr" in p:
            a = (p["df_mr"] - h + Dm / 2) / (2 * math.sin(b)) / e                                # (16), (17)
        elif "Lt" in p:
            a = ((p["Lt"] + (2 * h - Dm) ** 2 / (16 * F) - F)
                 / (sm * qU * math.cos(tU) - sp * qL * math.cos(tL)))                            # (19)
        elif "Ht" in p:
            a = (p["Ht"] - h - Dm / 2) / (sp * qU * math.sin(tU) - sm * qL * math.sin(tL))       # (20)
        else:
            a = (p["dsr_mr"] - h + Dm / 2) / (sp * qL * math.sin(tL) - sm * qU * math.sin(tU))   # (21)
        f = a * e                                                                                # (15)
    Dsx = -sigma * a * (qU * math.sin(b - tU) - qL * math.sin(b - tL))                           # (27)
    Ls = a * (2 + q0)                                                                            # (8)
    Lm = -a * q0 - h / math.sin(t0)                                                              # (9)
    df_mr = h - Dm / 2 + 2 * f * math.sin(b)                                                     # (10)
    dsr_mr = h - Dm / 2 - a * sm * qU * math.sin(tU) + a * sp * qL * math.sin(tL)                # (11)
    Lt = -a * sp * qL * math.cos(tL) + a * sm * qU * math.cos(tU) - (2 * h - Dm) ** 2 / (16 * F) + F   # (12)
    Ht = h + Dm / 2 - a * sm * qL * math.sin(tL) + a * sp * qU * math.sin(tU)                    # (13)
    ale, te = al * D2R, the * D2R

    def rho(ph):                                    # Sec. 3.2: feed-to-rim distance along the cone at azimuth phi
        den = e * (-math.sin(ale) * math.sin(te) * math.cos(ph) + math.cos(ale) * math.cos(te)) - 1
        r = a * (e * e - 1) / den if abs(den) > 1e-12 else -1.0
        if not r > 0:
            raise ValueError("non-physical design (Granet Sec. 3.2): the feed cone reaches the sub's asymptote, so "
                             "the rim is not a closed ellipse")
        return r
    xC = (rho(0.0) * math.sin(ale + te) + rho(math.pi) * math.sin(ale - te)) / 2                 # (38), corrected
    zC = a * math.sqrt(1 + xC * xC / (f * f - a * a)) - f                                        # (38), corrected sign
    Dsy = 2 * _max_on(lambda ph: rho(ph) * math.sin(te) * math.sin(ph), 0.0, math.pi)            # (39)
    out = dict(Dm=Dm, F=F, h=h, theta0=th0, thetaU=thU, thetaL=thL, beta=beta, theta_e=the, e=e, a=a, f=f,
               Dsx=Dsx, Dsy=Dsy, alpha=al, Ls=Ls, Lm=Lm, dsr_mr=dsr_mr, df_mr=df_mr, Lt=Lt, Ht=Ht, xC=xC, zC=zC,
               sigma=sigma, option=option)
    bad = [k for k in ("F", "e", "a", "f", "Dsx", "Dsy", "Ht", "Lt", "Ls", "Lm", "h") if not out[k] > 0]
    if (sigma > 0 and not e < 1) or (sigma < 0 and not e > 1):
        bad.append("e (%s needs %s)" % ("Gregorian" if sigma > 0 else "Cassegrain", "e < 1" if sigma > 0 else "e > 1"))
    if bad:
        raise ValueError("non-physical design (Granet Sec. 4): %s" % ", ".join(bad))
    return out


POINT_DESCRIPTIONS = dict(
    F0="feed phase centre (second focus of the sub)", P0="sub point on the central ray (feed axis)",
    P1="sub rim point feeding the main reflector's lower edge Q1", P2="sub rim point feeding the upper edge Q2",
    Q0="main-reflector point on the central ray (aperture centre)", Q1="main-reflector lower edge",
    Q2="main-reflector upper edge", R0="central ray on the reference plane in front of the main reflector",
    R1="lower-edge ray on the reference plane", R2="upper-edge ray on the reference plane")
POINT_ORDER = ("F0", "P0", "P1", "P2", "Q0", "Q1", "Q2", "R0", "R1", "R2")


def points(g):
    """Table 2: F0, Q0..Q2, R0..R2 and P0..P2 in the main coordinate system (x, z; y = 0)."""
    s, F, h, Dm, b = g["sigma"], g["F"], g["h"], g["Dm"], g["beta"] * D2R
    e, a = g["e"], g["a"]
    OP = lambda t: -s * a * _q(e, b, t * D2R)                                   # (32)-(34)
    zQ = lambda x: x * x / (4 * F) - F
    zp = max(0.0, zQ(h), zQ(h - Dm / 2), zQ(h + Dm / 2))
    P = lambda t: (s * OP(t) * math.sin(t * D2R), s * OP(t) * math.cos(t * D2R))
    return dict(F0=(-2 * g["f"] * math.sin(b), -2 * g["f"] * math.cos(b)), Q0=(h, zQ(h)), Q1=(h - Dm / 2, zQ(h - Dm / 2)),
                Q2=(h + Dm / 2, zQ(h + Dm / 2)), R0=(h, zp), R1=(h - Dm / 2, zp), R2=(h + Dm / 2, zp),
                P0=P(g["theta0"]), P1=P(g["thetaL"]), P2=P(g["thetaU"]))


def _max_on(fn, lo, hi):
    """Maximum of a smooth unimodal-on-[lo, hi] function: a grid then golden-section refinement."""
    xs = [lo + (hi - lo) * i / 180 for i in range(181)]
    i = max(range(len(xs)), key=lambda k: fn(xs[k]))
    a, b = xs[max(0, i - 1)], xs[min(len(xs) - 1, i + 1)]
    gr = (math.sqrt(5) - 1) / 2
    for _ in range(60):
        c, d = b - gr * (b - a), a + gr * (b - a)
        if fn(c) > fn(d):
            b = d
        else:
            a = c
    return fn(0.5 * (a + b))


def table(g, unit="", digits=5):
    """[(parameter, value, description)] rows for reports (angles in degrees)."""
    rows = []
    for k in PARAMETERS:
        v = g[k]
        ang = k in ("theta0", "thetaU", "thetaL", "beta", "theta_e", "alpha")
        rows.append((k, round(v, digits), ("deg" if ang else ("" if k == "e" else unit)), DESCRIPTIONS[k]))
    return rows


def _main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(prog="python -m beamdesign.granet",
                                 description="Granet (2002) closed-form offset Cassegrain / Gregorian design: give an "
                                             "option (1-12) and its five parameters (lengths in any unit, angles in deg).")
    ap.add_argument("--type", choices=("cassegrain", "gregorian"), required=True)
    ap.add_argument("--option", type=int, required=True, choices=range(1, 13))
    for k in ("Dm", "F", "h", "theta0", "theta_e", "beta", "Dsx", "Ls", "df_mr", "dsr_mr", "Lt", "Ht"):
        ap.add_argument("--" + k, type=float)
    args = ap.parse_args(argv)
    given = {k: getattr(args, k) for k in OPTIONS[args.option] if getattr(args, k) is not None}
    try:
        g = design(CASSEGRAIN if args.type == "cassegrain" else GREGORIAN, args.option, **given)
    except ValueError as exc:
        ap.error(str(exc))
    for k, v, u, d in table(g):
        print("%-8s %14.6f %-4s %s" % (k, v, u, d))


if __name__ == "__main__":
    _main()
