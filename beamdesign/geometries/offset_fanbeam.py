"""Offset fan-beam reflector: an elongated (elliptical-rim) offset paraboloid with a doubly curved correction,
fed by an elliptical-beam circularly polarised feed (Milligan Sec. 8-20.3, "Doubly curved reflector for shaped
beams": a pencil beam in one plane, a shaped beam in the other, from a single feed).

Why: a long, thin rectenna (1 x 5 m, 1 x 25.5 m) wants a spot that is narrow ACROSS the strip and long ALONG it.
A round dish makes a round spot, so most of the power falls beside the strip. Here the projected aperture is
an ellipse D_across x D_along (aspect = D_across / D_along >= 1): the long aperture dimension narrows the spot
across the strip, the short one spreads it along. On top of the paraboloid, an optional quadratic surface
correction along the strip (in waves of edge path) adds a cylindrical (astigmatic) defocus that spreads the spot
along it (Milligan Sec. 8-4 defocus, applied in one plane). It is NOT the full Sec. 8-20.3 GO synthesis of a
shaped central curve (that would give a flat-topped beam), and because the path change is dz (1 + cos), it also
slightly refocuses the across-strip plane. Focus control is the feed slide along its axis (both planes).

Feed: an idealised CP feed with an elliptical power pattern U = C cos^q(phi)(theta), q(phi) = q_x cos^2 phi +
q_y sin^2 phi (the cosine-power model of Balanis Sec. 15.4.1), q_x and q_y set so the feed pattern is `taper`
dB down at the rim in each principal plane. Such fan-beam CP feeds exist (e.g. the 4 x 4 sequentially rotated
array of Lee et al., Sensors 26, 1301, 2026, with 28 x 12-14.5 deg HPBW feeding an f/D 0.8 offset reflector), but
the feed itself is NOT designed here: the build sheet gives its required beamwidths and gain.

Aperture field: GO (as the offset paraboloid, Milligan Eq. 8-37 geometry): amplitude sqrt(U)/rho, phase from the
exact path feed -> surface -> aperture plane; the small surface correction changes the path (aperture-method
approximation, as for defocusing, Sec. 8-4). CP squint: Eq. 8-48 as for the offset paraboloid."""
import math
import numpy as np
from .. import em
from ..nearfield import Rectenna
from . import offset
from .offset import offset_design, max_clearance
from .common import (mm, both, loss_items, WALL, CLEARANCE_MARGIN as MARGIN, evaluate_adapter, describe_result,
                     near_field_frame)

PSI_E, TAPER, ASPECT, ASTIG = 32.0, 14.0, 2.0, 0.0
NMAX = 160          # aperture cells along the long axis
NMIN = 24           # at least this many across the short axis
ASTIG_STEPS = (-1.0, 1.0, 2.0, 3.0)    # stage-2 surface corrections tried (waves of edge path)


class EllipticalFeed:
    """Idealised CP feed, U(theta, phi) = C cos^q(phi) theta (theta < 90 deg), normalised to 1 W:
    integral U dOmega = 1  ->  C = 1 / integral_0^2pi dphi / (q(phi) + 1)."""

    def __init__(self, th_x, th_y, taper_db):
        T = abs(taper_db)
        self.taper = T
        self.th_x, self.th_y = th_x, th_y
        self.q_x = T / (-10 * math.log10(math.cos(th_x)))
        self.q_y = T / (-10 * math.log10(math.cos(th_y)))
        n = 720
        s = sum(1.0 / (self.q(2 * math.pi * (i + 0.5) / n) + 1) for i in range(n)) * 2 * math.pi / n
        self.C = 1.0 / s
        self.pc = 0.0                        # phase centre at the focus by construction
        g = 4 * math.pi * self.C
        self.a = em.cfg.lam / (2 * math.pi) * math.sqrt(g / 0.75)     # nominal radiating size (drawing)
        # half-size in the offset plane from the Gaussian waist of that plane's beam (w0 = lambda sqrt(q) / 2 pi)
        self.a_x = max(self.a, 1.5 * em.cfg.lam * math.sqrt(self.q_x) / (2 * math.pi))
        self.S = None

    def q(self, phi):
        c2 = math.cos(phi) ** 2
        return self.q_x * c2 + self.q_y * (1 - c2)

    def U(self, theta, phi):
        if theta >= math.pi / 2:
            return 0.0
        return self.C * math.cos(theta) ** self.q(phi)

    def gain_dbic(self):
        return 10 * math.log10(4 * math.pi * self.C)

    def hpbw_deg(self):
        f = lambda q: 2 * math.degrees(math.acos(0.5 ** (1 / q)))
        return f(self.q_x), f(self.q_y)

    def co_pow(self, theta):                 # axisymmetric average (used only by generic helpers)
        return 2 * math.pi * self.C * math.cos(theta) ** (0.5 * (self.q_x + self.q_y)) if theta < math.pi / 2 else 0.0


class FanbeamReflector:
    def __init__(self, Dx, Dy, clearance, psi_e_deg, astig_waves, along):
        self.g = offset_design(Dx, clearance, psi_e_deg)
        self.Dx, self.Dy = Dx, Dy
        self.D = math.sqrt(Dx * Dy)          # equivalent diameter: pi D^2 / 4 = elliptical aperture area
        self.area = math.pi * Dx * Dy / 4
        self.f, self.H = self.g["f"], self.g["H"]
        self.psi0 = self.g["psi0"]
        self.u = (math.sin(self.psi0), 0.0, -math.cos(self.psi0))
        self.ex = (math.cos(self.psi0), 0.0, math.sin(self.psi0))     # feed-frame x' (in the offset plane)
        self.astig, self.along = astig_waves, along
        self.s_edge = (Dx if along == "x" else Dy) / 2
        lam = em.cfg.lam
        self.c_ast = 0.5 * astig_waves * lam / self.s_edge ** 2       # dz = -c s^2: + waves spreads along the strip
        self.z_ap = max(self.surface_z(self.H + 0.5 * Dx * math.cos(t), 0.5 * Dy * math.sin(t))
                        for t in [2 * math.pi * i / 360 for i in range(360)])
        # rim half-angles from the feed axis in the two principal planes of the feed
        F = (0.0, 0.0, self.f)
        def ang(x, y):
            z = self.surface_z(x, y)
            v = (x - F[0], y, z - F[2])
            r = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
            return math.acos(max(-1.0, min(1.0, (v[0] * self.u[0] + v[2] * self.u[2]) / r)))
        self.th_x = math.radians(psi_e_deg)
        # across-plane rim angle: the rim point at feed azimuth 90 deg, i.e. where (P - F) . ex = 0
        def perp(t):
            x, y = self.H + 0.5 * Dx * math.cos(t), 0.5 * Dy * math.sin(t)
            z = self.surface_z(x, y)
            return (x - F[0]) * self.ex[0] + (z - F[2]) * self.ex[2], x, y
        lo, hi = 0.0, math.pi
        flo = perp(lo)[0]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            fm = perp(mid)[0]
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        _, xr, yr = perp(0.5 * (lo + hi))
        self.th_y = ang(xr, yr)

    def surface_z(self, x, y):
        s = (x - self.H) if self.along == "x" else y
        return (x * x + y * y) / (4 * self.f) - self.c_ast * s * s

    def max_slide(self, fp):
        x_lim = self.H - self.Dx / 2 - MARGIN
        return (x_lim - (getattr(fp, "a_x", fp.a) + WALL) * math.cos(self.psi0)) / self.u[0] - fp.pc

    def grid(self, scale=1):
        h = min(max(self.Dx, self.Dy) / NMAX, min(self.Dx, self.Dy) / NMIN) / scale
        nx, ny = max(4, int(math.ceil(self.Dx / h))), max(4, int(math.ceil(self.Dy / h)))
        xs = [self.H - self.Dx / 2 + (i + 0.5) * self.Dx / nx for i in range(nx)]
        ys = [-self.Dy / 2 + (j + 0.5) * self.Dy / ny for j in range(ny)]
        return xs, ys, self.Dx / nx, self.Dy / ny

    def aperture_field(self, fp, d=0.0, squint=True, scale=1):
        """GO aperture field (xs, ys, A, h) per W, feed slid d along its axis. The cells are square-equivalent:
        A carries the true cell area hx*hy through the returned h = sqrt(hx hy)."""
        k = em.cfg.k
        ky = k * math.sin(self.g["squint"]) if squint else 0.0
        xs, ys, hx, hy = self.grid(scale)
        Fd = (d * self.u[0], 0.0, self.f + d * self.u[2])
        ax, ay = self.Dx / 2, self.Dy / 2
        X, Y = np.meshgrid(np.array(xs), np.array(ys), indexing="ij")
        inside = ((X - self.H) / ax) ** 2 + (Y / ay) ** 2 <= 1.0
        S = (X - self.H) if self.along == "x" else Y
        Z = (X * X + Y * Y) / (4 * self.f) - self.c_ast * S * S
        vx, vy, vz = X - Fd[0], Y, Z - Fd[2]
        rho = np.sqrt(vx * vx + vy * vy + vz * vz)
        cu = (vx * self.u[0] + vz * self.u[2]) / rho
        th = np.arccos(np.clip(cu, -1.0, 1.0))
        px = (vx * self.ex[0] + vz * self.ex[2])
        ph = np.arctan2(vy, px)
        q = fp.q_x * np.cos(ph) ** 2 + fp.q_y * np.sin(ph) ** 2
        U = np.where(th < math.pi / 2, fp.C * np.clip(np.cos(th), 0.0, None) ** q, 0.0)
        A = np.sqrt(U) / rho * np.exp(-1j * k * (rho + self.z_ap - Z) - 1j * ky * Y)
        A = np.where(inside, A, 0j)
        return np.asarray(xs), np.asarray(ys), A, math.sqrt(hx * hy)


def strip_axes(spec):
    """Beam-plane axis along the rectenna strip ('x' or 'y') from its footprint in the first case. The aperture
    axes are tied to the beam-plane axes, so for a slant heading other than 0 or 90 deg the fan beam lies at an
    angle to the strip (see the warning in describe)."""
    rect = Rectenna.from_spec(spec)
    hx, hy = rect.half_extent(spec.cases()[0])
    return "x" if hx >= hy else "y"


def make(spec, D, choice=None):
    """choice = (psi_e, taper_dB, aspect, astig_waves). D = the LONG aperture dimension (across the strip);
    the short one, along the strip, is D / aspect."""
    psi_e, taper, aspect, astig = tuple(choice)[:4] if choice else (PSI_E, TAPER, ASPECT, ASTIG)
    if aspect < 1:
        raise RuntimeError("aspect must be >= 1")
    along = strip_axes(spec)
    D_along = D / aspect
    Dx, Dy = (D_along, D) if along == "x" else (D, D_along)
    def build(psi_x):
        # lower-rim clearance: room for the feed slide (3.86 lambda as the offset paraboloid), growing with the
        # aperture (2 % of its long side) because the elongated-aperture feeds are larger
        clearance = min(max(3.86 * em.cfg.lam, 0.02 * max(Dx, Dy)), 0.6 * max_clearance(Dx, psi_x))
        return FanbeamReflector(Dx, Dy, clearance, psi_x, astig, along)
    geo = build(psi_e)
    if Dy > Dx and geo.th_y > math.radians(psi_e):
        # wide axis across the offset plane: psi_e is the rim half-angle in that (wider) plane, so lengthen the focal
        # length by shrinking the offset-plane rim angle until the across-plane rim angle equals psi_e
        lo, hi = 2.0, psi_e
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if build(mid).th_y > math.radians(psi_e):
                hi = mid
            else:
                lo = mid
        geo = build(lo)
    if geo.th_y >= math.radians(80) or geo.th_x >= math.radians(80):
        raise RuntimeError("rim angle too wide for D = %.3g m, aspect %.3g" % (D, aspect))
    fp = EllipticalFeed(geo.th_x, geo.th_y, taper)
    return geo, fp, dict(theta0=psi_e, taper=taper, aspect=aspect, astig=astig, along=along, Dx=Dx, Dy=Dy,
                         clearance=geo.g["clearance"])


class Adapter(offset.Adapter):
    """The fan beam for core.evaluate: the offset dish's adapter (feed slide on offset.slide_grid, squint aim,
    'not aimed' column) with the elliptical aperture's own field, loss items, area and guard size."""
    slide_key = "feed_slide_mm"

    # ---- choice space: choice = (psi_e, taper_dB, aspect, astig_waves) (make). The feed is the idealised
    # elliptical-beam feed, so no horn size limit applies, and the search table is "feed_search" ----
    search_table_key = "feed_search"
    search_rows = staticmethod(lambda results, chosen, merit: search_table(results, chosen, merit))   # defined below

    @staticmethod
    def horn_of(choice):
        return None if choice is None else tuple(choice[:4])

    @classmethod
    def stage1(cls, spec, D, tried, merit):
        """Feed search, stage 1: edge taper x aspect at the middle rim angle, no surface correction."""
        ths = sorted(spec.horn_theta0_deg)
        th = ths[len(ths) // 2]
        return [(th, tp, a, 0.0) for tp in spec.horn_tapers_db for a in spec.fanbeam_aspects]

    @classmethod
    def stage2(cls, spec, D, tried, merit):
        """Around the best: every rim angle, the surface correction and taper +-2 dB."""
        th, tp, a, w = max(tried, key=merit)["choice"][:4]
        out = [(t, tp, a, w) for t in spec.horn_theta0_deg if abs(t - th) > 1e-9]
        out += [(th, tp, a, x) for x in ASTIG_STEPS if abs(x - w) > 1e-9]
        out += [(th, t, a, w) for t in (tp - 2.0, tp + 2.0) if 3.0 <= t <= 30.0]
        return out

    @classmethod
    def aperture_area(cls, spec, D, choice):
        """The D x D/aspect aperture (D the long side) for the tau floor."""
        return math.pi * D ** 2 / (4 * (choice or (PSI_E, TAPER, ASPECT, ASTIG))[2])

    def _loss_items(self):
        geo, spec = self.geo, self.spec
        # parent f/D in the offset plane
        return loss_items(spec, geo.f / (2 * (geo.H + geo.Dx / 2)), offset.NO_STATIONARY_POINT, feed="feed",
                          extra=[("feed support arm", 0.05, "nominal; outside the projected aperture"),
                                 ("feed cross-polarisation", 0.0, "idealised CP feed (cos^q pattern): a real fan-beam "
                                  "CP feed adds its own cross-pol loss (an array feed: typically 0.1-0.3 dB)")])

    def _area(self):
        return self.geo.area                        # the ellipse pi Dx Dy / 4

    def _guard_D(self):
        return max(self.geo.Dx, self.geo.Dy)

    def _no_slide_msg(self):
        return ("the feed (%.0f mm) would sit in the reflected beam: lower-rim clearance %.0f mm too small"
                % (2e3 * self.fp.a, 1e3 * self.geo.g["clearance"]))

    def _aperture(self, d, fct=1, squint=True):
        return self.geo.aperture_field(self.fp, d, squint=squint, scale=fct)


adapter = Adapter     # adapter(spec, geo, fp, info, distances=None): the core.Adapter of this design


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table: the best feed slide per case (core.evaluate over offset.slide_grid)."""
    return evaluate_adapter(Adapter(spec, geo, fp, info, distances), spec, distances, keep_profiles)


def describe(spec, geo, fp, info, ev):
    g, u = geo.g, geo.u
    hx, hy = fp.hpbw_deg()
    variables = [
        ("Dx", "%.4fmm" % mm(geo.Dx), "projected aperture, offset-plane axis (x)"),
        ("Dy", "%.4fmm" % mm(geo.Dy), "projected aperture, across the offset plane (y)"),
        ("f", "%.4fmm" % mm(geo.f), "parent focal length"),
        ("H", "%.4fmm" % mm(geo.H), "aperture-centre offset"),
        ("cast", "%.6e" % (geo.c_ast * 1e-3), "doubly curved correction coefficient (1/mm): Z -= cast*s^2, s along the strip"),
        ("psi0", "%.6f" % geo.psi0, "feed axis angle from -Z towards +X (rad)"),
        ("zap", "%.4fmm" % mm(geo.z_ap), "aperture plane (highest rim point); ranges are measured from here"),
        ("slide", "0mm", "feed slide along its axis (+ towards dish; operating table)"),
    ]
    S = "(H + _u*Dx/2*cos(_v) - H)" if geo.along == "x" else "(_u*Dy/2*sin(_v))"
    curves = [dict(name="Reflector (equation-based SURFACE)", X="H + _u*Dx/2*cos(_v)", Y="_u*Dy/2*sin(_v)",
                   Z="((H + _u*Dx/2*cos(_v))^2 + (_u*Dy/2*sin(_v))^2)/(4*f) - cast*%s^2" % S,
                   u_start=0, u_end=1, v_start=0, v_end="2*pi",
                   t_meaning="_u = normalised radius (0..1), _v = azimuth (rad); the rim is the ellipse Dx x Dy",
                   sweep="none (it is a surface)")]
    horn_build = [
        "Relative CS 'FeedCS': origin (slide*sin(psi0), 0, f - slide*cos(psi0)) = the feed phase centre; X-axis "
        "(-cos(psi0), 0, -sin(psi0)); Y-axis (0, 1, 0) -> +Z' = (sin(psi0), 0, -cos(psi0)), the rim-cone axis.",
        "FEED (not designed by this tool): a CP feed with an ELLIPTICAL beam: -%.1f dB at +/-%.2f deg in the offset "
        "plane (x'z') and at +/-%.2f deg across it (y'z'); HPBW %.1f x %.1f deg; gain %.2f dBic; phase centre at the "
        "origin of FeedCS. Realise it with a fan-beam CP array (e.g. a sequentially rotated 4 x 4 patch array, Lee et "
        "al., Sensors 26, 1301, 2026) or an elliptical / rectangular dual-mode horn. For a first HFSS run, model it as "
        "a far-field wave source with the cos^q pattern: q = %.3f in x'z', %.3f in y'z' (U = cos^q theta)."
        % (fp.taper, math.degrees(geo.th_x), math.degrees(geo.th_y), hx, hy, fp.gain_dbic(), fp.q_x, fp.q_y),
        "ONE reflection reverses the CP sense: the feed radiates RHCP so the dish radiates LHCP; read GainLHCP.",
    ]
    tq = math.tan(g["squint"])
    geometry = dict(aperture_x=both(geo.Dx), aperture_y=both(geo.Dy), aspect=round(info["aspect"], 3),
                    strip_axis=geo.along, equivalent_diameter=both(geo.D), focal_length=both(geo.f),
                    centre_offset=both(geo.H), lower_rim_clearance=both(g["clearance"]),
                    psi0_deg=round(math.degrees(geo.psi0), 4), rim_half_angle_offset_plane_deg=round(math.degrees(geo.th_x), 3),
                    rim_half_angle_across_deg=round(math.degrees(geo.th_y), 3), aperture_plane_z=both(geo.z_ap),
                    quadratic_correction_waves=info["astig"], quadratic_correction_coefficient_per_m=round(geo.c_ast, 6),
                    feed_q_offset_plane=round(fp.q_x, 3), feed_q_across=round(fp.q_y, 3),
                    feed_hpbw_deg=[round(hx, 2), round(hy, 2)], feed_gain_dBic=round(fp.gain_dbic(), 2),
                    max_feed_slide=both(ev["max_slide"]), feed_axis_unit="(%.6f, 0, %.6f)" % (u[0], u[2]),
                    cp_squint_deg=round(math.degrees(g["squint"]), 4))
    nf = near_field_frame(geo.H, geo.z_ap, tq, "centred on the squinted LHCP spot (x = H, y = R*tan(psi_s)); use y = 0 "
                                              "if you rotate the antenna instead")
    if spec.geometry == "slant" and abs(math.sin(2 * math.radians(spec.rectenna_heading_deg))) > 0.02:
        horn_build.append("WARNING: rectenna heading %.1f deg: the fan beam's axes are not aligned with the strip "
                          "(the model keeps the aperture axes on the beam-plane axes)" % spec.rectenna_heading_deg)
    horn = dict(kind="elliptical_feed", gain_dbic=fp.gain_dbic(), hpbw_offset_plane_deg=round(hx, 2),
                hpbw_across_deg=round(hy, 2), q_offset_plane=round(fp.q_x, 3), q_across=round(fp.q_y, 3),
                edge_taper_dB=fp.taper, rim_half_angles_deg=[round(math.degrees(geo.th_x), 3), round(math.degrees(geo.th_y), 3)],
                note="idealised elliptical-beam CP feed (cos^q per plane); its physical design is not done by this tool")
    return describe_result(variables, curves, horn_build, geometry, nf, horn, "RHCP from the feed (one reflection) -> LHCP out")


def search_table(results, chosen, merit):
    """Every feed / aperture choice evaluated on the chosen dish, best first."""
    rows = []
    for r in sorted(results, key=merit, reverse=True):
        th, tp, a, w = r["choice"][:4]
        rows.append(dict(theta0_deg=th, taper_dB=tp, aspect=a, astig_waves=w, mean_inband_pct=round(r["mean"], 1),
                         worst_inband_pct=r["worst_inband_pct"], required_source_W=r["required_source_W"],
                         efficiency_pct=round(100 * r["eta"], 1), chosen=list(r["choice"]) == list(chosen)))
    return rows
