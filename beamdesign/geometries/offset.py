"""Offset-fed paraboloid, single reflector (Milligan Sec. 8-11, Eqs. 8-35..8-38, 8-48).
Feed at the focus pointing along the rim-cone axis psi0; focus control = horn
slide along its own axis (+ towards the dish), limited so the horn stays out
of the reflected beam. One reflection: the horn radiates RHCP for LHCP out.

CP beam squint (Eq. 8-48) is applied to the aperture field as a linear phase
tilt in y (the plane of symmetry's normal). In the Fresnel region this walks
the spot sideways by R tan(psi_s). The operating table assumes the dish is
pointed to cancel it (aim correction reported) and also lists the coverage if
it is not. Opposite CP senses squint in opposite directions (Milligan p. 404;
Eq. 8-48 gives the magnitude only). The sign, LHCP out (RHCP horn) towards +y,
is checked by three independent vector codes: the GO reflection trace, the
package PO and PyPO (report/SQUINT_FIX.md, tests/test_squint.py)."""
import math
import numpy as np
from .. import em
from .. import core
from ..horn import feed, horn_geometry
from ..nearfield import Rectenna
from .common import (mm, both, loss_budget, loss_items, port_steps, xyz, cases_for, case_values, WALL, DEFAULT_HORN,
                     CLEARANCE_MARGIN as MARGIN, copol_table, evaluate_adapter, describe_result, near_field_frame)

PSI_E, TAPER, S_HORN = DEFAULT_HORN
NAP = 64
NO_STATIONARY_POINT = (0.0, "Eq. 8-30: no stationary point (the paraboloid vertex is outside the offset section)")


def max_clearance(D, psi_e_deg):
    """Largest lower-rim clearance for which a rim-cone half-angle psi_e exists (Eq. 8-36)."""
    t = math.tan(math.radians(psi_e_deg))
    return 0.5 * D * math.sqrt(1 + 1 / t ** 2) - D / 2


def offset_design(D, clearance, psi_e_deg):
    H = clearance + D / 2
    t = math.tan(math.radians(psi_e_deg))
    A, B, C = 16 * t, -8 * D, t * (4 * H * H - D * D)
    f = (-B + math.sqrt(B * B - 4 * A * C)) / (2 * A)
    psi0 = math.atan2(16 * f * H, 16 * f * f + D * D - 4 * H * H)
    psif = 2 * math.atan(H / (2 * f))
    psic = math.atan(2 * f / H) if H else math.pi / 2     # H = 0: the on-axis limit (regular Gregorian cross-check)
    squint = math.asin(em.cfg.lam * math.sin(psi0) / (4 * math.pi * f))
    z_lo = (H - D / 2) ** 2 / (4 * f)
    z_hi = (H + D / 2) ** 2 / (4 * f)
    return dict(D=D, f=f, H=H, clearance=clearance, psi0=psi0, psif=psif, psic=psic, squint=squint,
                z_lo=z_lo, z_hi=z_hi, rim_major=math.hypot(D, z_hi - z_lo))


class OffsetReflector:
    def __init__(self, D, clearance, psi_e_deg=PSI_E):
        self.g = offset_design(D, clearance, psi_e_deg)
        self.D, self.f, self.H = D, self.g["f"], self.g["H"]
        self.psi0 = self.g["psi0"]
        self.u = (math.sin(self.psi0), 0.0, -math.cos(self.psi0))
        self.z_ap = self.g["z_hi"]

    def surface_z(self, x, y):
        return (x * x + y * y) / (4 * self.f)

    def max_slide(self, fp):
        x_lim = self.H - self.D / 2 - MARGIN
        return (x_lim - (fp.a + WALL) * math.cos(self.psi0)) / self.u[0] - fp.pc

    def aperture_field(self, fp, d=0.0, n=NAP, squint=True):
        """GO aperture field (xs, ys, A, h) per W at the horn, the feed slid d along its axis (+ towards the dish): amplitude
        sqrt(U)/rho, phase from the exact path feed -> surface -> aperture plane (Milligan Eq. 8-37), with the CP squint
        phase (Eq. 8-48) steering towards +y when squint is set."""
        k = em.cfg.k
        ky = k * math.sin(self.g["squint"]) if squint else 0.0
        a = self.D / 2
        h = self.D / n
        xs = self.H - a + (np.arange(n) + 0.5) * h
        ys = -a + (np.arange(n) + 0.5) * h
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        inside = (X - self.H) ** 2 + Y * Y <= a * a
        Fd = (d * self.u[0], 0.0, self.f + d * self.u[2])
        Z = (X * X + Y * Y) / (4 * self.f)
        vx, vy, vz = X - Fd[0], Y, Z - Fd[2]
        rho = np.sqrt(vx * vx + vy * vy + vz * vz)
        th = np.arccos(np.clip((vx * self.u[0] + vz * self.u[2]) / rho, -1.0, 1.0))
        th_tab, table = copol_table(fp)
        cp = np.interp(np.degrees(th), th_tab, table, right=0.0)
        A = np.sqrt(cp / (2 * math.pi)) / rho * np.exp(-1j * k * (rho + self.z_ap - Z) - 1j * ky * Y)
        A = np.where(inside, A, 0j)
        return xs, ys, A, h


def slide_grid(lam, smax, rho_c, r_min):
    """Feed-slide settings: 0.1 lambda steps from below the geometric focus slide of the shortest range
    (about -1.5 rho_c^2 / R_min - 1 lambda, at least -2 lambda) up to +4 lambda or the slide limit."""
    lo = min(-2.0 * lam, -1.5 * rho_c * rho_c / r_min - lam)
    n = int(round((4.0 * lam - lo) / (0.1 * lam)))
    return [lo + 0.1 * lam * i for i in range(n + 1) if lo + 0.1 * lam * i <= smax + 1e-9]


def make(spec, D, choice=None):
    """choice = (theta0, taper_dB, S): the horn. theta0 is also the rim-cone half-angle, so it sets f for D."""
    theta0, taper, S = tuple(choice)[:3] if choice else (PSI_E, TAPER, S_HORN)
    fp = feed(theta0, taper, S)
    clearance = min(3.86 * em.cfg.lam, 0.6 * max_clearance(D, theta0))   # 0.20 m at 5.79 GHz (horn slide room)
    return OffsetReflector(D, clearance, theta0), fp, dict(theta0=theta0, taper=taper, S=S)


class Adapter(core.Adapter):
    """The single offset dish for the shared loop in core.evaluate (refactor task T2a).

    Focus control is one axis, the horn slide d along its own axis (+ towards the dish); the settings tried are
    slide_grid() in increasing order (ties go to the first, i.e. the smallest slide). The dish is assumed pointed so
    the CP-squinted spot is centred: the beam aim is (H, R tan squint). Row blocks: settings, metrics, extras.

    offset_fanbeam.Adapter subclasses this; it overrides only the class attributes and the small hooks below
    (_loss_items, _upsample) where the fan beam differs.
    """
    row_order = ("settings", "metrics", "extras")
    slide_key = "horn_slide_mm"     # settings column name

    def __init__(self, spec, geo, fp, info, distances=None):
        self.spec, self.geo, self.fp, self.rect = spec, geo, fp, Rectenna.from_spec(spec)
        cases = cases_for(spec, distances)
        self.budget = loss_budget(self._loss_items())
        self.lossf = 10 ** (-self.budget["total_db"] / 10)
        # gain at the (squinted) beam peak: eta from the unsquinted, unslid field
        self.eta = self._field(0.0, squint=False).efficiency(self._area()) * self.lossf
        self.D = self._guard_D()
        smax = geo.max_slide(fp)
        rho_c = math.hypot(geo.H, geo.f - geo.H * geo.H / (4 * geo.f))      # focus -> aperture centre
        self.slides = slide_grid(em.cfg.lam, smax, rho_c, min(c.R for c in cases))
        if not self.slides:
            raise RuntimeError(self._no_slide_msg())
        self.tq = math.tan(geo.g["squint"])
        self.summary = dict(max_slide=smax)

    # ---- the parts where the fan beam differs (overridden in offset_fanbeam.Adapter) ----
    def _loss_items(self):
        # an offset reflector is a section of a paraboloid of focal length f; use the parent f/D_parent
        geo = self.geo
        return loss_items(self.spec, geo.f / (2 * (geo.H + geo.D / 2)), NO_STATIONARY_POINT,
                          extra=[("feed support arm", 0.05, "nominal; outside the projected aperture")])

    def _area(self):
        """Projected aperture area (m^2), the eta normalisation."""
        return math.pi * (self.geo.D / 2) ** 2

    def _guard_D(self):
        """Aperture size that places the guard points beside the rectenna (common.planar_guard)."""
        return self.geo.D

    def _no_slide_msg(self):
        return "the horn (%.0f mm) would sit in the reflected beam at every slide" % (2e3 * self.fp.a)

    def _aperture(self, d, fct=1, squint=True):
        """geo.aperture_field at slide d on a grid fct times finer (fct > 1 only for ground-reflection cases)."""
        return self.geo.aperture_field(self.fp, d, n=NAP * fct, squint=squint)

    # ---- core.Adapter interface ----
    def _field(self, d, squint=True):
        return core.PlanarField(self._aperture(d, squint=squint), self.geo.H, 0.0,
                                lambda fct: self._aperture(d, fct), self.rect, self.D)

    def field(self, s, n=None):
        return self._field(s[0])

    def seeds(self, cases, refine):
        return [(d,) for d in self.slides]

    def centre(self, case):
        return (self.geo.H, case.R * self.tq)      # dish pointed so the squinted beam is centred

    def to_settings(self, s):
        return {self.slide_key: mm(s[0])}

    def extras(self, case, s, field, ev):
        """The aim correction and the coverage if the dish is NOT pointed to cancel the squint (beam at y = 0)."""
        sf = self.lossf * case.factor
        vals = [sf * v for v in case_values(self.rect, field.f, case, self.geo.H, 0.0, field.upsample)]
        nu = sum(1 for v in vals if self.spec.s_lo <= ev["p_horn"] * v <= self.spec.s_hi) / len(vals)
        return dict(squint_walk_mm=mm(case.R * self.tq), inband_if_not_aimed_pct=round(100 * nu, 1))

    def back_spill_dbi(self):
        """Direct feed spillover past the lower rim travels within a few degrees of the -z back axis: the feed gain
        there (feed axis at psi0 from -z)."""
        th, fp = self.geo.psi0, self.fp
        u = fp.U(th, 0.0) if hasattr(fp, "U") else fp.co_pow(th) / (2 * math.pi)
        return 10 * math.log10(max(4 * math.pi * u, 1e-30))


adapter = Adapter     # adapter(spec, geo, fp, info, distances=None): the core.Adapter of this design (evaluate and the shared search)


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table: the best horn slide per case (core.evaluate over slide_grid)."""
    return evaluate_adapter(Adapter(spec, geo, fp, info, distances), spec, distances, keep_profiles)


def describe(spec, geo, fp, info, ev):
    hg = horn_geometry(fp)
    g = geo.g
    u = geo.u
    variables = [
        ("D", "%.4fmm" % mm(geo.D), "projected aperture diameter"),
        ("f", "%.4fmm" % mm(geo.f), "parent focal length"),
        ("H", "%.4fmm" % mm(geo.H), "aperture-centre offset"),
        ("psi0", "%.6f" % geo.psi0, "feed axis angle from -Z towards +X (rad)"),
        ("zap", "%.4fmm" % mm(geo.z_ap), "aperture plane (highest rim point); ranges are measured from here"),
        ("slide", "0mm", "horn slide along its axis (+ towards dish; operating table)"),
        ("ah", "%.4fmm" % mm(fp.a), "horn aperture radius"),
        ("aw", "%.4fmm" % mm(hg["waveguide_radius"]), "waveguide radius"),
        ("Lh", "%.4fmm" % mm(hg["flare_length"]), "flare length"),
        ("Lw", "%.4fmm" % mm(hg["waveguide_length"]), "waveguide length"),
        ("pc", "%.4fmm" % mm(fp.pc), "phase centre behind the horn mouth"),
        ("tw", "3mm", "wall thickness"),
    ]
    curves = [dict(name="Reflector (equation-based SURFACE)", X="H + _u*1mm*cos(_v)", Y="_u*1mm*sin(_v)",
                   Z="((H + _u*1mm*cos(_v))^2 + (_u*1mm*sin(_v))^2)/(4*f)",
                   u_start=0, u_end=mm(geo.D / 2), v_start=0, v_end="2*pi", t_meaning="_u = radius in mm, _v = azimuth (rad)",
                   sweep="none (it is a surface)")]
    F = (0.0, 0.0, geo.f)
    at = lambda sz: (F[0] + sz * u[0], 0.0, F[2] + sz * u[2])
    mouth, port = at(fp.pc), at(fp.pc - hg["flare_length"] - hg["waveguide_length"])
    horn_build = [
        "Relative CS 'FeedCS': origin (slide*sin(psi0), 0, f - slide*cos(psi0)) = the horn phase centre; X-axis (-cos(psi0), 0, -sin(psi0)); "
        "Y-axis (0, 1, 0) -> +Z' = (sin(psi0), 0, -cos(psi0)), the rim-cone axis psi0 (NOT the direction to the aperture centre, psif): "
        "aiming at the centre would spoil the circular rim taper.",
        "In FeedCS: cone from z' = pc - Lh (radius aw) to z' = pc (radius ah); waveguide cylinder from z' = pc - Lh - Lw to pc - Lh "
        "(radius aw); wall tw. At slide = 0 the mouth centre is (%.2f, 0, %.2f) mm and the port face centre (%.2f, 0, %.2f) mm (global)."
        % (mm(mouth[0]), mm(mouth[2]), mm(port[0]), mm(port[2])),
    ] + port_steps("RHCP", primed=True) + [
        "ONE reflection reverses the CP sense: the horn radiates RHCP so the dish radiates LHCP; read GainLHCP on the full model.",
    ]
    tq = math.tan(g["squint"])
    geometry = dict(aperture_diameter=both(geo.D), focal_length=both(geo.f), centre_offset=both(geo.H),
                    lower_rim_clearance=both(g["clearance"]), psi0_deg=round(math.degrees(geo.psi0), 4),
                    psi_e_deg=info["theta0"], psif_aperture_centre_deg=round(math.degrees(g["psif"]), 4),
                    rim_low_height=both(g["z_lo"]), rim_high_height=both(g["z_hi"]), aperture_plane_z=both(geo.z_ap),
                    rim_ellipse_major=both(g["rim_major"]), rim_ellipse_minor=both(geo.D), max_horn_slide=both(ev["max_slide"]),
                    horn_mouth_centre_xyz=xyz(mouth), port_face_centre_xyz=xyz(port),
                    feed_axis_unit="(%.6f, 0, %.6f)" % (u[0], u[2]),
                    cp_squint_deg=round(math.degrees(g["squint"]), 4),
                    aim_correction=("the LHCP beam squints %.4f deg towards +y (RHCP horn; GO, package PO and PyPO agree on the "
                                    "side; an LHCP horn would give RHCP out squinted towards -y). To centre it, rotate the WHOLE antenna (dish and "
                                    "FeedCS together) by +%.4f deg, right-handed about +x, through (H, 0, zap) = (%.2f, 0, %.2f) mm: "
                                    "this tilts the beam towards -y. Or keep the model and offset each near-field rectangle by "
                                    "+R*tan(psi_s) in y (%.1f mm at 25 m), as in the set-up table."
                                    % (math.degrees(g["squint"]), math.degrees(g["squint"]), mm(geo.H), mm(geo.z_ap), 25e3 * tq)))
    nf = near_field_frame(geo.H, geo.z_ap, tq, "centred on the squinted LHCP spot (x = H, y = R*tan(psi_s)); use y = 0 "
                                              "if you rotate the antenna instead")
    curves[0]["end_points"] = [[mm(geo.H - geo.D / 2), 0, mm(g["z_lo"])], [mm(geo.H + geo.D / 2), 0, mm(g["z_hi"])]]
    curves[0]["end_note"] = "at _v = pi and _v = 0 with _u = D/2 (lowest and highest rim points)"
    return describe_result(variables, curves, horn_build, geometry, nf, hg, "RHCP from the horn (one reflection) -> LHCP out")
