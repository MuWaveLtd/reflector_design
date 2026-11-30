"""Ring-focus (displaced-axis) Gregorian, Milligan Sec. 8-16 (Eqs. 8-81..8-84).
Main: z = (r - Ds/2)^2/(4f); sub: ellipse with foci at the feed (on axis) and the
ring focus (Ds/2, f). Focus control: subreflector and horn axial shifts."""
import math
from .. import em
from .. import core
from ..horn import feed, horn_geometry
from ..losses import diffraction_loss
from .common import (port_steps, axisym_rays, mm, both, loss_budget, strut_item, loss_items, diffraction_item, WALL,
                     DEFAULT_HORN, evaluate_adapter, describe_result, near_field_frame)

THETA0, TAPER, S_HORN = DEFAULT_HORN
F_OVER_D = 0.25


def _norm(x, y):
    n = math.hypot(x, y)
    return x / n, y / n


class RingFocus:
    def __init__(self, D, f, theta0_deg, Ds):
        self.D, self.f, self.Ds = D, f, Ds
        self.theta0 = math.radians(theta0_deg)
        rv = Ds / 2
        self.rv = rv
        self.F2 = (rv, f)
        rim = (D / 2, (D / 2 - rv) ** 2 / (4 * f))
        sl = (f - rim[1]) / (rv - D / 2)
        self.S0 = (0.0, f + sl * (0 - rv))

        def mismatch(zf):
            ze = zf + rv / math.tan(self.theta0)
            s0 = abs(self.S0[1] - zf) + math.hypot(self.S0[0] - rv, self.S0[1] - f)
            se = math.hypot(rv, ze - zf) + abs(ze - f)
            return s0 - se
        lo, hi = -5.0 * D, self.S0[1] - 1e-6
        flo = mismatch(lo)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            fm = mismatch(mid)
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        self.z_feed = 0.5 * (lo + hi)
        self.z_edge = self.z_feed + rv / math.tan(self.theta0)
        self.F1 = (0.0, self.z_feed)
        self.two_a = abs(self.S0[1] - self.z_feed) + math.hypot(rv, self.S0[1] - f)
        self.depth = (D / 2 - rv) ** 2 / (4 * f)
        self.e_sub = 0.5 * math.hypot(rv, f - self.z_feed) / (self.two_a / 2)    # ellipse eccentricity

    def _sub_point(self, theta, dz=0.0, dzf=0.0):
        """Exit point of the feed ray from the (shifted) sub ellipse |P-F1| + |P-F2| = 2a, solved exactly:
        about its centre C and unit axis w, |P-C|^2 - e^2 ((P-C).w)^2 = b^2, a quadratic in the ray
        parameter. The feed is inside the ellipse (else None), so the exit is the larger root."""
        F1s = (self.F1[0], self.F1[1] + dz)
        F2s = (self.F2[0], self.F2[1] + dz)
        ux, uz = math.sin(theta), math.cos(theta)
        z0 = self.z_feed + dzf
        a = 0.5 * self.two_a
        cx, cz = 0.5 * (F2s[0] - F1s[0]), 0.5 * (F2s[1] - F1s[1])
        c = math.hypot(cx, cz)
        wx, wz = cx / c, cz / c
        e2, b2 = (c / a) ** 2, a * a - c * c
        px, pz = 0.0 - 0.5 * (F1s[0] + F2s[0]), z0 - 0.5 * (F1s[1] + F2s[1])
        pw, dw = px * wx + pz * wz, ux * wx + uz * wz
        C0 = px * px + pz * pz - e2 * pw * pw - b2
        if C0 > 0:
            return None
        A = 1 - e2 * dw * dw
        B = 2 * (px * ux + pz * uz - e2 * pw * dw)
        t = (-B + math.sqrt(max(B * B - 4 * A * C0, 0.0))) / (2 * A)
        P = (t * ux, z0 + t * uz)
        n1 = _norm(P[0] - F1s[0], P[1] - F1s[1])
        n2 = _norm(P[0] - F2s[0], P[1] - F2s[1])
        return P, t, _norm(n1[0] + n2[0], n1[1] + n2[1])

    def trace(self, theta, dz_sub=0.0, dz_feed=0.0, path=None):
        res = self._sub_point(theta, dz_sub, dz_feed)
        if res is None:
            return None
        P, t1, n = res
        if P[0] > self.rv + 1e-12:
            return None
        dr, dz = math.sin(theta), math.cos(theta)
        dot = dr * n[0] + dz * n[1]
        d2r, d2z = dr - 2 * dot * n[0], dz - 2 * dot * n[1]
        f, rv = self.f, self.rv
        r1, z1 = P
        A = d2r * d2r / (4 * f)
        B = 2 * (r1 - rv) * d2r / (4 * f) - d2z
        C = (r1 - rv) ** 2 / (4 * f) - z1
        if abs(A) > 1e-15:
            disc = B * B - 4 * A * C
            if disc < 0:
                return None
            cands = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)]
        else:
            cands = [-C / B]
        cands = [s for s in cands if s > 1e-9 and (r1 + s * d2r) >= rv - 1e-9]
        if not cands:
            return None
        t2 = min(cands)
        r2, z2 = r1 + t2 * d2r, z1 + t2 * d2z
        if r2 > self.D / 2 or r2 < rv:
            return None
        nr, nz = _norm(-(r2 - rv) / (2 * f), 1.0)
        dot = d2r * nr + d2z * nz
        d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
        t3 = (self.depth - z2) / d3z
        if path is not None:
            path.extend([(0.0, self.z_feed + dz_feed), (r1, z1), (r2, z2), (r2 + t3 * d3r, self.depth)])
        return r2 + t3 * d3r, t1 + t2 + t3


def make(spec, D, choice=None):
    """choice = (theta0, taper_dB, S): the horn; theta0 is the feed angle to the sub rim."""
    theta0, taper, S = tuple(choice)[:3] if choice else (THETA0, TAPER, S_HORN)
    fp = feed(theta0, taper, S)
    lam = em.cfg.lam
    Ds = max(0.15 * D, 2 * (fp.a + WALL + 0.25 * lam), 3.5 * lam)
    geo = RingFocus(D, F_OVER_D * D, theta0, Ds)
    return geo, fp, dict(theta0=theta0, taper=taper, S=S)


class RingAdapter(core.Adapter):
    """core.Adapter for the ring focus: two axial focus moves, the subreflector (dz_sub) and the horn (dz_feed).

    The setup (loss budget, eta, summary keys) is the body of the former evaluate(), unchanged. Settings are
    scored as an AxisymField (radial ray list from RingFocus.trace, no central blockage: the ring focus has an
    unlit centre instead), through the one scoring contract of core.Field.score.
    """
    kind = "axisym"

    def __init__(self, spec, geo, fp, info):
        self.spec, self.geo, self.fp = spec, geo, fp
        lam = em.cfg.lam
        feff = 1 / (4 * math.tan(geo.theta0 / 2))
        self.z_mouth = geo.z_feed + fp.pc
        rays0 = axisym_rays(lambda th: geo.trace(th), fp, geo.theta0 * 1.3, 0.0, mapping_sign=0)
        dl = diffraction_loss(geo.Ds, feff, info["taper"], "ring-focus (ellipse)")
        inc = math.degrees(math.atan2(geo.D / 2 - geo.rv, geo.z_edge - geo.depth))
        items = loss_items(spec, geo.f / geo.D, (0.0, "Eq. 8-30: the sub has a conical tip on axis, so there is no "
                                                      "stationary point facing the feed"),
                           diffraction_item(dl, feff), geo.e_sub, blockage=[strut_item(spec, rays0, geo.D, geo.rv, inc)])
        self.budget = loss_budget(items)
        self.lossf = 10 ** (-self.budget["total_db"] / 10)
        self.eta = core.AxisymField(rays0).efficiency(math.pi * (geo.D / 2) ** 2) * self.lossf
        self.D = geo.D
        self.summary = dict(diff=dl["loss_db"], r_block=geo.rv, diffraction=dl)
        # the search grid: dz_sub = lam (-1.4 + 0.16 i), i = 0..16; dz_feed = lam (-1.6 + 0.4 j), j = 0..8
        self.axes = [("dz_sub", "dz_sub_mm", -1.4 * lam, 1.16 * lam),
                     ("dz_feed", "dz_feed_mm", 0.0, 0.0) if spec.fixed_feed else ("dz_feed", "dz_feed_mm", -1.6 * lam, 1.6 * lam)]

    def seeds(self, cases, refine):
        """The 17 x 9 grid, dz_sub outer and dz_feed inner (golden order); fixed_focus: (0, 0) only;
        fixed_feed: only the dz_feed = 0 points."""
        lam = em.cfg.lam
        if self.spec.fixed_focus:
            return [(0.0, 0.0)]
        grid = [(lam * (-1.4 + 0.16 * i), lam * (-1.6 + 0.4 * j)) for i in range(17) for j in range(9)]
        return [s for s in grid if not (self.spec.fixed_feed and abs(s[1]) > 1e-9)]

    def field(self, s, n=None):
        """AxisymField of setting (dz_sub, dz_feed); None if the horn mouth comes within lam/4 of the sub vertex
        or 50 rays or fewer reach the aperture."""
        dzs, dzf = s
        geo = self.geo
        if dzf - dzs > (geo.S0[1] - self.z_mouth) - 0.25 * em.cfg.lam:
            return None
        r = axisym_rays(lambda th: geo.trace(th, dzs, dzf), self.fp, geo.theta0 * 1.3, 0.0, nray=400, mapping_sign=0)
        return core.AxisymField(r, D=self.D) if len(r) > 50 else None

    def to_settings(self, s):
        return dict(dz_sub_mm=mm(s[0]), dz_feed_mm=mm(s[1]))

    def psi_main_deg(self):
        """Main-rim half-angle seen from the ring focus (the main rim at D/2 relative to the focal ring at rv)."""
        geo = self.geo
        return math.degrees(math.atan2(geo.D / 2 - geo.rv, geo.f - geo.depth))


adapter = RingAdapter     # adapter(spec, geo, fp, info): the core.Adapter of a ring-focus design


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table of a ring-focus design: core.evaluate over the (dz_sub, dz_feed) grid."""
    out = evaluate_adapter(RingAdapter(spec, geo, fp, info), spec, distances, keep_profiles)
    # today's key order of the return dict
    return {k: out[k] for k in ("mean", "rows", "eta", "diff", "extra", "r_block", "budget", "diffraction")}


def describe(spec, geo, fp, info, ev):
    hg = horn_geometry(fp)
    z_mouth = geo.z_feed + fp.pc
    a_e = geo.two_a / 2
    variables = [
        ("D", "%.4fmm" % mm(geo.D), "main diameter"),
        ("f", "%.4fmm" % mm(geo.f), "focal length of the displaced parabola"),
        ("rv", "%.4fmm" % mm(geo.rv), "ring-vertex radius = Ds/2"),
        ("zF", "%.4fmm" % mm(geo.z_feed), "feed phase-centre height"),
        ("ae", "%.4fmm" % mm(a_e), "ellipse semi-major axis"),
        ("th0", "%.6f" % geo.theta0, "feed half-angle to sub rim (rad)"),
        ("dz_sub", "0mm", "subreflector axial shift"),
        ("dz_feed", "0mm", "horn axial shift"),
        ("zm", "%.4fmm" % mm(z_mouth), "horn mouth height"),
        ("ah", "%.4fmm" % mm(fp.a), "horn aperture radius"),
        ("aw", "%.4fmm" % mm(hg["waveguide_radius"]), "waveguide radius"),
        ("Lh", "%.4fmm" % mm(hg["flare_length"]), "flare length"),
        ("Lw", "%.4fmm" % mm(hg["waveguide_length"]), "waveguide length"),
        ("tw", "3mm", "wall thickness"),
    ]
    rho = "(4*ae^2 - (rv^2 + (f - zF)^2))/(4*ae - 2*(rv*sin(_t) + (f - zF)*cos(_t)))"
    curves = [
        dict(name="Main (displaced-axis paraboloid)", X="_t*1mm", Y="0", Z="(_t*1mm - rv)^2/(4*f)",
             t_start=mm(geo.rv), t_end=mm(geo.D / 2), t_meaning="radius in mm", sweep="360 deg about Z",
             end_points=[[mm(geo.rv), 0, 0.0], [mm(geo.D / 2), 0, mm(geo.depth)]]),
        dict(name="Subreflector (ellipse, tilted axis)", X=rho + "*sin(_t)", Y="0",
             Z="zF + dz_sub + " + rho + "*cos(_t)", t_start=0, t_end=round(geo.theta0, 6),
             t_meaning="feed angle in radians (no units)", sweep="360 deg about Z",
             end_points=[[0, 0, mm(geo.S0[1])], [mm(geo.rv), 0, mm(geo.z_edge)]]),
    ]
    L, Lw = hg["flare_length"], hg["waveguide_length"]
    horn_build = [
        "Cone: base centre (0, 0, zm - Lh + dz_feed), axis Z, radius aw -> ah, height Lh (mouth at z = zm + dz_feed).",
        "Cylinder below it: base centre (0, 0, zm - Lh - Lw + dz_feed), radius aw, height Lw; port face at z = %.2f mm + dz_feed. "
        "Everything in the horn moves with dz_feed." % mm(z_mouth - L - Lw),
        "Wall tw. The horn (outer radius %.1f mm) passes through the open centre of the main dish (r < rv = %.1f mm)."
        % (mm(fp.a + 0.003), mm(geo.rv)),
    ] + port_steps("LHCP") + ["TWO reflections keep the CP sense: the horn radiates LHCP; read GainLHCP on the full model."]
    geometry = dict(main_diameter=both(geo.D), focal_length=both(geo.f), sub_diameter=both(geo.Ds),
                    ring_vertex_radius=both(geo.rv), feed_phase_centre_height=both(geo.z_feed),
                    ellipse_semi_major=both(a_e), main_depth=both(geo.depth), sub_vertex_height=both(geo.S0[1]),
                    sub_rim_height=both(geo.z_edge), sub_eccentricity=round(geo.e_sub, 5), aperture_plane_z=both(geo.depth))
    return describe_result(variables, curves, horn_build, geometry, near_field_frame(0.0, geo.depth), hg,
                           "LHCP from the horn (two reflections)", both(z_mouth))
