"""Classical on-axis (regular) Gregorian (Milligan Sec. 8-13, Fig. 8-14): paraboloid + ellipsoid.

The ellipsoid's near focus is the main focus F; its far focus is the feed phase centre, below F (Lm = f - 2c above
the main vertex). Rays from the feed reflect off the sub through the real focus F and land on the opposite side of the
main dish (the field is inverted), so the system is the equivalent paraboloid of focal length M f, M = (1 + e)/(1 - e)
(Eq. 8-64, Gregorian form). Everything else is the raised-horn Cassegrain (cassegrain.py) with the sign of Granet's
sigma flipped: the same sub sizings (equal blockage, Sec. 8-13.1; Kildal's optimum, Sec. 8-13.2; or a forced
Spec.sub_diameter_m), the same blockage model (sub or horn shadow seen from F), the same focus control (the sub's axial
shift dz_sub, traced exactly) and the same loss budget items. Two differences, both from the book:

  * no sub rim extension: Milligan Sec. 8-13.2 says extending the sub beyond its GO rim "does not work with a
    Gregorian reflector" (Spec.sub_rim_extensions_lambda is ignored);
  * Table 8-4 is for a convex (Cassegrain) sub, so for the concave ellipsoid it is flagged as an upper bound
    (losses.diffraction_loss); PO gives a lower loss (validation/REGULAR_GREGORIAN.md).

Geometry checks: Granet (1998) Fig. 6 and Milligan Eqs. 8-63..8-67 (tests/test_gregorian.py). Independent GO and PO
cross-checks: the on-axis limit of offset_gregorian.OffsetGregorian (offset H = 0, no tilts) with its own 3-D tracer
and po_dual (validation/regular_gregorian.py).
"""
import math
from .. import em
from .. import core
from ..horn import feed, horn_geometry
from ..losses import diffraction_loss, kildal_optimum, stationary_point_reflection, mismatch_loss_db
from . import cassegrain as cg
from .common import (port_steps, mm, both, loss_budget, strut_item, loss_items, diffraction_item, WALL,
                     DEFAULT_HORN, evaluate_adapter, describe_result, near_field_frame)

F_OVER_D = 0.35                      # main-dish f/D unless Spec.main_f_over_d is set (as the raised Cassegrain)
EQUAL_BLOCKAGE_STEPS = 3000         # equal-blockage scan: 2 lambda + 0.1 lambda steps (up to ~300 lambda)
SUB_TYPE = "gregorian (ellipsoid)"   # diffraction_loss label: Table 8-4 is an upper bound for this concave sub


class GregGeom:
    """Geometry only. z along boresight, main vertex at z = 0, main focus F at z = f. Same attribute names as
    cassegrain.CassGeom where the meaning carries over (z_hc is the ellipse centre), so the shared blockage, strut,
    tolerance and output code reads either."""

    def __init__(self, D, f_over_D, theta0_deg, c):
        self.D = D
        self.ext = 0.0                                   # no rim extension for a Gregorian (Sec. 8-13.2)
        self.f = f_over_D * D
        self.psi0 = 2 * math.atan(1 / (4 * f_over_D))
        self.theta0 = math.radians(theta0_deg)
        p, t = self.psi0, self.theta0
        if not 0 < t < p:
            raise ValueError("Gregorian needs 0 < theta0 < psi0 (theta0 %.1f, psi0 %.1f deg)"
                             % (theta0_deg, math.degrees(p)))
        self.e = math.sin((p - t) / 2) / math.sin((p + t) / 2)    # Eq. (8-63), Gregorian
        self.M = (1 + self.e) / (1 - self.e)                       # Eq. (8-64), Gregorian
        self.c = c
        self.a = c / self.e
        self.b = math.sqrt(self.a ** 2 - c * c)
        self.z_feed = self.f - 2 * c                     # Lm = f - 2c
        self.z_hc = self.f - c                           # ellipse centre
        self.z_subvertex = self.z_hc + self.a            # Ls = a + c above the feed
        self.depth = D ** 2 / (16 * self.f)
        # sub rim: the main-rim ray through F, continued to the ellipse (angle psi0 from +z at F)
        s, co = math.sin(p), math.cos(p)
        w = self.f - self.z_hc
        A = co * co / self.a ** 2 + s * s / self.b ** 2
        B = 2 * w * co / self.a ** 2
        C = w * w / self.a ** 2 - 1
        tr = (-B + math.sqrt(B * B - 4 * A * C)) / (2 * A)
        self.Ds = 2 * tr * s                             # GO diameter (Eq. 8-67)
        self.Ds_phys = self.Ds
        self.z_rim = self.f + tr * co                    # sub rim height

    @classmethod
    def for_sub_diameter(cls, D, f_over_D, theta0_deg, Ds):
        probe = cls(D, f_over_D, theta0_deg, 0.1)
        return cls(D, f_over_D, theta0_deg, 0.1 * Ds / probe.Ds)

    def sub_z(self, r):
        """Height of the sub surface at radius r (the ellipse's far half, facing the feed)."""
        return self.z_hc + self.a * math.sqrt(max(0.0, 1 - (r / self.b) ** 2))

    def trace(self, theta, dz_sub=0.0, path=None):
        """Meridional ray at feed angle theta through the sub shifted by dz_sub along the axis: (|r|, path length)
        in the aperture plane z = depth, or None. The feed is inside the ellipse, so the ray leaves it at the larger
        root; the reflected ray crosses the axis near F, so the aperture radius is returned as |r| (path, when
        given, keeps the signed points for drawing)."""
        zf = self.z_feed
        zc = self.z_hc + dz_sub
        a2, b2 = self.a ** 2, self.b ** 2
        dr, dzz = math.sin(theta), math.cos(theta)
        w = zf - zc
        A = dzz * dzz / a2 + dr * dr / b2
        B = 2 * w * dzz / a2
        C = w * w / a2 - 1
        disc = B * B - 4 * A * C
        if C >= 0 or disc < 0:                 # the feed is not inside the (moved) ellipse
            return None
        t1 = (-B + math.sqrt(disc)) / (2 * A)
        r1, z1 = t1 * dr, zf + t1 * dzz
        if r1 > self.Ds / 2 + 1e-12 or z1 < zc:
            return None
        nr, nz = r1 / b2, (z1 - zc) / a2          # outward normal; the reflection does not depend on its sign
        nn = math.hypot(nr, nz); nr, nz = nr / nn, nz / nn
        dot = dr * nr + dzz * nz
        d2r, d2z = dr - 2 * dot * nr, dzz - 2 * dot * nz
        f = self.f
        A = d2r * d2r / (4 * f)
        B = 2 * r1 * d2r / (4 * f) - d2z
        C = r1 * r1 / (4 * f) - z1
        if abs(A) < 1e-15:
            t2 = -C / B
        else:
            disc = B * B - 4 * A * C
            if disc < 0:
                return None
            cands = [t for t in ((-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)) if t > 1e-9]
            if not cands:
                return None
            t2 = min(cands)
        r2, z2 = r1 + t2 * d2r, z1 + t2 * d2z
        if abs(r2) > self.D / 2:
            return None
        nr, nz = -r2 / (2 * f), 1.0
        nn = math.hypot(nr, nz); nr, nz = nr / nn, nz / nn
        dot = d2r * nr + d2z * nz
        d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
        t3 = (self.depth - z2) / d3z
        if path is not None:
            path.extend([(0.0, zf), (r1, z1), (r2, z2), (r2 + t3 * d3r, self.depth)])
        return abs(r2 + t3 * d3r), t1 + t2 + t3


def feed_mismatch(geo, fp):
    """Eq. (8-30) at the far ellipse vertex, the only stationary-phase point the feed sees. Concave towards the feed:
    R1 = R2 = -b^2/a, rho0 = a + c."""
    rho0 = geo.a + geo.c
    Rv = -geo.b ** 2 / geo.a
    G = 10 ** (fp.gain_dbic() / 10)
    gam = stationary_point_reflection(G, rho0, Rv, Rv)
    ff = 2 * (2 * fp.a) ** 2 / em.cfg.lam
    note = ("Eq. 8-30 at the sub vertex: rho0 %.1f mm, R %.1f mm (concave), feed gain %.1f dBic; returns in the "
            "opposite CP sense" % (1e3 * rho0, 1e3 * Rv, fp.gain_dbic()))
    if rho0 < ff:
        note += "; sub is in the horn's near field (rho0 < 2D^2/lambda = %.0f mm), so this is an upper estimate" % (1e3 * ff)
    return dict(gamma=gam, return_loss_db=-20 * math.log10(gam), loss_db=mismatch_loss_db(gam), note=note)


def _losses(spec, geo, fp, taper, rays):
    feff = 1 / (4 * math.tan(geo.theta0 / 2))
    dl = diffraction_loss(geo.Ds_phys, feff, taper, SUB_TYPE)
    inc = math.degrees(math.atan2(geo.D / 2 - geo.Ds_phys / 2, geo.z_rim - geo.depth))
    mis = feed_mismatch(geo, fp)
    items = loss_items(spec, geo.f / geo.D, (mis["loss_db"], mis["note"] + "; |Gamma| = %.3f, opposite-hand coupling "
                                             "%.1f dB" % (mis["gamma"], -mis["return_loss_db"])),
                       diffraction_item(dl, feff), geo.e, blockage=[strut_item(spec, rays, geo.D, geo.Ds_phys / 2, inc)])
    return dl, mis, loss_budget(items)


def _mouth_ok(geo, z_mouth, dz=0.0):
    """The horn mouth stays half a wavelength below the main focus (the rays from the sub converge there; above it
    the horn would block the whole bundle) and below the (moved) sub rim."""
    lam = em.cfg.lam
    return z_mouth < geo.f - 0.5 * lam and z_mouth < geo.z_rim + dz - 0.5 * lam


def _equal_blockage_ds(D, fp, theta0, f_over_D):
    """Sub diameter where the horn's shadow equals the sub's (Sec. 8-13.1): the smallest blockage radius over subs
    from 2 lambda in 0.1 lambda steps. The raised Cassegrain's scan (cassegrain._equal_blockage_ds) stops at
    9.9 lambda; this one runs to 0.45 D (at most EQUAL_BLOCKAGE_STEPS steps), because the Gregorian's feed sits closer
    to F for the same sub (2c is smaller), so its horn shadow is larger and the equal-blockage sub of a large dish is
    beyond 10 lambda."""
    lam = em.cfg.lam
    best = None
    for i in range(EQUAL_BLOCKAGE_STEPS):
        Ds = (2.0 + 0.1 * i) * lam
        if Ds > 0.45 * D:
            break
        geo = GregGeom.for_sub_diameter(D, f_over_D, theta0, Ds)
        z_mouth = geo.z_feed + fp.pc
        if not _mouth_ok(geo, z_mouth):
            continue
        rb, _ = cg._block(geo, fp, z_mouth)
        if best is None or rb < best[0] - 1e-9:
            best = (rb, Ds)
    return None if best is None else best[1]


def make(spec, D, sizing="equal_blockage", theta0=cg.RAISED_HORN_THETA, taper=cg.RAISED_HORN_TAPER,
         S=cg.RAISED_HORN_S, f_over_D=None):
    """sizing: 'equal_blockage' (Sec. 8-13.1) or 'kildal' (Kildal's optimum d/D, Sec. 8-13.2, feed moved back to
    illuminate it); Spec.sub_diameter_m, when set, replaces both (the 'kildal' choice then returns None).
    f_over_D: main-dish f/D; None takes Spec.main_f_over_d, else F_OVER_D (0.35). Returns None when the horn mouth
    would reach the main focus or the sub, or the Kildal size is not larger than the equal-blockage one."""
    f_over_D = f_over_D or spec.main_f_over_d or F_OVER_D
    fp = feed(theta0, taper, S)
    lam = em.cfg.lam
    psi0 = 2 * math.atan(1 / (4 * f_over_D))
    if not math.radians(theta0) < psi0:
        return None
    kd = kildal_optimum(D, math.radians(theta0), psi0, 10 ** (-abs(taper) / 10))
    Ds = cg.forced_sub_diameter(spec, D)
    if Ds is not None:
        if sizing == "kildal":
            return None
        sizing = "sub_diameter_m"
    else:
        Ds = _equal_blockage_ds(D, fp, theta0, f_over_D)
        if Ds is None:
            raise RuntimeError("no feasible regular Gregorian for D=%.2f m" % D)
        if sizing == "kildal":
            if kd["d"] <= Ds + 0.05 * lam:
                return None
            Ds = kd["d"]
    geo = GregGeom.for_sub_diameter(D, f_over_D, theta0, Ds)
    z_mouth = geo.z_feed + fp.pc
    if not _mouth_ok(geo, z_mouth):
        return None
    return geo, fp, dict(theta0=theta0, taper=taper, S=S, z_mouth=z_mouth, sizing=sizing, ext_lam=0.0, kildal=kd)


def candidates(spec, D):
    """Sub sizings to compare (rim extension is not used for a Gregorian, Sec. 8-13.2)."""
    return [("equal_blockage",)] if spec.sub_diameter_m else [("equal_blockage",), ("kildal",)]


class Adapter(cg.Adapter):
    """core.Adapter of the regular Gregorian: the raised Cassegrain's adapter (one focus axis, the sub's axial shift
    dz_sub, the same coarse grid and +-300 mm dense-search frame) with the Gregorian loss budget and feasibility test.
    A positive dz_sub (sub away from the dish) focuses nearer, as for the Cassegrain (checked against the 3-D tracer
    and the paraxial image shift in validation/regular_gregorian.py)."""
    losses = staticmethod(_losses)

    def field(self, s, n=None):
        """AxisymField of the sub shift s = (dz,), or None if the moved sub comes within lambda/2 of the horn mouth or
        fewer than 51 rays reach the aperture."""
        dz = s[0]
        if not self.info["z_mouth"] < self.geo.z_rim + dz - 0.5 * em.cfg.lam:
            return None
        r = self.rays(dz, mapping_sign=self.mapping_sign)
        return core.AxisymField(r, D=self.D) if len(r) > 50 else None

    # ---- choice space: (sizing[, theta0, taper, S]) (make) ----
    @staticmethod
    def horn_of(choice):
        if choice is None:
            return None
        return tuple(choice[1:4]) if len(choice) >= 4 else DEFAULT_HORN

    @classmethod
    def joint_horn(cls, spec):
        return False

    @classmethod
    def fixed_choices(cls, spec, D):
        """Sub sizings ranked by far-field efficiency with the full loss budget (cassegrain.prefilter): the best 2."""
        try:
            return cg.prefilter(spec, D, candidates(spec, D), lambda ch: make(spec, D, *ch), keep=2, losses=_losses)
        except RuntimeError:
            return []

    @classmethod
    def horn_choices(cls, spec, D, horns):
        """Per horn within the size limits, the sub sizing with the best far-field efficiency (keep 1)."""
        out = []
        for th, tp, S in super(cg.Adapter, cls).horn_choices(spec, D, horns):
            try:
                out += cg.prefilter(spec, D, [(sz[0], th, tp, S) for sz in candidates(spec, D)],
                                    lambda ch: make(spec, D, *ch), keep=1, losses=_losses)
            except (RuntimeError, ValueError):
                pass
        return out


adapter = Adapter     # adapter(spec, geo, fp, info): the core.Adapter for core.evaluate


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table over the cases (the shared loop in core.evaluate). Returns the same dict as cassegrain.evaluate."""
    return evaluate_adapter(Adapter(spec, geo, fp, info), spec, distances, keep_profiles)


# --- HFSS description ----------------------------------------------------------
def describe(spec, geo, fp, info, ev):
    hg = horn_geometry(fp)
    z_mouth = info["z_mouth"]
    L, Lw = hg["flare_length"], hg["waveguide_length"]
    # the horn passes through the main dish when its mouth is near the vertex: hole radius at z = 0
    r_vertex = fp.a + WALL if z_mouth <= 0 else (fp.a - (fp.a - hg["waveguide_radius"]) * min(z_mouth, L) / L) + WALL
    hole = r_vertex + 0.002 if z_mouth - L - Lw < 0 else 0.0
    variables = [
        ("Fm", "%.4fmm" % mm(geo.f), "primary focal length"),
        ("ecc", "%.6f" % geo.e, "subreflector eccentricity (ellipse, < 1)"),
        ("Lf", "%.4fmm" % mm(2 * geo.c), "interfocal distance 2c"),
        ("dz_sub", "0mm", "subreflector axial focus shift (operating table)"),
        ("cc", "Lf/2", "half focal distance"),
        ("aa", "cc/ecc", "ellipse semi-major axis a"),
        ("bb", "sqrt(aa^2 - cc^2)", "ellipse semi-minor axis b"),
        ("zc", "Fm - cc + dz_sub", "ellipse centre height"),
        ("zm", "%.4fmm" % mm(z_mouth), "horn mouth height"),
        ("ah", "%.4fmm" % mm(fp.a), "horn aperture radius"),
        ("aw", "%.4fmm" % mm(hg["waveguide_radius"]), "circular waveguide radius"),
        ("Lh", "%.4fmm" % mm(L), "horn flare length"),
        ("Lw", "%.4fmm" % mm(Lw), "waveguide length"),
        ("tw", "%.1fmm" % mm(WALL), "wall thickness"),
    ]
    curves = [
        dict(name="Primary (paraboloid)", X="_t*1mm", Y="0", Z="(_t*1mm)^2/(4*Fm)",
             t_start=mm(hole), t_end=mm(geo.D / 2), t_meaning="radius in mm", sweep="360 deg about Z",
             end_points=[[mm(hole), 0, mm(hole ** 2 / (4 * geo.f))], [mm(geo.D / 2), 0, mm(geo.depth)]]),
        dict(name="Subreflector (ellipsoid, far half facing the feed)", X="_t*1mm", Y="0",
             Z="zc + aa*sqrt(1 - (_t*1mm/bb)^2)",
             t_start=0, t_end=mm(geo.Ds_phys / 2), t_meaning="radius in mm", sweep="360 deg about Z",
             end_points=[[0, 0, mm(geo.z_subvertex)], [mm(geo.Ds_phys / 2), 0, mm(geo.z_rim)]]),
    ]
    horn_build = [
        "Cone: base centre (0, 0, zm - Lh), axis Z, lower radius aw, upper radius ah, height Lh",
        "Cylinder: base centre (0, 0, zm - Lh - Lw), radius aw, height Lw",
        "Unite; give the metal a wall of tw (or PEC outer faces); inside is vacuum. Port face at z = zm - Lh - Lw = %.2f mm."
        % mm(z_mouth - L - Lw),
    ] + (["The horn passes through the primary: draw the primary curve from _t = hole radius (%.2f mm), or subtract a "
          "cylinder of that radius from the swept dish." % mm(hole)] if hole else []) \
      + port_steps("LHCP") + ["TWO reflections keep the CP sense: the horn radiates LHCP; read GainLHCP on the full model.",
                              "The sub images the feed through the real focus F: the main dish's illumination is "
                              "inverted (a feed ray at +theta lands on the -x side)."]
    geometry = dict(
        primary_diameter=both(geo.D), primary_focal_length=both(geo.f), f_over_D=round(geo.f / geo.D, 4),
        primary_depth=both(geo.depth), primary_hole_radius=both(hole),
        sub_diameter=both(geo.Ds_phys), sub_sizing=info.get("sizing", "equal_blockage"),
        kildal_optimum_sub_diameter=both(info["kildal"]["d"]),
        sub_eccentricity=round(geo.e, 6), interfocal_distance=both(2 * geo.c),
        ellipse_a=both(geo.a), ellipse_b=both(geo.b), ellipse_c=both(geo.c), magnification=round(geo.M, 4),
        equivalent_focal_length=both(geo.M * geo.f),
        sub_vertex_height=both(geo.z_subvertex), sub_rim_height=both(geo.z_rim),
        feed_focus_height=both(geo.z_feed), main_focus_height=both(geo.f), blockage_radius=both(ev["r_block"]),
        blockage_pct_of_diameter=round(100 * ev["r_block"] / (geo.D / 2), 1),
        feed_half_angle_deg=info["theta0"], feed_edge_taper_db=-abs(info["taper"]),
        feed_coupling_from_sub_dB=round(-ev["mismatch"]["return_loss_db"], 2),
        feed_reflection_gamma=round(ev["mismatch"]["gamma"], 4))
    toolkit = dict(primary_diameter=both(geo.D), primary_focal_length=both(geo.f),
                   secondary_eccentricity=round(geo.e, 6), interfocal_distance=both(2 * geo.c))
    toolkit_checks = dict(sub_diameter=both(geo.Ds_phys), sub_vertex_height=both(geo.z_subvertex),
                          sub_rim_height=both(geo.z_rim), feed_focus_height=both(geo.z_feed),
                          note="Gregorian: ellipsoidal sub beyond the main focus. The Toolkit model has no dz_sub "
                               "variable or horn: use it to check the reflectors, and the variable-based model for "
                               "the per-distance runs.")
    geometry["aperture_plane_z"] = both(geo.depth)
    return describe_result(variables, curves, horn_build, geometry, near_field_frame(0.0, geo.depth), hg,
                           "LHCP from the horn (two reflections)", both(z_mouth), toolkit, toolkit_checks=toolkit_checks)
