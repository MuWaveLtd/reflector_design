"""Classical on-axis Cassegrain (Milligan Sec. 8-13): paraboloid + hyperboloid.

Two variants:
  * 'cassegrain'        - horn raised so its phase centre sits at the hyperboloid's
                          second focus (f/D 0.35, theta0 32 deg, sub sized for equal
                          sub/feed-shadow blockage, Sec. 8-13.1)
  * 'cassegrain_vertex' - horn mouth flush with the main vertex: 2c = f + pc. The
                          horn (theta0, taper, flare S) is searched jointly with the
                          reflectors, optionally under a horn-length limit.
Focus control: subreflector axial shift (dz_sub).

Loss budget (all from the book): Table 8-4 diffraction at the physical sub size,
Sec. 8-14 struts, Eq. 8-69 with Tables 8-6/8-7, Eq. 8-30 feed mismatch from the
sub vertex. The sub may be extended 1-2 lambda beyond the GO rim (Sec. 8-13.2);
the raised variant also tries Kildal's optimum sub size.
"""
import math
from .. import em
from .. import core
from ..horn import feed, horn_geometry
from ..losses import diffraction_loss, kildal_optimum, stationary_point_reflection, mismatch_loss_db
from .common import (port_steps, axisym_rays, aperture_efficiency, mm, both, loss_budget, strut_item, loss_items,
                     diffraction_item, WALL, DEFAULT_HORN, evaluate_adapter, describe_result, near_field_frame)

RAISED_HORN_THETA, RAISED_HORN_TAPER, RAISED_HORN_S = DEFAULT_HORN     # make_raised's default horn


class CassGeom:
    """Geometry only. z along boresight, main vertex at z = 0."""

    def __init__(self, D, f_over_D, theta0_deg, c, ext=0.0):
        self.D = D
        self.ext = ext                       # diameter increase beyond the GO rim (m), Sec. 8-13.2
        self.f = f_over_D * D
        self.psi0 = 2 * math.atan(1 / (4 * f_over_D))
        self.theta0 = math.radians(theta0_deg)
        p, t = self.psi0, self.theta0
        self.e = math.sin((p + t) / 2) / math.sin((p - t) / 2)     # Eq. (8-63)
        self.M = (self.e + 1) / (self.e - 1)                        # Eq. (8-64)
        self.c = c
        self.a = c / self.e
        self.b = math.sqrt(c * c - self.a ** 2)
        self.z_feed = self.f - 2 * c
        self.z_hc = self.f - c
        self.z_subvertex = self.z_hc + self.a
        self.depth = D ** 2 / (16 * self.f)
        self.Ds = 2 * self._sub_rim_radius()          # GO diameter
        self.Ds_phys = self.Ds + ext                  # built diameter

    def _sub_rim_radius(self):
        a, c = self.a, self.c
        b2 = self.b ** 2
        s, co = math.sin(self.psi0), math.cos(self.psi0)
        A = co * co / (a * a) - s * s / b2
        B = -2 * c * co / (a * a)
        C = c * c / (a * a) - 1
        disc = B * B - 4 * A * C
        roots = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)]
        return min(x for x in roots if x > 0) * s

    @classmethod
    def for_sub_diameter(cls, D, f_over_D, theta0_deg, Ds, ext=0.0):
        probe = cls(D, f_over_D, theta0_deg, 0.1)
        return cls(D, f_over_D, theta0_deg, 0.1 * Ds / probe.Ds, ext)

    def trace(self, theta, dz_sub=0.0, path=None):
        zf = self.z_feed
        zc = self.z_hc + dz_sub
        a2, b2 = self.a ** 2, self.b ** 2
        dr, dzz = math.sin(theta), math.cos(theta)
        w = zf - zc
        A = dzz * dzz / a2 - dr * dr / b2
        B = 2 * w * dzz / a2
        C = w * w / a2 - 1
        disc = B * B - 4 * A * C
        if disc < 0:
            return None
        cands = [t for t in ((-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A))
                 if t > 1e-9 and (zf + t * dzz) > zc]
        if not cands:
            return None
        t1 = min(cands)
        r1, z1 = t1 * dr, zf + t1 * dzz
        if r1 > self.Ds / 2 + 1e-12:
            return None
        nr, nz = -2 * r1 / b2, 2 * (z1 - zc) / a2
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
    """Eq. (8-30) at the hyperboloid vertex (the only stationary-phase point the
    feed sees). Convex towards the feed: R1 = R2 = +b^2/a, rho0 = c + a."""
    rho0 = geo.c + geo.a
    Rv = geo.b ** 2 / geo.a
    G = 10 ** (fp.gain_dbic() / 10)
    gam = stationary_point_reflection(G, rho0, Rv, Rv)
    ff = 2 * (2 * fp.a) ** 2 / em.cfg.lam
    note = ("Eq. 8-30 at the sub vertex: rho0 %.1f mm, R %.1f mm, feed gain %.1f dBic; returns in the opposite CP sense"
            % (1e3 * rho0, 1e3 * Rv, fp.gain_dbic()))
    if rho0 < ff:
        note += "; sub is in the horn's near field (rho0 < 2D^2/lambda = %.0f mm), so this is an upper estimate" % (1e3 * ff)
    return dict(gamma=gam, return_loss_db=-20 * math.log10(gam), loss_db=mismatch_loss_db(gam), note=note)


def _losses(spec, geo, fp, taper, rays):
    feff = 1 / (4 * math.tan(geo.theta0 / 2))
    dl = diffraction_loss(geo.Ds_phys, feff, taper, "cassegrain")
    sub_rim_z = geo.z_hc + geo.a * math.sqrt(1 + (geo.Ds_phys / 2) ** 2 / geo.b ** 2)
    inc = math.degrees(math.atan2(geo.D / 2 - geo.Ds_phys / 2, sub_rim_z - geo.depth))
    mis = feed_mismatch(geo, fp)
    items = loss_items(spec, geo.f / geo.D, (mis["loss_db"], mis["note"] + "; |Gamma| = %.3f, opposite-hand coupling "
                                             "%.1f dB" % (mis["gamma"], -mis["return_loss_db"])),
                       diffraction_item(dl, feff), geo.e, blockage=[strut_item(spec, rays, geo.D, geo.Ds_phys / 2, inc)])
    return dl, mis, loss_budget(items)


def _block(geo, fp, z_mouth):
    rr = fp.a + WALL
    alpha = math.atan(rr / max(geo.f - z_mouth, 1e-6))
    shadow = max(2 * geo.f * math.tan(alpha / 2), rr)
    return max(geo.Ds_phys / 2, shadow), shadow


SEARCH_DZ_M = 0.300      # half-width (m) of the axial sub search frame (search.dense, trade.power_matrix)
SEARCH_DZ_N = 301        # points over +-300 mm: 2 mm spacing (TS1 grid convergence check, report in designs/trade/)


def _dz_grid():
    lam = em.cfg.lam
    return [round(lam * (-0.8 + 0.04 * i), 6) for i in range(51)]


# --- variant builders ---------------------------------------------------------
RAISED_F_OVER_D, VERTEX_F_OVER_D = 0.35, 0.25      # main-dish f/D unless Spec.main_f_over_d is set


def _equal_blockage_ds(spec, D, fp, theta0, f_over_D):
    lam = em.cfg.lam
    best = None
    for i in range(80):
        Ds = (2.0 + 0.1 * i) * lam
        if Ds > 0.45 * D:
            break
        geo = CassGeom.for_sub_diameter(D, f_over_D, theta0, Ds)
        z_mouth = geo.z_feed + fp.pc
        if z_mouth > geo.z_subvertex - 0.5 * lam:
            continue
        rb, _ = _block(geo, fp, z_mouth)
        if best is None or rb < best[0] - 1e-9:
            best = (rb, Ds)
    return None if best is None else best[1]


def forced_sub_diameter(spec, D):
    """Spec.sub_diameter_m (GO sub diameter, m) checked against the dish, or None if not set. A forced sub is never
    clamped: one that cannot fit (not smaller than the dish) raises RuntimeError, which the designer records as an
    infeasible candidate."""
    Ds = spec.sub_diameter_m
    if Ds is not None and Ds >= D:
        raise RuntimeError("sub_diameter_m %.3f m is not smaller than the dish (D = %.2f m): infeasible" % (Ds, D))
    return Ds


def make_raised(spec, D, sizing="equal_blockage", ext_lam=0.0, theta0=RAISED_HORN_THETA, taper=RAISED_HORN_TAPER,
                S=RAISED_HORN_S, f_over_D=None):
    """sizing: 'equal_blockage' (Sec. 8-13.1, feed shadow = sub blockage) or
    'kildal' (Kildal's optimum d/D, Sec. 8-13.2, feed moved back to illuminate it).
    f_over_D: main-dish f/D; None takes Spec.main_f_over_d, else RAISED_F_OVER_D (0.35).
    Spec.sub_diameter_m, when set, replaces both sizings: the GO sub diameter is that value (the 'kildal' choice
    then returns None, so the forced sub is evaluated once per rim extension). Returns None when the horn mouth
    would reach the sub."""
    f_over_D = f_over_D or spec.main_f_over_d or RAISED_F_OVER_D
    fp = feed(theta0, taper, S)
    lam = em.cfg.lam
    kd = kildal_optimum(D, math.radians(theta0), 2 * math.atan(1 / (4 * f_over_D)), 10 ** (-abs(taper) / 10))
    Ds = forced_sub_diameter(spec, D)
    if Ds is not None:
        if sizing == "kildal":
            return None
        sizing = "sub_diameter_m"
    else:
        Ds = _equal_blockage_ds(spec, D, fp, theta0, f_over_D)
        if Ds is None:
            raise RuntimeError("no feasible raised-horn Cassegrain for D=%.2f m" % D)
        if sizing == "kildal":
            if kd["d"] <= Ds + 0.05 * lam:
                return None                     # Kildal size not larger than the equal-blockage one
            Ds = kd["d"]
    geo = CassGeom.for_sub_diameter(D, f_over_D, theta0, Ds, ext_lam * lam)
    z_mouth = geo.z_feed + fp.pc
    if z_mouth > geo.z_subvertex - 0.5 * lam:
        return None
    return geo, fp, dict(theta0=theta0, taper=taper, S=S, z_mouth=z_mouth, sizing=sizing, ext_lam=ext_lam,
                         kildal=kd)


def candidates_raised(spec, D):
    sizings = ("equal_blockage",) if spec.sub_diameter_m else ("equal_blockage", "kildal")   # forced sub: one size
    return [(sz, ext) for sz in sizings for ext in spec.sub_rim_extensions_lambda]


def make_vertex(spec, D, theta0, taper, S, ext_lam=0.0, f_over_D=None):
    """Vertex-fed Cassegrain (horn mouth at the main vertex, 2c = f + pc). f_over_D: main-dish f/D; None takes
    Spec.main_f_over_d, else VERTEX_F_OVER_D (0.25). The sub size follows from 2c and theta0 (no sub_diameter_m)."""
    f_over_D = f_over_D or spec.main_f_over_d or VERTEX_F_OVER_D
    fp = feed(theta0, taper, S)
    probe = CassGeom(D, f_over_D, theta0, 0.1)
    c = (probe.f + fp.pc) / 2                       # 2c = f + pc (mouth at the vertex)
    geo = CassGeom(D, f_over_D, theta0, c, ext_lam * em.cfg.lam)
    if geo.z_subvertex < 2 * em.cfg.lam or geo.Ds_phys > 0.5 * D:
        return None
    kd = kildal_optimum(D, math.radians(theta0), geo.psi0, 10 ** (-abs(taper) / 10))
    return geo, fp, dict(theta0=theta0, taper=taper, S=S, z_mouth=0.0, ext_lam=ext_lam, kildal=kd)


class Adapter(core.Adapter):
    """core.Adapter of the on-axis Cassegrain ('cassegrain' and 'cassegrain_vertex'): one focus axis, the
    subreflector's axial shift dz_sub, tried on _dz_grid() (or 0 only with fixed_focus); the aperture field of a
    setting is the radial ray list of CassGeom.trace through the shifted sub (common.axisym_rays).

    The shaped Cassegrain (cassegrain_shaped.Adapter) reuses this class with its own tracer and loss budget, through
    the three hooks below: losses (the loss-budget function), mapping_sign (passed to axisym_rays for the settings)
    and rays() (the ray tracing of one setting)."""
    kind = "axisym"
    losses = staticmethod(_losses)      # (spec, geo, fp, taper, rays) -> (diffraction, mismatch, budget)
    mapping_sign = 1                    # axisym_rays' mapping_sign for the per-setting rays

    def __init__(self, spec, geo, fp, info):
        self.spec, self.geo, self.fp, self.info = spec, geo, fp, info
        self.D = geo.D
        # central blockage radius: the larger of the sub and the horn's shadow on the main
        self.rb, shadow = _block(geo, fp, info["z_mouth"])
        # loss budget and aperture efficiency from the unshifted sub (dz_sub = 0), as before the refactor
        rays0 = self.rays(0.0)
        dl, mis, self.budget = self.losses(spec, geo, fp, info["taper"], rays0)
        self.lossf = 10 ** (-self.budget["total_db"] / 10)
        self.eta = core.AxisymField(rays0).efficiency(math.pi * (geo.D / 2) ** 2) * self.lossf
        self.summary = dict(diff=dl["loss_db"], r_block=self.rb, shadow=shadow, mismatch=mis, diffraction=dl)
        self.axes = [("dz_sub", "dz_sub_mm", _dz_grid()[0], _dz_grid()[-1])]
        # search frame for search.py and trade.power_matrix only (the coarse seeds stay on _dz_grid, so the goldens
        # do not move): +-300 mm axial (TRADE_STUDY_PLAN §2: the seed range -41..+62 mm at 5.8 GHz made a +-50 mm
        # hexapod equal to a free move by construction). Settings that bring the sub within lambda/2 of the horn
        # mouth are infeasible (field() returns None) and are skipped by the searches.
        self.search_axes = [("dz_sub", -SEARCH_DZ_M, SEARCH_DZ_M)]
        self.dense_n = SEARCH_DZ_N

    def rays(self, dz, **kw):
        """Radial ray list [(r, weight)] with the sub shifted by dz (m) along the axis."""
        geo = self.geo
        return axisym_rays(lambda th: geo.trace(th, dz), self.fp, geo.theta0 * 1.3, self.rb, **kw)

    def seeds(self, cases, refine):
        return [(dz,) for dz in ([0.0] if self.spec.fixed_focus else _dz_grid())]

    def field(self, s, n=None):
        """AxisymField of the sub shift s = (dz,), or None if the sub would come within lambda/2 of the horn mouth
        or fewer than 51 rays reach the aperture (the setting is then skipped, as before)."""
        dz = s[0]
        if self.info["z_mouth"] > self.geo.z_subvertex + dz - 0.5 * em.cfg.lam:
            return None
        r = self.rays(dz, mapping_sign=self.mapping_sign)
        return core.AxisymField(r, D=self.D) if len(r) > 50 else None

    def to_settings(self, s):
        return dict(dz_sub_mm=mm(s[0]))

    def psi_main_deg(self):
        return math.degrees(self.geo.psi0)

    # ---- choice space: raised 'cassegrain' choice = (sizing, ext_lam[, theta0, taper, S]) (make_raised);
    # 'cassegrain_vertex' choice = (theta0, taper, S, ext_lam) (make_vertex) ----
    @staticmethod
    def horn_of(choice):
        if choice is None:
            return None
        if len(choice) == 4:                          # vertex (theta0, taper, S, ext)
            return tuple(choice[:3])
        return tuple(choice[2:5]) if len(choice) >= 5 else DEFAULT_HORN   # raised: make_raised's default horn

    @classmethod
    def joint_horn(cls, spec):
        return spec.antenna == "cassegrain_vertex"

    @classmethod
    def fixed_choices(cls, spec, D):
        """Sub sizing / rim extension (raised) or horn and rim extension (vertex) combinations, ranked by far-field
        efficiency with the full loss budget (Table 8-5 style trade, prefilter): the best 3 (raised), 8 or 6
        (vertex, with or without Spec.horn_search); [] if the dish has no feasible raised geometry."""
        try:
            if spec.antenna == "cassegrain":
                return prefilter(spec, D, candidates_raised(spec, D), lambda ch: make_raised(spec, D, *ch), keep=3)
            return prefilter(spec, D, candidates_vertex(spec, D), lambda ch: make_vertex(spec, D, *ch),
                             keep=8 if spec.horn_search else 6)
        except RuntimeError:
            return []

    @classmethod
    def horn_choices(cls, spec, D, horns):
        """Raised Cassegrain horn search: per horn within the size limits, the sub sizing / rim extension with the
        best far-field efficiency (prefilter, keep 1)."""
        out = []
        for th, tp, S in super().horn_choices(spec, D, horns):
            try:
                out += prefilter(spec, D, [(sz, ext, th, tp, S) for sz, ext in candidates_raised(spec, D)],
                                 lambda ch: make_raised(spec, D, *ch), keep=1)
            except (RuntimeError, ValueError):
                pass
        return out


adapter = Adapter     # adapter(spec, geo, fp, info): the core.Adapter for core.evaluate (refactor plan report/archive/REFACTOR_PLAN.md §2a)


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table over the cases (distances: optional override of the spec's ranges); the shared loop in
    core.evaluate. Returns dict(mean, rows, eta, extra, budget, diff, r_block, shadow, mismatch, diffraction)."""
    return evaluate_adapter(Adapter(spec, geo, fp, info), spec, distances, keep_profiles)


def candidates_vertex(spec, D):
    out = []
    for th in (16, 18, 20, 22, 24, 28):
        for tp in sorted({8.0, 10.0, 12.0} | (set(spec.horn_tapers_db) if spec.horn_search else set())):
            for S in (0.08, 0.12, 0.16, 0.20, 0.24):
                built = make_vertex(spec, D, th, tp, S)
                if built is None:
                    continue
                geo, fp, info = built
                hg = horn_geometry(fp, mm_step=False)
                if spec.max_horn_length_m and hg["flare_length"] > spec.max_horn_length_m:
                    continue
                for ext in spec.sub_rim_extensions_lambda:
                    if ext == 0 or make_vertex(spec, D, th, tp, S, ext) is not None:
                        out.append((th, tp, S, ext))
    return out


def prefilter(spec, D, choices, build, keep, losses=None):
    """Rank choices by far-field efficiency with the full loss budget (the book's
    blockage + diffraction trade, Table 8-5) and keep the best `keep`. losses: the type's loss-budget function
    (default this module's _losses; the regular Gregorian passes its own)."""
    losses = losses or _losses
    scored = []
    for ch in choices:
        built = build(ch)
        if built is None:
            continue
        geo, fp, info = built
        rb, _ = _block(geo, fp, info["z_mouth"])
        rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, rb, nray=250)
        _, _, budget = losses(spec, geo, fp, info["taper"], rays)
        scored.append((aperture_efficiency(rays, D) * 10 ** (-budget["total_db"] / 10), ch))
    scored.sort(key=lambda t: -t[0])
    return [c for _, c in scored[:keep]]


# --- HFSS description ----------------------------------------------------------
def describe(spec, geo, fp, info, ev):
    variant = spec.antenna
    hg = horn_geometry(fp)
    z_mouth = info["z_mouth"]
    L, Lw = hg["flare_length"], hg["waveguide_length"]
    r_outer_vertex = fp.a + WALL if variant == "cassegrain_vertex" else \
        (fp.a - (fp.a - hg["waveguide_radius"]) * min(z_mouth, L) / L) + WALL
    hole = r_outer_vertex + 0.002
    sub_rim_z = geo.z_hc + geo.a * math.sqrt(1 + (geo.Ds_phys / 2) ** 2 / geo.b ** 2)
    variables = [
        ("Fm", "%.4fmm" % mm(geo.f), "primary focal length"),
        ("ecc", "%.6f" % geo.e, "subreflector eccentricity"),
        ("Lf", "%.4fmm" % mm(2 * geo.c), "interfocal distance 2c"),
        ("dz_sub", "0mm", "subreflector axial focus shift (operating table)"),
        ("cc", "Lf/2", "half focal distance"),
        ("aa", "cc/ecc", "hyperbola semi-axis a"),
        ("bb", "sqrt(cc^2 - aa^2)", "hyperbola semi-axis b"),
        ("zv", "Fm - cc + aa + dz_sub", "subreflector vertex height"),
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
        dict(name="Subreflector (hyperboloid)", X="_t*1mm", Y="0",
             Z="zv + aa*(sqrt(1 + (_t*1mm/bb)^2) - 1)",
             t_start=0, t_end=mm(geo.Ds_phys / 2), t_meaning="radius in mm (includes the rim extension)", sweep="360 deg about Z",
             end_points=[[0, 0, mm(geo.z_subvertex)], [mm(geo.Ds_phys / 2), 0, mm(sub_rim_z)]]),
    ]
    horn_build = [
        "Cone: base centre (0, 0, zm - Lh), axis Z, lower radius aw, upper radius ah, height Lh",
        "Cylinder: base centre (0, 0, zm - Lh - Lw), radius aw, height Lw",
        "Unite; give the metal a wall of tw (or PEC outer faces); inside is vacuum. Port face at z = zm - Lh - Lw = %.2f mm."
        % mm(z_mouth - L - Lw),
        "The horn passes through the primary: draw the primary curve from _t = hole radius (%.2f mm), or subtract a cylinder of that "
        "radius from the swept dish." % mm(hole),
    ] + port_steps("LHCP") + ["TWO reflections keep the CP sense: the horn radiates LHCP; read GainLHCP on the full model."]
    geometry = dict(
        primary_diameter=both(geo.D), primary_focal_length=both(geo.f), f_over_D=round(geo.f / geo.D, 4),
        primary_depth=both(geo.depth), primary_hole_radius=both(hole),
        sub_diameter=both(geo.Ds_phys), sub_diameter_GO=both(geo.Ds), sub_rim_extension_lambda=info.get("ext_lam", 0.0),
        sub_sizing=info.get("sizing", "2c = f + pc (vertex feed)"),
        kildal_optimum_sub_diameter=both(info["kildal"]["d"]),
        sub_eccentricity=round(geo.e, 6), interfocal_distance=both(2 * geo.c),
        hyperbola_a=both(geo.a), hyperbola_b=both(geo.b), hyperbola_c=both(geo.c), magnification=round(geo.M, 4),
        sub_vertex_height=both(geo.z_subvertex), sub_rim_height=both(sub_rim_z),
        feed_focus_height=both(geo.z_feed), blockage_radius=both(ev["r_block"]),
        blockage_pct_of_diameter=round(100 * ev["r_block"] / (geo.D / 2), 1),
        feed_half_angle_deg=info["theta0"], feed_edge_taper_db=-abs(info["taper"]),
        feed_coupling_from_sub_dB=round(-ev["mismatch"]["return_loss_db"], 2),
        feed_reflection_gamma=round(ev["mismatch"]["gamma"], 4))
    toolkit = dict(primary_diameter=both(geo.D), primary_focal_length=both(geo.f),
                   secondary_eccentricity=round(geo.e, 6), interfocal_distance=both(2 * geo.c))
    toolkit_checks = dict(sub_diameter=both(geo.Ds_phys), sub_vertex_height=both(geo.z_subvertex), sub_rim_height=both(sub_rim_z),
                          feed_focus_height=both(geo.z_feed), primary_centre_hole_radius=both(hole),
                          note="The Toolkit model has no dz_sub variable, this horn or the hole: use it to check the reflectors, "
                               "and the variable-based model for the per-distance runs.")
    geometry["aperture_plane_z"] = both(geo.depth)
    return describe_result(variables, curves, horn_build, geometry, near_field_frame(0.0, geo.depth), hg,
                           "LHCP from the horn (two reflections)", both(z_mouth), toolkit, toolkit_checks=toolkit_checks)
