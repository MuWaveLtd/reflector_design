"""One numerical core for every reflector type (history of the refactor: report/archive/REFACTOR_STATUS.md; tests/test_core.py).

All eight reflector types (offset, offset fan beam, offset Gregorian, offset Cassegrain, axisymmetric Cassegrain, vertex Cassegrain,
dual-shaped Cassegrain, ring focus) evaluate through this module. Change a signature here only with the tests and the
goldens (tests/test_golden_designs.py) as the gate.

How the pieces fit
------------------
    geometry module                    core.py                           search.py
    ---------------                    -------                           ---------
    adapter(spec, geo, fp, info)  -->  Adapter: what can move (axes),
                                       which settings to try (seeds),
                                       the aperture field of a setting,
                                       the design-choice space (classmethods)
                                                 |
                                       evaluate(ad, spec, rect, cases)  --> optional search hook
                                         score every seed at every case    (search.make_search: "refine" pattern
                                         keep the best per case            search or "dense" line scans, in the
                                         build the rows (same keys and     adapter's search frame)
                                         order per type)

* Each geometry module's own `evaluate()` is a thin wrapper (`core.evaluate(adapter(...), ...)`), so validation
  scripts, tests and the GUI keep calling it unchanged. designer._operate is the same wrapper spelled out once, plus
  the Spec.settings_search hook ("coarse": seeds only; "refine"; "dense").
* The design search (designer._search) is one loop for every type: the Adapter subclass's classmethods
  (choice_space, fixed_choices, search_stages, stage1/stage2, horn_of, joint_horn) list the design choices per stage
  before any geometry is built.
* Perturbation studies (beamdesign/tolerance.py) apply pointing, surface and sub-move errors to the Field of a saved
  design; axisymmetric fields are first rasterised with AxisymField.to_grid (grid-vs-radial gate in
  tests/test_tolerance_lib.py).

Two kinds of aperture field cover all types:
* PlanarField  - a 2-D sampled aperture field (offset, fan beam, offset Gregorian/Cassegrain). Near field by the
                 2-D Fresnel sum (nearfield.fresnel_map).
* AxisymField  - a radial ray list [(r, weight)] (axisymmetric Cassegrain, vertex, shaped, ring focus). Near field
                 by the radial Hankel (J0) form of the same Fresnel integral (nearfield.density_profile, J0 sum in a
                 numba kernel); to_grid(n) gives the equivalent PlanarField for 2-D perturbations.

Invariants (they are what the golden tests check)
-------------------------------------------------
1. Seeds are scored in the order the adapter returns them; the best per case is chosen with a strict `>` on
   Rectenna.rank, so ties go to the FIRST seed (the behaviour of every module).
2. Row keys come out in a fixed order for each type: case fields, inband_pct, source_W, rectenna_W, s_min, s_max,
   then the settings columns, then the extras, then panels (writer.py prints columns in row-key order). That is the
   default Adapter.row_order (axisymmetric types); the offset types print their settings first, so their adapters
   set row_order (offset: settings, metrics, extras; offset Gregorian/Cassegrain: settings, extras, metrics).
3. One scoring contract: every field, planar or axisymmetric, is scored by Field.score:
   values() at every rectenna cell and guard() at the guard points feed one Rectenna.eval_values call. The
   axisymmetric field evaluates the Hankel form at the exact cell radii (it once interpolated a profile on
   Rectenna.rhos; the golden update is in report/REFACTOR_CHANGES.md).
4. Only (spec_dict, D, choice) crosses process boundaries; adapters and fields are never pickled.
5. Physics is not rewritten here: this module only calls the existing functions in geometries/common.py and
   nearfield.py, so every equation keeps its existing source citation.
"""
import cmath
import math

from . import nearfield, robust
from . import em
from .horn import feed, horn_geometry
from .spec import HORN_LIMITS_LAMBDA
from .geometries.common import (case_values, planar_guard, case_fields, case_radii, mp_guard_points,
                                panel_cols, mp_axisym, planar_beam, planar_map, axisym_beam, axisym_map)
from .nearfield import density_profile

TODO = "not implemented in the base class"
WORST = (-math.inf,)       # rank key of an infeasible setting: compares below every Rectenna.rank tuple


# ---------------------------------------------------------------------------------------------------------------
# Fields: the aperture field of ONE focus setting, and how to score it at a case
# ---------------------------------------------------------------------------------------------------------------
class Field:
    """Aperture field of one focus setting. Base class with the common contract; use PlanarField or AxisymField.

    The score of a field at an operating case is always computed the same way:

        vals  = self.values(case) * lossf * case.factor        density per W at the horn, at every rectenna cell
        guard = self.guard(case)  * lossf * case.factor        largest density per W beside the rectenna, or None
        ev    = rect.eval_values(vals, spec.p_horn_max, guard)  (nearfield.Rectenna: power for best coverage, ...)
        key   = rect.rank(ev)                                  larger is better

    `score()` does exactly that and returns (key, ev). `ev` is the Rectenna metric dict (f_band, p_horn, p_rect,
    s_min, s_max, meets, panels, ...).

    values() and guard() use self.rect: the Rectenna given to the constructor, or the one of the first score() call.
    """
    rect = None

    def values(self, case):
        """Beam-normal density per W at every rectenna cell, in Rectenna cell order, for this case (range R,
        slant/heading projection, ground reflection when case.mp). Not yet scaled by lossf or case.factor."""
        raise NotImplementedError(TODO)

    def guard(self, case):
        """Largest density per W at the rectenna's guard points (min_power objective only), else None.
        Same scaling convention as values()."""
        raise NotImplementedError(TODO)

    def score(self, rect, spec, case, lossf):
        """(rank key, Rectenna metric dict) of this field at `case`; see the class docstring for the formula."""
        if self.rect is None:
            self.rect = rect
        # sf first, then sf * v per cell: the same floating-point order as the offset / OG loops
        sf = lossf * case.factor
        g = self.guard(case)
        ev = rect.eval_values(sf * nearfield._np.asarray(self.values(case), dtype=float), spec.p_horn_max,
                              None if g is None else sf * g)
        return rect.rank(ev), ev

    def beam(self, R, lossf, p_horn):
        """Beam cuts for design.json / plots at range R (wraps common.planar_beam or common.axisym_beam)."""
        raise NotImplementedError(TODO)

    def map(self, rect, case, lossf, p_horn, beam):
        """Surface density map over and around the rectenna (wraps common.planar_map or common.axisym_map)."""
        raise NotImplementedError(TODO)

    def integral(self):
        """Complex aperture integral (sqrt(W) m per sqrt(W) at the horn) of the field over the aperture plane."""
        raise NotImplementedError(TODO)

    def efficiency(self, area):
        """Aperture efficiency |integral|^2 / area, before the loss budget: the one eta path for every type
       ; adapters set eta = field.efficiency(area) x lossf. For a field normalised to 1 W at the
        horn this is the aperture efficiency eta_a of Milligan Eq. (1-10), G = eta_a (pi D / lambda)^2. The offset
        Gregorian evaluates it on a field traced with a finer ray mesh (a resolution parameter)."""
        return abs(self.integral()) ** 2 / area


class PlanarField(Field):
    """2-D sampled aperture field.

    f       : (xs, ys, A, h) as returned by the geometry's aperture_field(): grid coordinates (m), complex field
              samples A[i][j], and the cell size h (m). Passed unchanged to nearfield.fresnel_map.
    cx, cy  : where the beam is pointed in the beam plane, relative to the rectenna frame (m). cx is the offset
              dish's aperture-centre height H; cy is the CP-squint aim R tan(squint) for the single offset dish, 0 else.
              core.evaluate sets (cx, cy) = ad.centre(case) before it scores the field at a case.
    upsample: optional callable factor -> PlanarField.f of the same setting on a finer grid. Used when the ground
              reflection's image points need a finer aperture sampling (common.mp_planar). Named `upsample`, not
              `refine`, because `refine` means the settings search.
    rect, D : the Rectenna, and the main-reflector projected diameter (it sizes the guard points).

    values() = common.case_values(rect, f, case, cx, cy, upsample)
    guard()  = common.planar_guard(rect, f, case.R, D, cx, cy, case, upsample)
    This is the scoring closure in offset_gregorian.evaluate (og.py:724-730) and the slide loop in offset.evaluate
    (offset.py:156-166), unchanged.
    """

    def __init__(self, f, cx, cy=0.0, upsample=None, rect=None, D=None):
        self.f, self.cx, self.cy, self.upsample, self.rect, self.D = f, cx, cy, upsample, rect, D

    def values(self, case):
        return case_values(self.rect, self.f, case, self.cx, self.cy, self.upsample)

    def guard(self, case):
        return planar_guard(self.rect, self.f, case.R, self.D, self.cx, self.cy, case, self.upsample)

    def beam(self, R, lossf, p_horn):
        return planar_beam(self.f, R, lossf, p_horn, self.cx, self.cy)

    def map(self, rect, case, lossf, p_horn, beam):
        return planar_map(rect, self.f, case.R, lossf, p_horn, self.cx, self.cy, beam, case.factor, case, self.upsample)

    def integral(self):
        """sum(A) h^2, as offset.evaluate computes it for eta (numpy or list field)."""
        xs, ys, A, h = self.f
        if hasattr(A, "shape"):
            return complex(A.sum()) * h * h
        return sum(sum(r) for r in A) * h * h

    def shifted(self, dx, dy):
        """The same field with the beam pointed (dx, dy) metres off the rectenna centre: a pointing error for the
        tolerance studies. Returns a new PlanarField; does not recompute the aperture."""
        return PlanarField(self.f, self.cx + dx, self.cy + dy, self.upsample, self.rect, self.D)

    def with_path(self, path):
        """The same field with an extra aperture phase path (m) from a surface error map: A -> A exp(-j k path).
        `path` is a callable (x, y) -> metres, or an array on the field grid. Used by the tolerance studies.
        A callable path is applied to the upsampled grids too; an array path cannot be, so upsample is dropped
        (a ground-reflection case on a too-coarse grid is then flagged in common.MP_ALIAS instead of refined)."""
        k = em.cfg.k
        xs, ys, A, h = self.f
        P = _path_on_grid(path, xs, ys) if callable(path) else path
        if hasattr(A, "shape"):
            np = nearfield._np
            A2 = A * np.exp(-1j * k * np.asarray(P))
        else:
            A2 = [[a * cmath.exp(-1j * k * p) for a, p in zip(ra, rp)] for ra, rp in zip(A, P)]
        up = None
        if callable(path) and self.upsample is not None:
            def up(fct):
                return PlanarField(self.upsample(fct), 0.0).with_path(path).f
        return PlanarField((xs, ys, A2, h), self.cx, self.cy, up, self.rect, self.D)


def _path_on_grid(path, xs, ys):
    """path(x, y) on the grid xs x ys, indexed [i][j]: one array call if the callable accepts arrays (20-100x
    faster in Monte Carlo loops), else the scalar double loop."""
    np = nearfield._np
    if np is not None:
        try:
            X, Y = np.meshgrid(np.asarray(xs, float), np.asarray(ys, float), indexing="ij")
            P = np.asarray(path(X, Y), float)
            if P.shape == X.shape:
                return P
        except (TypeError, ValueError):
            pass                                    # a scalar-only callable (e.g. math functions): loop below
    return [[path(x, y) for y in ys] for x in xs]


def _cell_radii(rect, case):
    """(unique radii, index of each cell's radius in them) for common.case_radii(rect, case), cached on the case.

    The axisymmetric score needs the beam-plane radius of every rectenna cell. For a slant case these come from a
    projection that costs ~7 ms, and the score is called once per seed per case (255 times on the 35 m cassegrain), so
    they are computed once per case. The cache stores the rectenna object with the radii so a different rectenna
    never reuses them. Cells at the same radius (the grid's mirror symmetry) share one Hankel evaluation: 400 cells ->
    47 radii on a 1 m square, 11634 -> 2973 on the 12-panel wing at heading 0."""
    cache = case.__dict__.setdefault("_cell_radii", {})
    hit = cache.get(id(rect))
    if hit is None or hit[0] is not rect:
        # shortcut: radii equal to 1 nm share one evaluation (the density changes by < 1e-8 relative per nm at the
        # Phase 1-3 beam scales); evaluate the raw radii if a sub-nanometre structure ever matters
        key = [round(r, 9) for r in case_radii(rect, case)]
        u = sorted(set(key))
        pos = {r: i for i, r in enumerate(u)}
        hit = cache[id(rect)] = (rect, u, [pos[r] for r in key])
    return hit[1], hit[2]


class AxisymField(Field):
    """Radial aperture field of an axisymmetric reflector.

    rays : [(r, weight)] with weight = A e^{j Phi} r dr, as returned by common.axisym_rays (central blockage
           already removed). Passed unchanged to nearfield.density_profile (the radial Hankel / J0 form of the
           Fresnel integral, Milligan Eq. 2-21).
    rect : the Rectenna (else the one of the first score() call).
    D    : aperture diameter that sizes the guard points (Rectenna.guard_points), as PlanarField's D; default the
           outermost ray radius x 2.

    Scored through the one contract of Field.score (see the module docstring): values() is density_profile at the
    exact beam-plane radius of every rectenna cell (no interpolation of a profile on Rectenna.rhos) and guard() its
    maximum over the same guard points as PlanarField. Ground-reflection cases (case.mp) evaluate the direct and
    the image wave at the cells and the guard points directly (common.mp_axisym): no radial symmetry there.
    """

    def __init__(self, rays, rect=None, D=None):
        self.rays, self.rect = rays, rect
        self.D = D if D is not None else 2 * max(r for r, _ in rays)

    def values(self, case):
        """Density per W at the exact cell positions (beam-plane radius of every cell, Rectenna cell order)."""
        if case.mp:
            cells = self.rect.cells
            return mp_axisym(self.rays, case, [c[0] for c in cells], [c[1] for c in cells])
        u, idx = _cell_radii(self.rect, case)
        d = density_profile(self.rays, case.R, u)
        return [d[i] for i in idx]

    def guard(self, case):
        """Largest density per W at Rectenna.guard_points (the planar guard grid, beam aimed at the rectenna
        centre), None without a coverage target (only the min_power objective uses it)."""
        rect = self.rect
        if rect.target is None:
            return None
        if case.mp:
            U, V = mp_guard_points(rect, case, case.R, self.D)
            return max(mp_axisym(self.rays, case, U, V)) if U else 0.0
        GX, GY = rect.guard_points(case.R, self.D, case=case)
        return max(density_profile(self.rays, case.R, sorted({math.hypot(x, y) for x, y in zip(GX, GY)})))

    def profile(self, R, rhos):
        """Radial density per W at range R and radii rhos (nearfield.density_profile). Kept in rows as
        profile_rho_m / profile_W_m2 when keep_profiles is set (as the former common.op_row did)."""
        return density_profile(self.rays, R, rhos)

    def beam(self, R, lossf, p_horn):
        return axisym_beam(self.rays, R, lossf, p_horn)

    def map(self, rect, case, lossf, p_horn, beam):
        return axisym_map(rect, self.rays, case.R, lossf, p_horn, beam, case.factor, case)

    def integral(self):
        """2 pi sum(weight): the sum in common.aperture_efficiency and common.axisym_beam."""
        return sum(w for _, w in self.rays) * 2 * math.pi

    def to_grid(self, n):
        """Rasterise the radial field (with its central blockage) onto an n x n PlanarField, for perturbation
        studies only (pointing, surface maps). Gate: rms density difference <= 0.5 % against
        the radial evaluation, least power within 1 %, in-band within +-1 cell."""
        # Each ray is a ring: weight = A e^{j Phi} r dr (common.axisym_rays, Milligan Eq. 8-84), so the aperture field
        # at the ring is a = weight / (r dr), dr from the neighbouring ring radii (central differences). Amplitude and
        # unwrapped phase are interpolated linearly in r; the field is zero inside the first ring (the central
        # blockage) and outside the last (the rim), each extended by half a ring width as the ring sum implies.
        # Each grid cell is the mean of 4 x 4 sub-samples, so cells cut by the rim or the blockage edge get their
        # covered fraction. The cell integral sum(A) h^2 then approximates 2 pi sum(weight) (integral()).
        np = nearfield._np
        if np is None:
            raise RuntimeError("AxisymField.to_grid needs numpy")
        r = np.array([v[0] for v in self.rays], dtype=float)
        w = np.array([v[1] for v in self.rays], dtype=complex)
        if len(r) < 3 or np.any(np.diff(r) <= 0):
            raise ValueError("to_grid needs at least 3 rays with increasing radius")
        dr = np.gradient(r)
        a = w / (r * dr)
        amp, ph = np.abs(a), np.unwrap(np.angle(a))
        r_in, r_out = r[0] - 0.5 * dr[0], r[-1] + 0.5 * dr[-1]
        h = 2 * r_out / n
        xs = (np.arange(n) + 0.5) * h - r_out                    # cell centres, symmetric about the axis
        m = 4
        sub = ((np.arange(m) + 0.5) / m - 0.5) * h
        q = (xs[:, None] + sub[None, :]).ravel()                 # sub-sample coordinates, n*m
        rho = np.hypot(q[:, None], q[None, :])
        inside = (rho >= r_in) & (rho <= r_out)
        A = np.where(inside, np.interp(rho, r, amp) * np.exp(1j * np.interp(rho, r, ph)), 0.0)
        A = A.reshape(n, m, n, m).mean(axis=(1, 3))
        return PlanarField((xs, xs.copy(), A, h), 0.0, 0.0, None, self.rect, 2 * r_out)


# ---------------------------------------------------------------------------------------------------------------
# Adapter: everything type-specific that the core needs from a geometry module
# ---------------------------------------------------------------------------------------------------------------
class Adapter:
    """Per-type glue, built by `<geometry module>.adapter(spec, geo, fp, info)`. A plain base class with
    defaults; subclasses override what their type needs. No abstract base classes.

    Attributes (set by the geometry module's adapter()):
      kind    : "planar" or "axisym" - which Field class field() returns.
      axes    : [(name, row_key, lo_m, hi_m)] - the focus degrees of freedom the search may move, e.g.
                [("dz_sub", "dz_sub_mm", -0.05, 0.05)]. A setting `s` is a tuple of floats in this axis order (m).
                The offset Gregorian/Cassegrain uses (along, across) in its walk-free frame, mapped to the sub
                move T = (dx, 0, dz) inside field(); tolerance studies may declare extra axes (dy, tilts).
      D       : main-reflector projected diameter (m).
      budget  : loss budget dict (common.loss_budget), lossf: the linear loss factor 10^(-total_dB/10) applied to
                every density, eta: aperture efficiency incl. losses.
      summary : extra keys merged into evaluate()'s return dict (e.g. diff, sub_axis_deg, r_block, max_slide) so
                each type's return dict keeps its keys.
      row_order: order of the three row blocks after the case fields: "metrics" (inband_pct ... s_max), "settings"
                (to_settings) and "extras"; panels (then profiles, beam, map) always follow. The default is
                the former common.op_row order (axisymmetric types). The offset dish uses ("settings", "metrics", "extras")
                and the offset Gregorian/Cassegrain ("settings", "extras", "metrics"); writer.py prints columns in
                this order, so the adapters must keep it.

    Optional search frame (used ONLY by search.py; evaluate(), the seeds and pattern_search ignore it):
      search_axes : [(name, row_key, lo, hi)] (the shape of `axes`; search._Frame reads the last two as bounds) - the
                    coordinates u in which search.refine / search.dense step and scan, with their bounds (m).
                    None (default): the settings themselves (u = s, bounds from `axes`).
      u_to_setting(u) / setting_to_u(s): the map between search coordinates and settings (identity by default).
                    The offset Gregorian/Cassegrain searches along/across its walk-free axis, because its 15-17 km
                    optimum is a valley only centimetres wide along that axis.
      dense_n     : points per search axis in search.dense's line scans when the caller passes no n.
    """
    kind = "planar"
    axes = []
    search_axes = None
    dense_n = 101
    D = None
    budget = None
    lossf = 1.0
    eta = None
    summary = {}
    row_order = ("metrics", "settings", "extras")

    def field(self, s, n=None):
        """Aperture field (PlanarField or AxisymField) at setting s; n: optional grid size override.
        Returns None if s is infeasible (e.g. the moved sub hits the beam); the core skips None."""
        raise NotImplementedError(TODO)

    def seeds(self, cases, refine):
        """The coarse settings to score, in TODAY's order for this type (golden equality depends on the order).
        `refine` is the module's existing flag (the OG final-design 2-D grid vs the sizing line)."""
        raise NotImplementedError(TODO)

    def steps(self):
        """Pattern-search step sizes (m), largest first, e.g. the OG (0.1 mv lam, 0.04 mv lam, 0.02 lam).
        [] means no local search (every type except OG/OC with refine)."""
        return []

    def centre(self, case):
        """(cx, cy) beam aim in the beam plane: (H, R tan squint) for the single offset dish, (H, 0) for the other
        offset types, (0, 0) for axisymmetric types."""
        return (0.0, 0.0)

    def extras(self, case, s, field, ev):
        """Type-specific row columns after the settings, in a fixed order, e.g. clear_of_beams (OG/OC), or
        squint_walk_mm and inband_if_not_aimed_pct (offset). {} by default."""
        return {}

    def to_settings(self, s):
        """Settings row columns for s in the row's key order and units, e.g. {"sub_dx_mm": .., "sub_dz_mm": ..}."""
        raise NotImplementedError(TODO)

    def u_to_setting(self, u):
        """Setting (tuple, m, in `axes` order) at search coordinates u (see search_axes). Identity by default."""
        return tuple(u)

    def setting_to_u(self, s):
        """Search coordinates of setting s, the inverse of u_to_setting. Identity by default."""
        return tuple(s)

    # ---- outputs of the final design (designer.finalise) ----
    def psi_main_deg(self):
        """Half-angle (deg) of the main rim seen from its focus, for a dual reflector's back lobe
        (designer.front_to_back); None for single reflectors (their feed cone theta0 is used)."""
        return None

    def back_spill_dbi(self):
        """Feed gain (dBi) towards the back axis of the feed power spilled past the lower rim (offset reflectors);
        None where no direct spillover reaches the back axis."""
        return None

    # ---- choice space (class level: designer.design uses it BEFORE any geometry is built) ----
    # A "choice" is the tuple designer._build(spec, D, choice) takes (None = the module's default design), e.g. the
    # horn (theta0, taper_dB, S) for most types. The design search is staged: choice_space(spec) lists the stages and
    # designer._search runs them in order over every candidate dish. A stage is called as
    # stage(spec, D, tried, merit) and returns the choices to evaluate next on dish D; `tried` holds the feasible
    # results so far on that dish (dicts with "choice", "mean", "eta", "rows" and designer.power_need's keys) and
    # merit(result) is the designer's ranking (larger is better). Stage 1 sees tried == []; the later stages run
    # only on dishes with a feasible result, and designer._search drops choices already evaluated on that dish.
    S_REF = 0.12                        # stage-1 reference flare phase error (the listed S closest to it is used)
    search_table_key = "horn_search"    # design.json key of the search table
    search_rows = None                  # (results, chosen, merit) -> table rows; None: designer.horn_table

    @staticmethod
    def horn_of(choice):
        """(theta0, taper_dB, S) of a choice; None for choice None (the module's default horn)."""
        return None if choice is None else tuple(choice[:3])

    @classmethod
    def joint_horn(cls, spec):
        """True if fixed_choices already searches the horn jointly with the reflectors (the vertex Cassegrain):
        Spec.horn_search then only widens that list, and the horn table is always reported."""
        return False

    @classmethod
    def choice_space(cls, spec):
        """The stages of the design search for this spec: the horn-search stages (search_stages) when
        Spec.horn_search is set and the horn is not searched jointly, else the single stage fixed_choices."""
        if spec.horn_search and not cls.joint_horn(spec):
            return cls.search_stages()
        return [lambda spec, D, tried, merit: cls.fixed_choices(spec, D)]

    @classmethod
    def fixed_choices(cls, spec, D):
        """Choices evaluated without a horn search: the module default only."""
        return [None]

    @classmethod
    def search_stages(cls):
        """Horn search: stage 1 sweeps the feed half-angle x edge taper at the reference flare, stage 2 refines
        around the best stage-1 horn."""
        return [cls.stage1, cls.stage2]

    @classmethod
    def stage1(cls, spec, D, tried, merit):
        """Feed half-angle x edge taper at the reference flare (the listed S closest to S_REF, so widening the S list
        does not change stage 1; stage 2 then sweeps every listed S around the best horn)."""
        S_mid = min(spec.horn_S, key=lambda s: (abs(s - cls.S_REF), s))
        return cls.horn_choices(spec, D, [(th, tp, S_mid) for th in spec.horn_theta0_deg for tp in spec.horn_tapers_db])

    @classmethod
    def stage2(cls, spec, D, tried, merit):
        """Around the best horn so far: every other flare S, and the taper +-2 dB (kept within 3-30 dB)."""
        th, tp, S = cls.horn_of(max(tried, key=merit)["choice"])
        horns = [(th, tp, s) for s in spec.horn_S if abs(s - S) > 1e-9]
        horns += [(th, t, S) for t in (tp - 2.0, tp + 2.0) if 3.0 <= t <= 30.0]
        return cls.horn_choices(spec, D, horns)

    @classmethod
    def horn_choices(cls, spec, D, horns):
        """Choices for a list of horns (theta0, taper_dB, S) on dish D: the horns within the size limits."""
        return [h for h in horns if cls.horn_fits(spec, h)]

    @staticmethod
    def horn_limits(spec):
        """Size limits for searched horns (m): user values, or 8 lambda aperture diameter / 25 lambda flare."""
        lam = em.cfg.lam
        return (spec.max_horn_aperture_m or HORN_LIMITS_LAMBDA["aperture_diameter"] * lam,
                spec.max_horn_length_m or HORN_LIMITS_LAMBDA["flare_length"] * lam)

    @classmethod
    def horn_fits(cls, spec, horn):
        """True if the smooth-wall horn (theta0, taper_dB, S) exists and is within the size limits."""
        try:
            hg = horn_geometry(feed(*horn), mm_step=False)
        except ValueError:
            return False
        amax, lmax = cls.horn_limits(spec)
        return 2 * hg["aperture_radius"] <= amax and hg["flare_length"] <= lmax

    @classmethod
    def choice_columns(cls, spec, D, choice):
        """Extra horn-table columns describing the non-horn part of a choice ({} by default)."""
        return {}

    @classmethod
    def aperture_area(cls, spec, D, choice):
        """Radiating aperture area (m^2) for the sizing table's tau floor; None: the circle of diameter D."""
        return None


# ---------------------------------------------------------------------------------------------------------------
# The shared evaluation loop
# ---------------------------------------------------------------------------------------------------------------
def pattern_search(score, start, scored, steps, key, max_iter=10):
    """First-improvement 8-neighbour pattern search over a 2-axis setting, in the settings frame (the offset
    Gregorian's pinned search; search.refine is the N-axis version in the adapter's search frame and skips neighbours
    outside the bounds, so the two are kept apart to keep the goldens)

    score  : callable setting -> (rank key, ev)
    start  : best coarse setting (tuple)
    scored : dict setting -> (rank key, ev), pre-filled with the coarse scores and updated in place (a cache)
    steps  : step sizes (m), largest first; at each step up to max_iter sweeps over the 8 neighbours, moving to a
             neighbour as soon as it scores strictly better (`best` changes inside the neighbour loop)
    key    : rounding function applied to every new setting (og.py uses round(., 5)) so cache hits are exact
    Returns the best setting found.
    """
    best = start
    for step in steps:
        for _ in range(max_iter):
            moved = False
            for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
                kk = key((best[0] + i * step, best[1] + j * step))
                if kk not in scored:
                    scored[kk] = score(kk)
                if scored[kk][0] > scored[best][0]:
                    best, moved = kk, True
            if not moved:
                break
    return best


def _round5(s):
    """og.py's settings key: every coordinate rounded to 0.01 mm, so pattern-search cache hits are exact."""
    return tuple(round(v, 5) for v in s)


FIELD_MEMO = 64      # core.evaluate keeps this many recent fields (~0.2 MB each for the 35 m offset duals)


class _RepointedField(PlanarField):
    """A PlanarField whose beam aim is always `aim_dx` metres (along x, the offset plane) beyond whatever centre it is
    given: core.evaluate and search.aimed_field set (cx, cy) = ad.centre(case) before scoring, and the mount
    re-pointing rides on top of that. The aperture field is shared with the unshifted field (no re-trace)."""

    def __init__(self, base, aim_dx):
        self._aim_dx = aim_dx
        super().__init__(base.f, base.cx, base.cy, base.upsample, base.rect, base.D)

    @property
    def cx(self):
        return self._cx + self._aim_dx

    @cx.setter
    def cx(self, v):
        self._cx = v


class Repointed:
    """Mount re-pointing as one more focus axis: wraps a planar Adapter and adds the aim shift `aim_dx` (m, along x
    in the beam plane, at the rectenna) as the last setting coordinate, bounds +-max_m. The mount absorbs the beam walk
    of an off-line sub move (validation/design_review_repoint.py did this as a post-step on a 2-D sub grid; here the
    search optimises sub move and aim together). Everything else is the wrapped adapter's (attribute delegation).

    A setting is (*sub setting, aim_dx); the seeds are the wrapped seeds at aim 0; rows gain aim_dx_m after the
    sub settings. Only the "global" settings search moves the aim (Spec.repoint_max_m requires it)."""

    def __init__(self, ad, max_m):
        self._ad, self.max_m = ad, float(max_m)
        self.axes = list(ad.axes) + [("aim_dx", "aim_dx_m", -self.max_m, self.max_m)]
        sa = ad.search_axes
        self.search_axes = None if sa is None else list(sa) + [("aim_dx", -self.max_m, self.max_m)]
        self._memo = _field_memo(ad.field)

    def __getattr__(self, name):
        return getattr(self._ad, name)

    def seeds(self, cases, refine):
        return [tuple(s) + (0.0,) for s in self._ad.seeds(cases, refine)]

    def field(self, s, n=None):
        base = self._ad.field(tuple(s[:-1]), n) if n is not None else self._memo(tuple(s[:-1]))
        if base is None:
            return None
        return base if s[-1] == 0.0 else _RepointedField(base, s[-1])

    def u_to_setting(self, u):
        return tuple(self._ad.u_to_setting(tuple(u[:-1]))) + (u[-1],)

    def setting_to_u(self, s):
        return tuple(self._ad.setting_to_u(tuple(s[:-1]))) + (s[-1],)

    def to_settings(self, s):
        out = dict(self._ad.to_settings(tuple(s[:-1])))
        out["aim_dx_m"] = round(float(s[-1]), 3)
        return out

    def extras(self, case, s, field, ev):
        return self._ad.extras(case, tuple(s[:-1]), field, ev)

    def steps(self):
        return self._ad.steps()     # used by search.refine inside the global search's robust step (all axes)


def _field_memo(fn, size=FIELD_MEMO):
    """fn(s) with the last `size` results kept by setting s (a tuple). A field is a pure function of its setting, so
    a cached one is the same object a re-trace would rebuild; _aim re-points it before every use."""
    memo = {}

    def field(s):
        if s in memo:
            memo[s] = memo.pop(s)               # most recently used last
            return memo[s]
        f = memo[s] = fn(s)
        if len(memo) > size:
            del memo[next(iter(memo))]
        return f
    return field


def _aim(ad, field, case):
    """Point a planar field at the case's beam aim (the offset dish's CP-squint aim R tan(squint) depends on R)."""
    if isinstance(field, PlanarField):
        field.cx, field.cy = ad.centre(case)
    return field


def robust_operating(f, rect, spec, case, lossf, ev=None):
    """The robust operating point of field f at a case (Spec.settings_objective "robust" / "margin").

    Densities as Field.score scales them (values x lossf x case.factor). beamdesign.robust.score: the operating horn
    power is p_min_tol_w, the least power at which one set of >= coverage_target_pct cells stays in band for any common
    level error within +-robust_delta_db (power, horn gain, atmosphere, range, model level); where the beam's margin is
    below 2 delta no power does, and the window is centred in the band instead (p_centre_w, robust_ok False).
    Returns (Rectenna metric dict at that power, extra row columns):
      least_source_W  the knife-edge least source power of the same setting (no level error; search.least_power_w)
      margin_dB       band width - spread of the narrowest window holding the target share (robust.score)
      robust_ok       p_min_tol_w exists and fits the power limit (power_w)
    ev: the rank metric dict, returned unchanged when no power window exists at all."""
    import numpy as np
    from . import search
    if getattr(f, "rect", None) is None:             # a field the search traced but core never scored
        f.rect = rect
    sf = lossf * case.factor
    vals = sf * np.asarray(f.values(case), float)
    frac = spec.coverage_target_pct / 100.0
    sc = robust.score(vals, spec.s_lo, spec.s_hi, frac, spec.robust_delta_db)
    p_tol = sc["p_min_tol_w"]
    p_op = float(p_tol if math.isfinite(p_tol) else sc["p_centre_w"])
    line = spec.line_factor
    lp = search.least_power_w(vals, frac, spec.s_lo, spec.s_hi)
    cols = dict(least_source_W=round(lp * line, 1) if math.isfinite(lp) else None,
                margin_dB=round(sc["margin_db"], 3) if math.isfinite(sc["margin_db"]) else None,
                robust_ok=bool(math.isfinite(p_tol) and p_tol <= spec.p_horn_max * (1 + 1e-9)))
    if not math.isfinite(p_op) or p_op <= 0:        # no window at all (fewer lit cells than the target): keep ev
        return ev, cols
    return rect.eval_at(vals, p_op), cols


def evaluate(ad, spec, rect, cases, keep_profiles=False, refine=False, search=None):
    """Operating table of one design: the shared replacement for every geometry module's evaluate() loop.

    ad      : Adapter
    rect    : nearfield.Rectenna.from_spec(spec)
    cases   : list of spec.Case (common.cases_for(spec, distances))
    refine  : passed to ad.seeds(); with ad.steps() non-empty, also runs pattern_search from each case's best seed
    search  : optional callable (ad, case, best_setting, scored) -> setting (search.py) that replaces the
              pattern search, e.g. a dense scan or a robust objective. None: no search hook.

    Steps:
      1. For each seed s (in order): field = ad.field(s); score it at every case; keep only the scores (fields are
         dropped, so memory stays small - as offset_gregorian does).
      2. Per case: best seed by strict `>` on the rank key (ties: first seed); then refine/search if enabled.
      3. Row = case_fields + inband_pct, source_W (= p_horn x line loss), rectenna_W, s_min, s_max
               + ad.to_settings(s) + ad.extras(...) + panel_cols(ev)   [+ profile_* for axisym, + beam/map when
               keep_profiles], with the rows' rounding.
    Returns a dict: dict(mean=<mean inband_pct>, rows=rows, eta=ad.eta, extra=ad.budget["total_db"],
    budget=ad.budget, **ad.summary).

    Details: the field of each case's current best seed is kept (at most one per case), so the row's extras, beam
    and map need no re-trace; a setting found by the search is traced once more. A `search` hook runs whenever it
    is given (with or without refine); the score of the setting it returns is taken from `scored` or computed.
    """
    lossf = ad.lossf
    field = _field_memo(ad.field)               # cases' pattern searches revisit each other's settings

    def score(s, case):
        f = field(s)
        return WORST if f is None else _aim(ad, f, case).score(rect, spec, case, lossf)

    # 1. every seed at every case, in seed order; keep the scores and the current best field per case
    scored = [{} for _ in cases]
    best = [None] * len(cases)                  # per case: (rank key, setting, field)
    for s in ad.seeds(cases, refine):
        f = field(s)
        if f is None:
            continue
        for ci, case in enumerate(cases):
            kv = _aim(ad, f, case).score(rect, spec, case, lossf)
            scored[ci][s] = kv
            if best[ci] is None or kv[0] > best[ci][0]:          # strict: ties keep the first seed
                best[ci] = (kv[0], s, f)
    if any(b is None for b in best):
        raise RuntimeError("no feasible focus setting among the seeds")

    rows = []
    for ci, case in enumerate(cases):
        _, s, f = best[ci]
        # 2. optional local search from the best seed
        if search is not None:
            s2 = search(ad, case, s, scored[ci])
        elif refine and ad.steps():
            s2 = pattern_search(lambda kk: score(kk, case), s, scored[ci], ad.steps(), _round5)
        else:
            s2 = s
        if s2 != s:
            s, f = s2, field(s2)
        if s not in scored[ci]:                  # a searched setting no hook scored: reuse the field just traced
            scored[ci][s] = WORST if f is None else _aim(ad, f, case).score(rect, spec, case, lossf)
        ev = scored[ci][s][1]
        f = _aim(ad, f, case)
        robust_cols = None
        if getattr(spec, "settings_objective", "rank") != "rank":
            ev, robust_cols = robust_operating(f, rect, spec, case, lossf, ev)

        # 3. the row, in the adapter's key order and rounding
        blocks = dict(metrics=dict(inband_pct=round(100 * ev["f_band"], 1),
                                   source_W=round(ev["p_horn"] * spec.line_factor, 1),
                                   rectenna_W=round(ev["p_rect"], 2), s_min=round(ev["s_min"], 2),
                                   s_max=round(ev["s_max"], 2), **(robust_cols or {})),
                      settings=ad.to_settings(s), extras=ad.extras(case, s, f, ev))
        row = dict(case_fields(rect, case))
        for b in ad.row_order:
            row.update(blocks[b])
        row.update(panel_cols(ev))
        if keep_profiles:
            p = ev["p_horn"]
            if isinstance(f, AxisymField) and not case.mp:      # the radial profile is free-space only
                prof = [lossf * v for v in f.profile(case.R, rect.rhos)]
                row["profile_rho_m"] = [round(r, 4) for r in rect.rhos]
                row["profile_W_m2"] = [round(p * case.factor * v, 3) for v in prof]
            row["beam"] = f.beam(case.R, lossf, p)
            row["map"] = f.map(rect, case, lossf, p, row["beam"])
        rows.append(row)
    return dict(mean=sum(r["inband_pct"] for r in rows) / len(rows), rows=rows, eta=ad.eta,
                extra=ad.budget["total_db"], budget=ad.budget, **ad.summary)
