"""Tolerance and perturbation tools for any reflector type.

A saved design is re-built (`Design`) and every perturbation is applied to its aperture field (core.Field), so the
same tools serve every reflector type:

    pointing error    field.shifted(dx, dy)            the rectenna sits (dx, dy) m off the beam's aim point
    surface error     field.with_path(path)            extra aperture path (m): A -> A exp(-j k path)
    focus / sub move  design.field(s, case)            s: a setting on the adapter's axes (ad.axes)
    axisymmetric      AxisymField.to_grid(n)           the radial field rasterised onto a 2-D grid first, so the
                                                       2-D perturbations above apply (Design.field does this)

Densities are scored as in validation/tolerance_study.py (the study this module was moved out of): field per horn W
x the design's loss budget WITHOUT its surface items (surface errors are applied explicitly) x the case factor (level
rectenna). The objectives (least power, best coverage, cost) are the ones in beamdesign/search.py.

Contents
    Design            a saved design folder, re-built, with its density scaling and objectives
    random_surface    Gaussian-correlated random normal-error map on a grid (FFT filter)
    spectral_field    smooth Gaussian random function of position (sum of random cosines), evaluates anywhere
    zernike           the low-order deformation shapes (defocus, astigmatism, coma)
    dish_coords       aperture coordinates of a paraboloid on a field grid (obliquity, normalised radius, angle)
    remove_best_fit   weighted least-squares removal of piston / tilt / defocus from an aperture path map (option)
    refocus           coordinate search of a setting that minimises a cost (sub re-positioned after a deformation)
    spot_centroid     centroid of the -3 dB core of the beam-plane density (how far an error steers the spot)
    tol_from, tols    largest error magnitude that keeps a coverage threshold
    run               Monte Carlo driver: n draws of a perturbation -> densities
"""
import json
import math
import os

import numpy as np

from . import search
from . import core
from . import designer
from . import em
from . import horn
from . import robust
from .nearfield import fresnel_map
from .spec import Spec
from .presets import PHASE3_FREQ_HZ, PHASE3_LINE_LOSS_DB

GRID_N = 128          # default to_grid size for axisymmetric designs (grid-convergence check: tests/test_tolerance_lib.py)
FIT_MODES = ("piston", "tilt", "defocus")


# ---------------------------------------------------------------------------------------------------------------
# A saved design, re-built for perturbation studies
# ---------------------------------------------------------------------------------------------------------------
class Design:
    """A saved design folder (design.json) re-built with its geometry module's adapter.

    Attributes (the keys of validation/tolerance_study.setup's dict, kept for its callers):
      d, spec, geo, fp, info, ad   the design.json dict, Spec, geometry, feed pattern, build info and core.Adapter
      rect, cases, rows            Rectenna, operating cases (spec.cases()) and the saved operating rows (same order)
      loss                         linear loss factor of the saved loss budget WITHOUT its surface items
      surface_items_db             the surface items removed (dB)
      line                         feed-line loss factor (source W = horn W x line)
      frac, lo, hi                 coverage target (fraction) and the band (W/m^2)
      H                            aperture centre offset of an offset dish (geo.H), 0 for axisymmetric types
    """

    def __init__(self, folder, overrides=None):
        """overrides: Spec fields to change (e.g. trade_design's 5.8 GHz / 0.75 dB envelope cases). The saved operating
        rows then do not apply (rows = []) and the loss budget is the re-built adapter's (same items, new spec)."""
        with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
            d = json.load(fh)
        sd = dict(d["spec"], **(overrides or {}))
        spec = Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()
        em.set_frequency(spec.freq_hz)
        horn.use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
        geo, fp, info, ad, rect, cases = designer.build_adapter(spec, d["dish_diameter_m"], designer.infer_choice(d))
        self.folder, self.d, self.spec, self.geo, self.fp, self.info = folder, d, spec, geo, fp, info
        self.ad = ad
        lb = self.ad.budget if overrides else d["loss_budget"]
        surf = sum(i["loss_dB"] for i in lb["items"] if "surface" in i["item"])
        rows = [] if overrides else d["operating"]
        if not overrides:
            assert [round(c.R, 1) for c in cases] == [round(r["range_m"], 1) for r in rows], "cases and rows differ"
        self.rect, self.cases, self.rows = rect, cases, rows
        self.loss = 10 ** (-(lb["total_db"] - surf) / 10)
        self.surface_items_db = surf
        self.line = spec.line_factor
        self.frac, self.lo, self.hi = spec.coverage_target_pct / 100, spec.s_lo, spec.s_hi
        self.H = getattr(geo, "H", 0.0)

    # --- fields ---------------------------------------------------------------------------------------------
    def setting(self, row):
        """The setting tuple (m, in ad.axes order) of a saved operating row (its row_key columns are in mm; the re-pointing aim_dx_m is already in m)."""
        return tuple(row[key] if key.endswith("_m") else row[key] / 1e3 for _, key, _, _ in self.ad.axes)   # aim_dx_m is in m

    def field(self, s, case, n=None):
        """PlanarField of setting s aimed at the case's aim point (ad.centre). An axisymmetric field is rasterised
        with to_grid(n or GRID_N). n is the planar grid size override of ad.field otherwise. None if infeasible."""
        f = self.ad.field(s) if n is None or self.ad.kind == "axisym" else self.ad.field(s, n)
        if f is None:
            return None
        if isinstance(f, core.AxisymField):
            f.rect = self.rect
            f = f.to_grid(n or GRID_N)
        cx, cy = self.ad.centre(case)
        cx += getattr(f, "_aim_dx", 0.0)                 # mount re-pointing (core.Repointed)
        return core.PlanarField(f.f, cx, cy, f.upsample, self.rect, f.D)

    def wrap(self, f, case):
        """PlanarField of a raw aperture field f = (xs, ys, A, h) traced by the caller (e.g. a geometry hook the
        adapter does not expose: a 6-number sub move, a sub surface error, a finer mesh), aimed as field() does.
        shortcut: no upsampler, so a ground-reflection case on a coarse grid is flagged (common.MP_ALIAS), not refined."""
        cx, cy = self.ad.centre(case)
        return core.PlanarField(f, cx, cy, None, self.rect, self.ad.D)

    def densities(self, field, case):
        """Density per horn W at every rectenna cell (cell order): field.values x loss (no surface items) x factor."""
        return np.asarray(field.values(case)) * self.loss * case.factor

    # --- objectives on a density array (search.py's functions with this design's band) -----------------------
    def least_power(self, v):
        """Least horn power (W) that puts >= frac of the cells in band; inf if none does (search.least_power_w)."""
        return search.least_power_w(v, self.frac, self.lo, self.hi)

    def best_coverage(self, v):
        """Largest in-band fraction any power gives (search.best_coverage)."""
        return search.best_coverage(v, self.lo, self.hi)

    def cost(self, v):
        """Least power, or a coverage-shortfall penalty when the target is unreachable (search.cost_value)."""
        return search.cost_value(v, self.frac, self.lo, self.hi)

    def coverage(self, v, p):
        """In-band fraction of the cells at horn power p."""
        s = np.asarray(v) * p
        return float(np.mean((s >= self.lo) & (s <= self.hi)))

    def p_operating(self, v, delta_db=0.25):
        """Robust operating power (robust.score): the power that keeps the target for any common level error of
        +-delta_db, else the band-centre power."""
        sc = robust.score(v, self.lo, self.hi, self.frac, delta_db)
        return sc["p_min_tol_w"] if math.isfinite(sc["p_min_tol_w"]) else sc["p_centre_w"]


# ---------------------------------------------------------------------------------------------------------------
# Random and deterministic surface shapes
# ---------------------------------------------------------------------------------------------------------------
def random_surface(rng, X, on, sigma, c, h):
    """Normal deviation map (m) on the grid of X (cell h), Gaussian correlation exp(-r^2/c^2), rms sigma over the
    cells `on`, zero mean there. White noise filtered by exp(-K^2 c^2 / 8): its power spectrum exp(-K^2 c^2 / 4) is
    the Fourier transform of exp(-r^2/c^2). The FFT is periodic, so the grid should extend ~c beyond the dish."""
    w = rng.standard_normal(X.shape)
    kx = 2 * np.pi * np.fft.fftfreq(X.shape[0], h)
    ky = 2 * np.pi * np.fft.fftfreq(X.shape[1], h)
    K2 = kx[:, None] ** 2 + ky[None, :] ** 2
    dlt = np.real(np.fft.ifft2(np.fft.fft2(w) * np.exp(-K2 * c * c / 8)))
    dlt -= dlt[on].mean()
    return dlt * sigma / dlt[on].std()


def spectral_field(rng, dim, c, n_waves=200):
    """Smooth Gaussian random function of position (dim 2 or 3), unit variance, correlation exp(-r^2/c^2): a sum of
    random cosines with wave vectors N(0, 2/c^2) per component. It evaluates anywhere, so it moves with the part."""
    K = rng.normal(0.0, math.sqrt(2.0) / c, (n_waves, dim))
    ph = rng.uniform(0, 2 * math.pi, n_waves)
    amp = math.sqrt(2.0 / n_waves)

    def f(P):
        P = np.asarray(P, float)
        out = np.zeros(P.shape[:-1])
        for i in range(0, n_waves, 50):
            out += amp * np.cos(P @ K[i:i + 50].T + ph[i:i + 50]).sum(-1)
        return out
    return f


def zernike(name, rho, th):
    """Low-order Zernike shapes on the unit disc (not normalised; callers normalise to unit rms over the dish)."""
    return {"defocus": 2 * rho ** 2 - 1, "astigmatism 0": rho ** 2 * np.cos(2 * th), "astigmatism 45": rho ** 2 * np.sin(2 * th),
            "coma x": (3 * rho ** 3 - 2 * rho) * np.cos(th), "coma y": (3 * rho ** 3 - 2 * rho) * np.sin(th)}[name]


def dish_coords(xs, ys, f, D, H=0.0):
    """Aperture coordinates of a paraboloid (focal length f, projected diameter D, aperture centre at x = H on the
    parent axis' frame) on a field grid: (X, Y, cos(psi/2), rho, theta, on). psi is the angle at the focus
    (rho_focus = f / cos^2(psi/2) = f + z), so a normal surface error delta adds the path 2 delta cos(psi/2);
    rho = distance from the aperture centre / (D/2), theta its angle, on = rho <= 1."""
    X, Y = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
    z = (X * X + Y * Y) / (4 * f)
    cos_half = np.sqrt(f / (f + z))
    rho = np.hypot(X - H, Y) / (D / 2)
    return X, Y, cos_half, rho, np.arctan2(Y, X - H), rho <= 1.0


def remove_best_fit(path, X, Y, weight, D, H=0.0, modes=FIT_MODES):
    """Aperture path map (m) minus its weighted least-squares fit by piston, tilt (x and y) and defocus.

    Why: a tilt of the aperture path only steers the beam (the pointing loop takes it out) and a defocus is taken out
    by the focusing mechanism (sub or feed move), so the loss that remains is that of the residual map (the "best-fit
    paraboloid" convention of reflector tolerance theory). Off by default in every caller; the plain map is the
    pessimistic case.

    Source: Milligan, Modern Antenna Design 2nd ed., Sec. 8-7 "Random phase errors": the phase error loss is
    Eq. (8-21) PEL = exp(-delta^2), with the mean-square phase deviation weighted by the aperture field magnitude,
    Eq. (8-20) delta^2 = (int |E| delta^2 r dr dphi) / (int |E| r dr dphi) (Eq. (8-22) the same for the surface
    tolerance). Removing the components that the pointing / focusing absorb with the same weight |E| is therefore the
    weighted least-squares fit below: it minimises the Eq. (8-20) delta^2 of the residual over those components, i.e.
    maximises the Eq. (8-21) efficiency that remains. (The best-fit paraboloid itself goes back to Ruze, "Antenna
    tolerance theory - a review", Proc. IEEE 54(4), 1966; that paper is not in literature/ and was not read.)

    path   : path error (m) on the field grid
    X, Y   : grid coordinates (dish_coords); D, H the projected diameter and aperture centre (normalise x, y)
    weight : |A| on the grid (Milligan Eq. 8-20 weight); zero outside the aperture, so only illuminated cells count
    modes  : any of "piston", "tilt", "defocus"; defocus is the Zernike shape 2 rho^2 - 1 (as zernike("defocus"))
    """
    u, v = (X - H) / (D / 2), Y / (D / 2)
    cols = []
    if "piston" in modes:
        cols.append(np.ones_like(u))
    if "tilt" in modes:
        cols += [u, v]
    if "defocus" in modes:
        cols.append(2 * (u * u + v * v) - 1)
    unknown = set(modes) - set(FIT_MODES)
    if unknown:
        raise ValueError("unknown best-fit modes %s (use %s)" % (sorted(unknown), FIT_MODES))
    if not cols:
        return path
    B = np.stack([c.ravel() for c in cols], axis=1)
    sw = np.sqrt(np.asarray(weight, float).ravel())
    coef = np.linalg.lstsq(B * sw[:, None], np.asarray(path, float).ravel() * sw, rcond=None)[0]
    return path - (B @ coef).reshape(np.shape(path))


# ---------------------------------------------------------------------------------------------------------------
# Searches and scores
# ---------------------------------------------------------------------------------------------------------------
def refocus(cost, start, steps=(0.05, 0.02, 0.005, 0.001), rel=1e-4):
    """Coordinate search for the setting (tuple, m) with the least cost(setting): at each step size (largest
    first), move +-step along each coordinate while the cost falls by more than the fraction rel. Used to re-position
    the sub after a deformation (the focusing mechanism absorbing it). Returns (best setting list, its cost)."""
    best, cb = list(start), cost(tuple(start))
    for step in steps:
        moved = True
        while moved:
            moved = False
            for ax in range(len(best)):
                for sgn in (1, -1):
                    t = list(best)
                    t[ax] += sgn * step
                    c_ = cost(tuple(t))
                    if c_ < cb * (1 - rel):
                        best, cb, moved = t, c_, True
    return best, cb


def spot_centroid(field, case, half):
    """Centroid (m, beam plane, relative to the rectenna frame) of the -3 dB core of the density on a 41 x 41 grid
    of half-width `half` around the field's aim point (cx, cy). A planar field (axisymmetric: to_grid first)."""
    g = np.linspace(-half, half, 41)
    S = np.asarray(fresnel_map(*field.f, case.R, list(field.cx + g), list(field.cy + g)))
    X, Y = np.meshgrid(g, g, indexing="ij")
    w = np.where(S >= 0.5 * S.max(), S, 0.0)
    return float((w * X).sum() / w.sum()), float((w * Y).sum() / w.sum())


def tol_from(cov, mags, thr):
    """Largest magnitude (both signs) before coverage falls below thr (the scan is in increasing magnitude).
    cov: {magnitude: [coverage at +m, coverage at -m, ...]}."""
    best = 0.0
    for m in mags:
        if min(cov[m]) < thr - 1e-9:
            break
        best = m
    return best


def tols(cov, mags, frac, cov0):
    """(tolerance against the target frac, tolerance for a 2-point coverage loss from the error-free beam cov0)."""
    return tol_from(cov, mags, frac), tol_from(cov, mags, cov0 - 0.02)


def run(design, case, perturb, n, seed):
    """Monte Carlo driver: n draws of perturb(rng), scored at one case.

    perturb : callable rng -> a Field, or a tuple whose Field entries are scored and other entries (e.g. a drawn
              level error) passed through. It must draw everything it needs from rng, in a fixed order.
    seed    : an int, or a numpy Generator to continue (np.random.default_rng returns a Generator unchanged, so
              several calls can share one stream, as the tolerance study's loops do)
    Returns a list of n results: design.densities(field, case) arrays (tuples for tuple draws)."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        p = perturb(rng)
        if isinstance(p, tuple):
            out.append(tuple(design.densities(x, case) if isinstance(x, core.Field) else x for x in p))
        else:
            out.append(design.densities(p, case))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Trade-study metrics for any design (report/TRADE_STUDY_PLAN.md §3 metrics 4-6, task TS2)
# ---------------------------------------------------------------------------------------------------------------
PHASE3 = dict(freq_hz=PHASE3_FREQ_HZ, line_loss_db=PHASE3_LINE_LOSS_DB)
TRADE_RANGES_M = (15e3, 20e3, 24e3)                   # the 6 screening cases of plan §3 item 4: 15/20/24 km x 0/30 deg
TRADE_ANGLES_DEG = (0.0, 30.0)
CAP_SOURCE_W = 85e3                                   # source power cap
SURFACE_GRID_M = 0.125                                # aperture cell for surface maps: c / 4 at the 0.5 m correlation
TRADE_ZERNIKE = ("defocus", "astigmatism 0", "astigmatism 45", "coma x", "coma y")
# unit-rms factors of the zernike() shapes over the unit disc (Noll, J. Opt. Soc. Am. 66(3), 207 (1976): Z =
# sqrt(2 (n + 1)) R_n^m(rho) cos/sin(m theta) has unit rms; defocus n = 2 m = 0 -> sqrt(3), astigmatism n = 2 m = 2 ->
# sqrt(6), coma n = 3 m = 1 -> sqrt(8))
ZERNIKE_RMS1 = {"defocus": math.sqrt(3), "astigmatism 0": math.sqrt(6), "astigmatism 45": math.sqrt(6),
                "coma x": math.sqrt(8), "coma y": math.sqrt(8)}


def trade_design(folder, ranges_m=TRADE_RANGES_M, angles_deg=TRADE_ANGLES_DEG, **overrides):
    """Design re-built at 5.8 GHz / 0.75 dB over the slant envelope ranges x angles (one heading: the design's
    rectenna orientation), one case per (range, angle), as validation/envelope_study.envelope_spec builds it."""
    ov = dict(PHASE3, geometry="slant", altitudes_m=None, ground_offsets_m=None, slant_ranges_m=list(ranges_m),
              slant_angles_deg=list(angles_deg), rectenna_headings_deg=None)
    ov.update(overrides)
    return Design(folder, ov)


def operating_settings(design, cases=None, objective="robust", p_cap_source_w=CAP_SOURCE_W, delta_db=0.25):
    """One sub setting per case by search.dense (line scans over the adapter's search frame, then a pattern search).
    objective "robust": the least robust operating power (search.robust_power, robust.score +-delta_db: the robust setting
    the pointing metric is scored at); "margin": the largest robust.score margin whose operating power fits the cap
    (search.robust with p_budget, as validation/robust_design.retune); "least_power": the least-power optimum.
    Densities as the designer scores them (ad.lossf: the full loss budget incl. the nominal surface items)."""
    import functools
    cases = design.cases if cases is None else cases
    sp, ad = design.spec, design.ad
    obj = (search.robust_power(design.rect, sp, delta_db) if objective == "robust" else
           search.robust(design.rect, sp, delta_db, p_cap_source_w / design.line) if objective == "margin"
           else search.OBJECTIVES[objective](design.rect, sp))
    fld = functools.lru_cache(maxsize=64)(ad.field)
    if objective == "least_power":
        return [tuple(search.dense(ad, case, obj, field=search.aimed_field(ad, design.rect, case, fld))) for case in cases]
    lp = search.least_power(design.rect, sp)
    out = []
    for case in cases:
        field = search.aimed_field(ad, design.rect, case, fld)
        out.append(tuple(search.best_of_two_starts(ad, case, obj, lp, lambda o, st: search.dense(ad, case, o, start=st, field=field), field)))
    return out


def _nominal(design):
    """Factor that puts the nominal surface items back (Design.densities leaves them out): densities x this = the
    designer's own scaling (ad.lossf)."""
    return 10 ** (-design.surface_items_db / 10)


def pointing_offsets(R, mdeg, n_dir=8):
    """Beam-plane offsets (dx, dy) m of the rectenna centre from the beam's aim for a pointing error of mdeg
    millidegrees in n_dir directions (0, 360/n_dir, ... deg from the beam-plane x axis): R tan(theta) (cos, sin)."""
    t = R * math.tan(math.radians(mdeg / 1e3))
    return [(t * math.cos(2 * math.pi * j / n_dir), t * math.sin(2 * math.pi * j / n_dir)) for j in range(n_dir)]


def common_power(vs, frac, lo, hi, delta_db=0.25, step_db=0.002):
    """Least horn power P (W) at which EVERY density array in vs keeps >= frac of its cells in [lo, hi] for any common
    level error within +-delta_db (every power P 10^(e/10), |e| <= delta_db, on a step_db grid); inf if none.

    Below the largest least power of the arrays no common power meets the target, and more than the band width (plus
    2 delta) above it none does, so the grid spans that range. For one array and delta 0 this is search.least_power_w;
    with delta > 0 it lies between least_power_w x 10^(delta/10) and robust.score's p_min_tol_w (which asks for ONE
    fixed set of cells to stay in band; here the in-band cells may change with the error)."""
    lp = max(search.least_power_w(v, frac, lo, hi) for v in vs)
    if not math.isfinite(lp):
        return math.inf
    g = np.arange(0.0, 10 * math.log10(hi / lo) + 2 * delta_db + step_db, step_db)
    P = lp * 10 ** (g / 10)
    ok = np.ones(len(P), bool)
    for v in vs:
        s = np.sort(np.asarray(v, float))
        ok &= (np.searchsorted(s, hi / P, side="right") - np.searchsorted(s, lo / P, side="left")) >= frac * len(s) - 1e-9
    m = int(round(delta_db / step_db))
    if m:
        # robust at j: ok over j-m .. j+m (powers below lp fail, so j < m is never robust)
        c = np.concatenate([[0], np.cumsum(ok)])
        j = np.arange(len(P))
        valid = (j - m >= 0) & (j + m + 1 <= len(P))
        okr = np.zeros(len(P), bool)
        okr[valid] = (c[j[valid] + m + 1] - c[j[valid] - m]) == 2 * m + 1
        ok = okr
    idx = np.flatnonzero(ok)
    return float(P[idx[0]]) if len(idx) else math.inf


def pointing_metric(design, cases=None, settings=None, mdeg=(2.5, 5.0), n_dir=8, delta_db=0.25,
                    cap_source_w=CAP_SOURCE_W):
    """Pointing metric (plan §3 item 4): per case, the least SOURCE power that keeps the coverage target for any
    pointing error up to each mdeg (n_dir directions at every listed magnitude up to it, plus no error) AND any common
    level error within +-delta_db (common_power), at the given sub setting of each case (pass the robust settings,
    operating_settings(objective="robust")). Offsets are in the beam frame (Field.shifted: the beam-normal plane at the
    case range, pointing_offsets). Densities: the designer's scaling (full loss budget incl. nominal surface items).

    Returns {"cases": [...], "worst_kW": {mdeg: worst source kW}, "pass_cap": {mdeg: worst <= cap}}; per case:
    p_least_kW (no error, least power), p_robust_kW (level error only), p_point_kW {mdeg: kW}, worst_dir_deg (the
    direction with the highest single-direction power at the largest mdeg) and coverage_at_p_robust (the worst
    coverage over the largest-mdeg offsets at the robust power of the unperturbed beam)."""
    cases = design.cases if cases is None else cases
    frac, lo, hi, line, k = design.frac, design.lo, design.hi, design.line, _nominal(design)
    out = []
    for case, s in zip(cases, settings):
        f0 = design.field(s, case)
        v0 = design.densities(f0, case) * k
        p_rob = common_power([v0], frac, lo, hi, delta_db)
        res = dict(range_m=round(case.R, 1), slant_deg=round(math.degrees(case.psi), 2), label=case.label,
                   setting_mm=[round(1e3 * x, 2) for x in s],
                   p_least_kW=search.least_power_w(v0, frac, lo, hi) * line / 1e3, p_robust_kW=p_rob * line / 1e3)
        by_m = {m: [design.densities(f0.shifted(dx, dy), case) * k for dx, dy in pointing_offsets(case.R, m, n_dir)]
                for m in mdeg}
        res["p_point_kW"], acc = {}, [v0]
        for m in sorted(mdeg):
            acc = acc + by_m[m]
            res["p_point_kW"][m] = common_power(acc, frac, lo, hi, delta_db) * line / 1e3
        top = max(mdeg)
        per_dir = [common_power([v0, v], frac, lo, hi, delta_db) for v in by_m[top]]
        res["worst_dir_deg"] = 360.0 * int(np.argmax(per_dir)) / n_dir
        res["coverage_at_p_robust"] = (min(design.coverage(v, p_rob) for v in by_m[top]) if math.isfinite(p_rob)
                                       else float("nan"))
        out.append(res)
    worst = {m: max(r["p_point_kW"][m] for r in out) for m in mdeg}
    return dict(cases=out, worst_kW=worst, pass_cap={m: worst[m] <= cap_source_w / 1e3 for m in mdeg},
                mdeg=list(mdeg), n_dir=n_dir, delta_db=delta_db)


# --- surface metric ---------------------------------------------------------------------------------------------
def unit_maps(rng, c, D, H, n_maps, pad=2.0):
    """n_maps unit-rms, zero-mean normal-error maps (callables (X, Y) -> dimensionless) over the projected dish (centre
    (H, 0), diameter D), Gaussian correlation exp(-r^2/c^2): random_surface on a grid padded by pad x c on every side
    (its FFT filter is periodic), cell min(c/6, 0.1 m), interpolated linearly. A callable map belongs to the dish, not
    to a field grid, so a re-traced field (sub moved, axisymmetric to_grid radius changed) sees the same surface."""
    from scipy.interpolate import RegularGridInterpolator
    h = min(c / 6.0, 0.1)
    half = D / 2 + pad * c
    xs = np.arange(-half, half + h, h)
    X, Y = np.meshgrid(xs + H, xs, indexing="ij")
    on = np.hypot(X - H, Y) <= D / 2
    out = []
    for _ in range(n_maps):
        f = RegularGridInterpolator((xs + H, xs), random_surface(rng, X, on, 1.0, c, h), bounds_error=False,
                                    fill_value=0.0)
        out.append(lambda X_, Y_, f=f: f(np.stack([X_, Y_], -1)))
    return out


def zernike_map(name, D, H):
    """Unit-rms (over the projected dish) Zernike shape as a callable (X, Y): ZERNIKE_RMS1 x zernike()."""
    def f(X, Y):
        return ZERNIKE_RMS1[name] * zernike(name, np.hypot(X - H, Y) / (D / 2), np.arctan2(Y, X - H))
    return f


def surface_path(design, field, unit, sigma, tilt=True):
    """Aperture path (m) of a main-surface normal error sigma x unit(X, Y) on the field's grid: 2 delta cos(psi/2)
    (Milligan Eq. 8-23: half-path eps = normal error / sqrt(1 + (r/2f)^2)), with the |A|-weighted best-fit piston and
    tilt removed (remove_best_fit; the pointing loop takes the tilt out)."""
    xs, ys, A = field.f[0], field.f[1], np.asarray(field.f[2])
    X, Y, ch, rho, th, on = dish_coords(xs, ys, design.geo.f, design.ad.D, design.H)
    p = 2.0 * sigma * unit(X, Y) * ch          # no rim mask: rim-cut cells carry field (A = 0 beyond them)
    return remove_best_fit(p, X, Y, np.abs(A), design.ad.D, design.H, ("piston", "tilt")) if tilt else p


def ruze_ratio(design, field, sigma):
    """Plain Ruze power ratio 1/PEL = exp(delta^2) for a normal rms sigma: Milligan Eq. (8-21) PEL = exp(-(4 pi eps0
    / lambda)^2), the effective tolerance eps0 of Eq. (8-22) (|E|-weighted) with eps = delta_n cos(psi/2) (Eq. 8-23).
    A formula value (far-field gain, correlation small against D), not the coverage metric."""
    xs, ys, A = field.f[0], field.f[1], np.abs(np.asarray(field.f[2]))
    X, Y, ch, rho, th, on = dish_coords(xs, ys, design.geo.f, design.ad.D, design.H)
    eps2 = sigma ** 2 * float(np.sum(A * ch ** 2 * on) / np.sum(A * on))
    return math.exp((4 * math.pi / em.cfg.lam) ** 2 * eps2)


def surface_grid(design):
    """Grid size for surface maps, SURFACE_GRID_M cells across D (planar: ad.field's n; axisymmetric: to_grid's n)."""
    return int(math.ceil(design.ad.D / SURFACE_GRID_M / 16.0)) * 16


def robust_cost(design, v, delta_db=0.25):
    """(robust operating power, search cost) of densities v: robust.score's p_min_tol_w (the least horn power that
    keeps the target for any common level error within +-delta_db; inf if none), and a cost that equals it when
    finite and otherwise ranks by margin (1e15 + 1e14 x the margin shortfall, dB), so a refocus can climb out of it."""
    sc = robust.score(v, design.lo, design.hi, design.frac, delta_db)
    p = sc["p_min_tol_w"]
    return p, (p if math.isfinite(p) else 1e15 + 1e14 * (2 * delta_db - sc["margin_db"]))


def _ZERO(X, Y):
    """The error-free surface (unit map 0)."""
    return np.zeros(np.shape(X))


class CaseRefocus:
    """Required power of a main-surface error at one case: the sub fixed at s, refocused along the adapter's FIRST
    search axis only ("axial": the sub's axial shift for the axisymmetric types, the walk-free focus axis for the
    offset duals), or along every search axis ("lateral": the offset duals' across-axis move too; None for one-axis
    types). Required power = the robust operating power (robust_cost: robust.score p_min_tol_w, +-delta_db), and
    the refocus (tolerance.refocus) minimises it. The least power is not used: at 15 km the least-power optimum sits
    on a knife edge (best coverage at any power = the target), where any error makes the target unreachable and a
    refocus jumps between valleys. Ratios are to the error-free power after the SAME refocus (p0_mode), so a refocus
    that would also help a perfect dish is not credited to the error. Fields on the n grid are cached per setting."""

    def __init__(self, design, case, s, n, delta_db=0.25):
        self.d, self.case, self.n, self.cache, self.p0_mode, self.delta = design, case, n, {}, {}, delta_db
        self.u0 = tuple(design.ad.setting_to_u(tuple(s)))
        self.base = self.field(self.u0)
        self.p0 = robust_cost(design, design.densities(self.base, case), delta_db)[0]

    def field(self, u):
        key = tuple(round(x, 7) for x in u)
        if key not in self.cache:
            self.cache[key] = self.d.field(self.d.ad.u_to_setting(key), self.case, self.n)
        return self.cache[key]

    def densities(self, u, unit, sigma):
        f = self.field(u)
        return None if f is None else self.d.densities(f.with_path(surface_path(self.d, f, unit, sigma)), self.case)

    def solve(self, unit, sigma, mode):
        """(robust power ratio to the error-free robust power after the same refocus (inf if unreachable), search
        setting u used); (None, None) for "lateral" on a one-axis type."""
        if mode == "lateral" and len(self.u0) < 2:
            return None, None
        if mode not in self.p0_mode:
            self.p0_mode[mode] = self.least(_ZERO, 0.0, mode)[0]
        p, u = self.least(unit, sigma, mode)
        return p / self.p0_mode[mode], u

    def least(self, unit, sigma, mode):
        """(robust horn power, search setting u) of the error sigma x unit with the sub fixed / refocused."""
        def cost(u):
            v = self.densities(tuple(u), unit, sigma)
            return math.inf if v is None else robust_cost(self.d, v, self.delta)[1]
        u0 = self.u0
        if mode == "fixed":
            u = u0
        elif mode == "axial":
            t, _ = refocus(lambda t: cost(tuple(t) + u0[1:]), u0[:1])
            u = tuple(t) + u0[1:]
        elif mode == "lateral":
            u = tuple(refocus(cost, u0)[0])
        else:
            raise ValueError("mode must be fixed, axial or lateral, not %r" % (mode,))
        return robust_cost(self.d, self.densities(u, unit, sigma), self.delta)[0], u

    def ratio(self, unit, sigma, mode):
        return self.solve(unit, sigma, mode)[0]


def _stats(r):
    r = np.asarray([x for x in r if x is not None], float)
    if not len(r):
        return None
    return dict(median=float(np.median(r)), p90=float(np.quantile(r, 0.9, method="higher")), max=float(r.max()))


def surface_metric(design, cases=None, settings=None, sigma_mm=1.0, corr_m=(0.5, 8.0), n_maps=10, seed=1,
                   sigmas_mm=(0.5, 1.0, 1.5, 2.0, 3.0), zernikes=TRADE_ZERNIKE, limit_ratio=1.10,
                   cap_source_w=CAP_SOURCE_W, n=None):
    """Main-surface metric (plan §3 item 5) at the given sub setting of each case.

    Random maps: n_maps unit maps per correlation length (unit_maps from one seeded stream; the same maps at every
    case and rms: common random numbers), scaled to sigma (normal rms over the projected dish), best-fit piston and
    tilt removed (surface_path). Required power = the robust operating power (robust_cost: the least horn power that
    keeps the target for any common level error within +-0.25 dB; the surface is measured at commissioning, so the
    power is re-set), as a ratio to the error-free power after the same refocus (CaseRefocus), with
      fixed    the sub at its setting
      axial    the sub refocused along its first search axis (the common basis for every type: it absorbs the defocus
               the focusing mechanism can correct)
      lateral  offset duals only: refocused along every search axis (walk-free along + across)
    Zernike: each shape at sigma_mm rms, the same three columns. Ruze: ruze_ratio (formula value only).

    Allowable rms (allowable_rms_mm): the main-surface rms at which the WORST case's median power ratio (axial basis,
    worse correlation) reaches limit_ratio (default 1.10: +10 % source power), linear in (sigma^2, ln ratio) between
    the sigmas_mm points (exact for a Ruze-like exp(a sigma^2) curve). sigma_cap_mm: the rms at which the median
    required SOURCE power (error-free robust power x ratio x line; no nominal surface items, the map IS the surface)
    reaches the cap at some case, over the cases under the cap without error (the others: over_cap_cases);
    allowable_rms_feasible_mm: allowable_rms_mm over those cases only (the ranking basis: the feasible region).
    None when not reached within sigmas_mm."""
    cases = design.cases if cases is None else cases
    n = n or surface_grid(design)
    D, H = design.ad.D, design.H
    sig = sorted(set(list(sigmas_mm) + [sigma_mm]))
    rng = np.random.default_rng(seed)
    maps = {c: unit_maps(rng, c, D, H, n_maps) for c in corr_m}
    out = []
    for case, s in zip(cases, settings):
        cr = CaseRefocus(design, case, s, n)
        res = dict(range_m=round(case.R, 1), slant_deg=round(math.degrees(case.psi), 2), label=case.label,
                   setting_mm=[round(1e3 * x, 2) for x in s], p0_source_kW=cr.p0 * design.line / 1e3,
                   ruze_ratio=ruze_ratio(design, cr.base, sigma_mm / 1e3), random={}, zernike={}, curve={})
        for c in corr_m:
            cols = {"fixed": [], "axial": [], "lateral": []}
            curve = {sg: [] for sg in sig}
            for u in maps[c]:
                for sg in sig:
                    curve[sg].append(cr.ratio(u, sg / 1e3, "axial"))
                cols["axial"].append(curve[sigma_mm][-1])
                cols["fixed"].append(cr.ratio(u, sigma_mm / 1e3, "fixed"))
                cols["lateral"].append(cr.ratio(u, sigma_mm / 1e3, "lateral"))
            res["random"][c] = {k: _stats(v) for k, v in cols.items()}
            res["curve"][c] = {sg: float(np.median(v)) for sg, v in curve.items()}
        for name in zernikes:
            u = zernike_map(name, D, H)
            res["zernike"][name] = {m: cr.ratio(u, sigma_mm / 1e3, m) for m in ("fixed", "axial", "lateral")}
        out.append(res)
    worst = {sg: max(r["curve"][c][sg] for r in out for c in corr_m) for sg in sig}
    ok = [r for r in out if r["p0_source_kW"] * 1e3 <= cap_source_w]
    cap_curve = {sg: max(r["p0_source_kW"] * max(r["curve"][c][sg] for c in corr_m) for r in ok) / (cap_source_w / 1e3)
                 for sg in sig} if ok else None
    return dict(cases=out, sigma_mm=sigma_mm, corr_m=list(corr_m), n_maps=n_maps, grid_n=n, sigmas_mm=sig,
                worst_median_ratio=worst, limit_ratio=limit_ratio, allowable_rms_mm=crossing(sig, worst, limit_ratio),
                allowable_rms_feasible_mm=crossing(sig, {sg: max(r["curve"][c][sg] for r in ok for c in corr_m)
                                                         for sg in sig}, limit_ratio) if ok else None,
                sigma_cap_mm=crossing(sig, cap_curve, 1.0, start=max(r["p0_source_kW"] for r in ok) * 1e3 / cap_source_w)
                if ok else None,
                over_cap_cases=[r["label"] for r in out if r not in ok])


def crossing(sig, y, limit, start=1.0):
    """sigma (mm) where the curve y(sigma) (y(0) = start) first reaches limit, linear in (sigma^2, ln y) between the
    points; None if it is not reached within sig."""
    xs = [0.0] + [s * s for s in sig]
    ys = [math.log(start)] + [math.log(y[s]) if math.isfinite(y[s]) else math.inf for s in sig]
    L = math.log(limit)
    if ys[0] >= L:
        return 0.0
    for i in range(1, len(xs)):
        if ys[i] >= L:
            if not math.isfinite(ys[i]):
                return math.sqrt(xs[i - 1])
            return math.sqrt(xs[i - 1] + (L - ys[i - 1]) * (xs[i] - xs[i - 1]) / (ys[i] - ys[i - 1]))
    return None


# --- actuator metric --------------------------------------------------------------------------------------------
def aperture_tilt(field):
    """(theta_x, theta_y, x_c, y_c): the |A|^2-weighted mean phase gradient of a planar aperture field as a direction,
    -<d phi/dx> / k, and the |A|^2 centroid of the aperture. Paraxially the intensity centroid of
    the propagated field moves in a straight line, x_c(z) = x_c(0) + z <k_x>/k (the first moment of the angular
    spectrum is conserved in Fresnel propagation; Goodman, Introduction to Fourier Optics, Ch. 3-4). Sign: this
    code's path convention A exp(-j k path) steers a path theta x to +R theta (tests/test_tolerance_lib.py), so a
    phase gradient -k theta is the direction +theta."""
    xs, ys, A, h = field.f
    A = np.asarray(A)
    w = np.abs(A) ** 2
    # neighbour-pair form of <d phi/dx>: the phase of sum conj(A_i) A_i+1 (weights |A_i||A_i+1| ~ |A|^2). Exact for a
    # linear phase; a central-difference gradient would half-weight every rim cell (its outer neighbour is 0).
    px, py = np.sum(np.conj(A[:-1, :]) * A[1:, :]), np.sum(np.conj(A[:, :-1]) * A[:, 1:])
    k, W = em.cfg.k, w.sum()
    X, Y = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
    return (-float(np.angle(px)) / (k * h), -float(np.angle(py)) / (k * h),
            float(np.sum(X * w) / W), float(np.sum(Y * w) / W))


def actuator_metric(design, cases=None, settings=None, step_mm=5.0):
    """Actuator metric (plan §3 item 6): the sub stroke over the cases (per setting axis and per search axis, mm) and
    the beam steer per mm of sub move along each setting axis at each case, by central finite differences of
    +-step_mm (second-order accurate, error O(step^2); e.g. Press et al., Numerical Recipes 3rd ed., §5.7):
      steer_core  the -3 dB core centroid (spot_centroid) at range R: d(centroid)/d(move) / R, mdeg per mm
      steer_aper  the paraxial centroid identity (aperture_tilt): d(x_c(0)/R + theta)/d(move), mdeg per mm - a
                  cross-check of steer_core, not identical to it (the full-plane centroid includes the sidelobes)
    (x, y) are beam-plane components (x: the offset plane of an offset dish). An axisymmetric axial move steers 0."""
    cases = design.cases if cases is None else cases
    ad = design.ad
    names = [a[0] for a in ad.axes]
    stroke = {nm: 1e3 * (max(s[i] for s in settings) - min(s[i] for s in settings)) for i, nm in enumerate(names)}
    us = [ad.setting_to_u(tuple(s)) for s in settings]
    unames = [a[0] for a in (ad.search_axes or ad.axes)]
    stroke_u = {nm: 1e3 * (max(u[i] for u in us) - min(u[i] for u in us)) for i, nm in enumerate(unames)}
    h, sc = step_mm / 1e3, 1e3 * math.degrees(1.0) / (2 * step_mm)

    def bump(v, i, d):
        return tuple(x + (d if j == i else 0.0) for j, x in enumerate(v))
    out = []
    for case, s in zip(cases, settings):
        half = 0.75 * max(ad.D, em.cfg.lam * case.R / ad.D)
        res = dict(range_m=round(case.R, 1), slant_deg=round(math.degrees(case.psi), 2), label=case.label,
                   setting_mm=[round(1e3 * x, 2) for x in s], steer_core_mdeg_per_mm={}, steer_aper_mdeg_per_mm={})
        u = ad.setting_to_u(tuple(s))
        # setting axes, then the search axes (the offset duals' walk-free along / across) when they differ
        moves = [(nm, bump(s, i, h), bump(s, i, -h)) for i, nm in enumerate(names)]
        if ad.search_axes:
            moves += [(nm, ad.u_to_setting(bump(u, i, h)), ad.u_to_setting(bump(u, i, -h))) for i, nm in enumerate(unames)]
        for nm, sp_, sm_ in moves:
            fp, fm = design.field(sp_, case), design.field(sm_, case)
            if fp is None or fm is None:
                res["steer_core_mdeg_per_mm"][nm] = res["steer_aper_mdeg_per_mm"][nm] = None
                continue
            cp, cm = spot_centroid(fp, case, half), spot_centroid(fm, case, half)
            res["steer_core_mdeg_per_mm"][nm] = [sc * (cp[0] - cm[0]) / case.R, sc * (cp[1] - cm[1]) / case.R]
            tp, tm = aperture_tilt(fp), aperture_tilt(fm)
            res["steer_aper_mdeg_per_mm"][nm] = [sc * ((tp[2] - tm[2]) / case.R + tp[0] - tm[0]),
                                                 sc * ((tp[3] - tm[3]) / case.R + tp[1] - tm[1])]
        out.append(res)
    return dict(cases=out, stroke_mm=stroke, stroke_search_mm=stroke_u, step_mm=step_mm, axes=names,
                search_axes=unames)
