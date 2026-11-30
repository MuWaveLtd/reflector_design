"""Surface, pointing and focusing tolerances of a saved offset dual design, per altitude, for choosing the reflector
surface (material, panels, structure) and the sub-reflector focusing mechanism.

Model: GO aperture field + Fresnel on the level wing rectenna (the design's own model, valid here: full-scale PO
agrees to 1-2 % and the 35 m design's sub is ~99 lambda; designs/compare35_newphysics/fullscale_po_oc.log).
Densities: field per horn W x the loss budget WITHOUT its surface items (surface errors are applied explicitly here)
x the case factor (level rectenna). Two metrics, depending on whether an error is known when the link runs:

  required power   least horn power that puts >= the target (80 %) of the wing in band. For fixed errors that are
                   measured at commissioning (surface errors, deformations): the transmitter power is re-set
  coverage at P_op for errors not known at run time (pointing, sub position): coverage at the operating power
                   (robust.score: the power that keeps the target for any common level error of +-0.25 dB)

  1 surface      random normal errors on the main dish, Gaussian-correlated over c, rms sigma; path 2 delta cos(psi/2)
                 (psi: angle at the focus). Monte Carlo, against the Ruze prediction exp((2 k sigma cos)^2)
  2 deformation  Zernike shapes (defocus, astigmatism, coma) of rms sigma: required power with the sub at its setting,
                 and with the sub re-positioned in x, y, z (the focusing mechanism absorbing the deformation)
  3 pointing     the rectenna offset by R delta along x (the offset plane, the wing span) and y
  4 sub          translation in x, y, z and tilt about x and y (through the sub's centre) on top of the setting; plus
                 the spot centroid shift each one causes (sub errors steer the beam)

    python -m validation.tolerance_study [design folder] [--retuned] [--best-fit]
        -> <design folder>/tolerances[_retuned][_bestfit].json

--retuned: each altitude at the robustness study's max-margin sub setting (<design>/robustness.log, from
validation/robust_design.py) instead of the least-power setting. The least-power settings sit on the target at
55-60 kft (best coverage at any power = 80 %), so any error there fails; the re-tuned ones keep ~0.5 dB margin.
--best-fit: remove the |A|-weighted least-squares piston, tilt and defocus from the main-dish error maps (sections 1
and 6) before applying them (beamdesign.tolerance.remove_best_fit: the pointing loop and the sub refocus take those
out). Off by default: the plain maps are the pessimistic case the TOLERANCES.md numbers were made with.

The type-agnostic tools (design loading and scoring, random surfaces, Zernike shapes, the refocus search, the spot
centroid, the tolerance read-out and the Monte Carlo driver) are in beamdesign/tolerance.py; this script keeps the
offset-dual hooks the core adapter does not expose: a sub move across the plane of symmetry (y), sub tilts (the
6-number T of OffsetGregorian.aperture_field), a sub surface error (sub_path), the fine ray mesh, and flat facets.
"""
import json, math, os, sys, time
import numpy as np
from reflector_design.beamdesign import tolerance as TL
from reflector_design.beamdesign.search import least_power_w, best_coverage as _best_coverage, cost_value
from reflector_design.beamdesign.geometries.offset_gregorian import NAP
from reflector_design.beamdesign.tolerance import random_surface, spectral_field, zernike, tols, tol_from
from reflector_design.beamdesign import em   # noqa: F401 (moved names)

DESIGN = "designs/compare35_newphysics/offset_cassegrain"
CAP_SOURCE_W = 85e3                                     # magnetron upper limit used in the robustness study
SIGMA_MM = (0.5, 1.0, 2.0, 3.0, 5.0)
CORR_M = (0.5, 2.0, 8.0)
N_MC = 40
SUB_SIGMA_MM = (0.3, 0.5, 1.0, 2.0)
SUB_CORR_M = (0.2, 1.0)
N_COMBINED = 100
# candidate tolerance allocation (1 sigma), about a third of each single-error 2-point tolerance; 'relaxed' = 2x
ALLOC = dict(main_panel_mm=0.7, main_panel_c_m=2.0, main_structure_mm=0.5, main_structure_c_m=8.0, astigmatism_mm=0.7,
             sub_surface_mm=0.3, sub_surface_c_m=0.5, sub_xy_mm=3.0, sub_z_mm=0.7, sub_tilt_deg=0.005,
             pointing_deg=0.0025, level_db=0.1)
FINE = dict(n=3 * NAP)          # 0.12 m cells; aperture_field picks the ray mesh (>= RAYS_PER_CELL rays per cell)
ZERNIKE = ("defocus", "astigmatism 0", "astigmatism 45", "coma x", "coma y")
DEFORM_MM = (0.5, 1.0, 2.0, 3.0)
POINT_DEG = tuple(np.round(np.arange(0.0025, 0.0301, 0.0025), 4))
SUB_MM = (0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0)
TILT_DEG = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5)


# ---- the tolerance_study API other scripts use (validation/band25_35_scan.py, fixed_sub_study.py, tests) -------
def setup(folder):
    """The design as the dict this script always returned (keys of tolerance.Design), plus "design": the Design."""
    D = TL.Design(folder)
    return dict(vars(D), design=D)


def vals(C, fld, case, cx=0.0, cy=0.0):
    """Densities (per horn W, no surface items) of a raw aperture field fld = (xs, ys, A, h), the rectenna offset
    (cx, cy) m from the design's aim point."""
    D = C["design"]
    return D.densities(D.wrap(fld, case).shifted(cx, cy), case)


def least_power(C, v):
    """Least horn power (W) that puts >= frac of the cells in [lo, hi]; inf if no power does (search.least_power_w)."""
    return least_power_w(v, C["frac"], C["lo"], C["hi"])


def best_coverage(C, v):
    """Largest in-band fraction any power gives (search.best_coverage)."""
    return _best_coverage(v, C["lo"], C["hi"])


def cost(C, v):
    """Least power when the target is reachable, else the coverage-shortfall penalty (search.cost_value)."""
    return cost_value(v, C["frac"], C["lo"], C["hi"])


# ---- offset-dual hooks (6-number T, sub surface, facets) ------------------------------------------------------
def with_path(fld, path):
    """Old raw-tuple API kept for validation/thermal_study.py: the field (xs, ys, A, h) with an extra path length (m)
    on every aperture cell, A exp(-j k path). New code uses core.PlanarField.with_path."""
    xs, ys, A, h = fld
    return xs, ys, np.asarray(A) * np.exp(-1j * em.cfg.k * path), h


def dish_coords(geo, xs, ys):
    """Old API kept for validation/thermal_study.py: beamdesign.tolerance.dish_coords with the geometry's f, D, H."""
    return TL.dish_coords(xs, ys, geo.f, geo.D, geo.H)


def rot(axis, ang):
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def tilted(geo, T, centre, axis, deg):
    """6-number T: the sub at setting T, tilted by deg about an axis through its centre (each focus moved on its own)."""
    R = rot(axis, math.radians(deg))
    c = np.asarray(centre, float) + np.asarray(T, float)
    out = []
    for Fq in (np.asarray(geo.F, float), np.asarray(geo.Fp, float)):
        moved = c + R @ (Fq + np.asarray(T, float) - c)
        out += list(moved - Fq)
    return tuple(out)


def tilted_xy(geo, T, centre, ax_deg, ay_deg):
    """6-number T: the sub at setting T (3 numbers) tilted about x then y, through its centre."""
    R = rot((0, 1, 0), math.radians(ay_deg)) @ rot((1, 0, 0), math.radians(ax_deg))
    c = np.asarray(centre, float) + np.asarray(T, float)
    out = []
    for Fq in (np.asarray(geo.F, float), np.asarray(geo.Fp, float)):
        out += list(c + R @ (Fq + np.asarray(T, float) - c) - Fq)
    return tuple(out)


def sub_path_fn(field, sigma):
    """sub_path hook: a normal error sigma * field(X) on the sub adds 2 delta cos(incidence)."""
    return lambda X, cos_inc: 2.0 * sigma * field(X) * cos_inc


def main_map(geo, xs, ys, parts):
    """Main-dish path error (m) on an aperture grid: normal errors from callables of (X, Y, rho, theta), 2 delta cos(psi/2)."""
    X, Y, ch, rho, th, on = TL.dish_coords(xs, ys, geo.f, geo.D, geo.H)
    dl = np.zeros(X.shape)
    for prt in parts:
        dl = dl + prt(X, Y, rho, th)
    return 2 * dl * ch


def fitted(path, fld, geo, best_fit):
    """path with its best-fit piston/tilt/defocus removed when best_fit is set (weights |A| of the raw field fld)."""
    if not best_fit:
        return path
    X, Y = np.meshgrid(np.asarray(fld[0]), np.asarray(fld[1]), indexing="ij")
    return TL.remove_best_fit(path, X, Y, np.abs(np.asarray(fld[2])), geo.D, geo.H)


def mesh_leakage_db(a_mm, d_mm, lam_mm):
    """Power through a square wire mesh at normal incidence, first-order inductive wire-grid model (a << lambda,
    d << a): normalised shunt reactance X = (a/lambda) ln(a / (pi d)), |T|^2 = 4X^2 / (1 + 4X^2). Returns
    (transmitted fraction, reflection loss dB). Check with a full-wave unit cell before choosing a mesh."""
    X = (a_mm / lam_mm) * math.log(a_mm / (math.pi * d_mm))
    t2 = 4 * X * X / (1 + 4 * X * X)
    return t2, -10 * math.log10(1 - t2)


def facet_rms(geo, s, n=12):
    """rms normal error (m) of flat square facets of side s (projected) on the offset paraboloid, each the
    least-squares plane through its patch, area weighted over the dish."""
    f, H, R = geo.f, geo.H, geo.D / 2
    tot, cnt = 0.0, 0
    for x0 in np.arange(H - R, H + R, s):
        for y0 in np.arange(-R, R, s):
            u = x0 + (np.arange(n) + 0.5) * s / n
            v = y0 + (np.arange(n) + 0.5) * s / n
            U, V = np.meshgrid(u, v, indexing="ij")
            m = (U - H) ** 2 + V ** 2 <= R * R
            if m.sum() < 4:
                continue
            x, y = U[m], V[m]
            z = (x * x + y * y) / (4 * f)
            A = np.c_[x, y, np.ones_like(x)]
            res = z - A @ np.linalg.lstsq(A, z, rcond=None)[0]
            cosn = 1 / np.sqrt(1 + (x / (2 * f)) ** 2 + (y / (2 * f)) ** 2)      # vertical -> normal deviation
            tot += float(np.sum((res * cosn) ** 2)); cnt += len(res)
    return math.sqrt(tot / cnt)


def retuned_settings(folder):
    """{altitude_kft: (dx_mm, dz_mm)} from the robustness log (max-margin setting, else the design's own)."""
    out = {}
    path = next(p for p in (os.path.join(folder, "robustness.log"), os.path.join(os.path.dirname(folder), "robustness.log"))
                if os.path.isfile(p))
    for line in open(path, encoding="utf-8"):
        if line.startswith("{") and '"altitude_kft"' in line:
            r = json.loads(line)
            out[r["altitude_kft"]] = tuple((r["retuned"] or r["as_designed"])["sub_move_mm"])
    return out


def scan(D, case, field_at, mags, pop, c0, half):
    """Coverage at P_op and spot shift for an error of each magnitude in mags, both signs: field_at(signed m) -> Field.
    Returns ({m: [cov +m, cov -m]}, {m: largest centroid shift (m)})."""
    cov, shift = {}, {}
    for m in mags:
        cs, sh = [], []
        for sgn in (1, -1):
            fq = field_at(sgn * m)
            cs.append(D.coverage(D.densities(fq, case), pop))
            cq = TL.spot_centroid(fq, case, half)
            sh.append(math.hypot(cq[0] - c0[0], cq[1] - c0[1]))
        cov[m], shift[m] = cs, max(sh)
    return cov, shift


def main(folder=DESIGN, retuned=False, best_fit=False):
    C = setup(folder)
    D = C["design"]
    if retuned:
        rt = retuned_settings(folder)
        for r in D.rows:
            r["sub_dx_mm"], r["sub_dz_mm"] = rt[round(r["altitude_m"] / 0.3048 / 1e3)]
    geo, frac, lam = D.geo, D.frac, em.cfg.lam
    from reflector_design.beamdesign.pypo_link import rim_points
    centre = rim_points(geo, 72).mean(0)
    out = dict(design=folder, settings="retuned (max margin)" if retuned else "as designed (least power)", band=[D.lo, D.hi], target_pct=100 * frac, lam_mm=1e3 * lam, D_m=geo.D, f_m=geo.f,
               loss_without_surface=D.loss, surface_items_removed_db=D.surface_items_db, cases=[])
    if best_fit:
        out["best_fit_removed"] = list(TL.FIT_MODES)
    axis = {name: i for i, (name, _, _, _) in enumerate(D.ad.axes)}       # the adapter's sub axes: dx, dz
    t0 = time.time()
    for case, r in zip(D.cases, D.rows):
        s = D.setting(r)                                  # (dx, dz) m on the adapter's axes
        T = (s[axis["dx"]], 0.0, s[axis["dz"]])           # the same move as the 3-number T of the geometry hooks
        fld = D.field(s, case)
        v0 = D.densities(fld, case)
        p0, pop = D.least_power(v0), D.p_operating(v0)
        alt = round(r["altitude_m"] / 0.3048 / 1e3)
        res = dict(altitude_kft=alt, range_m=round(case.R, 1), sub_setting_mm=[r["sub_dx_mm"], r["sub_dz_mm"]],
                   p0_source_kW=round(p0 * D.line / 1e3, 2), p_op_source_kW=round(pop * D.line / 1e3, 2),
                   coverage_at_p_op=round(D.coverage(v0, pop), 4))
        # 1 surface: random errors, Monte Carlo, against Ruze
        ff = D.wrap(geo.aperture_field(T, **FINE), case)
        vf = D.densities(ff, case)
        pf = D.least_power(vf)
        res["fine_grid_check_pct"] = round(100 * (pf / p0 - 1), 2)            # the fine field against the design's grid
        X, Y, ch, rho, th, on = TL.dish_coords(ff.f[0], ff.f[1], geo.f, geo.D, D.H)
        rng = np.random.default_rng(1)
        surf = {}
        for c in CORR_M:
            for sg in SIGMA_MM:
                def perturb(g, c=c, sg=sg):
                    return ff.with_path(fitted(2 * random_surface(g, X, on, sg / 1e3, c, ff.f[3]) * ch, ff.f, geo, best_fit))
                vs = TL.run(D, case, perturb, N_MC, rng)          # continues the rng stream across (c, sigma)
                ratios = np.array([D.least_power(v) / pf for v in vs])
                cov = [D.coverage(v, pf * pop / p0) for v in vs]
                ruze = math.exp((2 * em.cfg.k * sg / 1e3) ** 2 * float(np.mean(ch[on] ** 2)))
                surf["c %g m, sigma %g mm" % (c, sg)] = dict(
                    power_ratio_median=round(float(np.median(ratios)), 4), power_ratio_p90=round(float(np.quantile(ratios, 0.9)), 4),
                    feasible_pct=round(100 * float(np.mean(ratios * p0 * D.line <= CAP_SOURCE_W)), 1),
                    ruze_ratio=round(ruze, 4), coverage_at_p_op_median=round(float(np.median(cov)), 4))
        res["surface"] = surf
        # 2 deformations: without and with the sub re-positioned in x, y, z (y is not an adapter axis: geometry hook)
        dfm = {}
        for name in ZERNIKE:
            for sg in DEFORM_MM:
                def v_at(Tq):
                    fq = D.wrap(geo.aperture_field(Tq), case)
                    X2, Y2, ch2, rho2, th2, on2 = TL.dish_coords(fq.f[0], fq.f[1], geo.f, geo.D, D.H)
                    z = zernike(name, rho2, th2)
                    z = (z - z[on2].mean()) / z[on2].std()
                    return D.densities(fq.with_path(2 * (sg / 1e3) * z * ch2), case)
                v_fix = v_at(T)
                best, _ = TL.refocus(lambda t: D.cost(v_at(t)), T)
                v_best = v_at(tuple(best))
                dfm["%s %g mm" % (name, sg)] = dict(power_ratio_fixed=round(D.least_power(v_fix) / p0, 4),
                                                    best_coverage_fixed=round(D.best_coverage(v_fix), 4),
                                                    power_ratio_refocused=round(D.least_power(v_best) / p0, 4),
                                                    best_coverage_refocused=round(D.best_coverage(v_best), 4),
                                                    sub_change_mm=[round(1e3 * (best[i] - T[i]), 1) for i in range(3)])
        res["deformation"] = dfm
        # 3 pointing: the rectenna off the beam's aim point (Field.shifted)
        pt = {}
        for deg in POINT_DEG:
            s_ = case.R * math.radians(deg)
            pt[deg] = [D.coverage(D.densities(fld.shifted(cx, cy), case), pop) for cx, cy in ((s_, 0), (-s_, 0), (0, s_), (0, -s_))]
        cov0 = D.coverage(v0, pop)
        res["pointing"] = dict(coverage={"%g deg (%.1f m)" % (k, case.R * math.radians(k)): [round(x, 4) for x in v] for k, v in pt.items()},
                               tolerance_x_deg=tols({k: v[:2] for k, v in pt.items()}, POINT_DEG, frac, cov0),
                               tolerance_y_deg=tols({k: v[2:] for k, v in pt.items()}, POINT_DEG, frac, cov0))
        # 4 sub position and tilt: x and z on the adapter's axes, y and the tilts through the geometry hooks
        half = 1.2 * max(geo.D, lam * case.R / geo.D) * 0.75
        c0 = TL.spot_centroid(fld, case, half)

        def on_axis(i):
            return lambda d: D.field(tuple(v + d / 1e3 if j == i else v for j, v in enumerate(s)), case)
        movers = (("x", on_axis(axis["dx"])), ("y", lambda d: D.wrap(geo.aperture_field((T[0], d / 1e3, T[2])), case)),
                  ("z", on_axis(axis["dz"])))
        sub = {}
        for lab, field_at in movers:
            cov, shift = scan(D, case, field_at, SUB_MM, pop, c0, half)
            sub["translate " + lab] = dict(coverage={"%g mm" % m: [round(x, 4) for x in cov[m]] for m in SUB_MM},
                                           spot_shift_m={"%g mm" % m: round(shift[m], 2) for m in SUB_MM},
                                           tolerance_mm=tols(cov, SUB_MM, frac, cov0))
        for axv, lab in (((1, 0, 0), "x"), ((0, 1, 0), "y")):
            cov, shift = scan(D, case, lambda a_, axv=axv: D.wrap(geo.aperture_field(tilted(geo, T, centre, axv, a_)), case),
                              TILT_DEG, pop, c0, half)
            sub["tilt about " + lab] = dict(coverage={"%g deg" % a: [round(x, 4) for x in cov[a]] for a in TILT_DEG},
                                            spot_shift_m={"%g deg" % a: round(shift[a], 2) for a in TILT_DEG},
                                            tolerance_deg=tols(cov, TILT_DEG, frac, cov0))
        res["sub"] = sub
        # 5 sub surface: random normal errors on the sub (they move with it), Monte Carlo, against Ruze
        rng = np.random.default_rng(2)
        ssurf = {}
        for c in SUB_CORR_M:
            for sg in SUB_SIGMA_MM:
                def perturb(g, c=c, sg=sg):
                    return D.wrap(geo.aperture_field(T, sub_path=sub_path_fn(spectral_field(g, 3, c), sg / 1e3), **FINE), case)
                ratios = np.array([D.least_power(v) / pf for v in TL.run(D, case, perturb, N_MC // 2, rng)])
                ssurf["c %g m, sigma %g mm" % (c, sg)] = dict(power_ratio_median=round(float(np.median(ratios)), 4),
                                                             power_ratio_max=round(float(ratios.max()), 4))
        res["sub_surface"] = ssurf
        # 6 combined Monte Carlo: every error at once. Fixed errors (surfaces, deformation) are measured at
        # commissioning, so the power is re-set to the robust operating power of the deformed beam; run-time errors
        # (sub position and tilt, pointing, level) are then scored at that power.
        comb = {}
        for lab_, fac in (("candidate", 1.0), ("relaxed x2", 2.0)):
            a = {k: (v * fac if not k.endswith("_c_m") else v) for k, v in ALLOC.items()}

            def perturb(g, a=a):
                """One draw, in the fixed order of the rng stream: main surface (panel, structure, astigmatism), sub
                surface, sub position and tilt, pointing, level. Returns (fixed-error field, field with every
                error, level error dB)."""
                f1, f2, ang = spectral_field(g, 2, a["main_panel_c_m"]), spectral_field(g, 2, a["main_structure_c_m"]), g.uniform(0, math.pi)
                parts = [lambda X_, Y_, r_, t_, q=f1: a["main_panel_mm"] / 1e3 * q(np.stack([X_, Y_], -1)),
                         lambda X_, Y_, r_, t_, q=f2: a["main_structure_mm"] / 1e3 * q(np.stack([X_, Y_], -1)),
                         lambda X_, Y_, r_, t_, q=ang: a["astigmatism_mm"] / 1e3 * math.sqrt(6) * r_ ** 2 * np.cos(2 * (t_ - q))]
                sp_ = sub_path_fn(spectral_field(g, 3, a["sub_surface_c_m"]), a["sub_surface_mm"] / 1e3)
                f_s = geo.aperture_field(T, sub_path=sp_, **FINE)
                fs = D.wrap(f_s, case).with_path(fitted(main_map(geo, f_s[0], f_s[1], parts), f_s, geo, best_fit))
                dT = (T[0] + g.normal(0, a["sub_xy_mm"] / 1e3), g.normal(0, a["sub_xy_mm"] / 1e3), T[2] + g.normal(0, a["sub_z_mm"] / 1e3))
                Tt = tilted_xy(geo, dT, centre, g.normal(0, a["sub_tilt_deg"]), g.normal(0, a["sub_tilt_deg"]))
                f_d = geo.aperture_field(Tt, sub_path=sp_, **FINE)
                px, py = (case.R * math.radians(g.normal(0, a["pointing_deg"])) for _ in range(2))
                fd = D.wrap(f_d, case).with_path(fitted(main_map(geo, f_d[0], f_d[1], parts), f_d, geo, best_fit)).shifted(px, py)
                return fs, fd, g.normal(0, a["level_db"])
            covs, pows = [], []
            for v_s, v_d, lvl in TL.run(D, case, perturb, N_COMBINED, 3):
                p_s = D.p_operating(v_s)
                covs.append(D.coverage(v_d, p_s * 10 ** (lvl / 10)))
                pows.append(p_s * D.line)
            covs, pows = np.array(covs), np.array(pows)
            comb[lab_] = dict(allocation=a, p_coverage_ok=round(float(np.mean(covs >= frac)), 3),
                              coverage_median=round(float(np.median(covs)), 4), coverage_p10=round(float(np.quantile(covs, 0.1)), 4),
                              source_kW_median=round(float(np.median(pows)) / 1e3, 2), source_kW_p90=round(float(np.quantile(pows, 0.9)) / 1e3, 2),
                              p_power_within_cap=round(float(np.mean(pows <= CAP_SOURCE_W)), 3))
        res["combined"] = comb
        out["cases"].append(res)
        print("%d kft done (%.0f s): [target, 2-pt loss] pointing x %s y %s deg; sub x %s y %s z %s mm, tilt x %s y %s deg"
              % (alt, time.time() - t0, res["pointing"]["tolerance_x_deg"], res["pointing"]["tolerance_y_deg"],
                 sub["translate x"]["tolerance_mm"], sub["translate y"]["tolerance_mm"], sub["translate z"]["tolerance_mm"],
                 sub["tilt about x"]["tolerance_deg"], sub["tilt about y"]["tolerance_deg"]), flush=True)
    rows = D.rows
    # 7 mesh: wire-grid leakage and flat-facet error
    lam_mm = 1e3 * lam
    out["mesh_leakage"] = [dict(opening_mm=a_, wire_mm=d_, transmitted_pct=round(100 * t2, 3), loss_db=round(db, 4))
                           for a_ in (1.0, 2.0, 3.0, 5.0, 8.0) for d_ in (0.03, 0.1, 0.3)
                           for t2, db in [mesh_leakage_db(a_, d_, lam_mm)]]
    kk = (2 * em.cfg.k) ** 2 * 0.875                       # Ruze exponent per m^2 of normal rms (mean cos^2(psi/2) of this dish)
    out["facets"] = [dict(facet_m=s_, rms_mm=round(1e3 * r_, 3), ruze_power_ratio=round(math.exp(kk * r_ * r_), 4))
                     for s_ in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0) for r_ in [facet_rms(geo, s_)]]
    # 8 wind and dynamic pointing: loads and rates only (deflections need the structure; assumptions in the report)
    A = math.pi * (geo.D / 2) ** 2
    rho_air = 1.07                                          # kg/m^3 at the 1300 m site
    out["wind"] = [dict(wind_m_s=v_, pressure_Pa=round(0.5 * rho_air * v_ ** 2, 1),
                        force_kN_Cd_1p2=round(0.5 * rho_air * v_ ** 2 * 1.2 * A / 1e3, 1),
                        force_kN_Cd_1p5=round(0.5 * rho_air * v_ ** 2 * 1.5 * A / 1e3, 1),
                        moment_kNm_e_0p2D_Cd_1p5=round(0.5 * rho_air * v_ ** 2 * 1.5 * A * 0.2 * geo.D / 1e3, 0))
                   for v_ in (5.0, 10.0, 15.0, 20.0, 25.0)]
    Rmin, Rmax = min(c.R for c in D.cases), max(c.R for c in D.cases)
    out["dynamic_pointing"] = [dict(aircraft_m_s=v_, rate_deg_s_max=round(math.degrees(v_ / Rmin), 4),
                                    lag_ms_for_0p0025deg=round(1e3 * 0.0025 / math.degrees(v_ / Rmin), 0))
                               for v_ in (15.0, 25.0, 40.0, 60.0)]
    out["position_knowledge"] = [dict(position_error_m=e_, deg_at_Rmin=round(math.degrees(e_ / Rmin), 5), deg_at_Rmax=round(math.degrees(e_ / Rmax), 5))
                                 for e_ in (0.02, 0.1, 0.5, 1.0, 3.0)]
    out["sub_stroke_mm"] = dict(x=[min(r["sub_dx_mm"] for r in rows), max(r["sub_dx_mm"] for r in rows)],
                                z=[min(r["sub_dz_mm"] for r in rows), max(r["sub_dz_mm"] for r in rows)])
    name = "tolerances" + ("_retuned" if retuned else "") + ("_bestfit" if best_fit else "") + ".json"
    json.dump(out, open(os.path.join(folder, name), "w"), indent=1)
    return out


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    main(a[0] if a else DESIGN, "--retuned" in sys.argv, "--best-fit" in sys.argv)
