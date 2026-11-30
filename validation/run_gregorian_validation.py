"""Validate the offset-Gregorian (G85) variable-focus model and the near-field propagation.

    python validation/run_gregorian_validation.py            # checks 1-5 (about 3 min)
    python validation/run_gregorian_validation.py --reopt    # adds check 6 (re-optimise the sub move, ~1 h)

Checks
 1. Nominal geometry: exact trace vs beamdesign aperture field (power, efficiency, path spread).
 2. Mizugutch: feed cones map to concentric circles about the aperture centre (equivalent axisymmetric paraboloid).
 3. Propagation: Fresnel kernel vs exact Rayleigh-Sommerfeld, and power through a large plane.
 4. Variable focus: exact aperture path vs the code's virtual-focus phase for each operating-table row.
 5. Coverage: design table vs exact trace at the table's sub move (table power, and power re-tuned).
 6. (--reopt) Coverage with the sub move re-optimised on the exact trace.
Results are written to validation/results.json.
"""
import sys, json, math, pathlib
import numpy as np
from reflector_design.validation.exact_gregorian import Exact, build, fresnel, rayleigh_sommerfeld, og
from reflector_design.beamdesign.nearfield import Rectenna, fresnel_map

ROOT = pathlib.Path(__file__).resolve().parents[1]
DESIGN = ROOT / "designs" / "v2_post_audit" / "offset_gregorian" / "design.json"


def main(reopt=False):
    spec, geo, fp, info = build(0.85)
    ex = Exact(geo, fp)
    d = json.load(open(DESIGN))
    assert abs(1e3 * geo.f - d["geometry"]["main_focal_length"]["mm"]) < 1e-3, "rebuilt geometry differs from design.json"
    ua = np.array(og.slide_axis(geo, d["geometry"]["walk_free_axis_deg"] - math.degrees(geo.psi0)))
    lossf = 10 ** (-d["loss_budget"]["total_db"] / 10)
    rect = Rectenna.from_spec(spec)
    X, Y = rect.points(geo.H)
    out = {}

    # 1 ------------------------------------------------------------------
    nth, nph, thmax = 220, 240, math.radians(48)
    qx, qy, w, L, TH, PH = ex.aperture_rays((0, 0, 0), nth, nph, thmax)
    xs, ys, A, h = geo.aperture_field()
    out["1_nominal"] = dict(
        aperture_power_exact=float(np.sum(ex.U(TH) * np.sin(TH)) * (thmax / nth) * (2 * np.pi / nph)),
        feed_copol_within_32deg=fp.frac_within(32),
        eta_exact=float(abs(w.sum()) ** 2 / (math.pi * (geo.D / 2) ** 2)),
        eta_code=abs(sum(sum(r) for r in A) * h * h) ** 2 / (math.pi * (geo.D / 2) ** 2),
        path_spread_um=float(1e6 * (L.max() - L.min())))
    print("1", out["1_nominal"], flush=True)

    # 2 ------------------------------------------------------------------
    ph = np.linspace(0, 2 * np.pi, 73)[:-1]
    rings = []
    for thd in (5, 10, 20, 32):
        Q, _, _, _ = ex.trace(np.full(ph.shape, math.radians(thd)), ph, np.zeros(3))
        cx, cy = Q[:, 0].mean(), Q[:, 1].mean()
        r = np.hypot(Q[:, 0] - cx, Q[:, 1] - cy)
        rings.append(dict(theta_deg=thd, centre_x_mm=1e3 * cx, H_mm=1e3 * geo.H, radius_mm=1e3 * r.mean(),
                          radius_spread_um=1e6 * (r.max() - r.min()),
                          f_equiv_mm=1e3 * r.mean() / (2 * math.tan(math.radians(thd) / 2))))
    out["2_mizugutch"] = rings
    print("2", rings, flush=True)

    # 3 ------------------------------------------------------------------
    prop = []
    g = np.linspace(-0.5, 0.5, 11)
    for row in d["operating"]:
        if row["range_m"] not in (5.0, 12.5, 20.0, 25.0):
            continue
        R = row["range_m"]
        T = np.array([row["sub_dx_mm"], 0, row["sub_dz_mm"]]) / 1e3
        qx, qy, w, *_ = ex.aperture_rays(T, 150, 160)
        rat = fresnel(qx, qy, w, R, geo.H + g, g) / rayleigh_sommerfeld(qx, qy, w, R, geo.H + g, g)
        G = np.linspace(-4, 4, 161) if R < 10 else np.linspace(-6, 6, 161)
        p_plane = float(fresnel(qx, qy, w, R, geo.H + G, G).sum() * (G[1] - G[0]) ** 2)
        prop.append(dict(R=R, fresnel_over_RS_centre=float(rat[5, 5]), fresnel_over_RS_min=float(rat.min()),
                         fresnel_over_RS_max=float(rat.max()), power_through_plane=p_plane))
    out["3_propagation"] = prop
    print("3", prop, flush=True)

    # 4 + 5 --------------------------------------------------------------
    rows = []
    for row in d["operating"]:
        R, sl = row["range_m"], row["virtual_slide_mm"] / 1e3
        T = np.array([row["sub_dx_mm"], 0, row["sub_dz_mm"]]) / 1e3
        xs, ys, A, h = geo.aperture_field(tuple(ua * sl))
        mc = np.array(fresnel_map(xs, ys, A, h, R, X, Y))
        qx, qy, w, L, TH, PH = ex.aperture_rays(T)
        me = fresnel(qx, qy, w, R, X, Y)
        # aberration: exact eikonal vs the code's virtual-focus eikonal at the same aperture point
        Fv = ex.F + ua * sl
        zq = (qx ** 2 + qy ** 2) / (4 * geo.f)
        dL = L - (np.linalg.norm(np.stack([qx, qy, zq], 1) - Fv, axis=1) + ex.zap - zq)
        wt = np.abs(w) ** 2
        xr = qx - geo.H

        def rms_after(cols):
            M = np.stack(cols, 1)
            c, *_ = np.linalg.lstsq(M * np.sqrt(wt)[:, None], dL * np.sqrt(wt), rcond=None)
            return 1e3 * math.sqrt(np.sum(wt * (dL - M @ c) ** 2) / wt.sum()), c
        r0, _ = rms_after([np.ones_like(xr)])
        r1, c1 = rms_after([np.ones_like(xr), xr, qy])
        r2, _ = rms_after([np.ones_like(xr), xr, qy, xr ** 2 + qy ** 2])
        evc = rect.eval_values([lossf * v for v in rect.masked(mc.tolist())], spec.p_horn_max)
        eve = rect.eval_values([lossf * v for v in rect.masked(me.tolist())], spec.p_horn_max)
        Se = evc["p_horn"] * lossf * me
        rows.append(dict(R=R, sub_dx_mm=row["sub_dx_mm"], sub_dz_mm=row["sub_dz_mm"], virtual_slide_mm=row["virtual_slide_mm"],
                         table_pct=row["inband_pct"], code_recomputed_pct=round(100 * evc["f_band"], 1),
                         exact_table_power_pct=round(float(np.mean((Se >= spec.s_lo) & (Se <= spec.s_hi))) * 100, 1),
                         exact_power_retuned_pct=round(100 * eve["f_band"], 1),
                         exact_smin_smax_at_table_power=[round(float(Se.min()), 1), round(float(Se.max()), 1)],
                         peak_density_ratio_exact_over_code=round(float(me.max() / mc.max()), 3),
                         path_err_rms_mm=round(r0, 2), path_err_rms_after_tilt_mm=round(r1, 2),
                         path_err_rms_after_tilt_defocus_mm=round(r2, 2), residual_tilt_mrad=round(1e3 * c1[1], 2)))
        print("4/5", rows[-1], flush=True)
    out["4_5_variable_focus"] = rows

    # 6 ------------------------------------------------------------------
    if reopt:
        cache, best_rows = {}, []
        for row in d["operating"]:
            R = row["range_m"]
            T0 = np.array([row["sub_dx_mm"], 0, row["sub_dz_mm"]]) / 1e3
            best = None
            for step in (0.016, 0.006, 0.002):
                c = T0 if best is None else best[1]
                for i in range(-3, 4):
                    for j in range(-3, 4):
                        T = c + np.array([i * step, 0, j * step])
                        key = (round(T[0], 4), round(T[2], 4))
                        if key not in cache:
                            cache[key] = ex.aperture_rays(T, 150, 160)
                        qx, qy, w, *_ = cache[key]
                        ev = rect.eval_values([lossf * v for v in rect.masked(fresnel(qx, qy, w, R, X, Y).tolist())], spec.p_horn_max)
                        s = (round(ev["f_band"], 6), ev["p_rect"])
                        if best is None or s > best[0]:
                            best = (s, T, ev)
            _, T, ev = best
            best_rows.append(dict(R=R, table_pct=row["inband_pct"], sub_dx_mm=round(1e3 * T[0], 1), sub_dz_mm=round(1e3 * T[2], 1),
                                  exact_pct=round(100 * ev["f_band"], 1),
                                  source_W=round(ev["p_horn"] * 10 ** (spec.line_loss_db / 10), 1), rectenna_W=round(ev["p_rect"], 2),
                                  s_min=round(ev["s_min"], 1), s_max=round(ev["s_max"], 1)))
            print("6", best_rows[-1], flush=True)
        out["6_reoptimised"] = best_rows

    json.dump(out, open(pathlib.Path(__file__).with_name("results.json"), "w"), indent=1, default=float)


def verify_table(path):
    """Check 7: re-trace every operating-table row of a design.json with the independent numpy tracer at
    the table's own sub move and source power. The Fresnel and exact Rayleigh-Sommerfeld kernels are
    both used, so the in-band % the operator would get is compared with the table's claim."""
    d = json.load(open(path))
    spec, geo, fp, info = build(d["dish_diameter_m"])
    ex = Exact(geo, fp)
    lossf = 10 ** (-d["loss_budget"]["total_db"] / 10)
    rect = Rectenna.from_spec(spec)
    X, Y = rect.points(geo.H)
    rows = []
    for row in d["operating"]:
        R = row["range_m"]
        T = np.array([row["sub_dx_mm"], 0, row["sub_dz_mm"]]) / 1e3
        qx, qy, w, *_ = ex.aperture_rays(T, 300, 320, math.radians(60))
        r = dict(R=R, sub_dx_mm=row["sub_dx_mm"], sub_dz_mm=row["sub_dz_mm"], table_pct=row["inband_pct"])
        for name, kern in (("fresnel", fresnel), ("rs", rayleigh_sommerfeld)):
            S = row["horn_W"] * lossf * kern(qx, qy, w, R, X, Y)
            vals = np.array(rect.masked(S.tolist()))
            r[name + "_pct"] = round(100 * float(np.mean((vals >= spec.s_lo) & (vals <= spec.s_hi))), 1)
            r[name + "_smin_smax"] = [round(float(vals.min()), 1), round(float(vals.max()), 1)]
        print("7", r, flush=True)
        rows.append(r)
    return rows


if __name__ == "__main__":
    if "--verify" in sys.argv:
        p = pathlib.Path(sys.argv[sys.argv.index("--verify") + 1])
        res = verify_table(p)
        json.dump(res, open(pathlib.Path(__file__).with_name("verify_" + p.parent.parent.name + ".json"), "w"), indent=1)
    else:
        main("--reopt" in sys.argv)
