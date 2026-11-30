"""Tier B PyPO benchmarks (validation/PYPO_BENCHMARKS_2.md): cheap full-scale and scale-model code-vs-code checks.

  B1  The 2 m Phase 1 replica of the 35 m offset Cassegrain (report/PHASE1_PLAN.md), at the 65 and 75 kft rows.
      (a) Where the ~1.2 % PyPO-vs-ours offset comes from (phase1_replan_pypo.log: core mean ratio 0.988 at 2 m,
          0.996 at 3 m, 0.9996 at 1/4 scale): each code's sub and main sampling refined on its own.
      (b) Sub fine-steering gain, spot centroid shift per mm of sub move (+-2 mm in x and z), against the replica PO
          values of PHASE1_PLAN.md Sec. 4.3 (-5.1 / -11.5 milli-D per mm at 65 kft, -5.8 / -13.7 at 75 kft).
  B2  The 1/4-scale 35 m offset Cassegrain (pypo_crosscheck's model, 0.07 % rms at the 75 kft setting): rigid sub
      perturbations about that setting, +10 mm in x, y and z, and 0.2 deg tilts about x and y (PyPO rotates its sub
      grid about the rim centroid; ours moves the two foci by the same rotation, po_dual.foci_shifts' 6-number
      setting). Compared: the density response (perturbed / nominal) and the spot centroid shift.
  B3  Spillover bookkeeping: feed power intercepted by the sub and sub-scattered power intercepted by the main dish,
      as Poynting flux through each surface, PyPO vs ours vs the GO ray bookkeeping (trade_metrics._spill_offset),
      and the PO loss beyond GO beside the design's "sub diffraction" item (Milligan Table 8-4).

    python -m validation.pypo_tierB [B1 B2 B3 B3full]      -> validation/pypo_tierB.json (resumable per part)
"""
import json, math, os, sys, time
import numpy as np

from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign import trade_metrics as tm
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.pypo_link import MM, ETA, POL
from reflector_design.beamdesign import em
from reflector_design.validation.pypo_crosscheck import build

OUT = os.path.join("validation", "pypo_tierB.json")
STEER_MM = 2.0


def obs_grid(g, half, n, R):
    U = np.linspace(-half, half, n)
    return (g.H + U, U, g.z_ap + R)


def ordered(py, xs, ys):
    """PyPO's plane points in (x, y) ij order of the obs axes; returns the index permutation."""
    pts = py["points"]
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    idx = np.lexsort((pts[:, 1], pts[:, 0]))
    assert np.allclose(pts[idx, 0], Xg.ravel(), atol=1e-6) and np.allclose(pts[idx, 1], Yg.ravel(), atol=1e-6), "grid mismatch"
    return idx, Xg.shape


def rot_matrix(axis, deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    if axis == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    if axis == "y":
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def tilted_T(g, T, axis, deg, pivot):
    """6-number sub setting: both foci of the sub moved by T, then rotated about pivot (right-handed, as PyPO)."""
    Rm = rot_matrix(axis, deg)
    F, Fq = np.array(g.F, float) + T, np.array(g.Fp, float) + T
    F2, Fq2 = Rm @ (F - pivot) + pivot, Rm @ (Fq - pivot) + pivot
    return tuple(np.r_[F2 - np.array(g.F), Fq2 - np.array(g.Fp)])


def ours(g, fp, T, pts, sub_step=None, main_step=None):
    E, H, Pf, n = po_dual.near_field(g, po_dual.horn_feed(fp), POL, pts, tuple(T), sub_step=sub_step, main_step=main_step,
                                     source="aperture", fp=fp)
    return 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf, E, n


def centroid(S, X, Y):
    w = np.where(S >= 0.5 * S.max(), S, 0.0)
    return float(np.sum(w * X) / w.sum()), float(np.sum(w * Y) / w.sum())


def core_cmp(a, b):
    core = b >= 0.5 * b.max()
    return dict(core_mean_ratio=round(float(a[core].mean() / b[core].mean()), 5),
                core_rms_pct=round(100 * float(np.sqrt(np.mean((a - b)[core] ** 2)) / b[core].mean()), 3),
                peak_ratio=round(float(a.max() / b.max()), 5))


# ----------------------------------------------------------------------------- B1
def part_B1(rows=(2, 4), D=2.0):
    d, geo, g, fp = build(D / 35.0)
    lam = em.cfg.lam
    s = D / geo.D
    out = dict(D_m=D, sub_diameter_lambda=None, rows={})
    for row in rows:
        r = d["operating"][row]
        T0 = np.array([r["sub_dx_mm"], 0.0, r["sub_dz_mm"]]) / 1e3
        R1 = r["range_m"] * s * s
        xs, ys, z = obs_grid(g, 0.9 * D, 49, R1)
        res = dict(range_P3_m=round(r["range_m"]), range_P1_m=round(R1, 2), move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]])
        # (a) sampling: PyPO default (sub lambda/5, main lambda/3), PyPO refined, ours default / refined
        t0 = time.time()
        variants = dict(pypo_default=(5, 3), pypo_sub10=(10, 3), pypo_main8=(5, 8), pypo_both=(10, 8))
        S = {}
        for name, (sd, md) in variants.items():
            py = pl.pypo_run(g, fp, T0, (xs, ys, z), sub_div=sd, main_div=md)
            idx, shp = ordered(py, xs, ys)
            S[name] = (np.asarray(py["poynting_z"]) / ETA)[idx]
            pts = py["points"][idx]
            res.setdefault("pypo_points", {})[name] = dict(n_sub=py["n_sub"], n_main=py["n_main"], secs=py["secs"])
        for name, (ss, ms) in dict(ours_default=(None, None), ours_sub10=(lam / 10, None), ours_sub20=(lam / 20, None),
                                   ours_main8=(None, lam / 8), ours_both=(lam / 20, lam / 8)).items():
            Sb, _, n = ours(g, fp, T0, pts, ss, ms)
            S[name] = Sb
            res.setdefault("ours_points", {})[name] = n
        ref = S["ours_both"]
        res["vs_ours_most_refined"] = {k: core_cmp(v, ref) for k, v in S.items()}
        res["pypo_both_vs_ours_both"] = core_cmp(S["pypo_both"], S["ours_both"])
        # (b) steering gain about T0 (milli-D per mm), on the 49 x 49 grid
        X, Y = pts[:, 0], pts[:, 1]
        gains = {}
        for code in ("pypo", "ours"):
            gg = {}
            for ax, e in (("x", np.array([1.0, 0, 0])), ("z", np.array([0, 0, 1.0]))):
                c = []
                for sgn in (1, -1):
                    T = T0 + sgn * STEER_MM / 1e3 * e
                    if code == "pypo":
                        py = pl.pypo_run(g, fp, T, (xs, ys, z))
                        Sv = (np.asarray(py["poynting_z"]) / ETA)[ordered(py, xs, ys)[0]]
                    else:
                        Sv = ours(g, fp, T, pts)[0]
                    c.append(centroid(Sv, X, Y)[0])
                gg["d_" + ax] = round(1e3 * (c[0] - c[1]) / D / (2 * STEER_MM), 3)
            gains[code] = gg
        res["steer_milliD_per_mm"] = gains
        res["secs"] = round(time.time() - t0, 1)
        out["rows"][str(row)] = res
        print(json.dumps({"B1 row %d" % row: res}), flush=True)
    out["plan_sec_4_3_replica_PO"] = {"2": dict(d_x=-5.1, d_z=-11.5), "4": dict(d_x=-5.8, d_z=-13.7)}
    return out


# ----------------------------------------------------------------------------- B2
def part_B2(scale=0.25, R_full=21652.6):
    d, geo, g, fp = build(scale)
    lam = em.cfg.lam
    rows = {round(r["range_m"], 1): r for r in d["operating"]}
    r = rows[round(R_full, 1)]
    T0 = np.array([r["sub_dx_mm"], 0.0, r["sub_dz_mm"]]) / 1e3
    Rs = R_full * scale * scale
    half = 0.75 * max(geo.D, lam * R_full / geo.D) * scale
    xs, ys, z = obs_grid(g, half, 41, Rs)
    lay = pl.sub_layout(g, pl.System(verbose=False))
    pivot = lay["rim"].mean(0) / MM + T0
    cases = {"nominal": (T0, None), "dx+10mm": (T0 + [0.01, 0, 0], None), "dy+10mm": (T0 + [0, 0.01, 0], None),
             "dz+10mm": (T0 + [0, 0, 0.01], None), "tilt_y+0.2deg": (T0, ("y", 0.2)), "tilt_x+0.2deg": (T0, ("x", 0.2))}
    S, out = {}, dict(scale=scale, range_full_m=R_full, move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]], pivot_m=np.round(pivot, 4).tolist(), cases={})
    pts = None
    for name, (T, rot) in cases.items():
        t0 = time.time()
        if rot is None:
            py = pl.pypo_run(g, fp, T, (xs, ys, z))
            Tb = T
        else:
            ang = np.zeros(3); ang["xyz".index(rot[0])] = rot[1]
            py = pl.pypo_run(g, fp, T, (xs, ys, z), sub_rot_deg=ang, sub_pivot=pivot)
            Tb = tilted_T(g, T, rot[0], rot[1], pivot)
        idx, _ = ordered(py, xs, ys)
        pts = py["points"][idx]
        Sp = (np.asarray(py["poynting_z"]) / ETA)[idx]
        Sb, _, _ = ours(g, fp, Tb, pts)
        S[name] = (Sp, Sb)
        X, Y = pts[:, 0], pts[:, 1]
        c = dict(pypo=centroid(Sp, X, Y), ours=centroid(Sb, X, Y))
        e = dict(pypo_vs_ours=core_cmp(Sp, Sb), centroid_mm=dict(pypo=[round(1e3 * v, 1) for v in c["pypo"]], ours=[round(1e3 * v, 1) for v in c["ours"]]),
                 secs=round(time.time() - t0, 1))
        if name != "nominal":
            Sp0, Sb0 = S["nominal"]
            c0p, c0b = centroid(Sp0, X, Y), centroid(Sb0, X, Y)
            core = Sb0 >= 0.5 * Sb0.max()
            rp, rb = Sp[core] / Sp0[core], Sb[core] / Sb0[core]
            e["response"] = dict(pypo_mean=round(float(rp.mean()), 5), ours_mean=round(float(rb.mean()), 5),
                                 rms_diff_pct=round(100 * float(np.sqrt(np.mean((rp - rb) ** 2))), 3),
                                 shift_mm=dict(pypo=[round(1e3 * (c["pypo"][i] - c0p[i]), 2) for i in (0, 1)],
                                               ours=[round(1e3 * (c["ours"][i] - c0b[i]), 2) for i in (0, 1)]))
        out["cases"][name] = e
        print(json.dumps({"B2 " + name: e}), flush=True)
    return out


# ----------------------------------------------------------------------------- B3
def _flux(P, n, area, E, H):
    """Power through a surface: sum Re(E x H*) . n dA / 2, as |.| (the normal may face either way)."""
    return abs(float(np.sum(np.sum(0.5 * np.real(np.cross(E, np.conj(H))) * n, 1) * area)))


def _kernel_area(sysm, name):
    """A uv grid's area elements with PyPO's runPO weighting: half weight on the first and last u nodes
    (CPU/Propagation.h), so the sum matches what the PO kernel integrates."""
    gr = sysm.generateGrids(name)
    A = np.array(gr.area, float)
    A[0, :] *= 0.5
    A[-1, :] *= 0.5
    pts = np.stack([gr.x, gr.y, gr.z], -1).reshape(-1, 3) / MM
    nrm = np.stack([gr.nx, gr.ny, gr.nz], -1).reshape(-1, 3)
    return pts, nrm, A.reshape(-1) / 1e6


def part_B3(scale=0.25, R_full=21652.6, sub_div=5, flux_div=1.5):
    d, geo, g, fp = build(scale)
    lam = em.cfg.lam
    rows = {round(r["range_m"], 1): r for r in d["operating"]}
    r = rows[round(R_full, 1)]
    T0 = np.array([r["sub_dx_mm"], 0.0, r["sub_dz_mm"]]) / 1e3
    t0 = time.time()
    sysm = pl.System(verbose=False)
    xf, yf, zf = pl.frame(g)
    p_src = pl.add_feed(sysm, fp, g.Fp, xf, yf, zf)
    lay = pl.sub_layout(g, sysm)
    sub_grid, main_grid = pl.po_grids(g, lay, sub_div, flux_div)
    pl.add_dual(sysm, g, T0, lay, sub_grid, main_grid)
    th = pl.THREADS
    sysm.runPO(dict(t_name="sub", s_current="src", mode="EH", name_EH="EH_sub", device="CPU", nThreads=th))
    sysm.runPO(dict(t_name="sub", s_current="src", mode="JM", name_JM="JM_sub", device="CPU", nThreads=th))
    sysm.runPO(dict(t_name="main", s_current="JM_sub", mode="EH", name_EH="EH_main", device="CPU", nThreads=th))
    t_py = time.time() - t0
    Ps, ns, As = _kernel_area(sysm, "sub")
    Pm, nm, Am = _kernel_area(sysm, "main")
    f = sysm.fields
    EHs = [np.stack([getattr(f["EH_sub"], c) for c in ("Ex", "Ey", "Ez")], -1).reshape(-1, 3),
           np.stack([getattr(f["EH_sub"], c) for c in ("Hx", "Hy", "Hz")], -1).reshape(-1, 3)]
    EHm = [np.stack([getattr(f["EH_main"], c) for c in ("Ex", "Ey", "Ez")], -1).reshape(-1, 3),
           np.stack([getattr(f["EH_main"], c) for c in ("Hx", "Hy", "Hz")], -1).reshape(-1, 3)]
    # PyPO's H is eta H: Re(E x H_py*) / 2 = eta S
    py_sub = _flux(Ps, ns, As, *EHs) / ETA / p_src
    py_main = _flux(Pm, nm, Am, *EHm) / ETA / p_src
    # ours: the same surfaces' points; our horn mouth currents onto the sub; our sub currents onto the main
    t0 = time.time()
    ax = np.array(g.feed_axis)
    inc, Pf = po_dual.horn_aperture_source(fp, np.array(g.Fp) + fp.pc * ax, ax, POL)
    Eo, Ho = inc(Ps)
    bd_sub = _flux(Ps, ns, As, Eo, Ho) / Pf
    Xs, Js, dAs = po_dual._sub_currents(g, po_dual.horn_feed(fp), POL, lam / 5, tuple(T0), inc)
    Em, Hm = po_dual.radiate(Xs, Js * dAs[:, None], Pm)
    bd_main = _flux(Pm, nm, Am, Em, Hm) / Pf
    t_bd = time.time() - t0
    go = tm._spill_offset(g, fp, tuple(T0))
    ds = 2 * lay["l_ax"] / MM
    out = dict(scale=scale, range_full_m=R_full, move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]], p_src_ratio_pypo_over_ours=round(p_src / Pf, 5),
               intercepted_by_sub=dict(pypo=round(py_sub, 5), ours=round(bd_sub, 5), go=round(1 - go["spill_sub"], 5)),
               intercepted_by_main=dict(pypo=round(py_main, 5), ours=round(bd_main, 5), go=round(go["on_aperture"], 5)),
               po_loss_beyond_go_dB=dict(pypo=round(-10 * math.log10(py_main / go["on_aperture"]), 4), ours=round(-10 * math.log10(bd_main / go["on_aperture"]), 4)),
               n=dict(sub=int(len(Ps)), main_flux=int(len(Pm)), ours_sub=int(len(Xs))), secs=dict(pypo=round(t_py, 1), ours=round(t_bd, 1)),
               sub_long_axis_lambda=round(ds / lam, 1))
    print(json.dumps({"B3 scale %g" % scale: out}), flush=True)
    return out


def main(parts):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in parts:
        if p == "B1":
            res["B1"] = part_B1()
        elif p == "B2":
            res["B2"] = part_B2()
        elif p == "B3":
            res["B3_quarter"] = part_B3(0.25)
        elif p == "B3full":
            res["B3_full"] = part_B3(1.0, sub_div=4, flux_div=1.0)
        json.dump(res, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    pl.pypo()
    main(sys.argv[1:] or ["B1", "B2", "B3"])
