"""Phase 1 tolerances with PO (the 6 lambda sub is outside GO validity): the 0.8 m offset Gregorian with the dual-mode
horn at its PO-optimised sub moves and horn powers (validation/phase1_dual_po_dualmode.log, 200 W source), source =
the horn's mouth currents (validated against PyPO: validation/PYPO_ASSESSMENT.md).

Per range:
  pointing   the rectenna window shifted over one PO field on a finer, larger grid (2.5 cm pitch)
  sub        translation x, y, z and tilt about x, y (through the sub's centre), each a full PO run
  surface    random normal errors on the main dish (Gaussian-correlated, c = 0.1 m), as a phase
             exp(-j k 2 delta cos(psi/2)) on the main-dish PO currents; required power against the error-free one
Coverage at the row's horn power (errors not known at run time); required power for the surface (fixed errors), for the
range's best coverage less 2 points (most ranges cannot reach the 90 % target even without errors).

    python -m validation.phase1_tolerance_po      -> validation/phase1_tolerance_po.json
"""
import json, math, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from reflector_design.beamdesign import em

FOLDER = "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian"
LOG = "validation/phase1_dual_po_dualmode.log"
SUB_MM = (0.5, 1.0, 2.0, 5.0, 10.0)
TILT_DEG = (0.1, 0.2, 0.5, 1.0, 2.0)
SIGMA_MM = (0.25, 0.5, 1.0, 2.0)
N_MC = 6
PAD = 12                                   # extra cells (5 cm) each side for the pointing scan


def one(R):
    from reflector_design.beamdesign import po_dual
    from reflector_design.validation.phase1_dual_po import _setup
    from reflector_design.validation.tolerance_study import tilted_xy, spectral_field
    from reflector_design.beamdesign.pypo_link import rim_points
    d, spec, geo, fp, rect, lossC, ua, _, _ = _setup(FOLDER)
    row = {r["range_m"]: r for r in (json.loads(l) for l in open(LOG, encoding="utf-8") if l.startswith("{"))}[R]
    T = (row["sub_dx_mm"] / 1e3, 0.0, row["sub_dz_mm"] / 1e3)
    pw = row["horn_W"]
    lam, k = em.cfg.lam, em.cfg.k
    lo, hi, frac = spec.s_lo, spec.s_hi, spec.coverage_target_pct / 100
    centre = rim_points(geo, 72).mean(0)
    ax = np.array(geo.feed_axis)
    incident, Pf = po_dual.horn_aperture_source(fp, np.array(geo.Fp) + fp.pc * ax, ax, "lhcp")
    feed = po_dual.horn_feed(fp)
    X0, Y0 = (np.asarray(v) for v in rect.points(geo.H, 0.0))
    cell = X0[1] - X0[0]

    def density(Tq, pts, path_main=None):
        Xs, Js, dAs = po_dual._sub_currents(geo, feed, "lhcp", lam / 5, Tq, incident)
        P, Jm, dAm = po_dual._main_currents(geo, Xs, Js, dAs, lam / 4)
        if path_main is not None:
            Jm = Jm * np.exp(-1j * k * path_main(P))[:, None]
        E, H = po_dual.radiate(P, Jm * dAm[:, None], pts)
        return 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * lossC

    def grid(xs, ys):
        Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
        return np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], -1)

    pts = grid(X0, Y0)
    cov = lambda v, p: float(np.mean((v * p >= lo) & (v * p <= hi)))

    def best_cov(v):
        s = np.sort(v[v > 0])
        j = np.searchsorted(s, s * hi / lo * (1 + 1e-12), side="right")
        return float((j - np.arange(len(s))).max() / len(v))

    def least(v, fr=None):
        fr = frac if fr is None else fr
        s = np.sort(v[v > 0]); kk = int(math.ceil(fr * len(v)))
        j = np.searchsorted(s, s * hi / lo * (1 + 1e-12), side="right")
        ok = (j - np.arange(len(s))) >= kk
        return float(lo / s[ok].max()) if ok.any() else math.inf

    t0 = time.time()
    v0 = density(T, pts)
    c0 = cov(v0, pw)
    fr_s = min(frac, best_cov(v0) - 0.02)          # surface metric: the power for this range's best coverage less 2 points
    p0 = least(v0, fr_s)
    out = dict(range_m=R, sub_move_mm=[row["sub_dx_mm"], row["sub_dz_mm"]], horn_W=pw, coverage=round(c0, 4),
               surface_target_pct=round(100 * fr_s, 1), least_horn_W=round(p0, 1))
    # pointing: one field on a half-pitch, padded grid; windows of the rectenna's cells shifted by whole half-cells
    xs = X0[0] - PAD * cell + np.arange(2 * (len(X0) + 2 * PAD) - 1) * cell / 2
    ys = Y0[0] - PAD * cell + np.arange(2 * (len(Y0) + 2 * PAD) - 1) * cell / 2
    V = density(T, grid(xs, ys)).reshape(len(xs), len(ys))
    i0 = 2 * PAD
    pt = {}
    for sh in range(1, 2 * PAD + 1):
        vals = []
        for dx, dy in ((sh, 0), (-sh, 0), (0, sh), (0, -sh)):
            w = V[i0 + dx: i0 + dx + 2 * len(X0): 2, i0 + dy: i0 + dy + 2 * len(Y0): 2].ravel()
            vals.append(cov(w, pw))
        pt[round(math.degrees(sh * cell / 2 / R), 4)] = vals
    def tol(d_, thr):
        best = 0.0
        for m in sorted(d_):
            if min(d_[m]) < thr - 1e-9:
                break
            best = m
        return best
    out["pointing"] = dict(coverage={"%g deg (%.1f cm)" % (a, 100 * R * math.radians(a)): [round(x, 4) for x in v] for a, v in pt.items()},
                           tol_target_deg_x=tol({a: v[:2] for a, v in pt.items()}, frac), tol_target_deg_y=tol({a: v[2:] for a, v in pt.items()}, frac),
                           tol_2pt_deg_x=tol({a: v[:2] for a, v in pt.items()}, c0 - 0.02), tol_2pt_deg_y=tol({a: v[2:] for a, v in pt.items()}, c0 - 0.02))
    # sub translation and tilt
    sub = {}
    for axn, lab in ((0, "x"), (1, "y"), (2, "z")):
        cv = {}
        for m in SUB_MM:
            cs = []
            for sg in (1, -1):
                t = list(T); t[axn] += sg * m / 1e3
                cs.append(cov(density(tuple(t), pts), pw))
            cv[m] = cs
        sub["translate " + lab] = dict(coverage={"%g mm" % m: [round(x, 4) for x in v] for m, v in cv.items()},
                                       tol_target_mm=tol(cv, frac), tol_2pt_mm=tol(cv, c0 - 0.02))
    for lab, (axd, ayd) in (("x", (1, 0)), ("y", (0, 1))):
        cv = {}
        for a in TILT_DEG:
            cv[a] = [cov(density(tilted_xy(geo, T, centre, sg * a * axd, sg * a * ayd), pts), pw) for sg in (1, -1)]
        sub["tilt about " + lab] = dict(coverage={"%g deg" % a: [round(x, 4) for x in v] for a, v in cv.items()},
                                        tol_target_deg=tol(cv, frac), tol_2pt_deg=tol(cv, c0 - 0.02))
    out["sub"] = sub
    # main surface
    rng = np.random.default_rng(int(R * 10))
    surf = {}
    for sg in SIGMA_MM:
        r_ = []
        for _ in range(N_MC):
            fld = spectral_field(rng, 2, 0.1)
            def path(P, f_=fld, s_=sg / 1e3):
                ch = np.sqrt(geo.f / (geo.f + P[:, 2]))
                return 2 * s_ * f_(P[:, :2]) * ch
            r_.append(least(density(T, pts, path), fr_s) / p0)
        surf["sigma %g mm" % sg] = dict(power_ratio_median=round(float(np.median(r_)), 4), power_ratio_max=round(float(np.max(r_)), 4),
                                        ruze=round(math.exp((2 * k * sg / 1e3) ** 2 * 0.9), 4))
    out["surface"] = surf
    out["secs"] = round(time.time() - t0, 1)
    return out


def main():
    ranges = [5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0]
    res = []
    with ProcessPoolExecutor(max_workers=5) as ex:
        for r in ex.map(one, ranges):
            print(json.dumps({k: r[k] for k in ("range_m", "coverage", "secs")}),
                  "pointing x/y target", r["pointing"]["tol_target_deg_x"], r["pointing"]["tol_target_deg_y"],
                  "| sub tol (target)", {k: v.get("tol_target_mm", v.get("tol_target_deg")) for k, v in r["sub"].items()}, flush=True)
            res.append(r)
    json.dump(dict(design=FOLDER, settings=LOG, cases=res), open("validation/phase1_tolerance_po.json", "w"), indent=1)


if __name__ == "__main__":
    main()
