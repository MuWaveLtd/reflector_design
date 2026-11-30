"""AR benchmark: PyPO vs package PO (po_dual), 35 m offset Cassegrain at 1/4 scale (antenna x s, range x s^2, sub moves
unchanged, as validation/pypo_crosscheck.py). Run from the repo root with PYTHONPATH set:
    python ar_bench.py [scale]
Observation: rectenna-sized map around the beam centre plus cuts out to +-30 deg off boresight (same angles at scale)."""
import json, math, os, sys, time
import numpy as np
from reflector_design.beamdesign import pypo_link as pl
pl.THREADS = 2
from reflector_design.beamdesign import em, po_dual
import reflector_design.validation.pypo_crosscheck as C
DESIGN = os.environ.get("AR_DESIGN", r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
OUT = os.path.dirname(os.path.abspath(__file__))
C.DESIGN = DESIGN
s = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25


def ar_db(E, pts, A):
    """co/cross/AR from complex E on transverse basis about the line of sight from A. Returns Lc, Rc amplitudes, AR dB."""
    r = pts - A
    rh = r / np.linalg.norm(r, axis=1)[:, None]
    ex = np.array([1.0, 0, 0]); e1 = ex - (rh @ ex)[:, None] * rh
    e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(rh, e1)
    a, b = np.sum(E * e1, 1), np.sum(E * e2, 1)
    Lc, Rc = np.abs(a + 1j * b) / math.sqrt(2), np.abs(a - 1j * b) / math.sqrt(2)
    return Lc, Rc, 20 * np.log10((Lc + Rc) / np.maximum(np.abs(Lc - Rc), 1e-12))


d, geo, g, fp = C.build(s)
lam = em.cfg.lam
A = np.array([g.H, 0.0, g.z_ap])
res = dict(design=DESIGN, scale=s, cases=[])
rows = [r for r in d["operating"] if (r.get("heading_deg") or 0.0) == 0.0]
seen = {}
for r in rows: seen.setdefault(round(r["range_m"], 1), r)
for R, r in seen.items():
    T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
    Rs = R * s * s; zp = g.z_ap + Rs
    half = 0.75 * max(geo.D, lam * R / geo.D) * s
    th = np.radians(np.linspace(-30, 30, 121)); lat = Rs * np.tan(th)
    sets = {"map": (g.H + np.linspace(-half, half, 21), np.linspace(-half, half, 21)),
            "xcut": (g.H + lat, np.array([-0.5, 0.0, 0.5])), "ycut": (g.H + np.array([-0.5, 0.0, 0.5]), lat)}
    case = dict(range_full_m=R, range_scaled_m=round(Rs, 2), sub_move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]], sets={})
    for name, (xs, ys) in sets.items():
        t0 = time.time()
        py = pl.pypo_run(g, fp, T, (xs, ys, zp)); t1 = time.time()
        pts = py["points"]
        E, H, Pf, nn = po_dual.near_field(g, po_dual.horn_feed(fp), pl.POL, pts, T, source="aperture", fp=fp)
        t2 = time.time()
        Lp, Rp, arp = ar_db(py["E"], pts, A); Lk, Rk, ark = ar_db(E, pts, A)
        if name == "map":
            co = Lp.sum() > Rp.sum()        # handedness: the larger over the map
            pk = Lp.max() if co else Rp.max()
        else:
            co = None
        ang = np.degrees(np.arctan2(np.hypot(pts[:, 0] - A[0], pts[:, 1] - A[1]), pts[:, 2] - A[2]))
        if name != "map":
            mid = np.abs(pts[:, 1] if name == "xcut" else pts[:, 0] - g.H) < 1e-9
            sel = mid
        else:
            sel = np.ones(len(pts), bool)
        np.savez_compressed(os.path.join(OUT, "R%.0f_%s.npz" % (R, name)), pts=pts, Epypo=py["E"], Epkg=E, ang=ang, sel=sel)
        out = dict(secs=dict(pypo=round(t1 - t0), package=round(t2 - t1)), n=int(sel.sum()),
                   dens_ratio=round(float(np.sum(np.abs(E[sel]) ** 2) / np.sum(np.abs(py["E"][sel]) ** 2) * py["p_src"] / Pf), 4))
        for lab, L, Rr, ar in (("pypo", Lp, Rp, arp), ("package", Lk, Rk, ark)):
            cop, crp = (L, Rr) if (co if co is not None else L.sum() > Rr.sum()) else (Rr, L)
            m = sel
            out[lab] = dict(AR_mean_dB=round(float(ar[m].mean()), 2), AR_median_dB=round(float(np.median(ar[m])), 2),
                            AR_max_dB=round(float(ar[m].max()), 2), frac_AR_lt3=round(float((ar[m] < 3).mean()), 3),
                            xpol_peak_dB=round(float(20 * np.log10(crp[m].max() / cop[m].max())), 2))
            if name != "map":
                out[lab]["bins"] = {("%g-%g" % (a, b)): [round(float(np.median(ar[m & (np.abs(ang) >= a) & (np.abs(ang) < b)])), 2),
                                                          round(float(ar[m & (np.abs(ang) >= a) & (np.abs(ang) < b)].max()), 2)]
                                     for a, b in ((0, 1), (1, 5), (5, 10), (10, 20), (20, 30.01))}
        out["AR_diff_dB_median_abs"] = round(float(np.median(np.abs(arp[sel] - ark[sel]))), 3)
        case["sets"][name] = out
        print(R, name, json.dumps(out), flush=True)
    res["cases"].append(case)
    json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1)
