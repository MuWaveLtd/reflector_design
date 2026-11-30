"""Finely sampled AR cuts, PyPO vs package PO (stage 2). 35 m offset Cassegrain at 1/4 scale, heading 0.
One PyPO sub->main current run per case, then several observation planes. Run: python ar_fine.py [scale]"""
import json, math, os, sys, time
import numpy as np
from reflector_design.beamdesign import pypo_link as pl
pl.THREADS = 2
from reflector_design.beamdesign import em, po_dual
import reflector_design.validation.pypo_crosscheck as C
C.DESIGN = os.environ.get("AR_DESIGN", r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
OUT = os.path.dirname(os.path.abspath(__file__)); MM = pl.MM
s = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
only = [float(a) for a in sys.argv[2:]]


def ar(E, pts, A):
    r = pts - A; rh = r / np.linalg.norm(r, axis=1)[:, None]
    e1 = np.array([1., 0, 0]) - rh[:, 0][:, None] * rh; e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(rh, e1)
    a, b = np.sum(E * e1, 1), np.sum(E * e2, 1)
    return np.abs(a + 1j * b) / 2 ** .5, np.abs(a - 1j * b) / 2 ** .5      # |L|, |R| (either may be co)


def pypo_multi(g, fp, T, planes):
    """horn mouth -> sub -> main once, then E on each xy plane (xs, ys, z); returns [(pts, E)], p_src"""
    sysm = pl.System(verbose=False)
    xf, yf, zf = pl.frame(g)
    p_src = pl.add_feed(sysm, fp, g.Fp, xf, yf, zf)
    lay = pl.sub_layout(g, sysm)
    pl.add_dual(sysm, g, T, lay, *pl.po_grids(g, lay, 5, 3))
    src = "src"
    for t in ("sub", "main"):
        sysm.runPO(dict(t_name=t, s_current=src, mode="JM", name_JM="JM_" + t, device="CPU", nThreads=pl.THREADS)); src = "JM_" + t
    res = []
    for k, (xs, ys, z) in enumerate(planes):
        n = "obs%d" % k
        sysm.addPlane(dict(name=n, gmode="xy", lims_x=np.array([xs[0], xs[-1]]) * MM, lims_y=np.array([ys[0], ys[-1]]) * MM,
                           gridsize=np.array([len(xs), len(ys)])))
        sysm.translateGrids(n, np.array([0.0, 0.0, z * MM]))
        sysm.runPO(dict(t_name=n, s_current=src, mode="EH", name_EH="EH_" + n, device="CPU", nThreads=pl.THREADS))
        eh, go = sysm.fields["EH_" + n], sysm.generateGrids(n)
        res.append((np.stack([go.x, go.y, go.z], -1).reshape(-1, 3) / MM, np.stack([eh.Ex, eh.Ey, eh.Ez], -1).reshape(-1, 3)))
    return res, p_src


d, geo, g, fp = C.build(s)
A = np.array([g.H, 0.0, g.z_ap])
seen = {}
for r in d["operating"]:
    if (r.get("heading_deg") or 0.0) == 0.0: seen.setdefault(round(r["range_m"], 1), r)
for R, r in seen.items():
    if only and not any(abs(R - o) < 1 for o in only): continue
    T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
    Rs = R * s * s; zp = g.z_ap + Rs
    lf, lc = Rs * math.tan(math.radians(3.0)), Rs * math.tan(math.radians(30.0))
    off = np.array([-0.5, 0.0, 0.5])
    planes = [(g.H + np.linspace(-lf, lf, 601), off, zp), (g.H + np.linspace(-lc, lc, 601), off, zp),      # x-cut fine, coarse
              (g.H + off, np.linspace(-lf, lf, 601), zp), (g.H + off, np.linspace(-lc, lc, 601), zp)]       # y-cut fine, coarse
    t0 = time.time()
    pyr, p_src = pypo_multi(g, fp, T, planes); t1 = time.time()
    pts = np.concatenate([p for p, _ in pyr]); Epy = np.concatenate([e for _, e in pyr])
    Ekg, H, Pf, nn = po_dual.near_field(g, po_dual.horn_feed(fp), pl.POL, pts, T, source="aperture", fp=fp)
    print("R", R, "pypo %.0f s package %.0f s" % (t1 - t0, time.time() - t1), "dens ratio", round(float(np.sum(abs(Ekg) ** 2) / np.sum(abs(Epy) ** 2) * p_src / Pf), 4), flush=True)
    np.savez_compressed(os.path.join(OUT, "fine_R%.0f.npz" % R), pts=pts, Epypo=Epy, Epkg=Ekg, sizes=[len(p) for p, _ in pyr], A=A, Rs=Rs)
