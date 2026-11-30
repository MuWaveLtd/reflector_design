"""PO (sub + main, our po_dual, validated vs PyPO in Tier C) far-field power pattern of the OC 35 m case 0 setting, vs GO
aperture fields (default ray mesh 101 and converged 801). Polar grid 0-3.5 deg."""
import os, sys, time, math
import numpy as np

from reflector_design.beamdesign import em, po_dual
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import view3d
F = ROOT + "/designs/compare35_newphysics/offset_cassegrain"
ent = view3d._entry(F); des = view3d._design(F, ent); geo = des.geo
i = int(sys.argv[1]); mstep = float(sys.argv[2])
row = des.rows[i]; s = view3d._setting(des, row); T = (s[0], 0.0, s[1])
lam = em.cfg.lam; k = em.cfg.k
th = np.radians(np.arange(0, 3.5001, 0.01)); ph = np.radians(np.arange(0, 360, 2.5))
TH, PH = np.meshgrid(th, ph, indexing="ij")
w = np.sin(TH)
def frac(p):
    tot = (p * w).sum()
    return {c: float((p * w)[TH > math.radians(c)].sum() / tot) for c in (0.3, 0.74, 1.5, 3.0)}
out = {}
for nm in (101, 801):
    xs, ys, A, h = geo.aperture_field(T, nmesh=nm); A = np.asarray(A)
    X, Y = np.meshgrid(xs, ys, indexing="ij"); m = A != 0
    x, y, a = X[m], Y[m], A[m] * h * h
    u = (np.sin(TH) * np.cos(PH)).ravel(); v = (np.sin(TH) * np.sin(PH)).ravel()
    E = np.array([np.exp(1j * k * (x * uu + y * vv)) @ a for uu, vv in zip(u, v)]).reshape(TH.shape)
    p = np.abs(E) ** 2 * ((1 + np.cos(TH)) / 2) ** 2
    out[f"go{nm}"] = p; print(f"GO nmesh {nm}", frac(p), flush=True)
t = time.time()
feed = po_dual.horn_feed(des.fp)
Xs, Js, dAs = po_dual._sub_currents(geo, feed, "lhcp", lam / 5, T)
P, Jm, dAm = po_dual._main_currents(geo, Xs, Js, dAs, mstep * lam)
print("sub", len(Xs), "main", len(P), "%.0f s" % (time.time() - t), flush=True)
E, rh = po_dual._far(P, Jm, dAm, TH.ravel(), PH.ravel())
p = (np.abs(E) ** 2).sum(-1).reshape(TH.shape)
out["po"] = p; print("PO (co+cross)", frac(p), "%.0f s" % (time.time() - t), flush=True)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"pat_{i}_{mstep}.npz"), th=th, ph=ph, **out)
