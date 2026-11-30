"""GO aperture field vs ray mesh (OC 35 m, case 0): rays per cell, sum |A|^2 h^2, on-axis integral, FFT power beyond
0.74 / 3 deg, speckle (median |A| / max). Usage: python validation/go_ray_sampling/mesh_vs_halo.py 101,201,401"""
import os, sys, time
import numpy as np

from reflector_design.beamdesign import em
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import view3d
from reflector_design.beamdesign.geometries import offset_gregorian as og
F = ROOT + "/designs/compare35_newphysics/offset_cassegrain"
ent = view3d._entry(F); des = view3d._design(F, ent)
i = 0; row, case = des.rows[i], des.cases[i]
s = view3d._setting(des, row); T = (s[0], 0.0, s[1]); geo = des.geo
print("setting", s, "lam", em.cfg.lam, "D", geo.D)
lam = em.cfg.lam; k = 2*np.pi/lam
def stats(nmesh, n=og.NAP):
    t = time.time()
    (qx, qy, L, sx, sy, amp), w = geo._ray_arrays(T, nmesh)
    xs, ys, A, h = geo.aperture_field(T, n=n, nmesh=nmesh)
    A = np.asarray(A); xs = np.asarray(xs); ys = np.asarray(ys)
    pgrid = np.sum(np.abs(A)**2)*h*h
    integ = np.sum(A)*h*h
    # FFT fraction beyond 0.74 deg
    P = 8; N0, N1 = A.shape
    Fk = np.fft.fft2(A, s=(P*N0, P*N1)); pw = np.abs(Fk)**2
    fx = np.fft.fftfreq(P*N0, d=h); fy = np.fft.fftfreq(P*N1, d=h)
    th = np.degrees(np.arcsin(np.minimum(1, lam*np.hypot(*np.meshgrid(fx, fy, indexing="ij")))))
    out = pw[th > 0.74].sum()/pw.sum(); out3 = pw[th > 3].sum()/pw.sum()
    lit = np.abs(A) > 0.02*np.abs(A).max()
    med = np.median(np.abs(A)[lit])/np.abs(A).max()
    print(f"nmesh {nmesh:4d} n {n}: rays {len(qx)}, cells lit {lit.sum()}, rays/cell {len(qx)/lit.sum():.2f}, "
          f"sum|A|^2h^2 {pgrid:.4f}, "
          f"|int A| {abs(integ):.4f}, frac>0.74deg {out:.4f}, >3deg {out3:.4f}, median|A|/max {med:.2f} ({time.time()-t:.0f}s)", flush=True)
    return xs, ys, A, h
for nm in [int(a) for a in sys.argv[1].split(",")]:
    stats(nm)
