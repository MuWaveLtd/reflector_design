"""Checks of the Phase 1 dual-reflector operating point found by validation/phase1_dual_po.py:
PO sampling convergence, and the in-band coverage at the operating horn power when the subreflector is off its
setting by +-1 and +-2 mm in x and z (positioning tolerance).

    python -m validation.phase1_dual_checks <design folder> <range m> <sub_dx_mm> <sub_dz_mm> <horn_W>
"""
import sys, json
import numpy as np
from reflector_design.validation.phase1_dual_po import _setup


def main():
    folder, R, dx, dz, pw = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    d, spec, geo, fp, rect, lossC, ua, po_dual, em = _setup(folder)
    lam = em.cfg.lam
    feed = po_dual.horn_feed(fp)
    X, Y = rect.points(geo.H, 0.0)
    Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
    pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], axis=-1)
    mask = np.asarray(rect.mask)

    def cov(T, ss=None, ms=None):
        E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", pts, T, ss, ms, source="aperture", fp=fp)
        S = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape)[mask] * lossC * pw
        return 100 * float(np.mean((S >= rect.s_lo) & (S <= rect.s_hi))), float(S.mean()), float(S.min()), float(S.max())
    T0 = (dx / 1e3, 0.0, dz / 1e3)
    base = cov(T0)
    print(json.dumps(dict(check="nominal", inband_pct=round(base[0], 1), mean_W_m2=round(base[1], 2), min=round(base[2], 2), max=round(base[3], 2))), flush=True)
    fine = cov(T0, lam / 10, lam / 8)
    print(json.dumps(dict(check="sampling x2 finer (sub lambda/10, main lambda/8)", inband_pct=round(fine[0], 1),
                          mean_W_m2=round(fine[1], 2), mean_change_pct=round(100 * (fine[1] / base[1] - 1), 2))), flush=True)
    for e in (1.0, 2.0):
        for ax, v in (("dx", (e, 0)), ("dx", (-e, 0)), ("dz", (0, e)), ("dz", (0, -e))):
            T = (T0[0] + v[0] / 1e3, 0.0, T0[2] + v[1] / 1e3)
            c = cov(T)
            print(json.dumps(dict(check="sub error %s %+.0f mm" % (ax, v[0] or v[1]), inband_pct=round(c[0], 1),
                                  mean_W_m2=round(c[1], 2))), flush=True)


if __name__ == "__main__":
    main()
