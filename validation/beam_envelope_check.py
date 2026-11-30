"""Check of the "Dish & site" beam envelope (view3d.beam env): the radii holding 50 % and 75 % of the radiated power,
recomputed with an exact-distance scalar Rayleigh-Sommerfeld sum E(P) = sum A exp(-jkr)/r (z/r) dA on the design's
aperture field resampled 4x (cubic; the GO phase changes <= 0.15 rad per original cell), with no Fresnel approximation.
Independent of the envelope's Fresnel kernel, centre and window choices: here the radii are plain circles about the
power centre, so the comparison is on the mean radius (the envelope's elliptical outline averaged over azimuth).

Run from the repo root: python -m validation.beam_envelope_check [design folder] [case]   (~25 s per distance, one core)

Recorded 9 Nov 2026, designs/compare35_newphysics/offset_cassegrain case 0 (15.6 km, psi 7.4 deg), aperture field
with the GO ray-count fix (>= 3 rays per cell). Envelope mean radius vs exact sum, r50 / r75 (share of the radiated
power inside the +-2.5 r75 window in brackets):
      564 m -0.1 / -0.2 % (1.000)    1816 m -0.1 / -1.1 % (0.997)    3067 m -2.9 / -3.2 % (0.993)
     5753 m -0.9 / -0.8 % (0.987)    9875 m +0.2 / +0.7 % (0.986)   13996 m +0.4 / -1.9 % (0.986)
    18117 m -0.4 / -1.4 % (0.987)   19491 m -0.7 / -1.6 % (0.987)
Before that fix (same design) the radii agreed to within 3 % but only ~87 % of the power stayed in the window: about
13 % left at 0.3-3 deg from ray-mesh aliasing in the GO field. With the fix 98.5-99.8 % stays, so that halo is gone.
"""
import math
import os
import sys

import numpy as np
from scipy.ndimage import zoom

from reflector_design.beamdesign import em

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from reflector_design.beamdesign import view3d  # noqa: E402


def main(argv):
    F = argv[1] if len(argv) > 1 else "designs/compare35_newphysics/offset_cassegrain"
    I = int(argv[2]) if len(argv) > 2 else 0
    ent = view3d._entry(F)
    des = view3d._design(F, ent)
    b = view3d.beam(F, I)
    row, case = des.rows[I], des.cases[I]
    xs, ys, A, h = des.field(view3d._setting(des, row), case).f
    xs, ys, A = np.asarray(xs, float), np.asarray(ys, float), np.asarray(A, complex)
    k = 2 * math.pi / em.cfg.lam
    ptot = float(np.sum(np.abs(A) ** 2) * h * h)
    up = 4
    xf = np.linspace(xs[0], xs[-1], (len(xs) - 1) * up + 1)
    yf = np.linspace(ys[0], ys[-1], (len(ys) - 1) * up + 1)
    zf = (len(xf) / len(xs), len(yf) / len(ys))
    Af = zoom(A.real, zf, order=3) + 1j * zoom(A.imag, zf, order=3)
    hf = xf[1] - xf[0]
    m_ = np.abs(Af) > 1e-6 * np.abs(Af).max()
    GX0, GY0 = np.meshgrid(xf, yf, indexing="ij")
    X0, Y0, A0 = GX0[m_], GY0[m_], Af[m_] * hf * hf

    def rs_density(z, X, Y):
        """|E|^2 on the grid X x Y; the same normalisation as nearfield (integrates to ptot over the plane)."""
        out = np.zeros((len(X), len(Y)))
        for a, px in enumerate(X):
            r = np.sqrt((px - X0[None, :]) ** 2 + (Y[:, None] - Y0[None, :]) ** 2 + z * z)
            out[a] = np.abs((A0[None, :] * np.exp(-1j * k * r) / r * (z / r)).sum(1) * k / (2 * math.pi)) ** 2
        return out

    def radii(X, Y, m):
        GX, GY = np.meshgrid(X, Y, indexing="ij")
        w = m * (X[1] - X[0]) * (Y[1] - Y[0]) / ptot
        lobe = m >= 0.1 * m.max()
        cx, cy = (GX * w)[lobe].sum() / w[lobe].sum(), (GY * w)[lobe].sum() / w[lobe].sum()
        r = np.hypot(GX - cx, GY - cy).ravel()
        o = np.argsort(r)
        cs = np.cumsum(w.ravel()[o])
        return [float(r[o][min(np.searchsorted(cs, f), len(o) - 1)]) for f in (0.5, 0.75)], float(w.sum())

    print("%s case %d: %s" % (F, I, b["label"]))
    print("    z m | exact RS: r50 r75 (m), power in window | envelope (mean over azimuth): r50 r75 | diff r50 r75")
    for e in [e for e in b["env"] if e["z"] > 0][::6] + [b["env"][-1]]:
        z = e["z"]
        W = 2.5 * max(e["p75"]) + 5
        X = np.linspace(e["c"][0] - W, e["c"][0] + W, 71)
        Y = np.linspace(e["c"][1] - W, e["c"][1] + W, 71)
        (r50, r75), frac = radii(X, Y, rs_density(z, X, Y))
        m50, m75 = float(np.mean(e["p50"])), float(np.mean(e["p75"]))
        print("%7.0f | %6.2f %6.2f  %.3f | %6.2f %6.2f | %+5.1f %% %+5.1f %%" % (z, r50, r75, frac, m50, m75, 100 * (m50 / r50 - 1), 100 * (m75 / r75 - 1)), flush=True)


if __name__ == "__main__":
    main(sys.argv)
