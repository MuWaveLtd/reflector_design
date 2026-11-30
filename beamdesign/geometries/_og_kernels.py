"""Compiled (numba) kernels for OffsetGregorian's ray-mesh trace (offset Gregorian and offset Cassegrain).

trace_rays fuses OffsetGregorian._trace_mesh and the ray-tube amplitudes of _tube_amplitudes into one pass per ray,
so no (nmesh x nmesh) temporaries are made. Every expression is written in the same order as the numpy version
(left to right, the same scalar pre-products), only +, -, *, / and sqrt are used (correctly rounded in both), and
numba does not contract a*b+c into a fused multiply-add unless fastmath is on, so the result is bit for bit the numpy
one (tests/test_og_kernels.py checks that on random sub moves for both sub types). The feed-pattern factor of the
amplitude (arctan, interp) stays in numpy (offset_gregorian._amp_prefactor) and is passed in.

BEAMDESIGN_NO_NUMBA=1 (as in em.py and po_dual.py), or numba missing: HAVE_NUMBA is False and the numpy version runs.

Threads: the trace runs its mesh rows on numba's threads (the result does not depend on the thread count). In a worker
process (a multiprocessing pool, pytest-xdist) the parallelism is already across processes, and more threads than
cores made the goldens slower (14.5 s -> 19.8 s with -n 4 on 4 cores), so workers use one thread. BEAMDESIGN_THREADS=n
sets the count everywhere.
"""
import multiprocessing
import os

import numpy as np

HAVE_NUMBA = False
trace_rays = None

try:
    if os.environ.get("BEAMDESIGN_NO_NUMBA") == "1":
        raise ImportError
    import numba as _nb
    HAVE_NUMBA = True
except ImportError:
    _nb = None


if HAVE_NUMBA:
    @_nb.njit(cache=True, error_model="numpy", parallel=True)
    def _trace_grid(us, Fp, F1, F2, w, p, pw, pp, e2pw, e2, b2, mu, sg, ax, p1, p2, cos_psie, f, H, R2main, z_ap,
                    want_pts, Qx, Qy, L, sx, sy, ok, geom, Xo, Po, kko):
        """The traced mesh (outputs Qx..geom filled in place; Xo, Po, kko too when want_pts). Mirrors
        OffsetGregorian._trace_mesh line by line; see that method for the equations."""
        n = us.shape[0]
        C = pp - e2pw * pw - b2
        f4 = 4 * f
        f2 = 2 * f
        for i in _nb.prange(n):     # rows on numba's threads: every ray is independent, so the result does not
            u = us[i]                 # depend on the thread count
            for j in range(n):
                v = us[j]
                r2 = u * u + v * v
                q = 1.0 / (1.0 + r2)
                d0 = ((1 - r2) * ax[0] + 2 * u * p1[0] + 2 * v * p2[0]) * q
                d1 = ((1 - r2) * ax[1] + 2 * u * p1[1] + 2 * v * p2[1]) * q
                d2 = ((1 - r2) * ax[2] + 2 * u * p1[2] + 2 * v * p2[2]) * q
                dw = d0 * w[0] + d1 * w[1] + d2 * w[2]
                A = 1 - e2 * dw * dw
                B = 2 * (p[0] * d0 + p[1] * d1 + p[2] * d2 - e2pw * dw)
                if sg > 0:
                    disc = B * B - 4 * A * C
                    if disc < 0.0:
                        disc = 0.0
                    t = (-B + np.sqrt(disc)) / (2 * A)
                    hit = True
                else:
                    disc0 = B * B - 4 * A * C
                    dm = disc0
                    if dm < 0.0:
                        dm = 0.0
                    sq0 = np.sqrt(dm)
                    Ad0 = 1e-15 if abs(A) < 1e-15 else A
                    rt1 = (-B - sq0) / (2 * Ad0)
                    rt2 = (-B + sq0) / (2 * Ad0)
                    ok1 = (rt1 > 1e-9) and (pw + rt1 * dw < 0) and (disc0 >= 0)
                    ok2 = (rt2 > 1e-9) and (pw + rt2 * dw < 0) and (disc0 >= 0)
                    c1 = rt1 if ok1 else 1e300
                    c2 = rt2 if ok2 else 1e300
                    t = c1 if c1 <= c2 else c2
                    hit = ok1 or ok2
                    if not hit:
                        t = 1.0
                X0 = Fp[0] + t * d0
                X1 = Fp[1] + t * d1
                X2 = Fp[2] + t * d2
                a0, a1, a2 = X0 - F1[0], X1 - F1[1], X2 - F1[2]
                b0, b1, b2_ = X0 - F2[0], X1 - F2[1], X2 - F2[2]
                n1 = np.sqrt(a0 * a0 + a1 * a1 + a2 * a2)
                n2 = np.sqrt(b0 * b0 + b1 * b1 + b2_ * b2_)
                on_sub = ((-sg * (a0 * mu[0] + a1 * mu[1] + a2 * mu[2]) / n1) >= cos_psie) and hit
                nv0 = sg * a0 / n1 + b0 / n2
                nv1 = sg * a1 / n1 + b1 / n2
                nv2 = sg * a2 / n1 + b2_ / n2
                nn = np.sqrt(nv0 * nv0 + nv1 * nv1 + nv2 * nv2)
                nv0, nv1, nv2 = nv0 / nn, nv1 / nn, nv2 / nn
                kk = 2 * (d0 * nv0 + d1 * nv1 + d2 * nv2)
                r0, r1, r2_ = d0 - kk * nv0, d1 - kk * nv1, d2 - kk * nv2
                # common.paraboloid_first_hit
                pA = r0 * r0 + r1 * r1
                pB = 2 * (X0 * r0 + X1 * r1) - f4 * r2_
                pC = X0 * X0 + X1 * X1 - f4 * X2
                pdisc = pB * pB - 4 * pA * pC
                g = (pdisc >= 0) and (pA >= 1e-12)
                sq = np.sqrt(pdisc if g else 0.0)
                Ad = pA if g else 1.0
                s = (-pB - sq) / (2 * Ad)
                if s <= 1e-6:
                    s = (-pB + sq) / (2 * Ad)
                P0 = X0 + s * r0
                P1 = X1 + s * r1
                P2 = X2 + s * r2_
                on_main = (P0 - H) * (P0 - H) + P1 * P1 <= R2main
                mx, my = -P0 / f2, -P1 / f2
                mn = np.sqrt(mx * mx + my * my + 1.0)
                mx, my, mz = mx / mn, my / mn, 1.0 / mn
                k2 = 2 * (r0 * mx + r1 * my + r2_ * mz)
                ox, oy, oz = r0 - k2 * mx, r1 - k2 * my, r2_ - k2 * mz
                g = g and (oz > 1e-6)
                s2 = (z_ap - P2) / (oz if g else 1.0)
                Qx[i, j] = P0 + s2 * ox
                Qy[i, j] = P1 + s2 * oy
                L[i, j] = t + s + s2
                sx[i, j] = ox
                sy[i, j] = oy
                geom[i, j] = g
                ok[i, j] = g and on_sub and on_main
                if want_pts:
                    Xo[i, j, 0], Xo[i, j, 1], Xo[i, j, 2] = X0, X1, X2
                    Po[i, j, 0], Po[i, j, 1], Po[i, j, 2] = P0, P1, P2
                    kko[i, j] = kk

    @_nb.njit(cache=True, error_model="numpy")
    def _tubes(Qx, Qy, L, sx, sy, ok, geom, ds, pref):
        """Valid rays of a traced mesh with their ray-tube amplitudes, in C order (as numpy's boolean indexing):
        mirrors OffsetGregorian._tube_amplitudes; pref = the feed factor cp / (2 pi) * 4 / (1 + r^2)^2."""
        n = Qx.shape[0]
        cnt = 0
        for i in range(n):
            for j in range(n):
                if ok[i, j]:
                    cnt += 1
        oQx, oQy, oL = np.empty(cnt), np.empty(cnt), np.empty(cnt)
        osx, osy, oa = np.empty(cnt), np.empty(cnt), np.empty(cnt)
        c = 0
        for i in range(n):
            i0 = i - 1 if i > 0 else 0
            i1 = i + 1 if i < n - 1 else n - 1
            di = (i1 - i0) * ds
            for j in range(n):
                if not ok[i, j]:
                    continue
                j0 = j - 1 if j > 0 else 0
                j1 = j + 1 if j < n - 1 else n - 1
                if not (geom[i1, j] and geom[i0, j] and geom[i, j1] and geom[i, j0]):
                    continue
                dj = (j1 - j0) * ds
                xu = (Qx[i1, j] - Qx[i0, j]) / di
                yu = (Qy[i1, j] - Qy[i0, j]) / di
                xv = (Qx[i, j1] - Qx[i, j0]) / dj
                yv = (Qy[i, j1] - Qy[i, j0]) / dj
                oQx[c], oQy[c], oL[c], osx[c], osy[c] = Qx[i, j], Qy[i, j], L[i, j], sx[i, j], sy[i, j]
                oa[c] = np.sqrt(pref[i, j] * abs(xu * yv - xv * yu))
                c += 1
        return oQx[:c], oQy[:c], oL[:c], osx[:c], osy[:c], oa[:c]

    def _threads():
        n = os.environ.get("BEAMDESIGN_THREADS")
        if n:
            return max(1, min(int(n), _nb.config.NUMBA_NUM_THREADS))
        if multiprocessing.parent_process() is not None or os.environ.get("PYTEST_XDIST_WORKER"):
            return 1
        return _nb.config.NUMBA_NUM_THREADS

    def trace_rays(geo, T1, T2, smax, nmesh, want_pts=False):
        """(Qx, Qy, L, sx, sy, ok, geom, X, P, kk_sub, ds) of the nmesh x nmesh feed mesh of the OffsetGregorian geo
        (X, P: sub and main-dish hit points (n, n, 3), kk_sub: twice the cosine of the sub incidence angle, signed;
        all None unless want_pts, for a sub_path or main_map surface error)."""
        Fp, F = geo.Fp, geo.F
        F1 = (F[0] + T1[0], F[1] + T1[1], F[2] + T1[2])
        F2 = (Fp[0] + T2[0], Fp[1] + T2[1], Fp[2] + T2[2])
        w = tuple((F2[i] - F1[i]) / (2 * geo.c) for i in range(3))
        p = tuple(Fp[i] - 0.5 * (F1[i] + F2[i]) for i in range(3))
        pw = sum(p[i] * w[i] for i in range(3))
        pp = sum(p[i] * p[i] for i in range(3))
        e2 = geo.e * geo.e
        b2 = geo.a ** 2 - geo.c ** 2
        ds = 2 * smax / (nmesh - 1)
        us = -smax + ds * np.arange(nmesh)
        shape = (nmesh, nmesh)
        out = [np.empty(shape) for _ in range(5)] + [np.empty(shape, np.bool_), np.empty(shape, np.bool_)]
        pts = (np.empty(shape + (3,)), np.empty(shape + (3,)), np.empty(shape)) if want_pts else \
              (np.empty((1, 1, 3)), np.empty((1, 1, 3)), np.empty((1, 1)))
        arr = lambda x: np.asarray(x, dtype=np.float64)
        _nb.set_num_threads(_threads())          # per calling thread in numba, so set on every call (cheap)
        _trace_grid(us, arr(Fp), arr(F1), arr(F2), arr(w), arr(p), pw, pp, e2 * pw, e2, b2, arr(geo.u0),
                    float(geo.sigma), arr(geo.feed_axis), arr(geo._p1), arr(geo._p2), geo._cos_psie, geo.f, geo.H,
                    (geo.D / 2) ** 2, geo.z_ap, want_pts, *out, *pts)
        return tuple(out) + (pts if want_pts else (None, None, None)) + (ds,)

    tubes = _tubes

    @_nb.njit(cache=True, error_model="numpy")
    def cic_prepare(qx, qy, L, sx, sy, amp, x0, y0, h, wscale, xs, ys, N):
        """Cloud-in-cell deposit, part 1 (mirrors OffsetGregorian.aperture_field's numpy deposit): for the rays inside
        the grid, the flat cell index, the weight f * wa and the eikonal path Lc to each of the 4 nearest cell centres,
        corner by corner (all rays for corner (0, 0), then (1, 0), (0, 1), (1, 1)) as np.add.at added them."""
        n = qx.shape[0]
        rid = np.empty(n, np.int64)
        ci = np.empty(n, np.int64)
        cj = np.empty(n, np.int64)
        al = np.empty(n)
        be = np.empty(n)
        m = 0
        for r in range(n):
            a = (qx[r] - x0) / h - 0.5
            b = (qy[r] - y0) / h - 0.5
            i, j = int(np.floor(a)), int(np.floor(b))
            if i >= 0 and i < N - 1 and j >= 0 and j < N - 1:
                rid[m], ci[m], cj[m], al[m], be[m] = r, i, j, a - i, b - j
                m += 1
        idx = np.empty(4 * m, np.int64)
        fw = np.empty(4 * m)
        Lc = np.empty(4 * m)
        for c in range(4):
            di, dj = c % 2, c // 2
            for t in range(m):
                r, i, j, a, b = rid[t], ci[t], cj[t], al[t], be[t]
                if c == 0:
                    f = (1 - a) * (1 - b)
                elif c == 1:
                    f = a * (1 - b)
                elif c == 2:
                    f = (1 - a) * b
                else:
                    f = a * b
                o = c * m + t
                idx[o] = (i + di) * N + (j + dj)
                fw[o] = f * (wscale * amp[r])
                Lc[o] = L[r] + sx[r] * (xs[i + di] - qx[r]) + sy[r] * (ys[j + dj] - qy[r])
        return idx, fw, Lc

    @_nb.njit(cache=True, error_model="numpy")
    def cic_sum(idx, fw, ph_re, ph_im, NN):
        """Cloud-in-cell deposit, part 2: A[idx] += fw * exp(-j k Lc) in array order (as np.add.at / np.bincount)."""
        Are = np.zeros(NN)
        Aim = np.zeros(NN)
        for o in range(idx.shape[0]):
            Are[idx[o]] += fw[o] * ph_re[o]
            Aim[idx[o]] += fw[o] * ph_im[o]
        return Are, Aim
