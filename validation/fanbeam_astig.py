"""Which part of the fanbeam_bound saving a buildable antenna can keep: per-axis taper, a FIXED astigmatism
(a static shaped/astigmatic subreflector), or only a per-altitude independent focus in each axis (adaptive).

Same idealised separable L x L aperture and the same rectenna model as validation/fanbeam_bound.py; the aperture
phase is -k (kx x^2 + ky y^2) / 2 with focus curvatures kx, ky (1/m) on a fine common grid. Variants, each the
worst-altitude least power, minimised over the hardware:
  round      one taper, kx = ky, refocused per altitude                       (the reference)
  tapers     own taper per axis, kx = ky, refocused per altitude
  fixed      own taper per axis, ky = kx + d with d FIXED over altitudes, kx refocused per altitude
             (a static astigmatic sub; the existing sub move gives the common refocus)
  fixed_round  as fixed with one taper (a round horn; the astigmatic sub alone)
  free       own taper per axis, kx and ky each refocused per altitude       (the fanbeam_bound 'shaped' case)

    python -m validation.fanbeam_astig <design folder> [s_hi] [target %] [L list ...]
"""
import json, math, os, sys
import numpy as np
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.validation.fanbeam_bound import TAPERS, least_power, k

DK = 3.0e-6                   # curvature grid step (1/m): <= 0.07 rad edge phase step on a 45 m aperture
M = 80                        # grid +-M DK: edge phase to ~ +-1 wave at L = 35 m


def axis_power_k(L, taper_db, kap, R, obs, n=240):
    """|1-D Fresnel field|^2 per W for a 1-D truncated-Gaussian aperture with focus curvature kap (1/m)."""
    h = L / n
    x = (np.arange(n) + 0.5) * h - L / 2
    alpha = taper_db / 10 * math.log(10) / 2
    a = np.exp(-alpha * (2 * x / L) ** 2)
    a = a / math.sqrt(np.sum(a * a) * h)
    ker = np.exp(-1j * k * (obs[:, None] - x[None, :]) ** 2 / (2 * R))
    return np.abs(math.sqrt(k / (2 * math.pi * R)) * (ker @ (a * np.exp(-1j * k * kap * x * x / 2))) * h) ** 2


def run_L(args):
    folder, s_hi, target, L = args
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    sd = {k_: v for k_, v in d["spec"].items() if k_ in Spec.__dataclass_fields__}
    sd.update(s_hi=s_hi, coverage_target_pct=target)
    spec = Spec(**sd).validate()
    rect = Rectenna.from_spec(spec)
    cases = spec.cases()
    kaps = np.arange(-M, M + 1) * DK
    # G[axis][taper][alt] = (len(kaps), cells)
    G = {ax: {t: [np.array([axis_power_k(L, t, q, c.R, np.asarray(rect.project(c))[:, ax]) for q in kaps])
                  for c in cases] for t in TAPERS} for ax in (0, 1)}
    fac = [c.factor for c in cases]

    def lp(V, i):
        return least_power(V * fac[i], rect.s_lo, rect.s_hi, rect.target)

    out = dict(L=L)
    # round and tapers: same focus, best per altitude
    best = {}
    for tx in TAPERS:
        for ty in TAPERS:
            p = max(lp(G[0][tx][i] * G[1][ty][i], i).min() for i in range(len(cases)))
            best[(tx, ty)] = p
    t_round = min(TAPERS, key=lambda t: best[(t, t)])
    out["round_W"], out["round_taper"] = round(best[(t_round, t_round)], 1), t_round
    tt = min(best, key=best.get)
    out["tapers_W"], out["tapers"] = round(best[tt], 1), tt
    # fixed astigmatism d = m DK, common refocus per altitude
    fx = (math.inf, None)
    fxr = (math.inf, None)
    fr = (math.inf, None)
    for tx in TAPERS:
        for ty in TAPERS:
            per_alt_m = []                     # per altitude: least power vs offset m (min over kx)
            for i in range(len(cases)):
                gx, gy = G[0][tx][i], G[1][ty][i]
                row = np.full(2 * M + 1, math.inf)
                for m in range(-M, M + 1):
                    j0, j1 = max(0, -m), min(2 * M + 1, 2 * M + 1 - m)
                    row[m + M] = lp(gx[j0:j1] * gy[j0 + m:j1 + m], i).min()
                per_alt_m.append(row)
            A = np.max(np.array(per_alt_m), axis=0)
            m = int(np.argmin(A))
            if tx == ty and A[m] < fxr[0]:
                fxr = (float(A[m]), dict(taper=tx, astig_per_m=(m - M) * DK,
                                         astig_edge_waves=round((m - M) * DK * (L / 2) ** 2 / 2 / (2 * math.pi / k), 3)))
            if A[m] < fx[0]:
                fx = (float(A[m]), dict(tapers=(tx, ty), astig_per_m=(m - M) * DK,
                                        astig_edge_waves=round((m - M) * DK * (L / 2) ** 2 / 2 / (2 * math.pi / k), 3)))
            pf = max(float(np.min(r)) for r in per_alt_m)       # free: each altitude its own (kx, ky)
            if pf < fr[0]:
                fr = (float(pf), dict(tapers=(tx, ty)))
    out["fixed_W"], out["fixed"] = round(fx[0], 1), fx[1]
    out["fixed_round_W"], out["fixed_round"] = round(fxr[0], 1), fxr[1]
    out["free_W"], out["free"] = round(fr[0], 1), fr[1]
    for v in ("tapers", "fixed", "fixed_round", "free"):
        out["ratio_%s" % v] = round(out["%s_W" % v] / out["round_W"], 3)
    print(json.dumps(out), flush=True)
    return out


def main():
    a = sys.argv[1:]
    folder = a[0]
    s_hi = float(a[1]) if len(a) > 1 else 40.0
    target = float(a[2]) if len(a) > 2 else 80.0
    Ls = [float(x) for x in a[3:]] or [30.0, 35.0, 40.0, 45.0]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=len(Ls)) as ex:
        rows = list(ex.map(run_L, [(folder, s_hi, target, L) for L in Ls]))
    json.dump(dict(s_hi=s_hi, target=target, rows=rows), open(os.path.join("designs", "fanbeam_astig_%g.json" % s_hi), "w"), indent=1)


if __name__ == "__main__":
    main()
