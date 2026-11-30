"""Bound on what a non-circular (narrow-in-chord) beam could save for the Phase 3 wing-panel rectenna.

Idealised separable apertures in one model, so only the RATIO between them is used:
  reference : square L x L, one edge taper, one focus (the same quadratic phase in both axes), refocused per altitude;
  shaped    : the same largest dimension L along the chord axis, any shorter length Lx along the span axis, its own
              taper and its own focus in each axis, each focus refocused per altitude (what a shaped or astigmatic
              dual reflector could give at best).
Hardware (lengths, tapers) is the same at every altitude; only the focus changes. Required power = the worst
altitude's least power. Rectenna, slant geometry, band and coverage target are the design tool's own
(beamdesign.nearfield.Rectenna on the 12 wing panels, projected into the beam plane, x cos(slant) density factor).

    python -m validation.fanbeam_bound <design folder> [s_hi] [target %] [L list ...]
"""
import json, math, os, sys
import numpy as np
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna

em.set_frequency(5.79e9)
k = em.cfg.k
TAPERS = (8.0, 14.0, 20.0)
CURV = [None] + [s * f for f in (0.3, 0.5, 0.75, 1.0, 1.5, 3.0) for s in (1, -1)]


def least_power(V, s_lo, s_hi, target):
    """Rectenna.eval_values' min_power rule, vectorised over rows of V (cells per row): the least p such that at
    least ceil(target n) cells have p v in [s_lo, s_hi]; inf where no p does."""
    S = np.sort(V, axis=1)
    n = S.shape[1]
    need = max(1, math.ceil(target * n - 1e-9))
    out = np.full(len(S), math.inf)
    for r in range(len(S)):
        s = S[r]
        cnt = np.searchsorted(s, s * (s_hi / s_lo) * (1 + 1e-12), side="right") - np.arange(n)
        ok = (cnt >= need) & (s > 0)
        if ok.any():
            out[r] = s_lo / s[np.nonzero(ok)[0][-1]]
    return out


def axis_power(L, taper_db, F, R, obs, n=240):
    """|1-D Fresnel field|^2 per W for a 1-D aperture of length L (truncated Gaussian, power edge taper taper_db, focus F)."""
    h = L / n
    x = (np.arange(n) + 0.5) * h - L / 2
    alpha = taper_db / 10 * math.log(10) / 2
    a = np.exp(-alpha * (2 * x / L) ** 2)
    a = a / math.sqrt(np.sum(a * a) * h)
    ph = np.zeros_like(x) if F is None else -k * x * x / (2 * F)
    ker = np.exp(-1j * k * (obs[:, None] - x[None, :]) ** 2 / (2 * R))
    return np.abs(math.sqrt(k / (2 * math.pi * R)) * (ker @ (a * np.exp(1j * ph))) * h) ** 2


def best_power(rect, case, P, Lx, Ly, tx, ty, same_focus):
    """Least power (W into the aperture) meeting the target at this altitude over the focus settings."""
    R = case.R
    gx = np.array([axis_power(Lx, tx, None if c is None else c * R, R, P[:, 0]) for c in CURV])
    gy = np.array([axis_power(Ly, ty, None if c is None else c * R, R, P[:, 1]) for c in CURV])
    if same_focus:
        V = gx * gy
    else:
        V = (gx[:, None, :] * gy[None, :, :]).reshape(-1, gx.shape[1])
    return float(least_power(V * case.factor, rect.s_lo, rect.s_hi, rect.target).min())


def main():
    a = sys.argv[1:]
    d = json.load(open(os.path.join(a[0], "design.json"), encoding="utf-8"))
    sd = {k_: v for k_, v in d["spec"].items() if k_ in Spec.__dataclass_fields__}
    sd["s_hi"] = float(a[1]) if len(a) > 1 else 40.0
    sd["coverage_target_pct"] = float(a[2]) if len(a) > 2 else 80.0
    spec = Spec(**sd).validate()
    Ls = [float(x) for x in a[3:]] or [25.0, 30.0, 35.0, 40.0]
    rect = Rectenna.from_spec(spec)
    cases = spec.cases()
    Ps = [np.asarray(rect.project(c)) for c in cases]
    out = []
    for L in Ls:
        sq = min(max(best_power(rect, c, P, L, L, t, t, True) for c, P in zip(cases, Ps)) for t in TAPERS)
        best = (math.inf, None)
        for frac in (0.4, 0.55, 0.7, 0.85, 1.0):
            for tx in TAPERS:
                for ty in TAPERS:
                    p = max(best_power(rect, c, P, frac * L, L, tx, ty, False) for c, P in zip(cases, Ps))
                    if p < best[0]:
                        best = (p, dict(Lx_span=frac * L, Ly_chord=L, taper_span=tx, taper_chord=ty))
        row = dict(L=L, square_W=round(sq, 1), shaped_W=round(best[0], 1), ratio=round(best[0] / sq, 3), shaped=best[1])
        out.append(row)
        print(json.dumps(row), flush=True)
    json.dump(dict(band=[spec.s_lo, spec.s_hi], target=spec.coverage_target_pct, rows=out),
              open(os.path.join("designs", "fanbeam_bound_%g-%g.json" % (spec.s_lo, spec.s_hi)), "w"), indent=1)


if __name__ == "__main__":
    main()
