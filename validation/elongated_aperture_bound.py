"""Bound on what an ELONGATED aperture could save over the circular-aperture models for a long thin rectenna.

Idealised separable aperture: Lx x Ly rectangle, truncated-Gaussian amplitude in each axis (edge taper T dB),
an independent quadratic phase (focus) in each axis -- what a shaped/cylindrical reflector or a 2-axis
defocus could give. Separable Fresnel propagation (the same kernel as beamdesign.nearfield.fresnel_map),
the same rectenna metric (beamdesign Rectenna, least power for >= target in band at every range), and the
same aperture power fraction and antenna loss as the offset design so the powers are comparable.

    python validation/elongated_aperture_bound.py phase2|phase3
"""
import sys, math, pathlib, json
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import em
from reflector_design.beamdesign.nearfield import Rectenna

em.set_frequency(5.79e9)
k, lam = em.cfg.k, em.cfg.lam
AP_POWER = 0.891 * 10 ** (-0.15 / 10)      # feed power reaching the aperture x antenna losses (offset O-type budget)
LINE = 10 ** (0.94 / 10)                   # feed-line loss, source -> horn


def axis_field(L, taper_db, F, R, obs, n=200):
    """1-D Fresnel field per sqrt(W) on observation points for a 1-D aperture of length L (unit power)."""
    h = L / n
    x = (np.arange(n) + 0.5) * h - L / 2
    alpha = taper_db / 10 * math.log(10) / 2          # amplitude exp(-alpha (2x/L)^2): power edge taper = taper_db
    a = np.exp(-alpha * (2 * x / L) ** 2)
    a = a / math.sqrt(np.sum(a * a) * h)
    ph = np.zeros_like(x) if F is None else -k * x * x / (2 * F)
    A = a * np.exp(1j * ph)
    ker = np.exp(-1j * k * (obs[:, None] - x[None, :]) ** 2 / (2 * R))
    return math.sqrt(k / (2 * math.pi * R)) * (ker @ A) * h


def need_power(Lx, Ly, R, rect, taper=12.0):
    """Least horn power for the target at range R over the (Fx, Fy) focus grid; inf if never met."""
    X = np.array(rect.xs); Y = np.array(rect.ys)
    curv = [None] + [s * R * f for f in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0, 8.0) for s in (1, -1)]
    fx = [np.abs(axis_field(Lx, taper, F, R, X)) ** 2 for F in curv]
    fy = [np.abs(axis_field(Ly, taper, F, R, Y)) ** 2 for F in curv]
    best = math.inf
    for gx in fx:
        for gy in fy:
            m = AP_POWER * np.outer(gx, gy)
            ev = rect.eval_values(rect.masked(m.tolist()), 1e12)
            if ev["meets"]:
                best = min(best, ev["p_horn"])
    return best


if __name__ == "__main__":
    ph = sys.argv[1] if len(sys.argv) > 1 else "phase2"
    scale = 1.0
    if ph == "phase2_160m":                      # ground level, single 160 m range
        ranges, W, Hh = [160], 1.0, 5.0
        Lxs, Lys = [1, 2, 3, 4, 5, 6, 8], [0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    elif ph == "phase3final":                    # 55-75 kft MSL, 1300 m site, 2 km offset: slant ranges, 7.4-5.3 deg incidence
        ranges, W, Hh = [15592.8, 17105.3, 18619.7, 20135.6, 21652.6], 1.0, 25.5
        Lxs, Lys = [30, 40, 60, 80, 120], [20, 25, 30, 35, 40]
        scale = 1 / 0.99174                      # worst surface factor cos(psi) at 55 kft (conservative: full 25.5 m length kept)
    elif ph == "phase2":
        ranges, W, Hh = [100, 110, 120, 130, 140, 150], 1.0, 5.0
        Lxs, Lys = [1, 2, 3, 4, 6, 8], [0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    else:
        ranges, W, Hh = [15240, 16764, 18288, 19812, 21336, 22860], 1.0, 29.0
        Lxs, Lys = [20, 30, 40, 60, 80, 120], [10, 15, 20, 25, 30, 40]
    rect = Rectenna(W, 25.0, 35.0, shape="rectangle", height=Hh, target=0.9)
    out = []
    for Lx in Lxs:
        for Ly in Lys:
            p = max(need_power(Lx, Ly, R, rect) for R in ranges)
            out.append(dict(Lx=Lx, Ly=Ly, source_W=None if math.isinf(p) else round(p * LINE * scale, 1)))
            print(out[-1], flush=True)
    ok = [o for o in out if o["source_W"]]
    best = min(ok, key=lambda o: o["source_W"]) if ok else None
    print("BEST", best)
    json.dump(dict(phase=ph, rows=out, best=best), open(pathlib.Path(__file__).with_name("elongated_%s.json" % ph), "w"), indent=1)
