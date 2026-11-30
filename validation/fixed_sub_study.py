"""Fixed versus moved subreflector for the 15-30 km Phase 3 set (designs/range15_30/offset_cassegrain).

For one fixed sub setting T on the design's walk-free line (dz = dx tan(move axis)), the least source power at every
distance, against the design's per-distance moves. Scored as in validation/tolerance_study (same rectenna, band and
coverage target; surface loss items left out on both sides, so the ratios are exact and the kW within ~1 %), with
beamdesign.tolerance.Design (the setting s = (dx, dz) is the offset Cassegrain adapter's).

    python -m validation.fixed_sub_study      -> validation/fixed_sub_study.log
"""
import math
import numpy as np
from reflector_design.beamdesign.tolerance import Design

FOLDER = "designs/range15_30/offset_cassegrain"
CAP_KW = 85.0


def main():
    D = Design(FOLDER)
    cases, rows = D.cases, D.rows
    tan_a = math.tan(math.radians(D.d["geometry"]["sub_move_axis_deg"]))
    kw = lambda f, c: D.least_power(D.densities(f, c)) * D.line / 1e3

    def powers(s):
        """Least source power (kW) at every distance for the one fixed setting s = (dx, dz) m."""
        return np.array([kw(D.field(s, c), c) for c in cases])

    moved = np.array([kw(D.field(D.setting(r), c), c) for r, c in zip(rows, cases)])
    R = np.array([c.R / 1e3 for c in cases])
    scan = {}
    for dx in range(-500, 201, 10):
        scan[dx] = powers((dx / 1e3, dx * tan_a / 1e3))
    print("distance km:      " + " ".join("%6.0f" % r for r in R))
    print("moved (design):   " + " ".join("%6.1f" % p for p in moved))
    for dx in (0, -80, -250, -430):
        print("fixed dx %4d mm: " % dx + " ".join("%6.1f" % p for p in scan[dx]))

    def best(sel):
        """fixed setting with the least worst-case power over the distances in sel"""
        dx = min(scan, key=lambda k: scan[k][sel].max())
        return dx, scan[dx]
    for label, sel in (("15-30 km", R >= 0), ("15-24 km", R <= 24), ("18-30 km", R >= 18)):
        dx, p = best(sel)
        print("best single setting for %s: dx %d mm -> worst %.1f kW (moved: %.1f kW); per distance:\n   %s"
              % (label, dx, p[sel].max(), moved[sel].max(), " ".join("%.0f:%+.0f%%" % (r, 100 * (q / m - 1))
                                                                  for r, q, m in zip(R[sel], p[sel], moved[sel]))))
    within = [r for r, p in zip(R, moved) if p <= CAP_KW]
    print("moved: within the %.0f kW cap up to %.0f km" % (CAP_KW, max(within)))
    for dx in sorted(scan):
        ok = R[scan[dx] <= CAP_KW]
        if len(ok) == len(within) and np.all(ok == np.array(within)):
            print("fixed dx %d mm also covers every distance the moved sub covers within the cap" % dx)
    keys = sorted(scan)
    P = np.array([scan[k] for k in keys])
    i = P.argmin(axis=0)
    print("best on the line per distance (dx mm: kW, against the design's move):\n   %s" % " ".join(
        "%.0f:%d:%.1f(%+.1f%%)" % (r, keys[j], P[j, n], 100 * (P[j, n] / moved[n] - 1)) for n, (r, j) in enumerate(zip(R, i))))


if __name__ == "__main__":
    main()
