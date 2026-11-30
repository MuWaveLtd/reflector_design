"""Brute-force sub scan at 25-35 W/m^2: least source power for 80 % of the wing in band, per altitude, on a 5 mm grid
along the walk-free axis (dx, dz) ~ (-0.946, 0.326) and across it."""
import json, math, time
import numpy as np
from reflector_design.validation import tolerance_study as TS

C = TS.setup("designs/band25_35/offset_cassegrain")
assert C["hi"] == 35.0
geo = C["geo"]
u = np.array([-0.946, 0.326]); w = np.array([-u[1], u[0]])
out = {}
for case, r in zip(C["cases"], C["rows"]):
    alt = round(r["altitude_m"] / 0.3048 / 1e3)
    t0 = time.time()
    best = (math.inf, None)
    for a in np.arange(-0.65, 0.401, 0.005):
        for b in np.arange(-0.05, 0.0501, 0.005):
            dx, dz = a * u + b * w
            p = TS.least_power(C, TS.vals(C, geo.aperture_field((float(dx), 0.0, float(dz))), case))
            if p < best[0]:
                best = (p, (round(1e3 * dx, 1), round(1e3 * dz, 1)))
    # refine 1 mm around the best
    p0, (bx, bz) = best
    for dx in np.arange(bx - 5, bx + 5.1, 1.0):
        for dz in np.arange(bz - 5, bz + 5.1, 1.0):
            p = TS.least_power(C, TS.vals(C, geo.aperture_field((dx / 1e3, 0.0, dz / 1e3)), case))
            if p < best[0]:
                best = (p, (round(dx, 1), round(dz, 1)))
    v = TS.vals(C, geo.aperture_field((best[1][0] / 1e3, 0.0, best[1][1] / 1e3)), case)
    out[alt] = dict(source_kW_094dB=round(best[0] * C["line"] / 1e3, 2), source_kW_075dB=round(best[0] * 10 ** 0.075 / 1e3, 2),
                    sub_mm=best[1], tool_source_kW=round(r["source_W"] / 1e3, 2), tool_sub_mm=[r["sub_dx_mm"], r["sub_dz_mm"]],
                    best_coverage_any_power=round(TS.best_coverage(C, v), 4), secs=round(time.time() - t0))
    print(alt, out[alt], flush=True)
json.dump(out, open("band35_scan.json", "w"), indent=1)
