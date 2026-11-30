"""Does a deeper edge taper (less sub spillover) lower the power on the 35 m offset Cassegrain?

For each fixed horn taper T the angle theta0 and flare S are optimised (CMA-ES, beamdesign.horn_opt) over the corner
cases of validation/horn_opt_sweep (re-pointing 150 m, global search), start = the 11.24 dB optimum. Reports the worst-case
source power and the horn's spillover past the sub rim (horn power outside the theta0 cone).

    python -m validation.oc35_taper_scan [workers]     (output designs/oc35_taper_scan/taper_<T>.json, cached)
Run with NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_THREADING_LAYER=workqueue.
"""
import json
import math
import os
import sys
import warnings

from reflector_design.beamdesign import em, horn

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "designs", "oc35_taper_scan")
TAPERS = [14.0, 16.0, 18.0]
START = (18.09, 11.24, 0.05)
TRIAL = 18


def main(workers=2):
    warnings.simplefilter("ignore")
    from reflector_design.validation import horn_opt_sweep as H
    from reflector_design.beamdesign import horn_opt
    os.makedirs(OUT, exist_ok=True)
    res = {}
    for T in TAPERS:
        f = os.path.join(OUT, "taper_%g.json" % T)
        if os.path.exists(f):
            res[T] = json.load(open(f))
            continue
        box = dict(H.BOX, horn_tapers_db=[T - 0.01, T + 0.01])
        spec = H.make_spec(workers=workers, repoint_max_m=150.0, **box)
        r = horn_opt.optimise_horn(spec, 35.0, (START[0], T, START[2]), method="cma", budget=24, popsize=6,
                                   workers=workers, template=H.START + (TRIAL,), say=print)
        b = r["best"]
        th, tp, S = b["choice"][:3]
        em.set_frequency(5.8e9)
        fp = horn.feed(th, tp, S)
        w = fp.frac_within(th)
        res[T] = dict(taper=T, horn=[th, tp, S], required_source_W=b["required_source_W"], meets_target=b["meets_target"],
                      worst_inband_pct=b["worst_inband_pct"], spill_dB=-10 * math.log10(w), evaluations=r["evaluations"])
        json.dump(res[T], open(f, "w"), indent=1, default=float)
    for T, v in res.items():
        print("taper %4.1f dB: horn %s  %.1f kW  spill %.2f dB  meets=%s" % (T, [round(x, 3) for x in v["horn"]],
              v["required_source_W"] / 1e3, v["spill_dB"], v["meets_target"]))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
