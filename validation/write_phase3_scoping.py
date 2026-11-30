"""Write the optimised Phase 3 scoping designs (4 antenna types x 5 dish sizes) as GUI-readable design folders.

For every type and dish diameter of validation/design_review_optimised.py: take its cached optimised horn
(<OUT>/horn/<type>_<D>.json), run designer.finalise (maps, loss budget, HFSS description) with the global focus search
under each of the three search variants of the review (best-of-three: (64 pts, 3 polishes, seed 0), (256, 6, 1),
(128, 4, 2)) and keep the design with the least required source power among those that meet the coverage target.
Envelope: the horn-search corner cases of the review (55 / 75 kft over the 1300 m site at slant 0 / 20 deg, both wing
headings), least-power settings, mount re-pointing on the offset types. (The review's 30-case table is in
<OUT>/full_b3; the folders here carry the corner cases with full maps.)

    python -m validation.write_phase3_scoping [type ...]     env BEAMDESIGN_OUT (review output), SCOPING_OUT (target)
Output: <SCOPING_OUT or OUT/../phase3_scoping>/<type>_<D>m/{design.json, HFSS, CSV ...}
"""
import json, os, sys, time, warnings

from reflector_design.beamdesign import designer, search
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import writer                  # noqa: E402
from reflector_design.validation import design_review_optimised as dro            # noqa: E402

OUT = os.environ.get("SCOPING_OUT") or os.path.join(os.path.dirname(dro.OUT), "phase3_scoping")


def one(ant, D):
    f = os.path.join(dro.OUT, "horn", "%s_%g.json" % (ant, D))
    best = json.load(open(f))["best"]
    if not best:
        return None
    choice = tuple(best["choice"])
    spec = dro.make_spec(ant)
    pick, t0 = None, time.time()
    for n, pol, seed in dro.VARIANTS:
        search.GLOBAL_N, search.GLOBAL_POLISH, search.GLOBAL_SEED = n, pol, seed
        try:
            d = designer.finalise(spec, D, choice)
        except (ValueError, RuntimeError, ZeroDivisionError) as exc:
            print("  variant", (n, pol, seed), "failed:", exc, flush=True)
            continue
        finally:
            search.GLOBAL_N, search.GLOBAL_POLISH, search.GLOBAL_SEED = 64, 3, 0
        pf = d["performance"]
        key = (not pf["meets_target"], pf["required_source_W"])
        print("  variant", (n, pol, seed), "%.1f kW" % (key[1] / 1e3), flush=True)
        if pick is None or key < pick[0]:
            pick = (key, d)
    if pick is None:
        return None
    d = pick[1]
    folder = os.path.join(OUT, "%s_%gm" % (ant, D))
    writer.write(d, folder)
    print("%-18s %4.1f m -> %s  %.1f kW  (%.0f s)" % (ant, D, folder, pick[0][1] / 1e3, time.time() - t0), flush=True)
    return folder


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for ant in (sys.argv[1:] or list(dro.TYPES)):
        for D in dro.DIAMETERS:
            one(ant, D)
