"""A static astigmatic correction on the Phase 3 35 m offset Gregorian (mode-matched dual-mode feed): is the
fanbeam_astig 'fixed astigmatism' saving there in the real antenna, on top of what the sub moves already give?

The correction is an aperture phase -k d y^2 / 2 (d in 1/m; y the aperture axis that maps to the beam-plane Y,
the same axis as fanbeam_astig's axis 1), i.e. a fixed shaping of the main dish or sub of d (D/2)^2 / 2 of edge
path. shortcut: aperture-method approximation (as offset_fanbeam's surface correction); a shaped-sub synthesis
would set the surface exactly - do that only if the saving here is worth it.
Every operating row's sub move (dx, dz) and source power are re-optimised exactly as in the design (og.evaluate).

    python -m validation.og_astig [taper_dB:d,d,... (d in 1e-5 / m) ...]     -> designs/og_astig.json
    e.g. python -m validation.og_astig 20:-4,-2,-1,0,1,2,3,4 14:0,3,6.6,9 8:0,3,6.6,9
"""
import json, os, sys
import numpy as np
from reflector_design.beamdesign import em
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import designer
from reflector_design.validation.dualmode_designs import variant_spec

CHOICE = (32.0, 20.0, 0.08, 6)      # validation/dualmode_designs_p3.json, dual_mm (other tapers: same cone, S, trial)


def run(args):
    taper, d = args
    spec, _ = variant_spec("p3", "dual_mm")
    try:
        geo, fp, info = designer._build(spec, 35.0, (CHOICE[0], taper) + CHOICE[2:])
    except Exception as e:
        out = dict(taper_db=taper, d_per_m=d, error=repr(e))
        print(json.dumps(out), flush=True)
        return out
    k = em.cfg.k
    orig = geo.aperture_field

    def field(T=(0.0, 0.0, 0.0), n=og.NAP):
        xs, ys, A, h = orig(T, n)
        y = np.asarray(ys)
        return xs, ys, np.asarray(A, complex) * np.exp(-0.5j * k * d * y * y)[None, :], h

    geo.aperture_field = field
    ev = og.evaluate(spec, geo, fp, info, refine=True)
    p = designer.power_need(spec, ev["rows"])
    out = dict(taper_db=taper, d_per_m=d, edge_waves=round(d * (geo.D / 2) ** 2 / 2 / em.cfg.lam, 3),
               required_source_W=round(p["required_source_W"], 1), worst_inband_pct=p["worst_inband_pct"],
               per_row_kW=[round(r["source_W"] / 1e3, 2) for r in ev["rows"]],
               sub_moves_mm=[(r.get("sub_dx_mm"), r.get("sub_dz_mm")) for r in ev["rows"]])
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(float(t), float(x) * 1e-5) for a in (sys.argv[1:] or ["20:-4,-2,-1,0,1,2,3,4"])
            for t, xs in [a.split(":")] for x in xs.split(",")]
    with ProcessPoolExecutor(max_workers=min(8, len(jobs))) as ex:
        rows = list(ex.map(run, jobs))
    old = json.load(open("designs/og_astig.json")) if os.path.exists("designs/og_astig.json") else []
    old = [r for r in old if (r.get("taper_db", 20.0), r["d_per_m"]) not in {(t, d) for t, d in jobs}]
    json.dump(old + rows, open("designs/og_astig.json", "w"), indent=1)
