"""Phase 1 offset single reflector, horn slide chosen with vector PO and the horn's MOUTH CURRENTS as the source
(po_dual.single_near_field(source="aperture"); validated against PyPO to 0.1-1.7 % rms, validation/pypo_phase1.py).
The far-field point feed overstated coverage by up to 20 points at 10-15 m, so the design tool's GO slides are
re-chosen here.

Per range: the rectenna (1 m^2, 20 x 20 cells) on the CP-squinted spot (side chosen by PO), the slide searched over
[0, max_slide] (4 mm grid, then 1 mm), the horn power chosen <= the cap (Rectenna.eval_values, coverage objective)
for each source power cap. Loss budget: the design's whole budget (no sub diffraction for a single reflector);
for other dish sizes the same horn (theta0, taper, S) and the same budget are used (shortcut: the budget's surface
and feed-arm items change slightly with D, recompute with designer._build's budget if this matters).

    python -m validation.phase1_single_po      -> validation/phase1_single_po.json
"""
import json, math, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from reflector_design.beamdesign import designer, em, horn

HORNS = {"conical": "designs/v4_phase1_1m_5-25m_200W/offset", "dual-mode": "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset"}
DISHES = [0.8, 1.0, 1.2]
RANGES = [5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0]
CAPS_W = [200.0, 150.0]


def optimise(args):
    folder, D, R = args
    from reflector_design.beamdesign import po_dual
    from reflector_design.beamdesign.spec import Spec
    from reflector_design.beamdesign.nearfield import Rectenna
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, D, tuple(d["choice"]))
    loss = 10 ** (-d["loss_budget"]["total_db"] / 10)
    rect = Rectenna.from_spec(spec)
    feed = po_dual.horn_feed(fp)
    yc = R * math.tan(geo.g["squint"])
    Xc = np.asarray(rect.points(geo.H, 0.0)[0])
    cache = {}

    def S(dmm, sgn):
        key = (dmm, sgn)
        if key not in cache:
            Yc = np.asarray(rect.points(geo.H, sgn * yc)[1])
            Xg, Yg = np.meshgrid(Xc, Yc, indexing="ij")
            pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], -1)
            E, H, Pf, _ = po_dual.single_near_field(geo, feed, "lhcp", pts, dmm / 1e3, source="aperture", fp=fp)
            cache[key] = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * loss
        return cache[key]

    sgn = max((1, -1), key=lambda s: S(0, s).mean())       # the side the CP squint actually puts the spot
    dmax = int(1e3 * geo.max_slide(fp))
    out = dict(folder=folder, horn=spec.horn_type, D=D, range_m=R, max_slide_mm=dmax, results={})
    for cap in CAPS_W:
        pmax = cap * 10 ** (-spec.line_loss_db / 10)
        score = lambda dmm: rect.rank(rect.eval_values(list(S(dmm, sgn)), pmax))
        best = max(range(0, dmax + 1, 4), key=score)
        best = max(range(max(0, best - 3), min(dmax, best + 3) + 1), key=score)
        ev = rect.eval_values(list(S(best, sgn)), pmax)
        out["results"][str(int(cap))] = dict(slide_mm=best, inband_pct=round(100 * ev["f_band"], 1), horn_W=round(ev["p_horn"], 1),
                                             source_W=round(ev["p_horn"] * 10 ** (spec.line_loss_db / 10), 1),
                                             s_min=round(ev["s_min"], 2), s_max=round(ev["s_max"], 2),
                                             peak_at_cap_W_m2=round(float(S(best, sgn).max() * pmax), 1))
    out["evaluations"] = len(cache)
    return out


def fixed_slide(args):
    """No moving feed: one horn position for every range, only the source power set per range (<= each cap).
    Returns, per cap, the slide with the best mean coverage over RANGES and its per-range coverage."""
    folder, D, step = args
    from reflector_design.beamdesign import po_dual
    from reflector_design.beamdesign.spec import Spec
    from reflector_design.beamdesign.nearfield import Rectenna
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, D, tuple(d["choice"]))
    loss = 10 ** (-d["loss_budget"]["total_db"] / 10)
    rect = Rectenna.from_spec(spec)
    feed = po_dual.horn_feed(fp)
    Xc = np.asarray(rect.points(geo.H, 0.0)[0])
    dmax = int(1e3 * geo.max_slide(fp))
    cov = {cap: {} for cap in CAPS_W}
    for dmm in range(0, dmax + 1, step):
        for R in RANGES:
            yc = R * math.tan(geo.g["squint"])
            best = None
            for sgn in (1, -1):
                Yc = np.asarray(rect.points(geo.H, sgn * yc)[1])
                Xg, Yg = np.meshgrid(Xc, Yc, indexing="ij")
                pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], -1)
                E, H, Pf, _ = po_dual.single_near_field(geo, feed, "lhcp", pts, dmm / 1e3, source="aperture", fp=fp)
                v = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * loss
                if best is None or v.mean() > best.mean():
                    best = v
            for cap in CAPS_W:
                ev = rect.eval_values(list(best), cap * 10 ** (-spec.line_loss_db / 10))
                cov[cap].setdefault(dmm, []).append(round(100 * ev["f_band"], 1))
    out = dict(folder=folder, horn=spec.horn_type, D=D, results={})
    for cap in CAPS_W:
        dbest = max(cov[cap], key=lambda k: np.mean(cov[cap][k]))
        out["results"][str(int(cap))] = dict(slide_mm=dbest, mean_inband_pct=round(float(np.mean(cov[cap][dbest])), 1),
                                             per_range=dict(zip(RANGES, cov[cap][dbest])))
    return out


def main_fixed():
    jobs = [(f, D, 6) for f in HORNS.values() for D in DISHES]
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(fixed_slide, jobs))
    for r in res:
        print(json.dumps(r), flush=True)
    json.dump(res, open("validation/phase1_single_po_fixed.json", "w"), indent=1)


def main():
    jobs = [(f, D, R) for f in HORNS.values() for D in DISHES for R in RANGES]
    t0 = time.time()
    res = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for r in ex.map(optimise, jobs):
            print(json.dumps(r), flush=True)
            res.append(r)
    summary = {}
    for h, f in HORNS.items():
        for D in DISHES:
            rows = [r for r in res if r["folder"] == f and r["D"] == D]
            for cap in CAPS_W:
                v = [r["results"][str(int(cap))]["inband_pct"] for r in rows]
                summary["%s %.1f m %d W" % (h, D, cap)] = dict(mean_inband_pct=round(float(np.mean(v)), 1), worst_pct=min(v),
                                                               per_range=dict(zip(RANGES, v)))
    for k, v in summary.items():
        print(k, v, flush=True)
    json.dump(dict(rows=res, summary=summary), open("validation/phase1_single_po.json", "w"), indent=1)
    print("elapsed %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main_fixed() if "--fixed" in sys.argv else main()
