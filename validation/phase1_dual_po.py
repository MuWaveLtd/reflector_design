"""Phase 1 dual reflector, scored with vector physical optics (no GO): for each range, the subreflector move that
gives the most rectenna cells in the 25-35 W/m^2 band from a source of at most spec.power_w (200 W), then the
least power for that coverage.

Search per range: a coarse grid of sub moves (along the design's walk-free move axis and across it, in lambda), then
a pattern search down to lambda/20. The source power is tuned at every setting (Rectenna.eval_values, capped at the
spec's horn power). PO: beamdesign.po_dual.near_field (the conical horn's TE11 mouth field as the LHCP source, the sub translated as a rigid body,
exact radiation to the rectenna cells, Poynting vector normal to the rectenna). The loss budget minus its Table 8-4
item is applied (PO contains the sub's diffraction).

    python -m validation.phase1_dual_po designs/v4_phase1_1m_5-25m_200W/offset_gregorian 10 12.5 15 17.5 20
"""
import json, math, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from reflector_design.beamdesign import designer, em

SOURCE = "aperture"     # the horn's mouth currents (the sub is inside the horn's near field); "far" = point feed


def _setup(folder, D=None, choice=None):
    """D: build the same design (horn, geometry choice) at another dish diameter; its sub-move axis is then
    recomputed (offset_gregorian.sub_move_axis at the geometric-mean range, as the design tool does) and the
    loss budget is kept (shortcut: the surface items change slightly with D)."""
    from reflector_design.beamdesign import po_dual
    from reflector_design.beamdesign.spec import Spec
    from reflector_design.beamdesign.horn import use
    from reflector_design.beamdesign.nearfield import Rectenna
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    choice = choice or (tuple(d["choice"]) if d.get("choice") else None)
    geo, fp, info = designer._build(spec, D or d["dish_diameter_m"], choice)
    lb = d["loss_budget"]
    diff = sum(i["loss_dB"] for i in lb["items"] if i["item"] == "sub diffraction")
    lossC = 10 ** (-(lb["total_db"] - diff) / 10)
    if D is None:
        ang = math.radians(d["geometry"]["sub_move_axis_deg"])
        ua = (math.cos(ang), 0.0, math.sin(ang))
    else:
        from reflector_design.beamdesign.geometries.offset_gregorian import sub_move_axis
        rng = spec.distances_m
        ua = tuple(sub_move_axis(geo, R=math.sqrt(min(rng) * max(rng))))
    return d, spec, geo, fp, Rectenna.from_spec(spec), lossC, ua, po_dual, em


def optimise(args):
    folder, R, sub_step, main_step = args[:4]
    p_source = args[4] if len(args) > 4 else None     # override the design's source power (W)
    D = args[5] if len(args) > 5 else None             # override the dish diameter (m)
    choice = args[6] if len(args) > 6 else None        # override the horn / geometry trial (theta0, taper, S, k)
    d, spec, geo, fp, rect, lossC, ua, po_dual, em = _setup(folder, D, choice)
    lam = em.cfg.lam
    pu = (-ua[2], 0.0, ua[0])
    feed = po_dual.horn_feed(fp)
    X, Y = rect.points(geo.H, 0.0)
    Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
    pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], axis=-1)
    mask = np.asarray(rect.mask)
    pmax = spec.p_horn_max if p_source is None else p_source * 10 ** (-spec.line_loss_db / 10)
    cache = {}

    def score(t, p):
        key = (round(t, 4), round(p, 4))
        if key not in cache:
            T = (lam * (t * ua[0] + p * pu[0]), 0.0, lam * (t * ua[2] + p * pu[2]))
            E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", pts, T, sub_step, main_step, source=SOURCE, fp=fp)
            S = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape)[mask] * lossC
            ev = rect.eval_values(list(S), pmax)
            cache[key] = (rect.rank(ev), ev, S, E)
        return cache[key]
    best = max(((t, p) for t in np.arange(-1.0, 6.01, 0.5) for p in np.arange(-2.0, 2.01, 0.5)), key=lambda k: score(*k)[0])
    for step in (0.25, 0.1, 0.05):
        moved = True
        while moved:
            moved = False
            for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
                c = (best[0] + i * step, best[1] + j * step)
                if score(*c)[0] > score(*best)[0]:
                    best, moved = c, True
    _, ev, S, E = score(*best)
    # circular polarisation on the rectenna (wave towards +z, exp(j w t), IEEE): LHCP = (x + j y)/sqrt 2,
    # RHCP = (x - j y)/sqrt 2; power in each hand summed over the cells
    eL, eR = np.array([1, 1j, 0]) / math.sqrt(2), np.array([1, -1j, 0]) / math.sqrt(2)
    pL, pR = float(np.sum(np.abs(E @ np.conj(eL)) ** 2)), float(np.sum(np.abs(E @ np.conj(eR)) ** 2))
    xpol_db = 10 * math.log10(min(pL, pR) / max(pL, pR))
    hand = "LHCP" if pL >= pR else "RHCP"
    # the same setting with the far-field (point) feed, to show the horn near-field effect
    Tb = (lam * (best[0] * ua[0] + best[1] * pu[0]), 0.0, lam * (best[0] * ua[2] + best[1] * pu[2]))
    Ef, Hf, Pff, _ = po_dual.near_field(geo, feed, "lhcp", pts, Tb, sub_step, main_step)
    Sf = (0.5 * np.real(np.cross(Ef, np.conj(Hf)))[:, 2] / Pff).reshape(Xg.shape)[mask] * lossC
    evf = rect.eval_values(list(Sf), pmax)
    T = (lam * (best[0] * ua[0] + best[1] * pu[0]), 0.0, lam * (best[0] * ua[2] + best[1] * pu[2]))
    line = 10 ** (spec.line_loss_db / 10)
    # coverage at the full 200 W source, and the tolerance to a 1 mm sub error (worst over 4 directions)
    s200 = pmax * S
    at200 = float(np.mean((s200 >= rect.s_lo) & (s200 <= rect.s_hi)))
    return dict(D=geo.D, range_m=R, move_lambda=(round(best[0], 2), round(best[1], 2)),
                sub_dx_mm=round(1e3 * T[0], 2), sub_dz_mm=round(1e3 * T[2], 2),
                inband_pct=round(100 * ev["f_band"], 1), horn_W=round(ev["p_horn"], 1), source_W=round(ev["p_horn"] * line, 1),
                s_min=round(ev["s_min"], 2), s_max=round(ev["s_max"], 2), inband_at_full_power_pct=round(100 * at200, 1),
                hand_at_rectenna=hand, opposite_hand_dB=round(xpol_db, 1), farfield_feed_inband_pct=round(100 * evf["f_band"], 1),
                evaluations=len(cache))


def main():
    args = sys.argv[1:]
    p_source, D, choice = None, None, None
    if "--choice" in args:                        # e.g. 32,22,0.08,6 (theta0, taper dB, S, geometry trial)
        i = args.index("--choice")
        v = args[i + 1].split(",")
        choice = (float(v[0]), float(v[1]), float(v[2])) + ((int(v[3]),) if len(v) > 3 else ())
        del args[i:i + 2]
    if "--dish" in args:                          # same design at another dish diameter
        i = args.index("--dish")
        D = float(args[i + 1])
        del args[i:i + 2]
    if "--power" in args:                         # e.g. the 200 W reflector driven by an 80 W source
        i = args.index("--power")
        p_source = float(args[i + 1])
        del args[i:i + 2]
    folder = args[0]
    ranges = [float(x) for x in args[1:]] or [10.0, 12.5, 15.0, 17.5, 20.0]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=min(len(ranges), 7)) as ex:
        for r in ex.map(optimise, [(folder, R, None, None, p_source, D, choice) for R in ranges]):
            print(json.dumps(r), flush=True)
    print("elapsed %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
