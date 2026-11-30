"""Phase 1 re-plan: PyPO check of the recommended Phase 1 antenna (the 35 m offset Cassegrain replica at D, same
horn) at one Fresnel-matched case: PyPO (independent C++ PO) vs the package PO (po_dual.near_field) vs GO + Fresnel,
on a beam-normal grid +-0.9 D at the scaled range, with the Phase 3 sub move of that row.

    python -m validation.phase1_replan_pypo 2.0 2    > validation/phase1_replan_pypo.log   (D, Phase 3 row index)
"""
import sys, json, math, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.pypo_link import pypo_run, available, ETA
from reflector_design.beamdesign import designer, em

P3 = "designs/compare35_newphysics/offset_cassegrain"


def main():
    D = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    row = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    ok, err, ver = available()
    if not ok:
        raise SystemExit("PyPO not available: %s" % err)
    d = json.load(open(P3 + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    s = D / geo.D
    g = og.OffsetGregorian(D, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
    r = d["operating"][row]
    T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
    R1 = r["range_m"] * s * s
    U = np.linspace(-0.9, 0.9, 37)
    xs, ys = g.H + U * D, U * D
    t0 = time.time()
    py = pypo_run(g, fp, T, (xs, ys, g.z_ap + R1))
    Spy, pts = np.asarray(py["poynting_z"]) / ETA, np.asarray(py["points"])
    tp = time.time() - t0
    E, H, Pf, n = po_dual.near_field(g, po_dual.horn_feed(fp), "lhcp", pts, T, source="aperture", fp=fp)
    Spk = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
    # GO + Fresnel on the same points (PyPO's grid order is checked against ours by matching coordinates)
    G = np.asarray(fresnel_map(*g.aperture_field(T), R1, list(xs), list(ys)))
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    idx = np.lexsort((pts[:, 1], pts[:, 0]))
    assert np.allclose(pts[idx, 0], Xg.ravel(), atol=1e-6) and np.allclose(pts[idx, 1], Yg.ravel(), atol=1e-6), "grid mismatch"
    Spy, Spk = Spy[idx], Spk[idx]
    Gv = G.ravel()
    core = Spk >= 0.5 * Spk.max()
    rms = lambda a, b: round(100 * float(np.sqrt(np.mean((a - b)[core] ** 2)) / b[core].mean()), 2)
    wing = (np.abs(Yg.ravel()) < 1e-9) & (np.abs(Xg.ravel() - g.H) <= 0.5 * D + 1e-9)
    print(json.dumps(dict(pypo_version=ver, D_m=D, row=row, range_P3_m=round(r["range_m"]), range_P1_m=round(R1, 2),
                          move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]], points=int(len(Spk)), core_points=int(core.sum()),
                          rms_pct=dict(pypo_vs_package=rms(Spy, Spk), go_vs_package=rms(Gv, Spk), go_vs_pypo=rms(Gv, Spy)),
                          core_mean_ratio_pypo_over_package=round(float(Spy[core].mean() / Spk[core].mean()), 4),
                          peak_ratio_pypo_over_package=round(float(Spy.max() / Spk.max()), 4),
                          wing_line_rms_pct_pypo_vs_package=round(100 * float(np.sqrt(np.mean((Spy - Spk)[wing] ** 2)) / Spk[wing].mean()), 2),
                          pypo_s=round(tp, 1))), flush=True)


if __name__ == "__main__":
    main()
