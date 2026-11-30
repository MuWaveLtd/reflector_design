"""Phase 1 re-plan: sub fine-steering gain of the replica vs Phase 3.

Spot centroid shift (in units of D, along x = offset plane) per mm of sub move in x and z about the operating
setting of one Phase 3 row: Phase 3 with GO + Fresnel at full scale, the replica at D with PO (horn mouth field) and
GO. If the gains agree in D-units, a Phase 1 tracking loop with sub fine steering has the same normalised plant gain.

    python -m validation.phase1_replan_steer 2.0 2   > validation/phase1_replan_steer.log
"""
import sys, json, math
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import designer, em

P3 = "designs/compare35_newphysics/offset_cassegrain"
U = np.linspace(-0.9, 0.9, 73)
STEP = 2e-3          # +-2 mm, the Phase 3 sub z tolerance


def centroid(S):
    w = np.where(S >= 0.5 * S.max(), S, 0.0)
    return float(np.sum(w * U[:, None]) / w.sum()), float(np.sum(w * U[None, :]) / w.sum())


def main():
    D = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    row = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    d = json.load(open(P3 + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    s = D / geo.D
    g = og.OffsetGregorian(D, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
    feed = po_dual.horn_feed(fp)
    r = d["operating"][row]
    T0 = np.array([r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3])

    def go(o, R, T):
        return np.asarray(fresnel_map(*o.aperture_field(tuple(T)), R, list(o.H + U * o.D), list(U * o.D)))

    def po(T):
        R1 = r["range_m"] * s * s
        Xg, Yg = np.meshgrid(g.H + U * D, U * D, indexing="ij")
        pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, g.z_ap + R1)], axis=-1)
        E, H, Pf, _ = po_dual.near_field(g, feed, "lhcp", pts, tuple(T), source="aperture", fp=fp)
        return (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape)
    out = dict(D_m=D, row=row, range_P3_m=round(r["range_m"]), move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]])
    models = dict(P3_GO=lambda T: go(geo, r["range_m"], T), P1_GO=lambda T: go(g, r["range_m"] * s * s, T), P1_PO=po)
    for name, f in models.items():
        gains = {}
        for ax, e in (("x", np.array([1.0, 0, 0])), ("z", np.array([0, 0, 1.0]))):
            cp, cm = centroid(f(T0 + STEP * e)), centroid(f(T0 - STEP * e))
            gains["d_%s" % ax] = round(1e3 * (cp[0] - cm[0]) / (2 * STEP * 1e3), 3)     # 1e-3 D per mm
        out[name + "_shift_milliD_per_mm"] = gains
    out["P3_GO_shift_m_per_mm_full_scale"] = {k: round(v * geo.D / 1e3, 3) for k, v in out["P3_GO_shift_milliD_per_mm"].items()}
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
