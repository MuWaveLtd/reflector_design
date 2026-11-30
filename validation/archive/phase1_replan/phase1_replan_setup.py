"""Phase 1 re-plan: write the candidate design folders for validation/phase1_dual_po.py (PO optimiser).

Each folder is the 1 m Phase 1 offset Cassegrain's design.json (loss budget, geometry record) with the spec changed
to the Phase 3 similarity test: the Phase 3 dual-mode horn, Fresnel-matched ranges (R3 (D/35)^2), the 25-40 W/m^2
band, and a rectenna that is the Phase 3 wing scaled by D/35 m (span x chord rectangle, span in the offset plane)
or the original 1 m^2 square. phase1_dual_po is then run with --dish D --choice 14,12,0.12 (the Phase 3 horn).

    python -m validation.phase1_replan_setup
"""
import json, os

SRC = "designs/v4_phase1_1m_5-25m_200W/offset_cassegrain/design.json"
P3 = "designs/compare35_newphysics/offset_cassegrain/design.json"
OUT = "designs/phase1_replan"


def main():
    d = json.load(open(SRC, encoding="utf-8"))
    p3 = json.load(open(P3, encoding="utf-8"))
    R3 = [r["range_m"] for r in p3["operating"]]
    span, chord = p3["rectenna"]["span_m"], p3["rectenna"]["chord_extent_m"]
    for D in (1.5, 2.0, 3.0):
        s = D / p3["dish_diameter_m"]
        for kind in ("wing", "square"):
            dd = json.loads(json.dumps(d))
            sp = dd["spec"]
            sp.update(horn_type="dual_mode", distances_m=[round(R * s * s, 2) for R in R3], s_lo=25.0, s_hi=40.0)
            if kind == "wing":
                sp.update(rectenna_shape="rectangle", rectenna_side_m=round(span * s, 3), rectenna_height_m=round(chord * s, 4))
            else:
                sp.update(rectenna_shape="square", rectenna_side_m=1.0, rectenna_height_m=None)
            dd["choice"] = list(p3["choice"][:3])
            f = os.path.join(OUT, "oc_D%.1f_%s" % (D, kind))
            os.makedirs(f, exist_ok=True)
            json.dump(dd, open(os.path.join(f, "design.json"), "w", encoding="utf-8"), indent=1)
            print(f, sp["distances_m"], sp["rectenna_shape"], sp["rectenna_side_m"], sp.get("rectenna_height_m"))


if __name__ == "__main__":
    main()
