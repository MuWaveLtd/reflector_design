"""Subreflector diffraction loss of the offset dual designs by physical optics, against the Milligan Table 8-4 value
the design tool uses (clamped to the table's range; for a concave Gregorian sub only an upper bound).

po_dual.sub_diffraction_db: PO currents on the sub (horn E/H patterns, LHCP, sub at its designed position) radiate
exactly onto the main dish; the power they put through the main reflector's surface, per feed watt, is
eta_PO. Geometric optics puts the feed power inside the sub-rim cone onto the main dish (the main rim is the image of
the sub rim), eta_GO = fraction of the feed power (co- and cross-polar) within theta_e (not FeedPattern.frac_within,
which is the co-polar part only). Diffraction loss = 10 log10(eta_GO / eta_PO).
Because the loss is a uniform factor on the aperture power, the required source power with the PO value instead of
the table value is P x 10^((L_PO - L_table) / 10) (first order: PO also reshapes the main illumination slightly).

    python -m validation.sub_diffraction_po [design folder ...]     -> validation/sub_diffraction_po.json
"""
import json, os, sys
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer, em, horn

DEFAULT = ["designs/req_oct8/p1_200W_20m", "designs/presentation_oct/phase2_offset_gregorian_5m_160m",
           "designs/compare35_newphysics/offset_cassegrain", "designs/compare35_newphysics/offset_gregorian"]


def one(folder, n_side=150):
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    L_po, eta_go, eta_po = po_dual.sub_diffraction_db(geo, fp, n_side)
    L_tab = next(i["loss_dB"] for i in d["loss_budget"]["items"] if i["item"] == "sub diffraction")
    P = d["performance"]["required_source_W"]
    return dict(design=folder, antenna=spec.antenna, dish_m=d["dish_diameter_m"], sub_lam=round(geo.Ds_major / em.cfg.lam, 1),
                eta_GO=round(eta_go, 5), eta_PO=round(eta_po, 5), loss_PO_dB=round(L_po, 3), loss_table_dB=round(L_tab, 3),
                required_W_table=P, required_W_with_PO=round(P * 10 ** ((L_po - L_tab) / 10), 1))


if __name__ == "__main__":
    out = [one(f) for f in (sys.argv[1:] or DEFAULT)]
    for r in out:
        print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join("validation", "sub_diffraction_po.json"), "w"), indent=1)
