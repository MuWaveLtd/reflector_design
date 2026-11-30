"""Categorised power-flow (Sankey) diagrams of a saved design's operating cases: every loss in its own box.

    python -m validation.oc35_loss_sankey <design folder> [out dir]

Chain (watts per case, all from the saved design and its re-built aperture field):
  source -> feed line (spec line loss) -> horn
  horn   -> one box per loss-budget item (sub diffraction, surface, support bracket, horn ohmic, mismatch: the dB split
            of design.json's loss_budget) -> radiated
  radiated -> spillover (the part of the horn power that misses the aperture: 1 - integral |A|^2 of the aperture
            field, normalised to 1 W at the horn, Milligan Eq. 1-10) -> in the aperture
  aperture -> on the wing rectenna (design row rectenna_W)
           -> beam outside the wing, inside the -10 dB spot   (spot = the saved map's cells >= peak/10, integrated)
           -> beam outside the -10 dB spot (skirts and side lobes: the rest)
  rectenna -> in band / below / above the density band (by power, as beamdesign/sankey.py)
The split of the beam is by the saved density map (level-plane density; beam-plane area / cos psi); its integral is
checked against the aperture power and printed.
"""
import math
import os
import sys
import warnings

from reflector_design.beamdesign import sankey

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def categorised(folder, i):
    import numpy as np
    from reflector_design.beamdesign import view3d
    from reflector_design.beamdesign.tolerance import Design
    fl = sankey.flows(folder, i)                          # the plain flow: source, horn, antenna items, rectenna, band
    d = view3d.design_json(folder)
    row = d["operating"][i]
    des = Design(folder)
    case = des.cases[i]
    fld = des.field(des.setting(row), case)
    xs, ys, A, h = fld.f
    A = np.asarray(A)
    eta_s = float((np.abs(A) ** 2).sum() * h * h)           # fraction of the horn power that reaches the aperture
    ap = np.abs(A) > 1e-6 * np.abs(A).max()                  # cells of the aperture
    amp = np.abs(A)[ap]
    eta_t = float(amp.sum() ** 2 / (amp.size * (amp ** 2).sum()))      # amplitude-taper (illumination) efficiency
    pat = des.fp
    edge_db = 10 * math.log10(abs(pat.co[int(des.info["theta0"] / pat.dth)]) ** 2 / abs(pat.co[0]) ** 2)
    n = {x["id"]: x for x in fl["nodes"]}
    rad, rect = fl["radiated_W"], fl["rectenna_W"]
    captured = rad * eta_s
    spill = rad - captured
    m = row["map"]["wide"]
    S = np.asarray(m["S_W_m2"])
    dx, dy = m["x_m"][1] - m["x_m"][0], m["y_m"][1] - m["y_m"][0]
    cosp = math.cos(math.radians(row.get("incidence_deg") or 0.0))
    pk = S.max()
    spot = float(S[S >= pk / 10].sum() * dx * dy / cosp)    # W inside the -10 dB contour
    tot_map = float(S.sum() * dx * dy / cosp)
    outside_wing = max(spot - rect, 0.0)
    skirts = max(captured - rect - outside_wing, 0.0)
    nodes, links = [], []

    def node(id_, label, w, col, kind):
        nodes.append(dict(id=id_, label=label, W=round(w, 3), col=col, kind=kind))

    def link(s, t, w, kind):
        if w > 0:
            links.append(dict(s=s, t=t, W=round(w, 3), kind=kind))
    node("source", "Source (amplifier)", fl["source_W"], 0, "trunk")
    node("horn", "Into the horn", fl["horn_W"], 1, "trunk")
    node("line", "Feed line (%.2f dB)" % (10 * math.log10(fl["source_W"] / fl["horn_W"])), fl["source_W"] - fl["horn_W"], 1, "loss")
    link("source", "horn", fl["horn_W"], "trunk"); link("source", "line", fl["source_W"] - fl["horn_W"], "loss")
    node("rad", "Radiated by the antenna", rad, 2, "trunk")
    link("horn", "rad", rad, "trunk")
    items = []                                                # the Ruze items (main and sub surface) as one box
    for it in n["ant"]["items"]:
        if "surface" in it["item"]:
            for o in items:
                if o["item"] == "surface tolerance (Ruze)":
                    o["loss_dB"] += it["loss_dB"]
                    o["W"] += it["W"]
                    break
            else:
                items.append(dict(it, item="surface tolerance (Ruze)"))
        else:
            items.append(dict(it))
    for k, it in enumerate(items):
        if it["W"] > 0:
            node("it%d" % k, "%s (%.2f dB)" % (it["item"], it["loss_dB"]), it["W"], 2, "loss")
            link("horn", "it%d" % k, it["W"], "loss")
    node("ap", "In the aperture", captured, 3, "trunk")
    node("spill", "Spillover (%.2f dB)\nedge taper %.1f dB" % (
        -10 * math.log10(eta_s), -edge_db), spill, 3, "loss")
    link("rad", "ap", captured, "trunk"); link("rad", "spill", spill, "loss")
    node("rect", "On the wing rectenna", rect, 4, "trunk")
    node("wide", "Beam beside the wing, inside the -10 dB spot", outside_wing, 4, "miss")
    node("skirt", "Beam outside the -10 dB spot", skirts, 4, "miss")
    link("ap", "rect", rect, "trunk"); link("ap", "wide", outside_wing, "miss"); link("ap", "skirt", skirts, "miss")
    for k in ("inband", "below", "above"):
        if k in n:
            node(k, n[k]["label"], n[k]["W"], 5, k)
            link("rect", k, n[k]["W"], k)
    fl2 = dict(fl, nodes=nodes, links=links,
               footnote="Edge taper %.1f dB at the sub rim (%.1f deg; design value %.1f dB) = %.2f dB / %.1f %% of the radiated power lost to spillover. "
                        "Amplitude-taper efficiency of the aperture illumination %.3f (%.2f dB): a gain loss, not a power loss." % (
                            -edge_db, des.info["theta0"], des.info["taper"], -10 * math.log10(eta_s), 100 * spill / rad, eta_t,
                            -10 * math.log10(eta_t)))
    info = dict(eta_taper=eta_t, edge_db=edge_db, eta_spill=eta_s, spot_W=spot, map_total_W=tot_map, captured_W=captured, rect_W=rect)
    return fl2, info


def main(folder, out=None):
    from reflector_design.beamdesign import view3d
    out = out or os.path.join(folder, "plots")
    os.makedirs(out, exist_ok=True)
    for i in range(len(view3d.design_json(folder)["operating"])):
        fl, info = categorised(folder, i)
        path = os.path.join(out, "loss_sankey_case%d.png" % i)
        sankey.render_png(fl, path)
        print(path, fl["label"], "| spillover eff %.3f, aperture W %.0f, map total W %.0f, in -10 dB spot %.0f, rect %.0f" % (
            info["eta_spill"], info["captured_W"], info["map_total_W"], info["spot_W"], info["rect_W"]), flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
