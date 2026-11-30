"""Heatmaps and radial density plots (tool GO vs vector PO with the horn near-field source) for fixed-focus designs."""
import json, math, os, sys
import numpy as np
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(_HERE))          # repository root (was a hard-coded Linux path)
sys.path.insert(0, _HERE)
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.designer import infer_choice
from reflector_design.beamdesign.plot_export import _normalise, _figure
import reflector_design.validation.po_subreflector as P


def po(X, Y):
    """density per W at the horn on the plane z_ap + R (X, Y relative to the beam centre)"""
    obs = np.stack([geo.H + X.ravel(), Y.ravel(), np.full(X.size, geo.z_ap + R)], axis=1)
    E, H = P.radiate(obs, mp, J=Jm[None])
    return P.poynting(E[0], H[0])[:, 2].reshape(X.shape)


def go(xs, ys):
    xa, ya, A, h = geo.aperture_field()
    return np.array(fresnel_map(xa, ya, A, h, R, list(geo.H + xs), list(ys)))


def save(plot, name):
    fig = _figure(_normalise(plot))
    fig.savefig(os.path.join(out, name), dpi=300)
    print("  wrote", os.path.join(out, name))


def main():
    global Jm, R, X, Y, geo, mp, out, xs
    _HERE = os.path.dirname(os.path.abspath(__file__))

    path = sys.argv[1]
    d = json.load(open(os.path.join(path, "design.json")))
    sd = {k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}
    sd["dish_diameter_m"] = d["dish_diameter_m"]
    spec = Spec(**sd).validate()
    lam = em.cfg.lam
    geo, fp, info = og.make(spec, d["dish_diameter_m"], infer_choice(d))
    items = {i["item"]: i["loss_dB"] for i in d["loss_budget"]["items"]}
    lf_go = 10 ** (-d["loss_budget"]["total_db"] / 10)
    lf_po = 10 ** (-(d["loss_budget"]["total_db"] - items["sub diffraction"]) / 10)
    line = spec.line_loss_db
    r = d["operating"][0]
    R = r["range_m"]
    lo, hi, side = spec.s_lo, spec.s_hi, spec.rectenna_side_m
    p_src_go = r["source_W"]

    # PO: feed (horn mouth Huygens source) -> PO sub -> PO main; main currents then radiate exactly to any point
    sp, sn, sa = P.og_sub_mesh(geo, lam / 12)
    feed = P.make_feed("nf", fp, geo.Fp, geo.feed_axis, 1)
    Ei, Hi = feed.fields(sp)
    mp, mN = P.main_mesh(geo.f, geo.H, geo.D, lam / 3)
    _, Hm = P.radiate(mp, sp, J=(2 * np.cross(sn, Hi) * sa[:, None])[None])
    Jm = 2 * np.cross(mN, Hm[0])


    # coverage on the rectenna cells (40 x 40), PO source power trimmed for best coverage within the source limit
    n = 40
    g = (np.arange(n) + 0.5) / n * side - side / 2
    CX, CY = np.meshgrid(g, g, indexing="ij")
    cell_po = po(CX, CY)
    cell_go = go(g, g)
    cov = lambda S: 100 * np.mean((S >= lo) & (S <= hi))
    k_go = p_src_go * 10 ** (-line / 10) * lf_go
    best = max(((cov(cell_po * m * 10 ** (-line / 10) * lf_po), -m) for m in np.linspace(0.3, 1.0, 351) * spec.power_w))
    p_src_po = -best[1]
    k_po = p_src_po * 10 ** (-line / 10) * lf_po
    print("%s: GO %.1f %% at %.1f W source | PO %.1f %% at %.1f W source" % (os.path.basename(path), cov(cell_go * k_go), p_src_go,
                                                                           best[0], p_src_po))

    # beam maps
    half = max(1.25 * side, 1.0)
    m = 101
    xs = np.linspace(-half, half, m)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    S_po = po(X, Y) * k_po
    S_go = go(xs, xs) * k_go
    out = os.path.join(path, "plots")
    os.makedirs(out, exist_ok=True)
    title = "%.2f m offset Gregorian, %g m, %g W" % (geo.D, R, spec.power_w)
    sq = [[-side / 2, -side / 2], [side / 2, -side / 2], [side / 2, side / 2], [-side / 2, side / 2]]


    vmax = float(max(S_po.max(), S_go.max()))
    for tag, S, cv, p in (("po", S_po, best[0], p_src_po), ("go", S_go, cov(cell_go * k_go), p_src_go)):
        lab = "PO" if tag == "po" else "tool (GO)"
        base = dict(kind="heatmap", xlabel="x (m)", ylabel="y (m)", x=xs.tolist(), y=xs.tolist(), values=S.tolist(),
                    vmin=0, vmax=vmax, peak=float(S.max()), band=[lo, hi], outlines=[sq])
        save(dict(base, title="%s, %s: %.0f W, %.1f %% in band" % (title, lab, p, cv)), "ff_heatmap_%s.png" % tag)
        save(dict(base, mode="band", title="%s, %s: in-band map, %.1f %%" % (title, lab, cv)), "ff_band_%s.png" % tag)

    # cuts through the centre and the azimuthal-mean radial profile
    c = m // 2
    rr = np.hypot(X, Y)
    edges = np.linspace(0, half, 41)
    mid = 0.5 * (edges[1:] + edges[:-1])
    radial = lambda S: [float(S[(rr >= a) & (rr < b)].mean()) for a, b in zip(edges[:-1], edges[1:])]
    series = [dict(name="PO, x cut (offset plane)", pts=list(zip(xs.tolist(), S_po[:, c].tolist())), marker=False),
              dict(name="PO, y cut", pts=list(zip(xs.tolist(), S_po[c, :].tolist())), marker=False),
              dict(name="Tool, x cut", pts=list(zip(xs.tolist(), S_go[:, c].tolist())), marker=False, dash=True),
              dict(name="Tool, y cut", pts=list(zip(xs.tolist(), S_go[c, :].tolist())), marker=False, dash=True)]
    save(dict(kind="line", title="%s: cuts through the beam centre" % title, xlabel="Position (m)",
              ylabel="Power density (W/m²)", series=series, band=dict(lo=lo, hi=hi), vlines=[-side / 2, side / 2],
              x=dict(min=-half, max=half), y=dict(min=0)), "ff_cuts.png")
    save(dict(kind="line", title="%s: radial power density" % title, xlabel="Radius from beam centre (m)",
              ylabel="Power density (W/m²)",
              series=[dict(name="Average power density", pts=list(zip(mid.tolist(), radial(S_po))), marker=False, area=True)],
              band=dict(lo=lo, hi=hi), vlines=[side / 2, side / math.sqrt(2)], x=dict(min=0, max=half), y=dict(min=0)),
         "ff_radial.png")


if __name__ == "__main__":
    main()
