"""Power flow of one operating case as a Sankey diagram: where the source power goes, from the amplifier to the
rectenna cells in and out of the density band. Used by the GUI's "Power flow" tab and the CLI:

    python -m beamdesign sankey <design folder> [--case N | --all] [--out DIR]

Every number comes from the saved design (design.json) and, for the band split, the design's own aperture field
re-built by tolerance.Design (the same cells and densities the design scored). Nothing new is modelled:

  source -> feed line         source_W - horn_W (the spec's line loss, dB)
  horn   -> antenna losses    horn_W x (1 - 10^(-L/10)), L = loss_budget.total_db; split over the items by their dB
  radiated -> atmosphere      slant designs with a zenith loss A: radiated x (1 - 10^(-A / (10 cos psi)))
  at the aircraft -> rectenna rectenna_W (the row's power on the rectenna, level-plane density x area)
  at the aircraft -> misses   the rest: beam power outside the rectenna (and the cos(psi) of a tilted rectenna)
  rectenna -> in / below / above band   rectenna_W split by the share of the cells' density sum in each class

The loss budget's items are the Milligan items (sub diffraction, surface, struts, ...). Spillover and taper are not
a separate item here: the design's aperture field already carries them, so they show up as power that misses the
rectenna. The flow stops at RF on the rectenna (no RF-to-DC conversion).
"""
import argparse
import hashlib
import json
import math
import os

from .view3d import case_label, design_json, rectenna_densities

COLOUR = dict(trunk="#6a4c93", loss="#9a9a9a", miss="#D55E00", inband="#009E73", below="#56B4E9", above="#E69F00")


def band_split(folder, i):
    """Share (0-1) of the rectenna's density sum below, in and above the band for case i, from the re-built design
    (view3d's cached design and cell densities); None if the design cannot be re-built."""
    try:
        S, lo, hi = rectenna_densities(folder, i)
    except Exception:                                             # old files, types without an adapter, ...
        return None
    tot = float(S.sum())
    if not tot > 0:
        return None
    inband = (S >= lo) & (S <= hi)
    return dict(below=float(S[S < lo].sum() / tot), inband=float(S[inband].sum() / tot),
                above=float(S[S > hi].sum() / tot), cells_inband_pct=float(inband.mean() * 100))


def flows(folder, i=0, split=True):
    """Nodes and links (W) of operating case i. Node: id, label, W, col (column, left to right), kind."""
    d = design_json(folder)
    sp, rows = d["spec"], d.get("operating") or []
    if not 0 <= i < len(rows):
        raise ValueError("no operating case %d" % i)
    row = rows[i]
    src = float(row.get("source_W") or 0.0)
    if not src > 0:
        raise ValueError("case %d has no source power" % i)
    line_db = float(sp.get("line_loss_db") or 0.0)
    horn_w = float(row["horn_W"]) if row.get("horn_W") is not None else src * 10 ** (-line_db / 10)
    lb = d.get("loss_budget") or {}
    items = [x for x in lb.get("items", []) if (x.get("loss_dB") or 0) > 0]
    tot_db = float(lb.get("total_db") or sum(x["loss_dB"] for x in items))
    rad = horn_w * 10 ** (-tot_db / 10)
    psi = math.radians(row.get("incidence_deg") or 0.0)
    atm_db = float(sp.get("atmos_zenith_loss_db") or 0.0) if sp.get("geometry") == "slant" else 0.0
    at_rx = rad * 10 ** (-atm_db / (10 * max(math.cos(psi), 1e-6))) if atm_db > 0 else rad
    rect_w = min(float(row.get("rectenna_W") or 0.0), at_rx)
    rx_name = "wing rectenna" if sp.get("rectenna_shape") == "panels" or sp.get("geometry") == "slant" else "rectenna"

    nodes, links = [], []

    def node(id_, label, w, col, kind, **kw):
        nodes.append(dict(id=id_, label=label, W=round(w, 3), col=col, kind=kind, **kw))

    def link(s, t, w, kind):
        if w > 0:
            links.append(dict(s=s, t=t, W=round(w, 3), kind=kind))

    node("source", "Source (amplifier)", src, 0, "trunk")
    node("horn", "Into the horn", horn_w, 1, "trunk")
    node("line", "Feed line loss (%.2f dB)" % line_db, src - horn_w, 1, "loss")
    link("source", "horn", horn_w, "trunk"); link("source", "line", src - horn_w, "loss")
    node("rad", "Radiated", rad, 2, "trunk")
    node("ant", "Antenna losses (%.2f dB)" % tot_db, horn_w - rad, 2, "loss",
         items=[dict(item=x["item"], loss_dB=x["loss_dB"], W=round((horn_w - rad) * x["loss_dB"] / tot_db, 3)) for x in items] if tot_db > 0 else [])
    link("horn", "rad", rad, "trunk"); link("horn", "ant", horn_w - rad, "loss")
    col = 3
    prev = "rad"
    if atm_db > 0:
        node("air", "Reaches the aircraft" if rx_name == "wing rectenna" else "Reaches the rectenna", at_rx, col, "trunk")
        node("atm", "Atmosphere (%.2f dB)" % (atm_db / max(math.cos(psi), 1e-6)), rad - at_rx, col, "loss")
        link(prev, "air", at_rx, "trunk"); link(prev, "atm", rad - at_rx, "loss")
        prev, col = "air", col + 1
    node("rect", "On the " + rx_name, rect_w, col, "trunk")
    node("miss", "Misses the " + rx_name, at_rx - rect_w, col, "miss")
    link(prev, "rect", rect_w, "trunk"); link(prev, "miss", at_rx - rect_w, "miss")
    bs = band_split(folder, i) if split else None
    lo, hi = sp.get("s_lo"), sp.get("s_hi")
    if bs:
        col += 1
        for k, lab in (("inband", "In band (%g-%g W/m2)" % (lo, hi)), ("below", "Below %g W/m2" % lo), ("above", "Above %g W/m2" % hi)):
            w = rect_w * bs[k]
            if w > 0:
                node(k, lab, w, col, k)
                link("rect", k, w, k)
    return dict(i=i, label=case_label(row, sp, plain=True), antenna=sp.get("antenna"), source_W=src, horn_W=horn_w, radiated_W=rad,
                rectenna_W=rect_w, end_to_end_pct=round(100 * rect_w / src, 3),
                inband_W=round(rect_w * bs["inband"], 3) if bs else None,
                cells_inband_pct=round(bs["cells_inband_pct"], 2) if bs else None, inband_pct=row.get("inband_pct"),
                band=[lo, hi], nodes=nodes, links=links, n_cases=len(rows),
                note="Spillover and aperture taper are carried by the design's aperture field, so they appear as power "
                     "that misses the %s; the band split is by power (the coverage figure is by cell count)." % rx_name)


# ----------------------------------------------------------------------------------------------- layout (shared)
def layout(fl, width=1000.0, height=420.0, node_w=14.0, gap=26.0, min_h=2.0):
    """Node boxes and link bands in a width x height box (y down). Returns nodes (x, y, h) and links (y0 at the source
    side, y1 at the target side, thickness th). The GUI's SVG uses the same rules (app.js sankeyLayout)."""
    nodes = {n["id"]: dict(n) for n in fl["nodes"]}
    cols = sorted({n["col"] for n in nodes.values()})
    ncol = len(cols)
    by_col = {c: [n for n in fl["nodes"] if n["col"] == c] for c in cols}
    tot = max(sum(n["W"] for n in by_col[c]) for c in cols) or 1.0
    k = min((height - gap * (len(by_col[c]) - 1)) / max(sum(n["W"] for n in by_col[c]), 1e-12) for c in cols)
    k = min(k, height / tot)
    for ci, c in enumerate(cols):
        x = (width - node_w) * ci / max(ncol - 1, 1)
        y = 0.0
        for n in by_col[c]:
            nd = nodes[n["id"]]
            nd.update(x=x, y=y, h=max(n["W"] * k, min_h))
            y += nd["h"] + gap
    out_y = {i: nodes[i]["y"] for i in nodes}
    in_y = dict(out_y)
    links = []
    for ln in fl["links"]:
        s, t = nodes[ln["s"]], nodes[ln["t"]]
        th = max(ln["W"] * k, min_h if ln["W"] > 0 else 0)
        links.append(dict(ln, x0=s["x"] + node_w, x1=t["x"], y0=out_y[s["id"]], y1=in_y[t["id"]], th=th))
        out_y[s["id"]] += th
        in_y[t["id"]] += th
    return list(nodes.values()), links


def fmt_w(w):
    a = abs(w)
    if a >= 1e6:
        return "%.3g MW" % (w / 1e6)
    if a >= 1e3:
        return "%.3g kW" % (w / 1e3)
    return "%.3g W" % w


def render_png(fl, path, dpi=200):
    """Matplotlib PNG of the flow (white background, for slides)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.path import Path
        from matplotlib.patches import PathPatch, Rectangle
    except ImportError as exc:
        raise RuntimeError("Sankey PNG export needs matplotlib (pip install matplotlib)") from exc
    W, H, nw = 1000.0, 420.0, 14.0
    nodes, links = layout(fl, W, H, nw)
    fig = Figure(figsize=(15, 6.2))
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0.01, 0.04, 0.72, 0.84])
    ax.set_xlim(-10, W + 10); ax.set_ylim(H + 30, -10); ax.axis("off")
    src = fl["source_W"]
    for ln in links:
        c = COLOUR.get(ln["kind"], COLOUR["trunk"])
        xm = (ln["x0"] + ln["x1"]) / 2
        verts = [(ln["x0"], ln["y0"]), (xm, ln["y0"]), (xm, ln["y1"]), (ln["x1"], ln["y1"]),
                 (ln["x1"], ln["y1"] + ln["th"]), (xm, ln["y1"] + ln["th"]), (xm, ln["y0"] + ln["th"]), (ln["x0"], ln["y0"] + ln["th"]),
                 (ln["x0"], ln["y0"])]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=c, edgecolor="none", alpha=0.45))
    for n in nodes:
        c = COLOUR.get(n["kind"], COLOUR["trunk"])
        ax.add_patch(Rectangle((n["x"], n["y"]), nw, n["h"], facecolor=c, edgecolor="none"))
        tx = n["x"] + nw + 6                                     # labels sit to the right of their node
        txt = "%s\n%s  (%.3g %%)" % (n["label"], fmt_w(n["W"]), 100 * n["W"] / src)
        ax.text(tx, n["y"] + n["h"] / 2, txt, va="center", ha="left", fontsize=9, color="#222222",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.5))
    split = [n for n in nodes if n["kind"] in ("inband", "below", "above")]
    if split and fl["rectenna_W"] < 0.2 * src:                   # the rectenna split is too thin to read: magnify it
        ax2 = fig.add_axes([0.86, 0.12, 0.035, 0.62])
        y = 0.0
        for n in sorted(split, key=lambda n: ("inband", "below", "above").index(n["kind"])):
            f = n["W"] / fl["rectenna_W"]
            ax2.bar(0, f, bottom=y, width=1, color=COLOUR[n["kind"]])
            ax2.text(0.75, y + f / 2, "%s\n%s (%.3g %%)" % (n["label"], fmt_w(n["W"]), 100 * f), va="center", fontsize=8)
            y += f
        ax2.set_xlim(-0.5, 0.5); ax2.set_ylim(0, 1); ax2.axis("off")
        ax2.set_title("On the rectenna,\nmagnified", fontsize=9, loc="left")
    ax.set_title("Power flow · %s · %s" % (fl.get("antenna") or "", fl["label"]), fontsize=12, loc="left")
    fig.text(0.01, 0.01, "End to end: %.3g %% of the source power reaches the rectenna%s." % (
        fl["end_to_end_pct"], "" if fl.get("inband_W") is None else ", %s of it in band" % fmt_w(fl["inband_W"])),
        fontsize=9, color="#444444")
    if fl.get("footnote"):                                       # optional extra line (callers that add context)
        fig.text(0.01, -0.03, fl["footnote"], fontsize=9, color="#444444")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    fig.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
    return path


def export_png(folder, i):
    """Write <folder>/plots/sankey_case<i>_<hash>.png (the GUI's plot-file naming) and return its name. The hash is of
    the design file's version (modification time, size) and the case, so an unchanged design reuses its PNG without
    computing the flow again."""
    stat = os.stat(os.path.join(folder, "design.json"))
    digest = hashlib.sha256(("%d %d %d" % (stat.st_mtime_ns, stat.st_size, i)).encode()).hexdigest()[:10]
    name = "sankey_case%d_%s.png" % (i, digest)
    path = os.path.join(folder, "plots", name)
    if not os.path.exists(path):
        tmp = path[:-4] + "_tmp.png"
        render_png(flows(folder, i), tmp)
        os.replace(tmp, path)
    return dict(name=name, path="plots/" + name, bytes=os.path.getsize(path))


def main(argv=None):
    p = argparse.ArgumentParser(prog="beamdesign sankey", description="Power-flow (Sankey) PNG of a saved design's operating cases")
    p.add_argument("folder", help="design folder (holds design.json)")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--case", type=int, default=0, help="operating case index (default 0)")
    g.add_argument("--all", action="store_true", help="every operating case")
    p.add_argument("--out", help="output folder (default <folder>/plots)")
    p.add_argument("--json", action="store_true", help="also write the flow numbers as JSON beside each PNG")
    a = p.parse_args(argv)
    n = len(design_json(a.folder).get("operating") or [])
    out = a.out or os.path.join(a.folder, "plots")
    for i in (range(n) if a.all else [a.case]):
        fl = flows(a.folder, i)
        base = os.path.join(out, "sankey_case%d" % i)
        render_png(fl, base + ".png")
        if a.json:
            with open(base + ".json", "w", encoding="utf-8") as fh:
                json.dump(fl, fh, indent=1)
        print("%s  %s: %s source, %s on the rectenna (%.3g %%)%s" % (
            base + ".png", fl["label"], fmt_w(fl["source_W"]), fmt_w(fl["rectenna_W"]), fl["end_to_end_pct"],
            "" if fl["inband_W"] is None else ", %s in band" % fmt_w(fl["inband_W"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
