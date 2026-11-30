"""On-demand Matplotlib PNG export for GUI charts (optional matplotlib + mplhep dependencies)."""
import hashlib
import io
import json
import math
import os
import re

PURPLE = "#6a4c93"                         # MuWave primary series colour
PALETTE = (PURPLE, "#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7", "#333333")
MAX_VALUES = 200_000
MARKER_MAX_POINTS = 24     # line plot: markers are drawn only on series up to this length


def _dependencies():
    try:
        import matplotlib as mpl
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        import mplhep as hep
    except ImportError as exc:
        raise RuntimeError("Plot export needs matplotlib and mplhep; install with pip install '.[plots]'") from exc
    return mpl, FigureCanvasAgg, Figure, hep


def _number(value, label):
    if isinstance(value, bool):
        raise ValueError("%s must be a finite number" % label)
    try:
        value = float(value)
    except (TypeError, ValueError):
        raise ValueError("%s must be a finite number" % label)
    if not math.isfinite(value):
        raise ValueError("%s must be a finite number" % label)
    return value


def _text(value, label, limit=160):
    if not isinstance(value, str):
        raise ValueError("%s must be text" % label)
    return value.strip()[:limit]


def _series_color(index):
    return PALETTE[index % len(PALETTE)]


def _axis_label(label, unit):
    label = label or ""
    if unit and unit.lower() not in label.lower():
        return "%s (%s)" % (label, unit) if label else unit
    return label


MAX_SERIES = 12            # line plot: data series
MAX_BARS = 200             # bar plot: items
MAX_HEATMAP_AXIS = 1000    # heatmap: samples per axis
MAX_OUTLINES = 100         # heatmap: outline polygons, each of at most MAX_OUTLINE_POINTS points
MAX_OUTLINE_POINTS = 2000
MAX_VLINES = 20            # line plot: vertical markers
LONG_MAP_RATIO = 3.2       # heatmap: aspect above which the map is drawn wide and stretched
FIG_SIZE = (8.0, 5.2)      # inches
FIG_SIZE_LONG_MAP = (12.0, 4.8)
SCREEN_DPI = 150           # figure dpi while drawing
SAVE_DPI = 300             # PNG resolution


def _normalise_line(plot, out):
    """Validate a line plot into `out`; returns the number of data values."""
    rows = plot.get("series")
    if not isinstance(rows, list) or not rows or len(rows) > MAX_SERIES:
        raise ValueError("line plot needs 1-%d data series" % MAX_SERIES)
    out["series"] = []
    count = 0
    for index, row in enumerate(rows):
        if not isinstance(row, dict) or not isinstance(row.get("pts"), list):
            raise ValueError("each line series needs points")
        pts = []
        for point in row["pts"]:
            if not isinstance(point, (list, tuple)) or len(point) < 2:
                continue
            x, y = _number(point[0], "x value"), _number(point[1], "y value")
            pts.append([x, y])
        count += len(pts)
        out["series"].append({"name": _text(row.get("name", "Series %d" % (index + 1)), "series name"),
                              "pts": pts, "color": _series_color(index),
                              "dash": "--" if row.get("dash") else "-", "area": bool(row.get("area")),
                              "marker": bool(row.get("marker", True))})
    x, y = plot.get("x") or {}, plot.get("y") or {}
    if not isinstance(x, dict) or not isinstance(y, dict):
        raise ValueError("axes must be objects")
    out["xscale"] = "linear"
    out["yscale"] = "log" if y.get("log") else "linear"
    for axis, obj, keys in (("x", x, ("min", "max")), ("y", y, ("min", "max", "cap"))):
        for key in keys:
            if obj.get(key) is not None:
                out[axis + "_" + key] = _number(obj[key], axis + " axis " + key)
    out["vlines"] = [_number(v, "vertical marker") for v in plot.get("vlines", [])[:MAX_VLINES]]
    band = plot.get("band")
    if isinstance(band, dict) and band.get("lo") is not None and band.get("hi") is not None:
        out["band"] = (_number(band["lo"], "band lower limit"), _number(band["hi"], "band upper limit"))
    return count


def _normalise_bars(plot, out):
    """Validate a bar plot into `out`; returns the number of bars."""
    items = plot.get("items")
    if not isinstance(items, list) or not items or len(items) > MAX_BARS:
        raise ValueError("bar plot needs 1-%d items" % MAX_BARS)
    out["items"] = []
    for i, item in enumerate(items):
        if not isinstance(item, dict):
            continue
        value = item.get("value")
        marker = item.get("marker")
        out["items"].append({"label": _text(item.get("label", "Item %d" % (i + 1)), "bar label"),
                             "value": None if value is None else _number(value, "bar value"),
                             "marker": None if marker is None else _number(marker, "bar marker"),
                             "outline": bool(item.get("outline")), "color": _series_color(i)})
    return len(out["items"])


def _normalise_heatmap(plot, out):
    """Validate a heatmap into `out`; returns the number of cells."""
    xs, ys, matrix = plot.get("x"), plot.get("y"), plot.get("values")
    if not isinstance(xs, list) or not isinstance(ys, list) or not isinstance(matrix, list) or not xs or not ys:
        raise ValueError("heatmap needs x, y and values arrays")
    if (len(xs) > MAX_HEATMAP_AXIS or len(ys) > MAX_HEATMAP_AXIS or len(matrix) != len(xs)
            or any(not isinstance(row, list) or len(row) != len(ys) for row in matrix)):
        raise ValueError("heatmap dimensions do not match")
    out["x"] = [_number(v, "heatmap x") for v in xs]
    out["y"] = [_number(v, "heatmap y") for v in ys]
    out["values"] = [[None if v is None else _number(v, "heatmap density") for v in row] for row in matrix]
    out["vmin"] = max(0.0, _number(plot.get("vmin", 0), "heatmap minimum"))
    out["vmax"] = _number(plot.get("vmax", 1), "heatmap maximum")
    finite = [v for row in out["values"] for v in row if v is not None]
    out["peak"] = _number(plot.get("peak", max(finite, default=1.0)), "heatmap peak")
    out["mode"] = "band" if plot.get("mode") == "band" else "continuous"
    if out["vmax"] <= out["vmin"]:
        out["vmax"] = out["vmin"] + 1.0
    band = plot.get("band")
    out["band"] = tuple(_number(v, "density-band limit") for v in band[:2]) if isinstance(band, list) and len(band) == 2 else None
    outlines = plot.get("outlines")
    if outlines is None and plot.get("outline") is not None:
        outlines = [plot["outline"]]
    if outlines is not None:
        if (not isinstance(outlines, list) or len(outlines) > MAX_OUTLINES
                or any(not isinstance(o, list) or len(o) > MAX_OUTLINE_POINTS for o in outlines)):
            raise ValueError("invalid heatmap outline")
        out["outlines"] = [[[_number(p[0], "outline x"), _number(p[1], "outline y")] for p in o
                            if isinstance(p, (list, tuple)) and len(p) == 2] for o in outlines]
    return len(xs) * len(ys)


def _normalise(plot):
    """Validated, size-limited copy of a JSON plot spec (raises ValueError on anything malformed)."""
    if not isinstance(plot, dict):
        raise ValueError("plot must be an object")
    kind = plot.get("kind")
    if kind not in ("line", "bars", "heatmap"):
        raise ValueError("plot kind must be line, bars or heatmap")
    out = {"kind": kind, "title": _text(plot.get("title", ""), "title"),
           "xlabel": _text(plot.get("xlabel", ""), "x-axis label"),
           "ylabel": _text(plot.get("ylabel", ""), "y-axis label")}
    count = {"line": _normalise_line, "bars": _normalise_bars, "heatmap": _normalise_heatmap}[kind](plot, out)
    if count > MAX_VALUES:
        raise ValueError("plot contains too many data values")
    return out


def _draw_axes(ax, plot):
    ax.set_xlabel(_axis_label(plot.get("xlabel"), ""), fontsize=10, loc="center", labelpad=8)
    ax.set_ylabel(_axis_label(plot.get("ylabel"), ""), fontsize=10, loc="center", labelpad=8)
    if plot.get("title"):
        ax.set_title(plot["title"], fontsize=10, pad=10)
    ax.tick_params(axis="both", labelsize=10)
    ax.grid(True, alpha=0.25)


def _draw_lines(ax, plot):
    for row in plot["series"]:
        pts = sorted(row["pts"], key=lambda p: p[0])
        if not pts:
            continue
        xs, ys = zip(*pts)
        ax.plot(xs, ys, label=row["name"], color=row["color"], linestyle=row["dash"], linewidth=2.1,
                marker="o" if row["marker"] and len(pts) <= MARKER_MAX_POINTS else None, markersize=4)
        if row["area"]:
            ax.fill_between(xs, ys, 0, color=row["color"], alpha=0.12)
    if plot.get("yscale") == "log":
        ax.set_yscale("log")
    for axis in ("x", "y"):
        for edge in ("min", "max"):
            value = plot.get(axis + "_" + edge)
            if value is not None:
                side = {"x": {"min": "left", "max": "right"},
                        "y": {"min": "bottom", "max": "top"}}[axis][edge]
                getattr(ax, "set_%slim" % axis)(**{side: value})
    cap = plot.get("y_cap")
    if cap is not None:
        ax.set_ylim(top=cap)
    if plot.get("band"):
        lo, hi = plot["band"]
        ax.axhspan(lo, hi, color="#009E73", alpha=0.12, zorder=0)
    for x in plot.get("vlines", []):
        ax.axvline(x, color="#666666", linestyle=":", linewidth=1.1)
    handles, _ = ax.get_legend_handles_labels()
    if handles:
        ax.legend(loc="best", frameon=True, framealpha=0.92, fontsize=10)


def _draw_bars(ax, plot):
    items = plot["items"]
    labels = [item["label"] for item in items]
    vals = [item["value"] if item["value"] is not None else 0.0 for item in items]
    for i, (item, value) in enumerate(zip(items, vals)):
        ax.barh(i, value, color=item["color"], alpha=0.9 if not item["outline"] else 0.0,
                edgecolor=item["color"], linewidth=1.6 if item["outline"] else 0.4)
        if item["marker"] is not None:
            ax.plot([item["marker"], item["marker"]], [i - 0.38, i + 0.38], color="#202020", linewidth=1.6)
        ax.annotate("%.4g" % value, (value, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=10)
    ax.set_yticks(list(range(len(items))), labels)
    ax.invert_yaxis()


def _draw_heatmap(fig, ax, plot, long_map):
    import numpy as np
    import matplotlib.patheffects as path_effects
    values = np.ma.masked_invalid(np.asarray([[np.nan if v is None else v for v in row] for row in plot["values"]], dtype=float).T)
    banded = plot["mode"] == "band" and plot.get("band")
    if banded:
        from matplotlib.colors import BoundaryNorm, ListedColormap
        lo, hi = plot["band"]
        classes = np.ma.where(values < lo, 0, np.ma.where(values > hi, 2, 1))
        cmap = ListedColormap(("#9ec5f4", "#3fb83f", "#d03b3b"))
        norm = BoundaryNorm((-0.5, 0.5, 1.5, 2.5), cmap.N)
        mesh = ax.pcolormesh(plot["x"], plot["y"], classes, shading="auto", cmap=cmap, norm=norm)
    else:
        mesh = ax.pcolormesh(plot["x"], plot["y"], values, shading="auto", cmap="inferno",
                             vmin=plot["vmin"], vmax=plot["vmax"])
    colorbar = fig.colorbar(mesh, ax=ax, pad=0.03)
    colorbar.set_label(_axis_label("Power density", "W/m²") if plot["mode"] != "band" else "Density band", fontsize=10)
    colorbar.ax.tick_params(labelsize=10)
    if banded:
        colorbar.set_ticks((0, 1, 2))
        colorbar.set_ticklabels(("< %.3g" % lo, "%.3g–%.3g" % (lo, hi), "> %.3g" % hi))
    data_min, data_max = float(values.min()), float(values.max())
    for db, linestyle in ((3, "-"), (10, "--")):                  # -3 dB and -10 dB contours of the peak
        level = plot["peak"] * 10 ** (-db / 10)
        if data_min < level < data_max:
            contour = ax.contour(plot["x"], plot["y"], values, levels=[level], colors="white",
                                 linewidths=1.1, linestyles=[linestyle])
            for label in ax.clabel(contour, fmt={level: "−%d dB" % db}, inline=True, fontsize=10):
                label.set_path_effects([path_effects.withStroke(linewidth=2, foreground="#222222")])
    for outline in plot.get("outlines") or []:
        if outline:
            ax.plot([p[0] for p in outline + outline[:1]], [p[1] for p in outline + outline[:1]],
                    color="white", linewidth=1.3, linestyle="--")
    if long_map:
        ax.set_aspect("auto")
        ax.text(0.995, 0.02, "not to scale: short axis stretched", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=10, color="white")
    else:
        ax.set_aspect("equal", adjustable="box")


def _figure(plot):
    """Matplotlib Figure of a normalised plot."""
    mpl, Canvas, Figure, hep = _dependencies()
    rc = {"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
          "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
          "figure.facecolor": "white", "axes.facecolor": "white",
          "axes.prop_cycle": mpl.cycler(color=PALETTE)}
    with mpl.rc_context(rc):
        hep.style.use("CMS")
        long_map = False
        if plot["kind"] == "heatmap":
            ex, ey = plot["x"][-1] - plot["x"][0], plot["y"][-1] - plot["y"][0]
            long_map = max(ex, ey) > LONG_MAP_RATIO * max(min(ex, ey), 1e-9)
        fig = Figure(figsize=FIG_SIZE_LONG_MAP if long_map else FIG_SIZE, dpi=SCREEN_DPI, facecolor="white",
                     constrained_layout=True)
        Canvas(fig)
        ax = fig.subplots()
        if plot["kind"] == "line":
            _draw_lines(ax, plot)
        elif plot["kind"] == "bars":
            _draw_bars(ax, plot)
        else:
            _draw_heatmap(fig, ax, plot, long_map)
        _draw_axes(ax, plot)
        if plot["kind"] == "heatmap":
            ax.grid(False)
        return fig


def export_plot(folder, plot):
    """Render one JSON plot spec as a PNG (SAVE_DPI) under <design folder>/plots/ and return its file metadata."""
    data = _normalise(plot)
    compact = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    digest = hashlib.sha256(compact).hexdigest()[:10]
    slug = re.sub(r"[^a-z0-9]+", "_", data["title"].lower()).strip("_")[:48] or data["kind"]
    name = "%s_%s.png" % (slug, digest)
    out_dir = os.path.join(folder, "plots")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, name)
    if os.path.isfile(path) and os.path.getsize(path) > 0:        # the name carries the content hash: already rendered
        return {"name": name, "bytes": os.path.getsize(path), "path": "plots/%s" % name}
    fig = _figure(data)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=SAVE_DPI, bbox_inches="tight", facecolor="white")
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(buf.getvalue())
    os.replace(tmp, path)
    return {"name": name, "bytes": os.path.getsize(path), "path": "plots/%s" % name}


def list_files(folder):
    out_dir = os.path.join(folder, "plots")
    if not os.path.isdir(out_dir):
        return []
    return [dict(name=name, bytes=os.path.getsize(os.path.join(out_dir, name))) for name in sorted(os.listdir(out_dir))
            if re.fullmatch(r"[a-z0-9_]+_[a-f0-9]{10}\.png", name) and os.path.isfile(os.path.join(out_dir, name))]
