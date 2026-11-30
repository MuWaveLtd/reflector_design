"""Margins of a saved design: how far each operating case is from losing the coverage target.

The design search reports one knife-edge number per case: the least source power that puts the target share of the
rectenna in band, with nothing to spare. This module answers the engineer's next questions for every case, on the
design's own beam model (tolerance.Design: the saved geometry re-built, densities scaled as the designer scores them):

  least power       search.least_power_w: the knife-edge power (no error of any kind)
  level hold        tolerance.common_power: the least power at which >= the target share stays in band for any common
                    level error within +-delta_db (power, horn gain, atmosphere, range, model level)
  robust power      robust.score p_min_tol_w: the same, but ONE fixed set of cells must stay in band (stricter; the
                    designer's robust operating power, Spec.settings_objective "robust");
                    margin_dB = band width - spread of the narrowest window holding the target share
  pointing          tolerance.pointing_metric: the least power that holds the target for any pointing error up to
                    each mdeg (n_dir directions, beam frame) AND any common level error within +-delta_db
  sub position      the same, for the sub (focus setting) off by +-mm along each of the adapter's focus axes on top of
                    its setting (and the level error), per axis and for every axis at once
  coverage curve    in-band share against source power, from 1 dB below the least power to 3 dB above it
  at the row power  the in-band share at the saved operating power x 10^(+-delta/10)

Settings: "saved" scores each case at its saved focus setting (the operating table's); "robust" first searches each
case's robust setting (tolerance.operating_settings, the TS2 search: a dense scan from the box centre and from the
least-power optimum, the better kept; tens of seconds per case on the 35 m designs).

    python -m beamdesign.margins <design folder> [--delta 0.25] [--mdeg 2.5 5] [--sub-mm 1 3] [--settings saved]
    python -m beamdesign margins <design folder> ...                     (the same, from the main command line)
writes <design folder>/margins.json and prints a table.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

from . import tolerance
from . import robust
from . import search

DEFAULT_MDEG = (2.5, 5.0)
DEFAULT_SUB_MM = (1.0, 3.0)
SETTINGS_MODES = ("saved", "robust")
CURVE_DB = tuple(round(-1.0 + 0.05 * i, 2) for i in range(81))      # source power relative to the least power (dB)
FILE = "margins.json"
# the description of what the numbers mean, stored in margins.json
METHOD = ("The design search reports one knife-edge number per case: the least source power that puts the "
          "target share of the rectenna in band, with nothing to spare. This module answers the engineer's next "
          "questions for every case, on the design's own beam model (tolerance.Design: the saved geometry re-"
          "built, densities scaled as the designer scores them):")
LIMITS = dict(mdeg=(0.0, 100.0), sub_mm=(0.0, 50.0), delta_db=(0.0, 3.0), n_dir=(4, 16), n_list=6)


def _kw(v):
    """W -> kW rounded for JSON (inf / nan -> None: the target cannot be held)."""
    return round(v / 1e3, 7) if v is not None and math.isfinite(v) else None


def check_inputs(delta_db, mdeg, sub_mm, n_dir, settings):
    """Validate the analysis inputs (the GUI and CLI share the limits). Raises ValueError."""
    num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)
    if not num(delta_db) or not LIMITS["delta_db"][0] <= delta_db <= LIMITS["delta_db"][1]:
        raise ValueError("delta_db must be 0-3 dB")
    for name, vals in (("mdeg", mdeg), ("sub_mm", sub_mm)):
        lo, hi = LIMITS[name]
        if len(vals) > LIMITS["n_list"] or any(not num(x) or not lo < x <= hi for x in vals):
            raise ValueError("%s: up to %d values in (%g, %g]" % (name, LIMITS["n_list"], lo, hi))
    if not isinstance(n_dir, int) or not LIMITS["n_dir"][0] <= n_dir <= LIMITS["n_dir"][1]:
        raise ValueError("n_dir must be an integer 4-16")
    if settings not in SETTINGS_MODES:
        raise ValueError("settings must be one of %s" % (SETTINGS_MODES,))


def saved_setting(design, row):
    """Setting (m) of a saved operating row. Adapters without declared search axes (offset dish, fan beam) still take
    a one-number setting (the horn / feed slide): read it from the row by the adapter's own settings key."""
    if design.ad.axes:
        return design.setting(row)
    keys = list(design.ad.to_settings((0.0,)))
    return tuple(row[k] / 1e3 for k in keys)


def sub_margin(design, case, s, v0, sub_mm, delta_db):
    """Least source power (W) holding the target with the sub off by +-m along each focus axis (and +-delta_db level
    error): {axis name: {m: W}} plus "all": every axis at +-m together (the worst set). Settings are in m."""
    frac, lo, hi, line, k = design.frac, design.lo, design.hi, design.line, tolerance._nominal(design)
    out, every = {}, {m: [v0] for m in sub_mm}
    for i, ax in enumerate(design.ad.axes):
        out[ax[0]] = {}
        for m in sorted(sub_mm):
            vs = [v0]
            for sg in (1, -1):
                s2 = tuple(x + (sg * m / 1e3 if j == i else 0.0) for j, x in enumerate(s))
                f = design.field(s2, case)
                if f is None:                       # the moved sub is infeasible (hits the horn / blocks the beam)
                    vs = None
                    break
                vs.append(design.densities(f, case) * k)
            if vs is None:
                out[ax[0]][m] = math.inf
                every[m] = None
                continue
            out[ax[0]][m] = tolerance.common_power(vs, frac, lo, hi, delta_db) * line
            if every[m] is not None:
                every[m] += vs[1:]
    out["all"] = {m: (math.inf if vs is None else tolerance.common_power(vs, frac, lo, hi, delta_db) * line)
                  for m, vs in every.items()}
    return out


def analyse(folder, delta_db=0.25, mdeg=DEFAULT_MDEG, sub_mm=DEFAULT_SUB_MM, n_dir=8, settings="saved",
            cap_source_w=None, log=None):
    """Margins of every operating case of the design in `folder` (see the module docstring). Returns a JSON-ready
    dict (powers in kW, None where the target cannot be held); does not write anything (write() does)."""
    mdeg, sub_mm = tuple(float(x) for x in mdeg), tuple(float(x) for x in sub_mm)
    check_inputs(delta_db, mdeg, sub_mm, n_dir, settings)
    say = log or (lambda m: None)
    t0 = time.time()
    design = tolerance.Design(folder)
    sp = design.spec
    cap = cap_source_w or (sp.power_w if sp.power_w < 1e8 else tolerance.CAP_SOURCE_W)
    frac, lo, hi, line, k = design.frac, design.lo, design.hi, design.line, tolerance._nominal(design)
    if settings == "robust":
        say("searching the robust focus setting of %d case(s) (dense scans; can take minutes)..." % len(design.cases))
        S = tolerance.operating_settings(design, objective="robust", p_cap_source_w=cap, delta_db=delta_db)
    else:
        S = [saved_setting(design, r) for r in design.rows]
    say("pointing: %s mdeg in %d directions..." % (", ".join("%g" % m for m in mdeg), n_dir))
    pm = (tolerance.pointing_metric(design, design.cases, S, mdeg, n_dir, delta_db, cap) if mdeg
          else dict(cases=[dict(p_point_kW={}) for _ in design.cases]))
    cases = []
    for ci, (case, s, row, pc) in enumerate(zip(design.cases, S, design.rows, pm["cases"])):
        say("case %d/%d: %s" % (ci + 1, len(design.cases), case.label))
        f0 = design.field(s, case)
        v0 = design.densities(f0, case) * k
        lp = search.least_power_w(v0, frac, lo, hi)
        sc = robust.score(v0, lo, hi, frac, delta_db)
        p_ref = lp if math.isfinite(lp) else sc["p_centre_w"]
        curve = None
        if math.isfinite(p_ref):
            P = p_ref * 10 ** (np.asarray(CURVE_DB) / 10)
            curve = dict(source_kW=[round(p * line / 1e3, 7) for p in P],
                         inband_pct=[round(100 * design.coverage(v0, p), 2) for p in P])
        p_row = row["source_W"] / line
        g = 10 ** (delta_db / 10)
        sub = sub_margin(design, case, s, v0, sub_mm, delta_db) if (sub_mm and design.ad.axes) else {}
        cases.append(dict(
            label=case.label, range_m=round(case.R, 1), slant_deg=round(math.degrees(case.psi), 2),
            heading_deg=round(math.degrees(case.phi), 1),
            setting_mm={ax[0]: round(1e3 * x, 2) for ax, x in zip(design.ad.axes, s)},
            saved_setting_mm={ax[0]: row.get(ax[1]) for ax in design.ad.axes},
            row_source_kW=_kw(row["source_W"]), row_inband_pct=row["inband_pct"],
            row_inband_minus_pct=round(100 * design.coverage(v0, p_row / g), 2),
            row_inband_plus_pct=round(100 * design.coverage(v0, p_row * g), 2),
            least_kW=_kw(lp * line), robust_kW=_kw(sc["p_min_tol_w"] * line),
            margin_dB=round(sc["margin_db"], 3) if math.isfinite(sc["margin_db"]) else None,
            robust_extra_pct=(round(100 * (sc["p_min_tol_w"] / lp - 1), 1)
                              if math.isfinite(sc["p_min_tol_w"]) and math.isfinite(lp) else None),
            level_hold_kW=_kw(tolerance.common_power([v0], frac, lo, hi, delta_db) * line),
            pointing_kW={"%g" % m: _kw(pc["p_point_kW"][m] * 1e3) for m in mdeg},
            pointing_worst_dir_deg=pc.get("worst_dir_deg"),
            sub_kW={ax: {"%g" % m: _kw(w) for m, w in d.items()} for ax, d in sub.items()},
            curve=curve))

    def worst_of(get):
        """The largest of get(case) over the cases; None if any case cannot hold the target (None)."""
        vals = [get(c) for c in cases]
        return None if any(v is None for v in vals) else max(vals)
    worst = lambda key: worst_of(lambda c: c[key]) if cases else None
    summary = dict(least_kW=worst("least_kW"), level_hold_kW=worst("level_hold_kW"), robust_kW=worst("robust_kW"),
                   margin_dB=min((c["margin_dB"] for c in cases if c["margin_dB"] is not None), default=None),
                   pointing_kW={"%g" % m: worst_of(lambda c, m=m: c["pointing_kW"]["%g" % m]) for m in mdeg},
                   sub_kW={"%g" % m: worst_of(lambda c, m=m: c["sub_kW"].get("all", {}).get("%g" % m))
                           for m in sub_mm} if design.ad.axes else {})
    return dict(design=os.path.basename(os.path.normpath(folder)), antenna=sp.antenna, settings=settings,
                delta_db=delta_db, mdeg=list(mdeg), sub_mm=list(sub_mm) if design.ad.axes else [], n_dir=n_dir,
                axes=[ax[0] for ax in design.ad.axes], cap_source_kW=_kw(cap), band_W_m2=[lo, hi],
                target_pct=sp.coverage_target_pct, line_loss_db=sp.line_loss_db, summary=summary, cases=cases,
                created=time.strftime("%Y-%m-%d %H:%M:%S"), elapsed_s=round(time.time() - t0, 1),
                method=METHOD)


def write(res, folder):
    """Write margins.json into the design folder (atomically) and return its path."""
    path = os.path.join(folder, FILE)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)
    return path


def load(folder):
    """margins.json of a design folder, or None."""
    path = os.path.join(folder, FILE)
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def table(res):
    """Plain-text table of an analysis (the CLI's output). Powers in kW, or in W for designs under 10 kW."""
    small = (res["cap_source_kW"] or 0) < 10
    unit, sc = ("W", 1e3) if small else ("kW", 1.0)
    f = lambda v, w=8, d=1: ("%*.*f" % (w, d, v * sc)) if v is not None else "%*s" % (w, "--")
    head = "%-34s %8s %8s %8s %7s" % ("case", "least", "hold+-", "robust", "margin")
    head += "".join(" %8s" % ("%gmdeg" % m) for m in res["mdeg"])
    head += "".join(" %8s" % ("sub%gmm" % m) for m in res["sub_mm"])
    lines = ["Margins: source power (%s) that holds the %g%% target; +-%g dB level error; settings: %s; cap %g kW"
             % (unit, res["target_pct"], res["delta_db"], res["settings"], res["cap_source_kW"]),
             "  least = no error; hold+- = any +-%g dB level error; robust = one fixed set of cells (robust.score); "
             "mdeg / sub columns add pointing / sub-position error to the level error; -- = cannot hold" % res["delta_db"],
             head]
    for c in res["cases"]:
        s = "%-34s %s %s %s %s" % (c["label"][:34], f(c["least_kW"]), f(c["level_hold_kW"]), f(c["robust_kW"]),
                                   ("%7.2f" % c["margin_dB"]) if c["margin_dB"] is not None else "     --")
        s += "".join(" " + f(c["pointing_kW"]["%g" % m]) for m in res["mdeg"])
        s += "".join(" " + f(c["sub_kW"].get("all", {}).get("%g" % m)) for m in res["sub_mm"])
        lines.append(s)
    return "\n".join(lines)


def main(argv=None):
    p = argparse.ArgumentParser(prog="beamdesign margins", description="Robust power, pointing and sub-position "
                                "margins of a saved design (writes margins.json into the design folder)")
    p.add_argument("folder", help="design folder (holds design.json)")
    p.add_argument("--delta", type=float, default=0.25, help="common level error to absorb, +- dB (default 0.25)")
    p.add_argument("--mdeg", type=float, nargs="*", default=list(DEFAULT_MDEG),
                   help="pointing errors (millidegrees, default 2.5 5); none to skip")
    p.add_argument("--sub-mm", type=float, nargs="*", default=list(DEFAULT_SUB_MM),
                   help="sub position errors (mm, along each focus axis; default 1 3); none to skip")
    p.add_argument("--n-dir", type=int, default=8, help="pointing-error directions (default 8)")
    p.add_argument("--settings", choices=SETTINGS_MODES, default="saved",
                   help="saved: the operating table's focus settings; robust: search each case's robust setting first")
    p.add_argument("--cap-kw", type=float, help="source power cap (kW; default: the design's power limit, else 85)")
    a = p.parse_args(argv)
    if not os.path.isfile(os.path.join(a.folder, "design.json")):
        p.error("no design.json in %s" % a.folder)
    try:
        res = analyse(a.folder, a.delta, a.mdeg, a.sub_mm, a.n_dir, a.settings,
                      a.cap_kw * 1e3 if a.cap_kw else None, log=lambda m: print("[margins] " + m, flush=True))
    except ValueError as exc:
        p.error(str(exc))
    print(table(res))
    print("[margins] wrote %s (%.0f s)" % (write(res, a.folder), res["elapsed_s"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
