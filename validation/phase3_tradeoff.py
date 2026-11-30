"""Phase 3 trade-off: least source power vs primary diameter, over 55-75 kft (2 km offset, 1300 m site, wing-panel
rectenna, level), requirement: >= coverage target of panel area inside the density band at EVERY altitude.

Grid: dish diameter x antenna type x focus strategy (fixed, or the subreflector moved per altitude); each point is
the design tool's own horn search and minimum-power sizing at that diameter (GO aperture field + Fresnel).

    python -m validation.phase3_tradeoff run <out root> [workers]      # design runs (skips points already done)
    python -m validation.phase3_tradeoff report <out root> <figure folder>
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor, as_completed

P3_BASE = "designs/req_oct8/p3_panels_1300m_25-35/offset_gregorian/design.json"
DIAMETERS = (25.0, 27.5, 30.0, 32.5, 35.0, 37.5, 40.0, 45.0)
ANTENNAS = ("offset_gregorian", "offset_cassegrain", "cassegrain")
BAND = (25.0, 40.0)
TARGET = 80.0
NAMES = {"offset_gregorian": "Offset Gregorian", "offset_cassegrain": "Offset Cassegrain", "cassegrain": "Cassegrain"}


def horn_str(c):
    """'cone, taper, S' from a design choice (axisymmetric Cassegrain choices start with the sizing variant)"""
    if c and isinstance(c[0], str):
        return "%g°, %g dB, %g (%s)" % (c[2], c[3], c[4], c[0])
    return "%g°, %g dB, %g" % tuple(c[:3])


def tag(ant, fixed, D):
    return "%s_%s_%gm" % (ant, "fixed" if fixed else "refocus", D)


def one(args):
    root, ant, fixed, D = args
    from reflector_design.beamdesign import Spec, design, write
    out = os.path.join(root, tag(ant, fixed, D))
    if os.path.exists(os.path.join(out, "design.json")):
        return out, "done before"
    base = json.load(open(P3_BASE, encoding="utf-8"))["spec"]
    sd = {k: v for k, v in base.items() if k in Spec.__dataclass_fields__}
    sd.update(antenna=ant, dish_diameter_m=D, dish_candidates_m=None, fixed_focus=fixed, s_lo=BAND[0], s_hi=BAND[1],
              coverage_target_pct=TARGET, site_altitude_m=1300.0, horn_theta0_deg=None, workers=1)
    try:
        d = design(Spec(**sd).validate(), verbose=False)
    except Exception as e:                                   # e.g. no geometry fits: record and move on
        os.makedirs(out, exist_ok=True)
        json.dump(dict(error=repr(e)), open(os.path.join(out, "error.json"), "w"))
        return out, "error %r" % e
    write(d, out)
    return out, "%.1f kW" % (d["performance"]["required_source_W"] / 1e3)


def run(root, workers):
    jobs = [(root, a, f, D) for a in ANTENNAS for f in (True, False) for D in DIAMETERS]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(one, j) for j in jobs]
        for k, fu in enumerate(as_completed(futs)):
            out, msg = fu.result()
            print("[%d/%d] %s: %s" % (k + 1, len(jobs), os.path.basename(out), msg), flush=True)


def collect(root):
    rows = []
    for a in ANTENNAS:
        for f in (True, False):
            for D in DIAMETERS:
                p = os.path.join(root, tag(a, f, D), "design.json")
                if not os.path.exists(p):
                    continue
                d = json.load(open(p, encoding="utf-8"))
                perf = d["performance"]
                ops = sorted(d["operating"], key=lambda r: r["altitude_m"])
                rows.append(dict(antenna=a, fixed=f, D=D, P_kW=perf["required_source_W"] / 1e3, meets=perf["meets_target"],
                                 worst_inband=perf["worst_inband_pct"], horn=horn_str(d["choice"]),
                                 eff=perf["aperture_efficiency_pct"],
                                 per_alt_kW=[round(r["source_W"] / 1e3, 1) for r in ops],
                                 rf_W=[round(r["rectenna_W"]) for r in ops],
                                 s_max=max(r["s_max"] for r in ops)))
    return rows


def report(root, out):
    from reflector_design.validation.presentation_results import _fig, _save
    from reflector_design.beamdesign.plot_export import PALETTE
    rows = collect(root)
    ok = [r for r in rows if r["meets"]]
    # Pareto front over (D, P): no other meeting design is both smaller-or-equal and lower-or-equal power
    front = sorted([r for r in ok if not any(o is not r and o["D"] <= r["D"] and o["P_kW"] <= r["P_kW"] and
                                             (o["D"] < r["D"] or o["P_kW"] < r["P_kW"]) for o in ok)], key=lambda r: r["D"])
    os.makedirs(out, exist_ok=True)
    fig, ax, ctx = _fig(wide=False, size=(9.0, 6.2))
    styles = {"offset_gregorian": 1, "offset_cassegrain": 2, "cassegrain": 4}
    for a in ANTENNAS:
        for f in (True, False):
            rr = sorted([r for r in rows if r["antenna"] == a and r["fixed"] == f], key=lambda r: r["D"])
            if not rr:
                continue
            col = PALETTE[styles[a]]
            ax.plot([r["D"] for r in rr], [r["P_kW"] for r in rr], ("-" if not f else "--"), color=col, lw=1.8,
                    label="%s, %s" % (NAMES[a], "fixed focus" if f else "sub refocused"))
            ax.plot([r["D"] for r in rr if r["meets"]], [r["P_kW"] for r in rr if r["meets"]], "o", color=col, ms=6)
            ax.plot([r["D"] for r in rr if not r["meets"]], [r["P_kW"] for r in rr if not r["meets"]], "x", color=col, ms=8)
    ax.plot([r["D"] for r in front], [r["P_kW"] for r in front], "-", color="k", lw=3, alpha=0.25, zorder=0,
            label="Best achievable (Pareto front)")
    ax.set_xlabel("Primary diameter D (m)")
    ax.set_ylabel("Source power needed (kW)")
    ax.set_title("Phase 3, 55–75 kft, 2 km offset: least source power for ≥ %.0f %% of panel area at %g–%g W/m²\n"
                 "at every altitude (o meets the target, x does not reach it at any power)" % (TARGET, BAND[0], BAND[1]),
                 fontsize=10, loc="left")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="upper right")
    _save(fig, os.path.join(out, "power_vs_diameter.png"))
    ctx.__exit__(None, None, None)
    L = ["# Phase 3 trade-off: source power vs primary diameter", "",
         "Requirement: at least %.0f %% of the wing-panel area at %g–%g W/m² at every altitude, 55–75 kft, 2 km horizontal "
         "offset, transmitter site 1300 m. Each point is the least source power found by the design tool's horn search at "
         "that diameter (GO aperture field + Fresnel near-field integral). Refocused designs move the subreflector per "
         "altitude." % (TARGET, BAND[0], BAND[1]), "",
         "## Pareto front (no other design is both smaller and lower-power)", "",
         "| D (m) | Antenna | Focus | Source power (kW) | Horn (cone, taper, S) | Aperture eff. | Peak density (W/m²) |",
         "|---|---|---|---|---|---|---|"]
    for r in front:
        L.append("| %g | %s | %s | **%.1f** | %s | %.0f %% | %.1f |" % (
            r["D"], NAMES[r["antenna"]], "fixed" if r["fixed"] else "refocused", r["P_kW"], r["horn"], r["eff"], r["s_max"]))
    L += ["", "## All runs", "",
          "| D (m) | Antenna | Focus | Meets target | Source power (kW) | Per altitude 55/60/65/70/75 kft (kW) | Worst in band | Horn |",
          "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["antenna"], not r["fixed"], r["D"])):
        L.append("| %g | %s | %s | %s | %.1f | %s | %.0f %% | %s |" % (
            r["D"], NAMES[r["antenna"]], "fixed" if r["fixed"] else "refocused", "yes" if r["meets"] else "no",
            r["P_kW"], " / ".join("%.0f" % v for v in r["per_alt_kW"]), r["worst_inband"], r["horn"]))
    errs = [n for n in sorted(os.listdir(root)) if os.path.exists(os.path.join(root, n, "error.json"))]
    if errs:
        L += ["", "No geometry found for: " + ", ".join(errs)]
    open(os.path.join(out, "tradeoff.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(dict(rows=rows, front=front), open(os.path.join(out, "tradeoff.json"), "w"), indent=1)
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        run(a[1], int(a[2]) if len(a) > 2 else 8)
    else:
        report(a[1], a[2])
