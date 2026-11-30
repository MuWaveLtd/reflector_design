"""Phase 3 hand-off: incident power density on a grid, one CSV per altitude, for the rectenna conversion team.

The density is computed for VERTICAL propagation over the true slant distance R = sqrt(offset^2 + (altitude - site)^2):
the beam-normal plane at range R, which is what the design tool computes before it applies the slant (the tool then
multiplies by cos(slant angle) and projects the panels; the receiving team does that step). Same model as the design:
GO aperture field of the fixed-focus antenna + Fresnel near-field integral, all antenna losses and the feed-line loss,
at the source power the design uses at that altitude (density is linear in source power).

CSV layout (the agreed format, extended; every metadata line is KEY, value, unit):
    #METADATA
    HAPS ALTITUDE, <value>, m above mean sea level
    TRANSMITTER ALTITUDE, <value>, m above mean sea level
    HORIZONTAL OFFSET, <value>, m
    PROPAGATION DISTANCE, <value>, m (slant range transmitter to rectenna centre)
    SLANT ANGLE, <value>, deg from vertical
    GRID X SIZE, <value>, cells
    GRID Y SIZE, <value>, cells
    RECTENNA CENTRE COLUMN, <value>, index (x) 1-based
    RECTENNA CENTRE ROW, <value>, index (y) 1-based
    CELL AREA, <value>, m^2
    TRANSMITTER POWER, <value>, W
    DISH TYPE, <text>, text
    PRIMARY DIAMETER, <value>, m
    POWER DATA UNITS, W/m^2, incident power density normal to the beam
    #POWER DATA
    one line per row (y), one value per column (x), W/m^2 at the cell centre (3 decimals, comma without space)

Grid extent ("auto", the default): one square grid for every altitude, half-width = the largest -3 dB beam radius over
the altitudes + the wing half-span, rounded up to a metre, so that a pointing error that moves the aim point anywhere
out to the -3 dB contour still has the whole wing inside the data.

    python -m validation.phase3_csv_export <design folder> <out folder> [half width m | auto] [cell m (0.1)]
"""
import json, math, os, subprocess, sys
import numpy as np
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign import designer

DISH_NAMES = {"offset_gregorian": "Offset Gregorian", "offset_cassegrain": "Offset Cassegrain", "cassegrain": "Cassegrain",
              "offset": "Offset paraboloid"}


def main():
    a = sys.argv[1:]
    folder, out = a[0], a[1]
    half_arg = a[2] if len(a) > 2 else "auto"
    cell = float(a[3]) if len(a) > 3 else 0.1
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    lossf = 10 ** (-d["loss_budget"]["total_db"] / 10)            # antenna losses (the feed line is in horn_W)
    rows_sorted = sorted(d["operating"], key=lambda r: r["altitude_m"])
    overhead = all(r["ground_offset_m"] == 0 for r in rows_sorted)   # range-only files: no altitude, offset or slant
    fields = {id(r): geo.aperture_field((r.get("sub_dx_mm", 0.0) / 1e3, 0.0, r.get("sub_dz_mm", 0.0) / 1e3)) for r in rows_sorted}
    # -3 dB beam radius per altitude: outermost half-peak crossing on the x and y cuts through the aim point
    cut = [-80.0 + 0.05 * k for k in range(3201)]
    r3 = {}
    for r in rows_sorted:
        axs, ays, A, h = fields[id(r)]
        sx = np.asarray(fresnel_map(axs, ays, A, h, r["range_m"], [geo.H + x for x in cut], [0.0]))[:, 0]
        sy = np.asarray(fresnel_map(axs, ays, A, h, r["range_m"], [geo.H], cut))[0, :]
        pk = max(sx.max(), sy.max())
        r3[id(r)] = max(abs(cut[k]) for sv in (sx, sy) for k in np.nonzero(sv >= pk / 2)[0])
    span = max(p["span_tip_m"] for p in spec.rectenna_panels) if spec.rectenna_panels else 0.0
    half = float(math.ceil(max(r3.values()) + span)) if half_arg == "auto" else float(half_arg)
    n = 2 * int(round(half / cell)) + 1
    g = [(k - (n - 1) / 2) * cell for k in range(n)]                # cell centres; the rectenna centre is a cell centre
    ic = (n - 1) // 2 + 1                                          # 1-based index of the centre
    os.makedirs(out, exist_ok=True)
    index = []
    for r in rows_sorted:
        R, p_horn = r["range_m"], r["horn_W"]
        axs, ays, A, h = fields[id(r)]
        S = np.asarray(fresnel_map(axs, ays, A, h, R, [geo.H + x for x in g], g)) * lossf * p_horn   # S[ix][iy]
        # check: the design's own map is this beam-normal density x cos(psi) on the same plane
        m = r["map"]
        xs, ys = np.asarray(m["x_m"]), np.asarray(m["y_m"])
        Sm = np.asarray(m["S_W_m2"], float)
        pick = [(i, j) for i in range(0, len(xs), max(1, len(xs) // 7)) for j in range(0, len(ys), max(1, len(ys) // 5))]
        chk = fresnel_map(axs, ays, A, h, R, [geo.H + xs[i] for i, _ in pick], [ys[j] for _, j in pick])
        ratio = [lossf * p_horn * r["surface_factor"] * chk[k][k] / Sm[i][j] for k, (i, j) in enumerate(pick) if Sm[i][j] > 1.0]
        kft = r["altitude_m"] / 0.3048 / 1e3
        psi = math.degrees(math.atan2(r["ground_offset_m"], r["altitude_m"] - spec.site_altitude_m))
        if overhead:
            name = "phase3_powerdensity_%.0fm.csv" % R
            L = ["#METADATA", "PROPAGATION DISTANCE, %.1f, m (transmitter to rectenna centre)" % R]
        else:
            name = "phase3_powerdensity_%02.0fkft_%.0fm.csv" % (kft, r["ground_offset_m"])
            L = ["#METADATA",
                 "HAPS ALTITUDE, %.1f, m above mean sea level" % r["altitude_m"],
                 "TRANSMITTER ALTITUDE, %.1f, m above mean sea level" % spec.site_altitude_m,
                 "HORIZONTAL OFFSET, %.1f, m" % r["ground_offset_m"],
                 "PROPAGATION DISTANCE, %.1f, m (slant range transmitter to rectenna centre)" % R,
                 "SLANT ANGLE, %.4f, deg from vertical" % psi]
        L += ["GRID X SIZE, %d, cells" % n,
             "GRID Y SIZE, %d, cells" % n,
             "RECTENNA CENTRE COLUMN, %d, index (x) 1-based" % ic,
             "RECTENNA CENTRE ROW, %d, index (y) 1-based" % ic,
             "CELL AREA, %.6g, m^2" % (cell * cell),
             "TRANSMITTER POWER, %.1f, W" % r["source_W"],
             "DISH TYPE, %s, text" % (DISH_NAMES.get(spec.antenna, spec.antenna) + ("" if spec.fixed_focus else
                                      " (sub refocused per %s)" % ("distance" if overhead else "altitude"))),
             "PRIMARY DIAMETER, %.2f, m" % d["dish_diameter_m"],
             "POWER DATA UNITS, W/m^2, incident power density normal to the beam",
             "#POWER DATA"]
        L += [",".join("%.3f" % S[ix][iy] for ix in range(n)) for iy in range(n)]   # row = y, column = x
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(L) + "\n")
        index.append(dict(file=name, altitude_m=r["altitude_m"], altitude_kft=round(kft, 1), horizontal_offset_m=r["ground_offset_m"],
                          propagation_distance_m=round(R, 1), slant_angle_deg=round(psi, 4), source_W=r["source_W"],
                          checks=check_values(os.path.join(out, name), ic, cell, None if overhead else psi)))
        print(name, "peak %.2f W/m2, centre %.2f, check vs design map %.5f-%.5f (n %d)"
              % (S.max(), S[ic - 1][ic - 1], min(ratio), max(ratio), len(ratio)))
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
        if subprocess.run(["git", "status", "--porcelain", "--untracked-files=no", "--", "beamdesign", "validation"], capture_output=True, text=True).stdout.strip():
            commit += " (with uncommitted changes)"
    except OSError:
        commit = "unknown"
    meta = dict(overhead=overhead, line_loss_db=spec.line_loss_db, code_commit=commit, antenna=spec.antenna, dish_m=d["dish_diameter_m"], design=folder,
                fixed_focus=bool(spec.fixed_focus),
                site_altitude_m=spec.site_altitude_m, frequency_GHz=spec.freq_hz / 1e9, grid_half_width_m=half, cell_m=cell,
                files=index)
    checks = dict(description="Check values for the Phase 3 power-density CSVs, computed from the files as delivered. "
                              "Recompute them from your parsed grid; they should match to the rounding shown.",
                  definitions={k: v for k, v in CHECK_DEFINITIONS.items() if not (overhead and k == "after_slant")},
                  files={f["file"]: (dict(propagation_distance_m=f["propagation_distance_m"], **f["checks"]) if overhead else
                                     dict(HAPS_altitude_m=f["altitude_m"], horizontal_offset_m=f["horizontal_offset_m"],
                                          slant_angle_deg=f["slant_angle_deg"], **f["checks"])) for f in index})
    json.dump(checks, open(os.path.join(out, "check_values.json"), "w", encoding="utf-8"), indent=1)
    (write_readme_range if overhead else write_readme)(out, meta, n, ic)


def check_values(path, ic, cell, psi_deg):
    """Values the receiving team can recompute from the file to confirm they read it correctly (all from the data as
    written, so they match exactly). psi_deg None: no slant (range-only files), so no after_slant values."""
    import hashlib
    raw = open(path, "rb").read()
    lines = raw.decode("utf-8").splitlines()
    S = np.loadtxt(lines[lines.index("#POWER DATA") + 1:], delimiter=",")          # S[row, column]
    ny, nx = S.shape
    c, r0 = ic - 1, ic - 1
    peak = float(S.max())
    level = peak / 2

    def radius(vals, i0, step):
        """distance from the centre cell to the first half-peak crossing walking outward, linear interpolation"""
        i = i0
        while 0 <= i + step < len(vals) and vals[i + step] >= level:
            i += step
        j = i + step
        if not 0 <= j < len(vals):
            return None
        return round((abs(i - i0) + (vals[i] - level) / (vals[i] - vals[j])) * cell, 2)
    row, col = S[r0, :], S[:, c]
    rad = {"+x": radius(row, c, 1), "-x": radius(row, c, -1), "+y": radius(col, r0, 1), "-y": radius(col, r0, -1)}
    inside = S >= level
    area = float(inside.sum()) * cell * cell
    spots = []
    for (dx, dy) in ((10, 0), (-10, 0), (0, 10), (0, -10), (20, 0), (-20, 0), (0, 20), (0, -20), (40, 0), (0, -40)):
        cc, rr = c + int(round(dx / cell)), r0 + int(round(dy / cell))
        if not (0 <= cc < nx and 0 <= rr < ny):
            continue
        spots.append(dict(column=cc + 1, row=rr + 1, x_m=dx, y_m=dy, W_m2=round(float(S[rr, cc]), 3)))
    for cc, rr in ((0, 0), (nx - 1, 0), (0, ny - 1), (nx - 1, ny - 1)):
        spots.append(dict(column=cc + 1, row=rr + 1, x_m=round((cc - c) * cell, 2), y_m=round((rr - r0) * cell, 2),
                          W_m2=round(float(S[rr, cc]), 3)))
    out = dict(
        file=dict(sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw), data_rows=ny, values_per_row=nx),
        peak_W_m2=round(peak, 3), peak_cell_count=int((S == peak).sum()), centre_holds_peak=bool(S[r0, c] == peak),
        centre_W_m2=round(float(S[r0, c]), 3), min_W_m2=round(float(S.min()), 3), mean_W_m2=round(float(S.mean()), 4),
        sum_of_values_W_m2=round(float(S.sum()), 3), grid_power_W=round(float(S.sum()) * cell * cell, 2),
        minus_3dB=dict(level_W_m2=round(level, 4), radius_m=rad,
                       radius_mean_m=round(sum(rad.values()) / 4, 2) if all(rad.values()) else None,
                       cells_at_or_above=int(inside.sum()), area_m2=round(area, 2),
                       equivalent_radius_m=round(math.sqrt(area / math.pi), 2),
                       power_inside_W=round(float(S[inside].sum()) * cell * cell, 2)),
        spot_values=spots)
    if psi_deg is not None:
        cpsi = math.cos(math.radians(psi_deg))
        out["after_slant"] = dict(peak_W_m2=round(peak * cpsi, 3),
                                  minus_3dB_radius_X_m={k: round(rad[k] / cpsi, 2) for k in ("+x", "-x") if rad[k]},
                                  minus_3dB_radius_Y_m={k: rad[k] for k in ("+y", "-y")})
    return out


CHECK_DEFINITIONS = {
    "sha256 / bytes": "of the CSV file as delivered: confirms the transfer (no truncation or line-ending conversion)",
    "data_rows / values_per_row": "number of lines after #POWER DATA and of values on each",
    "peak_W_m2, peak_cell_count, centre_holds_peak": "largest value; number of cells equal to it (several at 3-decimal rounding); whether the centre cell is one of them",
    "centre_W_m2": "value at RECTENNA CENTRE COLUMN, RECTENNA CENTRE ROW",
    "min_W_m2, mean_W_m2, sum_of_values_W_m2": "over every value in the grid",
    "grid_power_W": "sum of values x CELL AREA: power through the whole grid",
    "minus_3dB.level_W_m2": "peak / 2",
    "minus_3dB.radius_m": "from the centre cell along its row (+x towards higher columns, -x) and column (+y towards later rows, -y): distance to the first half-peak crossing walking outward, linearly interpolated between the last cell >= level and the next",
    "minus_3dB.cells_at_or_above, area_m2, equivalent_radius_m, power_inside_W": "cells with value >= level; their count x CELL AREA; sqrt(area / pi); their sum x CELL AREA",
    "spot_values": "values at listed 1-based (column, row) cells: on-axis points at +/-10, 20, 40 m and the four grid corners. They check indexing and scale; the beam is symmetric to the rounding, so a flipped or transposed read cannot be detected (and would not change any result)",
    "after_slant": "the same after the README's slant steps: peak x cos(slant angle); -3 dB radius along X (horizontal, offset direction) = radius / cos(slant angle); Y unchanged",
}


def write_readme(out, meta, n, ic):
    rows = "\n".join("| `%s` | %.0f m (%.0f kft) | %.1f m | %.2f° | %.1f kW |" % (
        f["file"], f["altitude_m"], f["altitude_kft"], f["propagation_distance_m"], f["slant_angle_deg"],
        f["source_W"] / 1e3) for f in meta["files"])
    ant = meta["antenna"].replace("_", " ").replace("gregorian", "Gregorian").replace("cassegrain", "Cassegrain")
    txt = """# Phase 3 incident power density

Incident RF power density at the rectenna, one file per HAPS altitude. %(dish).0f m %(ant)s, %(f).2f GHz, LHCP,
transmitter at %(site).0f m, %(off).0f m horizontal offset. %(focus)s

| File | HAPS altitude | Propagation distance | Slant angle | Transmitter power |
|---|---|---|---|---|
%(rows)s

## File layout

* `#METADATA`: one line per item as `KEY, value, unit`. Altitudes are above mean sea level.
* `#POWER DATA`: %(n)d rows × %(n)d values, comma-separated, in **W/m²**.
  * Row = y, column = x, both increasing; the first row is the most negative y.
  * Cell (row r, column c) is centred at x = (c − %(ic)d) × %(cell)g m, y = (r − %(ic)d) × %(cell)g m.
  * The rectenna centre (aim point) is at `RECTENNA CENTRE COLUMN` %(ic)d, `RECTENNA CENTRE ROW` %(ic)d. The grid
    spans ±%(half)g m.
* x is the horizontal direction of the offset (along the wing span); y is the chord direction.
* Value × `CELL AREA` = power through that cell (W).

## What the values are

* Power density on a plane **at right angles to the beam**, at the propagation distance. The slant is not applied.
* Includes all antenna and feed-line losses, at the file's transmitter power. The density scales linearly with
  transmitter power.
* Does not include atmosphere or rain, aircraft blockage, or polarisation mismatch at the rectenna elements.

## Applying the slant

For a level surface at slant angle ψ:

1. Multiply the density by cos ψ.
2. A point X metres from the aim point along the offset direction is at x = X·cos ψ in the grid.

Do not re-apply 1/R²; the range is already included.

**Pointing error:** a pointing error δ moves the spot by R·δ in the grid (0.01° ≈ 2.7–3.8 m).

## Checking your read

`check_values.json` lists, per file, values to recompute from your parsed grid; the definitions are in the same file.
The main ones:

| File | Peak (W/m²) | −3 dB radius (m) | Cells ≥ −3 dB | Grid power (W) |
|---|---|---|---|---|
%(checks)s

The −3 dB radius is measured from the centre cell to the half-peak crossing along each axis (mean of ±x, ±y shown).
The JSON also has the file SHA-256, row and column counts, spot values at given cells (including the corners), and
the same values after the slant steps.

Generated by `validation/phase3_csv_export.py` (commit `%(commit)s`) from `%(design)s`.
""" % dict(dish=meta["dish_m"], ant=ant, f=meta["frequency_GHz"], site=meta["site_altitude_m"],
           off=meta["files"][0]["horizontal_offset_m"], rows=rows, n=n, ic=ic, cell=meta["cell_m"],
           half=meta["grid_half_width_m"], commit=meta["code_commit"], design=meta["design"],
           focus=("Fixed focus: the same antenna setting at every altitude." if meta["fixed_focus"] else
                  "The subreflector is moved (refocused) for each altitude, so the beam shape differs between files."),
           checks="\n".join("| `%s` | %.3f | %.2f | %d | %.0f |" % (
               f["file"], f["checks"]["peak_W_m2"], f["checks"]["minus_3dB"]["radius_mean_m"],
               f["checks"]["minus_3dB"]["cells_at_or_above"], f["checks"]["grid_power_W"]) for f in meta["files"]))
    open(os.path.join(out, "README.md"), "w", encoding="utf-8").write(txt)


def write_readme_range(out, meta, n, ic):
    """README for range-only files (every case overhead): indexed by propagation distance, no altitude, offset or slant."""
    rows = "\n".join("| `%s` | %.1f m | %.1f kW |" % (f["file"], f["propagation_distance_m"], f["source_W"] / 1e3)
                     for f in meta["files"])
    ant = meta["antenna"].replace("_", " ").replace("gregorian", "Gregorian").replace("cassegrain", "Cassegrain")
    txt = """# Phase 3 incident power density

Incident RF power density at the rectenna, one file per propagation distance. %(dish).0f m %(ant)s, %(f).2f GHz, LHCP.
The subreflector is moved (refocused) for each distance; its shape, the main dish and the feed are fixed. The beam
shape therefore differs between files: interpolate between distances rather than rescaling one file.

| File | Propagation distance | Transmitter power |
|---|---|---|
%(rows)s

## File layout

* `#METADATA`: one line per item as `KEY, value, unit`.
* `#POWER DATA`: %(n)d rows × %(n)d values, comma-separated, in **W/m²**.
  * Row = y, column = x, both increasing; the first row is the most negative y.
  * Cell (row r, column c) is centred at x = (c − %(ic)d) × %(cell)g m, y = (r − %(ic)d) × %(cell)g m.
  * The rectenna centre (aim point) is at `RECTENNA CENTRE COLUMN` %(ic)d, `RECTENNA CENTRE ROW` %(ic)d. The grid
    spans ±%(half)g m.
* Axes are fixed to the antenna, not the aircraft: x lies in the antenna's plane of symmetry, y at right angles to it.
  The transmitter power was set assuming the wing span lies along x. For another wing orientation, rotate the wing
  within the grid; the beam is circularly polarised, so the rotation does not change the polarisation match.
* The beam is mirror-symmetric in y. In x it is slightly lopsided (a few %% of the peak) because of the subreflector move.
* Value × `CELL AREA` = power through that cell (W).

## What the values are

* Power density on a plane at right angles to the beam, at the propagation distance (1/R² included).
* Includes all antenna losses and a %(loss)g dB feed line, at the file's transmitter power. The density scales
  linearly with transmitter power.
* Does not include atmosphere or rain, aircraft blockage, or polarisation mismatch at the rectenna elements.

**Pointing error:** a pointing error δ moves the spot by R·δ in the grid (0.01° ≈ 1.75 m per 10 km).

## Checking your read

`check_values.json` lists, per file, values to recompute from your parsed grid; the definitions are in the same file.

| File | Peak (W/m²) | −3 dB radius (m) | Cells ≥ −3 dB | Grid power (W) |
|---|---|---|---|---|
%(checks)s

The −3 dB radius is measured from the centre cell to the half-peak crossing along each axis (mean of ±x, ±y shown).
The JSON also has the file SHA-256 (of the file with LF line endings), row and column counts, and spot values at
given cells (including the corners).

Generated by `validation/phase3_csv_export.py` (commit `%(commit)s`) from `%(design)s`.
""" % dict(dish=meta["dish_m"], ant=ant, f=meta["frequency_GHz"], rows=rows, n=n, ic=ic, cell=meta["cell_m"],
           half=meta["grid_half_width_m"], loss=meta["line_loss_db"], commit=meta["code_commit"], design=meta["design"],
           checks="\n".join("| `%s` | %.3f | %s | %d | %.0f |" % (
               f["file"], f["checks"]["peak_W_m2"],
               "%.2f" % f["checks"]["minus_3dB"]["radius_mean_m"] if f["checks"]["minus_3dB"]["radius_mean_m"] else "n/a",
               f["checks"]["minus_3dB"]["cells_at_or_above"], f["checks"]["grid_power_W"]) for f in meta["files"]))
    open(os.path.join(out, "README.md"), "w", encoding="utf-8").write(txt)


if __name__ == "__main__":
    main()
