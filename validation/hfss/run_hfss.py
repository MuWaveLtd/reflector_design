"""Drive the HFSS hybrid benchmark from a beamdesign output directory (run from WSL).

    python validation/hfss/run_hfss.py check   designs/<case>
    python validation/hfss/run_hfss.py run     designs/<case> --work /mnt/c/temp/<case> [--range-m R] [--solve]
    python validation/hfss/run_hfss.py compare designs/<case> --work /mnt/c/temp/<case> [--range-m R]

`check` estimates whether a full-wave IE/FE-BI model of the design is practical. `run` stages design.json and the
builder scripts under a Windows-visible folder, builds (and with --solve solves) the model in AEDT, then exports the
near field, Poynting power density and far field. `compare` writes plots and summary.json against the package.
"""
import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AEDT_PYTHON = os.environ.get(
    "HFSS_AEDT_PYTHON",
    r"C:\Program Files\Ansys Inc\v261\AnsysEM\commonfiles\CPython\3_10\winx64\Release\python\python.exe",
)
SUPPORTED = ("cassegrain", "cassegrain_vertex")
MAX_IE_UNKNOWNS = 400_000
UNKNOWNS_PER_WAVELENGTH_SQ = 120
MAX_NEAR_FIELD_SAMPLES = 250_000
MAX_SBR_RAYS = 2e8
OUTPUTS = {
    "project": "hfss_phase1.aedt",
    "e": "nearfield_e.ffd",
    "h": "nearfield_h.ffd",
    "poynting": "nearfield_poynting.ffd",
    "density": "power_density.csv",
    "farfield": "farfield.ffd",
    "nf_params": "nearfield_parameters.txt",
    "ff_params": "antenna_parameters.txt",
}


def load_design(case_dir):
    path = Path(case_dir) / "design.json"
    with open(path, encoding="utf-8") as stream:
        return json.load(stream)


def operating_row(design, range_m):
    rows = design["operating"]
    if range_m is None:
        return rows[0]
    matches = [r for r in rows if math.isclose(float(r["range_m"]), range_m, abs_tol=1e-6)]
    if len(matches) != 1:
        raise SystemExit("range %.6g m must match exactly one operating row" % range_m)
    return matches[0]


def feasibility(design, range_m=None, primary_method="sbr", near_size_mm=None, near_spacing_mm=None, ray_density=6):
    """Return size metrics and blocking problems. Horn is FE-BI and subreflector IE; primary is SBR+ or IE."""
    antenna = design["spec"].get("antenna")
    row = operating_row(design, range_m)
    wavelength_mm = float(design["wavelength_mm"])
    geometry = design["geometry"]
    dish_mm = float(geometry["primary_diameter"]["mm"])
    sub_mm = float(geometry["sub_diameter"]["mm"])
    ie_diameters_sq = sub_mm**2 + (dish_mm**2 if primary_method == "ie" else 0.0)
    unknowns = math.pi / 4 * ie_diameters_sq / wavelength_mm**2 * UNKNOWNS_PER_WAVELENGTH_SQ
    rays = (dish_mm / wavelength_mm * ray_density) ** 2 if primary_method == "sbr" else 0
    near = design["near_field_setup"]
    size_mm = near_size_mm or float(near["size_mm"])
    spacing_mm = near_spacing_mm or float(near["spacing_mm"])
    samples = (size_mm / spacing_mm + 1) ** 2
    problems = []
    if antenna not in SUPPORTED:
        problems.append("antenna '%s' is not supported by the builders (only %s)" % (antenna, ", ".join(SUPPORTED)))
    if unknowns > MAX_IE_UNKNOWNS:
        problems.append(
            "IE regions need ~%.2g unknowns (limit %.2g): the subreflector is too large for full wave"
            % (unknowns, MAX_IE_UNKNOWNS)
        )
    if rays > MAX_SBR_RAYS:
        problems.append("SBR+ launches ~%.2g rays (limit %.2g): reduce --ray-density" % (rays, MAX_SBR_RAYS))
    if samples > MAX_NEAR_FIELD_SAMPLES:
        problems.append(
            "near-field monitor has %.2g samples at range %.6g m (limit %.2g): pass --near-size-mm/--near-spacing-mm"
            % (samples, float(row["range_m"]), MAX_NEAR_FIELD_SAMPLES)
        )
    polarisation = design.get("hfss", {}).get("polarisation", "")
    notes = []
    if "LHCP" not in polarisation.upper():
        notes.append("builders always drive two modes 90 deg apart (LHCP); design polarisation is '%s'" % polarisation)
    return {
        "antenna": antenna,
        "frequency_GHz": design["frequency_GHz"],
        "range_m": row["range_m"],
        "dish_D_over_lambda": round(dish_mm / wavelength_mm, 1),
        "primary_method": primary_method,
        "ie_unknowns_estimate": int(unknowns),
        "sbr_rays_estimate": int(rays),
        "near_field_samples": int(samples),
        "horn_W": row.get("horn_W"),
        "problems": problems,
        "notes": notes,
    }


def to_windows(path):
    path = Path(path).resolve()
    parts = path.parts
    if len(parts) < 3 or parts[1] != "mnt" or len(parts[2]) != 1:
        raise SystemExit("--work must be on a Windows drive, e.g. /mnt/c/temp/name (AEDT cannot read WSL paths)")
    return parts[2].upper() + ":\\" + "\\".join(parts[3:])


def run_aedt(script, arguments):
    command = "& '%s' '%s' %s" % (AEDT_PYTHON, script, " ".join("'%s'" % a for a in arguments))
    print("[aedt]", command)
    subprocess.run(["powershell.exe", "-NoProfile", "-Command", command], check=True)


def feasibility_for(args, design):
    return feasibility(
        design,
        args.range_m,
        primary_method=args.primary_method,
        near_size_mm=args.near_size_mm,
        near_spacing_mm=args.near_spacing_mm,
        ray_density=args.ray_density,
    )


def cmd_check(args):
    info = feasibility_for(args, load_design(args.case))
    print(json.dumps(info, indent=2))
    return 1 if info["problems"] else 0


def cmd_run(args):
    design = load_design(args.case)
    info = feasibility_for(args, design)
    print(json.dumps(info, indent=2))
    if info["problems"] and not args.force:
        print("Refusing to run; fix the problems above or pass --force.", file=sys.stderr)
        return 2
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    for name in ("design.json", "operating_table.csv", "density_profiles.csv"):
        source = Path(args.case) / name
        if source.is_file():
            shutil.copy2(source, work / name)
    for name in ("cassegrain_smoke.py", "cassegrain_phase1_reference.py"):
        shutil.copy2(HERE / name, work / name)

    win = to_windows(work)
    script = win + "\\cassegrain_phase1_reference.py"
    design_path = win + "\\design.json"
    project = win + "\\" + OUTPUTS["project"]
    common = ["--design", design_path, "--output", project]
    if args.range_m is not None:
        common += ["--range-m", repr(args.range_m)]

    if not args.export_only:
        build = list(common) + [
            "--max-passes", str(args.max_passes),
            "--max-delta-s", str(args.max_delta_s),
            "--primary-method", args.primary_method,
            "--ray-density", str(args.ray_density),
            "--max-bounces", str(args.max_bounces),
            "--ptd", args.ptd,
        ]
        if args.near_size_mm:
            build += ["--near-size-mm", str(args.near_size_mm)]
        if args.near_spacing_mm:
            build += ["--near-spacing-mm", str(args.near_spacing_mm)]
        if args.solve:
            build.append("--solve")
        run_aedt(script, build)
    if args.solve or args.export_only:
        out = {k: win + "\\" + v for k, v in OUTPUTS.items()}
        run_aedt(
            script,
            common
            + [
                "--export-existing",
                "--fields-output", out["e"],
                "--magnetic-fields-output", out["h"],
                "--poynting-output", out["poynting"],
                "--power-density-output", out["density"],
                "--nearfield-parameters-output", out["nf_params"],
                "--farfield-output", out["farfield"],
                "--antenna-parameters-output", out["ff_params"],
            ],
        )
    return 0


def read_density(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = [(float(r["x_m"]), float(r["y_m"]), float(r["normal_power_density_W_m2"])) for r in csv.DictReader(stream)]
    return rows


def package_profile(case_dir, range_m):
    with open(Path(case_dir) / "density_profiles.csv", newline="", encoding="utf-8") as stream:
        rows = [(float(r["range_m"]), float(r["rho_m"]), float(r["S_W_per_m2"])) for r in csv.DictReader(stream)]
    match = [r for r in rows if math.isclose(r[0], range_m, abs_tol=1e-6)]
    if not match:
        raise SystemExit("density_profiles.csv has no rows for range %.6g m" % range_m)
    return [(r[1], r[2]) for r in match]


def cmd_compare(args):
    import numpy as np

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    design = load_design(args.case)
    row = operating_row(design, args.range_m)
    work = Path(args.work)
    samples = np.array(read_density(work / OUTPUTS["density"]))
    xs, ys = np.unique(samples[:, 0]), np.unique(samples[:, 1])
    grid = np.full((len(ys), len(xs)), np.nan)
    xi = np.searchsorted(xs, samples[:, 0])
    yi = np.searchsorted(ys, samples[:, 1])
    grid[yi, xi] = samples[:, 2]
    X, Y = np.meshgrid(xs, ys)
    R = np.hypot(X, Y)

    prof = np.array(package_profile(args.case, float(row["range_m"])))
    package_grid = np.interp(R, prof[:, 0], prof[:, 1])
    package_grid[R > prof[-1, 0]] = np.nan
    bins = np.linspace(0, min(xs.max(), ys.max()), 41)
    centres = (bins[:-1] + bins[1:]) / 2
    mean = np.array([np.nanmean(grid[(R >= a) & (R < b)]) if ((R >= a) & (R < b)).any() else np.nan
                     for a, b in zip(bins[:-1], bins[1:])])

    s_lo, s_hi = float(design["spec"]["s_lo"]), float(design["spec"]["s_hi"])
    half = float(design["spec"]["rectenna_side_m"]) / 2
    inside = (np.abs(X) <= half) & (np.abs(Y) <= half)
    both = inside & np.isfinite(package_grid)

    def band(values):
        return float(np.mean((values[both] >= s_lo) & (values[both] <= s_hi)) * 100)

    on_axis = float(grid[np.unravel_index(np.argmin(R), R.shape)])
    summary = {
        "range_m": row["range_m"],
        "hfss_peak_W_m2": float(np.nanmax(grid)),
        "hfss_on_axis_W_m2": on_axis,
        "package_on_axis_W_m2": float(prof[0, 1]),
        "on_axis_error_pct": 100 * (on_axis / float(prof[0, 1]) - 1),
        "band_pct_hfss": band(grid),
        "band_pct_package": band(package_grid),
        "band_W_m2": [s_lo, s_hi],
        "rms_log_error_dB": float(np.sqrt(np.nanmean((10 * np.log10(grid[both] / package_grid[both])) ** 2))),
    }
    (work / "comparison_summary.json").write_text(json.dumps(summary, indent=2))

    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    im = ax[0].pcolormesh(xs, ys, grid, shading="auto", cmap="viridis")
    fig.colorbar(im, ax=ax[0], label="W/m²")
    ax[0].set_title("HFSS Poynting power density, range %.6g m" % row["range_m"])
    ax[0].set_aspect("equal")
    ax[1].semilogy(prof[:, 0], prof[:, 1], label="Package")
    ax[1].semilogy(centres, mean, "o-", label="HFSS (azimuthal mean)")
    ax[1].axhspan(s_lo, s_hi, alpha=0.2, color="g", label="target band")
    ax[1].set_xlabel("rho (m)")
    ax[1].set_ylabel("W/m²")
    ax[1].grid(alpha=0.3)
    ax[1].legend()
    ax[1].set_title("Radial profile")
    diff = grid - package_grid
    limit = float(np.nanmax(np.abs(diff)))
    im = ax[2].pcolormesh(xs, ys, diff, shading="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
    fig.colorbar(im, ax=ax[2], label="HFSS − package W/m²")
    ax[2].set_aspect("equal")
    ax[2].set_title("Difference")
    fig.tight_layout()
    fig.savefig(work / "comparison.png", dpi=110)
    print(json.dumps(summary, indent=2))
    print("Wrote", work / "comparison.png")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, handler in (("check", cmd_check), ("run", cmd_run), ("compare", cmd_compare)):
        p = sub.add_parser(name)
        p.add_argument("case", help="beamdesign output directory containing design.json")
        p.add_argument("--range-m", type=float, help="operating-table range (default: first row)")
        p.set_defaults(handler=handler)
        if name != "compare":
            p.add_argument("--primary-method", choices=("sbr", "ie"), default="sbr",
                           help="primary reflector solver (default: sbr); horn FE-BI and subreflector IE always")
            p.add_argument("--ray-density", type=float, default=6, help="SBR+ rays per wavelength")
            p.add_argument("--near-size-mm", type=float, help="override near-field monitor size")
            p.add_argument("--near-spacing-mm", type=float, help="override near-field sample spacing")
        if name != "check":
            p.add_argument("--work", required=True, help="working folder on a Windows drive, e.g. /mnt/c/temp/case")
        if name == "run":
            p.add_argument("--solve", action="store_true", help="solve and export (otherwise build only)")
            p.add_argument("--export-only", action="store_true", help="re-export from an already solved project")
            p.add_argument("--force", action="store_true", help="run despite feasibility problems")
            p.add_argument("--max-passes", type=int, default=2)
            p.add_argument("--max-delta-s", type=float, default=0.1)
            p.add_argument("--max-bounces", type=int, default=3, help="SBR+ maximum bounces")
            p.add_argument("--ptd", default="PTD Correction", help='"None", "PTD Correction" or "PTD Correction + UTD Rays"')
    args = parser.parse_args()
    return args.handler(args)


if __name__ == "__main__":
    sys.exit(main())
