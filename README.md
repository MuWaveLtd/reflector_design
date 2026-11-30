# Reflector design: microwave power beaming

Design tool for a ground antenna that beams 5.8 GHz power to the flat, level wing rectenna of a high-altitude
aircraft. The Python package `beamdesign` sizes the reflectors and the feed horn, computes the near-field power density
on the rectenna, and writes HFSS build sheets, CSV tables and plots. A local web GUI (Beamdesign Studio) wraps it.

**Handover note (10 Nov 2026).** Development moved from the old PC (`D:\reflector_design`) to a new one. Everything
that was open on separate draft PRs (#3 to #12 plus the study branches) is merged on the handover branch
`claude/project-thread-r5d7uq`, so one checkout has all of it. See [Moving to a new PC](#moving-to-a-new-pc),
[Current task](#current-task-antenna-type-x-dish-size-x-power) and [Existing results](#existing-simulation-results).

## Which case is current

| | Phase 3 (current) | Phase 1 (superseded) |
|---|---|---|
| Transmitter | one ground dish, 30-40 m (baseline 35 m offset Cassegrain); only the subreflector moves | 0.7-1 m dishes, 100 or 200 W source |
| Rectenna | 12-panel wing, 25.56 m^2, flat and level | 1 m x 1 m square |
| Range | design envelope 15-24 km slant, 0-30 deg from vertical; review envelope 55-75 kft over a 1300 m site, 0-20 deg | 5-25 m |
| Target | at least 80 % of the wing in 25-40 W/m^2, source cap 85 kW | 25-35 W/m^2 |
| Frequency, feed line | 5.8 GHz, 0.75 dB | 5.79 GHz, 0.94 dB |

The `Spec` defaults and the CLI defaults are still the Phase 1 values; use `--phase3` (below) or set the frequency and
the line loss explicitly. The fixed project decisions are in [`CLAUDE.md`](CLAUDE.md); the working rules for Claude
sessions are in [`report/PROJECT_INSTRUCTIONS.md`](report/PROJECT_INSTRUCTIONS.md).

## Install

Python 3.12 (CI and the owner use it; 3.10+ works).

```bash
python -m venv .venv && .venv\Scripts\activate     # Windows (Linux/macOS: source .venv/bin/activate)
pip install -e .[dev]          # numpy, scipy, numba, pytest, pytest-xdist, ruff, matplotlib
pip install -e .[cad,plots]    # optional: STEP export (cadquery), mplhep-styled PNG export
```

**PyPO (optional, for the physical-optics cross-checks).** PyPO is not on PyPI in a usable form; build it from source
and point `PYPO_SRC` at its `src` folder. The code defaults to `D:\PyPO-src\src` when `PYPO_SRC` is unset.

```bash
git clone https://github.com/PyPO-dev/PyPO PyPO-src && cd PyPO-src && git checkout 2a05f84    # PyPO 1.2.1
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_LIBRARY_OUTPUT_DIRECTORY=%CD%/src/PyPO && cmake --build build --config Release -j
set PYPO_SRC=C:\path\to\PyPO-src\src        # Linux: export PYPO_SRC=$PWD/src
```

On Windows the built DLLs may need the names PyPO expects (see PyPO's own install notes). Copying the old PC's
`D:\PyPO-src` folder (already built) to the same path also works. Tests marked `pypo` are skipped without it.

Useful environment variables:

| Variable | Effect |
|---|---|
| `PYPO_SRC` | PyPO `src` folder (above) |
| `BEAMDESIGN_THREADS` | numba kernel threads in the main process (workers always use 1) |
| `BEAMDESIGN_NO_NUMBA=1` | use the numpy reference kernels instead of numba (slower; for debugging) |
| `NUMBA_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` | set these for multi-worker validation sweeps, or the workers oversubscribe the CPU |
| `NUMBA_THREADING_LAYER=workqueue` | Linux only: the OpenMP layer aborts on fork in pool workers |

## How to run

Command line (writes `HFSS_BUILD.md`, `design.json`, `operating_table.csv` and `hfss_variables.csv` to `--out`):

```bash
# a small Phase 1 style design (about 2 s)
python -m beamdesign --power 200 --freq 5.79GHz --distance 20 --antenna offset --no-horn-search --out my_design

# the fixed Phase 3 case: 5.8 GHz, 0.75 dB, 25-40 W/m^2, 85 kW cap, WC175 horn guide, 15-24 km x 0-30 deg x
# headings 0/90 deg; every flag still overrides the preset (the full 35 m OC design search is about 1.5 min)
python -m beamdesign --phase3 --antenna offset_cassegrain --dish 35 --out designs/phase3_oc

# with the +-0.25 dB robust settings (margin) instead of least power
python -m beamdesign --phase3 --antenna offset_cassegrain --dish 35 --settings-search dense \
    --settings-objective robust --robust-delta 0.25 --out designs/phase3_oc_robust

# the beam-collection ceiling for a 35 m dish, instant
python -m beamdesign --phase3 --antenna offset_cassegrain --dish 35 --tau-check

python -m beamdesign margins designs/phase3_oc     # per-case margin table -> margins.json
python -m beamdesign sankey designs/phase3_oc      # power-flow (Sankey) figure
python -m beamdesign --help                        # every flag; frequency needs a unit, power accepts 200, 50k, 1.5M
```

From Python:

```python
from beamdesign import Spec, design, write
d = design(Spec(power_w=200, freq_hz=5.79e9, distances_m=[20], antenna="offset").validate())
write(d, "my_design")
```

**GUI (Beamdesign Studio).** `python -m beamdesign.gui` (or `beamdesign-gui`) opens http://127.0.0.1:8765/
(`--no-browser`, `--port` optional). It runs offline. Five design tabs: **Overview** (headline numbers, Sankey power
flow, how it was sized), **Beam** (rays and beam, Dish & site 3-D view with the launch angle, beam profile by
altitude), **Performance** (rectenna maps, margins), **Checks** (loss budget, PyPO cross-check), **Outputs** (HFSS
sheet, operating table, files, STEP export); **Reference** holds the equations and documents. Open a saved design
folder from `designs/` or start a new run from the welcome page. Close the GUI before copying or moving the repo
folder (it keeps files open). Style rules for any GUI change: [`docs/GUI_STYLE.md`](docs/GUI_STYLE.md).

The tool's own manual (all options, outputs, equations, the GUI tabs) is [`beamdesign/README.md`](beamdesign/README.md).

## Capabilities

* **Antenna types** (`--antenna`): `offset_cassegrain` (Phase 3 baseline), `offset_gregorian`, `cassegrain`
  (axisymmetric, raised horn), `cassegrain_vertex`, `cassegrain_shaped`, `gregorian` (axisymmetric, new in PR #12),
  `ring_focus`, `offset` (single offset paraboloid, horn slides), `offset_fanbeam`.
* **Optics.** GO ray trace through the real (moved) subreflector and main dish to an aperture field, Fresnel / exact
  Rayleigh-Sommerfeld near field on every rectenna cell; vector physical optics for the sub (`po_dual.py`) and a PyPO
  link (`pypo_link.py`) for full-scale cross-checks. GO aperture field re-traced to at least 3 rays per cell (PR #8).
* **Feed.** Conical and dual-mode horns, analytic patterns or mode matching (`horn_mm.py`), horn search over
  half-angle, edge taper and length, WC175 input guide; polariser, circulator, feed-line loss budget.
* **Search.** Per-range subreflector moves (walk-free axis on the offset types), least power for >= 80 % in band, or
  robust settings that hold 80 % for a +-delta dB level error (`--settings-objective robust`), margins per case.
  Slant envelopes (ranges x angles x wing headings), mount re-pointing studies.
* **Trade studies.** `beamdesign.trade` power matrix and focusing modes across types, dish sizes and horns; surface
  and tolerance analysis (Ruze, zoned surface maps, sub travel / step size), tracking, thermal.
* **Outputs.** HFSS build sheets and variable CSVs, operating tables, schematic, STEP CAD, 3-D view, Sankey,
  rectenna maps, polarisation (axial ratio on the wing).
* **Validation.** Textbook and published benchmarks (Milligan, Balanis, Granet 1998/2002, NASA DSN 34 m, ALMA),
  PyPO round 2 (canonical cases and full-scale Phase 3: GO within 0.4-1.1 % of PO), in `validation/*.md`.

## Current task: antenna type x dish size x power

Goal: show which antenna type and dish size (30-40 m) delivers the wing target within the **85 kW source cap**, with
a **+-0.25 dB margin** (about +-6 % power for feed-line, atmosphere, surface and source errors), over the review
envelope **55-75 kft altitude over a 1300 m site, 20 deg slant, both wing headings** (span along / across the slant).
Model: GO + Fresnel, least source power per case with a free sub move (F2), worst case over the envelope.

Results so far (worst case over both headings, 20 deg slant, best horn per diameter, with margin):

| Dish | Offset Cassegrain | Offset Gregorian | Axisymmetric Cassegrain |
|---|---|---|---|
| 30 m | 109 kW | 108 kW | 113 kW |
| 32.5 m | 97 kW | 99 kW | 102 kW |
| 35 m | 87 kW | 94 kW | 103 kW |
| 37.5 m | 79 kW | 89 kW | 94 kW |
| 40 m | 82 kW | 86 kW | 95 kW |

At 35 m: no margin OC 82 / OG 81 / axisymmetric Cass 87 kW; with margin 87 / 94 / 103 kW. The offset Cassegrain wins
because its optimum is broad (margin costs +6 %, against +17 % for the OG). Its low-altitude wing-across cases need
mount re-pointing of 0.2-0.35 deg (127 -> 82 kW). With margin, 35 m sits 2 % over the cap at its worst corner
(55 kft, wing across); 37.5 m is the size that clears 85 kW with margin. The OC 40 m point is not fully optimised (horn
not re-tuned with re-pointing). Coverage against source power at the worst cases: `5_coverage_vs_power.png`.

Code: `validation/design_review_sweeps.py` (`type`, `diameter`, `horn`, `geometry`, `map` sweeps; `python -m
validation.design_review_sweeps <sweep> [workers]`), `design_review_repoint.py`, `design_review_covpower.py`,
`design_review_ar.py`, figures `design_review_figures.py`, `design_review_figures20.py`, `design_review_headline.py`.
Results go to `designs/design_review/` (not in git). Report page: `report/design_review/trade_path.html`.

Open items:

* Done: the regular Gregorian is in the type and 20° diameter sweeps (`greg20`); it matches the axisymmetric
  Cassegrain within 0.5 % at every point (validation/REGULAR_GREGORIAN.md).
* Resolved: the >1 MW dense-search picks on the axisymmetric types came from the coverage objective with an unlimited
  `power_w`, not from the search. `validation._specs.phase3_spec` now uses `sizing_objective="min_power"` and `Spec`
  warns about that combination; with least power, dense is never worse than coarse (validation/REGULAR_GREGORIAN.md).
* Re-tune the OC horn at 40 m with re-pointing; decide 35 m vs 37.5 m given the margin result.
* Engineer-review gap list (8 Nov 2026) for further product work: surface-tolerance GUI tab, trade matrix in GUI,
  rectenna eta(S) / DC metric, atmosphere and rain, GRASP export.

## Existing simulation results

Results are **not** in git: `designs/`, `literature/`, `hfss/`, `examples/`, `report/figures/`, `results/`,
`validation/*.json|png` and `*.log` are ignored, and the folders committed before those rules were untracked on
10 Nov 2026 (they remain in history). The working set is the old PC's folder, so copy it whole. Tests that need a
saved design skip when it is missing.

**In `designs/` on the old PC (* = never committed, so not even in git history):**

| Folder | What |
|---|---|
| `compare35_newphysics/` | the 35 m baselines per type (OC, OG, Cassegrain, ring focus) after the physics audit; goldens and the GUI demo read these |
| `v4_phase3_1x25.5m_55-75kft_2km_site1300m/` | Phase 3 final designs, v4 physics, 55-75 kft, 2 km offset |
| `v4_phase3_fixed_focus_duals/`, `phase3_*` | earlier Phase 3 runs (fixed focus, slant 0-20 km, 29 m) |
| `slant_scan/` | 35 m OC least power per slant angle (15-24 km x 0-30 deg) |
| `trade_results/` * | trade study TS1-TSP8 outputs (`rd-TS*` per worktree; robust and heading-90 matrices), 74 MB |
| `tradeoff_25-40/` | 25-40 m dish trade-off (408 MB) |
| `range15_30/`, `band25_35/` *, `squint_fix_check/` *, `phase1_replan/` * | range, band, squint-fix and Phase 1 re-plan checks |
| `v4_phase1_*`, `v4_phase2_*`, `phase1_*`, `phase2_*`, `study_15-20km_50kW/` | Phase 1/2 designs |
| `presentation_oct/`, `req_oct8/`, `gui_runs/` | October presentation runs and GUI runs |
| `v1_pre_audit/`, `v2_post_audit/`, `v3_exact_focus/` | history: before and after the October physics audit |

**Made in cloud sessions (Claude project files, download from the project Library):**

| Project-files folder | What |
|---|---|
| `design_review/` | the current task: raw sweep JSON (`raw_results_full.tgz`, unpack into `designs/`; `raw_results.tgz` is the first round only), headline and diameter plots, `trade_path.html` |
| `slant20_55-75kft/` | 35 m OC at 20 deg slant, 55-75 kft: power vs slant, coverage vs distance, limits per altitude |
| `pypo_round2/` | PyPO full-scale cases C1a, C1b, C2, C3 (chunks resumable with `validation/pypo_fullscale.py`) |
| `sub_motion/`, `wing_power/`, `oc_geometry/`, `speedup/`, `code_review/` | sub travel and surface tolerances, GO ray-sampling study, OC geometry check, speed report, code review |
| `demo_visuals/`, `view3d/`, `gui_style/` | GUI screenshots and the standalone dish-tracking preview |

**Write-ups in the repo:** `report/FINAL_DESIGNS_V4.md`, `report/CONCLUSIONS.md`, `report/TRADE_*.md`,
`report/SUB_MOTION_SURFACE.md`, `report/SPEED.md`, `report/asymmetry_35m_oc/oc35_asymmetry.html`,
`validation/PYPO_BENCHMARKS_2.md`, `validation/GO_RAY_SAMPLING.md`, `validation/REGULAR_GREGORIAN.md`,
`validation/lowalt_asymmetry/README.md`. The full map is [`docs/INDEX.md`](docs/INDEX.md).

## Moving to a new PC

1. Close the GUI on the old PC, then copy `D:\reflector_design` whole, including `.git` and the ignored result folders
   (`designs/`, `literature/`, `hfss/`, `examples/`, `report/figures/`). Also copy `D:\PyPO-src` if you want the
   PyPO checks without rebuilding.
2. On the new PC, switch to the handover branch **without losing the result folders**. The old checkout (on
   `claude/dish-site-view`) still tracks them, and a plain checkout of a branch that untracked them would delete them.
   Untrack them in the index first; the files stay on disk:

   ```bash
   git fetch origin
   git rm -r -q --cached designs literature hfss examples report/figures
   git ls-files "*.log" | xargs git rm -q --cached       # PowerShell: git ls-files "*.log" | % { git rm -q --cached $_ }
   git checkout claude/project-thread-r5d7uq
   git status                                            # should be clean; designs/ etc. still on disk
   ```

   Then install as above and run the fast tests.
3. Unpack `design_review/raw_results_full.tgz` from the project files into `designs/` to regenerate the current-task
   figures without re-running the sweeps.
4. Optional: point Claude sessions at the new checkout path (the old path `D:\reflector_design` is in project memory).

## Folder map

| Folder | What |
|---|---|
| `beamdesign/` | the Python package: `core`, `search`, `designer`, one module per reflector type in `geometries/`, near-field, horn, PO and trade models, `writer`, `gui/` |
| `tests/` | pytest suite; `test_golden_designs.py` pins the reference designs (the gate for any change to results) |
| `validation/` | benchmark and study scripts (textbooks, NASA 34 m, PyPO, design review) and their verdict documents |
| `report/` | engineering reports: Phase 3 results, trade studies, tolerances, feed line, design review page |
| `designs/` | saved design folders the tests and GUI use; new runs are written here and are git-ignored |
| `hfss/`, `examples/` | early Phase 1 HFSS build sheets and example outputs; they predate the October 2026 physics audit |
| `docs/`, `literature/` | document index, GUI style rules, archive; reference papers |
| `design/` | frozen pre-`beamdesign` scripts, kept for reference |

## Tests

```bash
pytest -m "not slow and not gui and not pypo" -n auto   # the fast suite CI runs
pytest -q tests/test_golden_designs.py -n auto          # the golden gate (needs designs/compare35_newphysics etc.)
pytest -q tests -n auto                                 # everything, a few minutes
```

Lint: `ruff check .`. Goldens are skipped when their saved design folder is missing. More in
[`CONTRIBUTING.md`](CONTRIBUTING.md).

## Where to read next

* [`docs/INDEX.md`](docs/INDEX.md): the map of every document, current or archived.
* [`CLAUDE.md`](CLAUDE.md): fixed project decisions, engineering rules, code layout.
* [`HANDOFF_README.md`](HANDOFF_README.md): physics errors found and fixed in October 2026, what is validated, open work.
* [`report/`](report/): Phase 3 results (`FINAL_DESIGNS_V4.md`, `CONCLUSIONS.md`) and the studies behind them.
