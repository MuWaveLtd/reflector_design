# reflector_design — guide for Claude sessions

Design tool for **microwave power-beaming reflector antennas**: a ground transmitter (single dish, deployable from a
shipping container) beams 5.8 GHz power to the flat, level wing rectenna of a high-altitude aircraft. The Python
package `beamdesign` sizes the reflectors and horn, computes the near-field power density on the rectenna, and writes
HFSS build sheets, CSV/plots and a local web GUI.

## Fixed project decisions (do not change without the user)

* **5.8 GHz**, **LHCP** downlink. Duals use an LHCP horn; a single offset dish needs an RHCP horn (one reflection).
* **Rectenna is always flat and horizontal** (never tilt the wings). Density on the level plane = beam-normal density
  × cos ψ, with the footprint projected (`surface_factor`).
* Coverage target: **≥ 80 % of the 12-panel wing within 25–40 W/m² incident**, at least source power.
  25–35 W/m² was shown infeasible (report/TOLERANCES.md §10).
* Phase 3 envelope: propagation distance **15–24 km**, slant **0–30° from vertical**. Source cap **85 kW**.
* Feed-line loss **0.75 dB** for Phase 3 (report/FEED_LINE.md); Phase 1 keeps 0.94 dB. The `Spec` default is still
  0.94 dB and the frequency default is not 5.8 GHz — **set both explicitly**.
* **No moving feed or waveguide**; only the subreflector may move. 360° steering.
* Horn input guide for Phase 3: **44.418 mm diameter** (WC175 size).
* Out of scope unless asked: the RF source (the user's), safety/stray radiation, beam waveguide, ring focus,
  single-reflector optimiser, rectenna band traceability. The axisymmetric (regular) Gregorian was added on request
  (Nov 2026, type `gregorian`, validation/REGULAR_GREGORIAN.md).

## Git and process rules

* Work on feature branches. **Never push to, merge into or rewrite `main`.** Open draft PRs only; never merge them.
* Commit as you go with clear messages; end commit messages with the Co-Authored-By line the session asks for.
* Do not commit generated results unless asked: `designs/`, `report/figures/*`, `validation/*.json|png`, `*.csv`,
  `*.log` are in `.gitignore` on purpose (force-add only deliverables the user asked for). Be aware that the ignore
  rules do not apply to files committed earlier: `designs/` (about 1400 files), `literature/`, `hfss/`, `examples/`
  and parts of `report/figures/` and `validation/` are still partly tracked, and some tests read tracked files under
  `designs/`. Untracking them is a repository decision for the user (it deletes local copies on checkout).

## Layout

| Path | What |
|---|---|
| `beamdesign/spec.py` | `Spec` dataclass (all inputs), `ANTENNAS`, `cases()`. Slant envelope lists `slant_ranges_m` × `slant_angles_deg` × `rectenna_headings_deg` (alternative to `altitudes_m` × `ground_offsets_m`; limits 20 × 15 × 8 in `LIST_LIMITS`); `settings_search` = `coarse` / `refine` / `dense` / `global`; `horn_optimiser` = None / `cma` / `nelder` / `auto`; physics options `horn_input_radius_m` (a RADIUS: WC175 = 0.022209), `main_f_over_d`, `sub_diameter_m` (all None = old behaviour) |
| `beamdesign/core.py` | the one numerical core: `Adapter` (axes, seeds, `field(s)`, row order, design-choice space as classmethods), `PlanarField` / `AxisymField` (`score`, `efficiency`, `shifted`, `with_path`, `to_grid`), `evaluate(ad, spec, rect, cases, search=)` |
| `beamdesign/search.py` | the one optimiser: objectives `rank`, `least_power`, `cost`, `robust`; `refine` (pattern search), `dense` (line scans + refine, in the adapter's walk-free frame), `global_search` + `smooth_objective` (Sobol sample + seeds + Nelder-Mead polish; `settings_search="global"`, report/OPTIMISER.md), `make_search` (the `core.evaluate` hook), `sweep` |
| `beamdesign/horn_opt.py` | continuous horn optimisation per dish (CMA-ES or Nelder-Mead on theta0 / taper / S, warm-started across dishes); `Spec.horn_optimiser`, `designer._optimise_horns` |
| `beamdesign/tolerance.py` | perturbation tools for any type: `Design` (saved design re-built), pointing / surface / sub-move errors, `random_surface`, `zernike`, `refocus`, `run` (Monte Carlo) |
| `beamdesign/designer.py` | design search: `_build`, `_operate` (adapter → `core.evaluate` → settings_search hook), `_search` (one outer loop for all types), `finalise`, `evaluate_existing` (re-evaluate a saved design) |
| `beamdesign/geometries/` | one module per reflector type, each with an `Adapter` and `adapter()`; its `evaluate()` is a thin wrapper on `core.evaluate`: `offset_gregorian.py` (offset Cassegrain AND Gregorian, 2-D `aperture_field(T, ...)`, walk-free sub-move frame, surface maps), `offset_cassegrain.py`, `offset.py`, `offset_fanbeam.py`, `cassegrain.py` (axisymmetric + vertex, meridional `trace`), `gregorian.py` (regular on-axis Gregorian: the raised Cassegrain path with an ellipsoidal sub), `cassegrain_shaped.py` (dual-shaped synthesis), `ring_focus.py`, `common.py` (shared helpers, `loss_items`) |
| `beamdesign/nearfield.py` | Fresnel near field (`fresnel_map`, `density_profile`), `Rectenna` |
| `beamdesign/horn.py`, `horn_mm.py` | feed horns: analytic patterns; full-wave mode matching (`horn_mm.solve`) |
| `beamdesign/po_dual.py`, `pypo_link.py` | physical optics for duals; PyPO bridge (optional; set the `PYPO_SRC` environment variable to the PyPO `src` folder) |
| `beamdesign/robust.py`, `surface_map.py`, `tracking.py`, `feedline.py`, `losses.py` | robustness score, surface maps, tracking, feed line, loss budget |
| `beamdesign/margins.py` | margins of a saved design per case: least / ±δ level-hold / robust power, + pointing (mdeg) and sub-position (mm) error, coverage-vs-power curve; `python -m beamdesign margins <folder>`, GUI Margins tab. Robust focus settings in the design search itself: `Spec.settings_objective` ("robust" / "margin", with `robust_delta_db`; `core.robust_operating`) |
| `beamdesign/writer.py`, `cad.py`, `gui/` | outputs (design.json, HFSS sheets, CSVs), STEP export, web GUI (`python -m beamdesign.gui`; follow `docs/GUI_STYLE.md` for any visual change) |
| `validation/` | benchmarks and studies (tolerance, slant, horn, NASA 34 m, PyPO); `*_BENCHMARKS.md` record verdicts. `envelope_study.py` (15–24 km × 0–30° envelope, any type), `slant_dense_scan.py`, `robust_design.py`, `tolerance_study.py` run on `search` / `tolerance`. Run scripts from the repo root as `python -m validation.<name>`. Shared helpers: `_common.py` (paths, `env_dir`, JSON IO, `pmap`, `cached`), `_specs.py` (`phase3_spec`, `spec_from_saved`, Phase 3 constants), `_plotkit.py`. Result folders come from environment variables (`BEAMDESIGN_OUT`, `TS4_TRADE`, ...), not hard-coded paths. `archive/` holds superseded scripts (see its README) |
| `report/` | engineering reports (TOLERANCES, FEED_LINE, TRACKING, THERMAL, GUI_REVIEW, TRADE_STUDY_PLAN); `report/archive/` holds finished plans and status files (REFACTOR_PLAN, REFACTOR_STATUS, TRADE_STATUS, PHASE1_PLAN, HORN_OPTIMISATION_PLAN); REFACTOR_CHANGES stays here (every golden update and why) |
| `docs/` | `INDEX.md` (the entry map of all documents), `archive/` (superseded handoff, audit and report files), `data/` (rectenna panel assumptions CSV and the profile notebook) |
| `HANDOFF_README.md` §6 | open-work list and decisions |

Architecture (refactor of October 2026, `report/archive/REFACTOR_PLAN.md`, done): every type goes adapter → `core.evaluate`
→ `search`; one scoring contract, one loss-item builder and one efficiency path; one outer design search; the
tolerance, dense-search and robustness tools work for every type (axisymmetric fields via `AxisymField.to_grid`).
What remains is listed in HANDOFF_README.md §6 (e.g. offset / fan-beam adapters declare no search axes, so
`refine` / `dense` leave them coarse; sub dy / tilt tolerances still use the OG hooks; `writer.py` and
`offset_fanbeam.py` read the scalar `rectenna_heading_deg`). The old `design/` scripts and the `work/` scratch tree
were deleted (they are in git history).

## Running

* Python 3.10+ (CI and the user use 3.12) with numpy, scipy, numba, matplotlib (optional: cadquery, mplhep, PyPO).
  Install with `pip install -e .[dev]`. Use whichever `python` your environment provides; do not hard-code
  interpreter or data paths (use environment variables, see `validation/_common.py`).
* Tests: `python -m pytest -q tests` (about 500 tests; `pytest --collect-only -q tests | tail -1` gives the current
  number; the whole suite takes several minutes on the 4-core machines used so far, so run single files while
  iterating). Fast subset, as in CI: `pytest -m "not slow and not gui and not pypo" -n auto`. See `CONTRIBUTING.md`.
  * `tests/test_golden_designs.py` pins 20 golden designs of all 9 types plus the Phase 3 CSV export (source power, settings, in-band, row-key
    order; REL 1e-5) — **the gate for any change to results** (~25 s serial, ~15 s with `-n 4`; run the whole file, one
    parametrised test per golden, marked `slow`). Golden changes are explained in report/REFACTOR_CHANGES.md.
  * `tests/test_validation_imports.py` imports the validation scripts and checks every `beamdesign` name the scripts
    and tests use still exists (~5 s); run it after renaming or deleting a function.
  * `tests/test_external_benchmarks.py` pins published benchmarks (NASA 34 m, Goldstone, PyPO, Balanis/Milligan).
* GUI: `python -m beamdesign.gui --no-browser --port 8766`.
* Speed (report/SPEED.md): the offset-dual GO trace and deposit are numba kernels (`geometries/_og_kernels.py`, bit for
  bit the numpy code, which `BEAMDESIGN_NO_NUMBA=1` restores); they use numba's threads in the main process and one
  thread in pool / xdist workers (`BEAMDESIGN_THREADS=n` overrides). The Nov 2026 speed-ups left the goldens byte-identical.

## Engineering rules (from the user's skills; follow them in every session)

**Physics fidelity**
1. Read the source before writing an equation; quote it (with section/figure) in a comment. Render the page image
   when an extracted equation is ambiguous.
2. Tests must assert against independent values (published numbers, analytic identities), never values copied from
   the code's own output, and never round trips between two functions that could share an error.
3. Distrust results that beat the source or arrive without the expected work: run a null test, a baseline test and
   an identity test.
4. Free parameters with nothing pinning them are suspects. State validity regimes (e.g. GO is unreliable for subs
   below ~30 λ; mirrors below ~50 λ) and encode them as runtime warnings.
5. Use the same solver for design and validation; pass every parameter explicitly.

**Slow numerics**
1. Estimate the answer analytically first; time one evaluation before any sweep; background anything over a few
   minutes and wait on a completion marker, never chained sleeps.
2. Check grid convergence before sweeping.
3. Record measurements (numbers, units, conditions) in the report, not just conclusions.
4. Keep output compact: filter logs, print tables.

## Physics notes worth knowing

* Design model: GO aperture field + Fresnel near field; agrees with full-scale PO/PyPO to 1–2 % (offset designs) and
  with the NASA 34 m antenna to ~0.1 dB (validation/EXTERNAL_BENCHMARKS.md §5).
* Phase 3 baseline: 35 m offset Cassegrain; the sub moves per distance along a "walk-free" axis; the unmoved sub
  focuses at infinity. A move of ~85 mm focuses at ~25 km; 15–17 km need 190–450 mm (over-focusing).
* The 15–17 km optimum is a valley only centimetres wide along the walk-free axis. The coarse sub-move seeds miss it
  (15 km 0°: 86.4 kW coarse vs 59.4 kW in `designs/slant_scan/dense.json`); `settings_search="dense"` scans in the
  walk-free (along, across) frame and finds it (58.6 kW; 21/21 cases at 15–17 km within dense.json + 1 %, ~17 s per
  case). `validation/slant_dense_scan.py` now runs on the same `search.dense` (70 cases, worst +0.40 % vs dense.json).
