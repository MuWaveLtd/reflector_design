# Document index

The single entry map. Start here; each line says what a document is and whether it is current. Phase 3 (35 m ground
dish, 12-panel wing rectenna, 5.8 GHz, 15-24 km, 25-40 W/m^2, 85 kW cap) is the live project; Phases 1 and 2 are
earlier, smaller cases.

## Read first

| Document | What |
|---|---|
| [`README.md`](../README.md) | what the project is, install, quick start, folder map |
| [`CLAUDE.md`](../CLAUDE.md) | fixed project decisions, engineering rules, layout of the code, how to run and test |
| [`CONTRIBUTING.md`](../CONTRIBUTING.md) | setup, tests, branch and draft-PR rule, how to change a golden |
| [`HANDOFF_README.md`](../HANDOFF_README.md) | physics errors found and fixed (section 1), what is validated, open work (section 6) |
| [`beamdesign/README.md`](../beamdesign/README.md) | the tool: CLI flags, GUI, outputs, equations |

## Current engineering reports (`report/`)

* Phase 3 results: [`FINAL_DESIGNS_V4.md`](../report/FINAL_DESIGNS_V4.md), [`FINAL_DESIGNS.md`](../report/FINAL_DESIGNS.md),
  [`CONCLUSIONS.md`](../report/CONCLUSIONS.md), [`PHASES_2_3.md`](../report/PHASES_2_3.md)
* Trade study: [`TRADE_STUDY_PLAN.md`](../report/TRADE_STUDY_PLAN.md), [`TRADE_RESULTS.md`](../report/TRADE_RESULTS.md),
  `TRADE_SENSITIVITY`, `TRADE_ROBUST`, `TRADE_ROBUST_H90`, `TRADE_DISH_SIZE`, `TRADE_LARGE_DISH`, `TRADE_FULLWAVE_HORN`,
  `TRADE_HORN_EDGES`, `TRADE_PO_OG` (all `report/TRADE_*.md`)
* Tolerances and operations: [`TOLERANCES.md`](../report/TOLERANCES.md), [`TRACKING.md`](../report/TRACKING.md),
  [`THERMAL.md`](../report/THERMAL.md), [`SURFACE_MAPS.md`](../report/SURFACE_MAPS.md),
  [`FEED_LINE.md`](../report/FEED_LINE.md), [`SLANT_GEOMETRY_PLAN.md`](../report/SLANT_GEOMETRY_PLAN.md)
* Physics audits and reviews: [`PHYSICS_AUDIT_FULL.md`](../report/PHYSICS_AUDIT_FULL.md),
  [`SQUINT_FIX.md`](../report/SQUINT_FIX.md), [`TEXTBOOK_REVIEW.md`](../report/TEXTBOOK_REVIEW.md),
  [`GUI_REVIEW.md`](../report/GUI_REVIEW.md); GUI look and its rules: [`GUI_STYLE.md`](GUI_STYLE.md)
* Optimisers: [`OPTIMISER.md`](../report/OPTIMISER.md) (settings_search "global" and the continuous horn optimiser, with
  benchmarks against dense and the horn grid); speed: [`SPEED.md`](../report/SPEED.md)
* Golden changes: [`REFACTOR_CHANGES.md`](../report/REFACTOR_CHANGES.md) (every moved golden and why)
* Process: [`PROJECT_INSTRUCTIONS.md`](../report/PROJECT_INSTRUCTIONS.md)

## Validation (`validation/`)

How to run and which environment variables to set: [`validation/README.md`](../validation/README.md). Verdicts:
[`BENCHMARKS.md`](../validation/BENCHMARKS.md), [`EXTERNAL_BENCHMARKS.md`](../validation/EXTERNAL_BENCHMARKS.md),
[`BALANIS_BENCHMARK.md`](../validation/BALANIS_BENCHMARK.md), [`LITERATURE_BENCHMARKS.md`](../validation/LITERATURE_BENCHMARKS.md),
[`GRANET_COMPARISON.md`](../validation/GRANET_COMPARISON.md), [`GREGORIAN_VALIDATION.md`](../validation/GREGORIAN_VALIDATION.md),
[`HORN_PHYSICS.md`](../validation/HORN_PHYSICS.md), [`POLARISATION.md`](../validation/POLARISATION.md),
[`PO_SUBREFLECTOR.md`](../validation/PO_SUBREFLECTOR.md), [`PYPO_ASSESSMENT.md`](../validation/PYPO_ASSESSMENT.md),
[`REGULAR_GREGORIAN.md`](../validation/REGULAR_GREGORIAN.md).

## Data (`docs/data/`)

* [`rectenna_area_assumptions.csv`](data/rectenna_area_assumptions.csv): the 12 wing panels (25.56 m^2), used by
  `beamdesign/rectenna_panels.py`.
* [`phase3_rectenna_profile.ipynb`](data/phase3_rectenna_profile.ipynb): notebook behind the rectenna profile.

## Archive (superseded, kept for the record)

* [`docs/archive/`](archive/): `HANDOFF.md` (14 Oct snapshot), `AUDIT.md`, `REPORT.md` (Phase 1/2 revision 9),
  `PHYSICS_AUDIT.md` (replaced by `report/PHYSICS_AUDIT_FULL.md`). Each starts with a note saying so.
* [`report/archive/`](../report/archive/): finished plans and status files (`REFACTOR_PLAN`, `REFACTOR_STATUS`,
  `TRADE_STATUS`, `PHASE1_PLAN`, `HORN_OPTIMISATION_PLAN`).
* [`validation/archive/`](../validation/archive/README.md): superseded scripts.
* `design/` (the original pre-`beamdesign` scripts, kept as a frozen reference together with `report/design_charts.html`).
  Nothing in `beamdesign/` imports it. The `work/` scratch tree was deleted; it remains in git history.
* `designs/`, `literature/`, `hfss/` and `examples/` are kept as they were.
