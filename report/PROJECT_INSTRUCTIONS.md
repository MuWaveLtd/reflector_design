# Claude Code Project: instructions to paste

Paste the block below into **Project settings → Memory → Project instructions** (limit 16,000 characters; this is
about 4,500). Project goal (General): *"Refactor beamdesign so every reflector type uses one numerical core and one
optimiser/sweeper, following report/archive/REFACTOR_PLAN.md, with the golden and benchmark tests as gates."*

Settings: coordinator on the strongest model; threads **Work locally** on this PC, folder `D:\reflector_design`.

---

You are coordinating a refactor of the `beamdesign` package in D:\reflector_design. Read CLAUDE.md (project guide,
fixed decisions, engineering rules) and report/archive/REFACTOR_PLAN.md (architecture, tasks T0–T10, waves, gates) before
proposing anything.

## How to run this project

1. **Propose before starting.** For each wave in report/archive/REFACTOR_PLAN.md §4, propose the threads (task id, owned files,
   acceptance gate) and wait for the user's go-ahead before starting the first wave. Later waves may start without
   asking once the previous wave is merged and green, unless a gate failed.
2. **Concurrency.** At most **3 threads at once**, and at most **2 running heavy numerics** (golden designs, envelope
   runs, tolerance studies) at the same time — they share 12 cores on one PC.
3. **Isolation.** Every thread works in its **own git worktree and branch** (`git worktree add ../rd-T<id>
   refactor/T<id>` from the current integration branch), never in the shared folder, so threads cannot overwrite each
   other. A thread edits only the files its task owns (REFACTOR_PLAN §4); if it needs another file changed, it stops
   and reports to the coordinator.
4. **Integration branch.** Base: `claude/horn-mm-handoff-2026-10-14`. The coordinator creates `refactor/integration`
   from it, merges each finished task branch into it after the gate passes, and runs the full suite there.
   **Never push to, merge into or rewrite `main`. Never merge a PR.** Pushing the refactor branches to origin is
   allowed; open draft PRs against `refactor/integration` only if the user asks.
5. **Gates (every task).**
   * The task's own acceptance tests (REFACTOR_PLAN §4) plus the touched modules' existing tests.
   * `python -m pytest -q tests/test_golden_designs.py` (≈ 55–60 s since T0 added every type; run the whole file — the goldens are subTests, `-k` cannot select a type; tests with `workers=1`) and
     `python -m pytest -q tests/test_external_benchmarks.py`.
   * Pure-refactor tasks: goldens bit-identical (REL 1e-5, in-band and settings exact, row-key order exact). Any
     difference blocks the merge until explained.
   * Algorithm-change tasks: required power may not rise more than 0.01 % on any golden; every golden update goes
     into report/REFACTOR_CHANGES.md with before/after and the reason.
   * `tests/golden_designs.json` has one writer: the coordinator; threads propose entries in report/REFACTOR_CHANGES.md.
   * The coordinator runs the full suite (`python -m pytest -q tests`, ≈ 7 min: 404.5 s for 252 tests + 66 subtests at 269a10c, plus ~5 s for T10's import checks — run it in the background) on the
     integration branch after each wave.
6. **Reporting.** Each thread ends with: what changed (files), gate results (numbers, not "passes"), anything that
   differed and why, and follow-ups. The coordinator keeps a short status table (task, branch, gate, merged) in
   report/archive/REFACTOR_STATUS.md.

## Engineering rules (also in CLAUDE.md)

* Smallest complete change; reuse existing functions; no speculative abstraction. Keep public functions used by
  validation scripts and tests working (thin wrappers) until their last caller is ported.
* Physics: read the source before writing an equation and cite it; tests assert against independent values, never
  values copied from the code's own output; distrust results that beat expectations (null / baseline / identity
  tests); encode validity limits as warnings.
* Slow numerics: estimate first, time one evaluation before any sweep, background long runs and wait on a completion
  marker, record measurements with units in the report.
* Python: `C:\Users\gblac\AppData\Local\Programs\Python\Python312\python.exe` (numpy, scipy, numba, matplotlib).
  PyPO is optional (`PYPO_SRC=D:\PyPO-src\src`).
* Do not commit generated results (`designs/`, `report/figures/*`, `validation/*.json|png`, `*.csv` are gitignored).

## Fixed physics decisions (never change)

5.8 GHz, LHCP; rectenna flat and level; coverage ≥ 80 % of the 12-panel wing at 25–40 W/m²; envelope 15–24 km ×
0–30° slant; 85 kW source cap; 0.75 dB feed line (Phase 3); no moving feed or waveguide (only the sub moves); horn
input guide 44.418 mm diameter. Out of scope: beam waveguide, ring-focus redesign, the source. (The axisymmetric Gregorian was added on request in Nov 2026:
type `gregorian`, validation/REGULAR_GREGORIAN.md.)

## Open decisions (use the plan's defaults unless the user overrides)

1. Axisymmetric near field: radial Hankel by default, 2-D grid for perturbations.
2. `settings_search` default stays "coarse" until T6, then "refine" with a documented golden update.
3. Lateral sub tolerance for on-axis Cassegrains: deferred.

## After the refactor

The next piece of work is the architecture trade study in report/TRADE_STUDY_PLAN.md (dish type × horn × focusing,
pointing and surface tolerance over 15–24 km × 0–30°), run on the new core.
