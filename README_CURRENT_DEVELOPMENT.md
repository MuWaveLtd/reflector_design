# Historical development status snapshot (11 November 2026)

This file is a historical handover snapshot, not the current source of truth. Figures come from the coordinator/optimiser
notes; they were not re-run when this file was written, so check the named result folders before quoting them.

## Phase 3 (high-altitude aircraft, 5.8 GHz LHCP, 15-24 km, 0-30 deg slant)

Limits: reflector diameter capped at 35 m, source power capped at 85 kW. Best of three searches per design.

| Type | Worst-case source power | Note |
|---|---|---|
| Offset Cassegrain (OC), 35 m | **86.37 kW** | `designs/oc35_optimised/offset_cassegrain_35m` |
| Offset Gregorian (OG) | **86.66 kW** | |
| Axisymmetric | **~90.3 kW** | |

All three are slightly above the 85 kW cap at worst case. Axial ratio at the rectenna is 0.1-1.0 dB. PyPO agreement was
checked (`designs/pypo_ar_benchmark`, `validation/pypo_*.json`). Finer AR cuts and the PyPO analytic polarisation test were not run.

Caveats:
* `designs/phase3_scoping` holds 12 of 20 planned designs. Offset Cassegrain and offset Gregorian at 32.5/35/37.5/40 m were not written.
* The kW values in `phase3_scoping` use 4 corner cases, so they differ slightly from the 30-case review values used in the plots.
* Stray `oc35_*` and `design_review_opt*` copies sit inside `phase3_scoping` (also at `designs/` top level); they are duplicates.
* Plot sets: use the worst-of-both-headings versions. The heading-0 deg versions are superseded.

## Phase 1 (3.2 m offset Cassegrain, dual-mode horn)

* 86-100 % of the rectenna in band for 10-30 m range at 136-147 W source power.
* Sub-reflector travel about 48 mm.
* STEP files for the offset Cassegrain were produced (`beamdesign/cad.py`, `designs/phase1_scoping/make_step.py`).
* Caveat: geometrical optics (GO) only. Physical-optics (PO) cross-checks are `validation/phase1_single_po.py` and `validation/phase1_*_po*.json`; GO validity for a 3.2 m dish at 5.8 GHz (about 62 wavelengths) is near the project's own warning limit.
* Results: `designs/phase1_scoping/` (dm_* dual-mode horn sweeps D1.4-D4.0, offset_cassegrain_* / offset_gregorian_* rp0 sweeps, sub_study_*, conopt/dmopt runs, plus run scripts and logs).

## Where the results were gathered from (originals untouched)

* `D:\rd-opt-runs` (designs, deliver, new `validation/design_review_*.py`) -> `designs/` and `designs/phase3_scoping/deliver`
* `D:\rd-phase1-out` -> `designs/phase1_scoping/` (directories, plus its logs, `.done` markers and scripts at top level)
* `D:\rd-phase1-out$tag` -> `designs/phase1_scoping/_tag_leftover` (a stray build output)
* `D:\rd-phase1` (worktree of branch `claude/project-thread-v56ptq`) -> new `validation/` files only
Copies were additive: nothing already in `D:\reflector_design` was overwritten. The code trees in `D:\rd-opt-runs` and
`D:\rd-phase1` are different branch states and were NOT merged into the code here. `D:\rd-opt-runs` is on a detached HEAD
with one uncommitted edit (`validation/write_phase3_scoping.py`, 1 line).

## Git state

* Open PRs #12, #13, #14 on github.com/lidl-master/reflector_design (titles/status not checked: `gh` is not logged in on this PC).
* Branches that had commits not on origin (all pushed on 11 Nov 2026, feature branches only; main untouched):
  * `claude/project-thread-v56ptq` - 2 ahead (Phase 1 dish sweep 2 results; STEP export for offset Cassegrain). Checked out in `D:\rd-phase1`.
  * `gregorian-exact-focus` - 4 ahead (physics audit, PO cross-check, pointing study).
  * `otherpc-oct` - had no upstream, now pushed.
* Current branch here: `claude/project-thread-0112xp` (in sync with origin). Untracked: `run_lane.sh`, `validation/phase1_single_po.py`.
* `main` was not touched.

## Open items

1. Write the 8 missing Phase 3 scoping designs (OC and OG at 32.5/35/37.5/40 m).
2. Phase 3 worst case is 86.4-90.3 kW against an 85 kW cap: decide whether to accept, enlarge the dish or relax coverage.
3. Reconcile 4-corner-case kW with the 30-case review values.
4. Finer AR cuts; PyPO analytic polarisation test.
5. Phase 1: PO confirmation of the GO results.
6. Merge or close PRs #12-#14 (user's decision).
7. Remove duplicate `oc35_*` / `design_review_opt*` copies.
8. Idle Python worker processes (PIDs from an earlier 22:15 run, parent gone) and a GUI on port 8766 for `D:\rd-opt-runs` were still alive when this was written; they use no CPU.
