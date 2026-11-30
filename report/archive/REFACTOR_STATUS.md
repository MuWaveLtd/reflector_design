# Refactor status

**Refactor complete (2026-10-23).** Final full suite on refactor/integration (3f18735): 438 passed, 66 subtests, 0 failed,
400.7 s (base branch: 183 passed, 336 s). Open decision for the user: whether designs/slant_scan/dense_v2.json replaces
dense.json. Remaining follow-ups are in HANDOFF_README.md §6; next work is report/TRADE_STUDY_PLAN.md.

Plan: report/archive/REFACTOR_PLAN.md (v2; §7 wins where it disagrees with §1–6). Integration branch: `refactor/integration`
(from `claude/horn-mm-handoff-2026-10-14` at 0d73ea2). Baseline full suite on the base branch: 183 passed in 336 s
(user PC, reported by the user).

| Task | Branch / worktree | Gate (numbers) | Merged |
|---|---|---|---|
| T0 goldens for every type | refactor/T0 (5d94612), ../rd-T0 | 17 design goldens + export, 22 subtests; 3 passed x 3 runs (56.5 / 57.5 / 57.6 s); `--update` byte-identical twice; old fields 0 mismatches; benchmarks 9 (39.0 s); tolerance baseline N_MC=N_COMBINED=4, seeds 1-3, 2 min 53 s, byte-identical twice. On integration with T1/T3a/T4: 3 passed, 22 subtests, 56.9 s | yes (4262e4a) |
| T1 core.py | refactor/T1 (be4cdb6), ../rd-T1 | test_core 8 passed + 5 subtests (17.1 s); goldens 3 + 9 subtests (28.4 s); benchmarks 9 (40.1 s) | yes (b177f01) |
| T3a Spec envelope + options | refactor/T3a (5ad2bd8), ../rd-T3a | done: test_spec_envelope 10/10 (0.45 s); goldens 3 passed / 9 subtests (26.3 s); benchmarks 9 (38.0 s); test_gui 18 (31.7 s); test_rectenna_panels 10; test_polarisation 7; test_beamdesign 67 (111 s). | yes (c4e0379) |
| T2a offset + fanbeam adapters | refactor/T2a (e0e871c), ../rd-T2a | before/after 6/6 dicts identical (3 designs x keep_profiles), also pure-Python 2/2; core+goldens+benchmarks 20 passed + 27 subtests (141 s); beamdesign/squint/polarisation/panels 86 passed (141 s). offset.py +90/-49, fanbeam +40/-52 | yes (625267f) |
| T2b OG/OC adapter | refactor/T2b (a6db646), ../rd-T2b | before/after 12/12 identical (fixed/movable, refine F/T, keep_profiles, PO diffraction, Zernike map, pure-Python); core 8+5 sub (17.9 s); goldens 3+22 sub (64.8 s); benchmarks 9 (39.8 s); tolerance_hooks 4; adapter_og 1; beamdesign 67 (118.7 s); gui 18; 5 other files 39+5 sub. compare35 OC refine 11.3/11.3 s and 10.6/10.2 s before/after. og.py +118/-114. On integration after merge: core+goldens+tolerance_hooks+adapter_og 16 passed + 27 sub (70.6 s) | yes (0ae4f0a) |
| T2c cassegrain/vertex + shaped | refactor/T2c (1db1fd7), ../rd-T2c | before/after 8/8 identical (4 designs x keep_profiles) + pure-Python; core 8+5 sub (19.0 s); goldens 3+22 sub (59.4 s); benchmarks 9 (40.0 s); beamdesign 67 (128 s); panels+polarisation+cad 23 (35 s). +83/-55 | yes (25e71ca) |
| T2d ring focus | refactor/T2d, ../rd-T2d | before/after 4/4 identical (+ fixed_focus, fixed_feed scratch checks); core+goldens+benchmarks+beamdesign 87 passed + 27 subtests (253 s); ring_focus.py +66/-35 | yes (f2bbc9c) |
| T5 tolerance.py + to_grid | refactor/T5 (bd9705a), ../rd-T5 | same-seed baseline max rel diff 0 over 2322 numbers (NaN/inf match), 161-165 s; grid vs radial on 35 m cassegrain, 5 cases: n=128 rms 0.022 %, least power 0.023 %, in-band 0 cells (all n >= 48 pass; nulls: filled blockage 0.99 %, 1 mm defocus 3.9 %); 30 passed + 37 sub (122.5 s); fixed_sub_study output byte-identical. Best-fit removal off by default (Milligan Sec. 8-7, Eqs. 8-20/8-21). On integration: 31 passed + 37 sub (87.1 s) | yes (ade661b) |
| T2e one scoring/loss/eta path | refactor/T2e (ab24f57), ../rd-T2e | unified_scoring 6+2 sub (1.4 s; on-axis vs Milligan Eq. 2-21 closed form 1e-6..3e-8, Airy (Balanis 12-60) 3.2e-5 of peak, planar cross-solver 2.2e-4); core 8+5 sub (36.6 s); benchmarks 9 unchanged; beamdesign 67; loss budgets bit-identical on all 12 designs. Goldens: 2 required powers move (compare35 cassegrain 78749.0 -> 78748.8 W, -0.00025 %; compare35 ring 222911.2 -> 222911.3 W, +0.00004 %), settings and in-band unchanged, planar identical. Coordinator `--update` on integration identical to T2e's measured file; then goldens+core+unified+tolerance+benchmarks 36 passed + 39 sub (141.4 s) | yes (4310abe + golden update) |
| T2f axisym speed (numba J0 sum) | refactor/T2f (c7ad8a1), ../rd-T2f | profile: em.j0_np 8.2 of 11.8 s; numba kernel, same A&S 9.4.1/9.4.3 J0; compiled vs numpy max rel diff 9.8e-15 (cass, 154,938 points) / 1.5e-14 (ring); compare35 cassegrain 11.5-12.4 s -> 2.0 s, ring 3.1-3.9 s -> 0.67 s (warm); goldens+core+unified+benchmarks+beamdesign 93 passed + 29 sub (203 s). On integration: goldens+axisym_speed+unified 11 passed + 24 sub (56.8 s) | yes (f57f298) |
| T6 designer on adapters + settings_search | refactor/T6 (eba3534), ../rd-T6 | coarse: goldens 3+22 sub exact (52.4 s), core 8+5, benchmarks 9, gui 18, designer_search 2 (31.5 s), 9 other files 124+5 sub. **Dense gate FAILED**: 15 km 0 deg 86.37 kW vs dense.json 59.36 kW (dense scans dx, dz one at a time at 70 mm spacing and misses the walk-free valley). Scratch fix in the walk-free (along, across) frame: all 21 cases 15-17 km within dense.json + 1 % (worst +0.81 % at 15 km 15 deg; 15 km 0 deg 57.80 kW) -> T6b. Dense objective: rank (= least power meeting the target under min_power; 59.40 vs 59.36 kW at dense.json's setting). On integration: goldens+designer_search+core 13 passed + 27 sub (98.0 s) | yes (bfe5b23), dense via T6b |
| T6b dense search in the walk-free frame | refactor/T6b (9dcc1d8), ../rd-T6b | **dense gate passes**: 21/21 cases 15-17 km x 0-30 deg within dense.json + 1 % (worst +0.16 % at 17 km 10 deg; 15 km 0 deg 58.60 kW vs 59.36, old coarse 86.37), ~17 s per case, dense_n 632 (5 mm along). Gains over dense.json come from across offsets up to -17 mm (dense.json searched +-4 mm); dense.json's own point re-scored 59.55 vs 59.36 kW (+0.3 %). Coarse: goldens+core+search+designer_search+tolerance_hooks 30 passed + 27 sub (130 s) | yes (38e82f9) |
| T3b physics options wired | refactor/T3b (6dce409), ../rd-T3b | defaults: goldens 3+22 sub exact; core/benchmarks/beamdesign/gui/horn_mm/spec_envelope 123 passed; physics_options 10 (4.4 s; WC175 fc 3.956 GHz, f/fc 1.466, build sheet guide 44.418 mm, f = (f/D) D, forced sub diameter, infeasible reported not clamped). Guide changes build geometry only (WC175 also passes TM01 at 5.8 GHz: cutoff 5.166 GHz, warned). Coordinator added 2 option goldens: WC175 on compare35 OC (rows identical to OC refine=False, 73996.3 W; guide 17.752 -> 22.209 mm, guide length 24.935 -> 17.726 mm, flare 1041.272 mm unchanged) and 35 m shaped with a 3.5 m sub (388943.2 W, shaped sub 3.877 m, eta 0.8449; equal-blockage 305.2 kW). Existing goldens unchanged. Also fixed horn.use without the guide in pypo_link.py:282, tolerance.py:63 | yes (eddd134 + goldens) |
| T8 one outer design search | refactor/T8 (c11637f), ../rd-T8 | designer.design() before/after on 17 small specs covering all 8 types (horn search incl. OG/OC geometry trials + stage 3, cassegrain prefilter, vertex joint horn, fixed choices, refine): same D, choice and required power, design.json byte-identical (minus elapsed_s) 17/17; goldens+core+designer_search+search+gui+beamdesign+physics_options+outer_search 130 passed + 29 sub (259.2 s). designer.py +66/-179 (~150 lines of per-type stage code deleted); Adapter.choice_space / stage classmethods; uniform describe, psi_main_deg, back_spill_dbi | yes (7065710) |
| T10 docs + validation smoke check | refactor/T10 (62a9dc2), ../rd-T10 | validation_imports 184 passed (3.0-3.3 s; 11 scripts excluded from import with reasons, names still checked); with goldens 187 passed + 24 sub (61.6 s); README example runs. Coordinator fixed validation/beamwidth_benchmark.py's 2-argument clearance patch | yes (c5a23a1) |
| T9 GUI envelope + settings_search | refactor/T9 (1ac576d), ../rd-T9 | test_gui 21 passed (35.7 s; 3 new: envelope limits, 140-case envelope accepted, 62-case alt x offset rejected, invalid inputs 400, old design.json loads); goldens 3+22 sub (54.4 s); 8 endpoints 200; browser pane: envelope form, errors, an 8-case envelope design run end to end, old 5 x 9 design renders, no console errors | yes |
| T7 envelope study + ported scripts | refactor/T7 (3383909), ../rd-T7 | slant_dense_scan on search.dense (least_power): 70 cases vs dense.json worst +0.40 % (16 km 10 deg), 15 km 0 deg 59.36 -> 56.85 kW, 541 s; robust_design retune on search.robust: min retuned margin 0.437 -> 0.487 dB; envelope 10 x 7 = 70 cases at 5.8 GHz / 0.75 dB, both types complete: OC coarse worst 88.68 kW, dense 88.55 kW (24 km 30 deg), 2 cases over 85 kW, 356 s with 4 workers; axisym cassegrain coarse 95.41, dense 95.31 kW, 9 over 85 kW, 34 s; goldens+search+envelope smoke 18 passed + 22 sub (63.3 s). thermal_study.py import broken by T5 -> fixed by the coordinator (old-API wrappers in tolerance_study) | yes (b1eee54) |
| T4 search.py | refactor/T4 (dc60453), ../rd-T4 | done: test_search 10/10 (0.44 s); goldens 3 passed / 9 subtests (31.9 s); benchmarks 9 passed (40.1 s). | yes (0a115b5) |

Integration check after merging T1, T3a, T4 (2026-10-23): test_core + test_search + test_spec_envelope +
test_golden_designs = 31 passed, 14 subtests, 43.1 s. Smoke: core.evaluate with T1's OG prototype adapter and
search.make_search(mode="refine") gives rows identical to offset_gregorian.evaluate(refine=True) on
req_oct8/p1_200W_20m (fixed_focus=False), 1.5 s; with objective="least_power" the 20 m source power is 197.5 W vs
199.7 W under rank (in-band 97.0 % both). T1 merged before T0 at the user's "don't stop"; the extended T0 goldens
are re-run on integration when T0 lands.

Full suite after Waves 0-1 (775ef61): 211 passed, 52 subtests, 23 warnings, 421.8 s (base branch: 183 passed,
336 s; +28 new tests; slower partly because 4 Wave 2 threads ran at the same time).
After merging T2a + T2d (f2bbc9c): core + goldens + benchmarks 20 passed, 27 subtests, 119.3 s.
Note: T2a/T2d return dicts keep their values but `core.evaluate` appends summary keys last (offset: `max_slide` now after
`budget`); ring_focus reorders them back. No caller serialises the whole dict.

Full suite after every code task (269a10c, T0-T9 incl. T2e, T2f, T6b, T3b, T7, T8): 252 passed, 66 subtests, 0 failed,
404.5 s.

Full suite after T5, T2e (golden update), T2f, T6 (ffca3ba): 228 passed, 64 subtests, 0 failed, 396.4 s.

Full suite after Wave 2 (62ee5d9, all six types on core.py): 212 passed, 52 subtests, 0 failed, 365.8 s.

Coordinator fix after T2c (62ee5d9): AxisymField recomputed the slant cell radii for every seed (255 x ~7 ms on the
35 m cassegrain); cached per case in core._cell_radii. compare35 cassegrain evaluate 2.7 s -> 1.5 s (base code
1.6-1.9 s), source powers unchanged; core + goldens + spec_envelope 21 passed + 27 sub (66.1 s).

Interface change in T1 (accepted): `Adapter.row_order` (default metrics, settings, extras) because offset prints
settings first and OG/OC print settings, extras, metrics. The OG adapter must keep settings as (dx, dz) (not the
walk-free (along, across)) for bit-identity, and OG/OC adapters override `centre()` -> (H, 0).

Frozen interface: beamdesign/core.py (docstrings + stubs), commit 72dfaaf. User (2026-10-22): keep going without
pausing between waves; the 3-thread cap is lifted.

## Plan check (2026-10-22, before Wave 0)

Spot-checked every file:line claim the Wave 0 and Wave 1 tasks rely on. All exist and point at the right code;
differences are small:

* `offset_gregorian.py`: the `score` closure is at 724–730 (plan: 726–731); the pattern search is 762–772. Walk-free
  calibration at 717, `sub_move_axis` 628, `aperture_field` 385, `_ray_arrays` 242: correct.
* `offset.py`: the slide loop is 156–166 (plan: 154–174, which includes the row build); 61, 114, 130: correct.
* `robust_design.retune` is 52–67 (plan: 50–65); `slant_dense_scan.py` case construction 45–47 and search 49–61:
  correct; `dense.json` was made with the `least_power` objective (answers §7 blocker 3).
* Correct as stated: `best_setting` common.py:194 (body 201–211), `eval_values` nearfield.py:352, `rank` 493,
  `Spec.cases` spec.py:324, `MAX_CASES` 15/205, `tolerance_study` 56–102, designer.py 16/122/132/138/169/362/376/378/
  396–408, writer.py:283, horn.py 427/445/733, test_golden_designs.py:16–19, server.py:680, app.js:631/969.
* All 13 design folders the goldens and T0 need, and `designs/slant_scan/dense.json`, are tracked in git, so they
  exist in new worktrees.
* Out of date / gaps:
  1. `tests/golden_designs.json` stores only `range_m, source_W, inband_pct` per row. The pure-refactor gate
     (settings exact, row key order exact) needs T0 to add settings and the ordered key list for every type.
  2. The GUI also caps the lists in `LIST_LIMITS` (server.py:681–682: altitudes 30, offsets 60), not only
     `max_cases`; T9 must cover both.
  3. `Case.label` (spec.py:56) has no heading and `Spec` has one `heading_deg`: T3a as planned.
  4. report/PROJECT_INSTRUCTIONS.md §3 writes `git worktree add ../rd-T<id> refactor/T<id>` without `-b`; the
     working command is `git worktree add ../rd-T<id> -b refactor/T<id> refactor/integration`.

## Follow-ups collected from finished tasks

* T7: decide whether designs/slant_scan/dense_v2.json replaces dense.json (user). make_search keeps 64 fields per
  adapter; a cache shared across cases would cut dense OC from ~17 s/case. Axisym dense settles at dz = 7.66 mm from
  19 km up (not verified as a true optimum). Other validation scripts that fail to import for unrelated reasons:
  band25_35_scan (missing folder), polarisation_designs (/home/claude path), po_gain_eirp (argv at import).

* T9: density/efficiency/beamwidth charts stack several angles/headings at one slant range (zig-zag lines); legends
  uncapped for big envelopes; horn-guide mm -> radius conversion not exercised in a real run.

* T6b: search.py's rank objective scores fields without core's per-case aim (fine for OG/OC aimed at (H, 0); wrong
  if the single offset dish ever gets axes). Mode "refine" on OG/OC now steps along/across; no golden pins it.
  Dense across axis over-resolved (3.3 mm). designer.py:520 method text fixed by the coordinator.

* T6: finalise keeps branches for cg.describe's signature, psi_main (psi0 / psie / ring formula) and the offset back
  spill -> proposed Adapter.psi_main_deg, Adapter.back_spill_dbi, uniform describe (T8). Offset/fanbeam declare no
  axes, so refine/dense skip them. Dense finalise on the 35 m OC is ~24 min per 15 km case (mostly maps).

* T2e: exact radii on the 12-panel wing make axisymmetric panel evaluations ~5x slower (compare35 cassegrain golden
  2.2 -> 13.7 s, ring 1.2 -> 4.3 s; 1 m designs unchanged) -> speed task T2f (J0 sum kernel). The guard now uses the
  planar points but no golden uses min_power. cassegrain.prefilter still uses common.aperture_efficiency -> T8.

* T5: in-band gate held as the designer scores it (each field at its own power); at one fixed power counts differ by
  up to ~30 of 11634 cells (band-edge cells). Sub dy/tilts still go through OG hooks (adapters declare only dx, dz).
  offset_cassegrain.py does not re-export `adapter`. core.py docstring still lists to_grid as open -> T10.
  Full-N TOLERANCES.md re-run with --best-fit only if the user asks (best-fit: structure-scale median power ratio
  1.387 -> 1.182 at N=4).

* T2b: test_core's OGAdapter prototype now compares core against core (og.evaluate runs on core) -> remove in T6.
  validation/beamwidth_benchmark.py:40 patches og.clearance_issues with a 2-argument lambda but it is called with 3
  (pre-existing) -> T7/T10 smoke check.

* T0: the golden file now takes ~57 s (plan/instructions say 22-27 s) -> update CLAUDE.md and PROJECT_INSTRUCTIONS.md
  in T10. List/dict row columns (footprint, panels) are checked for presence/order only; finalise sections other than
  rows, HFSS variables and key set are not pinned.

* T4: core hook is (ad, case, best, scored) with rect/spec bound by search.make_search; `dense` scans one axis at a
  time (can miss a valley narrow in two axes); steps are scalar for all axes (per-axis steps needed if tilts join).
* T3a: envelope limits (ranges 20, angles 15, headings 8) are T3a's choice, not the plan's. writer.py:313 and
  offset_fanbeam.py:329 still read the scalar `rectenna_heading_deg` (per-case heading not reflected) -> T6/T9.
  GUI LIST_LIMITS / app.js need the envelope lists -> T9.
