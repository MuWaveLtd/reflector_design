# Optimisers: global focus search, mount re-pointing and continuous horn search (Nov 2026)

Gabriel asked (10 Nov 2026) whether a more general search or optimisation method could design the antennas, then to
implement the recommendation (Claude Doc "Design optimiser options for beamdesign"). Three opt-in additions; the
existing modes (`coarse`, `refine`, `dense`) and every golden are unchanged.

| What | Where | Option |
|---|---|---|
| Global focus search: seeds + Sobol sample of the search box, bounded Nelder-Mead polish on a smooth form of the objective, result picked by the true objective | `search.global_search`, `search.smooth_objective` | `Spec.settings_search = "global"`, `--settings-search global` |
| Mount re-pointing as a third focus axis (aim shift along x at the rectenna, optimised with the sub move) | `core.Repointed` | `Spec.repoint_max_m` (needs `global`), `--repoint-max` |
| Continuous horn search per dish (half-angle, edge taper, flare S) with CMA-ES or Nelder-Mead, warm-started across dishes | `horn_opt`, `designer._optimise_horns` | `Spec.horn_optimiser = "cma" / "nelder" / "auto"`, `horn_opt_budget`; `--horn-optimiser` |

Plus one fix found on the way: `offset_gregorian.aperture_field` re-traces with more rays when a grid cell gets fewer
than 3; a setting that lights almost no rays asked for a 15,000² ray mesh (13 GB, killed by the out-of-memory killer).
The re-trace is now capped at `MESH_MAX = 1001` per side (the 35 m designs use about 200). Goldens unchanged.

## 1. Method

**Why.** `dense` scans each search axis in turn and then runs a pattern search. A valley that is narrow and oblique
to the axes can be stepped over (its own docstring and `best_of_two_starts` say so), and the objectives are flat
where the target is unreachable (`least_power_w` = inf, rank `(0, ...)`), so a local search has no slope there.
The reflector-design literature solves the same problem with a goal-based objective (minimax or one-sided least squares
over per-sample violations; Eltved, Borries & Andersen, EuCAP 2018) and a local optimiser started from several
points, then validates with a higher-fidelity model.

**Smooth objective** (`smooth_objective`, smaller is better). Least power: `log10(least horn W)` where reachable; else
`12 + spread excess` (dB by which the narrowest window holding 80 % of the cells exceeds the 25-40 W/m² band, a
continuous measure). Robust ±δ: `log10(p_min_tol)` else `12 + (2δ - margin)`. It drives the sampling and polish only;
the result is the best by the true objective among the start and the 8 best points, so the rank guard checks and limits
still decide, and the result is never worse than core's best seed.

**Search** (`global_search`). Candidates: core's best seed, the 3 best coarse seeds, the previous two cases' optima and
those scaled by R_prev / R (paraxial focus law: the move that focuses at R grows as about 1/R), and 64 scrambled Sobol
points over the adapter's search box (the walk-free frame for the offset duals). Polish: bounded Nelder-Mead from the
3 best distinct candidates, 60 evaluations each, stopping at the adapter's finest pattern step (1 mm offset duals,
0.4 mm axisymmetric). Robust objectives: first the least-power global search, then a pattern search on the robust
objective from that optimum (the robust valley sits beside it and can be narrower than the sample spacing), both as
seeds.

**Re-pointing** (`core.Repointed`). The setting gains `aim_dx` (m, along x in the beam plane, at the rectenna). The
field of a sub setting is traced once and shared; a re-pointed field adds `aim_dx` to the aim core sets
(`PlanarField.cx`), the same shift `validation/design_review_repoint.py` applied as a post-step (`PlanarField.shifted`).
Rows gain `aim_dx_m`. Planar (offset) types only.

**Horn** (`horn_opt`). The three horn numbers in the box the Spec horn lists span, normalised to [0, 1]³. Merit:
`log10(worst-case required source W)` if every case meets 80 %, else `12 + 0.1 × shortfall (%)`; a horn that cannot be
built scores 32. CMA-ES (population 8, evaluated in parallel on the worker pool) or bounded Nelder-Mead. Each
evaluation is a full design evaluation with the Spec's settings search. In the design search it runs after the grid
stages, from the grid's best horn of each dish and the previous dish's optimum, and replaces the dish's entry when
better.

## 2. Global search against dense

`python -m validation.global_search_bench 4`: 35 m, Phase 3 inputs with `sizing_objective="min_power"`, the design
review's full set (55-75 kft every 5 kft × slant 0/10/20° × headings 0/90°, site 1300 m: 30 cases), each type's default
design (offset Cassegrain: the 14° / 12 dB / S 0.12 / trial 18 baseline), the same design for both searches. 4 workers
on 4 cores; seconds summed over the three slant runs.

| Type | Objective | Worst kW dense | Worst kW global | Mean kW dense / global | Global worse than dense, max | Global better, max | Time dense / global (s) |
|---|---|---|---|---|---|---|---|
| Offset Cassegrain | least power | 182.2 | 148.1 | 83.7 / 80.9 | 0.41 % | 18.7 % | 555 / 107 |
| Offset Cassegrain | robust ±0.25 dB | 256.2 | 210.8 | 122.6 / 114.3 | 0.32 % | 28.1 % | 1602 / 229 |
| Offset Gregorian | least power | 94.3 | 94.3 | 71.5 / 71.5 | 0.82 % | 0.74 % | 282 / 90 |
| Offset Gregorian | robust | 107.4 | 106.6 | 86.4 / 86.2 | 0.34 % | 1.11 % | 823 / 186 |
| Axisymmetric Cassegrain | least power | 107.6 | 107.6 | 82.6 / 82.6 | 0.00 % | 0.29 % | 55 / 26 |
| Axisymmetric Cassegrain | robust | 130.1 | 129.6 | 103.2 / 103.0 | 0.36 % | 1.20 % | 136 / 45 |
| Regular Gregorian | least power | 96.8 | 96.6 | 73.7 / 73.6 | 0.00 % | 0.52 % | 55 / 24 |
| Regular Gregorian | robust | 114.7 | 114.5 | 91.3 / 91.1 | 0.00 % | 0.96 % | 138 / 45 |

Over 240 cases global is never more than 0.82 % above dense and is 4.8× faster in total (3646 → 752 s). The large
gains are the offset Cassegrain's wing-across (heading 90°) cases at 15.5-17 km, where dense's line scans miss an
oblique valley. Check (independent of both searches): a brute-force 5 mm grid over dx 0-500 mm × dz -250-0 mm at
55 kft, 0°, heading 90° gives 149.3 kW at (225, -110) mm; global 148.1 kW at (204, -105) mm; dense 182.2 kW at
(324, -126) mm.

The first robust version (no least-power seed) was up to 40 % worse than dense at heading 0°: it found the
under-focusing valley at dx ≈ +240 mm and missed the narrow over-focusing one at dx ≈ -430 mm. The least-power seed and
the pattern search from it fixed that (0.32 % worst).

Unit tests (`tests/test_global_search.py`): an oblique 2 mm valley that dense misses and global finds; never worse than
the start over 20 random landscapes; bounds; the true objective picks the result; a fixed axis stays; the smooth
objective equals `log10(least_power_w)` / `log10(p_min_tol)` where reachable and the analytic spread excess of a
log-uniform beam (s (k-1)/(n-1) - B) where not; continuation seeds; the re-pointing wrapper.

## 3. Mount re-pointing

Same benchmark with `repoint_max_m = 150` (mode `global_repoint`), worst over the 30 cases:

| Type | Objective | Heading 0° fixed aim / re-pointed | Heading 90° fixed aim / re-pointed |
|---|---|---|---|
| Offset Cassegrain | least power | 87.4 / 87.0 kW | 148.1 / **90.2** kW |
| Offset Cassegrain | robust ±0.25 dB | 92.6 / 92.1 kW | 210.8 / **95.5** kW |
| Offset Gregorian | least power | 91.5 / 91.5 kW | 94.3 / 94.2 kW |
| Offset Gregorian | robust | 106.6 / 96.9 kW | 99.9 / 99.8 kW |

With re-pointing the offset Cassegrain's heading penalty is gone; the worst case moves to the longest range (75 kft,
20°, 22.9 km), where the beam is too wide for the wing whatever the focus. The offset Gregorian walks its beam much
less per sub move: no gain at least power, 10 % on its robust heading-0° worst case. Single worst case (55 kft, 0°): least power 63.2 / 147.5 kW (headings 0 / 90)
fixed aim, 59.1 / 60.7 kW re-pointed (aim 26 m / 79 m); robust 79.4 / 193.2 → 71.2 / 81.4 kW.

**The physics is known.** A sideways subreflector move steers a Cassegrain beam by about K (1 - 1/M) δ / F
(Microwave Journal 1967 classic, "Obtaining Beam-Pointing Accuracy with Cassegrain Antennas"; NRAO memo 25R-006, Ulich
1976: "beam deviations which are only slightly smaller than in the prime focus feed case"). With the 70 m DSN numbers
(f 27.229 m, M 6.84, K 0.82; JPL TDA PR 42-92, 1988) that form gives 0.0147°/cm, their ray-traced 0.01472°/cm.
Antennas that focus with the sub re-point with the mount (GBT local pointing corrections after each focus set).
In our model (35 m OC, ±50 mm moves, R 15.5 and 155 km): 0.86 mrad per 100 mm in x and 2.33 mrad per 100 mm in z (the
offset sub axis is tilted, so the centre-fed formula, 1.2 mrad per 100 mm sideways, is an order-of-magnitude check
only). The direction where the two cancel, 20.3° below x, is the code's walk-free axis (20.5°). The re-pointed solution
of the worst case moves the sub (-300, -112) mm: by those rates a 5.2 mrad walk, 80 m at 15.5 km; the optimiser re-aimed
79 m.

## 4. Continuous horn search

`HORN_OPT_REPOINT_M=150 python -m validation.horn_opt_sweep 4`: offset Cassegrain, geometry trial 18, the corner
ranges (15.5 / 16.5 / 22.9 km) × slant 0/20° × both headings (12 cases), global search with re-pointing. Grid: the design
search's two stages on half-angle 12/15/18° × taper 10/14/18/22 dB at S 0.12, then the other S (0.08, 0.20) and taper
±2 dB (16 designs per dish). Continuous: CMA-ES, 40 evaluations per dish, box 12-20° × 6-22 dB × S 0.05-0.20, from
the better of the grid's best and the previous dish's optimum. Worst source power over the 12 cases:

| Dish | Grid best horn | Grid kW | Continuous best horn | Continuous kW | Gain | Evaluations / time (grid, continuous) |
|---|---|---|---|---|---|---|
| 30 m | 18° / 10 dB / S 0.08 | 111.5 | 18.08° / 12.33 dB / S 0.051 | 110.5 | 0.9 % | 16 / 43, 455 / 806 s |
| 32.5 m | 18° / 10 dB / S 0.08 | 98.7 | 18.57° / 11.95 dB / S 0.055 | 97.5 | 1.1 % | 16 / 47, 447 / 1050 s |
| 35 m | 18° / 10 dB / S 0.08 | 88.7 | 18.09° / 11.24 dB / S 0.050 | 87.4 | 1.4 % | 16 / 46, 446 / 955 s |
| 37.5 m | 18° / 14 dB / S 0.08 | 81.2 | 18.38° / 12.05 dB / S 0.050 | 79.6 | 2.0 % | 16 / 46, 219 / 1019 s |
| 40 m | 15° / 14 dB / S 0.08 | 74.4 | 18.33° / 11.41 dB / S 0.050 | 73.2 | 1.5 % | 16 / 46, 204 / 923 s |

(The first three grid times ran on 2 cores.) The continuous optimum is the same horn at every size, about 18° /
11-12 dB, with the flare at the bottom of the box (S 0.05): the power falls smoothly with dish size, where the grid's
pick jumps between 10 and 14 dB and 15 and 18°. The gain over the grid is small (1-2 %): the merit is flat near the
optimum, and re-pointing matters far more than horn fine-tuning. S 0.05 is the bound of the box; whether a shorter
flare helps further, and whether the analytic horn model holds there, is not checked.

Both best horns of each dish over the full 30-case set (`python -m validation.horn_opt_sweep check`, re-pointing on):

| Dish | Grid horn worst kW (heading 0 / 90) | Continuous horn worst kW (heading 0 / 90) |
|---|---|---|
| 30 m | 111.5 (108.4 / 111.5) | 110.5 (107.6 / 110.5) |
| 32.5 m | 98.7 (95.3 / 98.7) | 97.5 (94.4 / 97.5) |
| 35 m | 88.7 (85.2 / 88.7) | 87.4 (84.0 / 87.4) |
| 37.5 m | 81.1 (77.8 / 81.1) | 79.5 (76.2 / 79.5) |
| 40 m | 74.4 (71.2 / 74.4) | 73.3 (69.7 / 73.3) |

Every case holds 80 % in band; the worst case is 75 kft, 20° slant, heading 90° (22.9 km) for every design, as on the
corners. With re-pointing the 35 m offset Cassegrain needs 87.4 kW worst (least power, knife edge), 3 % over the 85 kW
cap; 37.5 m is the smallest of these under it (79.5 kW). Robust (±0.25 dB) values with the optimised horn are not run.

## 5. Use

```
python -m beamdesign design ... --settings-search global [--repoint-max 150] [--horn-optimiser cma --horn-opt-budget 40]
```
`global` is a drop-in for `dense` (any type, any objective). Re-pointing changes the operating point (the mount aims
off the wing centre by up to the bound); the tolerance and margins tools re-build saved designs without it (they would
need the `aim_dx_m` column). The horn optimiser costs `horn_opt_budget` design evaluations per dish with the settings
search: about 15 min per 35 m dish on 4 cores for 12 cases with re-pointing, so it suits sweeps and final choices, not
every GUI run. `cma` needs the optional `cma` package (`pip install cma`); `auto` falls back to scipy's Nelder-Mead.
