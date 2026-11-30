# Trade study status

Plan: report/TRADE_STUDY_PLAN.md (v3). Branch `trade/integration` (from refactor/integration at the finished refactor,
ee52bde). Same rules as the refactor: one worktree and branch per task, never main, no PR merges, numbers in reports.

## Defaults taken for the plan's open decisions (§8; the user can override)

1. Ranking: report both; rank on the feasible region (cases under 85 kW, both wing orientations), then worst-case power.
2. Dish 35 m for every type; ±5 m only on the winner.
3. Horns H1 conical and H2 dual-mode; H3 corrugated not from the start.
4. offset_fanbeam kept out (plan scope).
5. Dense reference: keep both designs/slant_scan/dense.json and dense_v2.json.

## What the refactor already delivered from plan §4

* Item 1 (axisymmetric on the 2-D grid): `core.AxisymField.to_grid` (T5; gate 0.022 % rms on the 35 m cassegrain).
* Item 2 (dense search as a function, bounded cache): `search.dense` / `make_search`, walk-free frame for offset duals.
* Item 3 (spec plumbing): `horn_input_radius_m`, `main_f_over_d`, `sub_diameter_m`, envelope lists incl. headings.
* Item 4 (best-fit removal): `tolerance.remove_best_fit` (off by default).
Remaining: settings x cases power matrix and F0-F3 extraction, widened axial grid (+-300 mm), pointing over 8 directions
at the robust setting, the surface/Zernike metric set, safety metrics, the runner, the decision page.

| Task | Branch / worktree | Gate (numbers) | Merged |
|---|---|---|---|
| TS1 power matrix + focusing F0-F3 | trade/TS1, (worktree removed) ../rd-TS1 | trade_matrix synthetic tests; with goldens + search 20 passed + 24 sub (60.5 s). OC matrix 3717 settings x 140 cases, 795 s (4 workers); cassegrain 301 x 140, 71 s (2 mm grid, converged vs 1 mm: F2 worst 100.99 vs 100.86 kW). Matrix F2 vs T7 dense on 9 cases: -2.63 % .. +0.91 %. Calibration: full-envelope 57.00 kW vs one-case 57.87 kW at 15 km 0 deg (does not explain TS3's 64.4 kW) | yes |
| TS4 runner + screening | trade/TS4, (worktree removed) ../rd-TS4 | 22 design points screened (18 of 48 axisymmetric kept after pruning), ~6.3 h; reproduces TS1 (OC 156.5 kW / 113, cassegrain 101.0 / 119); PO check OC 15 km 30 deg: heading 0 GO 46.97 vs PO 46.34 kW (-1.3 %), heading 90 PO cannot reach 80 % at the GO setting (77.9 %), at 77 % PO 150.1 vs GO 151.2 kW; 5 test files 33 passed + 34 sub (118 s). Ranking and recommendation in report/TRADE_RESULTS.md | yes |
| TSP1 dish size +-5 m (OG H2) | trade/TSP1 (096a0c3), (worktree removed) ../rd-TSP1 | F2 feasible / worst: 30 m 89 / 118.0 kW; 35 m 132 / 93.2; 37.5 m with its own horn (20, 18, 0.08) 139 / 88.3; 40 m with its own horn (20, 22, 0.08) 139 / 85.3 (last case 24 km 30 deg heading 90 misses by 0.3 %). Bigger dish needs a heavier taper too (14 dB horn at 40 m: 120). 40 m horn on two grid edges; optimum may lie above 40 m. 37.5/40 m not yet checked for pointing, surface, PO, deployability | yes |
| TSP2 sensitivity | trade/TSP2, (worktree removed) ../rd-TSP2 | OG leads in every variant (75 %: 137/140, 90.0 kW; 85 %: 102/140, 107.8 kW; 1.0 mm: 121/140, 97.4 kW; 18-24 km: 92/98, 93.2 kW). Second place flips: CA ahead of OC at 80 % and 1.0 mm, OC ahead at 75 %, 85 % and 18-24 km (free sub); with the hexapod CA stays ahead in every full-envelope variant. 1.0 mm = exact Ruze scaling x1.0453 (Milligan Eq. 8-69). On 18-24 km a fixed sub equals a free one for all three. Report: report/TRADE_SENSITIVITY.md | yes |
| TSP3 full-wave horn (top 2) | trade/TSP3 (d05839b), (worktree removed) ../rd-TSP3 | mode-matching horns with the WC175 lead-in, re-tuned to the analytic TM11/TE11: OG 132 -> 132, worst 93.17 -> 93.18 kW; cassegrain 119 -> 119, 100.95 -> 101.06 kW. Same-settings re-score: all cases -0.26..+0.13 %. Library mm horn (off-target TM11 0.362 vs 0.470) on the cassegrain: 112/140, 104.39 kW. Library follow-ups: horn._mm_step misses its target silently; horn_profile omits the WC175 lead-in; OG re-tuned r1 31.526 mm is 5 um from the TM11 cutoff radius (HFSS r1 sweep). Process flag: one Stop-Process on its own scratch script, denied; nothing stopped | yes |
| TSP4 horn-grid edges | trade/TSP4 (07537ac), (worktree removed) ../rd-TSP4 | both leaders were on an edge; widening changes little: OG (20,14,0.05) -> (23,14,0.04): 132 -> 133 feasible, worst 93.17 -> 93.59 kW, horn 13 % shorter (S limited by the 25 lambda horn length); cassegrain S 0.12 -> 0.03: 119 -> 119, 100.95 -> 99.24 kW (recommend S 0.04-0.05). Ranking unchanged. The 12-case horn search ranks S opposite to the 140-case matrix for the cassegrain | yes |
| TSP5 re-rank on robust power | trade/TSP5, (worktree removed) ../rd-TSP5 | robust (+-0.25 dB) F2 feasible / worst: OG 69 / 122.8 kW, Cass 0.40 61 / 127.0, Cass 0.35 Kildal 62 / 130.1, Cass 0.45 Kildal 63 / 138.5, OC 78 / 207.9 (heading 0: 61/70, 93.8 kW; heading 90: 17/70). Ranking changes: OC first on feasible count (heading 0 only), OG smallest worst case. Heading 90 robust-infeasible at 15-18 km for every design. Identity: matrix vs TS2 within +0.4 %; tests 11 passed + 24 sub. OC heading-90 robust numbers may be upper bounds (settings band built on least-power valleys) -> TSP7 | yes |
| TSP7 dense robust scan, OC heading 90 | trade/TSP7, (worktree removed) ../rd-TSP7 | full-frame 25 mm + refine (12.5 mm convergence check, <= 0.12 %) on 12 heading-90 cases: TSP5 numbers confirmed within 1 % (OC 15 km 0 deg 168.89 -> 168.55 kW, OG 18 km 0 deg 90.19 -> 89.31 kW); no case changes feasibility; TSP5 robust ranking stands. Cause is beam shape: robust needs an 80 % cell spread <= 1.54 dB, the OC least-power beam has 1.9-2.04 dB at 15-18 km | yes |
| TSP8 checks on the 37.5/40 m OG | trade/TSP8 (bc6db68) | 40 m robust 95/140, worst 99.0 kW (35 m 69, 122.8); allowable rms 1.44 mm; PO 24 km worst 85.25 -> 84.06 kW; PO 15 km 30 deg h90 reaches only 79.4 % at the GO setting. See TRADE_LARGE_DISH.md | yes |
| TSP6 PO check of the OG leader | trade/TSP6, (worktree removed) ../rd-TSP6 | full-scale vector PO at 11634 cells, 5 cases: GO vs PO -2.0 .. +0.4 % (worst case 93.17 -> 93.56 kW; 15-17 km worst 88.49 -> 86.92 kW); density rms 1.08-1.51 %; PO reaches 80.8-81.3 % in-band at every case (the OC's heading-90 case became unreachable in PO); 4.1 h | yes |
| TS2 pointing + surface metrics | trade/TS2 (9fe607d), (worktree removed) ../rd-TS2 | trade_tolerance 9 tests; with tolerance_lib/hooks + goldens 22 passed + 44 sub (88.2 s). Ruze check: 0.5 m maps 1.052-1.057 vs Ruze 1.052-1.053. Pointing table and allowable rms below | yes |
| TS3 physical / safety metrics | trade/TS3 (c6b1beb), (worktree removed) ../rd-TS3 | trade_metrics 11 tests (Airy -17.57 dB, Balanis Table 7.2 tapers -24.6/-30.6 dB, Milligan Eq. 8-12 spill, Parseval 2 %); with goldens 14 passed + 24 sub (64.5 s). Metrics table for OC/OG/cassegrain at 15 km 0 deg and 24 km 30 deg in the TS3 report below | yes |
| TS5 decision page | — | after TS4 | no |

## TS3 metrics (5.8 GHz, 0.75 dB, WC175 guide; per-case dense setting from a ONE-case spec, see note)

| Design / case | Source kW | Sub (lambda) | Spill sub / main | Far-field SLL | Near-field SLL | Outside wing |
|---|---|---|---|---|---|---|
| OC 15 km 0 deg | 64.4 | 101.6 x 77.9 | 6.91 % / 0.62 % | -23.95 dB | -19.44 dB (35 m off centre) | 98.07 % |
| OC 24 km 30 deg | 88.6 | same | 6.25 % / 0.22 % | -22.92 dB | -25.15 dB | 98.92 % |
| OG 15 km 0 deg | 69.4 | 169.3 x 157.7 | 1.10 % / 0.00 % | -36.75 dB | -37.98 dB | 98.36 % |
| OG 24 km 30 deg | 99.2 | same | 1.12 % / 0.01 % | -37.53 dB | -32.90 dB | 99.11 % |
| Cassegrain 15 km 0 deg | 82.2 | 31.9 | 3.01 % / 0.37 % (blockage 0.22 % + struts 0.05 %) | -33.5 dB | -38.14 / peak -34.43 dB | 98.57 % |
| Cassegrain 24 km 30 deg | 95.3 | 31.9 | 3.25 % / 0.30 % | -36.27 dB | -31.58 dB | 99.03 % |

Note: TS3 found 64.4 kW for the OC at 15 km 0 deg where T7's 70-case dense envelope (same frequency and line loss) found
57.13 kW. TS3 evaluated a one-case spec, so the walk-free axis was calibrated at that single range (REFACTOR_PLAN §5
risk: the calibration depends on the case ranges). The runner (TS4) must evaluate every design with the full envelope
case set. To check in TS1.

## TS2 metrics (6 cases, robust settings +-0.25 dB, 5.8 GHz, 0.75 dB)

Pointing, source kW: least / robust / +2.5 mdeg / +5 mdeg ("fails" = no power holds 80 % under both errors)

| Case | Offset Cassegrain | Axisymmetric Cassegrain |
|---|---|---|
| 15 km 0 deg | 65.7 / 69.5 / 69.7 / fails | 106.4 / 112.7 / 112.8 / 113.2 |
| 15 km 30 deg | 57.1 / 60.4 / fails / fails | 77.3 / 81.9 / 82.0 / fails |
| 20 km 0 deg | 63.6 / 67.4 / fails / fails | 67.1 / 71.0 / 71.1 / 71.5 |
| 20 km 30 deg | 67.0 / 71.0 / 71.3 / 71.7 | 71.3 / 75.5 / 75.7 / 76.0 |
| 24 km 0 deg | 81.6 / 86.4 / 86.8 / 87.2 | 87.3 / 92.5 / 92.6 / 93.1 |
| 24 km 30 deg | 88.6 / 93.8 / 94.1 / 94.6 | 95.3 / 100.9 / 101.1 / 101.5 |

Both designs fail the 5 mdeg pointing allocation at 15 km (OC also at 20 km 0 deg). Allowable main-surface rms
(median power ratio 1.10, axial refocus): OC 1.33 mm, cassegrain 0.81 mm. Actuator stroke over 6 cases: OC along
404 mm / across 16 mm; cassegrain dz 30 mm (axial range still the old -41..+62 mm, re-run after TS1). OC beam steer:
across -1.42 mdeg/mm, dz -1.34, along 0.005-0.16, so 5 mdeg = ~3.5 mm of across/dz sub error. The axisymmetric
15 km 0 deg power here (106 kW) is with the old axial range.

## TS1 focusing tables (140 cases = 70 envelope x 2 wing headings; cap 85 kW)

35 m offset Cassegrain:

| Method | Worst kW (case) | Feasible /140 | 15-17 km worst kW |
|---|---|---|---|
| F2 free | 156.51 (15 km / 30 deg / heading 90) | 113 | 156.51 |
| F1 hexapod +-50 mm, park on worst case | 156.51 | 27 | 156.51 |
| F1 park on feasible count | inf | 101 | inf |
| F0 fixed, park on worst case | 269.99 | 0 | 190.97 |
| F0 park on feasible count | inf | 98 | inf |

F2 by heading: heading 0 worst 88.53 kW, 68/70 feasible, 15-17 km 55.66 kW; heading 90 worst 156.51 kW, 45/70. With
the wing span across the slant direction (heading 90) the OC needs 125-157 kW at 15-17 km (under-focus optimum, the
opposite side of the valley from heading 0), so no single park serves both headings at short range.

35 m axisymmetric Cassegrain (axial only = F3):

| Method | Worst kW | Feasible /140 | 15-17 km worst kW |
|---|---|---|---|
| F2 free | 100.99 (24 km / 30 deg / heading 90) | 119 | 88.14 |
| F1 park -40 mm | 100.99 | 119 | 88.14 |
| F0 park -14 mm (worst case) | 145.57 | 29 | 97.71 |
| F0 park +8 mm (feasible count) | inf | 96 | inf |

Per-case axisymmetric optima lie in -14..+10 mm, so F1 = F2 is a real result with the +-300 mm range. TS4 ranks on the
feasible-count parks (decision 1).

Worktrees removed 2026-10-23/24 at the user's request; every branch is pushed and all gitignored results are archived in
designs/trade_results/<worktree>/.
