# TSP5 — Re-ranking the top designs on robust power

Follow-up 1 of report/TRADE_RESULTS.md §9. TS4 ranked the designs on the **least** source power per case. TS2's
robust setting needed 25–48 % more power at 15 km 0°. This report re-scores the full 140-case matrix of TS4's top 4
designs plus the offset Cassegrain baseline on **robust** power.

## 1. Method

* **Robust power** (`trade.case_power(objective="robust")`) is `robust.score`'s `p_min_tol_w` with ±0.25 dB, times
  the 0.75 dB feed line. It is the least horn power at which one fixed set of ≥ 80 % of the wing cells stays in
  25–40 W/m² for any common level error within ±0.25 dB. TS2 searches its robust settings on the same quantity
  (`tolerance.robust_power`).
  By construction, robust ≥ least × 10^(0.25/10) = least × 1.059. The window must fit in the band narrowed by
  2 × 0.25 dB (1.54 dB instead of 2.04 dB) and must sit 0.25 dB above the floor.
* **Settings.** The matrix scores the same settings TS4 scored, read from TS4's `matrix.json`:
  * axisymmetric designs: the 301-point 2 mm axial grid;
  * offset duals: the walk-free line, the band, and TS4's least-power optimum for each case.

  It then runs a pattern search for each case under the robust objective (`tolerance.robust_power`), starting from
  that case's best robust setting in the matrix. Steps: `ad.steps()` for the offset duals, 1 mm and 0.4 mm for the
  axial types (`trade.AXIAL_STEPS_M`, the same fallback `search.dense` uses).
  * The axial pattern search is needed. The robust optimum of a Cassegrain is a spike about 1 mm wide. At 15 km 0°,
    the 0.40 / 2 m design needs 114.4 kW on the 2 mm grid alone against 110.0 kW after the search. Grid-only results
    are kept in `designs/trade_robust_gridonly/`.
* **Focusing** is `trade.focusing` on the robust matrix, unchanged: F2 (free move), F1_feas (±50 mm hexapod) and
  F0_feas (fixed sub), with parks chosen by feasible count.
* **Ranking.** As in TS4 (TRADE_STATUS decision 1): the F2 count of cases at or under 85 kW (of 140) first, then the
  F2 worst case.
* **Code.**
  * `beamdesign/trade.py`: `power_matrix(..., objective="robust")`.
  * `validation/trade_robust.py`: the `run`, `identity` and `table` commands.
  * Results: `designs/trade_robust/<key>/{matrix,focusing}.json`, `summary.json` and `identity.json`.

## 2. Results (F2 = free sub move; 140 cases = 15–24 km × 0–30° × headings 0° and 90°)

| Design | Objective | F2 ≤ 85 kW | Worst kW | 15–17 km worst kW | Heading 0: n / worst kW | Heading 90: n / worst kW | F1_feas n / worst kW | F0_feas n | Rank |
|---|---|---|---|---|---|---|---|---|---|
| offset_gregorian_H2 | least | 132 | 93.2 | 88.5 | 67 / 87.5 | 65 / 93.2 | 132 / 93.2 | 100 | 1 |
| | **robust** | **69** | **122.8** | 122.8 | 40 / 118.0 | 29 / 122.8 | 69 / 122.8 | 56 | **2** |
| cassegrain_fd0.40_sub2.0m_H2 | least | 119 | 101.0 | 87.5 | 61 / 95.4 | 58 / 101.0 | 119 / 101.0 | 96 | 2 |
| | **robust** | **61** | **127.0** | 127.0 | 37 / 110.1 | 24 / 127.0 | 61 / 127.0 | 48 | **5** |
| cassegrain_fd0.35_subkildal_H2 | least | 119 | 101.0 | 88.1 | 61 / 95.4 | 58 / 101.0 | 119 / 101.0 | 96 | 3 |
| | **robust** | **62** | **130.1** | 130.1 | 38 / 112.8 | 24 / 130.1 | 62 / 130.1 | 49 | **4** |
| cassegrain_fd0.45_subkildal_H2 | least | 118 | 98.5 | 98.5 | 63 / 91.7 | 55 / 98.5 | 118 / 98.5 | 96 | 4 |
| | **robust** | **63** | **138.5** | 138.5 | 38 / 119.9 | 25 / 138.5 | 63 / 138.5 | 51 | **3** |
| offset_cassegrain_H2 (baseline) | least | 113 | 156.5 | 156.5 | 68 / 88.5 | 45 / 156.5 | 101 / inf | 98 | 5 |
| | **robust** | **78** | **207.9** | 207.9 | 61 / 93.8 | 17 / 207.9 | 51 / inf | 46 | **1** |

Robust-feasible cases at each range (15, 16, … 24 km), out of the 7 slant angles:

| Design | Heading 0 | Heading 90 |
|---|---|---|
| OG H2 | 0 1 2 3 7 7 7 7 6 0 | 0 0 0 0 5 7 7 6 4 0 |
| Cassegrain 0.40 / 2 m | 1 2 3 5 7 7 7 5 0 0 | 0 0 0 0 7 7 6 4 0 0 |
| Cassegrain 0.35 / Kildal | 1 2 3 6 7 7 7 5 0 0 | 0 0 0 0 7 7 6 4 0 0 |
| Cassegrain 0.45 / Kildal | 0 1 2 4 7 7 7 7 3 0 | 0 0 0 0 5 7 6 5 2 0 |
| OC H2 | 7 7 7 7 7 7 7 7 5 0 | 0 0 0 0 0 0 7 6 4 0 |

Ratio of robust to least power (F2, case by case):
* The median is 1.06 for every design except the OC (1.10). That is the 0.25 dB floor: at 21–24 km every design sits
  exactly on it (1.057–1.059).
* At 15–17 km the median is 1.55–1.74 and the maximum is 1.8–2.1 for the OG and the Cassegrains.
* The OC at heading 0 stays at 1.28 median and 1.32 maximum.
* The OC at heading 90 reaches 1.8 at 15–17 km, and 2.6 median / 3.0 maximum at 18–20 km.
* Only 14–17 cases per design are lost purely to the 6 % floor (least power in 80.3–85 kW). The other losses, 35–48
  per design, come from beam shape. To keep a fixed 80 % of cells within the narrowed 1.54 dB band, the sub has to
  move to a flatter, less efficient beam.

No F2 optimum lies on the edge of the search frame (edge = False for all five designs).

## 3. Identity check against `tolerance.operating_settings(objective="robust")`

Cells: the 6 heading-0 TS2 cases (15/20/24 km × 0/30°) at TS2's robust settings (`metrics.json`
`robust_settings_mm`, from `operating_settings`). Each cell is scored three ways:
* **(a)** through `tolerance.Design`'s own field and density path;
* **(b)** through `trade.setting_row(objective="robust")`;
* **(c)** as the robust matrix's F2.

| Check | Result |
|---|---|
| (a) vs (b) | 29 of 30 cells agree within 0.02 %. The outlier is the Cassegrain 0.40 / 2 m at 15 km 0°: (a) is inf, (b) is 109.95 kW. `Design.field` regrids the axisymmetric field (`to_grid`), and at this knife-edge setting the narrowest 80 % window is just over 1.54 dB on that grid. TS2's `common_power` on the same path gives 109.98 kW. |
| (c) vs (b) | F2 is within +0.4 % of the TS2 setting's power in every cell. Largest gaps: OC 15 km 0° 69.84 vs 69.55 kW (+0.4 %) and OC 15 km 30° 60.65 vs 60.44 kW (+0.35 %). The axisymmetric cells match within 0.04 %. In 3 cells F2 is up to 0.1 % lower than TS2. |
| TS4's quoted robust numbers | Reproduced: OG 117.1, Cassegrain 0.40 110.0, Cassegrain 0.35 112.7 and OC 69.5 kW at 15 km 0°. |

Two checks pass:
* **Null / floor test:** no case has robust < least × 1.059. The smallest ratio is 1.056, on the Cassegrains. That
  is only because TS4's least power was evaluated on the 2 mm grid while the robust matrix adds refined settings; the
  axial least-power grid error is therefore ≤ 0.3 %.
* **Synthetic tests** (`tests/test_trade_matrix.py::RobustPowerTest`) pass. They use analytic values for a flat beam
  (robust = lo / d × 10^0.025), a beam spread wider than the narrowed band (robust = inf while the least power is
  finite), and the floor bound on 50 random beams.

## 4. Conclusions

1. **On the trade's own rule (feasible count first), the ranking changes.** The OC baseline moves from 5th to 1st
   (78 of 140) and the OG drops to 2nd (69). The order of the Cassegrains reverses: f/D 0.45 is now first of the
   three, 0.40 / 2 m last.
2. **The OC lead is one-sided, and the OG holds as the balanced leader.**
   * The OC wins on heading 0, where it is feasible at 15–22 km at every angle (61 / 70). That is its known
     short-range robustness (TRADE_RESULTS §5).
   * At heading 90 the OC is robust-feasible only at 21–23 km (17 / 70), and its worst case is 207.9 kW. Its hexapod
     variant F1_feas is infeasible somewhere (worst inf).
   * The OG has the smallest robust worst case (122.8 kW) and the smallest robust worst at 15–17 km, in a 40 / 29
     heading split. Its hexapod still loses nothing (F1_feas = F2).
   * Under a worst-case rule, or with a requirement on both headings, the OG stays first and the OC drops to last.
3. **No design meets the target with a ±0.25 dB margin anywhere near the whole envelope.**
   * At most 78 of 140 cases are robust-feasible (least power gave up to 132).
   * Heading 90 is robust-infeasible at 15–18 km for every design.
   * The 85 kW cap with a ±0.25 dB margin is incompatible with the 15–17 km end of the envelope, except for the OC at
     heading 0.
   * The requirement (band, margin, cap or range) needs a decision before the ranking is final. Robust power at
     least changes the picture from "OG clearly first" to "OG first on balance; the OC wins only at heading 0".
4. **Fixed sub (F0_feas)** gives 46–56 robust-feasible cases. A sub mechanism is still required.

## 5. Surprises and caveats

* **The Cassegrain's robust optimum is a ~1 mm spike** in axial sub position, and the 2 mm grid misses it by up to
  4 %. The refine fixed that, but it also means the robust setting needs about 0.1 mm axial positioning (TS2's
  actuator metric should be read at the robust setting).
* **OC at heading 90: robust power is up to 3× the least power at 18–20 km.** TS4's band (25 mm × 12.5 mm) was built
  around the least-power valleys. The robust valleys there may lie off the band, so the OC heading-90 robust numbers
  are upper bounds. The identity check covers heading 0 only. A dense 2-D robust scan of a few OC heading-90 cases
  (e.g. `operating_settings` on a heading-90 Design) would settle it before the OC is dropped.
* `p_min_tol` (one fixed cell set) is stricter than TS2's `common_power` (the in-band cells may change with the
  error). The two agree to 0.05 % at the TS2 cells, except where `p_min_tol` is on a knife edge (§3).

## 6. Runtime (shared PC, 3 workers, 5–6 other jobs running)

| Matrix | Settings | Wall time |
|---|---|---|
| Cassegrain ×3, with axial refine | 322–327 | 123–174 s each (grid-only first pass 156–308 s) |
| OG H2 | 2511 (2484 + 27 refined) | 5658 s (refine 201 s) |
| OC H2 | 3762 (3717 + 45 refined) | 7979 s (refine 209 s) |
| Identity check (30 cells) | | about 2 min |

The offset matrices ran at about 0.4 core per worker because the CPU was oversubscribed. At TS4's CPU share they would
take about 1500 s (OG) and 2200 s (OC) with 3 workers.
