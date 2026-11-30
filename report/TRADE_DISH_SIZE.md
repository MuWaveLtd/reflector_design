# Trade study: dish-size check on the leader (TSP1)

Plan item: report/TRADE_STUDY_PLAN.md §1, "35 m for all; ±5 m check on the winner". Runner:
`validation/trade_dish_size.py`; results in `designs/trade_dish_size/D<D>/` (gitignored).

## Method

Leader from TS4 screening: offset Gregorian, H2 dual-mode horn, choice [θ0 20°, taper 14 dB, S 0.05] at 35 m
(132/140 under 85 kW, worst 93.2 kW). Each diameter D runs the same steps as `validation/trade_study.py` with the same
inputs: 5.8 GHz, 0.75 dB feed line, WC175 guide (radius 0.022209 m), main 0.5 / sub 0.3 mm rms, 140 cases
(15–24 km × 0–30° × headings 0/90°), `trade.power_matrix` (walk-free line + band + per-case refine) and `trade.focusing`.
The offset-Gregorian geometry scales with D (clearance and sub are set as fractions of D).

1. **fixed**: the 35 m horn choice at D.
2. **search**: the designer's horn search at D (`trade_study.horn_search`, 12 screening cases, the same grids:
   θ0 20/26/32/38°, taper 10–22 dB, S 0.05/0.08/0.12). If its best choice has a different θ0 or taper, that choice
   also gets a matrix. Only the top choice is re-scored, not the runner's top 3: S changes the 35 m result by less
   than 1.3 %.
3. **fairness at 35 m**: the horns chosen at 37.5 and 40 m, run at 35 m.

Identity check (`trade_dish_size check`): at D = 35 m the script's spec and build reproduce two rows of the TS4 matrix
(140 cases each) exactly (max relative difference 0).

## Results (F2 = free sub move; cap 85 kW; 140 cases)

| D (m) | Horn [θ0, taper dB, S] | Source | Feasible /140 | Worst kW (case) | 15–17 km worst kW | Heading 0: feas / worst kW | Heading 90: feas / worst kW | 15–17 km h0 / h90 kW | F1_feas /140 (park mm) | F0_feas /140 |
|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 20, 14, 0.05 | fixed | 89 | 119.0 (24 km / 30° / h90) | 71.5 | 46 / 113.6 | 43 / 119.0 | 65.0 / 71.5 | 89 (-47.1, 58.4) | 89 |
| 30 | 20, 10, 0.05 | search | 89 | 118.0 (24 / 30 / h90) | 77.7 | 46 / 112.3 | 43 / 118.0 | 70.8 / 77.7 | 89 (-21.9, 27.3) | 79 |
| 35 | 20, 14, 0.05 | TS4 | 132 | 93.2 (24 / 30 / h90) | 88.5 | 67 / 87.5 | 65 / 93.2 | 85.7 / 88.5 | 132 (-3.2, 3.9) | 100 |
| 35 | 20, 18, 0.08 | fairness | 125 | 98.1 (24 / 30 / h90) | 75.4 | 64 / 92.6 | 61 / 98.1 | 70.2 / 75.4 | 125 | 103 |
| 35 | 20, 22, 0.08 | fairness | 111 | 104.6 (24 / 30 / h90) | 67.8 | 57 / 99.2 | 54 / 104.6 | 60.8 / 67.8 | 111 (-25.3, 31.0) | 100 |
| 37.5 | 20, 14, 0.05 | fixed | 130 | 94.2 (15 / 30 / h90) | 94.2 | 64 / 91.1 | 66 / 94.2 | 91.1 / 94.2 | 130 (0, 0) | 94 |
| 37.5 | 20, 18, 0.08 | search | **139** | 88.3 (24 / 30 / h90) | 81.0 | 70 / 82.6 | 69 / 88.3 | 76.7 / 81.0 | 139 (-6.3, 7.7) | 102 |
| 40 | 20, 14, 0.05 | fixed | 120 | 95.8 (15 / 30 / h90) | 95.8 | 59 / 91.5 | 61 / 95.8 | 91.5 / 95.8 | 120 (-0.5, 0.6) | 84 |
| 40 | 20, 22, 0.08 | search | **139** | **85.3** (24 / 30 / h90) | 77.0 | 70 / 79.5 | 69 / 85.3 | 71.6 / 77.0 | 139 (-6.9, 8.4) | 101 |

F1 (hexapod ±50 mm around one park) equals F2 at every D. F0 (fixed sub) is far worse at every D (79–103/140); its
worst case is infinite (target not reachable) for most rows.

Horn-search rows (12 cases, coarse): 30 m best [20, 10, 0.05] 121.8 kW (3/12); 37.5 m [20, 18, 0.08] 94.8 kW (8/12);
40 m [20, 22, 0.08] 92.2 kW (9/12); 35 m (TS4) [20, 14, 0.05].

Infeasible F2 cases:
* 30 m: 51 cases, every one at ≥ 20 km (all of 22–24 km). The dish is too small for the long-range gain.
* 35 m (14 dB): 8 cases at the long-range, high-slant corner.
* 37.5 / 40 m with the 14 dB horn: 10 / 20 cases, all at 15–17 km. The beam is too narrow at short range.
* 37.5 / 40 m with the re-searched horn: only 24 km / 30° / heading 90 (88.3 / 85.25 kW; 40 m misses the cap by 0.3 %).

## Conclusion

* **Best D: 40 m** (re-searched horn [20°, 22 dB, 0.08]): 139/140 feasible, worst 85.3 kW, 15–17 km worst
  77.0 kW. 37.5 m is close: 139/140, worst 88.3 kW.
* 30 m is clearly worse (89/140): it fails all long-range cases.
* The gain needs the horn to change with D. A larger dish with a heavier edge taper keeps the short-range spot as wide
  as the 35 m design and adds long-range gain. At a fixed 14 dB horn, 37.5 and 40 m lose at 15–17 km (130 and
  120/140). At 35 m the heavier tapers are worse (14 dB 132 > 18 dB 125 > 22 dB 111), so a horn change alone does not
  give the gain. Dish size and taper together do.
* The improvement is monotone up to 40 m (worst-case 93.2 → 88.3 → 85.3 kW), and the 40 m horn sits on two
  search-grid edges (θ0 20° = minimum, taper 22 dB = maximum). The optimum may lie above 40 m and outside the horn
  grid. Going past ±5 m is plan §8 decision 2, which is the user's call.

## Runtimes (3 workers; the PC was shared with 3–4 other jobs for most runs)

| Run | Matrix settings | Wall time |
|---|---|---|
| 30 m fixed | 2129 | 5361 s (heavily loaded PC) |
| 30 m horn search + search matrix | 2131 | 246 s + 1016 s |
| 40 m fixed | 2853 | 922 s |
| 40 m horn search + search matrix | 2844 | 102 s + 648 s |
| 37.5 m fixed | 2668 | 6460 s (loaded) |
| 37.5 m horn search + search matrix | 2665 | 609 s + 5257 s (loaded) |
| 35 m [20, 22, 0.08] | 2482 | 2770 s |
| 35 m [20, 18, 0.08] | 2483 | 910 s |

On a quiet PC a 140-case matrix takes ~650–950 s with 3 workers.

## Limits

* Screening model only (GO + Fresnel, analytic horn). The 37.5/40 m designs have not had the TS2 pointing, surface or
  actuator metrics, the TS3 physical metrics, or a PO check.
* Only the top horn-search choice is re-scored at each D, not the top 3, and 32.5 m was not run because 30 m is clearly
  worse.
* Container deployability of a 37.5–40 m dish was not assessed.
