# TSP7 — Dense 2-D robust scan of the heading-90 cases

Follow-up of report/TRADE_ROBUST.md §5. TSP5 scored robust power on TS4's settings: the walk-free line, a
25 × 12.5 mm band about it, and the least-power optima. It then ran a pattern search from the best of those. At
heading 90 the offset Cassegrain needed up to 3× its least power, so its robust valleys might lie off that band.
TSP5's OC heading-90 numbers were therefore possibly only upper bounds. This scan checks them over the **whole**
walk-free frame.

## 1. Method

* **Designs.** OC H2 (35 m, choice [14, 12, 0.12, 18]) and, for comparison, OG H2 (choice [20, 14, 0.05]). Both are
  rebuilt from TS4's `design.json` with `trade.build` (5.8 GHz and 0.75 dB as saved).
* **Cases.** 15 / 18 / 20 km × 0° / 30° slant, wing heading 90° (6 per design).
* **Objective.** `trade.setting_row(objective="robust")` gives `robust.score` `p_min_tol_w` at ±0.25 dB × the
  0.75 dB feed line. That is the same code path as TSP5's matrix, and the scan reproduces TSP5's F2 at TSP5's settings
  exactly.
* **Search.** All steps are in the walk-free frame (along, across) and cover the full `ad.search_axes` bounds: OC
  along −525…+2625 mm, across ±1050 mm; OG along −350…+1750 mm, across ±700 mm.
  1. A coarse grid at 25 mm: 10 795 settings (OC) and 4 845 (OG). Every case is scored at every setting.
  2. For each case, refine centres: the 5 best grid points at least 75 mm apart, plus TSP5's robust F2 setting and
     TS4's least-power F2 setting.
  3. Around each centre, a 5 mm grid over ±25 mm, then a 1 mm grid over ±6 mm around the best point of that.
* **Convergence check.** The whole procedure was repeated with a 12.5 mm coarse grid (42 757 / 19 097 settings).
* **Code.** `validation/trade_robust_h90.py` (`run`, `spread`, `table`). Results are in
  `designs/trade_robust_h90/<key>_{25,12.5}mm.json` (gitignored). Each file holds the full coarse map.

## 2. Results

Robust source power in kW. "Scan" is the 25 mm run. u is (along, across) in the walk-free frame, in mm. The setting is
the sub move (dx, dz) in mm.

| Design | Case | Least (TS4) | TSP5 robust F2 | Scan robust | Δ vs TSP5 | 12.5 mm run | u (mm) | Setting dx, dz (mm) | ≤ 85 kW |
|---|---|---|---|---|---|---|---|---|---|
| OC H2 | 15 km 0° | 136.36 | 168.89 | 168.55 | −0.2 % | 168.50 | 280.0, −35.4 | 249.8, −131.3 | no |
| | 15 km 30° | 156.51 | 194.23 | 194.23 | 0.0 % | 194.23 | 272.9, −36.4 | 242.9, −129.8 | no |
| | 18 km 0° | 56.66 | 171.89 | 171.53 | −0.2 % | 171.51 | 262.8, −24.9 | 237.4, −115.5 | no |
| | 18 km 30° | 65.42 | 197.79 | 196.58 | −0.6 % | 196.35 | 260.0, −25.0 | 234.7, −114.6 | no |
| | 20 km 0° | 63.99 | 89.40 | 89.40 | 0.0 % | 89.40 | 116.9, 0.0 | 109.5, −41.0 | no |
| | 20 km 30° | 73.89 | 103.23 | 103.23 | 0.0 % | 103.23 | 116.9, 0.0 | 109.5, −41.0 | no |
| OG H2 | 15 km 0° | 76.64 | 106.33 | 106.33 | 0.0 % | 106.33 | 71.9, −1.2 | 44.5, −56.5 | no |
| | 15 km 30° | 88.49 | 122.78 | 122.78 | 0.0 % | 122.77 | 71.9, −1.2 | 44.5, −56.5 | no |
| | 18 km 0° | 55.13 | 90.19 | 89.31 | −1.0 % | 89.31 | 45.0, −1.1 | 27.5, −35.6 | no |
| | 18 km 30° | 63.66 | 104.14 | 103.12 | −1.0 % | 103.12 | 45.0, −1.1 | 27.5, −35.6 | no |
| | 20 km 0° | 62.48 | 66.19 | 66.19 | 0.0 % | 66.19 | −26.0, 1.1 | −15.6, 20.9 | yes (as in TSP5) |
| | 20 km 30° | 72.15 | 76.42 | 76.42 | 0.0 % | 76.42 | −26.0, 1.1 | −15.6, 20.9 | yes (as in TSP5) |

* **Agreement with TSP5.** The full-frame scan improves on TSP5 by at most 1.0 % (OG at 18 km) and 0.6 % (OC). In
  every case the global optimum lies in the valley TSP5 had already found, within 15 mm of TSP5's setting.
* **Other valleys.** The other local minima of the coarse map are all higher after refinement:
  * OC: 170–275 kW at 15–18 km and 103–209 kW at 20 km (e.g. along ≈ 320–470 mm, or along ≈ −515 mm at 20 km).
  * OG: a second valley at along ≈ −110…−145 mm, 3–6 % above the optimum at 15–18 km.
* **Edges.** No optimum lies on the frame edge.
* **Grid convergence.** Halving the coarse step to 12.5 mm changes the refined optimum by ≤ 0.12 %. At 25 mm the
  coarse grid alone is 2–9 % above the refined value, which is why the refinement is needed.

### Mechanism (`spread` command)

`robust.score` `spread_db` is the narrowest dB window that holds 80 % of the wing cells.

* **At the least-power setting**, the beam fills the whole 2.04 dB band at 15 km (2.02–2.04 dB) and at 18 km
  (1.91–1.96 dB).
* **Robust power needs ≤ 1.54 dB** (the band narrowed by 2 × 0.25 dB). Every robust optimum sits exactly at
  1.53–1.54 dB. The sub must move to a flatter beam, and the efficiency lost doing so is the robust/least ratio.
* **At 20 km** the OG's least-power beam already has a 1.53 dB spread, so its robust power is just the 6 % floor
  (×1.059). The OC's has 1.58 dB, so its robust power is ×1.40.
* **At 18 km the OC pays ×3.0.** Its least-power setting (u ≈ −101 mm along, 0 across) is robust-infeasible
  everywhere within ±31 mm of it. The robust optimum is far away, at 260 mm along / −25 mm across. That is the same
  over-focused region the 15 km cases use, and it flattens the beam across the span at a large cost in efficiency.

## 3. Conclusions

1. **TSP5's OC heading-90 robust numbers are not upper bounds in any material sense.** The dense full-frame scan
   lowers them by at most 0.6 %. The 3× robust/least ratio at 18–20 km is real: it comes from beam shape (the 1.54 dB
   spread limit), not from a search that missed a valley.
2. **No heading-90 case changes feasibility.** The OC stays infeasible at 15, 18 and 20 km (best 89.4 kW, at 20 km
   0°). The OG keeps its 2 feasible cases at 20 km and stays infeasible at 15–18 km (89.3 kW at 18 km 0°, 1.0 % lower
   than TSP5 but still 5 % over the cap).
3. **TSP5's robust ranking stands.** The changes are ≤ 1 % and no case crosses the 85 kW cap. The feasible counts
   are therefore unchanged:
   * OC first on feasible count (78 / 140), OG second (69 / 140).
   * The caveats in TRADE_ROBUST §4 also stand. The OC lead comes entirely from heading 0, and at heading 90 it is
     feasible only at 21–23 km. At the scanned cases its robust power is 1.35–1.9× the OG's.
   * Under a worst-case rule, or with a requirement on both headings, the OG is still the leader.
   * The OC heading-90 deficit is now confirmed rather than possibly a search artefact. Dropping the OC on that
     ground is safe.

## 4. Runtime (shared PC, 6 workers, one other job)

| Run | OC H2 | OG H2 |
|---|---|---|
| 25 mm coarse grid | 116 s (10 795 settings) | 51 s (4 845) |
| 25 mm grid + refine (total) | 190 s (17 755 settings) | 99 s (9 589) |
| 12.5 mm grid + refine (total) | 482 s (50 191 settings) | 182 s (24 379) |

One setting scored at 6 cases takes about 40 ms on one core.
