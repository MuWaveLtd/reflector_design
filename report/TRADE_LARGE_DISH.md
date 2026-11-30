# Finalist checks on the 37.5 m and 40 m offset Gregorians (TSP8)

TSP1 (report/TRADE_DISH_SIZE.md) found that the offset Gregorian H2 reaches 139/140 feasible cases at 37.5 m (horn
[20°, 18 dB, 0.08]) and at 40 m (horn [20°, 22 dB, 0.08]), against 132/140 for the 35 m leader. Those two designs had
only the screening matrix. This report runs on them the checks the 35 m OG had: TS2 / TS3 metrics (TS4), the
robust power matrix (TSP5) and a full-scale PO check (TSP6). It informs the open question of whether the dish may
exceed 35 m (plan §8 decision 2). The container itself is not assessed.

## Method

Runner: `validation/trade_finalists_large.py`; results in `designs/trade_large/D<D>/` (gitignored).

* **Inputs.** `setup` copies TSP1's matrix and focusing (`D:\rd-TSP1\designs\trade_dish_size\D<D>\search\`) and
  writes a `design.json` with the runner's spec (`trade_study.spec_dict`, D set: 5.8 GHz, 0.75 dB feed line, WC175
  guide, main 0.5 / sub 0.3 mm rms, 140 cases).
* **Identity check** (in `setup`). The rebuilt design reproduces two rows of TSP1's matrix: the worst case's F2
  setting and the 15 km 0° F2 setting. Max relative difference: 0 (37.5 m) and 3e-13 (40 m), on 92–140 finite cases.
* **TS2 / TS3 metrics.** `trade_study.metrics_point`, unchanged, with the diameter patched in:
  * TS2 at the robust (±0.25 dB) setting from `tolerance.operating_settings` on the 6 standard cases (15/20/24 km ×
    0/30°, heading 0): pointing at 2.5 / 5 mdeg over 8 directions, surface Monte Carlo (10 maps, 0.5 and 8 m
    correlation) + Zernike + allowable rms, actuator stroke and steer;
  * TS3 at 15 km 0° and 24 km 30° (heading 0), at the full-envelope matrix F2 setting.
* **Robust matrix.** `trade.power_matrix(objective="robust")` on TSP1's settings plus a robust per-case refine,
  then `trade.focusing`, exactly as `validation/trade_robust.run_one` (TSP5).
* **PO.** `validation/trade_po_og.run` (TSP6's method: GO vs `po_dual.near_field` at all 11 634 wing cells, PO
  scaled by the loss budget without "sub diffraction") on the 40 m design at its matrix worst case (24 km 30°
  heading 90) and its 15–17 km worst case (15 km 30° heading 90; the same case as for 35 m).

The 35 m column is read from TS4 (`D:\rd-TS4\designs\trade\offset_gregorian_H2\metrics.json`), TSP5
(`D:\rd-TSP5\designs\trade_robust\offset_gregorian_H2`) and TSP6 (`D:\rd-TSP6\designs\trade_po\offset_gregorian_H2`).
The table is printed by `python validation/trade_finalists_large.py table`.

## Results

| Metric | 35 m (TS4) | 37.5 m | 40 m |
|---|---|---|---|
| Horn [theta0, taper, S] | 20, 14, 0.05 | 20, 18, 0.08 | 20, 22, 0.08 |
| Least F2 feasible /140, worst kW | 132, 93.2 | 139, 88.3 | 139, 85.3 |
| Least F2 15-17 km worst kW | 88.5 | 81.0 | 77.0 |
| Robust F2 feasible /140, worst kW | 69, 122.8 | - | 95, 99.0 |
| Robust 15-17 km worst kW | 122.8 | - | 99.0 |
| Robust h0 n / worst, h90 n / worst | 40 / 118.0, 29 / 122.8 | - | 52 / 93.8, 43 / 99.0 |
| Robust F1_feas n / worst, F0_feas n | 69 / 122.8, 56 | - | 95 / 99.0, 59 |
| TS2 case 0 least / robust / 2.5 / 5 mdeg kW | 15/0: 110.6 / 117.1 / 117.6 / 117.7 | 15/0: 96.2 / 101.9 / 102.3 / 102.6 | 15/0: 87.6 / 92.8 / 93.2 / 93.4 |
| TS2 case 1 least / robust / 2.5 / 5 mdeg kW | 15/30: 89.6 / 94.9 / 95.4 / inf | 15/30: 80.1 / 84.9 / 85.0 / inf | 15/30: 74.6 / 79.0 / 79.3 / inf |
| TS2 case 2 least / robust / 2.5 / 5 mdeg kW | 20/0: 62.3 / 66.0 / 66.3 / 66.6 | 20/0: 65.2 / 69.1 / 69.3 / inf | 20/0: 68.6 / 72.7 / inf / inf |
| TS2 case 3 least / robust / 2.5 / 5 mdeg kW | 20/30: 65.8 / 69.7 / 69.9 / 70.3 | 20/30: 62.5 / 66.2 / 66.4 / 66.8 | 20/30: 60.3 / 63.8 / 64.1 / 64.5 |
| TS2 case 4 least / robust / 2.5 / 5 mdeg kW | 24/0: 80.5 / 85.3 / 85.6 / 86.0 | 24/0: 76.3 / 80.9 / 81.1 / 81.6 | 24/0: 73.6 / 78.0 / 78.3 / 78.8 |
| TS2 case 5 least / robust / 2.5 / 5 mdeg kW | 24/30: 87.5 / 92.7 / 92.9 / 93.3 | 24/30: 82.7 / 87.6 / 87.8 / 88.3 | 24/30: 79.5 / 84.2 / 84.7 / 85.2 |
| Pointing worst kW 2.5 / 5 mdeg | 117.6 / inf | 102.3 / inf | inf / inf |
| Allowable main rms mm (all / feasible) | 0.89 / 1.45 | 1.41 / 1.41 | 1.44 / 1.44 |
| Surface worst median ratio at 1.0 mm | 1.118 | 1.052 | 1.048 |
| Zernike worst (axial refocus), 1 mm | coma x 1.919 | coma x 1.708 | coma x 1.495 |
| Sub stroke along / across mm | 106.9 / 1.3 | 102.9 / 2.0 | 107.7 / 2.7 |
| Steer mdeg/mm across / dx / dz (aperture) | -3.19..-3.01 / -2.55..-2.34 / -1.90..-1.85 | -3.00..-2.87 / -2.38..-2.22 / -1.85..-1.75 | -2.83..-2.70 / -2.22..-2.06 / -1.70..-1.60 |
| Sub size m (lambda) | 3.50 x 3.34 (68 x 65) | 3.75 x 3.58 (73 x 69) | 4.00 x 3.82 (77 x 74) |
| Blockage area | 0.00 % | 0.00 % | 0.00 % |
| Horn aperture m / length m | 0.194 / 1.20 | 0.216 / 0.95 | 0.233 / 1.10 |
| Envelope boresight x offset-plane x across m | 22.1 x 39.9 x 35.0 | 23.7 x 42.7 x 37.5 | 25.3 x 45.6 x 40.0 |
| Spill total 15/0, 24/30 | 3.31 / 3.73 % | 1.92 / 2.11 % | 1.32 / 1.41 % |
| Far-field 1st SLL dB 15/0, 24/30 | -27.2 / -22.4 | -30.1 / -33.6 | -37.9 / -35.9 |
| Near-field 1st SLL dB 15/0, 24/30 | -28.3 / -25.6 | -30.6 / -28.7 | -35.1 / -31.4 |
| Outside wing 15/0, 24/30 | 98.75 / 98.95 % | 98.62 / 98.90 % | 98.53 / 98.86 % |
| F2 kW at 15/0, 24/30 (h0) | 85.7 / 87.5 | 76.7 / 82.6 | 71.5 / 79.5 |
| Physical warnings | none | none | none |
| Metrics runtime s | 668 | 583 | 796 |
| PO case 0: GO / PO kW, rms, PO best in-band | 15.0 km 0.0 deg h0: 85.73 / 83.99 (-2.0 %), 1.51 %, 80.8 % | - | 15.0 km 30.0 deg h90: 77.04 / inf (+inf %), 2.20 %, 79.4 % |
| PO case 1: GO / PO kW, rms, PO best in-band | 15.0 km 0.0 deg h90: 76.64 / 75.28 (-1.8 %), 1.15 %, 81.0 % | - | 24.0 km 30.0 deg h90: 85.25 / 84.06 (-1.4 %), 1.07 %, 98.1 % |
| PO case 2: GO / PO kW, rms, PO best in-band | 15.0 km 30.0 deg h0: 45.65 / 45.77 (+0.3 %), 1.28 %, 81.3 % | - | - |
| PO case 3: GO / PO kW, rms, PO best in-band | 15.0 km 30.0 deg h90: 88.49 / 86.92 (-1.8 %), 1.15 %, 81.0 % | - | - |
| PO case 4: GO / PO kW, rms, PO best in-band | 24.0 km 30.0 deg h90: 93.17 / 93.56 (+0.4 %), 1.08 %, 100.0 % | - | - |

"-" = not run: the 37.5 m robust matrix was not run (out of time; not part of the brief), and the PO check is on the
40 m design only (as briefed). The 35 m PO rows are TSP6's 5 cases; the 40 m rows are its 2 cases.
TS2 cases are heading 0 (wing span along the slant plane); "inf" = no power keeps 80 % in band under that error.

### Overall dimensions of the reflector system (TS3 `envelope`, antenna frame, beam to zenith)

| | 35 m | 37.5 m | 40 m |
|---|---|---|---|
| Main aperture (projected circle) | 35.0 m | 37.5 m | 40.0 m |
| Offset-plane extent x (m) | −3.12 … 36.75 (39.9) | −3.35 … 39.38 (42.7) | −3.58 … 42.00 (45.6) |
| Height along boresight z (m) | 0.04 … 22.14 (22.1) | 0.04 … 23.72 (23.7) | 0.04 … 25.31 (25.3) |
| Width across the offset plane (m) | 35.0 | 37.5 | 40.0 |
| Subreflector (m) | 3.50 × 3.34 | 3.75 × 3.58 | 4.00 × 3.82 |
| Horn aperture / length (m) | 0.194 / 1.20 | 0.216 / 0.95 | 0.233 / 1.10 |

Every linear dimension scales with D (the OG geometry is defined in fractions of D): 40 m is 14 % larger in every
direction than 35 m, i.e. 31 % more main-reflector area (1257 vs 962 m² projected) and a 45.6 × 40 × 25.3 m
working envelope against 39.9 × 35 × 22.1 m. Deployability (container, panel count, mass) is not assessed.


## Checks

* **Robust identity (40 m).** At the 6 TS2 cells (heading 0) the robust matrix F2 is within −0.1 / +0.1 % of TS2's
  robust power at its own setting (15 km 0°: 92.74 vs 92.81 kW; 24 km 0°: 78.03 vs 77.96 kW; the rest within
  0.05 kW). Two code paths (`tolerance.Design` and `trade.setting_row`) give the same quantity.
* **Floor (null) test.** Robust ≥ least × 10^(0.025) = 1.059 everywhere: the smallest ratio is 1.0592 (40 m);
  median 1.24, maximum 1.70.
* **No F2 optimum on the search-frame edge** (robust 40 m: edge = False).
* **Physical metrics warnings:** none (sub 69–77 λ, above the 30 λ GO limit).

## Findings

1. **Least-power and robust power improve strongly with D.** Robust (±0.25 dB) F2 at 40 m: **95/140, worst 99.0 kW**
   (16 km 30° heading 90), against 69/140, 122.8 kW at 35 m. Heading 0: 52/70 (worst 93.8 kW); heading 90: 43/70
   (99.0 kW); 35 m: 40/70 and 29/70. Robust-feasible cases per range 15…24 km at 40 m: heading 0
   1 2 3 4 7 7 7 7 7 7, heading 90 1 0 1 3 5 7 7 7 7 5 (35 m: 0 1 2 3 7 7 7 7 6 0 / 0 0 0 0 5 7 7 6 4 0). The 40 m
   is the first OG with robust-feasible cases at 15 km and at 24 km 30°. Hexapod F1_feas = F2 (95); fixed sub
   F0_feas 59 (35 m: 56). Robust/least ratio: median 1.24, max 1.70 (35 m at 15–17 km: median 1.55–1.74).
2. **PO check (40 m): the 15–17 km worst case becomes unreachable in PO.**
   * 24 km 30° heading 90 (matrix worst): GO 85.25 → PO **84.06 kW (−1.4 %)**, rms 1.07 %, mean density
     PO/GO 1.011. In PO this case passes the 85 kW cap (it missed by 0.3 % in GO).
   * 15 km 30° heading 90 (15–17 km worst, GO 77.04 kW): **PO best in-band 79.42 % < 80 %** (GO 80.26 %), so no
     power meets the target at the GO setting. rms difference 2.2 %, mean density PO/GO 1.020, peak 1.025 — twice
     the 35 m disagreement (1.15 % at the same case) and outside the 1–2 % band. At 35 m the same case went the other
     way (80.3 → 81.0 % in PO).
   * By TSP6's finding (15 km 30° h90 is 15 km 0° h90 scaled by cos 30° cell by cell), 15 km 0° heading 90 at 40 m
     very likely fails in PO too. Inferred, not run.
   * Not checked: whether another sub setting reaches 80 % in PO (the PO run uses the GO-optimal setting only). The
     knife edge (GO 80.26 %) means the least-power GO optimum is not a safe operating point at 15 km for 40 m. The
     robust matrix keeps a 0.25 dB margin and is the better indicator there: 15 km 30° h90 needs 97.9 kW robust
     (reachable, over the cap) and 15 km 0° h90 84.8 kW (feasible). PO at those robust settings was not run.
3. **Pointing.** The 40 m robust setting at **20 km 0° fails already at 2.5 mdeg** (35 m holds 5 mdeg there; 37.5 m
   holds 2.5, fails 5). 15 km 30° fails 5 mdeg for all three. This is a property of the least-robust-power setting,
   not of the design: scanning the 40 lowest-robust settings of the robust matrix (scratch scan, `pointing_metric`
   per setting) finds a setting that holds 5 mdeg at 40 m for 76.5 kW at 20 km 0° (+5 % over the robust 72.7 kW) and
   81.2 kW at 15 km 30° (+2.8 %); 35 m: 66.5 kW (+0.8 %) and 98.5 kW (+3.8 %). So a pointing-tolerant setting
   exists under the cap at both cases for 40 m, at a few % more power. The beam steers slightly less per mm of sub
   error at 40 m (across −2.7…−2.8 mdeg/mm vs −3.0…−3.2), so 5 mdeg ≈ 1.8 mm of sub position error.
4. **Surface.** Allowable main rms (+10 % power, axial refocus): 1.41 mm (37.5 m) and 1.44 mm (40 m) over all 6
   cases, against 0.89 mm (all) / 1.45 mm (feasible) at 35 m. At 35 m "all" was limited by the cases over the cap;
   the larger dishes are under the cap at all 6 cases, so the two numbers coincide. Median power ratio at 1.0 mm:
   1.048 (40 m) vs 1.118 (35 m). Worst Zernike at 1 mm (axial refocus): coma x 1.50 (40 m), 1.71 (37.5 m), 1.92 (35 m).
5. **Actuator.** Stroke along the walk-free axis 103–108 mm for all three; across 1.3 / 2.0 / 2.7 mm.
6. **Physical / safety.** No blockage; sub 73–77 λ; spillover falls with the heavier taper (3.3–3.7 % → 1.3–1.4 %);
   far-field first sidelobe −27.2 / −22.4 dB → −37.9 / −35.9 dB; near-field −28.3 / −25.6 → −35.1 / −31.4 dB.
   Beam power outside the wing 98.5–98.9 %, about the same (slightly less at 40 m).

## Conclusion

On the screening model the 40 m OG is better than the 35 m on every metric checked: least power (139 vs 132/140),
robust power (95 vs 69/140; worst 99.0 vs 122.8 kW), surface tolerance, spill and sidelobes, at the same actuator
stroke and 14 % larger linear dimensions. **The caveat is the PO check at 15 km heading 90**: the 40 m design's GO
optimum there is on an 80 % knife edge that PO does not reach (79.4 %), and the GO–PO disagreement doubles to 2.2 %
rms. So the 40 m least-power count of 139/140 is optimistic at 15 km heading 90 (likely 2 cases lost in PO at the
GO settings: 15 km 0° and 30° h90; the 24 km worst case gains one). The robust result is less exposed (its settings
keep 0.25 dB margin), but PO at robust settings is the open check. Net, a 37.5–40 m dish is
a real improvement in the robust (operational) sense; it does not remove the 15–17 km heading-90 problem.


## Runtimes

| Run | Workers | Wall time |
|---|---|---|
| setup + identity check | 1 | 7 s |
| metrics 40 m / 37.5 m (TS2 + TS3) | 1 process, sequential | 796 s / 583 s |
| robust matrix 40 m (2874 settings × 140 cases, refine 20 s) | 3 | 872 s |
| PO 24 km 30° h90 (121 k sub × 4.23 M main points) | 2 numba threads | 16 831 s |
| PO 15 km 30° h90 (124 k × 4.23 M) | 4 numba threads | 9 183 s |
| pointing setting scan (2 cases × 40 settings, per design) | 1 | 5 s per case |

PO cost per thread-second is ~1.7× the 35 m case (sub × main samples 1.7× larger). Not run: the 37.5 m robust
matrix (~900 s with 3 workers; not in the brief) and PO on the 37.5 m design.

