# Phase 3 architecture trade study: screening results (TS4)

Branch `trade/TS4`. Plan: report/TRADE_STUDY_PLAN.md (v3). Defaults: report/archive/TRADE_STATUS.md. Runner:
`validation/trade_study.py`; results (not committed) in `designs/trade/` (`summary.json`, one folder per design point).

## 1. Summary

* **Best design: the 35 m offset Gregorian with the H2 dual-mode horn** (feed half-angle 20°, 14 dB edge taper,
  S = 0.05). With a free sub move (F2) it holds 80 % of the wing in 25–40 W/m² under the 85 kW cap at **132 of the
  140 envelope cases**. Its worst case is **93.2 kW** (24 km, 30°, wing span across the slant direction). Every
  per-case sub optimum lies within ±50 mm of one park, so **a ±50 mm hexapod (F1) does as well as a free move**:
  132/140 and 93.2 kW, with a stroke of 48 mm used.
* **Second: the axisymmetric Cassegrain with H2, f/D 0.35–0.45 and a 1.6–2.0 m sub** (Kildal or 2 m). It reaches
  117–119/140 cases and a worst case of 98.5–104.6 kW. Its F1 equals its F2 because it focuses axially within
  −16…+12 mm. Its sub is 31–39 λ, so it has no PO validation yet.
* **The offset Cassegrain** (the old baseline, H2, 14°/12 dB) reaches 113/140 cases but has a worst case of 156.5 kW.
  At 15–17 km with the wing span across the slant direction (heading 90°) it needs 101–157 kW, and no hexapod park
  serves both headings (F1: 101/140 at best).
* **Dual-mode (H2) beats conical (H1) for every dish type**: by 25–35 cases on the offset duals, 16–19 on the Cassegrain and 8 on the shaped type.
* **Dual shaping does not help.** The shaped Cassegrain reaches 84–102/140 cases with a worst case of 164–232 kW. So
  `cassegrain_custom` was not run (plan §2).
* No fixed sub (F0) is competitive: 69–100/140 cases at best, and never every case.
* **Pointing**: no design holds coverage under the cap at **5 mdeg** at all 6 screening cases. The axisymmetric
  Cassegrains with H2 keep coverage at 5 mdeg on all 6 cases, but at more power than the cap at 15 km 0° and
  24 km.
* **The least-power optimum at 15 km is a narrow spike.** The robust (±0.25 dB) setting needs 25–45 % more source
  power there (§5).
* **PO spot check** (OC, 15 km 30°, full-scale vector PO at all 11634 wing cells):
  * Heading 0: PO needs 46.3 kW, against 47.0 kW in GO (−1.3 %).
  * Heading 90: GO says 156.5 kW, but PO cannot reach 80 % at that setting (best 77.9 %).
  * The fields themselves agree to 1.0–2.5 % rms.
* **Recommendation for HFSS: (1) offset Gregorian H2; (2) axisymmetric Cassegrain H2 at f/D 0.40 with a 2.0 m sub
  (or f/D 0.35 with a Kildal sub); (3) offset Cassegrain H2 as the reference baseline.** §7 explains why.

## 2. Method

Every design point is built at D = 35 m, 5.8 GHz, LHCP, 0.75 dB feed line, WC175 input guide (radius 0.022209 m),
surfaces main 0.5 mm / sub 0.3 mm rms, and band 25–40 W/m² incident on the level wing. The target is ≥ 80 % of the
12 panels, and the cap is 85 kW source. All of these are set explicitly by `trade_study.FIXED`. The wing panels and
horn grids come from the 35 m designs in `designs/compare35_newphysics`.

1. **Horn search.** The designer's own search (`designer._search`, coarse settings) runs on 12 screening cases
   (15/20/24 km × 0/30° × headings 0/90°). The feed half-angle grids were widened by one step where the earlier
   designs chose an edge value: OC 10–22°, OG 20–38°, Cassegrains 26–44°. The OG optimum then sat at 20°, the new
   lower edge, so a check search at 12–20° was run. It confirmed 20°: coarse worst case 97.6 kW, against 102.4 kW at
   14°.
2. **Re-score.** The top 3 choices of each search, plus the earlier 35 m design's choice where it is the same type and
   horn (`BASELINE`), are re-scored on the full **power matrix**. The matrix is `trade.power_matrix`: sub settings ×
   140 cases (15–24 km × 0–30° × headings 0/90°). The best choice is kept. The baseline was needed: for the OC H2,
   the coarse top 3 reached 101–103/140, while the baseline horn (14°, 12 dB) reached 113/140.
3. **Focusing.** `trade.focusing` gives F2 (free sub move), F1 / F1_feas (±50 mm hexapod, parked on the worst case
   or on the feasible count) and F0 / F0_feas (fixed sub). For the axisymmetric types these are the axial-only F3
   variants.
4. **Ranking** (TRADE_STATUS decision 1): F2 cases under 85 kW out of 140, then F2 worst-case power.
5. **Metrics** on the best point per dish type and horn, plus two Cassegrain runners-up:
   * TS2 pointing, surface and actuator metrics on the 6 standard cases (15/20/24 km × 0/30°, heading 0) at
     robust settings (`tolerance.operating_settings`, ±0.25 dB).
   * TS3 physical and safety metrics at 15 km 0° and 24 km 30° (heading 0), at the F2 setting and power from the
     **full-envelope** matrix.
6. **Axisymmetric sub sizing.** The equal-blockage and Kildal sizes depend on the horn. The horn search therefore runs
   with the sizing forced, and the chosen GO sub diameter is then frozen into `Spec.sub_diameter_m`. This gives the
   same geometry; tests/test_trade_study.py checks it against `losses.kildal_optimum`.

**Pruning of the axisymmetric points.** All 48 horn searches were run. Matrices were then computed only for points
whose 12-case worst case was within 3 % of the best in their (type, horn) group, or that had the group's largest
feasible count (`prune(rel=0.03)`). This kept 18 of 48 points:
* f/D 0.35–0.45 with Kildal or 2 m subs;
* the shaped Kildal and 2 m subs, and the shaped H1 3 m and 4 m subs (the group's largest feasible count).

The dropped points, from the coarse 12-case search (`designs/trade/prune_axisym.json`):
* every equal-blockage sub (0.55 m class): worst 109–118 kW, 4–5/12 cases;
* every 3 m and 4 m raised sub: 100.6–113.8 kW, against the best of 97.3 kW (H2) and 104.3 kW (H1);
* f/D 0.30: 100.4–113.4 kW;
* shaped H2 3 m and 4 m: 184–201 kW.

A first, looser rule (drop only when dominated by more than 10 %) kept 38 points, which meant about 2.3 h of
matrices. It was stopped after the searches, and the tighter rule was used instead.

**Consistency checks**
* The cassegrain baseline (Kildal, 38°/16 dB/0.12, f/D 0.35) re-scored here gives F2 101.0 kW, 119/140. TS1 gave
  100.99 kW, 119/140.
* The OC baseline gives 156.5 kW, 113/140, the same as TS1 (156.51, 113). So the runner reproduces TS1's matrices,
  including the WC175 input guide that `trade.build` now passes on.
* TS3's open question (64.4 vs 57 kW for the OC at 15 km 0°): with full-envelope settings the OC H2 needs
  **55.6 kW** there (the F2 setting from the 140-case matrix). The 64.4 kW came from the one-case spec.

## 3. Ranked table (F2 = free sub move; 140 cases; cap 85 kW)

"Choice" is the feed half-angle (°), edge taper (dB) and flare S, plus the geometry trial index for the offset types.
F1f and F0f are the hexapod and fixed parks chosen on the feasible count; `inf` means at least one case is
unreachable.

| # | Design point | Choice | F2 worst kW | F2 /140 | 15–17 km worst kW | F1f worst kW, /140 | F0f /140 |
|---|---|---|---|---|---|---|---|
| 1 | offset Gregorian, H2 | 20°, 14 dB, 0.05 | **93.2** | **132** | 88.5 | 93.2, 132 | 100 |
| 2 | Cassegrain f/D 0.40, sub 2.0 m, H2 | 38°, 16 dB, 0.12 | 101.0 | 119 | 87.5 | 101.0, 119 | 96 |
| 3 | Cassegrain f/D 0.35, Kildal sub 1.60 m, H2 (baseline horn) | 38°, 16 dB, 0.12 | 101.0 | 119 | 88.1 | 101.0, 119 | 96 |
| 4 | Cassegrain f/D 0.45, Kildal sub 1.79 m, H2 | 38°, 14 dB, 0.05 | 98.5 | 118 | 98.5 | 98.5, 118 | 96 |
| 5 | Cassegrain f/D 0.45, sub 2.0 m, H2 | 44°, 14 dB, 0.12 | 99.8 | 117 | 93.5 | 99.8, 117 | 96 |
| 6 | Cassegrain f/D 0.40, Kildal sub 1.77 m, H2 | 38°, 14 dB, 0.05 | 101.1 | 117 | 101.1 | 101.1, 117 | 96 |
| 7 | Cassegrain f/D 0.35, sub 2.0 m, H2 | 38°, 14 dB, 0.05 | 104.6 | 117 | 104.6 | 104.6, 117 | 96 |
| 8 | offset Cassegrain, H2 (baseline horn) | 14°, 12 dB, 0.12, trial 18 | 156.5 | 113 | 156.5 | inf, 101 | 98 |
| 9 | offset Gregorian, H1 | 20°, 14 dB, 0.05 | 101.7 | 107 | 97.7 | 101.7, 107 | 82 |
| 10 | shaped Cassegrain, sub 2.0 m, H2 | 44°, 22 dB, 0.08, ap. 10 dB | 187.3 | 102 | 187.3 | 187.3, 102 | 90 |
| 11 | Cassegrain f/D 0.45, Kildal sub 1.76 m, H1 | 44°, 14 dB, 0.05 | 104.6 | 101 | 104.6 | 104.6, 101 | 86 |
| 12 | Cassegrain f/D 0.45, sub 2.0 m, H1 | 44°, 14 dB, 0.05 | 104.6 | 101 | 104.6 | 104.6, 101 | 84 |
| 13 | Cassegrain f/D 0.35, Kildal sub 1.57 m, H1 | 44°, 16 dB, 0.12 | 109.7 | 101 | 91.6 | 109.7, 101 | 81 |
| 14 | Cassegrain f/D 0.40, sub 2.0 m, H1 | 44°, 14 dB, 0.05 | 105.9 | 100 | 105.9 | 105.9, 100 | 86 |
| 15 | shaped Cassegrain, Kildal sub 1.19 m, H2 | 44°, 22 dB, 0.12, ap. 10 dB | 164.1 | 100 | 164.1 | 164.1, 100 | 89 |
| 16 | Cassegrain f/D 0.35, sub 2.0 m, H1 | 44°, 14 dB, 0.05 | 107.5 | 99 | 107.5 | 107.5, 99 | 84 |
| 17 | Cassegrain f/D 0.40, Kildal sub 1.74 m, H1 | 44°, 14 dB, 0.05 | 105.8 | 98 | 105.8 | 105.8, 98 | 86 |
| 18 | shaped Cassegrain, Kildal sub 1.19 m, H1 | 44°, 22 dB, 0.08, ap. 10 dB | 179.5 | 94 | 179.5 | 179.5, 94 | 85 |
| 19 | shaped Cassegrain, sub 2.0 m, H1 | 44°, 22 dB, 0.05, ap. 10 dB | 204.7 | 94 | 204.7 | 204.7, 94 | 86 |
| 20 | shaped Cassegrain, sub 3.0 m, H1 | 44°, 18 dB, 0.05, ap. 10 dB | 215.3 | 90 | 215.3 | 215.3, 90 | 85 |
| 21 | shaped Cassegrain, sub 4.0 m, H1 | 44°, 14 dB, 0.05, ap. 10 dB | 231.7 | 84 | 231.7 | 231.7, 84 | 82 |
| 22 | offset Cassegrain, H1 | 18°, 22 dB, 0.12, trial 18 | 122.9 | 78 | 86.7 | 386.8 (F1f 71) | 69 |

F2 by wing heading (worst kW, cases out of 70):

| Design | heading 0 (span along slant) | heading 90 (span across) |
|---|---|---|
| OG H2 | 87.5 kW, 67 | 93.2 kW, 65 |
| Cassegrain 0.40 / 2 m H2 | 95.4 kW, 61 | 101.0 kW, 58 |
| Cassegrain 0.45 / Kildal H2 | 91.7 kW, 63 | 98.5 kW, 55 |
| OC H2 | 88.5 kW, 68 | 156.5 kW, 45 |
| OG H1 | 95.4 kW, 56 | 101.7 kW, 51 |

The cases over the cap for the OG H2 (F2):
* 15 km 0° heading 0: 85.7 kW
* 15 km 30° heading 90: 88.5 kW
* 23 km 30° heading 90: 87.4 kW
* 24 km 20–30°: 85.0–93.2 kW

The rest of the envelope fits under the cap.

## 4. Per-design metrics (TS2 at robust settings, 6 cases, heading 0; TS3 at the full-envelope F2 setting)

| Metric | OG H2 | Cass 0.40 / 2 m H2 | Cass 0.35 / Kildal H2 | Cass 0.45 / Kildal H2 | OC H2 | OG H1 | OC H1 | Cass 0.45 / Kildal H1 | Shaped 2 m H2 | Shaped Kildal H1 |
|---|---|---|---|---|---|---|---|---|---|---|
| Pointing, worst source kW at 2.5 / 5 mdeg | 117.6 / inf | 110.1 / inf | 112.8 / 113.2 | 120.0 / 120.5 | inf / inf | 130.3 / inf | 124.1 / inf | 125.2 / inf | 212.5 / inf | 225.1 / inf |
| Cases where 5 mdeg fails (no power holds 80 %) | 15 km 30° | 15 km 30° | none | none | 15/0, 15/30, 20/0 | 15/30, 20/0 | 15/0, 15/30 | 15/30 | 20/0 | 20/0 |
| Allowable main rms, mm (all cases / feasible cases; +10 % power, axial refocus) | 0.89 / 1.45 | 1.02 / 1.13 | 0.82 / 0.82 | 1.00 / 1.34 | 1.33 / 1.33 | 0.93 / 1.45 | 1.35 / 1.35 | 0.50 / 1.34 | 0.11 / 1.40 | 0.11 / 1.40 |
| Sub stroke over 6 cases, mm | along 107, across 1.3 | dz 34 | dz 30 | dz 42 | along 404, across 16 | along 103 | along 520 | dz 37 | dz 39 | dz 39 |
| Beam steer per mm of sub error, mdeg/mm | across −3.0 to −3.2; dx −2.0 to −2.6; dz −1.9 to −2.3 | 0 (axial) | 0 | 0 | across −1.4; dz −1.3 to −1.4; dx −0.4 to −0.5 | ≈ OG H2 | – | 0 | 0 | 0 |
| Sub size | 3.50 × 3.34 m (68 × 65 λ) | 2.00 m (38.7 λ) | 1.65 m (31.9 λ) | 1.79 m (34.6 λ) | 5.25 × 4.03 m (102 × 78 λ) | 68 × 65 λ | 102 × 58 λ | 1.81 m (35.1 λ) | 2.24 m (43.4 λ) | 1.33 m (**25.8 λ**) |
| Blockage (area) | none | 0.33 % | 0.22 % | 0.26 % | none | none | none | 0.27 % | 0.41 % | 0.20 % |
| Horn aperture, m | 0.194 | 0.114 | 0.114 | 0.105 | 0.262 | 0.168 | 0.234 | 0.080 | 0.112 | 0.096 |
| Envelope along the boresight, m | 22.1 | 13.5 | 12.0 | 15.2 | 32.0 | 22.1 | 33.3 | 15.2 | 12.0 | 12.1 |
| Spillover, total (15 km 0° / 24 km 30°) | 3.3 / 3.7 % | 3.4 / 3.5 % | 3.4 / 3.5 % | 3.6 / 3.9 % | 7.4 / 6.5 % | 9.6 / 10.1 % | 7.6 / 7.7 % | 7.4 / 7.7 % | 1.5 / 1.2 % | 6.5 / 5.6 % |
| Far-field first sidelobe, dB (15/0, 24/30) | −27.3 / −22.4 | −32.4 / −36.7 | −33.3 / −36.5 | −29.0 / −34.2 | −24.5 / −22.6 | −26.9 / −23.2 | −38.1 / −36.6 | −29.3 / −34.4 | −28.8 / −19.3 | −29.1 / −19.5 |
| Near-field first sidelobe, dB (15/0, 24/30) | −28.3 / −25.6 | −39.7 / −31.1 | −38.1 / −31.9 | −33.8 / −28.8 | −20.5 / −25.3 | −28.0 / −25.5 | −37.8 / −36.7 | −34.2 / −29.3 | −25.2 / −20.2 | −26.7 / −20.5 |
| Beam power outside the wing (15/0, 24/30) | 98.75 / 98.95 % | 98.57 / 99.03 % | 98.58 / 99.03 % | 98.73 / 98.99 % | 97.97 / 98.92 % | 98.76 / 98.94 % | 97.98 / 99.16 % | 98.73 / 99.00 % | 99.36 / 98.84 % | 99.25 / 98.84 % |
| F2 source kW at 15/0 and 24/30 (matrix) | 85.7 / 87.5 | 75.8 / 95.4 | 76.3 / 95.4 | 85.3 / 91.7 | 55.6 / 88.5 | 94.8 / 95.4 | 57.3 / 116.7 | 90.6 / 98.6 | 162.2 / 78.9 | 155.4 / 86.5 |
| Metrics runtime, s | 668 | 766 | 747 | 468 | 1527 | 700 | 1489 | 806 | 1233 | 1215 |

Notes on the table:
* **Pointing.** "Pass" against the allocation means the worst-case power at 5 mdeg is under the cap. **No design
  passes.** Every design is over 85 kW at 15 km 0° or 24 km 30° even without a pointing error (robust power).
  The useful discriminator is whether 5 mdeg breaks coverage at all. It does for every offset design (at 15 km
  30° and, for the OC, also 15 km 0° and 20 km 0°). It does not for the two H2 Cassegrains with Kildal subs.
* The OG's beam moves about 3 mdeg per mm of across or dz sub error, against 1.4 mdeg/mm for the OC. So 5 mdeg
  is about **1.7 mm of sub position error on the OG** (3.5 mm on the OC). The OG's stroke is a quarter of the OC's
  (107 vs 404 mm along the walk-free axis).
* **Surface.** "All cases" includes 15 km 0° and 24 km where the error-free design is already over the cap. The
  ranking basis is "feasible" (TS2's `allowable_rms_feasible_mm`). On that basis every H2 design except the
  0.35 / Kildal Cassegrain allows 1.1–1.45 mm, against the ~1 mm allocation. The shaped designs' 0.11 mm comes
  from their 20 km 0° case, where a small error loses the target.
* The shaped Kildal H1 sub is **25.8 λ, below the 30 λ GO limit**. TS3 flags it, and its numbers are not reliable.
  The other subs are 31–102 λ.

## 5. Focusing and the short-range finding

* **F2 vs F1.** For the OG H2 and every axisymmetric design the hexapod (±50 mm) loses nothing. For the OG the F2
  settings span dx −19…+36 mm and dz −44…+25 mm, and F1 parks at (−3.2, +3.9) mm using 48 mm of stroke. For the
  Cassegrains the axial optima span −16…+12 mm. For the OC the F2 settings span dx −352…+248 mm, and F1 costs
  12 cases (113 → 101) or the whole worst case (156.5 kW → inf).
* **F0** (a fixed sub, parked on the feasible count) gives 69–100/140 cases and is never feasible everywhere. So
  every architecture needs a sub mechanism; the OG and the Cassegrains need only a ±50 mm hexapod.
* **The short-range least-power optimum is not robust.** TS2's robust setting keeps coverage for a common ±0.25 dB
  level error. At 15 km 0° it needs a lot more source power than the F2 least-power optimum (robust power, no
  pointing error):
  * OG H2: 117.1 vs 85.7 kW (+37 %);
  * Cassegrain 0.40 / 2 m: 110.0 vs 75.8 kW (+45 %);
  * Cassegrain 0.35 / Kildal: 112.7 vs 76.3 kW (+48 %);
  * OC H2: 69.5 vs 55.6 kW (+25 %).

  At 20–24 km the difference is about +6 %, close to the 0.25 dB = 5.9 % margin itself. **A ranking on robust power
  would move the 15 km cases over the cap for every design except the OC (heading 0).** The matrix ranks on least
  power, as the plan defines it. Ranking on the robust power over all 140 cases is the most important open
  sensitivity run.

## 6. PO spot check (offset Cassegrain H2, 15 km 30°, both headings)

Method (`trade_study.po_check`):
* The model is vector PO (`po_dual.near_field`) at full scale, with the analytic horn E/H patterns and LHCP.
* It is evaluated at all 11634 wing cells, at the same beam-normal projections the design model uses.
* Each heading uses its own F2 setting from the 140-case matrix.
* The PO densities are scaled by the loss budget without its "sub diffraction" item (0.152 dB), because PO contains
  the sub's diffraction itself.
* Sampling: 103–110 k sub × 3.24 M main points (λ/5, λ/3).
* Runtime: 3126 s and 3460 s per case, with 12 numba threads on a shared PC.

| Case | Sub setting (dx, dz) mm | GO kW | PO kW | Mean density PO/GO | Peak PO/GO | rms diff | Best in-band GO / PO | PO in-band at the GO power |
|---|---|---|---|---|---|---|---|---|
| 15 km 30°, heading 0 | (−155.8, +56.1) | 46.97 | **46.34 (−1.3 %)** | 1.010 | 1.007 | 1.0 % | 80.0 / 80.5 % | 73.6 % |
| 15 km 30°, heading 90 | (+246.0, −115.4) | 156.51 | **unreachable** | 1.020 | 1.033 | 2.5 % | 80.0 / **77.9 %** | 64.9 % |

* **The fields agree.** GO and PO differ by 1.0 % rms (heading 0) and 2.5 % rms (heading 90), with PO 1–2 % higher on
  average. Cell by cell, PO/GO lies between 0.985 and 1.032 (1st–99th percentile, heading 90). This matches the
  earlier full-scale PO checks (1–2 %).
* **Heading 0:** the GO powers are confirmed (PO needs 1.3 % less).
* **Heading 90 is marginal in both models.** At its GO optimum the best in-band share at any power is only 80.03 %.
  PO's 2–3 % shape change drops it to 77.9 %, so in PO the target is out of reach at that setting. At a 77 % target
  PO needs 150.1 kW (GO 151.2 kW); at 75 %, 146.6 kW (GO 147.9 kW).

  The heading-90 short-range problem of the OC is therefore real, and if anything slightly worse than GO says. It
  should be treated as infeasible, not as a 157 kW case.
* **Both least-power optima sit on a knife edge.** PO in-band shares at the GO power: 73.6 % at heading 0, 64.9 % at
  heading 90. A 1 % density change moves the coverage by 6–15 points at the exact least power. This is the PO view
  of the robustness finding in §5.
* Not checked with PO: the OG winner and the axisymmetric Cassegrain (§9).

## 7. Recommendation for HFSS (top 2–3)

1. **Offset Gregorian, H2 dual-mode horn (20°, 14 dB, S 0.05), ±50 mm hexapod on the sub.**
   * Most feasible cases (132/140) and the lowest worst case (93.2 kW).
   * Robust to the wing heading (heading 0 and heading 90 within 6 kW).
   * No blockage, 3.3–3.7 % spill, and a 3.5 m sub (68 λ), well inside GO validity.
   * Sub travel a quarter of the OC's.

   Its weak points:
   * pointing sensitivity to sub position (≈ 3 mdeg/mm);
   * a non-robust optimum at 15 km;
   * near-field first sidelobe −25.6 dB at 24 km 30°, against about −31 dB for the Cassegrain;
   * envelope 22.1 m along the boresight, against 13.5 m for the Cassegrain.
2. **Axisymmetric Cassegrain, H2 (38°, 16 dB, S 0.12), f/D 0.40, 2.0 m sub, axial sub drive ±50 mm.**
   * 119/140 cases, worst case 101 kW.
   * Smallest envelope (13.5 m), lowest sidelobes (near field ≤ −31 dB).
   * Zero beam steer from the focus move.

   Its 2 m sub is 38.7 λ, between the GO limits for subs (30 λ) and mirrors (50 λ), and axisymmetric designs have
   **no PO check yet** (plan §6). An HFSS SBR+/PO gate is needed before it counts as validated. The f/D 0.35
   Kildal variant (1.65 m, 31.9 λ) scores the same but sits closer to the 30 λ limit, so 2 m is preferred.
3. **Offset Cassegrain, H2 (14°, 12 dB): keep as the reference baseline, not as a finalist.** It has the lowest
   powers at heading 0 (55.6 kW at 15 km 0°) and is the most robust at short range. But with the wing span across
   the slant direction it needs 101–157 kW at 15–17 km, and 400 mm of sub travel. Only take it forward if the
   operations concept can fly the wing along the slant direction at short range.

Not recommended:
* **conical horns (H1):** 8–35 fewer cases than H2 on the same dish;
* **dual shaping:** 164–232 kW worst case;
* **equal-blockage or ≥ 3 m Cassegrain subs, and f/D 0.30:** dominated in the search.

## 8. Caveats

* **Design model.** GO aperture field and Fresnel near field throughout. Only the OC has a full-scale PO check here (§6: 1.0–2.5 % rms). The OG winner has none yet.
  The axisymmetric types have none (their subs are 26–43 λ).
* **Horn search.** It uses the coarse settings on 12 cases. Its top 3 can miss the best horn on the 140-case matrix:
  * OC H2: the baseline horn ranked 4th or lower and won on the matrix (113 vs 103 cases).
  * Cassegrain f/D 0.35 Kildal H2: the same, 119 vs 117 cases.

  Other points may hide a better horn outside their top 3. Re-scoring more candidates on the finalists is cheap for
  the axisymmetric types (about 6.5 min per matrix).
* **Grid edges.**
  * Most axisymmetric H1 winners and all shaped winners use the 44° feed half-angle, the widened upper edge.
  * The OG and many H2 winners use S = 0.05, the lowest flare value (the S effect is small: OG 93.2 / 93.6 /
    94.3 kW at S 0.05 / 0.08 / 0.12).
  * The OC H2 coarse top 3 used 22°, its upper edge.
  * The shaped aperture distribution is at 10 dB in every winner (check its grid).
* **TS2 metrics frame.** TS2 uses a 6-case, heading-0 spec (`tolerance.trade_design`) and its own robust-settings
  search. Its powers are at the robust setting, not the matrix optimum (§5). Pointing and surface at heading 90 are
  not screened.
* **Matrix limits.** F1 and F0 only see the settings in the matrix: the line, the band and the per-case optima. Their
  powers are upper bounds. No F2 optimum is on a search-frame edge (all `edge` flags false).
* **The equal-blockage sub** is about 0.55 m (11 λ) in the shaped type's own sizing. It was never a candidate here;
  the shaped "Kildal" sub is 1.19 m (23 λ), and its numbers carry the GO warning.
* **The 85 kW cap is binding at 24 km 20–30°** for every design. Each design's worst case is set by the corner of the
  envelope.

## 9. What remains

1. **Robust-power ranking:** the matrix scored with `robust.score`'s p_min_tol (±0.25 dB) instead of the least power
   (§5). This is the most important sensitivity.
2. **Finalist full-wave horns** (`feed_model="mode_matching"`) for the OG H2 and Cassegrain H2 horns, and the
   re-scored matrices.
3. **PO for the OG winner** at its short-range and 24 km 30° cases (po_dual, as in §6), and an **axisymmetric PO**
   (body-of-revolution PO of the sub, or HFSS SBR+) for the Cassegrain before it counts as validated.
4. **±5 m dish check on the winner** (30 and 40 m OG H2).
5. **Sensitivity runs** (plan §5): surface 0.5 / 1.0 mm, target 75 / 85 %, envelope 18–24 km.
6. **Pointing and surface at heading 90°**, and over all 140 cases for the finalists.
7. The tighter pointing allocation the OG needs: about 1.7 mm of sub position error per 5 mdeg.

## 10. Runtime (12 logical / 6 physical cores, up to 12 processes)

| Step | Wall time | Notes |
|---|---|---|
| Offset screen (4 points, 12 matrices) | 9744 s (2.7 h) | 7 workers per matrix. OC matrix 2224–4945 settings, 529–1220 s each; OG 2484 settings, 554–1177 s each (shared CPU) |
| Offset baselines (OC H2, OG H2) | 2224 s, 1657 s | 3–4 workers, concurrent with the rest |
| Axisymmetric horn searches (48) | about 35 min | 5 processes; 81–517 s each (the shaped type is slowest) |
| Axisymmetric matrices (18 points × 3 horns) | 4723 s (1.3 h) | 5 processes; 301 settings × 140 cases, 383–421 s each; about 1130–1250 s per point |
| Cassegrain baseline (0.35 Kildal H2) | 383 s | |
| TS2 + TS3 metrics (10 designs) | about 1 h of wall time | 468–1527 s per design (surface Monte Carlo 60–65 %; offset robust settings 490–520 s) |
| OG horn-grid edge check (12–20°) | 374 s | |
| PO spot check (2 cases) | 3126 s + 3460 s | numba, 12 threads; one earlier run without saving the densities (3058 s) was repeated |
| **Total** | **about 6.3 h wall** | started 03:55; screening and metrics finished 07:33; PO finished 10:14 |

## 11. Follow-up checks (2026-10-23/24)

Each check has its own report; this section gives the outcome. Raw results: designs/trade_results/ (gitignored).

| Check | Report | Outcome |
|---|---|---|
| Sensitivity: target 75/85 %, main 1.0 mm, 18-24 km | TRADE_SENSITIVITY.md | 35 m OG first in every variant (75 %: 137/140; 85 %: 102/140; 1.0 mm: 121/140; 18-24 km: 92/98). Second place flips between the cassegrain and the OC. 1.0 mm = Ruze x1.0453 for all designs. |
| Full-wave horn (WC175 lead-in, re-tuned) | TRADE_FULLWAVE_HORN.md | OG 132 -> 132, 93.17 -> 93.18 kW; cassegrain 119 -> 119, 100.95 -> 101.06 kW. The library mm horn misses its TM11 target on the cassegrain (112/140 if used). OG r1 is 5 um from the TM11 cutoff radius. |
| Horn-grid edges | TRADE_HORN_EDGES.md | OG (23, 14, 0.04): 133/140, 93.6 kW; cassegrain S 0.03-0.05: 119/140, 99.2-99.4 kW. Ranking unchanged. |
| PO of the 35 m OG (5 cases) | TRADE_PO_OG.md | GO vs PO -2.0 .. +0.4 %; PO reaches 80.8-81.3 % in-band everywhere. |
| Robust (+-0.25 dB) re-ranking | TRADE_ROBUST.md, TRADE_ROBUST_H90.md | Robust feasible / worst: OC 78 / 207.9 kW (61/70 heading 0, 17/70 heading 90), OG 69 / 122.8, cassegrains 61-63 / 127-139. Heading 90 at 15-18 km robust-infeasible for every 35 m design; a dense full-frame scan confirmed it within 1 %. |
| Dish size (OG) | TRADE_DISH_SIZE.md | 30 m 89/140 (118.0 kW); 35 m 132 (93.2); 37.5 m 139 (88.3, horn 20/18/0.08); 40 m 139 (85.3, horn 20/22/0.08). The 40 m horn is on two grid edges. |
| Finalist checks, 37.5/40 m OG | TRADE_LARGE_DISH.md | 40 m robust: 95/140, worst 99.0 kW (35 m: 69, 122.8). Allowable main rms 1.44 mm; spill 1.3-1.4 %; lower sidelobes; same sub stroke. PO: 24 km worst case passes (85.25 -> 84.06 kW), but 15 km 30 deg heading 90 cannot reach 80 % in PO at the GO least-power setting (79.4 %). Envelope 45.6 x 40.0 x 25.3 m (container not assessed). |

**Where this leaves the recommendation.** On every basis the offset Gregorian with the dual-mode horn and a ±50 mm
hexapod is the lead architecture. Within it, a 37.5-40 m dish (with its heavier-taper horn) beats 35 m on
least-power and robust counts and on surface tolerance, but the short-range wing-across case remains marginal (PO
fails it at the least-power setting at 40 m; robust settings keep a margin but exceed the cap at 15 km 30 deg). Two
user decisions are open: the ranking basis (no margin vs ±0.25 dB; whether wing-across must be met at 15-18 km) and
whether the dish may exceed 35 m.
