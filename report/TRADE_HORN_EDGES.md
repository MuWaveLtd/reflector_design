# Horn-grid edge check on the trade-study top 2 (TSP4)

Plan risk (TRADE_STUDY_PLAN §6): "the horn search grid may bound the optimum ... widen it if a winner sits on an
edge". Script: `validation/trade_horn_edges.py` (the TS4 pipeline `trade_study.screen_point` with widened horn
lists, plus explicit neighbour horns). Results: `designs/trade_horn_edges/` (gitignored), `edges.json`.
Conditions as TS4: D = 35 m, 5.8 GHz, 0.75 dB line, WC175 guide (r = 22.209 mm), main 0.5 / sub 0.3 mm rms,
dual-mode horn (H2), 140 cases (15-24 km x 0-30 deg x headings 0/90), cap 85 kW, F2 (free sub move), ranking
= cases under the cap, then worst case. lambda = 51.69 mm. Horn size limits (designer.horn_limits): aperture
8 lambda, flare 25 lambda.

## 1. Was the TS4 choice on a grid edge?

| Point | theta0 grid / choice | taper grid / choice | S grid / choice | Edge? |
|---|---|---|---|---|
| offset_gregorian_H2 | {20, 26, 32, 38} / **20** | {10, 14, 18, 22} (+-2 in stage 2) / 14 | {0.05, 0.08, 0.12} / **0.05** | theta0 low, S low |
| cassegrain_fd0.40_sub2.0m_H2 | {26, 32, 38, 44} / 38 | {10, 14, 18, 22} (+-2) / 16 | {0.05, 0.08, 0.12} / **0.12** | S high (by list); rim extension 0 is the physical minimum |

Widened lists: OG theta0 {14, 17, 20, 23, 26, 32, 38}, S {0.02 ... 0.12}; cassegrain S {0.05 ... 0.25}.

## 2. Horn size limits (dual-mode, flare length / aperture diameter in lambda)

| Horn (theta0, taper, S) | aperture | flare | fits |
|---|---|---|---|
| OG 20, 14, 0.05 (TS4) | 3.75 | 22.85 | yes |
| OG 20, 14, 0.04 / 0.03 / 0.02 | 3.75 | 26.18 / 34.84 / 52.19 | no |
| OG 17, 14, 0.05 | 4.40 | 34.61 | no |
| OG 23, 14, 0.05 / 0.04 / 0.03 | 3.28 / 3.27 / 3.27 | 14.71 / 19.89 / 26.48 | yes / yes / no |
| Cass 38, 16, 0.12 (TS4) | 2.20 | 3.66 | yes |
| Cass 38, 16, 0.05 / 0.04 / 0.03 | 2.16 / 2.15 / 2.15 | 4.30 / 4.58 / 8.16 | yes |

So the OG's S = 0.05 at 20 deg was a **horn-length bound**, not a grid bound: S <= 0.04 does not fit at 20 deg.

## 3. Results (140-case matrices, F2)

### offset_gregorian_H2

Widened horn search (12 cases, 77 candidates, 812 s): best still (20, 14, 0.05) at 97.6 kW worst of 12, then
(20, 14, 0.08), (20, 14, 0.12), (23, 14, 0.12) 99.0 kW; theta0 17 best 102.9 kW. The S <= 0.04 horns at 20 deg
were dropped by horn_fits. Matrices:

| Horn | Worst kW | Feasible /140 | 15-17 km worst kW | Matrix time |
|---|---|---|---|---|
| 20, 14, 0.05 (TS4; reproduced: TS4 93.172 / 132 / 88.493) | 93.17 | 132 | 88.49 | 4570 s |
| 23, 14, 0.05 | 93.68 | 133 | 87.62 | 1126 s |
| 26, 14, 0.05 | 94.11 | 133 | 86.91 | 5219 s |
| **23, 14, 0.04** (new choice) | **93.59** | **133** | **87.55** | 3256 s |

theta0 is now bracketed (20 / 23 / 26); S 0.04 at 23 deg is again at the 25 lambda flare limit (0.03: 26.5 lambda).
Not run: taper 12 / 16 dB at 23 deg (the 12-case search ranks 12 and 16 dB below 14 dB at 20 deg; an OG matrix took
~1-1.5 h on the shared PC).

### cassegrain_fd0.40_sub2.0m_H2 (sub 2.0 m, equal-blockage form, rim extension 0)

Widened search (23 candidates, 112 s): stage 1 unchanged (S_mid 0.12); stage 2 swept S around (38, 14) and
re-scored (38, 14, 0.12), (44, 14, 0.12, ext 2), (38, 14, 0.16): all 111/140. TS4's choice (38, 16, 0.12) was no
longer in the top 3, so it and its S neighbours were added explicitly:

| Horn (theta0, taper, S) | Worst kW | Feasible /140 | 15-17 km worst kW |
|---|---|---|---|
| 38, 16, 0.20 | 104.16 | 110 | 89.76 |
| 38, 16, 0.16 | 102.38 | 116 | 88.49 |
| 38, 16, 0.12 (TS4; reproduced: TS4 100.952 / 119 / 87.47) | 100.95 | 119 | 87.47 |
| 38, 16, 0.08 | 99.94 | 119 | 86.73 |
| 38, 16, 0.05 | 99.44 | 119 | 86.37 |
| 38, 16, 0.04 | 99.33 | 119 | 86.28 |
| **38, 16, 0.03** (best ranked) | **99.24** | **119** | **86.22** |
| 38, 14, 0.08 | 101.55 | 116 | 101.55 |
| 38, 18, 0.08 | 103.20 | 116 | 81.48 |
| 32, 16, 0.08 | 99.05 | 118 | 93.84 |
| 44, 16, 0.08 | 101.19 | 119 | 85.15 |

Matrix time 97-305 s each (14 matrices, 3 workers). The S edge was real but in the **other direction** from the
list edge: the matrix improves monotonically as S falls (0.20 -> 0.03) and saturates (0.05 -> 0.03: -0.2 kW).
Taper 16 and theta0 38 stay interior at S 0.08 (theta0 32 has a lower worst case, 99.05 kW, but one feasible case
fewer, 118).

## 4. Before / after

| Point | Choice before -> after | Feasible /140 | Worst kW | 15-17 km worst kW |
|---|---|---|---|---|
| offset_gregorian_H2 | (20, 14, 0.05) -> (23, 14, 0.04) | 132 -> 133 | 93.17 -> 93.59 | 88.49 -> 87.55 |
| cassegrain_fd0.40_sub2.0m_H2 | (38, 16, 0.12) -> (38, 16, 0.03) | 119 -> 119 | 100.95 -> 99.24 | 87.47 -> 86.22 |

## 5. Conclusions

* Neither leader was bounded by its grid in a way that matters: changes are <= 1.7 % in worst-case power and
  +1 / 0 feasible cases. The ranking (OG H2 first, 133 vs 119 feasible) is unchanged.
* OG: the optimum is flat in theta0 (20-26 deg within 1 %); the TS4 S = 0.05 was the horn-length limit. The new
  choice (23 deg, 14 dB, S 0.04: aperture 0.169 m, flare 1.03 m vs 0.194 m / 1.18 m before) gains one feasible case
  and is 13 % shorter, at +0.4 kW worst case. Either horn is a valid finalist; TS4's horn has the lower worst case.
* Cassegrain: lower S is better on the matrix. S 0.04-0.05 captures almost all of it (99.3-99.4 kW; flare 4.3-4.6
  lambda = 0.22-0.24 m) — recommended over 0.03, whose flare doubles to 8.2 lambda for 0.1 kW.
* Neither design reaches 140/140: the worst cases stay at 93.6 kW (OG) and 99.2 kW (cassegrain), above the 85 kW cap.

## 6. Surprises

* The 12-case horn search ranks S the opposite way to the 140-case matrix for the cassegrain (search: S 0.12 at
  98.7 kW beats 0.05 / 0.08 at 103.7 / 104.1 kW, taper 14 dB; matrix at 16 dB: 0.03 best). The coarse 12-case
  search should not be trusted to set S; the re-score of its top 3 also dropped TS4's own (better) choice.
* OG matrix runtimes varied 1126-5219 s for the same size job (2484 settings) because of the shared PC load.

Caveats: analytic dual-mode patterns; the low-S horns need the full-wave check (horn_mm) before HFSS.
