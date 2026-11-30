# Trade study: sensitivity of the ranking (task TSP2, TRADE_STUDY_PLAN §5)

Script: `validation/trade_sensitivity.py` (results in `designs/trade_sensitivity/`, gitignored). Inputs: the TS4
screening results (`designs/trade/<key>/design.json` + `matrix.json`, read from `../rd-TS4`). All runs at D = 35 m,
5.8 GHz, 0.75 dB feed line, WC175 input guide, sub surface 0.3 mm rms, 25–40 W/m² incident, cap 85 kW,
140 cases = 15–24 km x 0–30 deg (5 deg) x wing headings 0 / 90 deg.

Designs (all dual-mode horn H2):

| Key | Choice |
|---|---|
| OG = `offset_gregorian_H2` | [20, 14, 0.05] |
| CA = `cassegrain_fd0.40_sub2.0m_H2` | ['equal_blockage', 0, 38, 16, 0.12], sub 2.0 m |
| OC = `offset_cassegrain_H2` (baseline) | [14, 12, 0.12, 18] |

Ranking rule (TRADE_STATUS decision 1): F2 (free sub move per case) cases under 85 kW, then F2 worst-case power.

## Method

* **(a) target 75 / 85 %.** The stored matrices hold only the 80 % power, so every stored setting is re-traced once
  and scored at 75, 80 and 85 % (`trade.case_power`). For the offset duals the per-case pattern search
  (`trade.power_matrix(refine=True)`) is then re-run at each target from that case's best stored setting and the new
  optima are appended (OG: 4 / 19 new settings at 75 / 85 %; OC: 28 / 34). **Identity check:** the re-computed 80 %
  column equals the stored matrix exactly for all three designs (same infeasible set, max relative difference 0.0).
* **(b) main surface 1.0 vs 0.5 mm rms.** The main surface enters only as the Ruze item of the loss budget (Milligan
  Eq. 8-69, `geometries/common.surface_items`), a scalar in `ad.lossf`, and `search.least_power_w` is homogeneous of
  degree −1 in the densities; so every power scales by 10^(ΔdB/10). Budgets of the rebuilt adapters: 0.0642 →
  0.2567 dB for all three (A = 1 at e = 1, Table 8-6), factor **1.04532**; analytic 685.8 x (1.0² − 0.5²) x 10⁻⁶ /
  λ² = 0.1925 dB → 1.0453. Direct re-score of 5 settings at 1.0 mm: max relative difference 4.4e-6.
* **(c) envelope 18–24 km.** The 80 % matrix restricted to the 98 cases at 18–24 km; parks re-chosen on that subset.

Runtimes (3 workers, PC shared with other threads, heavily loaded during the OG run): CA 267 s (301 settings),
OG 5320 s (2484 settings), OC 1714 s (3717 settings). The report step is seconds.

## Results (F2 unless stated: feasible cases / worst kW / 15–17 km worst kW)

| Variant | OG | CA | OC | Ranking |
|---|---|---|---|---|
| 80 % (reference) | 132/140, 93.2, 88.5 | 119/140, 101.0, 87.5 | 113/140, 156.5, 156.5 | OG > CA > OC |
| 75 % target | 137/140, 90.0, 66.7 | 125/140, 97.8, 63.0 | 129/140, 122.0, 122.0 | OG > **OC > CA** |
| 85 % target | 102/140, 107.8, 107.8 | 84/140, 113.1, 113.1 | 95/140, 183.3, 183.3 | OG > **OC > CA** |
| main 1.0 mm rms | 121/140, 97.4, 92.5 | 105/140, 105.5, 91.4 | 100/140, 163.6, 163.6 | OG > CA > OC |
| 18–24 km only | 92/98, 93.2, – | 78/98, 101.0, – | 92/98, 94.6, – | OG > **OC > CA** |

Worst case: OG and CA at 24 km 30 deg heading 90 (at 85 %: 15 km 30 deg heading 90); OC at 15 km 30 deg heading 90
(18–24 km: 24 km 30 deg heading 90).

Hexapod / fixed (park chosen on the feasible region first), feasible cases:

| Variant | OG F1 / F0 | CA F1 / F0 | OC F1 / F0 |
|---|---|---|---|
| 80 % | 132 / 100 | 119 / 96 | 101 / 98 |
| 75 % | 137 / 125 | 125 / 115 | 118 / 114 |
| 85 % | 102 / 79 | 84 / 69 | 75 / 71 |
| 1.0 mm | 121 / 93 | 105 / 83 | 90 / 85 |
| 18–24 km | 92 / 92 | 78 / 78 | 92 / 92 |

No chosen setting lies on a search-frame edge in any variant.

## Findings

1. **The leader is robust.** OG ranks first in every variant, on feasible count and on worst-case power, and also on
   F1 / F0.
2. **Second place is not.** CA (axisymmetric, f/D 0.40, 2 m sub) beats the baseline OC only at 80 % and at 1.0 mm
   (where all powers scale by the same 1.045, so the ranking cannot change except through cases crossing the cap).
   At 75 % and 85 % and on the 18–24 km envelope the OC is second. The OC's weakness is confined to 15–17 km at
   30 deg / heading 90 (its worst case is there in every full-envelope variant); without 15–17 km it ties OG on
   feasible count (92/98) and is 1.5 % worse in worst power. CA's weakness is the long-range slant cases
   (24 km 30 deg), which no focusing fixes. On F1 (hexapod) CA stays ahead of OC in every full-envelope variant.
3. **Target sensitivity is large.** 80 → 85 % costs 21–30 % of the feasible cases (OG 132 → 102) and moves the worst
   case of OG and CA to 15 km 30 deg; 80 → 75 % gains 5–16 cases. No design meets the 85 kW cap everywhere in any
   variant (best: OG 137/140 at 75 %).
4. **Surface 1.0 mm** costs 11–14 feasible cases and +4.5 % power for every design; the ranking is unchanged.
5. **At 18–24 km a fixed sub suffices**: F0 equals F2 in feasible count and worst power for all three designs; sub
   motion is needed only for 15–17 km.

Limits: OG and OC at 75 / 85 % use the stored 80 % settings plus a re-run per-case pattern search, not a fresh
line/band; F2 is therefore an upper bound (as at 80 %). Only the three designs were re-scored; another screening
point could overtake CA/OC under 75 / 85 %.
