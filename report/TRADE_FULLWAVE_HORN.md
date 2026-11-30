# Trade finalists with the full-wave horn (TSP3)

Task: report/TRADE_STUDY_PLAN.md §2/§5, "horns analytic in screening, full-wave for finalists". The top 2 TS4
screening points (D:\rd-TS4\designs\trade\summary.json, read only) get the dual-mode horn solved by mode matching
(`horn_mm`). The 140-case power matrix and focusing are then re-run with `feed_model="mode_matching"`.

* `offset_gregorian_H2`, choice [20, 14, 0.05]: θ0 20°, 14 dB taper, S 0.05, aperture radius 97.0 mm, α 0.469.
* `cassegrain_fd0.40_sub2.0m_H2`, choice ['equal_blockage', 0.0, 38.0, 16.0, 0.12]: f/D 0.40, 2.0 m sub, θ0 38°,
  16 dB taper, S 0.12, aperture radius 56.9 mm, α 0.431.

Script: `validation/trade_fullwave_horn.py` (`horn`, `tune`, `same`, `matrix`, `table`). Results are in
`designs/trade_fullwave/<key>/` (gitignored).

Fixed inputs for all runs: 5.8 GHz, 0.75 dB feed line, input guide radius 22.209 mm (WC175), D = 35 m. The
140 cases are 15–24 km × 0–30° × wing headings 0/90°, with an 85 kW cap. Ranking is the F2 feasible count, then the
F2 worst case.

## 1. Three horns

| Label | Horn |
|---|---|
| **analytic** | The screening model: aperture field TE11 + α TM11 with spherical phase (`horn.FeedPattern`). |
| **mm (library)** | `horn.feed(model="mode_matching")`. `_mm_step` tunes r1 and Lp so that the aperture TM11/TE11 equals the analytic target, then the profile `horn.horn_profile` is solved (n_evan 8, λ/40). That profile **starts at the pre-step radius r1, not at the WC175 guide**. |
| **mm + WC175, re-tuned** | The physical horn: WC175 guide (0.3 λ), a linear 1 λ (51.7 mm) up-taper to r1, 0.3 λ at r1, then the step, phasing section and flare. (r1, Lp) are re-tuned by Nelder-Mead on \|z/target − 1\| (n_evan 6, θ = 0), then solved at n_evan 8. **This is the horn used for the main matrices.** |

The re-tune was needed because r1 lies at or above the TM11 cutoff radius (31.52 mm at 5.8 GHz). In both horns the
taper from 22.2 mm to r1 therefore couples TE11 into a propagating, or barely cut-off, TM11. That changes the
aperture mode mix (column "mm + WC175, not re-tuned" below).

Mode-count and step convergence (cassegrain horn, TM11/TE11 at the aperture):

| n_evan / dz | 6 / λ/40 | 8 / λ/40 | 12 / λ/40 | 8 / λ/80 | 16 / λ/80 |
|---|---|---|---|---|---|
| \|z\| / phase | 0.3625 / 28.66° | 0.3616 / 29.01° | 0.3598 / 29.29° | 0.3631 / 28.90° | 0.3614 / 29.30° |

That is < 0.8 % in amplitude and < 0.7° in phase, so the tuning settings (n_evan 6, θ = 0) are adequate.

**TM01.** WC175 passes TM01 at 5.8 GHz (cutoff radius 19.78 mm < 22.21 mm). TM01 is an m = 0 mode, so a TE11
(m = 1) excitation of an axisymmetric horn cannot couple to it (azimuthal orthogonality). `horn_mm` solves only
m = 1, and TM01 content is **exactly 0** in all three models. In hardware it can come only from asymmetry:
misalignment, ovality or a non-axisymmetric transition. That is a tolerance item for HFSS, not a pattern change.

## 2. Pattern comparison (θ0 = edge angle; taper = co-pol level at θ0 relative to boresight)

### offset_gregorian_H2 (θ0 20°)

| Metric | analytic | mm (library) | mm + WC175 not re-tuned | **mm + WC175 re-tuned** |
|---|---|---|---|---|
| Gain (dBic, pattern) | 20.000 | 19.996 | 19.964 | **20.009** |
| Gain (dBi, aperture power, incl. mismatch) | – | 19.944 | 19.946 | 19.991 |
| Taper co / E / H at θ0 (dB) | −14.00 / −13.76 / −14.25 | −13.98 / −13.70 / −14.26 | −13.86 / −13.35 / −14.30 | **−14.04 / −13.82 / −14.26** |
| Phase centre behind mouth (mm) | 19.05 | 18.94 | 32.36 | **19.38** |
| Phase efficiency | 0.99996 | 0.99996 | 0.99990 | 0.99996 |
| Cross-pol peak in cone (dB re co peak) | −44.8 | −43.3 | −31.8 | **−44.4** |
| Cross-pol power in cone | 3.2e-5 | 5.3e-5 | 1.35e-3 | 6.3e-5 |
| Spill beyond θ0 | 3.405 % | 3.395 % | 4.022 % | 3.359 % |
| TM11/TE11 aperture (cyl. basis), target 0.475 ∠ 7.13° | – | 0.477 ∠ 7.1° | 0.491 ∠ 17.0° | **0.472 ∠ 7.5°** |
| Mode power TE11 / TM11 / TE12 | – | 85.7 / 14.2 / 0.17 % | 84.9 / 14.9 / 0.17 % | 85.9 / 13.9 / 0.17 % |
| S11 (dB) | – | −35.0 | −29.2 | −28.3 |
| r1 / Lp (mm) | – | 31.588 / 98.07 | same | **31.526 / 92.69** |

### cassegrain_fd0.40_sub2.0m_H2 (θ0 38°)

| Metric | analytic | mm (library) | mm + WC175 not re-tuned | **mm + WC175 re-tuned** |
|---|---|---|---|---|
| Gain (dBic, pattern) | 15.253 | 15.594 | 15.875 | **15.289** |
| Gain (dBi, aperture power) | – | 15.470 | 15.757 | 15.252 |
| Taper co / E / H at θ0 (dB) | −16.00 / −15.61 / −16.41 | −17.79 / −17.99 / −17.13 | −20.09 / −19.75 / −17.18 | **−16.20 / −15.37 / −17.08** |
| Phase centre (mm) | 15.87 | 18.66 | 24.91 | **15.32** |
| Phase efficiency | 0.99967 | 0.99932 | 0.99774 | 0.99973 |
| Cross-pol peak in cone (dB) | −42.8 | −28.2 | −21.9 | **−34.1** |
| Cross-pol power in cone | 1.0e-4 | 4.2e-3 | 1.99e-2 | 1.05e-3 |
| Spill beyond θ0 | 3.41 % | 3.22 % | 5.93 % | 3.21 % |
| TM11/TE11, target 0.470 ∠ 18.76° | – | **0.362 ∠ 29.0° (missed)** | 0.254 ∠ 54.3° | **0.4675 ∠ 19.0°** |
| Mode power TE11 / TM11 / TE12 | – | 89.4 / 9.9 / 0.63 % | 94.3 / 5.1 / 0.54 % | 83.8 / 15.5 / 0.68 % |
| S11 (dB) | – | −31.4 | −24.2 | −25.7 |
| r1 / Lp (mm) | – | 34.753 / 99.97 (84 solves) | same | **32.677 / 105.06** |

## 3. Power matrix and focusing (140 cases; analytic TS4 → full wave)

### offset_gregorian_H2: re-tuned WC175 horn (2485 settings, 2484 s with 3 workers)

| Method | Worst kW | Feasible /140 | 15–17 km worst kW |
|---|---|---|---|
| F2 free | 93.17 → 93.18 (+0.01 %) | 132 → 132 | 88.49 → 87.44 (−1.19 %, flagged) |
| F1_feas hexapod | 93.17 → 93.18 (+0.01 %) | 132 → 132 | 88.49 → 87.44 (−1.19 %, flagged) |
| F0_feas fixed | inf → inf | 100 → 100 | inf → inf |
| F0 fixed (worst park) | 157.45 → 157.39 (−0.04 %) | 3 → 3 | 106.59 → 106.52 |

Per case (F2): mean −0.11 %, range −1.24 … +0.13 %. Eight cases are beyond 1 %, all lower powers.

### cassegrain_fd0.40_sub2.0m_H2: re-tuned WC175 horn (301 settings, 234 s)

| Method | Worst kW | Feasible /140 | 15–17 km worst kW |
|---|---|---|---|
| F2 / F1_feas | 100.95 → 101.06 (+0.10 %) | 119 → 119 | 87.47 → 87.25 (−0.26 %) |
| F0_feas | inf → inf | 96 → 96 | inf → inf |
| F0 | 144.54 → 144.47 (−0.05 %) | 31 → 31 | 96.98 → 96.80 |

Per case (F2): mean −0.00 %, range −2.19 … +0.12 %. Two cases are beyond 1 %, both lower powers.

### cassegrain_fd0.40_sub2.0m_H2: library mm horn, i.e. plain `feed_model="mode_matching"` (301 settings, 332 s)

| Method | Worst kW | Feasible /140 | 15–17 km worst kW |
|---|---|---|---|
| F2 / F1_feas | 100.95 → **104.39 (+3.41 %)** | 119 → **112** | 87.47 → 82.55 (−5.62 %) |
| F0_feas | inf → inf | 96 → 90 | inf |
| F0 | 144.54 → 139.40 (−3.56 %) | 31 → 44 | 96.98 → 92.06 (−5.07 %) |

Per case (F2): range −9.6 … +3.6 %, all 140 cases beyond 1 %. The OG library horn was not given its own matrix:
it meets its target, and at the same settings it is within −0.05…+0.02 % of the analytic horn.

### Same sub settings (the TS4 analytic F2 setting of every case, re-scored, refine off)

| Design | Analytic re-run vs TS4 | mm (library) vs analytic | mm + WC175 re-tuned vs analytic |
|---|---|---|---|
| OG H2 | 0.000 % max (reproduced) | −0.047 … +0.016 % | −0.096 … +0.012 % |
| Cassegrain H2 | 0.000 % max | −0.22 … +3.64 % (129/140 > 1 %) | −0.26 … +0.13 % |

The analytic re-run reproduces the TS4 matrices exactly: the baseline/identity check. At unchanged settings the
re-tuned full-wave horn moves every case by ≤ 0.26 %. The 1–2 % gains in the full matrices therefore come from
the per-case pattern search, which lands on slightly different optima. They sit inside TS1's measured
search scatter (−2.6 … +0.9 %), not in the feed.

## 4. Conclusion

* With the physical horn (WC175 input, step re-tuned by mode matching), **both finalists keep their screening
  results**: feasible count 132/140 (OG) and 119/140 (cassegrain), F2 worst within +0.10 %, and 15–17 km worst
  within −1.2 % (search scatter). The ranking is unchanged, so the analytic dual-mode model is adequate for screening
  these two horns, provided the real horn reaches the analytic TM11/TE11.
* The full-wave tuning, not the pattern model, is what matters. Where the TM11/TE11 is wrong, power changes by
  several percent. For the cassegrain, the library `horn.feed(model="mode_matching")` horn misses its target
  (0.36 ∠ 29° vs 0.47 ∠ 19°). That costs +3.4 % worst-case power and 7 feasible cases (119 → 112), even though it
  improves 15–17 km by 5.6 %.
* Cross-pol of the re-tuned cassegrain horn (−34 dB peak in the cone, 0.1 % power) is about 9 dB worse than the
  analytic −43 dB. It is still negligible for the power budget (0.1 %).

## 5. Things to look at (flags)

1. **`horn._mm_step` can miss its target without saying so.** Cassegrain: 84 solves, fallback grid, final error
   about 25 % in amplitude and 10° in phase. `horn.feed(model="mode_matching")` uses the result silently. A runtime
   warning when the tolerance is not met would catch it. Not changed here (outside this task's files).
2. **`horn.horn_profile` omits the WC175 lead-in.** The profile starts at r1, but r1 is at or above the TM11 cutoff
   (OG 31.59 mm vs 31.52 mm; cassegrain 34.75 mm). Adding a 1 λ taper from 22.209 mm without re-tuning changes the
   cassegrain taper by −4 dB and cross-pol by +21 dB, and moves the OG phase centre by +13 mm. The step must be tuned
   with the actual input transition. The HFSS build sheet should carry the re-tuned values: OG r1 31.526 mm,
   Lp 92.69 mm; cassegrain r1 32.677 mm, Lp 105.06 mm (1 λ linear taper from WC175, 0.3 λ at r1, step radius
   39.402 mm).
3. **The OG's re-tuned r1 (31.526 mm) is 5 µm from the TM11 cutoff radius.** The TM11 phase there is very sensitive
   to r1, so this is a fabrication-tolerance risk. Worth an HFSS sweep of r1 ± 0.05 mm, or a design with r1 clearly
   below cutoff and a longer phasing section.
4. The OG θ0 = 20° choice is the lowest value of its search grid [20, 26, 32, 38] (plan §6 edge risk, already in
   TS4's remit).

## 6. Runtimes (shared 12-core PC, other threads running)

| Step | OG H2 | Cassegrain H2 |
|---|---|---|
| mm feed (step tuning + solve) | 473 s (7 tuning solves; one full solve 79 s, 1.08 m flare) | 346 s (84 tuning solves; one full solve 8 s) |
| WC175 re-tune (Nelder-Mead) | 1885 s, 49 solves | 164 s, 51 solves |
| Same-settings re-score (21 / 9 settings; analytic / mm / WC175, 3 workers) | 54 / 124 / 112 s | 37 / 33 / 31 s |
| Full matrix (3 workers) | 2484 s (2461 settings + 24 refined) | 234 s (re-tuned), 332 s (library) |
