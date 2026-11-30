# Horn physics: upgraded model and full-wave / measured benchmarks

Scripts:
* `validation/horn_physics_benchmarks.py` writes `horn_physics_benchmarks.json`; `horn_physics_plots.py` writes
  `validation/horn_physics/*.png`.
* `validation/horn_phase_designs.py` covers the design horns and writes `horn_phase_designs.json`.
* `validation/power_beaming_benchmarks.py` runs the measured power-beaming link.
* The plain-cone map script (`cone_summary.py`) lived in the deleted `work/session_2026-10-14/` scratch tree (recoverable from git history).
* Tests: `tests/test_horn_mm.py`.

All runs are from 14 Oct 2026.

## 1. What changed in `beamdesign/horn.py`

`horn.use_physics("full")` is the default. `horn.use_physics("legacy")` reproduces the previous model exactly: patterns,
phase centres and geometry were checked to be identical to the old code.

| Item | Legacy | Full (new) |
|---|---|---|
| Aperture phase | Quadratic, exp(−j2πS(ρ/a)²) | Exact spherical wave from the flare apex: k(√(R0² + ρ²) − R0) |
| Obliquity | One Huygens factor (1 + cos θ)/2 for all modes | Per mode: E-plane (1 + y cos θ)/2, H-plane (y + cos θ)/2, with y = β/k for TE11 and k/β for TM11 (as `horn_mm.radiate`) |
| Practical phase centre | Grid search −0.2…3λ: **capped at 3λ** | Vectorised search −2…40λ |
| Dual-mode step and phasing | First-order overlap at the step, TM11 carried to the aperture by a power rule. No reflections, evanescent modes, step phase or flare-generated TM11 | r1 (step size) and Lp (phasing length) iterated with full mode matching of the whole horn until the aperture TM11/TE11 equals the target in amplitude and phase. Falls back to a 2-D search when the two do not separate |
| Basis | — | `cyl_from_alpha` / `alpha_from_cyl`: a spherical TE11 wavefront carries TM11 in the cylindrical-mode basis that mode matching uses at the mouth. Ignoring this double-counts the curvature (see 4.3) |
| Verification | — | `FeedPattern.from_mm(result, θ0)`; `mm_check(fp, hg)` mode-matches every `horn_geometry` profile; the designer records it for the chosen horn (`horn_fullwave_check`) |

## 2. Legacy vs mode matching on plain cones (radius 1–4λ, S 0.05–0.3, 5.79 GHz, 19 horns)

Errors are against mode matching.

| Quantity | Legacy rms / max | Full rms / max |
|---|---|---|
| Gain | 0.13 / 0.33 dB | 0.11 / 0.28 dB |
| −10 dB width, E-plane | 1.1 / 4.2° | 0.7 / 2.8° |
| −10 dB width, H-plane | 0.2 / 0.6° | 0.2 / 0.6° |
| Peak cross-pol | 0.3 / 0.8 dB | 0.3 / 0.8 dB |
| Phase centre | **2.6 / 9.0λ** | **0.16 / 0.43λ** |

- **Phase centre (main error):** legacy clamps at 3λ, while 4λ cones at S 0.3 have their phase centre 12λ inside.
- **E-plane width:** the legacy error grows with flare angle, up to 4.2° at 1.5λ, S 0.3 (23.6°). The cause is TM11
  generated along the flare, which no TE11-only aperture model contains.

## 3. Benchmark verdicts

Each horn was rebuilt from its published geometry, with nothing fitted. Assumptions are listed per case in the JSON.
Errors are model − published.

| Source (solver) | Quantity | Legacy | Full | Mode matching | Verdict |
|---|---|---|---|---|---|
| Wade 2006, 39 dual-mode horns (HFSS) | Gain rms / max | 0.39 / 1.27 dB | 0.38 / 1.33 dB | 0.39 / 1.33 dB | Pass |
| | −10 dB width rms | 4.4° | 4.8° | 4.8° | Pass for ≥ 1.7λ; 1.5–1.8λ long-flare outliers (up to −20°) are the known small-horn limit |
| | Phase centre rms / max | **1.03 / 4.0λ** | **0.31 / 0.91λ** | 0.37 / 1.11λ | **Fixed** (6λ horn: legacy 3.0λ, full 6.1λ, HFSS 6–7λ) |
| Topal 2026, conical CP (HFSS / CST) | Gain vs HFSS | −0.04 dB | −0.10 dB | −0.15 dB | Pass (CST is 1.5 dB below HFSS; all models side with HFSS) |
| | H-plane HPBW vs HFSS | +0.1° | +0.1° | +0.3° | Pass |
| | 3 dB-AR half-angle | +0.25° | +0.25° | +0.75° | Pass |
| Cheng 2016, 7λ cone (FEKO MLFMM + measured HPBW) | Gain | +0.10 dB | +0.06 dB | +0.14 dB | Pass |
| | HPBW E/H | ≤ 0.19° | ≤ 0.20° | ≤ 0.27° | Pass |
| | E-plane SLL | +0.1 dB | +0.2 dB | −0.4 dB | Pass |
| Pereira 2022, 5.8 GHz cone (CST) | Gain vs 19.7 dB (CST peak, Fig. 2b colour scale; 19 dB in Table 2 is the design target) | +0.14 dB | −0.01 dB | +0.04 dB (19.74 dBi with the 19.3 mm guide implied by the measured cutoff) | **Pass** (corrected 15 Oct 2026; the earlier comparison against 19.0 dB was wrong) |
| ANSYS Potter, 3 horns (HFSS) | −10 dB width rms | 2.6° | 1.7° | 1.9° | Pass |
| | Peak cross-pol | +12 dB | +13 dB | +11 dB | Inconclusive: the help page's geometry is ambiguous (λc, step position); full and mode matching agree with each other to < 0.1 dB on the 13 dBi horn |
| De Miguel 2019, sine² profiles A = 0…1 at 10/15/20 GHz (CST FEM, 12 cases) | Peak XP | 1.0 dB rms (A = 0) | 1.1 dB rms (A = 0) | 1.4 dB rms (all 12) | Pass |
| | SLL | — | — | 10 of 12 within 2.8 dB | Pass apart from 2 definition outliers: A = 1 at 15 GHz is the shoulder the note flags; A = 0 at 10 GHz is −12.4 dB published vs −23.7 dB here, while the profiled horns at 10 GHz agree to 0.2 dB |
| | Return loss | — | — | Throat only | Limit: matched mouth (15–20 GHz: −44 to −71 dB vs −31 to −38) |
| Zeng 2010, spline multimode horn (mode matching + measured) | Directivity at 33/39/45 GHz | — | — | +0.2 / +0.7 / +0.55 dB | Pass |
| | XP (< −30 dB) | — | — | −30.3 / −31.4 / −28.2 dB | Pass at 33–39 GHz; at 45 GHz 1.8 dB over, within the 1–2 dB the published 20-point profile approximation explains |
| | RL (< −28 dB) | — | — | −27.2 / −40 / −45 dB | Pass (33 GHz 0.8 dB over) |
| Leech 2011, 3-section multi-flare (MM + HFSS + measured) | FWHM at 230 GHz | — | — | 14.3° vs 14.7° | Pass |
| | XP (< −27 dB measured) | — | — | −29.6 / −32.4 / −26.3 dB | Pass at 210–230 GHz; 250 GHz 0.7 dB over |
| Yamasaki 2021, corrugated (CHAMP + measured) | HPBW at 230/285/345 GHz | — | — | rms 0.4° | Pass. Published "HPBW" read as a half-width: the paper's own 2.57 mm aperture beam radius gives a Gaussian FWHM of 10.9° at 230 GHz, so 6.2° cannot be a full width |
| | XP | — | — | −38/−44 dB vs −38/−43 (CHAMP) at 230/285 GHz | Pass; at 345 GHz −22 to −25 vs −33 (unpublished flare depth profile, bracketed) |
| Lambert 1990, corrugated (BOR-MoM + measured) | −20 dB width at 8 GHz | — | — | 36.3–38.1° vs 36° (MoM) / 40° (measured) | Pass |
| | Phase centre (measured 0.116 m) | — | — | 0.084 / 0.135 / 0.289 m at 8/10/12 GHz | Pass at 8–10 GHz (frequency of the measurement not stated) |
| Reitzig 1968, step converter (measured) | TM11/TE11 at b/a = 0.77 | 0.42 | — | **0.375** vs 0.38 needed | Pass; legacy overstates TM11 by 11 % |
| Rodenbeck 2022, 5.4 m reflector power-beaming link (PE + measured) | Focused HPBW at 1046 m | — | 0.41° (GO + Fresnel, two feed models) | — | Pass (0.40 / 0.42° measured). Focused peak 1384–1535 W/m² free space at 91.2 kW vs 1643 W/m² measured, within the unstated scan power and the +2.3 dB ground bounce. The "40 mm defocus" matches only if offset about 12 mm from the focus |

Plots:
* `validation/horn_physics/wade_scatter.png`
* `validation/horn_physics/error_summary.png`
* `validation/horn_physics/pattern_*.png` (one per horn: E/H co-pol and 45° cross-pol, legacy / full / mode matching,
  with published widths marked)

## 4. Findings

1. **The phase-centre cap was the legacy model's one large error.** It caused errors of up to 9λ on cones and 4λ on
   the Wade horns. Removing it brings the phase centre within 0.3–0.4λ rms of HFSS and mode matching.
2. **Plain-cone gain, beamwidth and cross-pol were already good:** 0.1–0.3 dB, under 1° at practical flares, and
   0.3 dB. The spherical phase and per-mode obliquity improve them only slightly.
3. **Basis trap.** Mode matching reports TM11 in the cylindrical-mode basis at the mouth, where a spherical TE11
   wavefront already contains TM11: 0.19 at 2λ/S 0.12 and 0.71 at 5λ/S 0.4. Feeding that ratio into a
   spherical-phase aperture model double-counts the curvature; it gave up to 2.9 dB gain error on 6λ Wade horns before
   `alpha_from_cyl`.
4. **The first-order dual-mode step overstates TM11:** 0.42 vs the measured 0.38 (Reitzig).
   - The cylinder-to-cone junction and the flare also generate TM11, which mode matching captures.
   - On wide flares (above about 10°) the junction alone can exceed the target. A gentler flare (lower S) is then the
     fix, not a smaller step.
5. **Corrugated horns are solved correctly** (Yamasaki, Lambert), which opens the corrugated option for the LHCP feed.

## 5. Known limits

- **Matched mouth.** The aperture reflection is not modelled, so the return loss is the throat/flare part only. This is
  good for 2a > about 1.5λ.
- **No rim, outer-wall or flange diffraction.**
  - Horns under about 2λ: the −10 dB widths of broad beams can be 10–20° narrow (Wade 1.5λ long flare: 87° vs 107°).
  - Back lobes and far sidelobes are not predicted.
  - A GTD rim correction is the remaining optional item.
- **Body of revolution, m = 1 only.** There are no septum polarisers, probes or non-axisymmetric features. CP is ideal
  quadrature excitation of the TE11 pair.
- **PEC unless a conductivity is given.** Wall loss is per-mode textbook attenuation.
- **The analytic models contain TE11 (+ TM11) only.** They miss flare-generated TM11 and higher modes, giving E-plane
  widths up to 2.8° narrow at flares above 20°. Use `mm_check` or `FeedPattern.from_mm` for those.

## 6. Phase 1–3 design horns

All six are conical TE11 horns built to the legacy model at 5.79 GHz (`validation/horn_phase_designs.py`).

**The same built horn under the new physics.** Values are legacy / full analytic / mode matching. AR is the maximum within ±30° where the co-pol is within 20 dB of peak; ∞ means a co-pol null falls inside that region.

| Design horn (cone, taper, S) | Aperture | Gain (dBic) | Taper at θ0 (dB) | Phase centre (λ) | Peak XP (dB) | AR in cone (MM) | AR ±30° (MM) |
|---|---|---|---|---|---|---|---|
| Phase 1: 0.7 m offset Gregorian (200 W, 20 m) (38°, 14 dB, 0.12) | 93.1 mm | 14.27 / 14.27 / 14.22 | -14.00 / -13.99 / -13.89 | 0.259 / 0.265 / 0.254 | -19.2 / -19.3 / -19.1 | 10.7 dB | 4.8 dB |
| Phase 2: 5 m offset Gregorian (160 m) (38°, 24 dB, 0.12) | 165.4 mm | 19.18 / 19.18 / 19.16 | -24.00 / -23.98 / -23.96 | 2.506 / 2.504 / 2.515 | -18.5 / -18.5 / -18.5 | ∞ | ∞ |
| Phase 3: Cassegrain (Kildal) (22°, 18 dB, 0.12) | 173.1 mm | 19.57 / 19.57 / 19.56 | -18.00 / -17.98 / -17.87 | 1.204 / 1.211 / 1.133 | -18.5 / -18.5 / -18.7 | 24.7 dB | ∞ |
| Phase 3: offset Cassegrain (22°, 16 dB, 0.12) | 164.8 mm | 19.14 / 19.14 / 19.14 | -16.00 / -15.99 / -16.03 | 0.983 / 0.990 / 0.939 | -18.5 / -18.5 / -18.5 | 17.0 dB | ∞ |
| Phase 3: offset single (22°, 20 dB, 0.12) | 181.5 mm | 19.98 / 19.98 / 19.96 | -20.00 / -19.97 / -20.04 | 1.488 / 1.495 / 1.438 | -18.5 / -18.5 / -18.5 | ∞ | ∞ |
| Phase 3: 35 m offset Gregorian, refocused (32°, 20 dB, 0.12) | 127.2 mm | 16.94 / 16.94 / 16.91 | -20.00 / -19.95 / -19.93 | 0.694 / 0.702 / 0.637 | -18.7 / -18.7 / -19.0 | ∞ | 19.4 dB |

**What changes:**
- **Gain, edge taper and phase centre:** they move by at most 0.06 dB, 0.13 dB and 0.07λ. Every design horn is under the old 3λ cap, so the Phase 1–3 power and coverage results stand.
- **Axial ratio:** a plain conical horn cannot meet the LHCP requirement. AR at the cone edge is 10–25 dB, and inside ±30° the co-pol nulls send it off the scale. The unequal E- and H-plane patterns of TE11 cause this, and all three models agree.

**Proposed dual-mode replacements, designed and verified with full physics.** The process:
1. `dual_mode_alpha` picks the TM11 level for least cross-pol in the cone.
2. Mode matching sets the step (r1 → r_s) and the phasing length Lp.
3. S is lowered until AR < 3 dB within ±30° by mode matching; the shortest compliant horn is kept.

| Replacement for | S | Aperture | r1 → r_s | Lp | Flare length | Gain (dBic, MM) | Peak XP (MM) | AR in cone (MM) | AR ±30° (MM) | S11 |
|---|---|---|---|---|---|---|---|---|---|---|
| Phase 1: 0.7 m offset Gregorian (200 W, 20 m) | 0.12 | 107.4 mm | 32.85 → 39.47 mm | 113.7 mm | 174 mm | 14.78 | -36.7 dB | 0.95 dB | **0.56 dB** | -26.9 dB |
| Phase 2: 5 m offset Gregorian (160 m) | 0.12 | 138.2 mm | 31.44 → 39.47 mm | 70.0 mm | 232 mm | 16.98 | -36.0 dB | 3.08 dB | **1.18 dB** | -30.0 dB |
| Phase 3: Cassegrain (Kildal) | 0.12 | 200.8 mm | 31.64 → 39.47 mm | 156.1 mm | 644 mm | 20.20 | -33.7 dB | 1.49 dB | **2.00 dB** | -33.6 dB |
| Phase 3: offset Cassegrain | 0.05 | 186.8 mm | 31.62 → 39.47 mm | 123.2 mm | 1094 mm | 19.64 | -33.3 dB | 1.04 dB | **2.14 dB** | -34.1 dB |
| Phase 3: offset single | 0.12 | 210.2 mm | 31.86 → 39.47 mm | 142.9 mm | 694 mm | 20.59 | -33.6 dB | 2.24 dB | **2.09 dB** | -30.9 dB |
| Phase 3: 35 m offset Gregorian, refocused | 0.08 | 143.9 mm | 31.16 → 39.47 mm | 21.5 mm | 302 mm | 17.40 | -34.8 dB | 2.02 dB | **1.40 dB** | -39.1 dB |

**Notes on the replacements:**
- **All six meet AR < 3 dB within ±30°** (0.6–2.1 dB), with peak cross-pol −33 to −37 dB.
- **Gentler flares:** the 35 m offset Gregorian horn needs S = 0.08 (302 mm flare), because at S = 0.12 its 11° flare junction makes too much TM11. The offset Cassegrain horn needs S = 0.05, which makes a 1.09 m flare; a corrugated horn (benchmarked in section 3) is the more compact LHCP option for that one.
- **Larger apertures:** dual-mode horns are larger than the conical horns for the same taper (93→107 mm up to 165→187 mm). For the three current offset Gregorian designs the design tool's own clearance check passes with them (section 8).
- **Phase 2:** AR over its 38° cone edge is 3.1 dB (beyond ±30°).
- **Single-frequency design:** the step is designed at 5.79 GHz only (TM11 phase drift is about ±20° over ±1.5 %). A magnetron's frequency pulling should be checked against this.

## 8. Dual-mode horns in the current Phase 1–3 reflector designs

`validation/dualmode_designs.py` (results in `validation/dualmode_designs_p{1,2,3}.json`). Each design is redesigned with its dish, cone and taper kept and the horn pinned; the geometry trial, the sub moves and the source power are re-optimised. The design tool's clearance check runs on the actual horn, so a blocked geometry is rejected. Three feeds:
- **conical:** the original TE11 horn under the full analytic physics;
- **dual:** the section 6 dual-mode horn, analytic pattern;
- **dual MM:** the same horn with its mode-matching pattern placed in the feed cache. Aperture field, spillover, phase centre and near field all use the full-wave feed.

P2 is fixed focus and has to spread its spot over a 2.24 m rectenna at 160 m. The conical horn's own phase error defocuses that spot; the dual-mode horn does not. With the taper pinned at 24 ± 2 dB, the dual-mode horn therefore lost coverage (57 % vs 77 %), so its variants search tapers 22/26/30 dB.

| Design | Feed | Horn aperture / flare | Taper | Source power | In band | Aperture eff. | Gain | Horn AR ±30° (MM) |
|---|---|---|---|---|---|---|---|---|
| P1 0.7 m OG, 20 m | conical | 93.1 / 104 mm | 14 dB | 198.0 W | 97 % | 59.8 % | 30.33 dBic | 4.8 dB |
| | dual | 107.4 / 173 mm | 14 dB | 189.2 W | 99 % | 64.7 % | 30.67 dBic | 0.56 dB |
| | dual MM | same | 14 dB | **188.5 W** | 99 % | 64.8 % | 30.68 dBic | 0.56 dB |
| P2 5 m OG, 160 m | conical | 173.6 / 478 mm | 26 dB | 642.7 W | 77 % | 35.0 % | 45.08 dBic | ∞ |
| | dual | 181.6 / 389 mm | 30 dB | 549.3 W | 77 % | 36.5 % | 45.26 dBic | 1.75 dB |
| | dual MM | same | 30 dB | **552.0 W** | 77 % | 35.8 % | 45.17 dBic | 1.75 dB |
| P3 35 m OG refocused, 25–40 W/m² | conical | 127.3 / 231 mm | 20 dB | 88.3 kW | 80 % | 59.1 % | 64.26 dBic | 19.5 dB |
| | dual (S 0.08) | 143.9 / 302 mm | 20 dB | 79.4 kW | 80 % | 65.6 % | 64.71 dBic | 1.40 dB |
| | dual MM | same | 20 dB | **79.8 kW** | 80 % | 65.5 % | 64.70 dBic | 1.40 dB |

P3 source power per altitude row (kW): conical 61.1 / 64.5 / 71.4 / 79.6 / 88.3; dual MM 56.1 / 58.3 / 64.7 / 72.0 / 79.8.

**What changes:**
- **Every design gets cheaper and meets the LHCP horn requirement.** Source power drops 5 % (P1), 14 % (P2) and 10 % (P3), because the dual-mode horn's equal E/H beams raise the aperture efficiency by 1–6 points.
- **P3 fits the magnetron.** The conical horn needs 88.3 kW at the top altitude, above the 78–85 kW magnetron. The dual-mode horn needs 79.8 kW.
- **Clearance:** all three geometries stay clear with the larger horns; no design was rejected.
- **Analytic vs mode-matching feed patterns:** they agree to 0.4 % in source power and 0.7 points in efficiency (P2's 30 dB taper is the largest difference). The analytic dual-mode model is therefore adequate for design, and mode matching is the check.
- **P2 still misses its 80 % coverage target** with every feed (77 %). This is the fixed-focus 5 m dish at 160 m, not the horn.
- **Caveat on P2's horn:** its AR at the 38° cone edge is 13 dB. The co-pol there is 30 dB down, and the rectenna AR is unaffected (section 9).

## 9. Polarisation through the whole chain at the rectenna

`validation/polarisation_current_designs.py` (results in `validation/polarisation_current_designs.json`). Same three variants. The chain:
1. GO vector trace feed → sub → main with PEC reflections gives the aperture cross/co ratio Q.
2. The co field (the package aperture field with each row's own sub move) and the cross field A·Q are both Fresnel-propagated to every rectenna cell.
3. AR is computed per cell.

Each run is repeated with a polariser defect of 0, 0.5 and 1 dB on-axis AR. Values are the mean / max AR over the rectenna (dB), worst range row.

| Design | Feed | Aperture cross-pol | Polariser 0 dB | Polariser 0.5 dB | Polariser 1 dB |
|---|---|---|---|---|---|
| P1 | conical | −16.4 dB | 0.16 / 0.44 | 0.51 / 0.89 | 0.99 / 1.37 |
| | dual MM | −34.9 dB | 0.02 / 0.05 | 0.50 / 0.53 | 1.00 / 1.03 |
| P2 | conical | −11.8 dB | 0.40 / 1.01 | 0.62 / 1.50 | 1.05 / 2.01 |
| | dual MM | −27.4 dB | 0.12 / 0.29 | 0.51 / 0.70 | 1.00 / 1.20 |
| P3 | conical | −14.3 dB | 0.44 / 1.69 | 0.92 / 2.16 | 1.43 / 2.65 |
| | dual MM | −33.6 dB | 0.04 / 0.14 | 0.53 / 0.64 | 1.04 / 1.14 |

The analytic dual-mode pattern gives slightly lower values (P3 0.03 / 0.09 dB at 0 dB polariser defect). Every rectenna cell is below 3 dB in all cases.

**What it shows:**
- **The offset dual cancels most of the feed's cross-pol at the rectenna.** The Mizugutch condition removes the geometric cross-pol, and the feed's own E ≠ H term has an e^{2jφ} azimuthal dependence that nulls on the beam axis. So even the conical horn, at −12 to −16 dB aperture cross-pol, gives only 0.2–0.4 dB mean AR.
- **With the conical horn, the horn and the polariser add up.** P3's worst cell reaches 2.65 dB with a 1 dB polariser, close to the 3 dB limit.
- **With the dual-mode horn, the polariser defect alone sets the rectenna AR** (0.5 → 0.53, 1 → 1.03–1.14 dB). The polariser's on-axis AR is the hardware number to specify.
- **Limit:** Q is traced with the sub at its designed position. The refocus moves of P3 are ≤ 16 mm on a 35 m dish, which leaves the polarisation map unchanged to first order. The co field does use each row's moved sub.

## 7. Physics-review items

| Item | Status |
|---|---|
| Phase-centre cap (C3) | Fixed (section 4.1); Wade rerun (section 3) |
| Rerun Pereira | Done. With the horn mouth at d_in − z0 and the phase centre behind it: legacy 3.0λ → focus 2.45 m; full 3.34λ → 2.35 m; measured 2.45 m. Removing the cap does not improve this case (the legacy value matched by coincidence); both are within 4 % |
| `po_dual` sign bug | Not described anywhere in the repo. The phase-centre re-reference sign in `po_dual.horn_feed` was tested directly against the horn's mouth field radiated as a Huygens source: the code's sign gives 46° phase spread over the cone vs 214° flipped, and `horn_feed` matches the mouth-source phase to < 0.5°. **No sign error found**; the original finding needs its description to check anything else |
| Use real feed patterns instead of cos^q | Available: `FeedPattern.from_mm` / `mm_check`. The SR40-A and Mishra feeds are proprietary, so the 1 dB cos^q offset there cannot be re-tested with their real horns |
| Offset Cassegrain 35 m PO anomaly at 55 kft (scaled PO 15.6 % rms, PO/GO 0.86, sub samples halved) | **Resolved, not a code bug.** The sample count drops because the moved sub sits farther from the feed; the sub area is conserved (1.267 m² at every move). The result is mesh-converged: sub step λ/5 → λ/10 gives 15.57 → 15.50 %, main step λ/3 → λ/5 is unchanged. The cause is the scaled check itself: it keeps T but shrinks the sub, so at 1/4 scale the +201 mm move is 11.5 % of the sub diameter (2.9 % at full scale), and the feed power on the sub falls 21 % (2.5 % at full scale). Sub-edge diffraction, which GO misses, grows with it. At s = 0.35 the error falls to 9.1 % rms (PO/GO 0.92), ~ s^-1.7, which extrapolates to 1–2 % (≈ 0.05–0.08 dB) at full scale, in line with the other rows (2.7 %). The po_dual.py:148 RuntimeWarning comes from rays that miss the sub (NaN) and are masked afterwards, so it is harmless. Evidence: `work/session_2026-10-14/po_conv/` |
| Elliptical / shaped-sub reflector run | Done as a bound + real-antenna test (section 10): not warranted for the 35 m round dish |

## 10. Power savings from a shaped beam (30–45 m) and whether a shaped/elliptical sub is warranted

**Bound** (`validation/fanbeam_bound.py`, logs `designs/fanbeam_bound_L*.log`). An idealised separable L × L aperture on the 12-panel wing rectenna, 25–40 W/m², 80 % in band, 55–75 kft. The best "shaped" aperture always keeps the full length on both axes (Lx = Ly = L), so the saving comes from per-axis taper and focus, not from narrowing the aperture. Its square reference sits on a coarse focus grid, so `validation/fanbeam_astig.py` (results in `designs/fanbeam_astig_40.json`) redoes it on a fine curvature grid. The fine grid lowers the round reference by 4–10 % and reproduces the bound's shaped value to within 1 %. It splits the saving into its parts:

| L | Round, one focus (W) | Own taper per axis | Fixed astigmatism + own tapers | Fixed astigmatism, round horn | Each axis refocused per altitude (adaptive) |
|---|---|---|---|---|---|
| 30 m | 56 343 | 0.988 | 0.953 (0.03 λ) | 0.953 | 0.951 |
| 35 m | 51 812 | 0.902 | 0.870 (0.07 λ) | 0.892 (8 dB, 0.20 λ) | 0.851 |
| 40 m | 48 281 | 0.981 | 0.816 (0.10 λ) | 0.889 | 0.791 |
| 45 m | 48 583 | 0.999 | 0.719 (−0.19 λ) | 0.834 | 0.702 |

Values are power ratios to the round reference. Brackets give the astigmatism as edge path in wavelengths.

**What the bound says:**
- **A static astigmatic (shaped) surface keeps nearly all of the adaptive saving**, so nothing has to move in flight.
- **The astigmatism is small:** 0.03–0.2 λ of edge path (2–10 mm).
- **The saving grows with dish size:** 5 % at 30 m, 11–13 % at 35 m, 28 % at 45 m.

**The real 35 m offset Gregorian** (P3 with the mode-matched dual-mode feed; `validation/og_astig.py`, results in `designs/og_astig.json`). A static astigmatic aperture phase −k Δ y²/2 is added, and every row's sub move and source power is re-optimised as in the design. Δ = 0 reproduces the design (79 757.7 W).

| Taper | Δ (10⁻⁵ /m) | Edge waves | Source power | Top altitude row | Lowest altitude row |
|---|---|---|---|---|---|
| 20 dB | 0 (the design) | 0 | **79.76 kW** | 79.76 kW | 56.1 kW |
| 20 dB | +2 | 0.06 | 110.3 kW | 79.67 kW | 110.3 kW (far setting) |
| 20 dB | −1 / −2 / −4 | −0.03 … −0.12 | 80.0 / 80.3 / 80.8 kW | 80.0–80.8 kW | 53–55 kW |
| 14 dB | 0 | 0 | 137.5 kW | **74.05 kW** | 137.5 kW (far setting) |
| 14 dB | +9 | 0.27 | 97.3 kW | 78.1 kW | 82.5 kW (row 2: 97.3 kW) |
| 8 dB | 0 … +9 | 0 … 0.27 | 136–172 kW | 78.6–84.5 kW | 98–159 kW |

**What it shows:**
- **The idealised saving does not transfer to this antenna.** A static astigmatism gains at most 0.1 % at the design's 20 dB taper. The offset Gregorian's sub move already makes the moved ellipsoid astigmatic (offset_gregorian.py:14), and the design's 2-D sub-move search uses it.
- **The real conflict is taper vs altitude.** A 14 dB horn would cut the top-altitude (binding) row by 7 %, to 74.0 kW. But the low-altitude rows then miss 80 % in band near their nominal sub move. The only settings that meet the target there are far ones (≈ −88, +78 mm) at 2× the power.
- **The design sits on a coverage cliff at the lowest altitude.** Even at 20 dB, a 0.03 λ change can flip that row from 56 kW to a far setting at 110+ kW. It is not the binding row today, but it is fragile. The margin-based robust scoring (`beamdesign/robust.py`) is the right tool to size it.

**Verdict:**
- **No shaped/elliptical-sub design for the 35 m round dish.** The run shows < 0.1 % to gain, against a non-standard surface.
- **Larger dishes could justify one.** A fixed astigmatic shaping is worth a synthesis only from about 40 m, where the bound reaches 11–18 % with a round horn. Even then, the saving must first survive the real antenna's sub-move refocus, as checked here.
- **The lever with measured headroom is the altitude-dependent illumination:** 14 dB suits the top altitude and 20 dB suits the bottom. It is worth ~7 % at 35 m. It needs an extra defocus range at low altitude (a larger sub travel, which also widens the spot) rather than a new surface; this is untested.


## 11. Regression protection and approximation upgrades (16 Oct 2026)

**Design-level regression tests.**
- `tests/test_golden_designs.py` re-evaluates four reference designs from their saved choices and pins the power, coverage and efficiency at every altitude to 1e-5 relative. The four are P1, and the 35 m offset Cassegrain, axisymmetric Cassegrain and offset Gregorian. It also pins the Phase 3 CSV export: grid extent and the check values.
- A switch back to the legacy horn physics fails all four designs, which shows the test catches real changes. After an intended change, run `python tests/test_golden_designs.py --update`.

**Validation scripts.**
- `tests/test_validation_scripts.py` targets the bug classes that actually happened:
  - the Pereira horn placed at the focus instead of d_in − z0;
  - a sweep that moved the Rx as well as the Tx;
  - pinned link values;
  - the PO diffraction loss of P1.
- Mode-matched feeds are now a spec option (`feed_model = "mode_matching"`, honoured by `horn.feed` and set wherever the horn type is). This replaces writing into `horn._CACHE` from the scripts. It works in worker processes and reproduces the injected results exactly (P1 188.5 W with 1 or 3 workers).
- `compare35` uses `designer.horn_of` to read horn parameters from a design choice, the source of an earlier tuple-parsing bug.

**Polarisation trace with the sub moved.** `pol.trace` and `pol.aperture_ratio` now take the sub translation T for offset duals:
- the ray meets the moved quadric exactly (`po_dual.sub_hit`, shared with the PO sub currents);
- the main dish is reached by a general line–paraboloid intersection, with true surface normals at both reflections.

Tests: at T = 0 it reproduces the focal-point closed form to 1e-7, and moved-sub hits satisfy the moved quadric to 1e-9. On the 35 m offset Cassegrain, even the 325 mm move changes the aperture cross-pol by only 0.15 dB, and the rectenna AR (≤ 0.07 dB) not at all.

**Subreflector diffraction by physical optics** (`po_dual.sub_diffraction_db`, `validation/sub_diffraction_po.py`). PO sub currents radiate exactly onto the main dish, and the power intercepted is compared with GO, i.e. all feed power, co- and cross-polar, inside the sub-rim cone. This converges to 0.01 dB in both the sub and main sampling.

| Design | Sub size | PO loss | Table 8-4 (default) | Required power, table → PO |
|---|---|---|---|---|
| P1 0.7 m offset Gregorian | 6 λ | 0.30 dB | 0.56 dB | 197.6 → 186.3 W |
| P2 5 m offset Gregorian | 24 λ | 0.02 dB | 0.19 dB | 620.7 → 595.8 W |
| 35 m offset Cassegrain | 101 λ | 0.06 dB | 0.15 dB | 73.98 → **72.42 kW** (exact re-evaluation) |
| 35 m offset Gregorian | 169 λ | 0.01 dB | 0.10 dB | 80.98 → **79.24 kW** (exact re-evaluation) |

- **The table is conservative by 0.09–0.26 dB** for every offset dual.
- **Spec option** `sub_diffraction = "po"` uses the PO value in an offset dual's final evaluation. The horn search still ranks with the table, and the axisymmetric designs keep the table, so the default stays `"table"` for like-for-like comparisons.
- **A pitfall found on the way:** `FeedPattern.frac_within` is the co-polar fraction only (correct for its users, which want co-polar power reaching the aperture). As a GO intercept reference it gave an impossible "negative loss" on the P2 conical horn, which has about 6 % cross-polar power inside the cone.

**Full-scale vector PO of the recommended design** (35 m offset Cassegrain, `designs/compare35_newphysics/fullscale_po_oc.log`; 108 k sub × 3.23 M main samples, Numba). At 75 kft, the altitude that sets the requirement (sub move −81/+31 mm), the result over the −3 dB spot is:
- PO / GO mean density 1.009;
- peak 1.001;
- rms difference 1.0 %;
- −3 dB width 39.4 vs 38.1 m.

The GO side here carries the table's diffraction loss, which is 0.09 dB too high, so PO agrees with GO plus PO diffraction to about 1 %. The scalar GO + Fresnel maps are therefore validated at full scale and full range, where before only scaled checks existed.

At 55 kft, with the largest sub move (−325 / +112 mm):
- PO / GO mean density 1.021, peak 1.016, rms difference 2.2 %, −3 dB width 31.5 m in both.
- The 2.1 % excess is almost exactly the table's overstated diffraction (0.09 dB ≈ 2.1 %). With the PO diffraction value, GO and full vector PO agree to about 0.1 % in mean density.
- The large refocus move is therefore modelled correctly. The 13.8 % deficit the 1/4-scale check showed for a similar move was entirely a scaling artefact (section 7).
