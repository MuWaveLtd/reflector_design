# Benchmark deep dive (16 Oct 2026)

Every external benchmark of `beamdesign`, arranged by stage of the model chain: horn → reflectors → propagation to
the rectenna → polarisation → whole design. Each source is written up in `literature/`. Each case is a script in
`validation/`, and the fast cases are pinned in `tests/` so a regression fails the suite.

**Verdict key:**
- **Pass:** agrees within the source's own uncertainty.
- **Partial:** some quantities agree and the rest are explained.
- **Fail:** disagrees, with the likely cause stated.
- **Open:** the cause is not known.

## Summary

| Stage | Cases | Pass | Partial | Fail / open | What it rests on |
|---|---|---|---|---|---|
| Feed horn | 16 | 12 | 2 | 1 open, 1 inconclusive | HFSS, CST, FEKO, mode matching, measured |
| Reflector optics | 9 | 4 | 4 | 1 open | GRASP PO, HFSS FE-BI, measured, Rusch PO |
| Propagation, focus and links | 14 | 10 | 1 | 2 fail (source data), 1 open | measured links, HFSS, CST, exact RS, telescope holography |
| Polarisation | 3 | 3 | — | — | GRASP PO, measured, HFSS |
| Whole design | 3 | 3 | — | — | full-scale vector PO, golden tests, independent PO code (PyPO) |

## 1. Feed horn

| Benchmark | Solver / data | Result | Verdict |
|---|---|---|---|
| Wade 2006, 39–44 dual-mode horns | HFSS | Gain rms 0.38 dB. −10 dB width rms 4.8°. Phase centre rms 0.31λ (was 1.03λ before the cap fix) | Pass |
| Topal 2026, conical CP horn | HFSS / CST | Gain −0.10 dB, HPBW +0.1°, 3 dB-AR half-angle +0.25° | Pass |
| Cheng 2016, 7λ cone | FEKO MLFMM + measured | Gain +0.06 dB, HPBW ≤ 0.2°, SLL +0.2 dB | Pass |
| De Miguel 2019, sine² profiles (12 cases) | CST FEM | Peak cross-pol 1.4 dB rms; SLL 10 of 12 within 2.8 dB | Pass |
| Zeng 2010, spline multimode horn | mode matching + measured | Directivity +0.2 to +0.7 dB; cross-pol and RL within spec at 33–39 GHz | Pass |
| Leech 2011, multi-flare 230 GHz: beamwidth | mode matching / HFSS / measured | FWHM 14.3° vs 14.7° | Pass |
| **Leech / Kittara 2008: cross-pol vs frequency (28 points)** | other mode-matching code | rms 1.9–2.1 dB. Null depth −35.1 vs −35.0 dB, but the null is 4 GHz (1.8 %) low | **Partial** |
| Yamasaki 2021, corrugated horn | CHAMP + measured | HPBW rms 0.4°; cross-pol matches CHAMP at 230/285 GHz | Pass |
| Lambert 1990, corrugated horn | BOR-MoM + measured | −20 dB width 36–38° vs 36°/40° | Pass |
| Reitzig 1968, step converter | measured | TM11/TE11 0.375 vs 0.38 | Pass |
| **Withington 1983, JPL Potter step horn: cross-pol vs frequency** | **measured** | Minimum at 8.52 GHz, −33.2 dB (measured 8.5–8.6 GHz, −32/−33 dB). rms 1.4 dB, correlation 0.97 | **Pass** |
| **Mhaske 2022, BHARAT dual-mode horn, 1420 MHz** | FEKO | H-plane widths ≤ 0.2°, gain −0.25 dB, pattern 0.48 dB rms over 0–30°. **E-plane −10 dB width +2.0° and sidelobe −4.7 dB too low** | **Partial**: rim and outer-wall diffraction are not modelled |
| **Kittara 2007, 700 GHz Potter horn B (flare break)** | mode matching (figures, ±0.7 dB) | Cross-pol within 0.5–1.6 dB; RL within 1.5 dB | **Pass** |
| **Kittara 2007, horn A (step 0.15 % above TM11 cutoff)** | mode matching (figures) | The model's cross-pol null sits at 680 GHz, where the paper shows its *worst* value (−33.8 vs −22.2 dB). Converged in mode count and step size | **Open**: needs an independent full-wave run |
| ANSYS Potter example | HFSS | Widths pass; cross-pol inconclusive (ambiguous geometry) | Inconclusive |
| Pereira 2022 horn | CST | 19.74 vs 19.7 dBi | Pass (corrected; was compared with the 19 dB design target) |

## 2. Reflector optics

| Benchmark | Solver / data | Result | Verdict |
|---|---|---|---|
| **Terada 1995: single offset dish vs Mizuguchi dual, cross-pol** | GRASP7 PO (+ measured single) | Single −21.28 vs −21.29 dB (measured −22.00); dual 1.8 m −47.24 vs −47.06; dual 2.4 m −48.40 vs −48.19 | **Pass** |
| **Terada: gain and efficiency** | GRASP7 PO | Gain within 0.05 dB at 6/14.25/30 GHz; efficiency within 0.7 points | **Pass** |
| **Terada: sub-tilt detuning ±4/8/12°, feed tilt ±10°** | GRASP7 PO (plot read-off ±1 dB) | All inside the read-off bands. GO gives the same values to 0.5 dB, so the detuning cross-pol is geometric | **Pass** |
| **Terada: 30 GHz dual cross-pol** | GRASP7 PO | −54.9 vs −58.15 dB. Converged; our PO residual follows 20·log(λ/Ds) and Terada's falls faster | **Open** |
| **Terada: spillover** | GRASP7 PO | GO 0.452 vs 0.453 dB; PO 0.62 vs 0.51 dB (the thesis doesn't define its spillover) | **Partial** |
| **Rusch 1964: Cassegrain efficiency vs taper and sub size** | PO (1964) | Trends match: optimum at 13 dB in both; taper steps −28.6 / +0.5 / −5.0 vs −28.6 / +0.2 / −4.3 points. Levels 1–2 points low: Rusch's feed pattern is unpublished and a Gaussian was substituted | **Partial** |
| Subreflector diffraction: PO vs Table 8-4 | Rusch + our designs | The table is pessimistic by 0.08–0.68 dB everywhere; PO is now available as `sub_diffraction = "po"` | Pass (the table is a bound) |
| SR40-A offset reflector | HFSS FE-BI + 3 codes + measured | Idealised cos^q feed gives 0.9 dB too high, as expected without the real dual-ridge feed | Partial |
| Mishra & Sharma, W-band offset | GRASP + HFSS-IE | 1.1–1.25 dB high, same feed-model reason | Partial |

## 3. Propagation, focus and power-beaming links

| Benchmark | Solver / data | Result | Verdict |
|---|---|---|---|
| NRL 2021 Fresnel-zone beaming | NRL tables + exact RS | +2.4–3.9 %; an exact RS sum agrees with the package to 0.1 % | Pass |
| Yi 2020, 1 m focused aperture | HFSS | Collection 1–7 points above HFSS (ideal aperture) | Pass, expected direction |
| Rodenbeck 2022, 5.4 m dish at 1 km, 91 kW | **measured** | HPBW 0.41° vs 0.40/0.42°; focused peak 7–16 % below measured (ground bounce up to +2.3 dB, scan power not stated) | Partial |
| Pereira 2022, 5 m double-reflector link | CST + **measured** | Full vector PO link: S21 about −2.1 dB loaded vs −1.95 best / −2.44 mean; sensitivity Table 5 matched except the vertical angle (pivot unknown) | Pass |
| **Dickinson & Brown 1975, JPL dual-mode horn → rectenna at 1.7 m, 630 W** | **measured** | Axial peak 1028 vs ~1100 mW/cm² (−6.6 %); collection 0.963 vs 0.96; profile within 0.25 dB to −14 dB; HPBW 12.4° vs 12.4° | **Pass** (with the package's cross-pol-minimising TM11 level; the textbook Potter level fails) |
| **Dickinson 1975, Goldstone 26 m → rectenna at 1.54 km** | **measured** | Azimuth widths at −1/−3/−6 dB within 0.02° (needs a (1−r²)² taper, not the parabolic one the note named); implied end-to-end efficiency 0.78–0.86 | **Pass** |
| **Backer 2019, focused 5.8 GHz reflectarrays** | HFSS | Focal shift, field ratio, spot width and −3 dB depth all inside the uniform-to-−6 dB taper bracket (focus at 10 m → peak 6.03 vs 6.036 m) | **Pass** |
| **Vaquero 2021, 28 GHz lens focused at 150 mm** | CST + **measured** | Peak 129.5 mm vs 125.6 (CST) / 130 (measured); offset-feed spots within 1.2 mm of CST. **Fresnel is inadequate here** (Fresnel number 2.2): exact RS is needed | **Pass** (exact RS) |
| **Zheng 2024, 2.4 m dish at 11 m** | measured (figure read) | Focus 10.95 vs ~11 m; density +8 %. −10 dB radius 0.98 vs ~1.2 m: no taper gives 1.2 m | **Fail**, likely the figure scale |
| **Zhu 2026, 37 GHz reflectarray to a UAV** | measured (figure read) | Collected-fraction trend reproduced; the source's amplitude formula is garbled | **Fail**, plausibility only |
| ALMA 12 m near-field holography | **measured** practice | Feed refocus for 315 m: 97.7 vs 96–98 mm; residual ±2.9 vs ±3 mm; Fresnel = exact RS to 0.01 dB | Pass |
| SMA 6 m, subreflector refocus at 250 m | ray-trace memo | Tightest focus 39.6 / 37.8 mm vs ~40 ± 2.5 mm (package's own Cassegrain geometry) | Pass |
| Rodenbeck defocus | measured | The "40 mm defocus" is only consistent if the offset is about 12 mm from focus | Open (source ambiguity) |
| Exact vs Fresnel, the package's own check | RS sums | Agree wherever the quartic term is small; at Phase 3 ranges it is about 3 × 10⁻⁹ m | Pass |

## 4. Polarisation

| Benchmark | Result | Verdict |
|---|---|---|
| Terada: Mizuguchi cancellation and RHCP | Circular cross-pol −48.19 vs −47.72 dB; no squint (0.0004°), against 0.089° for a single dish | Pass |
| Terada: CP beam squint of an 18.8λ offset dish | RHCP–LHCP separation 0.674–0.680° vs 0.686° (formula) / 0.700° (GRASP) / 0.750° (measured, second-hand); linear-pol squint of a 6λ dish −0.443° vs −0.45° | Pass |
| Topal conical CP horn: AR | 3 dB-AR half-angle within 0.25° of HFSS | Pass |

## 5. Whole design

| Benchmark | Result | Verdict |
|---|---|---|
| Full-scale vector PO of the 35 m offset Cassegrain (108 k sub × 3.23 M main samples) | Against GO + Fresnel: 1.0 % rms at 75 kft and 2.2 % at 55 kft (325 mm sub move). The 2 % is the table's overstated diffraction | Pass |
| Golden design tests | 4 designs and the Phase 3 export pinned to 1e-5; a known physics change is caught | Pass |

## 6. Independent second code: PyPO (17 Oct 2026)

`validation/pypo_crosscheck.py` reruns the recommended 35 m offset Cassegrain with **PyPO** 1.2.1 (Moerman et al., JOSS 2023, [github.com/PyPO-dev/PyPO](https://github.com/PyPO-dev/PyPO)), an independent C++ physical-optics code.

**Setup:**
- **Scale:** the antenna is scaled by s, the range by s², and each altitude keeps its own sub move.
- **Shared input:** the identical LHCP horn mouth field, sampled on PyPO's own grid.
- **Independent everything else:** PyPO builds its own feed currents, the subreflector and main dish surfaces, the reflector currents, and the radiation to the observation plane.
- **Subreflector rim:** PyPO's elliptical grid fits our rim exactly (0.0 λ residual). The cone/hyperboloid intersection with its apex at a focus is a planar ellipse.

| Scale (sub size) | Altitude, sub move | PyPO vs our PO: rms / mean / peak | Cross-pol RHCP/LHCP, PyPO vs ours | Both PO codes vs GO + Fresnel (mean) |
|---|---|---|---|---|
| 1/10 (about 10 λ sub) | 75 kft, −81/+31 mm | 0.51 % / 0.995 / 0.996 | — | 0.880 / 0.885 |
| 1/4 (about 25 λ sub) | 75 kft, −81/+31 mm | **0.07 % / 0.9996 / 0.9999** | −51.3 / −51.2 dB | 0.934 / 0.934 |
| 1/4 | 55 kft, **−325/+112 mm** | **0.07 % / 0.9994 / 0.9998** | −42.9 / −43.1 dB | 0.995 / 0.996 |

**Caveat: a code-vs-code check, not the rectenna density.** The scale model keeps the sub moves at full size. On the ¼-size dish the 325 mm move at 55 kft is relatively 4× larger, which skews and widens the spot: about 30 W/m², off-centre by about 3 m, against the full-scale design's centred 39 W/m². At 75 kft, with an 81 mm move, the scale model is about 6 % below full scale. Full-scale densities come from the design map, which our full-scale PO confirms to 1–2 % (section 5). `validation/pypo_rectenna_map.py` draws both on the level rectenna, with the radial axis ÷ cos ψ and density × `surface_factor`; the rectenna is never tilted.

Source power agrees to 0.06 %. PyPO takes 165 s per case on 12 CPU threads; our Numba kernel takes 15–17 s.

**Verdict: pass.** Two independently written PO codes agree to better than 0.1 % in density and 0.2 dB in cross-pol on the actual design, including its largest refocus move. Our full-scale PO had already matched GO + Fresnel to 1–2 % (section 5). Together these close the "second code" gap from `literature/reflector_codes_survey.md`.

**PyPO conventions found on the way:**
- **H is carried in units of E (ηH).** Its EH output has Re(E×H*)/2 = η·|E|²/2η. A feed built from SI H makes the electric current η times too small, and the feed then radiates half the field. This was my input error, caught as an exact factor 0.501 when both codes radiated identical currents.
- **Back-facing source points are skipped.** PyPO ignores any source point whose surface normal faces away from the target.

**Building PyPO on this machine (native Windows, MinGW):**
- **Compiler:** `winget install BrechtSanders.WinLibs.POSIX.UCRT` (GCC 16.2), plus `pip install cmake`.
- **Source:** `git clone https://github.com/PyPO-dev/PyPO D:\PyPO-src`, tested at commit 2a05f84.
- **Configure:** `cmake -S D:\PyPO-src -B D:\PyPO-src\build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release -DCMAKE_SHARED_LINKER_FLAGS="-static -static-libgcc -static-libstdc++" -DCMAKE_LIBRARY_OUTPUT_DIRECTORY=D:\PyPO-src\src\PyPO -DCMAKE_RUNTIME_OUTPUT_DIRECTORY=D:\PyPO-src\src\PyPO`.
- **Build:** `cmake --build D:\PyPO-src\build -j 12`. Then copy each `libpypo*.dll` to `pypo*.dll`, the names PyPO's loader expects.
- **Use:** set `PYPO_SRC=D:\PyPO-src\src`. PyPO's own suite passes on this build (248 tests; GPU skipped, no CUDA).
- **Regression test:** `tests/test_external_benchmarks.py::PyPOCrossCheck` runs the 1/10-scale case and skips when PyPO is absent.

### 6b. Phase 1 at full scale with PyPO (17 Oct 2026)

`validation/pypo_phase1.py`: 5.79 GHz, 0.7–0.8 m dishes, 5–25 m. This is full scale, with no scale model. Each row uses its own subreflector move or horn slide and its horn power, on the 1 m² rectenna's 20 × 20 cells. PO densities use the loss budget minus its sub-diffraction item, because PO contains the diffraction.

- **Ellipsoidal subreflectors in PyPO.** The Phase 1 subreflector (e = 0.32) straddles the equator of PyPO's ellipsoid surface, so the frame is set explicitly: long axis on the focal axis, height axis towards the subreflector. A guard checks that the rim lies on the generated sheet.
- **A PyPO bug found on the way.** Its xy-grid ellipsoid area element is |∇F| dx dy, which is wrong. The uv grid, which we use, computes it correctly from the cross product.

| Case | Mean in band: design / package PO / PyPO | PyPO vs package PO (rms) |
|---|---|---|
| Offset Gregorian, dual-mode horn, design settings | 95.1 / 23.3 / 23.6 % | 0.6–2.4 % |
| Offset Gregorian, conical horn, design settings | 91.4 / 28.6 / 28.5 % | 0.5–3.0 % |
| Offset Gregorian, dual-mode horn, PO-optimised moves | 75.3 (optimiser) / 75.2 / 74.1 % | 0.7–2.6 % |
| 0.7 m Gregorian, 20 m, PO-optimised (req_oct8) | 92.0 / 92.0 / 91.0 % | 0.8 % |
| Offset single, dual-mode horn | 92.0 / 79.1 / 80.4 % (far-field feed PO 89.1 %) | 0.2–1.0 % |
| Offset single, conical horn | 90.4 / 84.2 / 84.9 % (far-field feed PO 88.7 %) | 0.1–1.7 % |

**Verdict:**
- **The two codes agree** in every case where both use the horn's mouth currents.
- **The Gregorian design settings are confirmed not valid**, as in `docs/archive/PHYSICS_AUDIT.md`.
- **The PO-optimised Gregorian settings are confirmed.**
- **New: the far-field point feed overstates the single reflector's coverage.** The dish sits in the horn's near field, and the gap is up to 20 points at 10–15 m with the dual-mode horn. With the near field included, the conical horn (84.9 %) beats the dual-mode horn (80.4 %), which reverses the design's ranking.
- **Regenerated optimiser logs:** `validation/phase1_dual_po_dualmode.log` and `phase1_dual_po_req20m.log`.

## What the deep dive says about the code

**Strong, at GRASP or measurement level:**
- Reflector PO (cross-pol, gain, squint, detuning).
- Near-field propagation (Fresnel and exact RS).
- Refocus geometry for finite range (feed or subreflector).
- Horn main lobe, gain and phase centre.
- Measured horn-to-rectenna links (JPL, Pereira, Goldstone widths).

**The absolute density is good to about ±10 % against measured links.** JPL is −6.6 %, Rodenbeck −7 to −16 % (with unknowns), Pereira about 0 to +0.3 dB, and the Goldstone efficiency is plausible. There is no consistent sign, so this is source uncertainty, not a model bias. The 35 m design's power margin should be read against this ±10 %.

**Weak or limited:**
- **Horn E-plane sidelobes and fine cross-pol structure** (BHARAT, Kittara A, the Leech null position). The mode-matching solver has no rim or outer-wall diffraction. With the default 8 evanescent modes, S11 near a cutoff and nulls deeper than −33 dB are not converged (±2 dB). The main lobe, which sets reflector illumination, is unaffected.
- **Reflector cross-pol residuals below about −50 dB** (Terada at 30 GHz). These are irrelevant to the power budget.
- **Absolute efficiency when the real feed pattern is unknown** (Rusch, SR40-A, Mishra). An idealised feed runs 1–2 points or about 1 dB optimistic. Use `feed_model = "mode_matching"` with the real horn.

**Lessons for the 35 m design:**
- **Choice of TM11 level.** The package's cross-pol-minimising level reproduces the measured JPL horn; the textbook Potter edge-cancellation level does not.
- **Fresnel number.** Fresnel is only safe when the quartic term is small. It fails at N ≈ 2 (Vaquero) and is exact at Phase 3 ranges. The quartic check is already in the scripts.
- **Table 8-4 is pessimistic** by 0.08–0.68 dB in every case (Rusch and ours).
- **"Focus" depends on the criterion.** Least path error, tightest spot and peak power differ by 5–12 mm in ALMA and SMA. For power beaming, path error (coherence) is what matters.

## Open items

1. **Kittara horn A** (near-cutoff step): needs an independent full-wave run (CST, HFSS or FEKO) to decide which side is wrong.
2. **Rim diffraction for horns** (BHARAT E-plane): only relevant if horn sidelobes matter, for example for RF-safety zones.
3. **Terada 30 GHz cross-pol:** possibly a reduced electrical size in Terada's run; not decision-relevant.
4. **Zheng and Zhu:** need the source figures and equations read from the PDFs.
5. **Package robustness, found on the way:**
   - `offset_design` divides by H, so a centred aperture crashes. Repro: `OffsetGregorian(201.67, -100.835, 1.5146, 0.0, 23.165, None, -1, 60.0)`.
   - `polarisation.trace` handles CP feeds only.
   - `validation/granet_benchmark.py` `GaussianFeed.co_pow` is hard-wired to a 12 dB taper.

## Scripts and tests

**New scripts:**

| Script | Run time |
|---|---|
| `validation/horn_xp_benchmarks.py` | about 10 min on 11 workers |
| `validation/reflector_benchmarks2.py` | about 7 min |
| `validation/nearfield_benchmarks2.py` | about 30 s |
| `validation/alma_holography.py` | — |
| `validation/sma_holography.py` | — |

**Tests:**
- `tests/test_external_benchmarks.py` pins the fast cases in about 18 s: the JPL horn link, Goldstone widths, the Vaquero focal shift, Terada CP squint and BHARAT.
- `tests/test_validation_scripts.py` covers the Pereira link, ALMA and SMA refocus, and PO subreflector diffraction.

Earlier benchmark scripts: `validation/horn_physics_benchmarks.py`, `literature_benchmarks.py`, `power_beaming_benchmarks.py`, `pereira_link.py`, `sub_diffraction_po.py`.
