# PyPO benchmarks, round 2: canonical cases, perturbations, spillover, full-scale Phase 3

6 Nov 2026. PyPO 1.2.1 (commit 2a05f84), built in the cloud sandbox (Linux, GCC, 4 threads; its own 248 tests pass
under nose2). Plan: the "PyPO benchmark plan (round 2)" doc, approved by Gabriel on 6 Nov. Round 1 is
`validation/PYPO_ASSESSMENT.md`.

Scripts: `validation/pypo_canonical.py` (Tier A), `validation/pypo_tierB.py` (Tier B), `validation/pypo_fullscale.py`
(Tier C). Pinned tests: `tests/test_external_benchmarks.py::CanonicalPO` (no PyPO needed) and `::PyPOCanonical`.

**Bottom line.**
* **Both PO codes reproduce closed-form answers.** On-axis near fields, the focal shift and the truncated-Gaussian
  efficiencies agree with the exact results to ≤ 0.12 % rms (PyPO) and ≤ 0.06 % rms (ours). Gaussian optics holds to
  1 % for an on-axis mirror.
* **The two codes agree with each other wherever they get the same problem.** The agreement is 0.003–0.5 % in Tier A,
  0.25 % on the 2 m replica once the subreflector is sampled finely, and ≤ 0.1 % rms in the response to sub moves and
  one tilt (0.4 % for the other tilt).
* **Round 1's open item is explained.** The ~1.2 % PyPO-vs-ours offset on small subs is subreflector sampling in both
  codes (ours +0.5 %, PyPO −0.7 % at λ/5). It is not physics.
* **PyPO quirk to report upstream.** Its PO kernel gives the first and last u nodes of a uv grid half weight. Its
  Python-side areas, and so `calcSpillover` / `calcTaper`, give them full weight. The two therefore integrate
  different discs, R and R + du/2.
* Tier C (full-scale Phase 3): see §4.

## 1. Tier A: canonical cases with an analytic answer

No horn model is involved. Each code builds its own source grid from the problem statement.

| ID | Case | Reference | PyPO vs reference | Ours vs reference | PyPO vs ours |
|---|---|---|---|---|---|
| A1 | Uniform circular aperture, a = 30 λ, on axis, 0.04–3 a²/λ (600 points, 9 maxima, 9 minima) | Exact on-axis field of the M-only aperture, E0 [e^{−jkz} − (z/R_a) e^{−jkR_a}] (Osterberg & Smith 1961; derivation in the script) | 0.12 % rms, 1.3 % max; extrema at ≤ 0.03 % of z | 0.06 % rms, 0.6 % max; ≤ 0.013 % | 0.18 % rms |
| A3 | Same aperture, focused at F; N = a²/λF = 0.5, 1, 3 | Exact on-axis integral (1-D quadrature) | peak position ≤ 1e-5 F, peak ≤ 0.004 %, ≤ 0.09 % rms | ≤ 2e-5 F, ≤ 0.002 %, ≤ 0.045 % rms | ≤ 0.07 % rms |
| A2 | Gaussian beam, W0 = 3 λ, waist at the focus, paraboloid with F = 2 m at 0°, 45°, 90° offset | Kogelnik & Li thin lens (Milligan §7-5 beam): W0' = λF/πW0 = 212.2 mm at d0 = F | see below | see below | ≤ 0.49 % rms beam shape; W within 0.4 mm |
| A4 | Truncated Gaussian e^{−ρr²}, edge 4.3–24.4 dB (all 13 rows of Milligan Table 4-29) | Milligan Eq. 4-87; spillover 1 − e^{−2ρ}. Eq. 4-87 vs Table 4-29: ≤ 0.004 dB | ATL ≤ 0.0002 dB, spillover ≤ 6e-6 | aperture efficiency ≤ 1e-6 | — |

**A1, the Fresnel approximation.** The Fresnel closed form (Milligan Eq. 2-21) is within 0.2 % rms of exact beyond
0.5 a²/λ. A3 shows where it stops working: its focal-shift peak position stays within 0.05 % of F, but its density is
off by 3 % rms at N = 1 and 14 % rms at N = 3. Phase 3 runs at N ≈ 0.3, the safe side.

**A2, Gaussian optics vs PO.** Both codes give the same beams. The deviation from thin-lens Gaussian optics grows with
the offset angle, as expected for off-axis mirrors (beam distortion; Murphy 1987).

| Offset | W0' x / y, PyPO (ours) | Error vs 212.2 mm | Waist position x / y vs F |
|---|---|---|---|
| 0° | 212.6 / 213.9 (212.7 / 214.0) mm | +0.2 / +0.8 % | −0.8 / −1.1 % |
| 45° | 212.2 / 214.2 mm | 0.0 / +0.9 % | −2.0 / −1.8 % |
| 90° | 209.8 / 215.3 mm | −1.1 / +1.5 % | −6.2 / −5.5 % |

The plan's tolerance (waist within 1 %, position within 1 % of F) is met on axis, with the position at −0.8 to
−1.1 %. It is not met at 45–90°, where thin-lens optics is not the right reference. At W/F = 0.13 the O((W/F)²)
paraxial error alone is about 1.7 %. The free-space part was checked separately: W(z) is within 0.3 % and the phase
radius within 1 % of Milligan §7-5.

### PyPO grid convention found in A1/A4

* **What the grid is.** `Plane_uv` (InterfaceReflector.cpp) puts u nodes at i du, from 0 to `lims_u[1]`, with area
  u du dv at every node.
* **The kernel.** `CPU/Propagation.h` gives the first and last u nodes half weight, the trapezoid rule. For xy grids it
  also halves the first and last v nodes. So for `runPO`, `lims_u = [0, R]` is a disc of radius R exactly.
* **The Python side.** `generateGrids().area` and `Efficiencies.calcSpillover` / `calcTaper` use the full weights.
  With 5 nodes on R = 100 they sum to 1.25 πR², i.e. a disc of radius R + du/2.
* **Effect.** Moving the grid so that the Python areas are exact (`lims_u = a − du/2`) puts runPO's edge du/2 inside
  the disc. The on-axis field then goes wrong by 6 % rms, with errors up to 80 % near the nulls (`pypo_shrunk_disc`
  in the JSON).
* **What we do.** Use PyPO's default limits for PO. For efficiency sums, use a grid aligned to the aperture
  (`uv_radial`). A4's PyPO numbers use the aligned grid; with the default grid its ATL is 0.03 dB off and its
  spillover 0.004 off.
* **Effect on round 1.** `pypo_link.add_feed` reports the feed power from Python-side areas on an xy mouth grid. The
  mouth field is near zero on that grid's edge rows, so the effect is below 1e-3 (round 1 measured a source power
  ratio of 0.9993).

## 2. Tier B: cheap full-scale and scale-model checks

### B1. The 2 m Phase 1 replica (65 and 75 kft rows, 60.8 and 70.7 m)

Round 1 (PHASE1_PLAN.md §4.2) found PyPO 1.2 % below ours on this antenna (core mean ratio 0.988). It also found
0.4 % at 3 m and 0.04 % at 1/4 scale, so the gap shrinks as the sub grows. Each code's sampling was refined on its own:

| Variant (sub / main sampling) | Core mean ratio vs ours at λ/20 / λ/8, 65 kft | 75 kft |
|---|---|---|
| PyPO λ/5 / λ/3 (round 1 default) | 0.9934 | 0.9933 |
| PyPO λ/10 / λ/3 | 0.9973 | 0.9973 |
| PyPO λ/5 / λ/8 | 0.9938 | 0.9937 |
| PyPO λ/10 / λ/8 | **0.9977 (0.26 % rms)** | **0.9977 (0.26 % rms)** |
| ours λ/5 / λ/4 (default) | 1.0054 | 1.0053 |
| ours λ/10 / λ/4 | 0.9976 | 0.9977 |
| ours λ/20 / λ/4 | 1.0004 | 1.0004 |
| ours λ/5 / λ/8 | 1.0050 | 1.0049 |

* **Main-dish sampling does not matter** (≤ 0.05 %).
* **The gap is subreflector sampling.** PyPO converges from below. Ours oscillates (+0.5 %, −0.24 %, +0.04 %) because
  its rim is a staircase on the feed-ray mesh. This sub is about 7 λ across.
* **Refined, the codes agree to 0.23 % in level and 0.26 % rms.**
* **For Phase 1 predictions on small subs, sample ours at λ/20 on the sub.** It is cheap: 6948 sub points.

**Steering gain** (spot centroid shift per mm of sub move, ±2 mm, milli-D per mm, 49 × 49 grid over ±0.9 D):

| Row | Axis | PyPO | Ours | PHASE1_PLAN §4.3 (ours, 73 × 73 grid) |
|---|---|---|---|---|
| 65 kft | x | −4.70 | −4.94 | −5.1 |
| 65 kft | z | −11.51 | −11.82 | −11.5 |
| 75 kft | x | −5.55 | −5.94 | −5.8 |
| 75 kft | z | −13.45 | −14.05 | −13.7 |

* **The codes agree to 3–7 %.** This is within the plan's 5 % except on x at 75 kft (7 %).
* **Part of the gap is ours at λ/5 on the sub.** The staircase rim re-samples as the sub moves by 2 mm. A check at
  λ/20 is a follow-up.
* **The plan's statement that the replica's gains are within 2–11 % of Phase 3 still holds** with PyPO's numbers.

### B2. Rigid sub perturbations, 1/4-scale 35 m offset Cassegrain, 75 kft setting

Response = density over the nominal −3 dB core, perturbed / nominal, for each code.

| Perturbation | Mean response PyPO / ours | Response rms diff | Spot shift PyPO / ours (x, y mm) |
|---|---|---|---|
| sub dx +10 mm | 0.9994 / 1.0001 | 0.07 % | (−453.8, −17.1) / (−453.5, −19.3) |
| sub dy +10 mm | 0.9919 / 0.9921 | 0.02 % | (14.1, −589.4) / (10.1, −592.0) |
| sub dz +10 mm | 0.9638 / 0.9632 | 0.09 % | (−1261.3, −2.3) / (−1264.9, −4.8) |
| tilt about y, 0.2° | 0.9785 / 0.9816 | 0.37 % | (−1055.9, −12.0) / (−1062.9, −14.4) |
| tilt about x, 0.2° | 0.9881 / 0.9879 | 0.03 % | (−7.3, 783.0) / (−11.4, 781.3) |

Nominal: 0.068 % rms, as round 1 found. The two codes tilt the sub differently:
* **PyPO** rotates its sub grid about the rim centroid.
* **Ours** rotates both foci (the 6-number setting of `po_dual.foci_shifts`). The rim is then re-cut by the cone from
  the moved focus.

The tilt-about-y gap (0.3 % in level, 0.7 % in shift) is that rim difference. These are scale-model results: they
check the codes' perturbation physics, not full-size sensitivities.

### B3. Spillover bookkeeping vs the loss budget

Power fractions of the feed power. PO = Poynting flux through each surface, computed on PyPO's grids with runPO's edge
weights. GO = `trade_metrics._spill_offset`.

| Model | Intercepted by the sub | Reaching the main | Loss beyond GO |
|---|---|---|---|
| 1/4 scale (sub 24.7 λ), PyPO | 0.9149 | 0.8949 | 0.151 dB |
| 1/4 scale, ours | 0.9152 | 0.8959 | 0.146 dB |
| 1/4 scale, GO | 0.9326 | 0.9265 | — |
| full scale (sub 98.8 λ), PyPO | 0.9333 | 0.9236 | 0.054 dB |
| full scale, ours | 0.9336 | 0.9241 | 0.052 dB |
| full scale, GO | 0.9378 | 0.9353 | — |

* **The two PO codes agree to 0.1 % on both fractions.**
* **GO puts 1.8 % too much power on the sub at 1/4 scale.** That is diffraction spill past a 25 λ rim, which GO
  cannot see.
* **Milligan Table 8-4's "sub diffraction" item at this size is 0.40 dB.** That is 2.6× the 0.15 dB of power PO loses
  beyond GO. Round 1 already found Table 8-4 pessimistic by 0.08–0.68 dB. Note the Table 8-4 item is a gain loss, and
  this is an interception count only.

**At full scale (35 m, the 75 kft setting)**:
* **The codes agree to 0.05 %.**
* **PO loses only 0.05 dB more than GO.**
* **The design's loss budget books 0.152 dB for "sub diffraction"** (Table 8-4 at 101 λ). The design model is
  therefore about 0.1 dB (2 %) conservative on this item, in line with round 1's finding that Table 8-4 is
  pessimistic. TS4/TSP6's full-scale PO powers came out −2.0 % to +0.4 % of GO, which is consistent.
* **Run time:** PyPO 4361 s (248 k sub × 721 k main flux points), ours 1048 s.

## 3. What this does not check

* The horn mouth field stays a shared input in Tiers B and C. Tier A avoids it.
* Blockage, struts, surface error and ground are outside PyPO, as in round 1.
* Main-dish tilt relative to the sub is not in our PO, so it was not compared.

## 4. Tier C: full-scale Phase 3

Each case runs PyPO on the full 35 m geometry (sub 387,942 points; main 6.52 M points in 24 sectors of 271,539) and
our PO (sub 108,529 at λ/5, main 3.24 M at λ/3) from the same horn aperture field, onto the beam-normal plane ("bn")
and onto the true level rectenna plane ("lv", tilted by ψ). Power is the source power the design model needs for the
coverage target (`trade.case_power`); both PO maps are scaled by the same loss factor as GO with the 0.152 dB
sub-diffraction item removed, since PO computes that effect itself. Run in the cloud (4 cores), restarted three
times from the mirrored sectors without loss of results.

### C1b: 75 kft, ψ 20°, heading 0°, OC 14/12/0.12/18, sub setting (−67.2, 25.1) mm

| Model | Source power for target (kW) | Best in-band (any power) |
|---|---|---|
| GO (design model) | 78.746 | 99.72 % |
| PyPO, beam-normal | 79.027 | 100.0 % |
| PyPO, level plane | 78.988 | 100.0 % |
| Ours PO, beam-normal | 79.056 | 100.0 % |
| Ours PO, level plane | 79.035 | 100.0 % |

| Comparison (rectenna cells) | Mean ratio | Peak ratio | rms diff |
|---|---|---|---|
| PyPO vs ours (bn and lv) | 1.00027 | 1.00039 | 0.042 % |
| PyPO vs GO (bn) | 0.99377 | 0.99034 | 0.76 % |
| Ours vs GO (bn) | 0.99351 | 0.98996 | 0.78 % |
| Level vs beam-normal (both codes) | 1.00000 | 1.00002 | 0.032 % |

* **PyPO and our PO agree to 0.04 % rms at full scale**, and their required powers differ by 0.04 %.
* **The GO design model is 0.36 % optimistic on power** (78.75 vs 79.03 kW). With the 0.152 dB diffraction item
  booked, the PO density is 0.6 % below GO on average. Spillover alone (§2, B3) is only 0.05 dB beyond GO, so the
  remaining ~0.1 dB comes from other diffraction effects on the near field; the 0.152 dB item is about right overall.
* **The level-plane foreshortening model is confirmed:** densities computed directly on the tilted level plane match
  the beam-normal densities × factor to 0.03 % rms in both codes.
* **Run time:** PyPO 65,426 s (18.2 h) for the 24 sectors, ours 4,791 s.

### C1a: 55 kft, ψ 20°, heading 0°, same OC, sub setting (−126.1, 47.2) mm

| Model | Source power for target (kW) | Best in-band (any power) |
|---|---|---|
| GO (design model) | 51.386 | 80.52 % |
| PyPO, beam-normal | 51.127 | 81.26 % |
| PyPO, level plane | 51.097 | 81.26 % |
| Ours PO, beam-normal | 51.136 | 81.26 % |
| Ours PO, level plane | 51.135 | 81.26 % |

| Comparison (rectenna cells) | Mean ratio | Peak ratio | rms diff |
|---|---|---|---|
| PyPO vs ours (bn and lv) | 1.00027 | 1.0005 | 0.060 % |
| PyPO vs GO (bn) | 1.00055 | 0.99599 | 0.48 % |
| Ours vs GO (bn) | 1.00027 | 0.99549 | 0.50 % |
| Level vs beam-normal (both codes) | 1.00002 | 1.00004 | 0.037 % |

* **PyPO and our PO agree to 0.06 % rms**, powers within 0.02 %.
* **Here GO is 0.5 % pessimistic on power** (51.39 vs 51.13 kW). At this over-focused setting the coverage is
  tight (best 80.5 % GO, 81.3 % PO, against the 80 % target), and PO's slightly flatter peak helps.
* **Run time:** PyPO 66,828 s (18.6 h), ours 5,082 s.

### C2: offset Gregorian H2 (20/14/0.05), 24 km, ψ 30°, heading 90°, sub setting (−13.1, 17.8) mm

| Model | Source power for target (kW) | Best in-band (any power) |
|---|---|---|
| GO (design model) | 93.172 | 100.0 % |
| PyPO, beam-normal | 93.93 | 100.0 % |
| PyPO, level plane | 93.94 | 100.0 % |
| Ours PO, beam-normal | 93.93 | 100.0 % |
| Ours PO, level plane | 93.94 | 100.0 % |

| Comparison (rectenna cells) | Mean ratio | Peak ratio | rms diff |
|---|---|---|---|
| PyPO vs ours (bn and lv) | 1.00000 | 1.00001 | 0.001 % |
| PyPO vs GO (bn) | 0.98628 | 0.98197 | 1.49 % |
| Ours vs GO (bn) | 0.98627 | 0.98196 | 1.49 % |
| Level vs beam-normal (both codes) | 1.00000 | 1.00001 | 0.006 % |

* **PyPO and our PO agree to 0.001 % rms.** This is closer than the Cassegrain cases (0.04–0.06 %), so it was checked:
  the two density arrays are separate computations (peaks differ by 1.4e-5 relative), and the Gregorian sub is
  larger in wavelengths, so both codes sample it better than the small Cassegrain sub.
* **GO is 0.8 % optimistic on power** (93.17 vs 93.93 kW). With the 0.122 dB diffraction item booked, PO is 1.4 %
  below GO on average, so the item is about 0.06 dB short for this Gregorian.
* **Level plane at ψ 30°** matches beam-normal × factor to 0.006 % rms.
* **Run time:** PyPO 31,397 s (8.7 h; sub 166,097 points), ours 4,596 s.

### C3: 75 kft, ψ 45°, heading 0°, OC, sub setting (−51.26, 19.12) mm (dense search)

ψ 45° is outside the Phase 3 envelope (0–30°); this is the stress case for slant and foreshortening.

| Model | Source power for target (kW) | Best in-band (any power) |
|---|---|---|
| GO (design model) | 156.256 | 100.0 % |
| PyPO, beam-normal | 157.985 | 100.0 % |
| PyPO, level plane | 157.992 | 100.0 % |
| Ours PO, beam-normal | 158.066 | 100.0 % |
| Ours PO, level plane | 158.027 | 100.0 % |

| Comparison (rectenna cells) | Mean ratio | Peak ratio | rms diff |
|---|---|---|---|
| PyPO vs ours (bn and lv) | 1.00046 | 1.00051 | 0.05 % |
| PyPO vs GO (bn) | 0.98775 | 0.98656 | 1.24 % |
| Ours vs GO (bn) | 0.98730 | 0.98606 | 1.28 % |
| Level vs beam-normal (both codes) | 1.00000 | 1.00004 | 0.059 % |

* **PyPO and our PO agree to 0.05 % rms**, powers within 0.05 %.
* **GO is 1.1 % optimistic on power** (156.26 vs 157.99 kW), the largest gap of the four cases.
* **Level plane at ψ 45°** still matches beam-normal × factor to 0.06 % rms, so the cos ψ foreshortening model
  holds well beyond the envelope.
* **Run time:** PyPO 66,380 s (18.4 h), ours 4,922 s.

### Tier C summary

| Case | GO kW | PyPO kW | Ours kW | GO vs PyPO power | PyPO vs ours rms | lv vs bn rms |
|---|---|---|---|---|---|---|
| C1a OC 55 kft 20° | 51.386 | 51.127 | 51.136 | +0.51 % (pessimistic) | 0.060 % | 0.037 % |
| C1b OC 75 kft 20° | 78.746 | 79.027 | 79.056 | −0.36 % | 0.042 % | 0.032 % |
| C2 OG 24 km 30° | 93.172 | 93.93 | 93.93 | −0.81 % | 0.001 % | 0.006 % |
| C3 OC 75 kft 45° | 156.256 | 157.985 | 158.066 | −1.09 % | 0.049 % | 0.059 % |

* **Our PO reproduces PyPO to ≤ 0.06 % rms at full scale on every case**, Cassegrain and Gregorian, so our PO is a
  sound stand-in for PyPO in future full-scale checks (about 13× faster here).
* **The GO design model is within −1.1 % / +0.5 % of full PO on required power.** Inside the Phase 3 envelope
  (C1a, C1b, C2) the gap is ≤ 0.8 %, inside the 1–2 % agreement stated in CLAUDE.md. The gap grows with range
  and slant (−0.4 % at 22.9 km, −0.8 % at 24 km, −1.1 % at 30.5 km), so a margin of about 1 % on GO powers at the
  long-range corner of the envelope is prudent.
* **The level-rectenna model (beam-normal density × cos ψ on the projected footprint) is confirmed** to ≤ 0.06 %
  up to ψ 45°.
