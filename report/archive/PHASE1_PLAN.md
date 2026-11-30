# Phase 1 re-plan: a ground test that de-risks Phase 3

18 Oct 2026. Phase 3 reference: the 35 m offset Cassegrain, `designs/compare35_newphysics/offset_cassegrain`
(fixed dual-mode horn, LHCP, sub moved to refocus, level wing rectenna at 55–75 kft, slant 15.6–21.7 km, 56–74 kW).
Scripts `validation/phase1_replan_*.py`; logs `validation/phase1_replan_*.log`; design folders `designs/phase1_replan/`.
Field models: vector PO (`beamdesign.po_dual`, horn mouth field as source) and PyPO 1.2.1 as the independent check
(`validation/PYPO_ASSESSMENT.md`). GO + Fresnel is shown only to say where it fails. Frequency 5.79 GHz (λ 51.8 mm).

**Bottom line**
* **Build Phase 1 as a 2.0 m geometric replica of the Phase 3 antenna**: the 35 m offset Cassegrain scaled by
  1/17.5 (same angles, eccentricity, Mizugutch tilts; sub 0.30 m), fed by **the same horn and polariser design as
  Phase 3**. At the same frequency the horn is the same physical part.
* **Test at 51–71 m.** That keeps the Phase 3 Fresnel number (N = 0.27–0.38). The spot then has the Phase 3 shape
  in units of D, and the same sub moves (in mm) give the same aperture defocus.
* **Phase 1 cannot reproduce the Phase 3 beam closely.** The sub is 5.8 λ instead of 101 λ, and it sits in the horn's
  near field. So Phase 1 is a **model-validation test**: measure maps and sub-move responses, and check that PO
  predicts them. PO is then trusted at full scale, where it agrees with the Phase 3 design model to 1–2 %.
* **The test can tell PO from GO.** At Phase 1 size, PO and GO differ by 21–23 % rms, while PyPO and our PO agree to
  1.2 %. A map measured to ±10 % therefore discriminates.
* **What it retires well:** the horn and LHCP polariser RF performance, the near-field model chain, the rectenna cell
  response at the real density, the sub-steering gain (matches Phase 3 to 2–11 %, normalised), and the tracking loop
  logic at Phase 3's normalised rates.
* **What it cannot retire:** high-power handling (74 kW), the Phase 3 sub mechanism and its mass, the large-move
  (55–60 kft) beam shapes, structure-scale surface errors, wind, and deployment of a 35 m dish.
* **Drop the 0.8 m Gregorian at 5–25 m as the main Phase 1 article.** It is a different antenna type and teaches
  little about Phase 3. If a short-range demonstration is still wanted, it can stay as a side task.

## 1. Similarity: what scales and what does not

Shrink every length by s = D₁/35 m at the same λ, and the range by s². The aperture-to-rectenna problem is then
unchanged in units of D, because the Fresnel number N = (D/2)²/(λR) is unchanged (Milligan Sec. 4-7; Balanis
Sec. 12.8 for the near-field regions). Source: `validation/phase1_replan_geometry.log`.

| Quantity | Phase 3 | Phase 1 rule | Phase 1 at D = 2 m |
|---|---|---|---|
| Fresnel number | 0.27–0.38 | same | same, at 50.9–70.7 m |
| Spot and wing size | span 35.2 m ≈ D | × s | 2.0 m span (chord 54 mm ≈ 1 λ) |
| Density for the same source share | 25–40 W/m² | P₁ = P₃ s² | 184–242 W source |
| Aperture phase from a sub move T | T/λ | **same T in mm** | same moves: 81–325 mm |
| Sub size | 101 λ | × s | **5.8 λ** (0.30 m) |
| Sub move / sub size | 1.6–6.5 % | × 1/s | **29–115 %** |
| Horn mouth to sub / horn far-field distance (2.67 m) | ≈ 2.5 | × s | **≈ 0.14**: deep near field |
| Pointing allocation (0.0025°) | 0.68 m at 15.6 km | angle × 1/s | 0.044°, 3.9 cm at 51 m |
| Tracking lag budget | 11–45 ms | same | same, for a target at 1–4 m/s |

**Why the beam does not scale, mechanism by mechanism.**
* **Defocus is set in wavelengths, the sub is not.** The aperture phase of a sub move depends on T/λ and the angles
  (Milligan Sec. 8-17 feed-displacement phase). So Phase 1 needs the same moves in mm. On a 0.30 m sub an 81 mm move
  re-maps the horn's illumination across the sub, so spillover and amplitude change. At Phase 3 the same move is
  1.6 % of the sub and only adds phase.
* **The sub sits in the horn's near field.** The horn mouth is 0.263 m (5.1 λ), so its far field starts near 2.7 m.
  At Phase 3 the sub is about 6.5 m away; on the 2 m replica it is about 0.37 m away.
* **The sub diffracts more.** A 5.8 λ sub is near the lower limit of PO and GO (Milligan Sec. 8-19; Balanis
  Sec. 15.4 on edge diffraction). PO contains this effect; GO does not.

## 2. Phase 3 risks and what Phase 1 retires

| Phase 3 risk | Phase 1 retires it? | Why |
|---|---|---|
| Horn + LHCP polariser RF performance (pattern, phase centre, axial ratio, return loss, X-pol) | **Yes** | Same frequency, so the Phase 1 horn and polariser are the Phase 3 design at 1:1. Measure on a range and in the antenna. |
| Polariser and feed at 74 kW CW (breakdown, heating, multipaction, VSWR stability) | **No** | Phase 1 runs at 0.2–0.4 kW. Needs a separate high-power feed test (source side). |
| Fixed-feed concept (horn never moves, sub does all focusing) | **Partly** | The concept and control logic are tested. The illumination physics differ (sub move/size 29–115 % vs 2–7 %). |
| Sub focusing mechanism (stroke, accuracy, stiffness) | **Partly** | The same stroke in mm (±100 mm at 65–75 kft rows) and resolution (0.1 mm) are needed. The Phase 3 sub weighs about 17³ ≈ 5000× more, so dynamics, mass and stiffness are not tested. |
| Sub focusing control (look-up table vs range, closed-loop refocus on a density map) | **Yes** for the algorithms | The PO optimiser's settings are applied and refined on measured maps, as in Phase 3. |
| Sub fine-steering gain (spot shift per mm) | **Yes** | Replica PO gives 5.1–5.8 and 11.5–13.7 milli-D per mm (x, z), Phase 3 GO 5.0–5.2 and 12.5–14.6 (Section 4.3). |
| Tracking: beacon closed loop + sub fine steering | **Partly** | Normalised pointing (0.019 D) and lag (11–45 ms) can be matched with a target moving 1–4 m/s at 50–70 m. Aircraft dynamics, atmosphere and range are not. |
| Near-field beam forming at matched N | **Partly** | The 65–75 kft rows (1.7 λ moves) are reproduced in shape (wing-line coverage 85–90 % vs 80–90 %), but core maps differ by about 50 % rms from Phase 3. The 55–60 kft rows (3.3–6.6 λ moves) cannot be reproduced at any practical Phase 1 size. |
| Models (GO + Fresnel, PO, PyPO) | **Yes for PO and PyPO; indirectly for GO** | Measured vs PO at Phase 1 tests the PO chain where it is hardest. GO is then checked through the existing full-scale PO vs GO result (1–2 %, `designs/compare35_newphysics/fullscale_po_oc.log`). |
| Rectenna response vs density (25–40 W/m²), LHCP, incidence angle | **Yes** at cell / panel level | Same cells at the real density, same hand and frequency. |
| Density mapping (calibrated probes, rectenna DC as sensor) | **Yes** | Same method, smaller array. |
| Wing-scale rectenna (35 m, 11 634 cells, wiring, thermal) | **No** | Only a 1 m² panel. |
| Pointing and sub tolerances (0.005°, sub z ±2 mm, tilt 0.01–0.02°) | **Partly** | Inject sub and pointing errors and compare with PO sensitivities. The Phase 1 numbers are not the Phase 3 numbers, because the sub regime differs. |
| Main surface (1 mm rms; structure-scale astigmatism ≤ 1 mm) | **No** for structure; **partly** for Ruze | A 2 m machined dish is about 0.1 mm rms. Large-scale shapes cannot be injected without a second dish. |
| Mesh leakage and faceting | **No** unless a mesh dish is built | Optional: a mesh sample panel in front of the probe array. |
| Wind loads and pointing in wind | **No** | Scaled wind is not similar (loads ∝ D², stiffness ∝ D). |
| Deployment repeatability (container-deployed 35 m) | **No** for the structure; **partly** for the procedure | Repeat sub remove / re-mount / re-acquire and measure the recovered map. |

## 3. Choice of Phase 1 antenna

**Candidates.** All are offset Cassegrains with the Phase 3 dual-mode horn (14°, 12 dB, S 0.12). "Replica" is the
Phase 3 geometry scaled by s. "Tool OC" is the design tool's own offset Cassegrain at D (sub 20 % of D, ψe 30°).
Below about 20 λ (1 m) the tool has no offset Cassegrain without blockage, and the 1 m replica is blocked
(`phase1_replan_geometry.log`).

| D | Matched range | Replica sub | Replica map vs Phase 3 (65–75 kft rows, core rms) | Source for Phase 3 density | Tool OC: scaled-wing coverage (PO) |
|---|---|---|---|---|---|
| 1.0 m | 12.7–17.7 m | 2.9 λ, blocked | — | 46–60 W | not built (tool sub 4 λ) |
| 1.5 m | 28.6–39.8 m | 4.3 λ | 70 % | 274–369 W | 68–85 % at 200 W |
| **2.0 m** | **50.9–70.7 m** | **5.8 λ** | **51–53 %** | **318–417 W** | **62–85 % at 300 W** |
| 3.0 m | 114.6–159.1 m | 8.7 λ | 33 % | 524–685 W | 80–91 % at 700 W |

"Source for Phase 3 density": the horn power at which the replica's PO wing line reaches its best coverage
(`phase1_replan_similarity.log`). It is 1.5–2× the simple P₃ s² rule because the small sub spills more.

**Why 2.0 m.**
* **Same antenna type and geometry as Phase 3.** The replica keeps every angle, so the sub-move axis, the Mizugutch
  condition and the move directions are the Phase 3 ones.
* **The steering gain matches Phase 3** to 2–11 % (Section 4.3), which is what the tracking loop needs.
* **The range is practical.** 51–71 m fits a field site; 3 m would need 115–160 m and 0.5–0.7 kW.
* **Power.** About 0.3–0.4 kW reaches the Phase 3 density on the wing line. With 200 W the maps are about
  0.6× as dense. That is fine for model validation, because the fields are linear in power. Rectenna tests at the
  full density use the 1 m² panel at 51–56 m, where 200 W suffices (Section 4.4).
* **3 m is the better similarity (33 % vs 51 %), at about 2.5× the cost, range and power.** Choose it only if the
  budget allows. It does not change which risks are retired.

**Rectenna.** Keep the 1 m² square panel (the Phase 3 cell technology) for the response tests at density. For the
beam maps use a probe array: a line of about 40 calibrated probes at λ spacing across 2 m (the scaled wing line),
stepped across the beam to cover ±0.9 D. The scaled wing's chord (54 mm, ≈ 1 λ) is too narrow for a useful
rectenna, so the wing comparison uses the centre line of the map.

## 4. Supporting numbers

### 4.1 Replica vs Phase 3 (`phase1_replan_similarity.log`)

Grid ±0.9 D, densities as S s². Core = the −3 dB area of the Phase 3 map. "Wing line" = v = 0, |u| ≤ 0.5, best
in-band share (25–40 W/m²) at any power.

| Row (Phase 3 range) | Move (mm) | Move / replica sub, D = 2 m | D = 2 m PO vs P3 (core rms, mean ratio) | D = 3 m PO vs P3 | Wing line P3 / P1 PO, D = 2 m |
|---|---|---|---|---|---|
| 55 kft (15.6 km) | −325, +112 | 115 % | 102 %, 0.00 | 98 %, 0.04 | 75 / 25 % |
| 60 kft (17.1 km) | −163, +59 | 58 % | 86 %, 0.16 | 59 %, 0.43 | 75 / 70 % |
| 65 kft (18.6 km) | −81, +31 | 29 % | 52 %, 0.50 | 33 %, 0.68 | 80 / 85 % |
| 70 kft (20.1 km) | −83, +32 | 30 % | 53 %, 0.48 | 34 %, 0.68 | 80 / 85 % |
| 75 kft (21.7 km) | −81, +31 | 29 % | 51 %, 0.50 | 33 %, 0.68 | 90 / 90 % |

* **The large-move rows cannot be reproduced.** At 55 kft the replica's sub moves more than its own size, and the beam
  collapses (mean ratio ≈ 0).
* **At the 1.7 λ rows the spot shape on the wing line is reproduced**, but with half (2 m) to two-thirds (3 m) of
  the Phase 3 density per watt. The rest is spilled past the small sub.
* **The horn's near field is the main extra error.** With the horn as a far-field point source, PO vs GO is 6–8 %
  at 2 m and 3 % at 3 m (`phase1_replan_replica_s*.log`, from `validation/phase3_scaled_po.py`). With the horn
  mouth field it is 20 % and 15 %. So Phase 1 maps must be predicted with the horn mouth field as the source.

### 4.2 PyPO check of the recommended antenna (`phase1_replan_pypo.log`)

| Case | PyPO vs package PO (core rms) | Core mean ratio | GO vs PO (core rms) |
|---|---|---|---|
| D = 2 m, 65 kft row, 60.8 m | **1.24 %** | 0.988 | 22.6 % |
| D = 2 m, 75 kft row, 70.7 m | **1.25 %** | 0.988 | 21.5 % |
| D = 2 m, 55 kft row, 50.9 m | **1.06 %** | 0.992 | 98.8 % |
| D = 3 m, 65 kft row, 136.8 m | **0.42 %** | 0.996 | 16.9 % |

* **The two PO codes agree to about 1 %**, so model numerics do not limit the test.
* **GO is 17–23 % off at Phase 1 size.** A ±10 % measurement separates PO from GO.

### 4.3 Sub fine-steering gain (`phase1_replan_steer.log`)

Spot centroid shift along the offset plane per mm of sub move, in milli-D (×35 m for Phase 3 metres), ±2 mm about
the operating setting.

| Row | Axis | Phase 3 GO | Replica 2 m, PO | Replica 2 m, GO |
|---|---|---|---|---|
| 65 kft | x | −5.0 (0.175 m/mm) | −5.1 | −3.0 |
| 65 kft | z | −12.5 (0.436 m/mm) | −11.5 | −12.1 |
| 75 kft | x | −5.2 | −5.8 | −4.1 |
| 75 kft | z | −14.6 | −13.7 | −14.2 |

* **The Phase 3 z gain reproduces the tolerance study's 0.43 m per mm** (`report/TOLERANCES.md` section 3), an
  independent check of this script.
* **The replica's PO gains are within 2–11 % of Phase 3.** So a tracking loop tuned on Phase 1 has the right
  normalised plant gain.

### 4.4 The tool's own offset Cassegrains with PO-optimised sub moves (`phase1_replan_po_*.log`)

`validation/phase1_dual_po.py` on `designs/phase1_replan/oc_D*` (Phase 3 horn, scaled-wing rectangle, 25–40 W/m²).

| D, source cap | Ranges | Wing coverage | Source used | Move |
|---|---|---|---|---|
| 1.5 m, 200 W | 28.6–39.8 m | 75, 80, 85, 80, 68 % | 196–200 W (at the cap) | 0.15–0.6 λ |
| 2.0 m, 300 W | 50.9–70.7 m | 74, 79, 85, 77, 62 % | 299–300 W (at the cap) | 0.5–0.85 λ |
| 3.0 m, 700 W | 114.6–159.1 m | 80, 82, 85, 91, 83 % | 693–700 W (at the cap) | 0.5–1.5 λ |
| 2.0 m, 200 W, 1 m² square (25–40 W/m²) | 50.9–70.7 m | 99, 90, 38, 0, 0 % | 199–200 W | 0.5–0.6 λ |

* **These are power-limited**: every row uses the cap, so more power would raise the far rows.
* **The 1 m² panel reaches the band at 200 W at 51–56 m (99 % and 90 %)**, but not beyond 61 m. So T6 runs at 51–56 m.
* **The optimiser chooses small moves (≤ 0.85 λ)**, not Phase 3's 1.7–6.6 λ. With a small sub, a small move
  already spreads the spot. This is a second sign that Phase 1 sub-move behaviour differs from Phase 3.
* **A far-field point feed would predict 3–22 points more coverage** at the far ranges. Again, the horn near field
  matters at this size.

## 5. Test matrix

Antenna: the 2.0 m replica (Section 3) on an az-el positioner. Sub on a 3-axis stage with tilt (±100 mm x/z,
±20 mm y, ±0.5°, 0.1 mm and 0.005° resolution). Source 200 W (300–400 W if available). Probe array and 1 m² panel
on a movable mast, beam-normal. PO (horn mouth field) predictions are made before each test.

| # | Test | Range / power | Measurement | Success criterion (ties to Phase 3) |
|---|---|---|---|---|
| T1 | Horn + polariser on an antenna range | far field, low power | pattern, phase centre, AR, return loss, X-pol | AR ≤ 1 dB over the band, pattern within 0.5 dB of the horn model to the sub-rim angle. Retires the Phase 3 feed RF. |
| T2 | Horn mouth near field (planar scan at 0.2–0.5 m) | low power | amplitude and phase near the horn | Within 1 dB / 10° of `po_dual.horn_mouth_field`. This is the model input both PO codes share. |
| T3 | Beam maps at the five matched ranges, Phase 3 sub moves | 50.9, 55.9, 60.8, 65.8, 70.7 m; 200 W | 2-D density map ±0.9 D, 37 × 37 or finer | Measured vs PO: core rms ≤ 10 %, −3 dB width within 5 %, centroid within 0.02 D (4 cm). GO is expected to fail (17–23 % off). |
| T4 | Sub-move sweeps | 60.8 m and 70.7 m | maps vs x, z (±5 mm steps, ±20 mm) and tilt | Spot shift per mm within 10 % of PO (Section 4.3); width change vs move within 10 %. |
| T5 | Optimised refocus | same ranges | maps at the PO-optimised settings (Section 4.4) | Wing-line in-band within 5 points of PO; the closed-loop refocus (on the measured map) reaches PO's coverage within 3 iterations. |
| T6 | Rectenna at density | 1 m² panel at 51–56 m, 200 W (99 / 90 % in band by PO) | DC output per cell vs probe density; LHCP vs RHCP; ±10° incidence | Cell efficiency curve over 25–40 W/m² with ±5 % repeatability. Calibrates the Phase 3 density → DC mapping. |
| T7 | Tracking with a moving target | 50–70 m, target moving 1–4 m/s | beacon loop closed through sub x/y fine steering; pointing error log | Pointing error ≤ 0.019 D (3.9 cm) rms, lag ≤ 45 ms, which are Phase 3's normalised allocation and lag. Re-acquire after beacon loss. |
| T8 | Tolerance injection | 60.8 m | maps with sub offsets (±0.5–2 mm), sub tilts (0.01–0.1°), pointing offsets, a feed rotation | Each measured sensitivity within 20 % of PO. Validates the method of `report/TOLERANCES.md`, not the Phase 3 numbers. |
| T9 | Sub re-mount repeatability | 60.8 m | remove / re-mount the sub 5 times, re-acquire focus | Map recovered within the T3 criterion after the stored re-acquisition procedure. |
| T10 | Ground multipath check | each range | maps at two mast heights | Map change < 3 %, or model it. Separates site effects from antenna effects. |

**Probe accuracy needed.** About ±0.3 dB (7 %) per probe after calibration, so the ±10 % rms criterion is
meaningful.

## 6. What stays unverified until Phase 3

* **Feed power handling at 74 kW CW.** It needs its own high-power test.
* **The 55–60 kft beam shapes**, which use 3.3–6.6 λ sub moves. Even a quarter-scale (8.75 m) replica
  still shows a 14 % PO deficit on a 55 kft move (`validation/phase3_scaled_po.py` docstring). For these rows Phase 3 relies on the model chain: Phase 1 validates PO, and PO equals GO at full scale.
* **Sub mechanism dynamics, mass and stiffness**, and the hexapod at 5 m sub scale.
* **Main-dish structure-scale shape** (astigmatism, gravity, thermal) and its compensation by the sub.
* **Mesh leakage, wind, and deployment of the 35 m dish.**
* **Tracking with real aircraft dynamics, at 15–22 km, through the atmosphere.**
* **The full wing rectenna** (35 m, wiring, thermal, aircraft integration).

## 7. Open issues

* **The replica's sub moves are not Phase 1's best moves.** The PO optimiser prefers ≤ 0.85 λ. Testing both (T3 at
  Phase 3 moves, T5 at optimised moves) covers model validation and the operating concept.
* **The horn mouth field (T2) is the shared input of both PO codes.** If T2 fails, every Phase 1 prediction moves.
* **Power.** 200 W gives about 0.6× the Phase 3 density on the replica maps. T6 (the 1 m² panel) is set at 51–56 m,
  where 200 W is enough. The 1 m² run used the tool OC, not the replica; re-run it on the replica before the test.
* **The 3 m option** would halve the similarity gap. It was not costed.
* **The tool OC (sub 20 % D) and the replica differ.** The plan recommends the replica for geometric similarity. The
  tool OC was used only for PO coverage numbers.
* **Not modelled here:** probe coupling, mast and positioner scattering, and ground reflection at 50–70 m (T10).
