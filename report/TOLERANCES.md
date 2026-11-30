# Surface, pointing and focusing tolerances: 35 m offset Cassegrain (Phase 3)

18 Oct 2026. `validation/tolerance_study.py` on `designs/compare35_newphysics/offset_cassegrain`. The outputs are
`tolerances.json` (as designed) and `tolerances_retuned.json` (max-margin sub settings from the robustness study),
with the logs `validation/tolerance_study*.log`.

**Model and setup**
* **Field model:** GO aperture field + Fresnel on the level wing rectenna. This is valid here: full-scale PO agrees to 1–2 %, and the sub is about 99 λ.
* **Frequency and band:** 5.79 GHz (λ 51.8 mm), band 25–40 W/m², target 80 % of the wing in band.
* **Losses:** the loss budget with its surface items removed, because surface errors are applied explicitly.
* **Errors that can be measured and compensated** (surface, deformation) are paid for in required source power. The cap is the 85 kW magnetron limit.
* **Errors not known at run time** (pointing, sub position) are scored as coverage at the operating power. That power is the one that keeps the target for a ±0.25 dB level error.
* **One error at a time.** A combined budget is still to do (see the end).

**Why the re-tuned settings are used.** The least-power settings at 55 and 60 kft sit exactly on the target: the best
coverage at any power is 80.0 %, so any error at all fails there. The tolerances below use the re-tuned settings,
which keep about 0.5 dB of margin at every altitude for 68–73 kW. The robustness study's 55–60 kft numbers show what
happens without that margin.

## 1. Surface (main dish, rms normal error)

**Random errors.** 10 Monte Carlo maps per point. The power ratio is the required source power with the error divided
by the power without it. The table gives the median over altitudes 55–75 kft.

| rms | c = 0.5 m (panel scale) | c = 2 m | c = 8 m (structure scale) | Ruze |
|---|---|---|---|---|
| 0.5 mm | 1.012 | 1.008–1.014 | 1.00–1.025 | 1.013 |
| 1 mm | 1.055 | 1.05–1.07 | 1.04–1.09, 90–100 % of maps feasible | 1.053 |
| 2 mm | 1.23; infeasible at 75 kft | 1.19–1.23; 0–80 % feasible | 1.13–1.28; 0–70 % feasible | 1.229 |
| 3 mm | 1.56–1.61; infeasible | infeasible | infeasible | 1.59 |

* **Panel-scale errors follow Ruze** (Milligan Eq. 8-69) to about 1 %. The scattered power spreads far beyond the wing (about λ/c), so it is just lost.
* **Structure-scale errors (c ≈ 8 m) also change the spot's shape.** The spread between samples grows, and at 2 mm a third of the maps cannot meet the target.
* **Power ceiling.** At 75 kft the link needs 72.6 kW (76.9 kW at the robust operating power). The 85 kW limit therefore allows a Ruze penalty of 1.17 (1.105). That sets a **ceiling of 1.75 mm rms (1.3 mm robust).**

**Large-scale deformations** (gravity at elevation, thermal, deployment and latching) as Zernike shapes. The table gives
the required-power ratio with the sub left alone and with it re-positioned. The as-designed run at 65–75 kft is used,
because there the baseline is the least-power setting and still has margin.

| Shape (rms) | 65 kft | 70 kft | 75 kft | Compensated by the sub? |
|---|---|---|---|---|
| Defocus 2 mm | 1.27 → 1.11 | 1.24 → 1.11 | 1.23 → 1.08 | **Mostly** (sub moved ~90 mm along its axis) |
| Defocus 3 mm | 1.63 → 1.12 | 1.59 → 1.17 | 1.57 → 1.13 | **Mostly** |
| Coma x 2 mm | 1.25 → 1.14 | 1.27 → 1.15 | 1.27 → 1.15 | Mostly (x move ~30 mm) |
| Coma y 2 mm | 1.26 → 1.20 | 1.26 → 1.20 | 1.25 → 1.20 | Partly; needs a **y** move (~20 mm) |
| Astigmatism 0° 2 mm | 1.06 → 1.06 | 1.08 → 1.07 | 1.08 → 1.08 | **No** |
| Astigmatism 45° 2 mm | 1.12 → 1.12 | 1.12 → 1.11 | 1.13 → 1.12 | **No** |
| Astigmatism 3 mm | 1.19–1.30 | 1.20–1.29 | 1.22–1.30 | **No** |

**What this means for the surface and structure:**
* **Total rms.** About 1 mm rms costs about 5 % power, and 1.3 mm is the ceiling with a robust operating margin.
  Fixed 35 m dishes reach 0.2–0.3 mm (ESA New Norcia, DSS-35; `literature/reflector_codes_survey.md`). Any solid panel
  technology (stretch-formed or machined aluminium, CFRP) is therefore far better than needed. The choice can be made
  on mass, cost and deployability.
* **What is binding: repeatable large-scale shape after deployment, especially astigmatism, which the sub cannot correct.**
  Specify astigmatism at ≤ 1 mm rms (about +1–3 %) and the total structure-scale error at ≤ 1 mm.
  Defocus and x-coma up to 2–3 mm are acceptable if the sub re-focuses after deployment (at about +8–15 % power).
* **Mesh.** A deployable mesh at about 1–1.5 mm rms is at the edge of the budget before its RF leakage and faceting,
  which are not modelled here. It needs its own check.

## 2. Pointing (beam aim error at the rectenna)

| Altitude | Below target at | 2-point coverage loss at |
|---|---|---|
| 55 kft | x 0.0125°, y 0.0125° | x 0.0075°, y 0.0075° |
| 60 kft | x 0.0075°, y 0.0125° | x 0.0025°, y 0.0075° |
| 65 kft | x 0.005°, y 0.0125° | x 0.0025°, y 0.0075° |
| 70 kft | x 0.0075°, y 0.0125° | x 0.0025°, y 0.0075° |
| 75 kft | x 0.01°, y 0.0125° | x 0.005°, y 0.0075° |

* **The requirement is about 0.005° (18 arcsec) total pointing error.** That is 1.4–1.9 m at the wing, tighter along the span (x) than across it.
* **Open-loop pointing of a container-deployed 35 m mount will not hold that.** It needs **closed-loop tracking**, for example a beacon on the aircraft.
* **The sub can be the fine-pointing actuator.** Moving it steers the beam (section 3), so a sub with x/y authority can do the fast correction.

## 3. Focusing: the sub-reflector move

**Stroke** (the settings across 55–75 kft):
* x from −419 to −81 mm (re-tuned) or −325 to −81 mm (least power);
* z from +31 to +145 mm.

This is essentially one move of about 360 mm along the walk-free axis, roughly 19° below x.

**Accuracy** (errors added on top of the setting, at the operating power, re-tuned settings):

| Error | Below target at | 2-point loss at | Spot shift at the wing |
|---|---|---|---|
| Translate x | 10–20 mm | 5–10 mm | 0.2 m per mm |
| Translate y | 20 mm | 10 mm | 0.23 m per mm |
| Translate z (axial) | 2–5 mm | **2 mm** | **0.43 m per mm** |
| Tilt about x | 0.05° | 0.02–0.05° | 0.63 m per 0.01° |
| Tilt about y | 0.02–0.05° | **0.01–0.02°** | 1.0 m per 0.01° |

* **The tight axes are z (±2 mm) and the tilts (±0.01–0.02°).** In this offset geometry they act mainly as pointing errors: an axial error of 1 mm moves the spot 0.43 m.
* **x and y can be ±5–10 mm.**
* **The no-moving-feed constraint holds.** The horn and waveguide stay fixed, and only the sub moves.

**Mechanism.** This is engineering judgement from the numbers above, not a computed result.
* **A long-stroke stage along the walk-free axis** (about 400 mm, repeatable to ≤ 1 mm). Ball screw or rack, with its rails stiff enough to keep tilt below 0.01° (0.17 mm per metre) at every elevation.
* **A short-stroke 6-DOF hexapod on that stage** (±20–50 mm, ±0.2°, 0.1 mm / 0.002° resolution), for z, y, tilt, coma and defocus trims after deployment, and fast fine pointing. Large-telescope sub hexapods work at this scale.
* **Alternative: a stiff 3-axis x/y/z stage.** It is acceptable if its tilt stays ≤ 0.01–0.02° over the stroke, with pointing done by the mount and tracking loop instead.

## 4. Sub-reflector surface (re-tuned settings, 20 Monte Carlo maps per point)

Random normal errors on the 5 m sub that move with it; path 2δ·cos(incidence) per ray. Median power ratio:

| rms | c = 0.2 m | c = 1 m |
|---|---|---|
| 0.3 mm | 1.000–1.004 | 1.002–1.004 |
| 0.5 mm | 1.005–1.010 | 1.004–1.013 |
| 1 mm | 1.037–1.047 | 1.003–1.039 |
| 2 mm | 1.15 | 1.10–1.13 |

**Spec the sub at ≤ 0.5 mm rms** (≤ 1 %). It is a 5 m part, so machined or CFRP panels reach this easily.

## 5. Combined error budget (all errors at once, 100 Monte Carlo draws per altitude)

**How each draw works.**
* **Fixed errors** are drawn first: main-dish panel and structure errors, astigmatism, and sub surface. The power is
  then re-set to the robust operating power of that deformed beam, as commissioning would.
* **Run-time errors** are drawn next: sub x/y/z and tilt, pointing in x and y, and a level error (power or gain).
* **Coverage** is scored at that power.

**Candidate allocation (1σ).** Each error is set at about a third of its single-error 2-point tolerance:

| Error | 1σ |
|---|---|
| Main panels (c = 2 m) | 0.7 mm |
| Main structure (c = 8 m) | 0.5 mm |
| Astigmatism | 0.7 mm |
| Sub surface | 0.3 mm |
| Sub x and y | 3 mm each |
| Sub z | 0.7 mm |
| Sub tilt, each axis | 0.005° |
| Pointing, each axis | 0.0025° |
| Level | 0.1 dB |

**Results.** P(≥ 80 %) is the share of draws that keep at least 80 % of the wing in band.

| Altitude | Candidate: P(≥ 80 %) | Median / p10 coverage | Source median / p90 | Relaxed ×2: P(≥ 80 %) | Relaxed ×2: draws within 85 kW |
|---|---|---|---|---|---|
| 55 kft | **94 %** | 84.3 / 80.3 % | 74.7 / 79.3 kW | 55 % | 49 % |
| 60 kft | **92 %** | 83.8 / 80.2 % | 74.5 / 78.6 kW | 53 % | 47 % |
| 65 kft | **88 %** | 83.8 / 79.7 % | 74.8 / 78.1 kW | 57 % | 41 % |
| 70 kft | **98 %** | 84.8 / 81.6 % | 75.8 / 77.7 kW | 68 % | 25 % |
| 75 kft | **98 %** | 85.4 / 82.3 % | 81.0 / 82.9 kW | 70 % | 0 % |

* **The candidate allocation works.** 88–98 % of draws keep the target, and every draw fits within 85 kW.
* **Doubling every tolerance fails.** Only about half the draws keep the target, and at 75 kft the power needed exceeds the magnetron every time.
* **This is the budget to hand to the structure and mechanism designers.** The weakest altitude, 65 kft, would gain the most from more margin.

## 6. Mesh (if the main dish is a deployable mesh)

**RF leakage.** First-order inductive wire-grid model: normalised reactance X = (a/λ)·ln(a/πd), transmitted power
4X²/(1 + 4X²), at normal incidence. Check it with a full-wave unit-cell model before choosing a mesh.

| Opening a | Wire d | Leakage | Loss |
|---|---|---|---|
| 1 mm | 0.03 / 0.1 mm | 0.8 % / 0.2 % | 0.04 / 0.01 dB |
| 2 mm | 0.03 / 0.1 / 0.3 mm | 5.3 / 2.0 / 0.3 % | 0.24 / 0.09 / 0.01 dB |
| 3 mm | 0.03 / 0.1 / 0.3 mm | 13.9 / 6.4 / 1.8 % | 0.65 / 0.29 / 0.08 dB |
| 5 mm | 0.1 / 0.3 mm | 22 / 9 % | 1.1 / 0.43 dB |

**Faceting.** Flat facets on the actual offset paraboloid (least-squares planes, area weighted):

| Facet | rms | Power ratio |
|---|---|---|
| 0.5 m | 0.17 mm | 1.002 |
| 0.75 m | 0.38 mm | 1.008 |
| 1.0 m | 0.68 mm | 1.024 |
| 1.5 m | 1.52 mm | 1.13 |
| 2.0 m | 2.7 mm | 1.45 |

**What this means for a mesh.**
* **Openings ≤ 2 mm** (about λ/25) with ≥ 0.1 mm wire keep leakage ≤ 2 % (≤ 0.1 dB).
* **Facets ≤ 0.75 m**, or doubly curved panels. A 1 m facet alone takes 0.68 mm of the roughly 1 mm budget.
* **The leaked power goes behind the dish** at the 2 % level (about 1.5 kW at 75 kW). That is a personnel-safety item for the operating area.

## 7. Wind (loads only; deflections need the structure)

Face-on drag ½ρv²·Cd·A on the 962 m² aperture at the 1300 m site (ρ = 1.07 kg/m³). Cd = 1.2–1.5 is assumed for a solid dish; a mesh has lower drag.

| Wind | Pressure | Force | Moment (assumed lever 0.2 D, Cd 1.5) |
|---|---|---|---|
| 10 m/s | 54 Pa | 62–77 kN | 0.54 MN·m |
| 15 m/s | 120 Pa | 139–174 kN | 1.2 MN·m |
| 20 m/s | 214 Pa | 247–309 kN | 2.2 MN·m |
| 25 m/s | 334 Pa | 386–483 kN | 3.4 MN·m |

* **The mount cannot hold pointing against wind by stiffness alone.** Holding 0.0025° against 0.54 MN·m would need about 10¹⁰ N·m/rad.
* **Steady wind** is taken out by the closed tracking loop. Gusts need servo bandwidth.
* **Set an operational wind limit** for full performance. These loads also size the mount, the container interface and the anchoring.

## 8. Dynamic pointing (aircraft motion and position knowledge)

**Angular rate** at the shortest slant range, 15.6 km:

| Aircraft speed | Rate | Lag that uses the 0.0025° pointing allocation |
|---|---|---|
| 15 m/s | 0.055°/s | 45 ms |
| 25 m/s | 0.092°/s | 27 ms |
| 40 m/s | 0.15°/s | 17 ms |
| 60 m/s | 0.22°/s | 11 ms |

**Position knowledge:**
* 3 m (standalone GNSS) = 0.008–0.011°, about 4× the whole allocation.
* 0.5 m = 0.0013–0.0018°.
* 0.1 m (RTK/PPP) = 0.0003–0.0004°.

**What this means.**
* **Feed-forward from the aircraft's predicted track is required.** The lag budget is 10–50 ms.
* **The aircraft needs RTK-class position** (≤ 0.1–0.2 m) for the rectenna itself, including the lever arm from the GNSS antenna and the aircraft's attitude.
* **Or close the loop on the RF beam:** a pilot beacon or retro-directive scheme on the wing.

## 9. Phase 1 with PO

`validation/phase1_tolerance_po.py`: the 0.8 m Gregorian with the dual-mode horn, at its PO-optimised settings, 200 W.
Each value is the error that costs 2 points of coverage.

| Range | Coverage | Pointing x / y | Sub x / y / z | Sub tilt x / y |
|---|---|---|---|---|
| 5 m | 28 % | 17.5 / < 2.5 cm | < 0.5 / 2 / 0.5 mm | 1 / 0.1° |
| 10 m | 62 % | 5 / 12.5 cm | < 0.5 / 5 / 0.5 mm | 2 / 0.1° |
| 15 m | 90 % | 7.5 / 2.5 cm | < 0.5 / 1 / < 0.5 mm | 0.5 / 0.1° |
| 20 m | 89 % | 2.5 / 2.5 cm | 1 / 0.5 / 1 mm | 0.2 / 0.2° |
| 25 m | 92.5 % | 5 / 2.5 cm | 1 / 0.5 / 1 mm | 0.2 / 0.2° |

* **Surface.** Main-dish rms of 0.5 mm costs ≤ 1.5 %, 1 mm costs 2–9 %, and 2 mm fails several ranges. A machined 0.8 m dish (typically well under 0.1 mm) makes this negligible.
* **The sub needs sub-millimetre positioning.** At 5–15 m the PO-optimised settings sit on a knife edge: x errors below 0.5 mm already cost 2 points. This adds to the case that a 6 λ sub cannot practically focus Phase 1 at short range.
* **Pointing** needs 2.5–7.5 cm at the rectenna, which is 0.06–0.3°. That is easy at Phase 1 ranges.

## 10. Band 25–35 W/m² instead of 25–40 (Phase 3 feasibility)

**Method.**
* Same 35 m geometry, band narrowed to 25–35 W/m², target 80 %.
* Sub settings found by a brute-force scan on a 5 mm grid along and across the move axis, refined to 1 mm. The design
  tool's own search missed the feasible region at 60 kft (99 kW against 71 kW).
* Then the full tolerance study from those settings.
* Files: `validation/band25_35_*.py/.log`; outputs in `designs/band25_35/` (gitignored).

| Altitude | Least source power (0.94 / 0.75 dB line) | Best coverage at any power | Candidate allocation: P(≥ 80 %) | Median coverage |
|---|---|---|---|---|
| 55 kft | **97.4 / 93.2 kW (over 85 kW)** | 80.0 % | 28 % | 75 % |
| 60 kft | 71.0 / 67.9 kW | 80.0 % | 23 % | 74.5 % |
| 65 kft | 69.3 / 66.3 kW | 80.0 % | 15 % | 75 % |
| 70 kft | 67.3 / 64.4 kW | 80.0 % | 3 % | 75.5 % |
| 75 kft | 72.6 / 69.5 kW | 83.4 % | 52 % | 80 % |

**Not feasible for this design.**
* At 55 kft the power exceeds the magnetron limit even with the new feed line.
* At 55–70 kft the best beam reaches exactly 80 % and no more, so there is no margin. Single-error tolerances against the
  target are zero, and only 3–28 % of combined draws keep the target, against 88–98 % at 25–40 W/m².
* **Options:**
  * keep 25–40 W/m²;
  * lower the target (median coverage is about 75 %);
  * re-size the antenna for 25–35 W/m². A wider or flatter beam needs a different dish or horn, not just a different sub setting.

## Still not covered

* **Structural analysis** of the dish and mount: gravity and thermal deformation maps, and wind deflection. Those maps would feed the deformation analysis in section 1.
* **A full-wave unit cell of the chosen mesh.**
* **Servo-loop design** against gust spectra.
* **Number of samples.** 100 combined draws per altitude: the P(≥ 80 %) values carry ± 3–5 % sampling error.
