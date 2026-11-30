# Sub-reflector travel, step size and surface tolerance: 35 m offset and regular Cassegrain (Phase 3)

9 Nov 2026. Script `validation/sub_motion_study.py` (`matrix`, `sensitivity`). Results are in `designs/sub_motion/` (gitignored).

**Designs.** These are the trade-study points (TRADE_RESULTS.md), rebuilt exactly as `validation/trade_study.py` builds them.
* **OC** = `offset_cassegrain_H2`, choice [14, 12, 0.12, 18].
* **CA** = `cassegrain_fd0.40_sub2.0m_H2`, f/D 0.40, 2.0 m sub, M = 1.815, e = 3.454.

**Common inputs.** 5.8 GHz (λ = 51.69 mm), 0.75 dB feed line, 25–40 W/m² band, 80 % of the wing, 85 kW cap.

**Envelope.** 140 cases: 15–24 km × 0–30° slant × wing headings 0° and 90°.

**Identity checks.** The matrices reproduce the repo's results exactly:

| Design | Least power, cases ≤ 85 kW | Worst kW | Robust, cases ≤ 85 kW | Worst kW |
|---|---|---|---|---|
| OC | 113/140 | 156.5 | 78/140 | 207.9 |
| CA | 119/140 | 101.0 | 61/140 | 127.0 |

The repo numbers are TS1/TS4 for least power and TSP5 for robust.

## 1. Sub travel (per-case optimum, F2)

All moves are translations of the sub from its design position, in the main-dish frame:
* x: in the offset plane;
* y: across it;
* z: along the paraboloid axis.

The CA moves along its axis only.

| Design | Setting | All 140 cases | Cases ≤ 85 kW |
|---|---|---|---|
| OC | least power | x −352…+248, z −116…+122, y 0 | x −352…−64, z +24…+122 |
| OC | robust ±0.25 dB | x −454…+272, z −131…+151, y 0 | x −454…−64, z +24…+151 |
| OC | robust, walk-free frame | along −478…+300, across −37…0 | along −478…−69, across −18…0 |
| CA | least power | z −16…+12 | z −16…+12 |
| CA | robust | z −25…+12 | z −16…+12 |

All values in mm.

* **The OC needs one long axis.** It is the walk-free axis, 20.5° below x, about 780 mm end to end. The cross-axis stays within 37 mm.
* **The positive-x half of the OC travel serves heading 90 only.** Those cases need 89–208 kW, over the cap. So a stroke that serves only the cases under the cap is about 390 mm along the axis.
* **At 18–24 km a fixed sub serves the whole range** for every design (TRADE_SENSITIVITY.md). The travel is driven by 15–17 km.
* **y is zero for focusing on both designs**, by symmetry. A y range is only needed for trims: coma-y from main-dish deformation needs about 20 mm (TOLERANCES.md §1).
* **55–75 kft at 20° slant** (OC, `/mnt/project-files/slant20_55-75kft/results.json`), robust settings:
  * heading 0: x −356…−67, z +25…+120;
  * heading 90: x −67…+272, z −129…+25.

**Recommended ranges:**
* **OC.** About ±25 mm of margin each end, plus reserve for compensating main-dish deformation (TOLERANCES.md §1: 2 mm rms of defocus needs about 90 mm along the axis):
  * x −500…+300 mm;
  * z −160…+180 mm;
  * y ±25 mm.
* **CA.** z ±50 mm (the trade's hexapod; 37 mm used); x and y ±20 mm for alignment and gravity trims only.

## 2. Step size (sub position sensitivity)

**Method.**
* From each case's operating setting, the sub is translated by δ along x, y or z and coverage is re-scored.
* The OC is traced exactly (`aperture_field(T)`).
* The CA axial move is traced exactly. For a CA lateral move, the first-order path change is δ·(k_in − k_out) per ray (Fermat's principle):
  * checked against the exact axial trace: 2e-4 mm error at 1 mm, 2e-3 mm at 5 mm;
  * its beam steer, 1.34 mdeg/mm, is close to Milligan §8-13.3: a lateral sub move acts as a feed move scaled by (M−1)/M, which gives 1.84 · BDF mdeg/mm, so a BDF of 0.73.
* "Steer" is the beam deviation per mm. The "re-aimed" column assumes the tracking loop takes that steer out.
* The 1 % column is the move that adds 1 % to source power.
* Cases: 15/17/20/24 km × 0/30° × both headings, at the robust and the least-power settings.

| Design, cases | x: 1 % / steer | y: 1 % / steer | z: 1 % / steer | Re-aimed 1 % |
|---|---|---|---|---|
| OC 20–24 km | 10–11 mm / 0.48 | 8–10 mm / 0.61 | 2.9–3.8 mm / 1.34 | x, y > 20 mm; z > 5 mm |
| OC 15–17 km, heading 0, robust | margin lost at 2–5 mm | 1–5 mm | 0.5–1 mm | z 1–3 mm |
| OC heading 90, 15–20 km (over the cap) | < 0.5 mm | 2–5 mm | < 0.25 mm | – |
| CA 17–24 km | 4.7–5.2 mm / 1.34 | 4.7–5.2 mm / 1.34 | 2.5–3.5 mm / 0 | x, y 25–30 mm |
| CA 15–17 km, robust | 0.5–1 mm | 0.5–1 mm | < 0.1 mm (spike) | x, y ≥ 5 mm |

Steer is in mdeg per mm of sub move.

* **The short-range robust settings sit on cliffs, not slopes.** The ±0.25 dB margin is either kept or lost, so these limits are positioning limits, not power slopes. The CA at 15–17 km is less than 0.1 mm wide in z.
* **Recommended steps** (half a step is the worst rounding error):

| Design | z step | x, y step | Repeatability |
|---|---|---|---|
| OC | 0.25 mm | 1 mm | ±0.5 mm z, ±2 mm x/y |
| CA | 0.1 mm | 1 mm | – |

  * OC: a 0.25 mm z step is 0.34 mdeg of beam steer, against the 2.5–5 mdeg pointing allocation.
  * CA: the 0.1 mm z step is only needed for the 15–17 km robust settings; 0.5 mm suffices at 17–24 km.

## 3. Surface tolerance

**Definition.** RMS of the error normal to the surface, about the best-fit surface. Piston and tilt are removed, and defocus where the sub refocuses. The RMS is weighted by the aperture illumination |E| (Milligan Eq. 8-22).

**Ruze loss.** PEL = exp(−A (4π δn / λ)²) (Milligan Eq. 8-21 and Eq. 8-69, with Table 8-7 giving A for normal errors).
* Main dish: path = 2 δn cos(ψ/2) (Eq. 8-23), so A = ⟨|E| cos²(ψ/2)⟩.
* Sub: path = 2 δn cos(incidence), so A = ⟨|E| cos² i⟩.

**Benchmark.** With uniform illumination the code gives the table values:
* A = 0.844 for an f/D 0.40 paraboloid, equal to Table 8-7 (e = 1);
* 0.648 for the CA hyperboloid (e = 3.45), against Table 8-7's 0.670 at e = 3.0, with the trend falling with e.

| Surface | A | +1 % | +2 % | +5 % | +10 % |
|---|---|---|---|---|---|
| OC main | 0.879 | 0.44 mm | 0.62 mm | 0.97 mm | 1.35 mm |
| CA main | 0.888 | 0.44 mm | 0.61 mm | 0.96 mm | 1.35 mm |
| OC sub | 0.603 | 0.53 mm | 0.75 mm | 1.17 mm | – |
| CA sub | 0.746 | 0.48 mm | 0.67 mm | 1.05 mm | – |

Each column is the normal RMS at that source-power increase.

**Cross-checks against the repo's Monte Carlo** (random maps in the coverage model):
* OC main, panel scale: Ruze to about 1 % (TOLERANCES.md §1).
* OC sub at 1 mm: 1.037–1.047, against 1.036 from A here (TOLERANCES.md §4).
* Allowable main RMS at +10 % with axial refocus (TS2): OC 1.33 mm and CA 1.02 / 1.13 mm, against 1.35 mm from Ruze. The CA's sensitive 15 km cases make it tighter than Ruze.

**Not constant across the surface.** The share of the Ruze loss by zone of the main aperture radius:

| Zone (r/a) | Area | OC loss share | CA loss share |
|---|---|---|---|
| 0–0.5 | 25 % | 39 % | 48 % |
| 0.5–0.8 | 39 % | 40 % | 37 % |
| 0.8–1.0 | 36 % | 21 % | 14 % |

* **Zoned main-dish spec** (both designs, ≈ 1.0 mm illumination-weighted, about +5 %): ≤ 0.8 mm (r < 0.5a), ≤ 1.0 mm (0.5–0.8a), ≤ 1.3 mm (outer).
* **On the OC sub** the path factor cos² i runs from 0.31 to 0.91 across the surface. The more oblique areas tolerate up to 1.7× the RMS.
* **Large-scale shapes do not follow Ruze.** Astigmatism cannot be corrected by the sub: hold it to ≤ 1 mm rms. Defocus and coma are largely refocusable (TOLERANCES.md §1).

**Recommended:**
* main ≤ 1.0 mm rms (zoned as above);
* sub ≤ 0.5 mm rms (+0.9 % OC, +1.1 % CA);
* astigmatism ≤ 1 mm.
