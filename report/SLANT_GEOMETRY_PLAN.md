# Plan: horizontal offset of the aircraft (slant range and incidence angle)

**The scenario.** The Phase 3 aircraft flies at an altitude h of 55 000–75 000 ft, at a horizontal ground distance x
from the transmitter. The model currently assumes the rectenna is straight down the beam at a given range, facing it
square-on. With a horizontal offset, two things change:

* **Range.** The path becomes the slant range R = √(h² + x²).
* **Incidence.** The beam reaches the (assumed level) rectenna at an incidence angle ψ = atan(x/h) from its normal.
  The elevation angle seen from the ground is 90° − ψ.

## Physics

**Assumption: the transmitter tracks the aircraft.** Its beam axis points along the slant path. Everything the code
does now (aperture field, focus, Fresnel propagation, beam metrics) then still applies, in a frame aligned with the
beam, at range R. The new work is in how the beam meets the rectenna.

1. **Density on the rectenna surface.** What the rectifiers receive is the power per square metre of rectenna:
   *S_rect = S_beam(R) · cos ψ · E(ψ) · L_atm(ψ)*.
   * **cos ψ** is the projected area: a tilted sheet intercepts less of the beam per square metre. The 25–35 W/m² band
     is applied to S_rect.
   * **E(ψ)** is an optional element-pattern factor, cos^q ψ with q = 0 by default. Use q > 0 if the rectenna elements'
     own gain falls off faster than projected area. Off-boresight CP axial ratio is a further element property that
     could be added later.
   * **L_atm** is an optional slant-path atmospheric loss, zenith loss / sin(elevation), with a default of 0 dB.
     At 5.8 GHz the zenith loss is about 0.04 dB, so this only matters at low elevation.

2. **Rectenna footprint as the beam sees it.**
   * **Projection.** Seen from the transmitter, the level rectenna is foreshortened by cos ψ along the "radial"
     direction (horizontal, pointing from the transmitter towards the aircraft). Across that direction it is
     unchanged.
   * **Heading matters.** The strip's long axis is at angle φ to the radial direction. A rectenna point (u along the
     long axis, v across) maps to beam-plane coordinates a·cos ψ (along the projected radial direction) and b (across
     it), where a = u cos φ − v sin φ and b = u sin φ + v cos φ.
   * **Example:** at ψ = 50°, a 29 m strip pointing at the transmitter (φ = 0) looks 18.6 m long to the beam. Pointing
     across (φ = 90°), it still looks 29 m long, and only its 1 m width is foreshortened. So the heading changes the
     beam width needed, and the best focus setting with it.
   * **Range spread.** Each point also sits a·sin ψ nearer or further along the beam: up to ±11 m at ψ = 50° on a 20 km
     path. The plan is to evaluate the field at the projected points at range R. It will be checked against an
     evaluation at each point's own range (see Validation), because the depth of focus at these ranges is
     kilometres.

3. **Scale of the effect.** In the far field, the power needed for the same S_rect grows as (R/h)³ compared with
   directly overhead at the same altitude:

   | Altitude | 0 km | 5 km | 10 km | 20 km | 30 km | 50 km offset |
   |---|---|---|---|---|---|---|
   | 55 000 ft (ψ at 20 km: 50°) | 1.00 | 1.14 | 1.58 | 3.77 | 8.62 | 31.1 |
   | 75 000 ft (ψ at 20 km: 41°) | 1.00 | 1.07 | 1.30 | 2.35 | 4.49 | 13.9 |

   The near-field models will refine these numbers, including the footprint effect, which can work in the design's
   favour. A 20 km offset at 55 000 ft roughly quadruples the power. The current Phase 3 sizing (116 kW, set by
   75 000 ft directly overhead) holds only near overhead. A 5 km offset at 75 000 ft already needs about 7% more.

## Implementation

**A. Inputs (`spec.py`, CLI, GUI)**
* `geometry`: `"range"` (today's behaviour, the default) or `"slant"`.
* For `"slant"`:
  * `altitudes_m` (list), and `ground_offsets_m` (list). Every altitude/offset pair is one operating case, up to 60
    cases.
  * `rectenna_heading_deg`: the long-axis angle φ to the radial direction. Default `[0, 90]`, evaluating both and
    reporting the worse, since the heading is not known in advance. A single value fixes it.
  * `element_cos_exponent` q (default 0), and `atmos_zenith_loss_db` (default 0).
* The CLI and GUI take altitude and offset in m, km or ft (the GUI already has unit switching for distances).
* `distances_m` stays for `"range"` mode. In `"slant"` mode the slant ranges are derived per case.

**B. Operating cases instead of distances**
* Each geometry module now loops `for R in distances`. That changes to `for case in spec.cases()`, where a case
  carries R, h, x, ψ, φ and the scale factor.
* In `"range"` mode a case is just R with ψ = 0, so existing designs reproduce exactly. This is a regression test.
* Each operating row gains the columns altitude, offset, slant range, elevation, ψ, heading and the cos ψ · E · L_atm
  factor.

**C. Evaluating the beam on the tilted rectenna (`nearfield.Rectenna`)**
* A new method gives each rectenna cell's beam-plane position for a case, plus the surface factor.
* **Planar models** (offset, offset Gregorian):
  * For φ = 0° or 90°, the projected cells are still a rectangular grid, just rescaled, so the existing separable
    Fresnel calculation is used unchanged.
  * For other headings, the code evaluates a beam-plane grid covering the projected footprint (no coarser than half
    a cell) and interpolates. With numpy, a direct per-cell sum is also affordable.
* **Axisymmetric models** (Cassegrain, ring focus): the radial profile is evaluated at each cell's projected radius.
  This is trivial.
* `eval_values` is unchanged: it receives S_rect per watt (beam density × factor).
* Delivered power: rectenna power = Σ S_rect × cell area. This equals the beam flux through the projected area, which
  will be tested.
* The hot-spot guard and the beam metrics (gain, beamwidth, contours) stay in the beam-normal plane. Those are what a
  safety or exposure check needs.

**D. Outputs**
* **Build sheet and CSV:** per case, the slant geometry and factor, the focus setting and the source power.
* **"Operating envelope" table:** the power needed against (altitude × offset), and the largest offset reachable at
  the rated power for each altitude.
* **GUI:**
  * Maps keep the beam-plane view, with the projected rectenna outline (a foreshortened, possibly rotated rectangle)
    and the dB contours. A toggle shows the map in rectenna-plane coordinates instead.
  * A new chart of power needed (or coverage at the rated power) against ground offset, one line per altitude.
  * The distance picker becomes a case picker, labelled as altitude / offset.

**E. Validation**
* **Regression:** `"range"` mode, and `"slant"` with x = 0, reproduce today's Phase 3 results exactly.
* **Analytic far-field check:** uniform aperture, R ≫ 2D²/λ. The rectenna surface density must equal
  P·G·cos ψ/(4πR²) at the centre cell, and the delivered power must equal the beam flux through the projected area.
* **Projection check:** the beam-plane coordinates of known corner cells for ψ = 50° and φ = 0°, 90° and 30°, worked
  by hand.
* **Range-spread check:** evaluate each cell at its own range (a·sin ψ offset), using the numpy exact Rayleigh-Sommerfeld
  routine in `validation/exact_gregorian.py`. Compare with the single-range approximation at the largest ψ used, and
  add a warning if the difference exceeds 1%.
* **Studies:** re-run Phase 3 (and the 50 kW study) over the offset envelope. Report the power for each altitude
  against offset, and how the best antenna and dish change.

## Effort

About 1–1.5 sessions, not counting study run time. With the recent speed-ups, a 5 × 6 altitude/offset envelope
should take minutes per antenna.

| Step | Effort |
|---|---|
| Spec and cases, axisymmetric models, regression tests | 0.5 |
| Planar models (separable and general heading), validation | 0.5 |
| Writer, GUI inputs, envelope chart, map outline | 0.5 |

## Decisions needed

1. **Does the transmitter track the aircraft?** The plan assumes it does (the dish slews to the slant direction). If
   the beam stays fixed, the aircraft sits off the beam axis, and the model then needs off-axis pattern evaluation
   instead.
2. **Rectenna attitude.** Level (horizontal) is assumed. Should aircraft bank or pitch be included, or is the strip
   heading relative to the transmitter enough?
3. **Heading.** Is it known (e.g. the aircraft flies circles or racetracks round the site, so the strip is tangential,
   φ = 90°)? Or should the worse of 0° and 90° be reported, which is the plan's default?
4. **Element pattern.** Projected area only (cos ψ, q = 0), or do you have the rectenna element pattern to use
   instead?
5. **Offsets of interest.** What range of horizontal offsets should the envelope cover? The tables above go to 50 km.
