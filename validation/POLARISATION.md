# Polarisation purity (axial ratio): method, benchmarks and design results

Module: `beamdesign/polarisation.py`. Benchmarks: `python -m validation.polarisation_benchmark`
(`polarisation_results.json`). Design results: `python -m validation.polarisation_designs`
(`polarisation_designs.json`). Fast tests: `tests/test_polarisation.py`.

## Method

1. **Feed.** The CP horn is two TE11 polarisations in quadrature, x + j w y. With the code's complex E- and H-plane
   patterns this radiates e^{jφ}[E(θ) θ̂ + j H(θ) φ̂]: co-polar (E + H)/2, cross-polar (E − H)/2 e^{j2φ}. w models
   the polariser (amplitude imbalance and phase error); `polariser(ar_db)` sets it from an on-axis AR.
2. **Reflectors.** Each feed ray is traced exactly through the subreflector (any confocal quadric: ellipsoid for
   Gregorian, hyperboloid for Cassegrain) and the main paraboloid. The field vector is reflected at each surface
   with the PEC law E_r = −E_i + 2(n·E_i)n (Balanis Sec. 15.4.1, Silver). The aperture field's circular components
   give its local cross/co ratio Q.
3. **Rectenna.** The co field is the package's scalar aperture field A; the cross field is A·Q. Both are propagated
   with the package's Fresnel model; the paraxial kernel acts on each transverse component alike. AR follows point
   by point from |E_x/E_co| as AR = (1 + r)/(1 − r).
4. **Ellipse algebra.** Balanis Eqs. 2-66/2-67 (OA/OB), the circular-component form (Milligan Sec. 1-11), and
   Stokes V/I. All use the e^{+jωt} convention: L = (u + jv)/√2, R = (u − jv)/√2.

## Benchmarks (all pass)

| # | Reference | Check | Result |
|---|---|---|---|
| P1 | Balanis Eqs. 2-66/2-67; Milligan 1-11; Stokes | Three AR formulas on 2000 random ellipses; cot(δ/2) for equal amplitudes | Agree to 3×10⁻¹⁰; cot(π/8) exact |
| P2 | Milligan Sec. 1-11 | AR ↔ cross-polar level | 0.5/1/2/3/6 dB → −30.8/−24.8/−18.8/−15.3/−9.6 dB |
| P3 | Balanis Table 12.2 TE11 patterns (Huygens obliquity) | Horn AR(θ), a = 0.8, 1.2 and 2λ, 0–60° | Within 0.006 dB; a balanced feed gives 0 dB |
| P4 | Ludwig (1973), Balanis 15.4 | Prime-focus paraboloid: balanced feed → no aperture cross-pol; real horn → aperture cross-pol = feed (E−H)/(E+H) | 2×10⁻¹⁶ and 6×10⁻¹⁶ |
| P5 | Equivalent paraboloid (Hannan) | Same through an axisymmetric Cassegrain | 3×10⁻¹⁶ and 4×10⁻¹⁶ |
| P6 | Chu and Turrin (1973); Milligan Eq. 8-48 | Offset paraboloid, CP: pure CP aperture field, beam squint from its phase slope | Cross/co 3×10⁻¹⁶; squint 0.3398° vs 0.3416° (0.5 %); opposite hands squint oppositely |
| P7 | Milligan Eqs. 8-85/8-86; Granet (2002) | Mizugutch offset Gregorian (Phase 1): no cross-pol for a balanced linear feed, no CP squint | Both zero to 10⁻¹⁶; traced rim 0.349 m vs 0.350 m design |
| P8 | Full vector PO (horn mouth source) | Phase 1 rectenna at 20 m: GO tracing + Fresnel vs PO | Mean AR 0.16 vs 0.09 dB; max 0.44 vs 0.29 dB; cross −39.7 vs −43.9 dB (GO conservative at a 6λ sub) |

## Results for the recommended antennas (no polariser error)

| Design | Horn AR at its illumination edge | Aperture cross-pol | AR on the rectenna, mean / max | Cross-pol at rectenna |
|---|---|---|---|---|
| Phase 1: 0.7 m offset Gregorian, 20 m (PO) | 10.7 dB at 38° | −16.1 dB | 0.09 / 0.26 dB | −44.3 dB |
| Phase 2: 5 m offset single, 160 m | 10.6 dB at 38° | −16.5 dB | 1.73 / 4.47 dB (74 % of points < 3 dB) | −22.8 dB |
| Phase 3: 35 m Cassegrain, 55 → 75 kft | 28.1 dB at 22° | −14.6 dB | 0.42 / 1.61 → 0.21 / 0.79 dB | −31.0 → −36.2 dB |
| Phase 3: 35 m offset Cassegrain | 16.7 dB at 22° | −15.3 dB | 0.40 / 1.54 → 0.20 / 0.74 dB | −31.6 → −36.8 dB |
| Phase 3: 35 m offset single | 24.2 dB at 22° | −14.0 dB | 0.44 / 1.75 → 0.23 / 0.87 dB | −30.5 → −35.6 dB |

* **The plain conical TE11 horn misses "AR < 3 dB within ±30°".** It reaches 3 dB at 13–25°, because its E- and
  H-plane beamwidths differ.
* **A dual-mode (TE11 + TM11, Potter) horn of the same taper fixes it.** Its AR is 0.5–1.3 dB at the cone edge. On
  the rectenna, the Phase 3 Cassegrain falls to ≤ 0.06 dB (coverage unchanged) and the Phase 2 offset single to
  ≤ 0.10 dB.
* **Polariser error adds almost directly.** A 0.5 dB polariser gives a Phase 3 rectenna AR of 0.7–0.9 dB mean,
  1.2–2.1 dB max; 1 dB gives 1.2–1.4 dB mean, 1.7–2.6 dB max.
* **Offset singles keep the feed's cross-pol on axis; Mizugutch duals cancel it.** In an offset single the feed's
  e^{j2φ} cross-pol does not cancel on axis (the aperture is off the feed axis). In a dual that meets the Mizugutch
  condition, the feed maps to an equivalent axisymmetric paraboloid and the term cancels on axis. Hence Phase 1's
  −44 dB against Phase 2's −23 dB.

## Limits

* GO polarisation tracing ignores subreflector-edge diffraction. That is conservative at 6λ (P8); at Phase 3 subs
  (31λ and up) GO is accurate.
* Feed patterns are the code's TE11 / dual-mode aperture models, not measured horns.
* The elliptical-beam feed of the fan and ellipse concepts has no E/H model (idealised cos^q), so their AR cannot be
  computed until a real feed is designed.
* AR is the transmit field incident on the rectenna. The rectenna's own AR and polarisation mismatch are separate.
