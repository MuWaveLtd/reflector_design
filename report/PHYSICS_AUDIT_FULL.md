# Physics audit of the power-beaming design model

*October 2026, prepared for technical review. All numbers are reproducible with the scripts named in each section.*

## 1. Verdict

The design model computes the power density on the rectenna as follows:

1. **Horn:** a conical TE11 aperture-integration horn feeding an offset dual reflector.
2. **Reflectors:** a geometric-optics (GO) ray trace with ray-tube amplitudes to an aperture plane.
3. **Propagation:** the radiating-near-field (Fresnel) aperture integral to the rectenna.
4. **Losses:** an itemised textbook loss budget.

This is the standard **aperture-distribution method** (Balanis Sec. 15.4.1 C; Milligan Ch. 8). It has been checked
end to end against:

* a **measured** near-field power-beaming link (JPL Goldstone 1975);
* published radio-telescope beams (GBT, ALMA);
* textbook closed forms (Balanis, Milligan);
* published physical-optics (PO) results (Granet 2002);
* two **independently written vector-PO codes** that solve the same problem without rays or aperture planes.

**Where the method is valid it agrees with all of these to within a few per cent in power density.**

One regime was found where it is **not** valid: refocusing by **moving a small subreflector** (≤ about 30 λ, Fresnel
number of the sub-to-main path ≲ 5). GO then overstates the defocus by 1.5–4×. Every result in this document
therefore uses one of two approaches:

* **(a) The subreflector fixed at its designed position.** GO and PO agree there.
* **(b) Sub positions found and scored with full vector PO**, with the horn's actual mouth field as the source.

| Stage | Model | Textbook basis | Independent evidence | Agreement |
|---|---|---|---|---|
| Horn | TE11 aperture integration with flare phase S; phase centre by max PEL | Milligan Sec. 7-2, Tables 7-4/7-5 | Balanis Table 12.2 and Eq. 13-59 | HPBW within 0.5–1 %; directivity within 0.04 dB; horn loss within 0.03 dB of Milligan Table 7-4 |
| Horn near field | Mouth field as Huygens J, M currents with the exact kernel | Milligan Sec. 2-2 | Reproduces the far-field E/H patterns | 0.02–0.3 dB to 60° |
| Reflector geometry | Exact paraboloid / ellipsoid / hyperboloid; Mizugutch tilts in closed form | Milligan Sec. 8-17; Granet (2002) | Granet Table 5, all 12 design options | ≤ 3.3e-4 relative; traced geometry ≤ 1e-4 λ |
| Aperture field | GO ray tubes (energy conservation per tube, Milligan Eq. 8-84) | Balanis Sec. 15.4.1 C; Milligan Ch. 8 | Balanis Eqs. 15-55/15-59, Ex. 15.3; GBT, ALMA | ε_ap within 0.0006; HPBW 1.187–1.243 λ/D vs measured 1.222 (GBT); ε_ap 0.689–0.731 vs 0.71 |
| Propagation | Fresnel (paraxial Milligan Eq. 2-21) | Milligan Sec. 2-2.1; Balanis Sec. 2.2.4 and 4.4.2 | Exact Rayleigh–Sommerfeld on the same aperture field | ≤ 1.9 % rms at 5 m, 0.01 % at 160 m; Friis limit reached (Balanis B7) |
| Density definition | \|E\|²/2η on a plane normal to the beam | — | Exact Poynting vector from PO | ≤ 0.04–0.3 % |
| Sub diffraction | Milligan Table 8-4 as a gain loss | Milligan Sec. 8-13.2 (Rusch, PO) | PO power bookkeeping (Section 5) | Consistent; Table 8-4 is 0–0.45 dB conservative |
| End to end | All of the above | — | Measured Goldstone link (26 m, 2.388 GHz, 1.54 km) | Measured 11.3 % of output on the array vs model 11.2–12.0 %; peak density per W 0.00541 vs 0.00560–0.00566 (3–4 %, the feed-line loss included in the measurement) |

---

## 2. The model chain, stage by stage

### 2.1 Horn and polarisation

The horn is a smooth-wall conical horn in the **TE11** mode:

* The aperture field is E_x = A(ρ) + B(ρ) cos 2φ, E_y = B(ρ) sin 2φ (TE11 Bessel coefficients), with the flare
  phase exp(−j2πS(ρ/a)²).
* The far-field E- and H-plane patterns are obtained by aperture integration.
* **LHCP** is launched as two orthogonal TE11 modes in quadrature (IEEE convention, e^{jωt}).
* TE11 is the only one of the conical horn's low-order modes with a boresight maximum; TE01 and TM01 have an on-axis
  null.

Accuracy:

* **Balanis Table 12.2:** HPBW within 0.5–1 % and D₀ within 0.04 dB.
* **Milligan Table 7-4:** horn loss (ATL + PEL) within 0.03 dB for S = 0–0.36.

The unequal E/H beamwidths of a plain conical horn give an opposite-hand component. Vector PO puts it at **−42 to
−45 dB** at the Phase 1 rectenna for the recommended design, so CP purity is not a concern.

*Not modelled:* higher-order modes from the flare discontinuity, diffraction at the horn rim beyond the aperture
model, and the horn body's scattering. These are horn-level details for HFSS.

### 2.2 Reflector geometry

* Offset dual reflectors satisfy the Mizugutch condition (no GO cross-polarisation, no CP beam squint). The tilts
  come from Granet's closed form (2002, Eqs. 5–7).
* All 12 of Granet's design options reproduce his Table 5 to within 3.3e-4. Our ray-traced geometry matches his four
  examples to 1e-4 λ, including Ls, Lm, C_sr and the clearances.
* Two errata in Granet's Eq. 38 were found and corrected: the z sign, and the P1/P2 pairing for the Cassegrain.

### 2.3 Aperture field (GO, aperture-distribution method)

Rays are traced from the feed phase centre through the subreflector and the paraboloid to a plane just in front of
the dish (Milligan Sec. 8-1). Amplitudes conserve energy in each ray tube (Milligan Eq. 8-84).

This is one of the two standard reflector methods. Balanis Sec. 15.4.1 C: both the aperture-distribution and the
current-distribution (PO) methods are accurate for the main beam and the nearby minor lobes. That covers the whole
region that matters for power beaming.

Evidence:

* **Balanis Eqs. 15-55/15-59:** paraboloid efficiency with cosⁿ feeds within 0.0006 (absolute) for n = 2–8.
* **Balanis Example 15.3:** ε_ap, ε_s, ε_t = 0.7501 / 0.784 / 0.9567 against 0.75 / 0.784 / 0.9566.
* **Published telescopes:**
  * GBT (offset Gregorian): HPBW 1.187–1.243 λ/D against the measured 1.222 λ/D; aperture efficiency 0.689–0.731
    against 0.71.
  * ALMA (Cassegrain): 1.146–1.172 λ/D against the measured 1.13 λ/D.

### 2.4 Propagation to the rectenna

The aperture field is propagated with the radiating-near-field integral, the paraxial form of Milligan Eq. 2-21
(Sec. 2-2.1). Balanis Sec. 2.2.4 defines the Fresnel region as 0.62√(L³/λ) ≤ R < 2L²/λ, with L the transmit plus
receive size for a large receiver (Sec. 4.4.2). All Phase 1 and Phase 3 ranges are inside 2L²/λ, so they are
near-field problems; a far-field (Friis) treatment would be wrong here.

| Check | Result |
|---|---|
| Fresnel vs exact Rayleigh–Sommerfeld, Phase 1 at 5 m (inside the inner bound) | 1.9 % rms density; coverage within 2.5 points |
| Fresnel vs exact Rayleigh–Sommerfeld, 160 m | 0.01 % |
| Phase 3 (R/D ≈ 500) | The neglected quartic phase term is ≈ 4e-5 rad |
| Friis limit (Balanis B7) | On-axis density 98.7 % of Friis at 2D²/λ, 100 % at 20× |
| Power conservation in the Fresnel step | Exact (`GREGORIAN_VALIDATION.md`) |
| \|E\|²/2η vs the exact Poynting vector | 0.04 % (Phase 1 PO) |

### 2.5 Losses

| Item | Model | Check |
|---|---|---|
| Surface error | Ruze (Milligan Eq. 8-69, A from Table 8-6/8-7) | Identical to Balanis Eq. 15-68: 0.023 / 0.064 / 0.256 / 1.023 dB at 0.3 / 0.5 / 1 / 2 mm |
| Sub diffraction | Milligan Table 8-4 (Rusch's PO results) | See Section 5: consistent with PO and conservative |
| Horn ohmic, supports, feed line | Nominal (0.03 dB, 0.05 dB, 0.94 dB) | Inputs |

### 2.6 Phase 3 slant geometry and the wing-panel rectenna

The rectenna is 12 level panels (`docs/data/rectenna_area_assumptions.csv`, 25.56 m², ±17.58 m span), sampled on a uniform
grid, so coverage is area-weighted. The panels are taken in the horizontal plane; dihedral and wing bending are
deliberately not modelled.

The beam arrives at 5.3–7.4° from the vertical:

* The cells are projected into the beam-normal plane, and the incident density on the level surface is S·cos ψ
  (0.992–0.996).
* Along the beam the path differences across the 35 m span are ≤ 2.3 m out of 15–22 km, which is negligible.

### 2.7 The rectenna metric

The sizing metric is the **share of rectenna area in the efficient density band** (25–35 W/m²). It is a design
proxy, not a power figure:

* power above the band is converted at lower efficiency, not lost;
* the **incident RF power on the rectenna** is therefore reported alongside every result (Section 4).

A DC estimate needs the rectenna's efficiency-versus-density curve, which can be applied directly to the computed
density maps.

---

## 3. The error that was found, and how it is handled

**What happened.** The design tool originally refocused the dual reflectors for each range by **translating the
subreflector** and predicted the effect with GO.

**Why it fails.** GO needs the field the sub passes to the main dish to be ray-like, which needs the sub-to-main
Fresnel number N = a²/(λL) ≫ 1. The Phase 1 subs are about 6 λ (N ≈ 0.6), so the main dish lies in the sub's
diffraction far field. A small move then mostly tilts that pattern rather than refocusing the beam. Milligan
Sec. 8-13.2 (p. 413) states that GO subreflector design "assumes large reflectors in terms of wavelengths" and treats
the sub's diffraction only as a gain loss of a focused antenna.

**Evidence.** Vector PO against GO for the same moved sub:

* at 20 m, a 6 mm move changes the mean density by 10 % (GO) vs 2 % (PO);
* the gain change for a 15 mm move is −1.26 / −0.69 / −0.42 dB (GO) against −0.29 / −0.28 / −0.26 dB (PO) at
  6 / 12 / 24 λ sub size: GO converges to PO as the size grows, as it must;
* with the sub fixed, GO and PO agree (mean density ratio 1.001).

**Handling:**

* **Sizing:** dual reflectors are sized with the sub fixed (`--fixed-focus`).
* **Phase 1:** sub moves are found and scored by vector PO alone (`validation/phase1_dual_po.py`).
* **Phase 3:** the dishes are too large for direct PO, so a **scaled PO check** is used. The antenna is shrunk by s,
  the range by s² and the rectenna by s; the Fresnel problem is unchanged and the sub becomes s× smaller in
  wavelengths, so the error is an upper bound. The GO + Fresnel vs PO error is 4.5 % rms (1/8 scale, 18 λ sub) and
  3.8 % (1/6 scale, 24 λ). The trend gives < 1 % at the full 145 λ sub.

**A second limit, found in the Phase 2 scoping (5 m dish, 160 m, sub fixed).** Even with the sub fixed, GO + Fresnel
mispredicts the *shape* of the spot when the range is deep in the radiating near field and the sub is only a few tens
of wavelengths:

* the configuration is a 24 λ sub at R = 0.17 × 2D²/λ;
* gain agrees (45.27 dBic GO vs 45.06 dBic PO);
* PO gives a narrower, more peaked spot: the −3 dB width is 2.87 m against 3.14 m, and the max/min density on the
  rectenna is 2.5 against 1.9;
* in-band coverage at the same power is therefore 52 % (PO) against 75 % (GO).

In the near field the spot is close to an image of the aperture distribution, so the diffraction of a small sub that
GO leaves out shows up directly. Phase 1 (20 m ≈ 1.06 × 2D²/λ, PO throughout) is unaffected. Phase 3 (145 λ sub,
R = 0.33–0.46 × 2D²/λ) is covered by the scaled PO check above, which keeps R/(2D²/λ) the same. **Phase 2 numbers
are therefore quoted from PO.**

---

## 4. Results and their confidence

### Phase 1

1 m × 1 m rectenna, 5.79 GHz LHCP, 0.94 dB line loss, offset Gregorian, conical TE11 horn. All numbers are vector
PO with the horn's near-field mouth source.

| Case | Source | Sub setting | In band (25–35) | RF on rectenna | Mean density |
|---|---|---|---|---|---|
| **0.7 m, 20 m** (dish optimum from a 0.5–1.4 m sweep) | 200 W | +2.6 mm (fixed focus + trim) | **92.0 %** | **28.8 W** | 28.8 W/m² |
| 0.7 m reflector, **80 W, 10 m** | 79.8 W | (41, −34) mm, PO-optimised | 47.5 % | **24.7 W** | 24.7 W/m², centre > 35 W/m² |
| 0.5 m, 80 W, 10 m | 80 W | +2.6 mm | 2.8 % | 19.3 W | 19.3 W/m² (peak 25.4) |

Sensitivities for the 0.7 m design at 20 m:

* **Sub position:** ±1 mm changes coverage by −4 to +2 points, ±2 mm by −8 to +2 points (measured at the
  fixed-focus setting).
* **Pointing:** 0.14° gives 90–92 %; 0.29° gives 86–91.5 %.
* **Opposite-hand (RHCP) power:** −45 dB.

### Phase 3

Wing-panel rectenna, 55–75 kft, 2 km ground offset, 80 % coverage target, sub fixed.

| Assumptions | Design | Source power needed | RF on the panels |
|---|---|---|---|
| Site 1300 m, band 25–35 W/m² | **Offset Cassegrain 30 m** | 121.7 kW (75.8 kW at 55 kft) | 0.70–0.76 kW (0.57–1.0 % of the source) |
| Site 1400 m, band 25–40 W/m² | **Offset Gregorian 35 m** | 92.2 kW (62.1 kW at 55 kft) | 0.72–0.82 kW (0.78–1.31 %) |

Pointing sensitivity (both designs), from 80 %:

| Spot shift | Pointing error | Coverage |
|---|---|---|
| 3 m | ≈ 0.14–0.19 mrad (0.01°) | 78 % |
| 5 m | 0.23–0.32 mrad | 74–75 % |
| 8 m | — | 63–66 % |

**The tracking system must hold about 0.01°.**

The low collection efficiency at Phase 3 is physical. The Goubau parameter τ = √(A_t A_r)/(λR) is about 0.12–0.20,
which bounds the collectable fraction at 1 − e^(−τ²) = 1.4–3.8 %. The designs deliver about 35–40 % of that bound to
the panels, under a uniform-band constraint and including all losses.

---

## 5. Independent physical-optics cross-check (the reference model itself)

**Two separately written vector-PO codes on the Phase 1 0.7 m design at 20 m, sub fixed**
(`python -m validation.po_crosscheck`):

* **A:** `beamdesign/po_dual.py` (stereographic sub mesh, Huygens mouth source).
* **B:** `validation/po_subreflector.py` (polar Gauss–Legendre quadrature, its own aperture feed and kernel).

| Quantity | PO-A | PO-B | GO + Fresnel |
|---|---|---|---|
| Mean density on the rectenna, per W of horn power | 0.1847 | 0.1912 | 0.2205 (0.1925 with the Table 8-4 0.59 dB applied, as the tool does) |
| A vs B | 3.6 % rms; mean ratio 0.966 (almost entirely a uniform scale) | | |
| Power through a ±4.4 m plane at 20 m, per W of feed | 0.758 | 0.785 | 0.872 (feed power inside the sub cone: 0.899) |

The two PO codes agree to 3–4 %. The residual is the definition of "horn power":

* A integrates the mouth field as a TEM wave;
* a real TE11 mode carries a factor β/k (0.95 here) of that.

This is a ±0.15 dB uncertainty in absolute horn power, which an HFSS port settles.

**Energy bookkeeping is consistent.** PO delivers 13–16 % less power than GO, and that missing power is the
subreflector's diffraction spillover. The Table 8-4 allowance the tool charges for this design is 12.7 % (0.59 dB).

**Further PO evidence:**

* **Granet's published PO gains** (four examples, 24–100 λ): reproduced within 0.05–0.25 dB (one 0.65 dB).
* **Sidelobe angles:** within 0.1°.
* **Cross-polar levels:** within about 1 dB of the nearer of our two feed polarisations (his is not stated).
* **Convergence:** halving the sample spacings changes the gain by 0.01 dB and the density by 0.03–0.3 %.

---

## 6. Uncertainty budget for the headline numbers

| Source | Effect | Phase 1 (0.7 m, 20 m) | Phase 3 (30–35 m) |
|---|---|---|---|
| Model (PO vs PO; GO vs scaled PO) | Density scale and shape | ±3–4 % | ≤ 1 % (bound 4.5 %) |
| Horn power definition (TEM vs TE11 mode power) | Absolute density | ±0.15 dB (±3.5 %) | ±0.15 dB |
| Sub diffraction allowance | Gain | In PO directly | Table 8-4: 0.085 dB, conservative |
| Surface accuracy | Ruze | 0.064 dB at the assumed 0.5 mm | **Assumed 0.5 mm rms; 1 mm costs +0.19 dB, 2 mm +0.96 dB** |
| Atmosphere | Path loss | Negligible | Gaseous ≈ 0.03–0.05 dB (not included); **rain** a few tenths of a dB up to about 1 dB depending on rate (not included) |
| Pointing | Coverage | ±0.15° → −2 points | **±0.01° → −2 points; ±0.015° → −5 points** |
| Sub positioning | Coverage | ±1 mm → −4 to +2 points | Fixed focus (none) |
| Polarisation purity | Opposite-hand power | −45 dB | GO: none (Mizugutch); not PO-checked at full size |

Not modelled:

* aircraft attitude and roll, fuselage blockage and scattering;
* wing tilt (excluded by instruction);
* ground multipath at the Phase 1 test site (free-space results; the tool has a two-ray option);
* rectenna re-radiation;
* thermal and wind deformation;
* horn-body scattering.

---

## 7. Recommended verification before hardware

1. **HFSS full-wave of the Phase 1 antenna:** the 0.7 m dish, sub and horn (about 13.5 λ, practical with the IE
   solver), with the field on the rectenna plane at 20 m. This settles the horn-power definition, horn-body
   scattering and edge currents beyond PO.
2. **Phase 3:**
   * PO or SBR+ of the full 30–35 m design with the real horn, to confirm the scaled-PO bound;
   * a tracking-accuracy requirement of about 0.01°;
   * a rain-fade margin;
   * the dish surface tolerance specified, with its Ruze cost.
3. **Rectenna DC model:** apply the measured efficiency-versus-density curve to the density maps, rather than the
   in-band proxy.

## 8. References

* T. A. Milligan, *Modern Antenna Design*, 2nd ed., Wiley, 2005:
  * Sec. 2-2.1 (radiating near field, Eq. 2-21);
  * Secs. 2-7.5 and 2-7.6 (ray amplitudes, caustics);
  * Sec. 7-2, Tables 7-4/7-5 (conical horns);
  * Ch. 8, Sec. 8-1 (aperture theory and PO);
  * Eq. 8-84 (ray-tube power);
  * **Sec. 8-13.2, Table 8-4** (subreflector diffraction; GO assumes large reflectors);
  * Sec. 8-17 (Mizugutch);
  * Eq. 8-69 (surface error).
* C. A. Balanis, *Antenna Theory*, 3rd ed., Wiley, 2005:
  * Secs. 2.2.4 and 4.4.2 (field regions);
  * Table 12.2 (TE11 aperture);
  * Eq. 13-59 (conical horn);
  * **Sec. 15.4.1 C–E** (aperture-distribution vs current-distribution methods);
  * Eqs. 15-55, 15-59, 15-65, 15-68.
* C. Granet, *IEEE Antennas and Propagation Magazine* 44(3), 2002: offset dual-reflector closed form and PO examples.
* R. M. Dickinson, JPL TM 33-741, 1975: measured Goldstone 2.388 GHz power-beaming link.
* NRAO GBT Proposer's Guide; ALMA knowledge base: measured beams and efficiency.
* G. Goubau and F. Schwering, *IRE Trans. AP*, 1961: the τ collection bound.
* ITU-R P.676 (gaseous attenuation) and P.838 (rain): order-of-magnitude atmospheric figures, not computed here.

Scripts:

* `validation/physics_audit.py`, `po_crosscheck.py`, `phase1_dual_po.py`, `phase1_dual_checks.py`;
* `phase3_scaled_po.py`, `pointing_sensitivity.py`;
* `granet_benchmark.py`, `granet_patterns.py`;
* `goldstone_benchmark.py`, `beamwidth_benchmark.py`, `balanis_benchmarks.py`;
* the earlier report `docs/archive/PHYSICS_AUDIT.md`.
