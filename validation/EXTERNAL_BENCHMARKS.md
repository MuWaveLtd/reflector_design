# External benchmarks: published data used to check `beamdesign`

What each benchmark checks, the source, and the result. Every expected value comes from the source, not from the
code's own output.

## 1. Measured power-beaming link: JPL Goldstone, 1975 (the closest real system to this project)

**Source:** R. M. Dickinson, *Evaluation of a microwave high-power reception-conversion array for wireless power
transmission*, JPL TM 33-741 (NASA CR-145625), Sept. 1975, <https://ntrs.nasa.gov/citations/19760004119>. The values
were read from the scanned report's text (Sec. VIII) and Figs. 12–13.

**The link:**
* 26 m (85 ft) parabolic reflector (DSS-13, Venus site), 2.388 GHz, klystron up to 450 kW.
* Range 1.54 km to a collimation tower. This is 0.14 × 2D²/λ, so the radiating near field, the same regime as this
  project's designs.
* Rectenna 3.4 m × 7.2 m (24 m²), linear polarisation.
* Up to 30.4 kW DC at up to 170 mW/cm² peak incident flux.

**The model:** the package's raised-Cassegrain model (`cassegrain.make_raised`) at D = 26 m and 2.388 GHz, focused at
infinity (nominal pointing). DSS-13's feed taper and f/D are not published, so the model was run for tapers of
8–18 dB and f/D of 0.35 and 0.42. Run it with `python validation/goldstone_benchmark.py`; it is also a unit test
(`GoldstoneMeasured`).

| Quantity (independent of the unknown transmitter power) | Measured | Model, taper 8–18 dB, f/D 0.35–0.42 |
|---|---|---|
| Share of transmitter output incident on the 3.4 × 7.2 m array | **11.3%** (Sec. VIII) | **11.2–12.0%** of the power into the feed |
| RF on the array ÷ peak density | **≈ 20.9 m²** (Fig. 13: 27.5 kW DC at 82% η_cc, 160 mW/cm²) | **20.7–21.5 m²** |
| −1 dB beam half-width at the array | **≈ 2.4 m (H), 3.15 m (V)** (Fig. 12, scaled from the drawn array) | **2.6–3.0 m** |
| −3 dB beam half-width | **≈ 4.4 m (H)** | 4.6–5.3 m |
| Peak density per watt | **0.00541 m⁻²** per W of klystron output | **0.00560–0.00566 m⁻²** per W into the feed (3–4% higher, about the klystron-to-feed waveguide loss the measurement includes) |

**Verdict.** Every measured quantity falls inside, or within reading accuracy of, the model's band, on a real
near-field power-beaming link.
* **What this checks:** the GO aperture field, the dual-reflector ray trace and power mapping, and the Fresnel
  near-field propagation, end to end, at the scale of the large-dish designs.
* **What it doesn't check:** the measured beam is slightly elliptical (larger vertically). That is consistent with a
  linearly polarised feed (unequal E/H planes) and ground reflection at the tower, which the circularly symmetric
  CP model does not include.

## 2. Far-field beams vs published radio telescopes (GBT offset Gregorian, ALMA Cassegrain)

**Sources:**
* GBT Proposer's Guide, Table 1 and Sec. 4.1.1, <https://www.gb.nrao.edu/scienceDocs/GBTpg.pdf>:
  * the GBT is a 100 m unblocked offset Gregorian;
  * measured FWHM ≈ 12.60′/f_GHz with Gregorian feeds of 14 ± 2 dB edge taper, i.e. **1.222 λ/D**;
  * long-wavelength aperture efficiency **0.71**;
  * resolution law FWHM = (1.02 + 0.0135 T_e) λ/D, which is Goldsmith's Gaussian-illumination law from
    *Quasioptical Systems*.
* ALMA knowledge base,
  <https://help.almascience.org/kb/articles/what-primary-beam-does-casa-use-for-alma-12-m-antennas-and-what-is-the-actual-alma-12-m-antenn>:
  * the 12 m Cassegrain has f/D 0.4 and a 0.75 m blockage;
  * the measured primary beam is **≈ 1.13 λ/D**;
  * ALMA says this matches a −10 dB (not the −12 dB design) taper.

**The method:** each model's own GO aperture field (the field the near-field code propagates) is transformed to
the far field and its HPBW measured.
* Setup: D = 3 m at 5.79 GHz (58 λ); the beam in λ/D depends on the illumination, not on scale, under GO.
* T_e is the total rim illumination: the feed taper plus spherical spreading.
* Run it with `python validation/beamwidth_benchmark.py`; it is also a unit test (`PublishedBeamwidth`).

| Model (feed taper 8–20 dB) | HPBW ÷ Goldsmith law |
|---|---|
| Offset Gregorian (exact trace, Mizuguchi) | 0.996–1.005 |
| Offset paraboloid (both planes) | 0.998–1.010 |
| Cassegrain, no blockage | 0.996–1.005 |
| Cassegrain with its own 11–14% blockage | 0.979–0.986 (blockage narrows the main lobe, as expected) |

**Against the measured telescopes:**

| Reference | Measured | Model |
|---|---|---|
| GBT HPBW, T_e 14 ± 2 dB | 1.222 λ/D | 1.187–1.243 λ/D (offset Gregorian, T_e 12.7–16.7 dB) |
| GBT aperture efficiency, long wavelength | 0.71 | 0.689–0.731 GO (spillover × taper × feed cross-pol and phase) at feed taper 14 ± 2 dB |
| ALMA HPBW, 0.0625 D blockage | 1.13 λ/D | 1.146 (T_e 10 dB) to 1.172 (T_e 12 dB) |

**Notes on the comparison:**
* The GBT efficiency agreement is partly fortuitous: the real telescope also has ohmic, diffraction and surface
  losses of a few percent, which put the like-for-like model a few percent below 0.71. That is still within the
  ±2 dB taper uncertainty.
* For ALMA, the model is 1.4–3.7% wide. ALMA's own taper-to-width conversion (1.13 at 10 dB with blockage) is 2–3%
  narrower than Goldsmith's published law, so most of that gap comes from the reference.

**Verdict:** the aperture illumination produced by every reflector model, including the offset Gregorian's exact
two-reflector trace, gives the published beamwidth-vs-taper law to within 1%. It also gives a real 100 m offset
Gregorian's measured beamwidth and efficiency within their stated taper tolerance.

## 3. Regulatory near-field estimate: FCC OET Bulletin 65

**Source:** FCC OET Bulletin 65, Sec. 2 (aperture antennas),
<https://transition.fcc.gov/Bureaus/Engineering_Technology/Documents/bulletins/oet65/oet65.pdf>. Near-field maximum
S_nf = 16ηP/(πD²) out to D²/(4λ). In the transition region S ≈ S_nf · R_nf / R.

* **At Goldstone:** R_nf = 1.35 km and R_ff = 3.23 km, so 1.54 km is in the transition region. OET-65 gives
  0.0040–0.0046 m⁻² per W (η 0.6–0.7).
* **Compared with measurement:** that is 15–27% below both the measurement (0.0054) and the model (0.0056).
  OET-65 is a simplified exposure-screening approximation, not a design method. The model agrees with the
  measurement, not with the screening formula.
* **On-axis peak:** for a uniform aperture, the model's on-axis near-field peak equals 16P/(πD²) exactly. That is the
  analytic 4·P/A oscillation, already a unit test (`NearField.test_uniform_aperture_on_axis`).

## 4. Textbooks (see also `BALANIS_BENCHMARK.md`, `GREGORIAN_VALIDATION.md`)

* **Milligan Table 7-4 (horn loss):** within 0.03 dB.
* **Balanis Table 12.2 (TE11 aperture):** beamwidths within 1%, directivity within 0.04 dB.
* **Balanis Eqs. 15-55/15-59 and Example 15.3 (reflector efficiency, spillover/taper split):** within 0.0006.
* **Balanis Eq. 15-68 (Ruze surface loss):** identical.
* **Milligan Table 8-10 (ring focus):** within 0.004 dB (spillover) and 0.03 dB (taper loss).
* **Milligan Mizugutch condition (Eqs. 8-85/8-86):** satisfied exactly.
* **Independent tracers:**
  * offset Gregorian with a moved subreflector: within 0.7%;
  * exact Rayleigh–Sommerfeld vs the Fresnel model: within 2.2% at 5 m and 0.07% for the tilted slant rectenna.

## 5. DSN 34 m beam-waveguide antennas (Imbriale, *Large Antennas of the DSN*, JPL 2002, Ch. 7–8)

`validation/nasa34m_benchmark.py` (test `NASA34m`). Values read from the figures (±0.3 dB, ±0.003 efficiency).

* **Tier 1: JPL 29-dBi horn** (48.3 cm, 6.25417°, 8.45 GHz), modelled as an ideal corrugated HE11 aperture, with an
  exact radiation integral on the paper's spheres:
  * Efficiency (spillover × phase), with the sphere centred on the paper's phase centre: 0.966 vs 0.965 at 10.4°
    (6.6 m) and 0.9655 vs 0.964 at 8.7° (10.8 m). Peak 0.969 at 9.7° vs 0.967 at 9.8°, and 0.978 vs 0.978.
  * Edge taper: −19.2 vs −18.7 dB at 8.7° (10.8 m) and −24.5 vs −23.6 dB at 10.4° (6.6 m). The 4.5–5.5° horn
    family of Fig. 7-8 is within 0.3–1.3 dB.
  * Directivity: 29.8 / 22.3 dBi vs the nominal 29 / 22 dBi.
  * Phase relative to boresight at 10.8 m: −4.2 / −1.3 / −27.8° at 4 / 6 / 11°, vs about −3.5 / −1.5 / −26°.
  * Caveat: JPL's curves only reproduce about its quoted phase centre (126.5 / 138.9 cm). Our own phase-centre
    optimum (119–120 cm) gives higher efficiencies.
* **Tier 2: the 34 m antenna with the horn at F1** (geometry from Fig. 8-2; F = 11.476 m derived; shaped profiles
  not published):
  * Ideal dual-shaped bound: 69.29 dBi vs JPL's shaped design at 69.21 dBi (spillover only).
  * Classical Cassegrain: 67.78 dBi.
  * Measured: 68.33 / 68.34 dBi, which lies between the two bounds (it includes about 0.7 dB of other losses).
  * Pattern: first null 0.072° vs 0.075°, first sidelobe at 0.0975° vs 0.1°. The sidelobe level is −16.9 dB
    (uniform aperture) vs about −20.5 dB read from Fig. 7-19, because the real shaped illumination has some edge taper.

## Not available online

* **Offset Gregorian / Cassegrain geometry examples** (Granet, IEEE AP Magazine 44(3), 2002) are behind a paywall.
  The MATLAB `cassegrainOffset` documentation gives only default dimensions, with no results to compare.
  * The Gregorian geometry is instead verified by independent ray tracing: the feed cone maps to exact circles about
    the aperture centre, and Eq. 8-86 is reproduced to 10⁻⁶.
* **NRL SCOPE-M** (2021, 1.6 kW over 1 km at 10 GHz): the transmitter and beam data are not published.

## What still needs a full-wave or measured check (outside GO + Fresnel)

1. **Subreflector diffraction** (6–100λ subs): Table 8-4 is an upper bound for concave subs. Use HFSS IE/MoM.
2. **Cross-polarisation and CP axial ratio** after the reflectors, and at oblique incidence on the rectenna.
3. **Rectenna element pattern** at large incidence angles: the slant model uses projected area only.
4. **Short-range offset Gregorian settings near a caustic** (the 5 m row): verify in HFSS first.
