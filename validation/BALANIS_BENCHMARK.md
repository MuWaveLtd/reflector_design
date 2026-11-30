# Benchmark of `beamdesign` against Balanis, *Antenna Theory* 3rd ed.

**Purpose.** An independent check on the theory behind `beamdesign`. Balanis's horn, aperture, reflector and
propagation results are compared with the code, which was built from Milligan, *Modern Antenna Design* 2e.

**Method.**
* Every expected value comes from a Balanis equation, table or worked example. None is copied from the code's own
  output.
* Equations whose extracted text was ambiguous (Eqs. 15-55 and 15-59) were read from the rendered page images.
* Re-run with `python validation/balanis_benchmarks.py`. Results are written to `validation/balanis_results.json`.
* The fast checks are also unit tests (`BalanisBenchmarks` in `tests/test_beamdesign.py`).

## Summary

| # | Balanis reference | What is checked in `beamdesign` | Result |
|---|---|---|---|
| B1 | Eq. 13-59: conical-horn directivity, (C/λ)² − L(s) | `horn.FeedPattern` directivity, a = 1–5λ, s = 0–0.375 | Code is 0.0–0.15 dB above Balanis for s ≤ 0.12 and a ≥ 1.5λ, rising to 0.26–0.5 dB at s = 0.375. Explained by B1b. |
| B1b | Eq. 13-59b loss figure L(s), against Milligan Table 7-4 (ATL + PEL) | Horn loss = uniform-aperture directivity − horn directivity | **Code within 0.03 dB of Milligan for S = 0–0.36.** Balanis's L(s) is a curve fit that runs up to 0.25 dB above both at large S. |
| B2 | Table 12.2: TE11 circular aperture | E- and H-plane HPBW and D₀ at a = 5λ and 10λ | HPBW within 0.5–1% of 29.2/(a/λ)° and 37.0/(a/λ)°. D₀ within 0.04 dB of 0.836(2πa/λ)². |
| B3 | Eqs. 15-55 and 15-59a–d: paraboloid efficiency with cosⁿ feeds | GO ray-tube mapping (`axisym_rays`, Eq. 8-84) and the aperture integral | Within 0.0006 (absolute) for n = 2, 4, 6, 8 and θ₀ = 30–80°. Maxima 82.9, 82.0, 81.7, 81.6% at 66°, 53.5°, 46°, 41°, matching Balanis's "82–83%". |
| B4 | Example 15.3: f/d = 0.5, G_f = 6cos²θ | ε_ap, ε_s (Eq. 15-61), ε_t (Eq. 15-62) | 0.7501 / 0.784 / 0.9567 against Balanis's 0.75 / 0.784 / 0.9566. |
| B5 | Eq. 15-68: random surface error (Ruze) | `losses.surface_loss_db` (Milligan Eq. 8-69) with A = 1 | Identical: 0.023, 0.064, 0.256 and 1.023 dB at σ = 0.3, 0.5, 1 and 2 mm. |
| B6 | Eq. 15-65: phase-error bound, D/D₀ ≥ (1 − m²/2)² | Aperture integration with a quadratic phase | The bound holds at m = π/8, π/4 and π/2. A quadratic phase loses less than the bound, which is a worst case. |
| B7 | Eqs. 4-53/4-55 (field regions) and Eq. 2-118 form (far-field density P·G/4πR²) | `nearfield.density_profile` for a uniform 1 m aperture | On-axis density reaches 98.7% of the Friis value at 2D²/λ, 99.7% at 2×, and 100% at 20×. In the radiating near field it is 81% at 0.25 × 2D²/λ. |

**Verdict.** Where Balanis and Milligan overlap, the code agrees with both: horn patterns and beamwidths, aperture and
reflector efficiency, spillover and taper split, the Ruze loss, the Fresnel near field and the Friis far field. The
only differences larger than 0.1 dB are between the two books themselves, in Balanis's horn loss fit at large S. The
code follows Milligan's tabulated values there.

## Notes on differences in definition

* **Surface error (B5).** Balanis Eq. 15-68 is the classic Ruze factor e^−(4πσ/λ)². It equals Milligan Eq. 8-69 with
  A = 1, so σ is in effect the path-length error. Milligan's Table 8-7 refines this for normal-direction tolerances
  on deep dishes (A = 0.69–0.89).
  * The code defaults to A = 1, matching Balanis.
  * Choose `surface_rms_is_normal` to apply Table 8-7, which suits a manufacturer's normal-direction tolerance.
* **Horn directivity (B1).** Balanis's L(s) gives 0.80 dB at s = 0, against the exact 0.78 dB for the TE11 aperture
  (0.836, Table 12.2). It overestimates the loss more as s grows. Milligan's Table 7-4 is a direct integration and
  agrees with the code. Balanis's "optimum horn" (s = 3/8, L ≈ 2.9 dB) corresponds to Milligan's S = 0.39,
  GF = 2.85 dB.
* **Phase centre.** Balanis gives only graphs, for sectoral horns (Fig. 13.36). He has no conical-horn data, so the
  conical phase centre is still benchmarked against Milligan Table 7-5 (existing test).
* **Equivalent parabola and virtual feed.** Balanis, Sec. 15.4.2, treats these qualitatively. He states the
  virtual-feed concept "is not convenient for an accurate quantitative analysis". That is the point behind the
  exact-trace fix to the offset Gregorian (`GREGORIAN_VALIDATION.md`).
* **Not covered by Balanis.** These rest on Milligan alone, plus the project's own numerical checks:
  * the Mizugutch dual-offset condition;
  * the ring-focus geometry;
  * the subreflector diffraction loss (Table 8-4);
  * the struts (Sec. 8-14);
  * the circular-polarisation squint (Eq. 8-48).

## F1. Fig. 15.28: optimum uncorrugated horn feed against f/d

Script: `python validation/balanis_fig15_28.py` (about 1 min). Unit tests: `tests/test_fig15_28.py`.

**What the figure shows.** Balanis Sec. 15.4.1 H, p. 927 (PDF page index 883). The caption reads "Optimum pyramidal
horn dimensions versus f/d ratio for various horn lengths". The source is Truman and Balanis, IEEE Trans. AP-22,
pp. 585–586, 1974. That paper is not in `literature/`.

* **Axes.** The y-axis is the horn width a₁ (H-plane, cosine aperture) and height b₁ (E-plane, uniform aperture), in
  wavelengths. The x-axis is the f/d of a front-fed paraboloid, from 0.25 to 1.2.
* **Curves.** There are two families: the upper one is a₁ (ρ₂ = 2, 3, 4λ, ∞) and the lower one is b₁ (ρ₁ = 2, 3,
  4λ, ∞). Each gives the horn that maximises the aperture efficiency.
* **The horn is pyramidal (TE10), not conical.** The extracted text only says "uncorrugated horns", but the figure
  is for pyramidal horns. beamdesign models a conical TE11 horn, so this chart cannot be compared one-to-one with
  the code. The benchmark therefore has three parts:
  * **C1.** The chart against an independent pyramidal model.
  * **C2.** The chart against beamdesign's conical horn, through a beamwidth equivalence.
  * **C3.** The Phase 1 horns against the max-efficiency optimum.

**Digitizing.** The curves were read from the figure image embedded in the PDF (1096 × 1143 px) by extracting
pixel centre-lines.

* **Calibration.** The axis ticks fix the scale: about 374 px per λ and about 747 px per unit f/d. Values are
  interpolated piecewise-linearly between ticks.
* **Reading uncertainty.** a₁ ±0.02λ and b₁ ±0.015λ. Where the ρ = 4λ and ∞ lines overlap, it is ±0.03λ (a₁ at
  f/d 0.70–0.90, b₁ at 0.70–1.05).

ρ = ∞ curves:

| f/d | 0.25 | 0.35 | 0.50 | 0.60 | 0.70 | 0.80 | 0.90 | 1.00 | 1.10 | 1.18 |
|---|---|---|---|---|---|---|---|---|---|---|
| a₁ (λ) | 0.967 | 1.093 | 1.337 | 1.531 | 1.733 | 1.951 | 2.182 | 2.414 | 2.636 | 2.81 |
| b₁ (λ) | 0.690 | 0.784 | 0.940 | 1.060 | 1.190 | 1.343 | 1.490 | 1.639 | 1.785 | 1.897 |

At f/d = 1.18, finite horn lengths shrink the optimum horn:

| Horn length | a₁ (λ) | b₁ (λ) |
|---|---|---|
| ∞ | 2.81 | 1.90 |
| 4λ | 2.62 | 1.81 |
| 3λ | 2.51 | 1.73 |
| 2λ | 2.31 | 1.63 |

The script holds the full set at 0.05 steps.

**C1: the chart against an independent pyramidal model.**

* **Model.** The far field is Balanis Eq. 13-46 with ρ → ∞: the H-plane factor is cos X/((π/2)² − X²), the E-plane
  factor is sin Y/Y, and both carry the Huygens factor (1 + cos θ)/2. Ludwig-3 cross-pol is zero.
* **Efficiency.** This field goes through the φ-dependent form of Eq. 15-55, with the feed power taken over the
  whole sphere. The script then searches (a₁, b₁) for the maximum.

| f/d | Chart a₁ | Model a₁ | Chart b₁ | Model b₁ | Model max ε_ap | ε_ap at chart horn |
|---|---|---|---|---|---|---|
| 0.50 | 1.337 | 1.300 | 0.940 | 0.945 | 0.743 | 0.743 |
| 0.60 | 1.531 | 1.490 | 1.060 | 1.065 | 0.776 | 0.776 |
| 0.70 | 1.733 | 1.655 | 1.190 | 1.155 | 0.793 | 0.790 |
| 0.80 | 1.951 | 1.825 | 1.343 | 1.235 | 0.794 | 0.783 |
| 0.90 | 2.182 | 2.030 | 1.490 | 1.315 | 0.786 | 0.771 |
| 1.00 | 2.414 | 2.250 | 1.639 | 1.435 | 0.775 | 0.765 |
| 1.10 | 2.636 | 2.445 | 1.785 | 1.800 | 0.771 | 0.767 |
| 1.18 | 2.810 | 2.600 | 1.897 | 1.950 | 0.777 | 0.773 |

* **f/d = 0.5–0.6.** The model matches the chart to 0.04λ in a₁ and 0.005λ in b₁, which is within about 2× the
  reading uncertainty.
* **f/d = 0.7–1.18.** The model's optimum a₁ is 0.08–0.21λ (5–8%) smaller than the chart's. Its b₁ swings between
  0.2λ smaller and 0.05λ larger.
  * The E-plane optimum is broad and has two humps, because of the −13 dB sin Y/Y sidelobe. The model's b₁ jumps
    from the lower hump to the upper one between f/d = 1.0 and 1.1.
  * The optimum is flat. The chart's horn is within 0.06–1.55 efficiency points of the model maximum.
  * The remaining bias is in one direction: the chart's horns are slightly larger and more heavily tapered. It
    points to a modelling detail in the 1974 paper that cannot be checked without the paper (for example the
    obliquity or equivalence convention, or the power normalisation).
* **f/d ≤ 0.35 (θ₀ ≥ 71°).** The model cannot reproduce the chart. Its optimum falls below 0.8λ: a sub-wavelength
  Kirchhoff aperture radiates a near-cardioid, which suits θ₀ → 90°. The aperture model is not valid there. The
  chart's 0.97λ × 0.69λ horn at f/d = 0.25 presumably reflects constraints or a model the 2-page paper does not
  restate. These points are reported and not scored.

**C2: the chart against beamdesign's conical TE11 horn (S = 0, matching ρ = ∞).**

* **Model.** beamdesign's horn patterns are `horn.principal_patterns`. The co- and cross-pol are (E ± H)/2, which are
  the φ-averages of the Ludwig-3 components, so the result holds for linear and circular polarisation alike.
* **Efficiency.** Eq. 15-55 with the complex co-pol pattern. The feed's axial position is optimised, and the total
  power includes the cross-pol. The result is therefore spillover × taper × phase × polarisation.
* **Equivalence.** The script compares the conical optimum diameter d with the chart through Tables 12.1 and 12.2.
  A conical horn of diameter d has the E-plane HPBW of a uniform b = d/1.154 and the H-plane HPBW of a cosine
  a = d/1.076.
  * The chart therefore implies the bracket d ∈ [1.154 b₁, 1.076 a₁].
  * The geometric mean of the bracket serves as the "chart-equivalent" diameter.

| f/d | Bracket from chart (λ) | Geometric mean (λ) | beamdesign d_opt (λ) | ε_ap max | ε_ap at geometric-mean d | Rim co-pol level |
|---|---|---|---|---|---|---|
| 0.50 | 1.09–1.44 | 1.25 | 1.18 | 0.714 | 0.710 | −11.1 dB |
| 0.70 | 1.37–1.86 | 1.60 | 1.51 | 0.750 | 0.743 | −10.4 dB |
| 0.80 | 1.55–2.10 | 1.80 | 1.67 | 0.745 | 0.737 | −10.2 dB |
| 1.00 | 1.89–2.60 | 2.22 | 2.10 | 0.756 | 0.752 | −10.7 dB |
| 1.18 | 2.19–3.02 | 2.57 | 2.41 | 0.757 | 0.748 | −10.3 dB |

* **Bracket.** At every f/d from 0.5 to 1.18 the conical optimum lies inside the bracket. It sits 0.06–0.17λ below
  the geometric mean, the same direction and size as the C1 bias.
* **Cost of using the chart's horn.** At the chart-equivalent diameter the conical horn's efficiency is within 0.4–0.8
  points of its own maximum.
* **Rim level.** The max-efficiency conical horn has a rim co-pol level of −10 to −11 dB, or −11 to −13 dB with
  space loss. This is the classic ≈ −11 dB edge-illumination optimum.
* **Peak efficiency.** The conical peak ε_ap, 0.71–0.76, is 2–5 points below the pyramidal model's. The gap is the
  TE11 cross-pol power, 3.5–6.6% of the total at these sizes (`FeedPattern.xol()` = 0.966–0.934). The ideal Huygens
  TE10 model has none.
* **The package's own route agrees.** Running FeedPattern through `axisym_rays` and `aperture_efficiency` and
  multiplying by the practical-phase-centre PEL reproduces the direct integral within 0.5 points, when the same
  0–90° power is used.
  * FeedPattern normalises the power over 0–90° only.
  * This omits the back-hemisphere spill of small horns: 2.3 points at d = 1.18λ, falling to 0.3 points at
    d = 2.4λ.

**C3: the Phase 1 horns.** The feed half-angle is θ₀ = 32°, so the equivalent paraboloid has f/d = 0.872. That
reading treats the feed-to-subreflector illumination of the Gregorian as its equivalent paraboloid, and ignores the
offset asymmetry.

* **Chart.** The chart's ρ = ∞ horn here is a₁ = 2.12λ by b₁ = 1.45λ. Its conical equivalent is 1.67–2.28λ, with a
  geometric mean of 1.95λ (101 mm).
* **beamdesign's max-efficiency conical horn.** It is 1.81λ (94 mm) with a rim level of −10 dB. The optimum barely
  moves with phase error: 94.1 mm at S = 0.08 and 94.9 mm at S = 0.12.

| Horn | S | Diameter | Rim co-pol level | ε_ap | Against the max-efficiency horn |
|---|---|---|---|---|---|
| Max-efficiency | 0.08 | 94 mm (1.82λ) | −10.2 dB | 0.745 | 0 |
| Phase 1, 22 dB taper | 0.08 | 127.7 mm (2.47λ) | −22 dB | 0.617 | −12.7 points (−0.82 dB) |
| Compact, 18 dB taper | 0.12 | 121 mm (2.34λ) | −18 dB | 0.659 | −8.6 points (−0.53 dB) |

* **Size against the optimum.** Both design horns are deliberately much larger than the max-efficiency horn:
  * 36% (22 dB horn) and 28% (compact horn) larger than the conical optimum at the same S;
  * 26% and 20% larger than the chart-equivalent diameter.
* **Size against the bracket.** Both lie above the bracket's upper end (2.28λ, the diameter matching the chart horn's
  H-plane), so they are heavier-tapered than any reading of Fig. 15.28.
* **This is intended.** The design search maximises the in-band rectenna coverage at 5–25 m, not the far-field gain.
  A −18 to −22 dB taper flattens the near-field footprint and cuts spillover past the subreflector rim. It gives up
  about 0.5–0.8 dB of aperture efficiency, which Fig. 15.28 does not account for.

**Verdict.**

* **Independent check (C1).** In the range where the horns are at least about 1λ (f/d 0.5–1.18), an independent
  pyramidal model reproduces Fig. 15.28 to within the flatness of the optimum. The chart's horn is within 1.6 points
  of the model maximum, and its dimensions agree to 0.04λ at f/d 0.5–0.6. A consistent 5–8% size bias (the chart's
  horns are larger) remains at larger f/d.
* **beamdesign's conical horn (C2).** Through the Tables 12.1/12.2 equivalence, its max-efficiency horn falls inside
  the chart-implied bracket at every f/d tested. The chart-equivalent horn is within 0.8 points of its optimum, and
  it lands on the expected −11 dB edge-illumination rule.
* **Out of reach.** Neither model reproduces f/d ≤ 0.35. The finite-length curves are digitized but not modelled,
  because the paper's feed-placement convention is unknown.
