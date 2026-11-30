> **Superseded by `report/PHYSICS_AUDIT_FULL.md` (the full audit with the vector-PO cross-checks and the later fixes). Kept for the record.**

# Physics audit: GO ray tracing + Fresnel integral

*October 2026. Scripts: `validation/physics_audit.py` (per-design audit) and `beamdesign/po_dual.py` (vector PO).*

## The question

The design tool predicts the power density on the rectenna in three steps:

1. It traces rays (geometric optics, GO) from the horn through the reflectors to a plane in front of the dish (the "aperture field").
2. It propagates that field to the rectenna with the Fresnel (radiating-near-field) integral.
3. It applies the loss budget, including Milligan's Table 8-4 subreflector diffraction loss, as a single scale factor.

Is this what the textbooks do, and is it accurate enough for the 25–35 W/m² in-band metric?

## Verdict

| Part of the model | Textbook status | Measured accuracy | Verdict |
|---|---|---|---|
| Fresnel propagation of an aperture field (Milligan Eq. 2-21) | Standard (Milligan Sec. 2-2.1; Balanis Sec. 4.4.2; the microwave-power-transmission literature: Goubau–Schwering, Kay, Hansen) | Against the exact Rayleigh–Sommerfeld integral: 0.01–1.9 % rms in density, ≤ 2.5 coverage points (the largest at 5 m, inside Balanis's 0.62√(L³/λ) bound) | **Sound** |
| Aperture-field method for a single offset reflector, including a defocused (slid) horn | Standard: Balanis Sec. 15.4.1 "aperture distribution method"; Milligan Ch. 8 ("aperture theory and physical optics remain the main techniques") | Against vector PO on the Phase 1 0.8 m dish, horn slides up to 179 mm (3.5 λ): density within 2–10 % rms, coverage within 0.5–3.5 points | **Sound** |
| GO through a small subreflector, nominal focus | Textbook practice: GO sizes the sub, and diffraction is a lumped loss (Milligan Sec. 8-13.2, Table 8-4) | Against PO, sub at nominal: density within 0–5 %; Table 8-4 is conservative for concave subs | **Sound** |
| GO through a small subreflector **that is moved to shape the near-field spot** | **Not in the textbooks.** Milligan bases sub design on GO "which assumes large reflectors in terms of wavelengths" (Sec. 8-13.2) and treats diffraction only as a gain loss of a focused antenna | Against PO: GO overstates the effect of the sub moves 1.5–4× for 6–24 λ subs. Coverage at the tool's settings: Phase 1 Gregorian 98 % (GO) vs 6–22 % (PO); Phase 2 Gregorian 90 % vs 26 % | **Not valid for these sizes** |

So the method is the textbook method and is accurate where the textbooks use it. Two of the tool's results go beyond that range, and those results are wrong: the dual-reflector designs that shape the near-field spot by moving a 6–24 λ subreflector.

## Method of the audit

Three models are compared on the same rectenna cells, at a saved design's own operating rows (range, sub move or horn slide, horn power):

| Model | Aperture field | Propagation to the rectenna |
|---|---|---|
| A, the tool | GO ray tubes (exact trace through the moved sub and the dish) | Fresnel (paraxial Milligan 2-21) |
| B | the same GO aperture field | exact scalar Rayleigh–Sommerfeld (no Fresnel approximation) |
| C, the reference | none: vector PO currents on the sub from the horn's E/H patterns, their exact field on the main dish, PO currents there | exact free-space radiation of the dish currents to each cell (Poynting vector) |

Notes on the comparison:

* **A reproduces the tool exactly.** Its coverage matches the saved operating table at every range.
* **B against A** isolates the Fresnel approximation.
* **C against A** isolates GO (and the lumped diffraction factor). C is scored with the loss budget minus its Table 8-4 item, because PO already contains the sub's diffraction.
* **PO convergence:** halving both sample spacings changes the gain by 0.01 dB.
* **PO accuracy:** it reproduces Granet's (2002) PO gains to 0.05–0.25 dB (see `validation/GRANET_COMPARISON.md`).
* **Density measure:** |E|²/2η and the Poynting vector differ by < 0.3 % at every range, so the "local plane wave" density is not an issue.

## Results

### Phase 1, 0.8 m offset Gregorian, dual-mode horn (sub ≈ 6 λ)

| Range | Sub move (mm) | Tool / A | B (exact RS) | C (PO) | PO / GO mean density | PO / GO peak density |
|---|---|---|---|---|---|---|
| 5 m | 92, −55 | 98.0 % | 95.5 % | 7.5 % | 2.20 | 8.4 |
| 10 m | 40, −41 | 95.5 % (A 94.5 %) | 94.5 % | 7.5 % | 2.40 | 3.5 |
| 15 m | 23, −22 | 98.0 % | 97.5 % | 3.5 % | 1.76 | 1.96 |
| 20 m | 6, −6 | 99.5 % | 98.5 % | 18.5 % | 1.26 | 1.29 |
| 25 m | −10, 10 | 77.5 % | 77.0 % | 91.5 % | 1.05 | 1.06 |

* **Fresnel step (B − A):** small everywhere.
* **GO step (C − A):** large wherever the sub is moved by more than about 0.1 λ.
* **Sub-move sweep at 20 m:** at zero move PO and GO agree (mean density ratio 1.001). For a +6 / +15 / +30 mm move along the move axis, GO lowers the mean density by 10 / 25 / 47 % but PO only by 2 / 7 / 18 %.
* **Far field:** GO even predicts a gain increase for −15 mm (+0.26 dB), which PO does not (+0.04 dB).

**Is PO right, or is the PO code wrong? Frequency scaling settles it.** The same geometry, with the same horn pattern and the same moves in millimetres, was scaled to 2× and 4× in wavelengths:

| Size (sub) | GO gain change, −15 / +15 / +30 mm | PO gain change |
|---|---|---|
| ×1 (6 λ) | +0.26 / −1.26 / −2.88 dB | +0.04 / −0.29 / −0.80 dB |
| ×2 (12 λ) | +0.10 / −0.69 / −1.64 dB | +0.01 / −0.28 / −0.81 dB |
| ×4 (24 λ) | −0.02 / −0.42 / −1.14 dB | −0.04 / −0.26 / −0.79 dB |

PO is stable across the sizes, and GO converges towards it as the reflectors grow, as GO must (it is the large-size limit). The physical cause is that the sub is small compared with its Fresnel zone at the main dish:

* the Fresnel number a²/(λ L) of the sub-to-main path is about 0.75 for Phase 1;
* that means the field on the main dish is the sub's diffraction pattern, not its ray image;
* a translated small sub therefore changes the main-dish illumination far less than ray tracing says.

**Re-optimising the sub moves with PO itself** (a 0.5 λ grid over −1…6 λ along the move axis and ±2 λ across it, with the power tuned per setting) gives:

| Range | Best PO coverage | Tool's claim |
|---|---|---|
| 5 m | 22 % | 98 % |
| 15 m | 91 % (move 1.5 λ along, 0.5 λ across) | 98 % |
| 25 m | 88 % (no move) | 77.5 % |

The dual reflector's real limit is short range: below about 10 m a 6 λ sub cannot spread the spot enough. That is the diffraction-limited behaviour GO misses.

### Phase 2, 5 m offset Gregorian at 160 m (sub ≈ 24 λ)

| Sub move | Tool / A | B | C (PO) | PO / GO mean | PO / GO peak |
|---|---|---|---|---|---|
| 36, −32 mm (0.93 λ) | 89.6 % | 89.6 % | 26.2 % | 1.18 | 1.35 |

The Fresnel step is exact here (0.01 %). GO overstates the defocus, as in the scaling test, by about 1.6× at 24 λ. The band is only ±17 % wide, so an 18 % density error removes most of the coverage. A PO-tuned setting and power would recover much of it, but the saved operating point is not valid.

### Phase 1, 0.8 m offset single reflector

| Range | Horn slide | Tool / A | B | C (PO) | PO / GO mean |
|---|---|---|---|---|---|
| 5 m | 179 mm | 66.0 % | 65.5 % | 64.0 % | 0.94 |
| 10 m | 179 mm | 100 % | 99.5 % | 99.2 % | 0.94 |
| 15 m | 127 mm | 84.0 % | 83.5 % | 83.0 % | 0.99 |
| 20 m | 81 mm | 95.0 % | 94.5 % | 92.8 % | 0.98 |
| 25 m | −28 mm | 98.0 % | 97.5 % | 96.2 % | 0.98 |

The single reflector is validated. Even with a 3.5 λ horn slide the tool is within 0.5–3.5 points of PO. Here GO only has to carry a point source onto a 15 λ dish, which is its textbook use (Balanis Sec. 15.4.1, Milligan Sec. 8-1).

## What the textbooks do and do not support

* **Fresnel / radiating near field.**
  * Milligan Sec. 2-2.1 (p. 55–56) derives exactly the tool's radiating-near-field integral, Eq. 2-21.
  * Balanis Sec. 4.4.2 defines the Fresnel region as 0.62√(L³/λ) ≤ R < 2L²/λ. For a large receiver, L is the transmit plus receive dimension.
  * Every Phase 1–3 range is inside 2L²/λ. Phase 1 at 5–7.5 m is inside the inner bound, where the measured Fresnel error is largest (2.5 points), but still small.
* **Aperture-field (aperture distribution) method.**
  * Balanis Sec. 15.4.1 C (p. 900–901) presents it alongside the PO "current distribution method" and states that both are accurate for the main beam and the nearby minor lobes.
  * Milligan Ch. 8 (p. 380–381) uses aperture theory on the projected aperture with the plane placed just in front of the dish, as the tool does.
* **Subreflector diffraction.**
  * Milligan Sec. 8-13.2 (p. 413): GO sub design assumes large reflectors. The finite sub's diffraction (main-dish spillover, cross-pol, phase error, taper) is lumped into one loss (Table 8-4).
  * This is a far-field gain correction for a focused antenna. It does not say how the near-field spot changes when the sub is moved, and it cannot make a GO spot-shaping model valid.
  * Rusch and Potter (Milligan's ref. 3) compute it with PO on the subreflector, which is what `po_dual` now does.
* **Caustics.** Both books note that GO amplitudes fail at caustics (Milligan Secs. 2-7.5 and 2-7.6; Balanis Sec. 12.10). The tool's ray-tube amplitudes stay finite where the map folds, but that does not make GO valid for a moved 6 λ sub. The problem here is diffraction, not caustic arithmetic.
* **Power-beaming literature.** Aperture field + Fresnel propagation is the standard way to compute microwave-power-transmission beams (Goubau and Schwering's τ, which the tool already uses as a sizing bound, comes from it). That literature assumes a correct aperture field, which is the step that fails here.

## Approximations common to all models (not audited away)

* **Feed in the far field.** GO uses the horn's far-field pattern at the sub (and at the dish for the single offset reflector). The Phase 1 sub (about 0.25–0.5 m from the horn) and the single dish are inside the horn's 2D²/λ distance. `validation/PO_SUBREFLECTOR.md` showed the horn near field changes the sub diffraction loss noticeably.
  * The package PO can use the horn's mouth currents for duals (`near_field(source="aperture")`) and, since 17 Oct 2026, for the single reflector (`single_near_field(source="aperture")`).
  * PyPO with the same mouth currents agrees to 0.1–1.7 % rms (`validation/pypo_phase1.py`). For the Phase 1 single dish the far-field feed overstates coverage by up to 20 points at 10–15 m.
  * The mouth-field model itself (TE11 + TM11 with flare phase) is still not checked full-wave; an HFSS check of the Phase 1 feed region is still needed.
* **No edge (fringe) currents, no direct feed spillover onto the dish, no multiple interactions.** These are standard PO assumptions (Balanis Sec. 15.4.1). They are small for these offset geometries.
* **Ground reflection.** The image method with plane-wave Fresnel coefficients (Milligan Sec. 1-18) is applied to a near-field beam. It is a reasonable first-order model, not audited here.
* **Not audited with PO:**
  * the axisymmetric Cassegrains and the ring focus (they also focus by sub moves, so the same concern applies to their Phase 1 results with 6 λ subs);
  * the fan-beam (a single reflector, like the validated offset);
  * any Phase 3 design (too large for PO; subs over 100 λ, so the GO error should be small, as the scaling trend suggests).

## Consequences for the designs

| Design | Status after the audit |
|---|---|
| Phase 1 offset single, 0.8 m (90.4 % conical, 92.0 % dual-mode) | **Optimistic at 12.5–17.5 m** (PyPO, 17 Oct 2026). The PO above used the horn's far-field pattern. With the horn's mouth currents (PyPO and the package PO agree to 0.1–1.7 % rms), mean coverage is 84.9 % (conical) and 80.4 % (dual-mode). At 10–15 m the dual-mode horn reaches 67–79 %, not 88–100 %. The horn slides are up to 174 mm, so the dish is in the horn's near field. The slides were not re-optimised with the near-field feed |
| Phase 1 offset Gregorian, 0.8 m, conical or dual-mode horn (91.4 %, 95.1 %) | **Not valid.** The sub-move focusing does not shape the spot as predicted; PO coverage at the tool's settings is only 3.5–18.5 % at 5–20 m. PO-optimised moves recover mid and long range (91 % at 15 m, 88 % at 25 m) but reach only 22 % at 5 m |
| Phase 1 Cassegrains, ring focus (sub ≈ 6 λ) | Same mechanism: **suspect** |
| Phase 2 offset Gregorian, 5 m (1.31 kW) | Operating point **not valid** (PO 26 %); a PO-tuned power and setting is needed |
| Phase 2 fan-beam, offset single | Single reflectors: method **valid** |
| Phase 3 designs | Large subs and reflectors: GO error expected small, **not directly verified** |

## Recommendations

1. **Phase 1:** use the offset single reflector. With the horn's near field included (PyPO), its mean coverage is 84.9 % (conical horn) or 80.4 % (dual-mode), at slides chosen with the far-field feed. Re-optimise the slides with `single_near_field(source="aperture")`. Alternatively, use a dual reflector that focuses by moving the horn or the whole feed system rather than a 6 λ sub, and verify it with PO.
2. **Dual reflectors with subs < ~30 λ:**
   * score the focus settings with `po_dual.near_field` in the final design (Phase 1 sizes cost about 1.5 s per setting);
   * or at least run `validation/physics_audit.py` on the final design before trusting the coverage;
   * flag GO-only results as unverified.
3. **Keep the Fresnel propagation.** It is accurate, and the exact Rayleigh–Sommerfeld check is cheap enough to add at the shortest range.
4. **Verify the Phase 1 feed–sub region full-wave in HFSS**, because both models use the horn's far-field pattern inside its near field.
