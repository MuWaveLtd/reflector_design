# Physical-optics check of the subreflector diffraction loss

**Question.** `beamdesign` traces geometric-optics (GO) rays through the subreflector and main dish. It does not
compute the subreflector's diffraction. Instead it adds a "sub diffraction" loss from Milligan, *Modern Antenna
Design* 2e, Table 8-4 (`losses.diffraction_loss`). That table is for a convex (Cassegrain) sub, and its feed taper
is clamped to 10–15 dB. For the concave Gregorian ellipsoid the code flags the value as an upper bound.

This study computes the subreflector loss directly by vector physical optics (PO) and asks:

* Is Table 8-4 a reasonable estimate, or an upper bound, for these designs?
* How large is the real diffraction loss?

**Answer (short).**

* For every design checked, PO gives **less** gain loss than the Table 8-4 value the code adds:
  * Phase 1 offset Gregorian (0.9 m, 6 λ sub): 0.14 dB (22 dB horn) and 0.33 dB (18 dB horn), against 0.59 dB.
  * Raised Cassegrain: 0.48 dB at 2 m (5.3 λ sub) and 0.40 dB at 5 m (8.3 λ sub), against 0.73 and 0.54 dB.
* Table 8-4 is therefore conservative. It is conservative by 0.27–0.45 dB for the Gregorian and by 0.13–0.25 dB for
  the Cassegrain.
* There is a second effect the code does not model. The subreflector sits in the horn's *radiating near field*
  (0.4–1.4 × 2D²/λ). Modelling the horn by its aperture field adds 0.13–0.24 dB on top of the pure diffraction loss.
  * For the Gregorian designs, diffraction plus horn near field (0.27 and 0.49 dB) stays under Table 8-4.
  * For the Cassegrain designs it reaches Table 8-4 (0.71 against 0.73 dB, and 0.53 against 0.54 dB).
* So Table 8-4 is a fair *total* allowance for the Cassegrain, and it is a true upper bound for the offset Gregorian.

Re-run with `python validation/po_subreflector.py` (about 25 min; `--cases` alone takes about 3 min). The fast unit
tests are in `tests/test_po_subreflector.py` (4 tests, about 10 s).

## Method

This is the induced-current (PO) method: Milligan Sec. 2-4 and Sec. 8-13.2 (Rusch's vector-diffraction PO, from
which Table 8-4's numbers derive), and Balanis *Antenna Theory* 3e Sec. 15.4.1 B/E. Time convention is e^{jωt}.

1. **Feed field on the sub.** A circularly polarised BOR1 point source is built from the horn's complex E- and
   H-plane patterns (`horn.FeedPattern`):
   * E = √(2η) e^{jsφ}[E_E(θ) θ̂ + j s E_H(θ) φ̂]/√2 · e^{−jkr}/r and H = r̂×E/η.
   * It is normalised to 1 W in θ ≤ 90°, as `FeedPattern.total` is.
   * Co-polar is (E+H)/2, as in `horn.py`.

   Three variants test the far-field and phase-centre assumption (see "Feed models" below).
2. **PO current.** J = 2 n̂ × H_inc on the sub, with n̂ facing the feed.
   * The sub is the exact surface. For the offset Gregorian it is the ellipsoid inside the rim cone that the main
     rim subtends at F (`OffsetGregorian.rim`). For the Cassegrain it is the hyperboloid out to `Ds_phys`.
   * Quadrature is polar Gauss–Legendre in ρ, so the rim falls exactly on ρ = 1, with ≤ λ/12 spacing (λ/10 for the
     5 m Cassegrain).
3. **Radiation to the main dish.** J is radiated with the full free-space dyadic Green's function. All 1/R, 1/R² and
   1/R³ terms are kept, because the main dish lies in the sub's near field:
   * E = −jkη/4π ∫ G[J a₁ − R̂(R̂·J) a₂] dS
   * H = 1/4π ∫ (jk + 1/R) G (J × R̂) dS
   * a₁ = 1 − j/kR − 1/(kR)², a₂ = 1 − 3j/kR − 3/(kR)², G = e^{−jkR}/R.
4. **Power delivered to the main dish (PO fraction).** This is the flux of the scattered Poynting vector
   ½Re(E×H*) into the paraboloid surface over its projected aperture, per watt radiated by the feed. Main-dish
   mesh spacing is λ/2.5.
5. **Gain consequence.** PO current 2N×H_s is placed on the main dish and integrated to the boresight co-polar CP
   far field, which gives the aperture efficiency η_PO. Table 8-4 is a *gain* loss. Milligan p. 413 lumps
   "main-reflector spillover, cross-polarized subreflector reflections, phase error losses, and additional
   amplitude taper losses" into it. So the like-for-like comparison with Table 8-4 is

   **PO−GO gain loss = 10 log(η_GO/η_PO)**

   where η_GO is the code's own GO aperture efficiency (`OffsetGregorian.aperture_integral`, or `axisym_rays` with
   `aperture_efficiency` for the Cassegrain).

   **PO−GO power loss = 10 log(GO cone fraction / PO fraction)** is the spillover part alone.

   The run also splits the gain loss into a **phase** part, η_PO with the aperture phase removed point by point
   compared with η_PO, and an **amplitude** part (the rest).

**GO fraction** is the feed power (co + cross) inside the sub-rim cone θ₀ about the feed axis. That is the code's GO
intercept (`cone_fraction`). The PO incident flux on the meshed sub reproduces it to 4×10⁻⁵, which checks the sub
mesh and feed normalisation.

**Table 8-4** is called exactly as the geometry modules call it:
* `diffraction_loss(info["Ds"], 1/(4 tan(θ₀/2)), taper, "Gregorian (ellipsoid)")` in `offset_gregorian.evaluate`
* `diffraction_loss(geo.Ds_phys, 1/(4 tan(θ₀/2)), taper, "cassegrain")` in `cassegrain._losses`

### Feed models

| Model | Source | What it tests |
|---|---|---|
| **ff0** | Far-field pattern at the practical phase centre, co-pol phase removed | Exactly the source the GO code assumes. **ff0 − GO isolates the subreflector diffraction** and is the number to compare with Table 8-4. |
| ff | Same, with the horn's residual pattern phase kept (re-referenced to the phase centre) | Adds the feed phase-error loss. |
| mouth | Pattern as computed (phase referred to the mouth), placed at the mouth | Same far field as ff. The ff/mouth spread shows how sensitive a far-field point source is to its origin when the sub is this close. |
| **nf** | `horn.py`'s TE11 aperture field with the flare's quadratic phase e^{−j2πS(ρ/a)²} (Milligan Eq. 7-16), as Huygens currents J = −E_t/η, M = E_t×ẑ′, radiated with the exact kernel | No far-field or phase-centre assumption. This is the most physical model of the horn at 0.4–1.4 × 2D²/λ. Its far field matches `FeedPattern` to 0.009 dB (V5). |

## Validation of the PO code

| # | Check | Result |
|---|---|---|
| V1 | Kernel against the closed-form Hertzian electric and magnetic dipole fields, all near-field terms (Balanis Eqs. 4-8, 4-10a–c), 0.05–20 λ. Power through an r = λ/4 sphere against ηπ/3 (Il/λ)² | Max relative error 3×10⁻¹⁴ for E, H and the magnetic dipole. Power ratio 1.000000. |
| V2 | **Energy conservation, flat plate.** Horn above a disk. The PO sheet reflects the incident power, so the scattered flux through any hemisphere above it must equal the incident flux, up to edge diffraction | Incident flux = GO cone power (0.9396) for all sizes. Reflected/incident is 1.0048, 1.0031 and 1.0017 for 6, 12 and 24 λ disks (0.021, 0.013 and 0.007 dB → 0 roughly as 1/size). Near hemisphere (R = 6.8 λ) and far hemisphere (3000 λ) fluxes agree to 4 digits (0.9441 and 0.9441), so energy is conserved through the near field. |
| V3 | **Mesh convergence**, Phase 1 offset Gregorian. Sub at λ/8, λ/12 and λ/16; main at λ/2, λ/2.5 and λ/4 | P_sub 0.939576 (GO cone 0.93954). P_main 0.895585, 0.895585 and 0.895584. η_PO 0.599680 at every mesh. Converged to 10⁻⁶ at λ/8 and λ/2: Gauss–Legendre with the rim on a node. |
| V5 | nf horn model far field against `horn.FeedPattern` | Max difference 0.009 dB above −30 dB, θ = 0–90°. Forward-hemisphere power 0.995 (0.985 for the 38°/10 dB horn). |
| V6 | **Main-dish half alone.** Feed at the focus of a 39 λ, f/D 0.35 paraboloid. PO on the main must give the GO aperture-integration efficiency (Milligan Sec. 8-2, Balanis Sec. 15.4.1) | η_PO 0.64863, η_GO 0.64864 (0.0000 dB). |
| V7 | **Table 8-4's own parameters.** On-axis Cassegrain, f_eff/D = 1.0, 10 λ sub, D = 58 λ, CP feed with 10 and 15 dB taper at θ₀ | PO−GO gain 0.37 dB (10 dB) and 0.23 dB (15 dB), against the book's 0.58 and 0.45 dB. PO−GO power 0.13 and 0.07 dB. **PO is 0.2 dB below the table at its own design point.** The ordering with taper agrees. |
| V4 | **GO limit.** The same physical Phase 1 offset Gregorian at f × s (s = 1–4, sub 6–24 λ) with the same angular horn pattern | **Power:** PO−GO 0.208, 0.085, 0.055 and 0.043 dB, converging to GO roughly as 1/s. **Gain:** 0.142, 0.145, 0.136 and 0.129 dB (Table 8-4: 0.59, 0.35, 0.26, 0.22 dB). The gain loss splits into phase 0.30, 0.12, 0.06 and 0.04 dB (falling about as 1/s) and amplitude −0.16, +0.02, +0.07 and +0.09 dB. |
| V4b | PO/GO aperture-field magnitude across the aperture, azimuthal mean, for the V4 scalings | Within ±1% in r < 0.5R at every s. Near the rim there is a ripple: +78% at the rim for s = 1, then a dip of 3–5% that narrows and moves out towards the rim as s grows (0.65–0.7R at s = 2, 0.75–0.9R at s = 3). |

**How to read V4/V4b.**

* The power delivered to the main dish converges cleanly to GO.
* The boresight-gain difference does *not* fall over this range. Two effects of opposite sign cause this:
  * At s = 1 diffraction spreads power towards the main rim, where GO is 22 dB down. That raises the illumination
    efficiency (negative amplitude part), but it costs phase.
  * As s grows, the phase error falls about as 1/s. The amplitude part is then dominated by the sub-edge Fresnel
    ripple. A Fresnel ripple keeps its relative depth while its width shrinks only as √λ, so the loss it causes
    decays slowly (about s^{−1/2}).
* The V4b profiles show the ripple doing exactly that. The flat 0.13–0.15 dB over 6–24 λ is therefore physical slow
  convergence, not a fixed bias. The kernel (V1), the energy balance (V2), the mesh (V3) and the main-dish half (V6)
  are each verified to ≤ 10⁻⁴.
* A sub large enough to show the gain difference reaching zero (≥ 50 λ) is beyond this tool's run-time budget.
* What V4 does establish: Table 8-4 stays above PO at every size, and its excess over PO shrinks as the sub grows
  (0.45 dB at 6 λ to 0.09 dB at 24 λ).

## Results: design cases

All cases at 5.79 GHz (λ = 51.78 mm), 200 W spec.
* Offset Gregorian: `og.make(spec, 0.9, choice)`.
* Raised Cassegrain: `cg.make_raised(spec, D, "equal_blockage", 0.0, 38.0, 10.0, 0.08, 0.35)`.

Run times are 17–23 s per case (106 s at 5 m) with all four feed models.

| Case | Sub (λ) | Feed → sub (× 2D²/λ) | GO fraction | PO fraction (ff0) | PO−GO power (dB) | PO−GO gain, ff0 (dB) | PO−GO gain, nf* (dB) | Table 8-4 (dB) |
|---|---|---|---|---|---|---|---|---|
| Offset Gregorian 0.9 m, horn 32°/22 dB/S 0.08 | 6.00 | 0.36–0.53 | 0.9395 | 0.8956 | 0.208 | **0.142** | 0.273 | 0.593 |
| Offset Gregorian 0.9 m, horn 32°/18 dB/S 0.12 | 6.00 | 0.40–0.59 | 0.9209 | 0.8726 | 0.234 | **0.327** | 0.493 | 0.593 |
| Raised Cassegrain 2.0 m, horn 38°/10 dB/S 0.08 | 5.30 | 0.62–0.92 | 0.8605 | 0.8247 | 0.185 | **0.477** | 0.712 | 0.727 |
| Raised Cassegrain 5.0 m, horn 38°/10 dB/S 0.08 | 8.30 | 0.97–1.44 | 0.8605 | 0.8329 | 0.141 | **0.404** | 0.533 | 0.538 |

nf\* is the near-field horn model with its power normalised to the forward hemisphere, as `FeedPattern.total` is.
Its 0.5–1.5% back radiation would otherwise add 0.02–0.07 dB. The raw nf values are 0.293, 0.516, 0.778 and
0.600 dB.

Further detail from the per-case printout:

* **Where the gain loss comes from.** The printout splits the ff0 gain loss into a phase part and an amplitude part.
  * Offset Gregorian: phase 0.30 dB and amplitude −0.16 dB (22 dB horn); phase 0.22 dB and amplitude +0.11 dB
    (18 dB horn). At 6 λ the diffracted field spreads power towards the main rim. That raises the illumination
    efficiency but adds a phase curvature near the rim.
  * Cassegrain: phase only 0.03 dB. The loss is almost all amplitude: the 0.14–0.19 dB of power that misses the
    main dish, plus a less favourable taper.
* **Polarisation.**
  * XPD at boresight is 57–58 dB for the offset Gregorian (the Mizugutch geometry cancels depolarisation) and
    effectively infinite for the axisymmetric Cassegrain.
  * Cross-polarised sub reflections, one of Table 8-4's ingredients, are therefore negligible here.
  * The LHCP and RHCP feeds give identical results.
* **Feed-model spread.**
  * The horn's residual pattern phase (ff) adds 0.05 dB for the Gregorian and nothing for the Cassegrain.
  * The mouth-origin model differs from ff by 0.3 dB for the Gregorian. This shows that a far-field point source is
    not well defined at 0.4–0.6 × 2D²/λ, which is why the nf model is the one to trust for the horn.
* **Near field and far field disagree.** The far-field estimate (sub far field over the cone the main rim subtends at
  F, `P_cone_ff`) differs from the near-field flux by up to 1.4%. It is the near-field flux that is correct here.
* **Taper outside the table.** Table 8-4 clamps both Gregorian horns to 15 dB and gives the same 0.593 dB. PO shows
  the 18 dB horn loses 0.19 dB more than the 22 dB horn. A lower edge taper means more edge diffraction, as Milligan
  notes ("Increasing the feed taper lowers the diffraction loss").

## Verdict

1. **Table 8-4 is an upper bound for the subreflector diffraction loss in all four designs.** It exceeds PO by:
   * 0.45 dB (22 dB horn) and 0.27 dB (18 dB horn) for the Phase 1 offset Gregorian, which agrees with Milligan's
     remark that a concave Gregorian sub has lower diffraction loss;
   * 0.25 dB (2 m) and 0.13 dB (5 m) for the raised Cassegrain;
   * 0.2 dB at Table 8-4's own design point (V7).

   The "upper bound" flag the code attaches to Gregorian subs is correct. The Cassegrain value, which the code
   treats as an estimate, is also on the high side.
2. **The real subreflector diffraction loss**, as a boresight gain loss against the code's GO efficiency, is:
   * 0.14 dB (32°/22 dB horn) and 0.33 dB (32°/18 dB horn) for the 0.9 m offset Gregorian;
   * 0.48 dB (2 m) and 0.40 dB (5 m) for the raised Cassegrain with its 10 dB, 38° horn.

   The power that misses the main dish because of sub diffraction (beyond GO spillover) is only 0.14–0.23 dB. The
   remainder of the gain loss comes from aperture phase and amplitude errors near the rim.
3. **The real-horn total is close to the table.** The code's GO assumes a far-field horn at the sub. In reality the
   sub is in the horn's radiating near field. The PO model of the actual aperture (nf\*) adds 0.13–0.24 dB through
   extra spillover from the not-yet-formed beam and its phase curvature. With that included:
   * the offset Gregorian totals 0.27 and 0.49 dB, still below Table 8-4's 0.59 dB;
   * the Cassegrain totals 0.71 and 0.53 dB, equal to Table 8-4's 0.73 and 0.54 dB within 0.02 dB.

   Keeping the Table 8-4 entry in the budget is therefore right, as a combined "sub diffraction + feed near field"
   allowance. Replacing it with the pure PO diffraction value would make the budgets optimistic by 0.13–0.24 dB.
4. **The Phase 1 design choice (22 dB taper) is favoured.** The code cannot see this because it clamps the taper at
   15 dB.

## Approximations and limits (honest list)

* **PO on the sub.** PO is the induced-current method behind Table 8-4 (Rusch). It omits:
  * edge (fringe) currents, so there is no PTD/GTD correction;
  * the sub's own multiple interactions with the horn (feed mismatch is budgeted separately via Eq. 8-30);
  * blockage of the scattered field by the horn and sub;
  * the horn's direct radiation onto the main dish.

  Blockage and struts are separate budget items in the code.
* **PO on the main dish** (for the gain) uses the field scattered by the sub only. Main-dish edge currents are not
  modelled. V6 shows PO on the main reproduces GO aperture integration exactly for a focused feed.
* **Horn models.**
  * ff0/ff/mouth are far-field patterns used at 0.4–1.4 × 2D²/λ. ff0 matches the GO code's assumption on purpose.
  * nf is the TE11 + quadratic-phase aperture model of `horn.py` (no horn-wall or rim currents, Huygens aperture
    approximation). It is the physically better model, but it is only as good as that aperture field.
* **GO limit (V4)** is shown for the delivered power. For the boresight gain it is only shown to be approaching:
  the difference stays at 0.13–0.15 dB up to a 24 λ sub, for the reasons explained under V4/V4b.
* **Table 8-4 (V7).** At its own parameters the table is 0.2 dB above this PO. The book's numbers are GTD
  calculations for an unspecified feed and main-dish geometry, so an exact reproduction is not expected. The gap is
  conservative and consistent in sign.
* **What the comparison measures.** Results are boresight co-polar gain for an ideal, unblocked dual reflector. The
  Fresnel-zone power density at the rectenna is not computed here. That density depends on the aperture
  distribution, which PO shows is GO-like to ±1% over the inner half of the aperture, with a few-percent edge ripple.

## Files

* `validation/po_subreflector.py`: the PO tool. It runs the checks V1–V7 and V4b, and the design cases.
* `tests/test_po_subreflector.py`: fast checks (about 10 s):
  * kernel against the dipole (V1);
  * flat-plate energy conservation (V2);
  * prime-focus PO against aperture integration (V6);
  * the Phase 1 offset Gregorian at a converged coarse mesh: P_sub = GO cone, 0.1 < PO−GO power < 0.35 dB, and
    0 < PO−GO gain < Table 8-4.
