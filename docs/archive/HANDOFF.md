> **Superseded (14 Oct 2026 snapshot). Written before the October refactor and the Phase 3 decisions (25-40 W/m^2, 0.75 dB, WC175 guide, 85 kW cap); the 25-35 band and the 50x20 m ellipse it calls leading are out of date, and the `work/` scripts it cites were deleted. Current entry points: `CLAUDE.md`, `HANDOFF_README.md`, `docs/INDEX.md`.**

# Handoff brief for Claude Code (14 Oct 2026)

This branch carries a long cloud session's work on the 5.8 GHz LHCP power-beaming reflector package `beamdesign`. It also includes the owner's own uncommitted edits from before that session. Read this file first, then `report/PHYSICS_AUDIT_FULL.md` and `validation/LITERATURE_BENCHMARKS.md`.

## Design context
**Phase 3 link:**
- Altitude 55–75 kft, 2 km ground offset, site at 1300 m.
- Rectenna: 12-panel wing, 25.56 m².
- Density band 25–35 W/m².
- Magnetron source of 78–85 kW, with 0.94 dB line loss.

**Hard constraints:**
- LHCP, with AR < 3 dB within ±30°.
- A single dish that is deployable from a shipping container.
- No moving feed or waveguide.
- 360° steering, because the aircraft flies a holding pattern.
- Long strip apertures are mechanically infeasible.

**Current leading options:**
- A 50×20 m ellipse with a fixed feed: robust margin 0.67 dB, or 0.97 dB with surface bending. At fixed focus, every round dish has negative margin.
- A shaped subreflector to illuminate an ellipse from a round horn.

## What was added in the session

| Area | Files |
|---|---|
| Polarisation / axial ratio (Balanis, Milligan) | `beamdesign/polarisation.py`, `validation/polarisation_benchmark.py`, `validation/polarisation_designs.py`, `validation/POLARISATION.md`, `tests/test_polarisation.py` |
| Margin-based robust scoring (score beam shape separately from the power setting) | `beamdesign/robust.py`, `tests/test_robust.py`, `work/session_2026-10-14/robust/` |
| Literature benchmarks: HFSS, CST, NRL, Pereira measured | `validation/literature_benchmarks.py` (`nf` / `horn` / `refl` / `extra`), `validation/LITERATURE_BENCHMARKS.md`, `literature/hfss_benchmarks/` |
| FEM / full-wave horn literature (COMSOL, CST, FEKO, mode matching, measured) | `literature/fem_benchmarks/horns/` (start at `INDEX.md`) |
| **New: full-wave mode-matching horn solver** | `beamdesign/horn_mm.py` |
| Scratch scripts, sweeps, plots, logs | `work/session_2026-10-14/` (paths inside are relative to the repo root) |

## Task in progress: improve the horn physics assumptions, and benchmark against FEM results, not just HFSS

### Weaknesses of `beamdesign/horn.py`
1. **Aperture field.** It is a single TE11 mode (plus one TM11 for dual-mode) with a quadratic phase S, and one Huygens obliquity factor shared by all modes.
2. **Dual-mode step.** `_overlap` is first-order: no reflections, no evanescent modes, no step phase, and no flare- or junction-generated TM11. The TM11 level is carried to the aperture with a power rule. Mode matching shows it overstates TM11 by about 15 % (0.40 vs 0.34 for the Wade step).
3. **Phase-centre cap.** `practical_phase_center` searches only −0.2λ…3λ (horn.py about line 200). External data confirm the bug: the Wade 6λ horn has its phase centre at 6λ in HFSS, but the model clamps it at 3λ.

### `beamdesign/horn_mm.py` (done and checked)
**Method:**
- The wall profile r(z) is staircased at λ/40 into uniform sections.
- TE1n and TM1n modes are kept below a common kc_max, so the mode count scales with radius.
- Each step gets a generalised scattering matrix; the sections are joined with the Redheffer star product.
- Wall loss is optional.
- Radiation uses per-mode obliquity: (1 + y cos θ) in the E-plane and (y + cos θ) in the H-plane, with y = ηY.
- The API is `solve(profile, freq)` → `HornResult`, which provides `summary()`, `phase_centre()` (searched to 40λ), `ar_db()`, `tm11_te11()` and `directivity_ap_dbi()`.

**Checks:**
- Power is conserved to 1e-6.
- Results converge with mode count and dz.
- A uniform TE11 aperture gives 83.66 % efficiency, which is exact.
- Reitzig 1968 measured step (ratio 0.77): TM11/TE11 = 0.374, against 0.38 required.
- Topal cone: 16.1–16.25 dBi (HFSS 16.43, CST 14.8, Balanis 16.1); 3 dB-AR half-angle 19° vs ≈18°.
- Wade 44 HFSS dual-mode horns, built from the true geometry (`work/session_2026-10-14/hornmm/wade.py`, results in `wade_mm.json`):
  - Gain rms is 0.34 dB, with a mean of +0.23 dB.
  - The phase centre follows HFSS to 5–6λ: 5.2λ against 6λ.
  - It reproduces, with nothing fitted, that Wade's nominal flare lengths give equal E- and H-plane beams.
  - The −10 dB beamwidth runs about 3° narrow, and is worst under 2λ. The rim and outer-wall currents are not modelled.

### Next steps (not yet done)
1. **Old model vs mode matching on plain cones.** Run `PYTHONPATH=. python work/session_2026-10-14/hornmm/legacy_vs_mm.py`: 1–4λ, S = 0.05–0.3, at 5.79 GHz. This shows where the old model breaks.
2. **Upgrade `horn.py`:**
   - Remove the phase-centre cap (vectorised search to about 40λ).
   - Use the exact spherical aperture phase.
   - Apply per-mode obliquity (TE11 y = β/k, TM11 y = k/β).
   - In `dual_mode_section`, find the step radius r1 and phasing length Lp with `horn_mm`, so the aperture TM11/TE11 equals the target α. Phase is set by Lp (Δβ·Lp), magnitude by r1, iterated together.
   - Add `FeedPattern.from_mm(result, theta0)`.
   - Add a mode-matching check of every `horn_geometry` output.
   - Keep a legacy switch so old results can be reproduced.
3. **Benchmarks, old vs new.** Rerun Wade, Topal, the ANSYS Potter horn and the Pereira horn (CST: 19 dB, a = 10.893 cm, slant 30.587 cm). Then add the new FEM, mode-matching and measured sources in `literature/fem_benchmarks/horns/`:
   - Cheng 2016: FEKO and measured, 8.5 GHz cone, 24.19 dBi.
   - De Miguel 2019: CST, sine² profiles.
   - Zeng 2010: mode matching and measured, spline horn.
   - Leech 2011: multi-flare.
   - Yamasaki 2021: corrugated.
   - Lambert 1990: corrugated.

   Write the results into `validation/HORN_PHYSICS.md` and add tests in `tests/test_horn_mm.py`.
4. **Re-evaluate the Phase 1–3 design horns.** All are conical:
   - Phase 1/2: 38° cone.
   - Phase 3 Cassegrain: kildal, 22°, 18 dB, S = 0.12.
   - Phase 3 offset Cassegrain: 22°, 16 dB, S = 0.12.
   - Phase 3 offset single: 22°, 20 dB, S = 0.12.

   Report the shift in gain, taper, phase centre and AR, and propose the dual-mode replacement designed with mode matching.
5. **Optional:** a GTD rim-diffraction correction for horns under 2λ.

## Other open items from the physics review
- Fix the phase-centre cap and the `po_dual` sign bug, then rerun the Wade and Pereira benchmarks.
- Run the elliptical-fed / shaped-sub dual reflector directly.
- Reflector gain with idealised cos^q feeds comes out about 1 dB above full-wave results (SR40-A, Mishra), so use real feed patterns. `horn_mm` now provides them.

## Notes
- Some long sweeps needed `POW_SIG` set (see `work/session_2026-10-14/sweep/runEJ.sh` and `runEK.sh`).
- `validation/polarisation_designs.py` imports `sweeplib` from `work/session_2026-10-14/sweep`.
