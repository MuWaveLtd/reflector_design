# Handoff: physics findings, fixes and best designs (October 2026)

This document records what was found and changed in the October 2026 work session, for continuing development on
another machine. **Read Section 1 before trusting or quoting any dual-reflector result.**

Contents:

1. [Physics errors found (most important)](#1-physics-errors-found)
2. [What is validated and what is not](#2-what-is-validated)
3. [Best designs](#3-best-designs)
4. [How to reproduce](#4-how-to-reproduce)
5. [Code added in this session](#5-code-added-in-this-session)
6. [Open work](#6-open-work)
7. [References](#7-references)

Generated designs (`designs/`, `examples/`, `hfss/`, `results/`) and CSV files are listed in `.gitignore`, but the
ignore rules do not apply to files that were committed earlier: parts of `designs/`, `examples/`, `hfss/`,
`report/figures/` and `literature/` ARE still tracked in git (the repository history is large because of them). Treat
local copies as the working set and regenerate anything missing with the commands in Section 4. The current map of
the documents is `docs/INDEX.md`.

---

## 1. Physics errors found

### Error 1 (critical): ray tracing through a small, moved subreflector

**What the tool did.** The dual reflectors (offset Gregorian, offset Cassegrain, Cassegrain, shaped Cassegrain, ring
focus) shaped the near-field spot on the rectenna by **translating the subreflector**, and chose the move for each
range with **geometric optics (GO)**:

1. trace rays through the moved sub and the main dish to an aperture plane;
2. take the Fresnel integral to the rectenna;
3. apply Milligan's Table 8-4 diffraction loss as a single scale factor.

**What is wrong.** GO assumes each reflector is large enough that the field it passes on is a bundle of rays. For the
sub-to-main transfer that needs the Fresnel number of that path, N = a² / (λ L), to be well above 1:

* a is the sub radius;
* L is the sub-to-main distance;
* λ is 51.8 mm at 5.79 GHz.

The Phase 1 subs are about 6λ across with N ≈ 0.6. The axisymmetric Cassegrains have N ≈ 0.7 even on a 40 m dish,
because Kildal sizing makes the sub small. At N ≲ 1 the main dish sits in the sub's **far field**: the sub radiates a
diffraction pattern onto the main dish, not a ray image.

Moving such a sub barely refocuses the beam; it mostly tilts and shifts that diffraction pattern. GO ignores this and
**overstates the defocus produced by a sub move**, by 4–5× at 6λ, about 2.5× at 12λ and about 1.6× at 24λ (gain
change for a 15 mm move; see the next table). The rectenna metric (25–35 W/m², a ±17 % band) turns a 10–20 % density
error into a collapse in coverage.

**Evidence** (vector physical optics, `beamdesign/po_dual.py`; full write-up in `docs/archive/PHYSICS_AUDIT.md`).

The same design, the same moves, three models:

| Case | Tool (GO + Fresnel) | Exact Rayleigh–Sommerfeld on the GO field | Vector PO |
|---|---|---|---|
| Phase 1 Gregorian, 0.8 m, 5 m (sub moved 92, −55 mm) | 98.0 % in band | 95.5 % | 7.5 % |
| Phase 1 Gregorian, 10 m | 95.5 % | 94.5 % | 7.5 % |
| Phase 1 Gregorian, 15 m | 98.0 % | 97.5 % | 3.5 % |
| Phase 1 Gregorian, 20 m (move 6 mm) | 99.5 % | 98.5 % | 18.5 % |
| Phase 2 Gregorian, 5 m dish, 160 m (move 0.93 λ) | 90.1 % | 89.6 % | 26.2 % |
| Phase 1 **offset single** reflector, 5–25 m (horn slide up to 3.5 λ) | 66–100 % | within 1 point | within 0.5–3.5 points (**valid**) |

PO is the trustworthy model here, for four reasons:

* **It agrees with GO where it should.** With the sub at its designed position, PO and GO agree: the mean density
  ratio is 1.001 at 20 m on the 6λ-sub design.
* **It is converged.** Four times the sampling changes the gain by 0.01 dB.
* **It reproduces published PO results:** Granet (2002), all four examples, within 0.05–0.25 dB.
* **GO converges to it as the antenna grows.** Frequency scaling (the same geometry at 2× and 4× the size in
  wavelengths):

  | Sub size | GO gain change for a 15 mm move | PO |
  |---|---|---|
  | 6 λ | −1.26 dB | −0.29 dB |
  | 12 λ | −0.69 dB | −0.28 dB |
  | 24 λ | −0.42 dB | −0.26 dB |

Re-optimising the Phase 1 Gregorian's sub moves with PO itself gives 22 % at 5 m, 91 % at 15 m and 88 % at 25 m. A
6λ sub cannot spread the spot at short range.

**What the textbooks say** (Section 7):

* **Milligan Sec. 8-13.2 (p. 413).** Subreflector design "based on geometric optics (GO), which assumes large
  reflectors in terms of wavelengths". The finite sub's diffraction (main-dish spillover, cross-polarisation, phase
  error, taper) is lumped into one loss term (Table 8-4), computed by Rusch with PO currents on the sub. That is a
  gain correction for a *focused* antenna. No textbook supports GO for the near-field spot of a *moved* small sub.
* **Balanis Sec. 15.4.1 C–E (p. 900–905).** The aperture-distribution (GO) method and the current-distribution (PO)
  method are the two standard reflector methods; both are accurate for the main beam and nearby minor lobes. This is
  the regime where the tool is valid.
* **Milligan Ch. 8 intro (p. 380).** Aperture theory and physical optics "remain the main techniques of reflector
  design".
* **Milligan Secs. 2-7.5 and 2-7.6; Balanis Sec. 12.10.** GO amplitudes fail at caustics. The tool's ray tubes stay
  finite when the ray map folds, but that does not make GO valid for small moved subs; the problem is diffraction.

**Fix (implemented).**

1. **`fixed_focus` option** (`--fixed-focus`, spec field `fixed_focus`). The sub stays at its designed position at
   every range. GO + Fresnel + Table 8-4 is valid there, so use it for dual-reflector *sizing*.
2. **Vector PO** (`beamdesign/po_dual.py`), with three entry points:
   * `near_field(geo, feed, pol, points, T, source="aperture", fp=fp)`: exact field at any points for any sub move T,
     offset Gregorian and Cassegrain;
   * `single_near_field(...)`: the offset single reflector;
   * `patterns(...)`: far-field co- and cross-polar cuts.

   Use PO to choose or verify sub moves (`validation/phase1_dual_po.py`) and to audit any design
   (`validation/physics_audit.py`).
3. **Scaled PO check for large dishes** (`validation/phase3_scaled_po.py`). Shrink the antenna by s, the range by s²
   and the rectenna by s. The aperture-to-rectenna Fresnel problem stays the same while the sub gets s× smaller in
   wavelengths, so the error found is an upper bound for the full-size design.

**Avoid:**

* trusting any dual-reflector coverage or power that depends on sub moves when the sub is under about 30λ or N is
  under about 5 (check the `sub_dx/dz_mm` / `dz_sub_mm` columns of the operating table);
* GO sub moves larger than about 0.1λ for any sub size unless PO confirms them;
* the axisymmetric Cassegrains with Kildal-sized subs (28–30λ on 35–40 m dishes) when moves are used;
* treating Table 8-4 as a model of the beam *shape*: it is only a gain loss at nominal focus.

**Rule of thumb for validity:**

| Configuration | Status |
|---|---|
| Single reflector, any feed slide | Valid |
| Dual reflector, fixed focus | Valid |
| Dual reflector, moved sub, sub ≥ about 100λ and N ≥ about 10, moves ≤ about 0.5λ | Probably valid |
| Anything else | Verify with PO |

### Error 2 (significant): horn treated as a far-field point source inside its near field

Both GO and the first PO model fed the sub with the horn's **far-field** pattern from the phase centre. The Phase 1
sub sits 0.25–0.5 m from a horn whose far-field distance is 2D²/λ ≈ 0.63 m, so the sub is in the horn's near field.

**Fix (implemented).** `po_dual.horn_aperture_source(fp, origin, axis, pol)` radiates the horn's actual mouth field as
Huygens currents (J, M) with the exact kernel. The mouth field is the TE11 (+ TM11 for the dual-mode horn) model
already used in `beamdesign/horn.py`, including the flare phase S. It is validated by reproducing the horn's
far-field E/H patterns within 0.02–0.3 dB out to 60°. Use `near_field(..., source="aperture", fp=fp)`.

**Size of the effect.** On the 0.7 m Phase 1 design at 20 m, coverage at the same setting was 97.2 % with the
far-field feed and 91.0 % with the aperture source; at 15 m it was 93.5 % vs 94.8 %.

**Avoid:** quoting Phase 1 dual-reflector numbers computed with a point feed.

### Not an error: the Fresnel integral

The tool's near-field propagation is the paraxial form of Milligan's radiating-near-field integral (Sec. 2-2.1,
Eq. 2-21). Against the exact Rayleigh–Sommerfeld integral on the same aperture field:

* density difference 0.01–1.9 % rms;
* coverage within 2.5 points, the largest at 5 m.

5 m sits inside Balanis's inner Fresnel-region bound, 0.62√(L³/λ) with L = transmit + receive size (Sec. 4.4.2).
|E|²/2η and the Poynting vector differ by < 0.3 %. **Keep the Fresnel integral.**

### Other defects found and fixed this session

| Defect | Effect | Fix |
|---|---|---|
| Numerical Mizugutch solver (nested golden section) failed for 38° feed cones at the default clearance | Designs fell through to larger clearances by accident | Granet's closed form (Eqs. 5–7, `granet.solve_beta`); identical to 1e-6 elsewhere |
| Geometry trials chosen by order, not merit | Worse Phase 2/3 Gregorians once the solver was fixed | Horn-search stage 2 compares geometry trials per feed cone; stage 3 sweeps taper × flare on the best trial |
| Final 2-D focus grid not a superset of the sizing line | Final design could need more power than it was sized at (Phase 3 offset Cassegrain: 84 vs 72 kW) | The final search includes the sizing line |
| PO `_ray_arrays` variable clash (`r2` reused) for σ = −1 | Offset Cassegrain GO gain near zero | Renamed; Granet gains reproduced |
| Ray mesh sized for 26–38° cones | Only about 10 % of rays on narrow (14–22°) Cassegrain subs | Mesh sized from the feed cone for σ = −1 |
| Granet (2002) Eq. 38 (paper errata) | z_Csr has the wrong sign; x_Csr pairing only valid for the Gregorian | Corrected in `beamdesign/granet.py`, checked on all of Table 5 |

---

## 2. What is validated

| Result type | Status |
|---|---|
| Single offset reflector, fan-beam (single reflector) | **Valid** (PO-checked offset single; Fresnel step exact) |
| Dual reflectors at **fixed focus** (`--fixed-focus`) | **Valid**: PO = GO at nominal focus; Phase 3 Gregorian scaled-PO error under about 1 % at full size (4.5 % at 1/8 scale, 3.8 % at 1/6) |
| Dual reflectors with **PO-chosen** sub moves (`validation/phase1_dual_po.py`) | **Valid** (PO is the reference) |
| Dual reflectors with **GO-chosen** sub moves (all v4 dual results before this audit) | **Not valid** for subs under about 30λ; the Phase 1 and 2 dual numbers are wrong |
| Axisymmetric Cassegrain at fixed focus | Moderate confidence (Table 8-4 is textbook for it, but `po_dual` has no axisymmetric PO) |
| Fan-beam feed | Idealised elliptical CP feed; its physical design is not done |

---

## 3. Best designs

All use 5.79 GHz LHCP, a 0.94 dB source-to-horn line loss, and the band 25–35 W/m² (incident power density).

### Phase 1: 200 W source, 1 m × 1 m rectenna

| Role | Design | Result | Validation |
|---|---|---|---|
| **Dual reflector (recommended)** | **0.7 m offset Gregorian**, plain conical TE11 horn, LHCP, horn search choice 38° / 14 dB / S 0.12 (aperture radius 46.5 mm, flare 103.8 mm), f = 348.8 mm, lower-rim clearance 116.7 mm, sub rim 310.7 mm, e = 0.318, β = 40.43°, α = 70.89°. Sub at its designed position plus a PO trim of dx −1.67 mm, dz +1.98 mm | **91.0 % in band at 20 m from a 199.8 W source** (161 W horn); arrives LHCP, opposite hand −44 dB | Full vector PO with the horn's near-field mouth source; converged (0.3 %); ±1 mm sub error gives 84–90 % |
| Dual, alternative range | 0.8 m offset Gregorian (`v4_phase1` conical design, choice 38° / 18 dB / S 0.08), PO-optimised sub move dx +69.3, dz −38.9 mm | 94.8 % at 15 m from 190 W; LHCP, opposite hand −31 dB | PO, aperture source; sampling converged (0.03 %); ±1 mm gives 88–93 %, ±2 mm 82.5–91 % |
| Single-reflector baseline | 0.8 m offset single, horn 32° / 12 dB / S 0.12, horn slide focus | 90.4 % mean over 5–25 m from 200 W | PO within 0.5–3.5 points |

PO results for the 0.8 m dual design at other ranges (200 W cap):

| Range | 10 m | 12.5 m | 15 m | 17.5 m | 20 m |
|---|---|---|---|---|---|
| In band | 66 % | 83 % | 94.8 % | 79 % | 89 % |

Why the plain conical horn in TE11: TE11 is the only one of the conical horn's low-order modes with a boresight
maximum. TE01 and TM01 have an on-axis null and cannot form a CP pencil beam. LHCP is launched as two orthogonal TE11
modes in phase quadrature. The unequal E/H beamwidths give some opposite-hand leakage, which PO includes.

### Phase 1: 80 W source, 5–10 m: **not feasible at ≥ 90 % coverage** with the current architectures

| Design (80 W) | 5 m | 7.5 m | 10 m |
|---|---|---|---|
| Dual offset Gregorian, fixed focus, sized for each range | 55 % (1.6 m dish) | 46 % (0.5 m) | 52 % (0.6 m) |
| Offset single, 1.4 m (one design for 5–10 m) | 64 % | 73.5 % | 80.5 % |

For reference, the validated 0.8 m offset single needs 125 W for 95.5 % at 7.5 m and 192 W for 100 % at 10 m.

The limit is beam shape, not total power. The Goubau τ bound allows 85–99 % collection at these ranges, but a 1 m
square at 25–35 W/m² needs a flat-topped spot. At 5–10 m a 0.5–1.6 m dish is in its near field: a conventional beam
is either a rippled collimated column or a defocused spot that spills power. Sub moves cannot shape it (Error 1).

To reach 80 W, use one of:

* a shaped (flat-top) reflector synthesis;
* a lens or array;
* or relax the target (coverage % or band floor).

### Phase 3: 55–75 kft MSL, 2 km ground offset, site at 1300 m, 1 × 25.5 m rectenna

| Role | Design | Source power | Status |
|---|---|---|---|
| **Best overall** | Offset fan-beam reflector, 100 × 25 m (aspect 4, feed 32° / 12 dB, elliptical CP feed) | **29.0 kW** for ≥ 90 % at every altitude | Single reflector: method valid; the feed is idealised |
| Best round dish | Offset single, 50 m, horn 32° / 24 dB / S 0.12 | 70.3 kW (90 %) | Single reflector: valid |
| **Best dual, 80 % target** | **Offset Cassegrain, 35 m**, fixed focus, horn 22° / 16 dB / S 0.12, sub rim 7.0 m (135λ, N ≈ 7), e = 3.24, β = 25.3°, f = 26.73 m, clearance 8.75 m | **78.4 kW** | Fixed focus, large sub: valid |
| **Best dual, 90 % target** | **Offset Gregorian, 30 m**, fixed focus, horn 26° / 14 dB / S 0.08, sub rim 7.5 m (145λ, N ≈ 10), e = 0.416, β = 17.8°, f = 14.95 m, clearance 5.0 m | **98.8 kW** (61.8 kW at 55 kft, 98.8 kW at 75 kft) | Fixed focus; scaled-PO checked |
| Offset Cassegrain, 90 % target | 30 m, fixed focus | 99.1 kW | Valid |

**Corrections to results computed before the audit** (other PC; target 80 %; all reruns at fixed focus):

| Earlier result | Rerun | Verdict |
|---|---|---|
| Offset Cassegrain, 35 m, optimised horn: 80.5 kW | 78.4 kW | Valid |
| Cassegrain, 40 m: 78 kW | **97.2 kW** | Was invalid (28λ sub, N 0.7, GO sub moves) |
| 60 kW at 35 m needs an 18 W/m² floor (extrapolated) | 53.8 kW at an 18 W/m² floor (computed) | Conservative: 60 kW is reachable with a floor somewhat above 18 W/m² |
| Cassegrain, 35 m, ≤ 60 kft, default horn: about 64 kW | 58.9 kW | Roughly right (moderate confidence: axisymmetric, N 1.0) |
| v4 offset Cassegrain 71.7 kW and Cassegrain 78.6 kW (90 %) | 99.1 kW and 102 kW at fixed focus | Were invalid (they relied on GO sub moves) |

Phase 2 note: the Phase 2 Gregorian at 5 m / 160 m (1.31 kW) is invalid; PO gives 26 % coverage at its setting. The
Phase 2 fan-beam (5 × 1.25 m, 747 W) and offset single are single reflectors and stand.

---

## 4. How to reproduce

Phase 1 dual reflector for 20 m. GO sizing at fixed focus, then a PO check and PO trim:

```bash
python -m beamdesign --power 200 --freq 5.79GHz --distance 20 --distance-unit m --antenna offset_gregorian --rectenna-side 1 --objective coverage --dishes 0.5 0.6 0.7 0.8 0.9 1.0 1.1 1.2 1.4 --fixed-focus --horn-s 0.08 0.12 0.2 --out designs/phase1_20m_dual_fixed/offset_gregorian
```

```bash
python -m validation.phase1_dual_po designs/phase1_20m_dual_fixed/offset_gregorian 20
```

```bash
python -m validation.phase1_dual_checks designs/phase1_20m_dual_fixed/offset_gregorian 20 -1.67 1.98 161.0
```

Phase 3 dual reflectors at fixed focus:

```bash
python validation/run_phases.py p3ff
```

```bash
python -m beamdesign --power 1e9 --freq 5.79GHz --altitude 55000 60000 65000 70000 75000 --ground-offset 2 --offset-unit km --distance-unit ft --site-altitude 1300 --rectenna-side 1 --rectenna-height 25.5 --objective min_power --target 80 --fixed-focus --antenna offset_cassegrain --dishes 35 --out designs/check_otherpc_fixed_focus/offcass_35m
```

Scaled PO check of a Phase 3 dual (s = 1/8; prints the GO-vs-PO rms):

```bash
python -m validation.phase3_scaled_po designs/v4_phase3_fixed_focus_duals/offset_gregorian 0.125 15592.8 21652.6
```

Audit any saved design (GO + Fresnel against exact RS and against PO, at its operating rows):

```bash
python -m validation.physics_audit designs/<study>/<antenna>
```

Presentation figures (`report/figures/present_*.png`, regenerated; `report/figures/*` is gitignored):

```bash
python -m validation.presentation_figures
```

Benchmarks against Granet (2002):

```bash
python -m validation.granet_benchmark
```

```bash
python -m validation.granet_patterns
```

The test suite (about 500 tests; `python -m pytest --collect-only -q tests | tail -1` gives the current number) takes
several minutes; the fast subset and the golden gate are described in `CONTRIBUTING.md`:

```bash
python -m pytest -q tests
```

Run times: PO evaluations cost about 1.5–3.6 s each at Phase 1 size, and about 3.5 min at 5 m / 97λ (Phase 2). A
PO-optimised range (about 160 evaluations) takes 10–45 min. Phase 3 at full size is too large for PO; use the scaled
check.

---

## 5. Code added in this session

### Granet (2002)

* **`beamdesign/granet.py`:** closed-form classical offset Cassegrain / Gregorian.
  * All 12 design options, Table 2 points, physicality checks, `solve_beta`.
  * CLI: `python -m beamdesign.granet`.
* **`offset_cassegrain`** antenna type: σ = −1 in `offset_gregorian.OffsetGregorian`.
  * Hyperboloid branch; sizing trials (clearance 0.2–0.45 D, rim cone 25–30°, sub 0.1–0.2 D).
  * Eq. 8-30 vertex check; feed cones 14–22° by default.
* **Closed-form Mizugutch solve** for both offset duals. Granet's 21 parameters, the Table 2 points and the CAD sub
  cut appear on every offset-dual design sheet, build sheet and GUI HFSS tab.
* **Design limits:** `--max-length`, `--max-height`, `--min-feed-clearance`, `--min-sub-clearance` (Granet Lt, Ht,
  d_f-mr, d_sr-mr).

### Physical optics and fixed focus

* **`beamdesign/po_dual.py`:** vector PO.
  * Offset dual (sub moves T), offset single, far-field cuts, exact near field.
  * Horn mouth aperture source.
  * `po_check` on every offset-dual design ≤ 60λ (PO gain vs GO, opposite-hand cross-pol), shown on the GUI's
    Losses tab.
* **`fixed_focus`** spec option and the `--fixed-focus` CLI flag.

### GUI

* A Calculator page (all 12 Granet options).
* Granet and PO panels.
* Design-limit inputs.

### Validation scripts

* `physics_audit.py`, `phase1_dual_po.py`, `phase1_dual_checks.py`, `phase3_scaled_po.py`;
* `granet_benchmark.py`, `granet_patterns.py`;
* `presentation_figures.py`.

### Write-ups

* `docs/archive/PHYSICS_AUDIT.md` (the full audit);
* `validation/GRANET_COMPARISON.md`.

---

## 6. Open work (updated 23 Oct 2026, after the refactor)

Fixed by the user: 5.8 GHz. Out of scope for now: the RF source (the user's) and safety / stray radiation.

### Decisions needed

1. **Phase 3 band.** 25–35 W/m² is not feasible for the 35 m offset Cassegrain: 93 kW at 55 kft and no margin at
   55–70 kft (`report/TOLERANCES.md` section 10). The choices are: keep 25–40 W/m², lower the 80 % target, or re-size the
   antenna for 25–35 W/m².
2. **Phase 1 range.** The re-plan moves Phase 1 to a 2 m replica tested at 51–71 m (`report/archive/PHASE1_PLAN.md`). Confirm
   the range, and whether to cost the 3 m option.

* **Dense-search reference.** `validation/slant_dense_scan.py` (now on `search.dense`) writes
  `designs/slant_scan/dense_v2.json`: 70 cases, worst +0.40 % against `dense.json` (16 km 10°), 15 km 0° 59.36 →
  56.85 kW, 541 s. Decide whether dense_v2 replaces dense.json as the reference (it is not generated in git yet).

### Next work

3. **Architecture trade study — the next piece of work** (`report/TRADE_STUDY_PLAN.md`): dish type × horn × focusing,
   pointing and surface tolerance over 15–24 km × 0–30°, run on the refactored core (`validation/envelope_study.py`,
   `settings_search="dense"`, `beamdesign/tolerance.py`). First envelope numbers (T7, 5.8 GHz, 0.75 dB, 10 × 7 =
   70 cases): 35 m offset Cassegrain worst 88.68 kW coarse / 88.55 kW dense (24 km 30°), 2 cases over the 85 kW cap,
   356 s with 4 workers; axisymmetric Cassegrain 95.41 / 95.31 kW, 9 cases over 85 kW, 34 s.
4. **Robustness and tolerance studies at 0.75 dB** on the trade study's chosen design (the tools now work for every
   type; `validation/robust_design.py` retune on `search.robust`: min retuned margin 0.437 → 0.487 dB).
5. **Structural model of the dish and mount** (gravity, thermal, wind). It feeds the surface maps
   (`report/SURFACE_MAPS.md`) and the tracking inputs: the mount's lowest mode must be at least 2–3 Hz, and its inertia
   is an assumption in `report/TRACKING.md`.
6. **Phase 1 replica:** re-run the PO optimiser on the exact replica geometry (the re-plan used the tool's own offset
   Cassegrain) and finalise the T1–T10 success criteria.
7. **Full-wave horn and LHCP polariser** (HFSS). Its mouth field is the shared input of both PO codes, and the horn
   throat has the line's highest field. Then a measured horn scan (Phase 1 T2).
8. **Tracking open items:** rectenna per-panel power telemetry (100 Hz, 0.2 %, ≤ 30 ms); aircraft bank on the orbit;
   acquisition and coast when the downlink drops; X-Y vs az-el mount.
9. **Thermal:** coating spec (α ≤ 0.3), CFRP vs steel backup, and the refocus schedule. Astigmatism through the mount
   path is not modelled. Site latitude decides how close the sun comes to the beam.
10. **Mesh option, if chosen:** full-wave unit cell (weave, crossing contacts, incidence angle).
11. **PO in the designer loop for small-sub duals.** Phase 1 sizes still use GO with PO checks afterwards
    (`validation/phase1_dual_po.py`).
12. **Axisymmetric PO** for the Cassegrain, shaped Cassegrain and ring focus. PyPO cannot model their blockage either.
13. **Smaller items:**
    * a sub-reflector surface-map field;
    * a GUI field for surface maps;
    * the 3-D view showing each case's sub move;
    * the GUI line-loss hint (0.94 dB text);
    * the physical fan-beam feed (Phase 3, low priority).

### Refactor follow-ups (from `report/archive/REFACTOR_STATUS.md`, none blocking)

* **Search coverage.** The offset and fan-beam adapters declare no search axes (their feed slide is a seed list), so
  `settings_search="refine"/"dense"` leaves them coarse; and `search.py`'s rank objective scores fields without
  core's per-case aim (right for OG/OC aimed at (H, 0), wrong if the single offset dish gets axes). `dense` scans one
  axis at a time with one scalar step for all axes (per-axis steps needed if tilts join); the across axis is
  over-resolved (3.3 mm). Mode "refine" on OG/OC steps along/across and no golden pins it.
* **Speed.** `make_search` keeps 64 fields per adapter; a cache shared across cases would cut the dense OC search
  from ~17 s per case. Dense finalise on the 35 m OC takes ~24 min per 15 km case (mostly maps). Axisymmetric dense
  settles at dz = 7.66 mm from 19 km up (not verified as a true optimum).
* **Tolerance axes.** Adapters declare only (dx, dz); sub dy and tilts still go through the OG hooks
  (`tolerance.py`). Lateral sub tolerance for on-axis Cassegrains is deferred. Full-N TOLERANCES.md re-run with
  `--best-fit` only if wanted (structure-scale median power ratio 1.387 → 1.182 at N = 4).
* **Efficiency path.** `cassegrain.prefilter` still uses `common.aperture_efficiency` instead of
  `Field.efficiency`.
* **Per-case heading.** `writer.py` and `offset_fanbeam.py` read the scalar `rectenna_heading_deg`, so a per-case
  heading from `rectenna_headings_deg` is not reflected in their output.
* **GUI.** Density/efficiency/beamwidth charts stack several angles/headings at one slant range (zig-zag lines);
  legends are uncapped for big envelopes; the horn-guide mm → radius conversion is not exercised in a real run.
* **Scripts.** `validation/beamwidth_benchmark.py:40` patches `og.clearance_issues` with a 2-argument lambda, but
  the OG adapter calls it with 3 (fails when run). The `work/` scratch tree and the legacy `design/` folder were deleted
  (they remain in git history). The superseded scripts (`summarise_*`, `run_phases`, `phase_studies`, the
  `phase1_replan_*` chain, `band25_35_scan`, `polarisation_designs`) moved to `validation/archive/`; the scripts that
  used to run their work at import (balanis_benchmarks, goldstone_benchmark, slant_validation,
  polarisation_benchmark, po_gain_eirp, po_design_plots) now have `main()` guards.
* **Goldens.** List/dict row columns (footprint, panels) are checked for presence and order only; finalise sections
  other than rows, HFSS variables and the key set are not pinned. `offset_cassegrain.py` does not re-export
  `adapter`. WC175 also passes TM01 at 5.8 GHz (cutoff 5.166 GHz, warned; not excited by TE11).
* **Shaped Cassegrain with a 3.5 m sub** needs more power at the three nearest ranges (388.9 vs 305.2 kW) despite
  +5.7 points eta; the sub-move refocusing of a shaped pair is the first suspect (not investigated).

### Done since the last update

* **Refactor (23 Oct 2026):** one numerical core (`beamdesign/core.py`), one optimiser (`search.py`), tolerance tools
  for every type (`tolerance.py`), one outer design search, slant envelope lists, `settings_search` and the physics
  options (horn input guide, main f/D, sub diameter). The dense search in the walk-free frame fixes the old
  sub-move-search miss (former item 3: 15 km 0° 86.4 → 58.6 kW). Record: `report/archive/REFACTOR_STATUS.md`,
  `report/REFACTOR_CHANGES.md`.

Each item has its write-up:
* PyPO validation and GUI integration: `validation/PYPO_ASSESSMENT.md`.
* Tolerances: surface, pointing, sub position and tilt, combined Monte Carlo, mesh, wind, dynamic pointing and Phase 1 with PO, plus the 25–35 W/m² check: `report/TOLERANCES.md`.
* Feed-line loss: `report/FEED_LINE.md`.
* Squint check (the design was right): `report/SQUINT_FIX.md`.
* Surface maps: `report/SURFACE_MAPS.md`.
* Tracking: `report/TRACKING.md`.
* Thermal: `report/THERMAL.md`.
* Phase 1 re-plan: `report/archive/PHASE1_PLAN.md`.

### Cancelled

* Rectenna band traceability (keep the band as given).
* Single-reflector PO slide optimiser.
* A flat-top synthesis for Phase 1 at 5–10 m, superseded by the re-plan.

---

## 7. References

Local copies are in `literature/` (listed in `.gitignore`; some files were committed before that and are still tracked).

* T. A. Milligan, *Modern Antenna Design*, 2nd ed., Wiley, 2005:
  * Sec. 2-2.1 (pp. 55–56): near- and far-field regions, Eqs. 2-19 to 2-21 (the radiating-near-field integral
    the tool uses);
  * Secs. 2-7.5 and 2-7.6 (pp. 90–93): ray amplitudes and caustics;
  * Ch. 8 intro and Sec. 8-1 (pp. 380–381): aperture theory and PO as the main reflector techniques, and the
    aperture plane in front of the dish;
  * **Sec. 8-13.2 (p. 413), Table 8-4:** GO subreflector design "assumes large reflectors in terms of wavelengths";
    the diffraction of the finite sub is lumped into a loss term (Rusch, PO on the sub; GTD).
* C. A. Balanis, *Antenna Theory: Analysis and Design*, 3rd ed., Wiley, 2005:
  * Sec. 2.2.4 (field regions) and Sec. 4.4.2 (Eq. 4-53): the radiating near-field (Fresnel) region 0.62√(L³/λ) ≤ R < 2L²/λ, with
    L = transmit + receive size for a large receiver;
  * Sec. 12.10: GTD and caustics;
  * **Sec. 15.4.1 C–E (pp. 900–905):** aperture-distribution (GO) vs current-distribution (PO) methods; both
    accurate for the main beam and near minor lobes.
* C. Granet, "Designing Classical Offset Cassegrain or Gregorian Dual-Reflector Antennas from Combinations of
  Prescribed Geometric Parameters", *IEEE Antennas and Propagation Magazine* 44(3), June 2002, pp. 114–123.
  Closed form, Table 5 examples, PO patterns (Figs. 6b–9b) used to validate `po_dual`.
* W. V. T. Rusch and P. D. Potter, *Analysis of Reflector Antennas*, Academic Press, 1970: PO subreflector analysis
  (cited via Milligan's ref. 3; not read directly).
* G. Goubau and F. Schwering, "On the guided propagation of electromagnetic wave beams", *IRE Trans. AP*, 1961: the
  τ parameter used for the collection-efficiency bound.
* The Fresnel-number criterion for geometric-optics validity, N = a²/(λL) ≫ 1, is standard diffraction theory (for
  example J. W. Goodman, *Introduction to Fourier Optics*). It is quoted here, not taken from the local literature.

---

## Update, 8 October 2026: merge of the other PC's work, re-audit, requested runs

### Merge

The other PC's working tree (on 984acb9) was merged as branch `otherpc-oct`. It brought:

* the **wing-panel rectenna** (`rectenna_panels.py`, `docs/data/rectenna_area_assumptions.csv`, 12 panels, 25.56 m², ±17.58 m
  span; the default for altitude/slant cases);
* **plot export** with presentation styling (`plot_export.py`, mplhep "CMS", inferno);
* **STEP CAD export** (`cad.py`);
* phase-study and PO plotting scripts;
* GUI additions.

Conflicts:

* `fixed_focus` had been added on both sides. The other PC's version was kept; it also skips the move-axis
  calibration.
* `po_dual.py` kept this PC's version (moved sub, horn near-field source, exact near field) plus the other PC's NaN
  guard on the sub samples.
* Hard-coded `/home/...` paths in `validation/po_design_plots.py` and `po_gain_eirp.py` were made relative.

(That session's test count, 111, is out of date; see the Tests section of `CLAUDE.md`.)

### Re-audit of the new code

* **Panel rectenna: sound.**
  * Coverage is area-weighted (one uniform cell grid), and delivered power uses the exact panel areas.
  * The panels lie level in the horizontal plane. Dihedral and wing bending are deliberately **not** modelled, by
    instruction.
* **`validation/archive/superseded_drivers/phase_studies.py` (Phase 3 studies, now archived)** does **not** set `fixed_focus`, so its dual-reflector results
  use GO sub moves (Error 1). It also uses a 1400 m site, a **25–40 W/m²** band and an 80 % target, all different
  from the project's 1300 m / 25–35 W/m². The `P1FF` / `phase1_ff` block is defined twice; the second definition
  wins.
* `plot_export.py`, `cad.py` and the GUI changes are presentation and geometry code with no physics change.

### Requested results

Phase 1 results are vector PO with the conical TE11 horn's mouth field (LHCP), at the PO-optimised sub setting and
with the source capped at the stated power.

| Case | Result (PO) | Ray tracing for comparison |
|---|---|---|
| Offset Gregorian **0.5 m, 80 W, 10 m** | **2.8 %** in band (peak only 25.4 W/m² at 80 W) | 24 % |
| Offset Gregorian, **200 W, 20 m** (sweep 0.5–1.4 m → **0.7 m** optimal) | **92.0 %** in band at 200 W; sub trim 2.6 mm; LHCP, opposite hand −45 dB | 97 % |
| **The 0.7 m 200 W reflector at 80 W, 10 m** (transferability) | **47.5 %** in band; best sub move (41, −34) mm; a central > 35 W/m² core, the corners below 25 | — |

Phase 3 results use the wing-panel rectenna (level), 55–75 kft, a 2 km offset, an 80 % coverage target and the sub
fixed (fixed-focus GO + Fresnel, the validated regime).

| Assumptions | Best | Others (best dish) |
|---|---|---|
| Site 1300 m, band 25–35 W/m² (project) | **Offset Cassegrain 30 m, 121.7 kW** | Offset Gregorian 30 m 121.9 kW; Cassegrain 30 m 127.1 kW. At 35 m the offset Cassegrain misses 80 % (74.5 %) |
| Site 1400 m, band 25–40 W/m² (other PC) | **Offset Gregorian 35 m, 92.2 kW** | Cassegrain 35 m 95.1 kW; offset Cassegrain 35 m 96.4 kW |

The earlier "35 m, about 80 kW" result was for the 1 × 25.5 m strip. The wing panels span about 35 m, so the spot
must be wider. With the project's 25–35 W/m² band, a 30 m dish at about 122 kW is the best; the 35 m / about 92 kW
result needs the 25–40 W/m² band.

Commands:

```bash
python -m validation.phase1_dual_po designs/req_oct8/p1_80W_0.5m_10m 10
```

```bash
python -m validation.phase1_dual_po --power 80 designs/req_oct8/p1_200W_20m 10
```

```bash
python -m validation.request_plots phase1 <folder> <R> <dx_mm> <dz_mm> <horn_W> <tag>
```

```bash
python -m validation.request_plots phase3 <folder> <tag>
```

The Phase 3 runs use `python -m beamdesign ... --altitude 55000 ... 75000 --ground-offset 2 --offset-unit km
--distance-unit ft --site-altitude 1300 --objective min_power --target 80 --fixed-focus` (add `--band 25 40
--site-altitude 1400` for the other PC's assumptions).

Figures go to `report/figures/req_*.png` (gitignored):

* Phase 1: heat map, band map and centre cuts (x and y, ±);
* Phase 3: heat map and band map per altitude, plus span and chord cuts.
