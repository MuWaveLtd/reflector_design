# Phase 3 architecture trade study: plan (v3, after review)

Goal: rank Phase 3 antenna architectures on **dish type, horn option and focusing method**, including **pointing
sensitivity and surface tolerance**, with the design tool (GO aperture field + Fresnel; PO/PyPO checks), so that only
the top 2–3 go to HFSS. Out of scope: beam waveguide, the source (except as a cap), the axisymmetric Gregorian and the
ring focus (user decisions).

Review: two passes by an independent reviewer (v1, v2). All blockers and majors are addressed below; the changes from
v2 are marked **[R]**.

## 1. Fixed requirements and interface assumptions

| Item | Value |
|---|---|
| Frequency, polarisation | 5.8 GHz, LHCP; **set explicitly** in every spec (the spec default is not 5.8 GHz / 0.75 dB) **[R]** |
| Coverage metric | ≥ 80 % of the 12-panel wing in 25–40 W/m² incident, level wing |
| Envelope | 15–24 km (1 km) × slant 0–30° from vertical (5°) = 70 cases; built **one Spec per case** by the runner (the designer's case product and 60-case limit cannot express it) **[R]** |
| Wing orientation | span along and across the slant direction, **both for every design** (offset spots are not round) **[R]** |
| Power cap | 85 kW source |
| Feed line | 0.75 dB |
| Feed | horn and waveguide fixed to the reflectors; only the sub moves |
| Horn input | 44.418 mm guide, **wired into the spec** (the designer currently uses 35.4 mm) **[R]** |
| Surfaces (nominal) | main 0.5 mm, sub 0.3 mm rms |
| Dish | 35 m for all; ±5 m check on the winner |

## 2. Design space

**Dishes** — run in this order **[R]**:

| Key | Type | Notes |
|---|---|---|
| `offset_cassegrain` | offset Cassegrain | baseline |
| `offset_gregorian` | offset Gregorian | |
| `cassegrain` | axisymmetric Cassegrain | **f/D swept 0.30–0.45 and sub size (equal-blockage, Kildal, 2–4 m)**, so it is searched as widely as the offset types **[R]** |
| `cassegrain_shaped` | dual-shaped Cassegrain (existing aperture family) | **sub size made a design variable** (Kildal and 2–4 m): the code's equal-blockage sizing gives a 0.55 m (~11 λ) sub at 35 m, where GO shaping is not valid **[R]** |
| `cassegrain_custom` | custom dual-shaped Cassegrain (aperture amplitude + phase for near-field coverage) | **only if** the properly sized `cassegrain_shaped` shows shaping helps **[R]** |

**Horns**: H1 conical, H2 dual-mode (analytic in screening; full-wave for finalists); H3 corrugated optional. The
designer's horn search picks with its coarse sub search, so its **top 3 horns are re-scored with the dense search** **[R]**.

**Focusing** — all **post-processing of one (sub setting × 70 cases) power matrix** per (dish, horn) **[R]**:

| Key | Method | From the matrix |
|---|---|---|
| F2 | free sub move per case | minimum per case |
| F1 | hexapod: ±50 mm around one park setting | best park, worst case of the best setting within the stroke |
| F0 | fixed | the setting with the smallest worst case |
| F3 | shaped types: axial sub shift | as F2/F1/F0 with axial settings |

Offset settings: dense line scan + 2-D refine (`slant_dense_scan.py`). Axisymmetric settings: axial grid **widened
to ±300 mm** (it is −41…+62 mm now, which makes F1 ≈ F2 by construction); optima on a grid edge are flagged **[R]**.

## 3. Metrics

1. **Source power** over the 70 cases, both wing orientations: worst case (ranking key), the full map, margin to
   85 kW, and **the feasible region** (cases under the cap) — the current baseline already needs 88.6 kW at
   24 km / 30°, so "worst case" alone does not separate designs **[R]**.
2. **Short range** (15–17 km) worst power per focusing method — where focusing differs **[R]**.
3. **Coverage reachable at the cap** in infeasible cases.
4. **Pointing**: least power that keeps 80 % for **any** offset ≤ 5 mdeg (8 directions × 2.5 / 5 mdeg, worst
   direction), in the **beam frame**, scored at the robust setting (`robust.score` ±0.25 dB), not the least-power
   optimum; on 6 cases (15/20/24 km × 0°/30°) **[R]**.
5. **Surface**: 10-map Monte Carlo at 1 mm (correlation 0.5 m and 8 m, **best-fit tilt removed, defocus removed where
   the focusing corrects it**), and Zernike defocus / coma / astigmatism at 1 mm; **common basis: axial-only refocus
   for every type**, with the offset types' lateral-refocus result as a separate column. Plain Ruze is reported as a
   formula, not a discriminator **[R]**. Result: allowable main-surface rms per design.
6. **Actuator**: stroke (mm) and beam steer per move.
7. **Physical / safety**: blockage, sub size in λ, horn size, envelope; **spillover / feed power off the main,
   first sidelobe level, power outside the wing** (for later safety work) **[R]**.

Pointing and surface are pass/fail against the allocations (0.005°, ~1 mm) and reported as numbers; a failing design
is flagged, not ranked silently.

## 4. Code work (in order)

1. **Axisymmetric 2-D adapter** **[R]**: map an axisymmetric design's ray weights (r, A·e^{jΦ}, blockage hole, H = 0)
   onto the `(xs, ys, A, h)` aperture grid, so `case_values`, `fresnel_map`, the dense search, pointing, Monte Carlo
   and Zernike code run unchanged for every type. Test: 2-D Fresnel vs `density_profile` within 1 % at 3 cases; and
   the axisymmetric vs offset slant projection agree at one common case.
2. **Dense search as a function** with a bounded field cache (the current one reaches ~1 GB per process) **[R]**;
   the settings × cases matrix; F0/F1/F2/F3 extraction.
3. **Spec plumbing**: input-guide radius; shaped sub size; axisymmetric f/D and sub-size sweep; widened axial grid.
4. **Tolerance fix**: best-fit tilt/defocus removal in `tolerance_study`; pointing over 8 directions at the robust
   setting.
5. **Trade runner** `validation/trade_study.py` → `designs/trade/<key>/`, `summary.json`.
6. **Custom shaped** (only after step 7 shows shaping helps): C → C − δ(r) in the synthesis, δ = c₄x⁴ + c₆x⁶ (no
   quadratic: that is the sub's defocus), optimised jointly with the per-case dz. Tests: δ = 0 reproduces
   `cassegrain_shaped`; traced path vs target within λ/200 for c₄ = ±1, ±3 λ; ray density vs P(r) within 1 %; pure
   quadratic δ equals a reference dz move; fold / K ≤ 0 guards fire.
7. **Decision page** (artifact).

## 5. Runs and runtime

* ~8 dense scans (4 dishes × 2 horns, plus the re-scored horns) × ~10 min, plus ~6 min of tolerance work per design;
  6–8 parallel workers (12 cores, 34 GB) → **≈ 2–3 h wall** for screening.
* Sensitivity on the top designs: surface 0.5 / 1.0 mm, target 75 / 85 %, 18–24 km vs 15–24 km.
* Finalists: full-wave horn, PO check (offset: `po_dual`; **axisymmetric: a body-of-revolution PO of the sub or an
  HFSS SBR+/PO gate before it counts as validated** **[R]**), full tolerance study, band check, HFSS build sheets.

## 6. Risks and limits

* Axisymmetric designs have no PO check yet (item above); their subs are 10–30 λ.
* A radially symmetric aperture cannot follow the long, thin wing: expect modest gains from custom shaping.
* The horn search grid may bound the optimum (axisymmetric defaults: S {0.08, 0.12, 0.20}, cone {26, 32, 38}°); widen
  it if a winner sits on an edge.
* Pointing and surface are screened on 6 cases; finalists get the full study.

## 7. Effort and order

Code 1–5 + tests ≈ 2 days; screening ≈ 2–3 h; sensitivity ≈ 2 h; custom shaped (if pursued) ≈ 1–2 days + ≈ 1 h per
horn of optimisation; then the decision page and the finalists.

## 8. Decisions for the user

1. **The 30° slant at 24 km is already over the cap** for the baseline (88.6 kW). Should the ranking key be the worst
   case over the full envelope (designs may all "fail" at the corner), or the feasible region (the largest part of the
   envelope under 85 kW)? Proposed: report both, rank on the feasible region, then worst-case power.
2. May the dish diameter vary (beyond the ±5 m check)?
3. Include the corrugated horn (H3) from the start?
4. `offset_fanbeam` (same wing, elongated beam) — the reviewer argues it fits; include or keep out?
