# Refactor plan: one numerical core and one optimiser for every reflector type

Status: v2 — reviewed; §7 holds the binding review changes. Goal (user): "All reflectors should use the same numerical and calculation methods
and have access to one common optimiser / parameter sweeper." Executed by a coordinator + parallel local threads
(Claude Code Projects); tasks are sized for one thread each, with exclusive file ownership and test gates.

## 1. Current state

**Shared path.** `designer.design` (designer.py:169) builds (D, choice) jobs → `_eval_job` (122) → `_build` (16) →
`_module(spec).evaluate(...)` (132) → `power_need`; search stages 1–3 (205–259); `finalise` (362) re-runs
`evaluate(keep_profiles=True)` and `describe` and assembles design.json, with type branches (`D_long` 376, `describe`
signature for `cg` 378, `psi_main` 397–402, `spill` 404–408). Rectenna scoring is already shared:
`Rectenna.eval_values` (nearfield.py:352), `Rectenna.rank` (493).

| Type | Tracer / aperture field | Near field | Settings + search | Losses / η |
|---|---|---|---|---|
| offset | direct feed→dish projection on a 2-D grid (NAP 64, offset.py:61–111); CP squint as a phase tilt | `case_values` → `fresnel_map` (2-D) | feed slide from `slide_grid` (114), exhaustive 1-D (154–174); aim cy = R tan(squint) | own items (135–139); η from \|ΣA h²\|² |
| offset_fanbeam | copy of the offset field with an elliptical rim (133–171) | 2-D | the same slide loop, copied (259–279) | own items; η / geo.area |
| offset_gregorian / offset_cassegrain | full 3-D vector ray-tube trace through the moved sub, cloud-in-cell deposit (`_ray_arrays` 242, `aperture_field` 385); 6-number tilts, `sub_path`, `main_map`; pure-Python twin | 2-D (+ refine callable for multipath) | T = (dx, 0, dz); `sub_move_axis` (628) seeds a 33-point line; with `refine`, a 2-D grid + pattern search (740–773). **`refine` is off during the designer's search → the coarse-search miss (86 vs 59 kW)** | own items, PO diffraction option, surface map; η from `aperture_integral` (finer mesh) |
| cassegrain / cassegrain_vertex | `CassGeom.trace` meridional (69) → `axisym_rays` (common.py:72) radial weights, central blockage | radial Hankel: `density_profile` + `eval_profile` (`best_setting`, common.py:194) | `dz_sub` on `_dz_grid` (51 points), exhaustive | `_losses` (135), struts, `aperture_efficiency(rays)`; **f/D fixed 0.35 / 0.25** |
| cassegrain_shaped | own tabulated trace + `_trace_many` | radial | `cg._dz_grid` | own `_losses`; F_OVER_D 0.35; **sub sized by equal blockage (333) → 0.55 m at 35 m** |
| ring_focus | `RingFocus.trace` | radial | 17×9 grid (dz_sub, dz_feed) | own items |

**Divergences:** four tracers plus two direct integrators; two near-field paths (2-D Fresnel, radial J0); five
settings searches plus three more in validation/ (`slant_dense_scan.py:49–61`, `robust_design.retune` 50–65,
`fixed_sub_study`); three η computations; per-type loss lists; two row builders (`op_row` and inline dicts — the
writer prints columns **in row-key order**, writer.py:283); tolerance tools (`tolerance_study.setup/vals` 56–73) need
`geo.H` and `geo.aperture_field(T)` → offset duals only; `Spec.cases` (324) is altitudes × offsets with one heading
and `MAX_CASES` 60 (15, 205), so a 10 × 7 × heading envelope cannot be expressed; the horn input guide is fixed by
`circular_waveguide(f_over_fc=1.17)` (horn.py:445, via `horn_geometry` 733); goldens cover only OG, OC and cassegrain
(test_golden_designs.py:16–19).

## 2. Target architecture (minimal)

Three new modules — `core.py` (~250 lines), `search.py` (~200), `tolerance.py` (~250, mostly moved) — and one small
`adapter()` per geometry module. Nothing in `common.py` or `nearfield.py` is rewritten; the core wraps it.

### (a) Geometry adapter (one per type, in its module)

```python
# <module>.adapter(spec, geo, fp, info) -> core.Adapter
class Adapter:                       # plain base class with defaults, no ABCs
    kind: str                        # "planar" | "axisym"
    axes: list                       # [(name, row_key, lo_m, hi_m)], e.g. ("dz_sub", "dz_sub_mm", lo, hi)
    D: float
    budget: dict; lossf: float; eta: float; summary: dict
    def field(self, s, n=None)       # -> Field, or None if s is infeasible
    def seeds(self, cases, refine)   # the type's CURRENT coarse set, same order (golden equality)
    def steps(self)                  # pattern-search steps ([] = none)
    def centre(self, case)           # (cx, cy): H for offsets, R tan(squint) aim, 0 for axisym
    def extras(self, case, s, field, ev)   # clear_of_beams, squint_walk_mm, ...
    def to_settings(self, s)         # row dict in the existing key order
```

The OG adapter's axes are (along, across) in the walk-free frame, mapped to (dx, dz); tolerance studies may add dy and
tilts through the 6-number T.

**Field contract** (core.py), wrapping existing functions:
* `PlanarField(f=(xs, ys, A, h), cx, cy, refine)`: `score(rect, spec, case, lossf, D)` = case_values → planar_guard →
  eval_values → rank (og.py:726–731); `beam`, `map`, `integral`, `shifted(dx, dy)` (pointing), `with_path(path)`.
* `AxisymField(rays)`: `score` = the `best_setting` body (common.py:201–211); `beam`/`map`; **`to_grid(n)`** rasterises
  the radial field (with the central blockage) onto the 2-D grid for perturbation studies.

### (b) Shared physics core

`core.evaluate(ad, spec, cases, keep_profiles, refine, search=None)`: score every seed at every case (drop the
field), best per case with strict `>` (ties go to the first seed, as now), optional `search.refine`, build rows
(case fields + inband/source/rectenna/s_min/s_max, then settings, then extras, then panels; key order per type as
today), beam/map with `keep_profiles`. Returns today's dict (`mean, rows, eta, diff, extra, budget, **summary`). Each
module's `evaluate()` becomes a 2-line wrapper, so validation scripts and tests keep working; public tracers stay
public (`CassGeom.trace`, `axisym_rays`, `OffsetGregorian.aperture_field` — the Goldstone and NASA benchmarks use them).
Loss items move unchanged into the adapters; η in one place (`Field.integral()`, OG overrides with its finer mesh).

### (c) Envelope / case builder (spec.py)

New optional lists `slant_ranges_m`, `slant_angles_deg`, `rectenna_headings_deg`; with `geometry="slant"`, `cases()`
builds altitude = site + R cos ψ, offset = R sin ψ, φ per case (the slant_dense_scan.py:45–47 construction). The
60-case cap does not apply to the envelope; per-list limits stay; `Case.label` gains the heading. The old path is
unchanged.

### (d) One optimiser / sweeper (search.py)

* `refine(ad, case, start, scored, objective)`: N-D pattern search generalised from og.py:762–773.
* `dense(ad, case, ...)`: fine scan over the axis bounds, then refine (slant_dense_scan generalised).
* Objectives: `rank` (default), `least_power` and `cost` (moved from tolerance_study.py:76–102), `robust(delta_db)`
  (wraps `robust.score`).
* Bounded field cache keyed by rounded settings.
* `sweep(spec, D, choice, grid, workers)` over Spec fields / choice indices (reuses `designer._run`).
* Spec `settings_search: "coarse" | "refine" | "dense"`; default `"coarse"` (goldens hold); the designer re-scores its
  finalists with the chosen mode.

**tolerance.py** (type-agnostic): `random_surface`, `zernike`, `spectral_field`, `tols`, `spot_centroid` moved from
validation/tolerance_study.py + `run(design, perturbations, n, seed)`; pointing via `Field.shifted`; surfaces via
`with_path` (axisym through `to_grid`); sub moves via `ad.axes` (+ extra axes the adapter declares). Includes the
**best-fit tilt/defocus removal** (TOLERANCES review). The validation scripts become thin callers.

### (e) Results

`finalise`/`describe` stay (HFSS sheets are type-specific); the designer branches read adapter attributes. design.json
keys and row order unchanged; a new optional `settings_search` block is additive. Physics options (default `None`,
no change unless set): `horn_input_radius_m` (through `horn.use` into `circular_waveguide`), `main_f_over_d`
(cassegrain, vertex, shaped, ring), `sub_diameter_m` (raised and shaped).

## 3. Migration strategy and gates

Strangler: build the core beside the old code, port one type at a time; each module's `evaluate` keeps its
signature until its last caller is gone; duplicated loops are deleted in the task that ports their type.

* **Pure refactor:** goldens at REL 1e-5, `inband_pct` exact, settings (mm) exact, **row key order exact** (new
  row-schema golden). Expected bit-identical; any difference blocks the merge until explained. Run numpy and
  `BEAMDESIGN_PURE_PYTHON=1` on one small golden.
* **Algorithm improvements** (finalist re-score, refine/dense): on every golden the required power may not rise by
  more than 0.01 %; it may fall. Goldens updated with `--update`, each change recorded with before/after and the reason
  in `report/REFACTOR_CHANGES.md` (the only place golden changes are explained).
* **Radial vs grid** (axisym `to_grid`): rms density difference ≤ 0.5 %, least power within 1 %, in-band within ±1
  cell — a test, not the default.
* **Physics options:** default `None` gives no change; each option gets its own golden.
* `tests/test_external_benchmarks.py` passes unchanged at every merge.
* Slow goldens: threads run `pytest tests/test_golden_designs.py -k <type>`; the coordinator runs the full suite in the
  background at each wave merge.

## 4. Task breakdown

Before Wave 1 the coordinator freezes the Adapter/Field interface (§2a) in `core.py` docstrings, so T1 and T4 can run
in parallel.

| # | Task | Owns (exclusive) | Depends | Acceptance | Effort |
|---|---|---|---|---|---|
| T0 | Safety net: goldens for every type (from existing designs: `phase1_final_1m_5-25m_200W/{offset,ring_focus,cassegrain_vertex}`, `v4_phase1_1m_5-25m_200W/cassegrain_shaped`, `v4_phase2_1x5m_160m_ground/offset_fanbeam` (covers multipath), `compare35_newphysics/ring_focus`); ordered row-key schema per type; runtime baseline | tests/test_golden_designs.py, tests/golden_designs.json | — | passes twice (deterministic); suite green | 0.5 d |
| T1 | core.py: Adapter base, PlanarField/AxisymField, `evaluate`, row builder, `search=` hook | beamdesign/core.py, tests/test_core.py | T0 | a fake adapter reproduces `best_setting` and the offset loop exactly | 1 d |
| T3a | Spec: envelope lists, `settings_search`, `horn_input_radius_m`, `main_f_over_d`, `sub_diameter_m` (fields + validation); envelope `cases()`; `Case.label` | beamdesign/spec.py, tests/test_spec_envelope.py | T0 | 10 × 7 × 2 = 140 cases validate; old specs unchanged | 0.5 d |
| T4 | search.py: refine, dense, objectives, cache, sweep | beamdesign/search.py, tests/test_search.py | T1 interface | finds a narrow valley the coarse grid misses on a synthetic landscape; refine never worse than its start | 1 d |
| T2a | offset + fanbeam adapters; delete the duplicated loop | geometries/offset.py, offset_fanbeam.py | T1 | goldens and key order exact | 0.5 d |
| T2b | OG/OC adapter (walk-free axes, seeds, steps, clear_of_beams, surface map, PO diffraction) | geometries/offset_gregorian.py | T1 | 3 OG/OC goldens exact; test_tolerance_hooks green | 1.5 d |
| T2c | cassegrain/vertex + shaped adapters | geometries/cassegrain.py, cassegrain_shaped.py | T1 | goldens exact; Goldstone green | 0.75 d |
| T2d | ring_focus adapter (2 axes, fixed_feed) | geometries/ring_focus.py | T1 | goldens exact | 0.5 d |
| T5 | tolerance.py (moved + best-fit removal), axisym `to_grid`; tolerance_study/fixed_sub_study become thin callers | beamdesign/tolerance.py, validation/tolerance_study.py, validation/fixed_sub_study.py, tests/test_tolerance_lib.py | T1, T2b (T2c for axisym) | same seed: reduced-N tolerance JSON on compare35 OC matches pre-refactor to 1e-6 (best-fit removal off); grid-vs-radial gate on the 35 m cassegrain | 1.5 d |
| T6 | designer: adapter-driven `finalise`, `settings_search` hook, finalist re-score | beamdesign/designer.py | T2a–d, T4, T3a | default: goldens exact; `"dense"`: slant 15–17 km powers ≤ designs/slant_scan/dense.json + 1 % | 1 d |
| T3b | physics options wired (horn guide, f/D, sub diameter) | horn.py, cassegrain.py, cassegrain_shaped.py, ring_focus.py | T2c, T2d, T3a | defaults unchanged; new goldens: WC175 horn, 35 m shaped with a larger sub | 1 d |
| T7 | port `slant_dense_scan.py`, `robust_design.py`; 70-case envelope for OC **and** cassegrain (type-agnostic proof) | those scripts, validation/envelope_study.py | T4, T5, T6 | dense.json reproduced to 1 %; axisym run completes | 1 d |
| T9 | GUI: envelope lists, settings_search; GUI case limit | gui/server.py, gui/static/app.js | T3a, T6 | test_gui green; old design.json load | 1 d |
| T10 | REFACTOR_CHANGES.md, README/BENCHMARKS notes | report/, README.md | all | every golden update listed with its reason | 0.25 d |

**Waves** (no file conflicts within a wave): W0 T0 · W1 T1, T3a, T4 · W2 T2a, T2b, T2c, T2d, then T5 after T2b ·
W3 T6, T3b (after T2c/T2d) · W4 T7, T9, T10. Critical path T0 → T1 → T2b → T6 → T7, about 6 working days plus test
runtime.

## 5. Risks

* Exact equivalence is fragile at: tie-breaking (seed order, strict `>`), the OG walk-free axis calibration (depends
  on the case ranges, og.py:717 — an envelope changes it), the offset "not aimed" recompute, row key order.
* Pickling: only (spec_dict, D, choice) crosses process boundaries.
* Validation scripts key rows by `round(range_m, 1)`; with several headings per range these collide → key by case
  index/label.
* Envelope runtime/memory: stream fields; dense/robust modes only for finalists by default.
* GUI mirrors MAX_CASES (server.py:680).
* Axisymmetric tracers cannot represent lateral sub moves/tilts; pointing and surface go through `to_grid`, lateral
  sub tolerances do not (see open question 3).
* Forcing `sub_diameter_m` can make a shaped design infeasible (cassegrain_shaped.py:338): report, do not clamp.

## 6. Decisions

Answered: the 44.418 mm WC175 guide is the **diameter** (user: "a 44.418mm diameter circular waveguide").

Open, with the default the threads will use unless the user says otherwise:
1. **Axisymmetric near field**: keep the radial Hankel (the exact, fast form of the same Fresnel integral) as the
   default and use the 2-D grid only for perturbations — *default*; or score axisymmetric types on the 2-D grid
   always (literally one method; goldens move ~0.1–1 %, slower).
2. **Default `settings_search`**: stay `"coarse"` until T6, then switch to `"refine"` with a documented golden update —
   *default*.
3. **Lateral sub tolerance for on-axis Cassegrains**: follow-up task (build the on-axis Cassegrain as
   `OffsetGregorian(sigma=-1, H=0, β=0)` with a blockage mask, gated against `CassGeom` to 0.1 %) — *deferred*.

## 7. Review (v1 → v2): binding changes

An independent review (code spot-checks; the goldens T0 needs all re-evaluate cleanly and fast: offset 0.4 s,
vertex 0.7 s, ring 1.6 s, shaped 3.1 s, fanbeam 0.2 s, OC 12 s) approved the plan with the changes below. Where this
section and §1–6 disagree, **this section wins**.

**Goal coverage (user: same numerical methods AND one optimiser for every type)**
* **One scoring contract.** `Field.values(case, points)` + `Field.guard(case)` feed one `eval_values` call for every
  type. `AxisymField` evaluates `density_profile` at the exact cell radii and at the planar guard points (the Hankel
  transform stays as the exact evaluator; no profile interpolation, no separate `axisym_guard`).
* **One loss function.** Common items (horn ohmic, Ruze, Table 8-4 diffraction, Eq. 8-30 mismatch) built once;
  adapters add only type-specific items (struts, blockage). One η path (`Field.integral`; OG may keep its finer mesh
  as a resolution parameter, not a separate method).
* These move the axisymmetric goldens slightly → new task **T2e** (after T2c/T2d): unify scoring/losses/η, documented
  golden update in REFACTOR_CHANGES.md.
* **One outer search.** New task **T8** (after T6): `Adapter.choice_space()` and one generic design search replacing
  designer stages 1–3 (stage-2 hooks, OG-only stages, `og.geometry_variants`, cassegrain `prefilter`). `sweep` uses it.
* PO sub-diffraction stays an OG option for now (documented as a known exception); a type-agnostic PO hook is a
  follow-up.

**Blockers fixed**
1. **T0 goldens**: add the multipath designs `designs/v4_phase2_1x5m_160m_ground_reflection_3m_mounts/{offset_fanbeam,
   cassegrain}` (the v4_phase2 fanbeam listed in §4 has `multipath=False`); OG/OC also with `refine=False` (the sizing
   path); a finalise-level golden on two fast designs (offset, vertex): rows incl. settings and key order, beam/map,
   HFSS variables, design.json keys (minus timestamps). T0 also generates the **T5 tolerance baseline** on the base
   branch and force-adds it under `tests/` (validation/*.json is gitignored).
2. **OG pattern search** (first-improvement, `best` updated inside the 8-neighbour loop) moves verbatim into core.py
   in **T1** as `core.pattern_search`; T4 generalises it with a test that it is identical on the OG golden.
3. **T6 dense gate** uses the `least_power` objective (as dense.json does) — or regenerates dense.json under `rank`;
   state which.

**Majors fixed**
* **T3b scope**: `horn_geometry(fp)` without `wg=` is called in every module's `describe` and in designer.py:61/339,
  and `feed()`'s cache key (horn.py:427) lacks the guide radius → carry the guide radius on the FeedPattern / in the
  cache key; T3b runs **after T6** and owns horn.py plus the `describe` call sites (offset, OG, cassegrain, shaped,
  ring) and the designer.py lines.
* **Gate command**: the goldens are subTests of one method, so `-k <type>` cannot select a type. Every thread runs
  the whole golden file (~22–27 s); the full suite (~336 s) is for the coordinator only.

**Minors adopted**
* Paths: `beamdesign/gui/server.py`, `beamdesign/gui/static/app.js` (60-case limit hard-coded at app.js:631, :969).
* `tests/golden_designs.json` has **one writer: the coordinator**; threads put proposed entries in
  REFACTOR_CHANGES.md.
* Add an import-and-smoke check of the 42 validation scripts and 7 test files that call `.evaluate`,
  `aperture_field`, `cases_for` or `designer._*` (part of T10); CLAUDE.md updated in T10.
* The objective API supports constrained objectives (`robust_design.retune`: most margin subject to power ≤ budget).
* Ring focus: keep its adapter (all types share the core) but drop its f/D physics option (out of scope per CLAUDE.md).
* design.json changes are **additive** (new spec keys), not "unchanged".
* Rename the aperture upsampler `PlanarField.upsample` (not `refine`, which is the search).
* Interface freeze = committed `core.py` stubs + `tests/test_core.py` with a fake adapter before W1, not only
  docstrings.
* Thread tests run with `workers=1` (12 shared cores).

**Revised waves**: W0 T0 · W1 T1 (incl. pattern_search, stubs first), T3a, T4 · W2 T2a, T2b, T2c, T2d, then T5 after
T2b · W2.5 T2e · W3 T6 · W3.5 T3b, T8 · W4 T7, T9, T10.
