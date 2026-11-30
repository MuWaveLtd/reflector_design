# GUI critical review and fix plan (2026-10-19)

Five read-only reviews of `beamdesign/gui` (server.py, app.js, equations.js, style.css): physics, PyPO and backend,
tolerancing, usability (workflows driven live on a scratch root), UI polish and accessibility. Tests at review time:
`tests/test_gui.py` 18 passed. Effort: S < 1 h, M ≈ half a day, L ≈ 1–2 days.

## P0 Correctness and bugs (do first, about 1 day)

| # | Issue | Where | Fix | Effort |
|---|---|---|---|---|
| 1 | **Frequency is 5.79 GHz everywhere** (GUI default, every saved design, the 15–30 km CSVs); the project decision is 5.8 GHz | app.js:636, equations.js:234, HANDOFF_README | Default 5.8e9; re-run the Phase 3 15–30 km design and CSVs and the Phase 1 replica at 5.8 GHz (λ changes 0.17 %, so results move < 1 %) | S + re-runs |
| 2 | **Full-scale Phase 3 PyPO can be started** (219 h estimate, one confirm dialog); results only written at the end | app.js:2615, server.py:1007, pypo_link.py:446-451 | `MAX_PYPO_S` (12 h): 409 with "infeasible at full scale, package PO agrees 1–2 % (PYPO_ASSESSMENT.md)"; write results after each case; allow running one case / the worst case | M |
| 3 | **Stale PyPO results shown as current** | server.py:700 | Store a hash of design.json in results.json; flag "results predate the design" (mtime fails: rename touches design.json) | S |
| 4 | Clicking a case row during a run doubles the 2 s polling loop each time (3.5 MB per poll at 16 cases) | app.js:2633, 2639 | One timer per box; `results=0` while running | S |
| 5 | Cancel can be lost (status overwritten to running); a delete-cancel can recreate `<design>/pypo` | server.py:551-556 | Check `cancelled` under the lock before setting running | S |
| 6 | Orphaned PyPO children after a hard server kill (can run for days) | server.py:417, 554 | Child exits when its parent dies (`parent_process().is_alive()` in `_cancel_watch`) | S |
| 7 | Two PyPO jobs each take all cores, so both run at half speed and the estimate is 2× off; CAD export shares `CAD_LOCK` and blocks the PyPO tab | server.py:470, 526, 695; pypo_link.py:32 | One PyPO job at a time; a separate `PYPO_LOCK`; unique tmp names for geometry.json | S |
| 8 | `/api/pypo` 500s on an old design.json and blanks the tab | server.py:696 | Catch, return `supported=False, reason` | S |
| 9 | One failed status poll marks a running job "lost contact" for good | app.js:548 | Give up after 5 consecutive failures | S |
| 10 | CAD (STEP) offered for antennas it cannot export (incl. Phase 3 offset Cassegrain); the panel prints "null" | app.js:2575-2579, cad.py:16 | Hide/disable when unsupported, display names; `.filter(Boolean)` | S |
| 11 | Help text has the near-field gain backwards ("below G_ff") | equations.js:220 | "Focused at R, G(R) can exceed the far-field gain at that setting; they converge beyond 2D²/λ" | S |
| 12 | Job cards overflow the sidebar and cover the page at ~800 px; 3-D canvas causes horizontal scroll on mobile | style.css:182; app.js:2712 | `.job{min-width:0}`; `.viewer3d{max-width:100%}`, size from content width | S |

## P1 Physics the GUI should show (about 1.5 days)

| # | Issue | Fix | Effort |
|---|---|---|---|
| 13 | No 85 kW source cap: the 15–30 km design needs 117 kW unflagged | `source_cap_w` (85 kW): warn badge on the headline KPI, dashed line on the power chart | S |
| 14 | New-design defaults are the infeasible 25–35 W/m², 90 %, 0.94 dB, 200 W single dish | "Phase 3" and "Phase 1" presets (35 m offset Cassegrain 25–40/80 %/0.75 dB; 2 m replica at 51–71 m/0.94 dB); note by the band fields that 25–35 is infeasible | M |
| 15 | Feed-line text describes Phase 1 only (0.94 dB) | Hint and help: "Phase 3 0.75 dB (FEED_LINE.md), Phase 1 0.94 dB incl. circulators" (spec default stays) | S |
| 16 | PyPO/design disagreement never reaches Overview (e.g. 97.8 % design vs 68 % PO at 25 m on a Phase 1 single) | Overview callout "PyPO worst case X %" when results exist | S |
| 17 | Per-case beam steer from the sub move not shown (2.5 m / 0.01° at 15 km; pointing budget 0.0025°) | Export spot-centroid shift / R per case; Operating-table column | M |
| 18 | GO used silently for small moved subs (Phase 1 replica sub ≈ 4 λ) | Designer warning below ~10 λ: "GO coverage unreliable, run the PyPO check" | S |
| 19 | Surface maps invisible; "Main surface rms" means residual rms when a map is set | Read-only map line on the Losses tab; relabel rms | S |
| 20 | Help/callout text out of date: hot-spot 1.5× vs guard 1.25×, best-coverage-only wording, "Source → aperture" total omits spill/taper, far-field text for 0.8–1 m dishes, focus text Gregorian-only, "good coverage" hard-coded 80 % | Text and threshold edits in equations.js / app.js:1914, 1934, 2408 | S |
| 21 | Altitudes shown in kft for a run typed in km | Display in the input unit (or km beside kft) | S |
| 22 | No pass/fail per case in best-coverage mode | Optional "pass at ≥ X %" field ticks the In-band column | S |

## P2 Tolerances in the GUI (about 3 days)

| # | Item | Fix | Effort |
|---|---|---|---|
| 23 | **Method first:** structure-scale random maps keep tilt and defocus that the pointing loop and sub refocus remove (pessimistic) | Least-squares removal of piston/tilt/defocus over the aperture in `tolerance_study.random_surface` and the combined MC; re-run TOLERANCES.md §1/§5 | M + re-run |
| 24 | Hard-coded cap, allocation, N, kft labels in tolerance_study | Arguments defaulting from the spec | S |
| 25 | **Tolerances tab + background job** (kind `tolerance`, like `pypo`) | Reuse `tolerance_study.main` → `<design>/tolerances.json` (~7 min per case); per-case pointing and sub x/y/z/tilt tolerances, Ruze vs MC chart, combined P(OK) with its ±3–5 % sampling error, p90 kW vs cap; stale flag; refuse (or route to PO) for subs < ~30 λ | L |
| 26 | Fixed vs moved sub panel (~15 s, synchronous) | `fixed_sub_study` returns its scan; chart kW vs distance, moved vs best fixed, cap line | M |
| 27 | Surface-map input | CSV upload saved inside the design folder only (no browser-supplied paths), Zernike {mode: rms} fields, as evaluate overrides | M |
| 28 | 3-D view always at the nominal sub position | Case selector passing that case's T to `pypo_link.geometry` | S |

Caveats to print with every tolerance result: as-designed geometry and settings only; least-power settings sit
exactly on the target; refocus/fixed-sub figures are upper bounds while the sub-move search can miss narrow valleys
(HANDOFF §6 item 3); GO only.

## P3 UI polish and accessibility (about 1 day)

* Design/PyPO heatmap pair: one shared colour scale (app.js:2126).
* Band edges: halo stroke and caption "Outlined lines = band edges" (wrong in dark mode, invisible on dark inferno).
* Contrast: white on accent 4.4:1 / 3.6:1, swatch glyphs ~1.8:1, min-power cell text ~2.5:1, input borders 1.4:1.
* `prefers-reduced-motion` block; red/green band colours → orange/blue or hatch.
* Number formatting: thousands separators, one percentage format, typographic minus.
* PyPO tab spinner; tab-switch loading feedback; horizontal colour scale on mobile; hide the tab-strip scrollbar.
* ARIA: slider `aria-valuetext`, `aria-pressed` on view buttons, focusable charts, theme-button label, checkbox
  labelled "on", source power label.
* 3-D: rays drawn over surfaces (depth-sort or alpha), full key list in the hint, ResizeObserver leak.
* Jargon: glossary popover; readable names instead of raw keys in warnings ("sub_move_axis_deg").
* Small: "1 designs", "×τ floor: n/a", stale job cards after delete, Run landing on another design, `.lo` used
  for "too high".
* CSS: duplicate rules (style.css 194/217/511, 404/407, 166/347/498, 339/556, 519/521, dark tokens twice), unused
  `.eq-block` / `.muted-box`, needless `!important`, hard-coded colours in app.js.

## Tests to add (with P0/P2)

A dual through `/api/pypo`; the infeasible-size refusal; stale-result flag; cancel race; `_auto_pypo` hand-off; old
results.json without `row`; tolerance job round trip with a fake `tolerance_study.main`.

## Checked and correct

Horn power from source and line loss, τ floor, level-plane density and map scaling, polarisation handedness (RHCP horn
single, LHCP duals) in GUI, PyPO and package PO, PyPO case pairing and scaling, path whitelisting, 127.0.0.1 binding
and Host check, delete stops a running PyPO check, inline validation messages, jobs surviving reload, ARIA tablist,
inferno colour maps.
