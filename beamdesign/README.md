# beamdesign

Design a power-beaming reflector antenna from four inputs, **power, frequency, propagation distance(s) and antenna
type**, and get everything needed to build and check it in HFSS:

* HFSS design variables and equation-based curves or surfaces, with correct unit handling (`_t*1mm`)
* horn dimensions in mm and inches
* Ansys Antenna Toolkit inputs (Cassegrain types)
* focus settings and source power for each distance
* expected performance and power-density profiles
* antenna gain and beamwidth at every distance: far-field gain at that focus setting, the range gain
  4πR²·S_peak/P_horn, and the −3/−10 dB spot widths over the rectenna (m and deg); written to
  `beam_table.csv`, the build sheet and each operating row's `beam` record

It needs Python 3.10+ with numpy (2.x), scipy and numba; matplotlib/mplhep (PNG export) and cadquery (STEP
export) are optional extras. Install with `pip install -e .[dev]`.

## Install / run

```bash
pip install .                         # from the repository root (or just run in place)
beamdesign --power 200 --freq 5.79GHz --distance 5 10 15 20 25 --antenna offset --workers 4 --out my_design
# or
python -m beamdesign --power 200 --freq 5.79GHz --distance 25 --antenna cassegrain_vertex --dish 1.0 --max-horn-length 0.13
```

```python
from beamdesign import Spec, design, write
d = design(Spec(power_w=200, freq_hz=5.79e9, distances_m=[5, 15, 25], antenna="offset_gregorian", workers=4))
write(d, "my_design")          # HFSS_BUILD.md, design.json, operating_table.csv, beam_table.csv, hfss_variables.csv, ...
print(d["toolkit"], d["horn"]["flare_length"], d["operating"])
```

## Margins of a saved design

```bash
python -m beamdesign margins <design folder> [--delta 0.25] [--mdeg 2.5 5] [--sub-mm 1 3] [--settings saved|robust]
```

For every operating case: the knife-edge least source power, the power that holds the coverage target for any ±δ dB
common level error, the robust (fixed-cell) power and margin (`robust.score`), the power that still holds it with a
pointing error up to each mdeg (8 directions, beam frame) or the sub off by ±mm along each focus axis on top of the
level error, and a coverage-vs-power curve. `--settings robust` first searches each case's robust focus setting
(the TS2 search, `tolerance.operating_settings`; minutes per case on a 35 m design). Writes `margins.json` into the
design folder; the GUI's **Margins** section (Performance tab) runs the same analysis in the background and shows it.

## Power flow (Sankey) of a saved design

```bash
python -m beamdesign sankey <design folder> [--case N | --all] [--out DIR] [--json]
```

Draws where the source power goes for each operating case: feed line, the Milligan antenna loss budget, the
atmosphere (slant designs with a zenith loss), the power that misses the rectenna and the power on it, split into
below / in / above the density band. Every number is the saved design's (the band split re-scores the design's own
cells). Spillover and taper are part of the design's aperture field, so they appear as power that misses the
rectenna. Writes `sankey_case<N>.png` (and the numbers as JSON with `--json`) to `<folder>/plots/`. The GUI's
**Power flow** on the Overview tab shows the same diagram.

## GUI: Beamdesign Studio

```bash
python -m beamdesign.gui              # or: beamdesign-gui   (opens http://127.0.0.1:8765/ in your browser)
python -m beamdesign.gui --root C:\path\to\reflector_design --port 8800 --no-browser
eflector_design --port 8800 --no-browser
```

It's a local web app using only the Python standard library. It listens on 127.0.0.1 only and needs no internet.

**Plot export:** install `pip install .[plots]` to enable the **Export PNG** button beside each design-page chart.
Each click saves only that chart as a 300 dpi mplhep-styled image under the design's `plots/` folder and downloads it.
The continuous rectenna heatmap uses an inferno colour ramp; categorical in-band mode retains its three status colours.

* **New design:**
  * Source: power (accepts `200`, `50k`, `1.5M`, `1e9`), frequency, feed-line loss and the **sizing goal**:
    * *Best coverage at this power*: the power is the amplifier rating.
    * *Least power for a coverage target*: the power box becomes an optional cap (empty = no limit). The result
      gives the source power needed to hold every case at the target share in band. The τ floor under the dish
      sizing shows the least power any aperture could use, and warns when the limit is below it.
  * Propagation:
    * **Direct range**: a sweep or a list of distances, in m, km or ft.
    * **Altitude + ground offset (slant)**: rectenna altitudes, the transmitter elevation on the same datum,
      horizontal offsets, rectenna heading, element factor and zenith atmospheric loss. Thousands separators are
      accepted (`55,000, 60,000`).
    * **Ground reflection (multipath)**, range geometry only: antenna and rectenna-centre heights, ground type (Milligan
      Table 1-3 or custom εr, σ) and which rectenna axis is vertical. The form shows the rectenna's vertical extent and
      lower-edge height, and checks the backend rules (lower edge above ground; every distance > |hR − hT|).
  * Rectenna: square, rectangle (width x = offset/elevation plane, height y) or circle; the target band; and **what
    the band applies to**: incident density, a CP rectenna (same hand), or a horizontal or vertical linear rectenna.
  * **Wing panels** (altitude + ground offset only, and the default there): the Phase 3 aircraft rectenna, 12 flat
    rectangles under the wing (`rectenna_panels.py`, from `docs/data/rectenna_area_assumptions.csv`, 25.56 m²), editable per
    design. Chord = area / span; port at negative span; one level plane (no dihedral, bending or roll). The span is
    along the incoming beam by default (`rectenna_orientation`: `span_along_beam`, `span_across_beam` or `custom`,
    which uses the heading). The beam is aimed at 0 m span, 0 m chord, and the one band applies to every panel. Results
    give the total coverage and each panel's coverage (`panels` in each operating row, `panel_coverage.csv`, the
    build sheet and the Performance tab). The panels are sampled finely (chord / 16 by ≤ 0.1 m, about 11 600 cells), while
    delivered power uses the exact panel areas.
  * Antenna: any type, with the dish auto-sized (a list or a From/To/Step sweep) or fixed. Tick **several antenna
    types** (or **All types**) to run the same inputs once per type. Horn options: optimise the horn, horn type
    (conical TE11 or dual-mode Potter TE11 + TM11), and size limits. Offset fan-beam: the aperture aspect ratios to try.
  * **Save as:** an optional **study** name saves the run to `designs/<study>/<antenna>` (re-evaluations as
    `<antenna>_eval`, repeats get `_2`, `_3`, …). Several antenna types get a default study `trade_<date>`. With no study
    the run goes to `designs/gui_runs/` (My designs). The study name is reduced to one safe folder name, and the frozen
    catalogue folders (`v1_pre_audit`, `v2_post_audit`, `v3_exact_focus`) cannot be used.
  * Runs happen in the background, at most 2 at a time. The sidebar shows the search stage and an estimated progress
    (calibrated on the library's past runs of the same antenna type), and you can cancel. Run (or Re-evaluate) takes
    you to the first field that needs attention.
* **CAD (STEP) export:** the **Outputs** tab of a design has an *Export STEP* button (needs `pip install .[cad]`,
  i.e. cadquery; Cassegrain, vertex-feed, shaped Cassegrain and offset Gregorian). Nothing is generated by a design run.
  It writes one file per part (main reflector, subreflector, horn) to `<design folder>/CAD/`, overwriting earlier
  exports (`POST /api/cad`, `{id, mode}`):
  * *Positioned*: each part in the main-vertex frame, with its own rotation and offset (subreflector at its nominal
    setting, `dz_sub` = 0).
  * *Surface only*: each part in its own frame with no position or rotation (subreflector vertex at the origin, the
    offset Gregorian's ellipsoid centred on the origin with its major axis along +Z, the horn's port face at the
    origin with its axis along +Z). The main reflector's frame is the main vertex in both modes.
  * Reflectors are thin sheets (faces, no thickness); the horn is a solid with a 3 mm wall. Units are mm. The shapes
    are splines through sampled profiles, for footprint and general form rather than surface tolerance.
* **Study metadata:** a study folder may hold `designs/<study>/study.json` = `{"title", "phase", "status": "current" |
  "superseded", "superseded_by"}`. The GUI shows the title (else the folder name) and groups studies by phase,
  current ones first. Superseded studies are hidden behind **Show older studies** and carry a "superseded → newer
  study" badge. Studies made in the GUI have no file and count as current. The ✎ button on a Study page edits the
  file (`POST /api/study`).
* **Library:** every `design.json` under the project, grouped by folder: current studies by phase, then My designs,
  the older studies, the frozen v3/v2/v1 catalogues and the examples. Only the active group, the current studies and
  your runs start open; the open/closed state is remembered per browser. The active card is scrolled into view, and
  the group you are in is highlighted. The library is one tab stop: the arrow keys move inside it, Enter opens a
  card, and Space adds it to (or removes it from) Compare. Filter with `/`, and use **Compare** on a group to rank it.
  Least-power designs that miss their target show the power and "misses N %" in the warning colour.
* **Home page:** a **Studies** dashboard with one row per study (one card per study on a phone), built from the library
  summary. Each row gives the best antenna and its dish, the power needed, the worst coverage, × τ floor, the
  back-lobe density at D and the F/B.
* **Study page** (Compare study): every design of a group ranked by the source power needed (designs that miss the
  target come last) or, for best-coverage studies, by the worst-case coverage. Columns: τ floor, design/floor, gain,
  efficiency, losses and F/B. Best values are ticked only when all designs answer the same specification. Charts: a bar
  chart of the ranking (a tick marks each design's τ floor; designs that miss the target are drawn hollow), the sizing searches overlaid with the τ floor, and source power and coverage per case (slant
  studies against altitude or ground offset). **Re-evaluate all** re-runs every design of an older study with the
  current physics (adding the τ check and back radiation). The page refreshes when a run lands in the study.
* **Design tabs** (five; each groups related views as sections, and old links to the former tab names still work):
  * **Overview:** a headline strip answers the main questions at a glance: source power needed, × τ floor,
    worst-case coverage, the back-lobe density at D (with "≥ 10 W/m² within … m" against your reference level), and
    the dish. Gain, efficiency and losses follow. The header links back to the study and gives the design's rank in
    it ("#2 of 7 · needs 2.0× the winner"). Backend notes (expected, informational) and model warnings are shown
    separately, in readable form. Then a to-scale side view with geometric-optics rays, coverage and power against
    distance (slant designs with several altitudes per altitude against ground offset), the **power flow** (a Sankey
    diagram of one case from the source to the rectenna, `sankey.py`, with the band split magnified when it is too
    thin to read; hover for numbers, **Export PNG** for slides) and the operating summary. **How it was sized**
    (collapsed) holds the horn (or fan-beam feed) search, the dish sizing search and the Granet geometry.
  * **Beam:** one view with three modes that share the case and the cross-section distance:
    * **Rays & beam:** the reflectors, horn, GO rays and the beam of one case out to the rectenna (`view3d.py`;
      lateral sizes true scale, the beam axis drawn compressed). Slant cases are drawn at the real launch angle with
      the ground level (the antenna frame is an option). Two sections at the slider: perpendicular to the beam axis
      and on the horizontal plane through the same point (footprint × 1/cos ψ, density × cos ψ). **Animate**:
      *Power pulses* along the −3 dB beam, *Tour cases* through every operating case.
    * **Dish & site** (every type; range designs point straight up): the reflectors at true scale on a representative procedural mount (backing truss,
      sub support, cradle, alidade; not a structural design) tracking an aircraft orbiting at the case's range and
      angle, with the launch angle set by the computed beam axis. GO rays run from the horn through the optics to the
      aperture, then follow the beam envelope: the radii holding 50 % and 75 % of the radiated power from the aperture
      to the wing (Fresnel on the aperture field resampled 6×; within 2.4 % of an exact Rayleigh-Sommerfeld sum,
      `validation/beam_envelope_check.py`). Both sections are drawn at the slider; cameras for the dish, the optics,
      eye level, the whole link and top.
    * **Profile:** the beam's cross-section at any altitude between the dish and the rectenna (range designs use the
      distance), perpendicular to the beam or on the horizontal plane. A large map coloured against the density band
      (or relative dB) with the −3 / −10 dB outlines, the dish diameter for scale and, at the rectenna, the rectenna
      outline; cuts through the peak in W/m²; peak density and −3 dB width along the link. **Play** sweeps up the beam.
  * **Performance:**
    * The power-density map for each case, in band view or continuous view, with dB contours. Slant designs show the
      rectenna's projected outline, and pick their case from an altitude × offset grid coloured by coverage. With a
      ground reflection the map marks the ground side.
    * Cuts through the centre, with the rectenna edges; the power budget, and a DC estimate from your RF→DC
      efficiency; density range, efficiency, gain and the −3/−10 dB beamwidth against distance.
    * **Margins:** least / ±δ level-hold / robust power per case, pointing and sub-position margins, run in the
      background (`margins.py`).
  * **Checks:**
    * The itemised Milligan loss budget, each item linked to its equation and confidence rating, the physical-optics
      cross-check, and the **back radiation** estimate: Milligan Eqs. 8-33/8-34 behind the antenna, at the largest
      horn power used, with a 1/r² chart and the near zone (< D) marked. You can set a reference density, such as an
      exposure limit you must meet; rows at or above it turn red, and you get the distance where the estimate falls
      below it. Closer than about D the estimate does not apply. "What to verify in HFSS" lists only the checks that
      apply to the antenna type.
    * **PyPO cross-check** (needs PyPO: build it and set `PYPO_SRC` to its `src` folder; `beamdesign/pypo_link.py`):
      PyPO's own surface grids with a GO ray fan, and every case at full scale with the design's own sub move or horn
      slide and horn power (the source is the horn's mouth currents; our PO runs on the same rectenna map points). The
      table gives the in-band share from the design, our PO and PyPO, the rms differences and the shift of the PyPO
      spot; the design and PyPO maps are shown side by side. A finished design is checked automatically when the
      estimate is under 10 minutes; longer runs, such as Phase 3 at about 14 h per case, start only from the tab,
      after a confirmation. Results go to `<design>/pypo/`. Supported: offset Gregorian, offset Cassegrain and offset
      single (axisymmetric designs need blockage, shaped designs non-quadric surfaces, fan-beam feeds a horn mouth
      field, and ground reflection is outside PyPO; the tab says which applies).
  * **Outputs:**
    * **HFSS inputs:** Antenna Toolkit inputs and the values to check against; design variables, and equation-based
      curves and surfaces (shaped reflectors as tabulated (r, z) profiles); the horn build, including the dual-mode
      step and phasing section (offset fan-beam designs get the feed requirements instead); a per-case set-up table,
      copy buttons, and an mm/inch toggle.
    * **Operating table:** the full table with readable powers; Copy and CSV give the exact numbers.
    * **CAD and files:** STEP export, previews and downloads, including a zip of the whole design.
* **Antenna types:** the seven reflector types of the CLI (including the **offset fan-beam** elongated reflector and the
  **dual-shaped Cassegrain**), each linked to its Milligan section.
* **Compare:** the summary table comes first. Designs with a single case are compared with bar charts, the others
  with lines against distance. "Open in Compare" asks whether to replace or add to a set that is already there.
* **Re-evaluate… / Duplicate…:** keep a design's antenna and recompute it for another rectenna, band, distance list or
  power (Re-evaluate), or start a new design from its inputs (Duplicate). Both pre-fill the source design's study.
* **Reference** (top bar): **Equations** and **Documents**. Equations lists every model, its Milligan (or Balanis) section and the audit's confidence rating. Every ⓘ button in the
  app opens the relevant entry.
* **Documents** (under Reference): the hand-built HFSS sheets, the catalogues and the physics audit.

The same calculations are available from Python:
`evaluate_existing(json.load(open("design.json")), {"rectenna_shape": "circle", "rectenna_side_m": 1.2, "distances_m": [8, 16]})`.

## Antenna types

| `antenna` | Layout | Focus control | Horn polarisation for LHCP out |
|---|---|---|---|
| `cassegrain` | on-axis paraboloid + hyperboloid, horn raised to the hyperboloid focus | subreflector axial shift | LHCP |
| `cassegrain_vertex` | as above, **horn mouth flush with the main vertex** (Antenna Toolkit layout); horn searched jointly, optional `--max-horn-length` | subreflector axial shift | LHCP |
| `ring_focus` | displaced-axis (ring-focus) Gregorian | sub + horn axial shift | LHCP |
| `offset` | offset paraboloid, single reflector (best rectenna coverage in this project) | horn slide along its axis | **RHCP** |
| `offset_gregorian` | offset paraboloid + tilted ellipsoid, Mizugutch condition (no CP squint); tilts from Granet's closed form; the horn search's stage 2 also compares the clear clearance / sub-size trials; the sub-move axis is calibrated at the design's own range | subreflector xz translation | LHCP |
| `offset_cassegrain` | **classical offset Cassegrain** (Granet 2002): offset paraboloid + tilted convex hyperboloid between the focus and the dish, Mizugutch condition; sized so the feed and sub sit below the dish's lower edge (no blockage: clearance 0.2–0.45 D, main-rim cone 25–30°, sub 0.1–0.2 D); feed cones 14–22° by default; needs ≳ 1 m (20 λ) dishes at 5.8 GHz | subreflector xz translation | LHCP |
| `cassegrain_shaped` | **dual-shaped Cassegrain** (Milligan Sec. 8-20.4): both surfaces synthesised by GO (power mapping, equal path, reflection ODE) for a prescribed aperture distribution (parabola on a pedestal, edge level searched); tabulated profiles in `main_profile.csv` / `sub_profile.csv` | subreflector axial shift (exact trace through the shaped surfaces) | LHCP |
| `offset_fanbeam` | **fan-beam offset reflector**: elliptical rim, long across a long thin rectenna (D = long side, `fanbeam_aspects` searched), optional quadratic (astigmatic) correction along the strip, idealised elliptical-beam CP feed (cos^q per plane; the feed itself is not designed) | feed slide along its axis | **RHCP** |

## Options

| CLI | `Spec` field | Default | Meaning |
|---|---|---|---|
| `--phase3` | — | off | the fixed Phase 3 case in one flag: 5.8 GHz, 0.75 dB line loss, 25–40 W/m² band, `--power 85k` as the search limit, `--objective min_power --target 80`, WC175 horn guide (`--horn-input-radius 0.022209`) and the 15–24 km × 0–30° × headings 0/90° slant envelope (unless you give your own geometry); any flag you pass overrides the preset |
| `--power` | `power_w` | — | source power (W), up to 1 GW: `200`, `50k`, `1.5M`, `85kW`, `1e9`; with `--objective min_power` it is only the search limit. Required unless `--phase3` |
| `--freq` | `freq_hz` | — | needs a unit: `5.8GHz`, `5800MHz`, or a bare number of at least 1e6 read as Hz (`5.8e9`); a bare `5790` is rejected as ambiguous. Required unless `--phase3` |
| `--distance` | `distances_m` | — | one or more ranges, measured from the aperture plane, up to 500 km |
| `--distance-unit` | — | m | unit of `--distance`: `m`, `km` or `ft` (stored in metres) |
| `--antenna` | `antenna` | — | see above |
| `--rectenna-side` | `rectenna_side_m` | 1.0 | square side, rectangle width (x, the offset plane) or circle diameter (m) |
| `--rectenna-height` | `rectenna_height_m` | none | rectangle height (y, m); giving it makes the rectenna a rectangle; aspect ratio ≤ 100 |
| `--altitude`, `--ground-offset` | `geometry="slant"`, `altitudes_m`, `ground_offsets_m` | none | slant geometry: level rectenna at altitude h, horizontal offset x; every altitude/offset pair is a case (≤ 60). Units: `--distance-unit` for altitude, `--offset-unit` for offsets |
| `--slant-range`, `--slant-angle`, `--headings` | `slant_ranges_m`, `slant_angles_deg`, `rectenna_headings_deg` | none | slant envelope, the alternative to `--altitude`/`--ground-offset`: every range (in `--distance-unit`) × angle from vertical (deg) × rectenna heading (deg; default the single `--heading`) is one case. Needs both `--slant-range` and `--slant-angle` |
| `--site-altitude` | `site_altitude_m` | 0 | slant: transmitter (aperture) elevation in metres on the same datum as the altitudes (e.g. MSL); the geometry uses altitude − site elevation |
| `--multipath`, `--tx-height`, `--rx-height`, `--ground`, `--ground-eps`, `--ground-sigma`, `--vertical-axis` | `multipath`, `tx_height_m`, `rectenna_centre_height_m`, `ground_type`, `ground_eps_r`, `ground_sigma`, `vertical_axis` | off, 3 m, 3 m, average, 15, 0.005, x | ground reflection for the range geometry (see below) |
| `--rectenna-pol` | `rectenna_polarization` | incident | incident / cp / linear_h / linear_v |
| `--horn-type` | `horn_type` | conical | conical (TE11) or dual_mode (Potter) |
| `--feed-model` | `feed_model` | analytic | feed patterns: `analytic` (aperture model) or `mode_matching` (full-wave horn, slower) |
| `--horn-input-radius` | `horn_input_radius_m` | none | horn input guide RADIUS in metres (WC175, 44.418 mm diameter, is `0.022209`); none = single-mode sizing |
| `--main-f-over-d`, `--sub-diameter` | `main_f_over_d`, `sub_diameter_m` | none | centre-fed duals: main-dish f/D and sub-reflector diameter (m) |
| `--aspects` | `fanbeam_aspects` | 1 1.5 2 3 4 6 8 | offset_fanbeam: aperture long / short side ratios searched |
| `--tau-check` | — | off | print the beam-collection (τ) ceiling and source-power floor for `--dish`/`--dishes` and exit (no design run; `--antenna` not needed) |
| `--heading` | `rectenna_heading_deg` | 0 | slant: angle of the rectenna height axis to the transmitter→rectenna horizontal (0 = parallel) |
| `--element-q`, `--atmos-db` | `element_cos_exponent`, `atmos_zenith_loss_db` | 0, 0 | slant: extra element factor cos^q(ψ); zenith atmospheric loss scaled by 1/cos ψ |
| `--horn-s` | `horn_S` | 0.08 0.12 0.20 | horn search: flare phase errors S = a²/(2λR) to try (0–0.4). Larger S = shorter, wider-flared horn (≈ 0.375 is the optimum-gain horn). Stage 1 always runs at the listed S nearest 0.12; stage 2 sweeps every listed S |
| `--no-horn-search` | `horn_search` | on | per-design horn optimisation (see below); off keeps the fixed 32° / 18 dB / S 0.12 horn |
| — | `horn_tapers_db`, `horn_theta0_deg`, `horn_S` | [10,14,18,22], [26,32,38], [0.08,0.12,0.20] | horn-search grid (edge taper, feed half-angle, flare phase) |
| `--max-horn-aperture`, `--max-horn-length` | `max_horn_aperture_m`, `max_horn_length_m` | 8 λ, 25 λ | horn size limits for the search |
| `--rectenna-shape`, `--orientation` | `rectenna_shape`, `rectenna_orientation` | square (panels with slant geometry), span_along_beam | `square`, `rectangle`, `circle` or `panels` (the 12-panel wing); the wing's span runs `span_along_beam`, `span_across_beam` or `custom` (angle `--heading`) |
| `--band LO HI` | `s_lo`, `s_hi` | 25 35 (`--phase3`: 25 40) | target power-density band (W/m²) |
| `--line-loss` | `line_loss_db` | 0.94 (`--phase3`: 0.75) | source-to-horn loss (waveguide, circulators, polariser) |
| `--dish` | `dish_diameter_m` | auto | fix the main-dish diameter |
| `--dishes` | `dish_candidates_m` | 0.6–1.6 m | candidates for automatic sizing (0.05–100 m) |
| `--objective` | `sizing_objective` | coverage | `coverage`: best in-band share at `--power`; `min_power`: least source power that keeps every range at the target |
| `--target` | `coverage_target_pct` | 90 (`--phase3`: 80) | `min_power`: required in-band share at every range (%) |
| `--settings-search` | `settings_search` | coarse | per-case focus (sub-move) search: `coarse` grid, `refine` (pattern search) or `dense` (fine scan + pattern search) |
| `--settings-objective` | `settings_objective` | rank | what the focus settings optimise: `rank` (least power, knife edge), `robust` (least power that holds the target for any ±δ dB common level error; the operating power becomes that robust power) or `margin` (most margin whose robust power fits `--power`). `robust` / `margin` need `refine` or `dense` and add the row columns `least_source_W`, `margin_dB`, `robust_ok` |
| `--robust-delta` | `robust_delta_db` | 0.25 | robust / margin: the common level error ±δ (dB) each case must absorb (source power, gain, atmosphere, range) |
| — | `coverage_tolerance_pct` | 2 | `coverage` auto sizing picks the smallest dish within this many points of the best |
| — | `power_tolerance_pct` | 5 | `min_power` auto sizing picks the smallest dish within this % of the least power |
| `--max-horn-length` | `max_horn_length_m` | none | flare-length limit (`cassegrain_vertex`) |
| `--struts` | `strut_count` | 3 | round struts from the main rim to the sub rim (centre-fed designs) |
| `--strut-diameter` | `strut_diameter_m` | 0.010 | strut diameter (m) |
| — | `strut_loss_db` | none | fixed strut loss that replaces the Sec. 8-14 calculation |
| `--surface-normal` | `surface_rms_is_normal` | off | treat the rms values as normal-direction tolerances (Table 8-7, not 8-6) |
| — | `surface_rms_main_m`, `surface_rms_sub_m` | 0.5, 0.3 mm | surface rms errors |
| — | `sub_rim_extensions_lambda` | [0, 1, 2] | Cassegrain sub diameter increases to try (Sec. 8-13.2) |
| — | `horn_ohmic_db` | 0.03 | horn wall loss |
| `--workers` | `workers` | 1 | parallel processes |

**Slant geometry (aircraft-borne rectenna).**
* **The model:** the transmitter tracks the rectenna, so its beam is computed exactly as for a direct range, at slant
  range R = √(Δh² + x²), with Δh = altitude − transmitter site elevation (`site_altitude_m`).
* **Incidence:** the level rectenna meets the beam at ψ = atan(x/Δh). Each cell is projected onto the plane normal to
  the beam: foreshortened by cos ψ along the direction to the transmitter, and rotated by the heading.
* **Band:** applied to the density on the rectenna surface, which is the beam density × cos ψ.
* **Outputs:** an operating-envelope table (altitude × offset), envelope charts, and the projected footprint on the
  maps.
* **Validation:** `validation/slant_validation.py` checks the projected-at-R approximation against an exact 3-D
  Rayleigh–Sommerfeld sum at each cell's true position. The difference is under 0.07%.
* Example: `--altitude 55000 75000 --ground-offset 0 5 10 15 20 --distance-unit ft --offset-unit km`.

**Ground reflection (multipath, range geometry).** `--multipath` adds the ground-reflected wave by the image method
(Milligan Sec. 1-18): the reflected field is the free-space field function evaluated at the mirrored point, with
the Fresnel tilt/mirror phase and an exact-path central-ray correction (checked against brute-force two-ray sums),
times the Eq. 1-64 reflection coefficients of the chosen ground (Table 1-3, or custom eps_r / sigma).
* **Inputs:** `--tx-height` (aperture centre) and `--rx-height` (rectenna centre) above the ground, and
  `--vertical-axis` (x = rectenna width / offset plane).
* **Coverage:** included in the rectenna metric, the hot-spot guard (points above the ground only) and the maps.
* **Free space only:** the beam record (gain, beamwidths) and the τ floor, which is then indicative rather than a
  hard bound.
* **Aperture grid:** refined automatically when the reflected-wave direction would alias.
* **Example:** a 5 m offset dish at 160 m drops from 90 % to 77 % coverage with 3 m mounts, and is unaffected at
  8 m.

**Rectenna polarisation.** `--rectenna-pol` sets what the band applies to:
* incident density (default);
* `cp`: a same-hand CP rectenna;
* `linear_h` / `linear_v`: a linear rectenna captures half of the CP beam, so it needs about twice the power.

**Feed horn type.** `--horn-type dual_mode` uses a smooth-wall Potter horn (Milligan Sec. 7-9, Balanis Sec. 13.8):
* **Modes:** TE11 + TM11 with the TM11 level chosen for minimum cross-polarisation in the cone (about 13–15 % TM11
  power). E/H patterns become equal and the cross-pol loss drops from about 0.3 to 0.015 dB.
* **Geometry:** the build sheet gives the input taper to r1, the step to rs (the ratio sets the TM11 level by mode
  matching) and the phasing length Lp. These are starting values to tune in HFSS.
* **Result:** the Phase 1 Gregorian improves from 92.9 to 94.2 % coverage.

**Back radiation.** Every design reports the Milligan Eq. 8-33/8-34 front-to-back estimate:
* **Back-lobe source:** main-rim diffraction for dual reflectors, or the direct feed spillover for offset dishes.
* **Output:** the back-lobe density at D and 10 D behind the antenna at the design's horn power, and the distances
  to 10 and 1 W/m².

**Beam-collection ceiling (τ sizing check).**
* τ = √(A_t·A_r)/(λR) and η_max = 1 − e^(−τ²) (Goubau–Schwering, as used in the JPL/Brown power-beaming work): the
  largest share of the radiated power any aperture of area A_t can put on the rectenna (A_r = A cos ψ).
* Floor: the least source power any dish of that size could use to hold the coverage target at ≥ s_lo, at the worst
  case, = target × s_lo × A cos ψ / factor / η_max × feed-line loss. No antenna loss is included, so real designs need
  more; `tau_check.design_over_floor` says how much.
* Reported in the log before the search, in `design.json` (`tau_check`, per-row `tau`, `eta_max_pct`,
  `tau_floor_source_W`, and per dish in `sizing`), on the build sheet, as a GUI KPI, as a dashed line on the sizing
  chart, and live in the New design form. `--tau-check` prints it without running a design.

**Horn search.**
* **What is searched:** each design gets its own smooth-wall conical TE11 horn.
* **Stage 1:** every feed half-angle × edge taper (at the middle flare S) is evaluated on every candidate dish with
  the full model.
* **Stage 2:** every S, and the taper ±2 dB, around each dish's best horn.
* **Ranking:** by the design goal (best coverage, or least power).
* **Rejected candidates:**
  * horns over the size limits;
  * Gregorian geometries whose horn blocks the ray bundles, or that have no Mizugutch solution at that cone.
* **Cassegrains:** the raised Cassegrain keeps, per horn, the sub sizing with the best efficiency. The vertex-fed
  Cassegrain searches its horn jointly with the hyperboloid.
* **Outputs:** the build sheet and the GUI list every horn tried ("Horn trade").

**Sizing objective.**
* **`coverage` (default):** maximise the share of the rectenna area held inside the band, averaged over the requested
  distances. At each distance the focus control and the source power (≤ rating, after line loss) are optimised.
* **`min_power`:** find the RF power you need.
  * At each distance the tool takes the focus setting that reaches `coverage_target_pct` with the least power.
  * Each dish needs the largest of those powers, because one amplifier serves every distance.
  * The tool picks the smallest dish within `power_tolerance_pct` of the least power. The build sheet's sizing table
    and the GUI's sizing chart give the power for every candidate dish.
  * **Hot-spot guard:** no point on a coarse grid beside the rectenna may exceed 1.25 × the band ceiling. Without
    this guard, an unlimited power could hold the cells in band with the flank of a beam steered off the rectenna.
* Example (1 m × 29 m rectenna at 50 000–75 000 ft):
  `python -m beamdesign --power 1e9 --freq 5.79GHz --distance 50000 60000 75000 --distance-unit ft --antenna offset
  --rectenna-side 1 --rectenna-height 29 --objective min_power --target 90 --dishes 10 20 30 40 --workers 4`

## Method

* **Horn:** smooth-wall conical TE11 (Milligan, *Modern Antenna Design* 2e, Sec. 7-2). Aperture from the Table 7-4
  beamwidths, flare from S = a²/(2λR). The horn is placed by its practical phase centre, the point of maximum PEL
  (Eq. 8-7) over the illuminated cone (Sec. 8-4). The least-squares E/H phase centres are reported and checked
  against Table 7-5. The circular waveguide
  is sized for TE11 at 1.17 × cutoff, about 11% below TM01, with length λg/4.
* **Reflectors:** exact geometric-optics ray tracing.
  * Cassegrain (Sec. 8-13, Eqs. 8-63/64)
  * ring focus (Sec. 8-16, Eqs. 8-81..84)
  * offset (Sec. 8-11, Eqs. 8-35..38, 8-48)
  * offset Gregorian (Sec. 8-17, Mizugutch Eq. 8-85; Eq. 8-86 checked). Its focus control traces the physically
    translated ellipsoid exactly, with its rim and with ray-tube amplitudes that stay valid where the ray map folds.
    It does not use a point source at a "virtual focus". The (dx, dz) move is optimised directly: a 1-D sweep along
    the walk-free axis for dish sizing, then a 2-D grid and pattern search for the final design. See
    `validation/GREGORIAN_VALIDATION.md`.
  * offset Cassegrain: the same tracer with the near-F hyperboloid branch (sigma = -1).
  * Mizugutch tilts for both: Granet's closed form (Eqs. 5–7, a 1-D root in β for the horn's feed cone), checked
    against the traced rim (cone circular and at θe to 0.01°). Every design sheet lists Granet's 21 construction
    parameters (Ls, Lm, Lt × Ht envelope, d_f-mr, d_sr-mr, sub-aperture centre C_sr, Ds_x × Ds_y) and the sub's CAD cut.
* **Granet (2002) closed form:** `beamdesign.granet` implements all 12 design options (5 prescribed parameters →
  the other 16) for offset Cassegrain and Gregorian, e.g.
  `python -m beamdesign.granet --type gregorian --option 9 --Dm 100 --theta0 -39.0356 --theta_e 11.9131 --Dsx 15 --beta 5.4`.
  All options reproduce Granet's Table 5; Eq. 38 is used with two corrections (see `validation/GRANET_COMPARISON.md`).
* **Design limits (offset duals):** `--max-length`, `--max-height`, `--min-feed-clearance`, `--min-sub-clearance`
  (Granet's Lt, Ht, d_f-mr, d_sr-mr). Geometries outside the limits are skipped.
* **Physical-optics check (offset duals up to 60 λ):** `beamdesign/po_dual.py`, vector PO through sub and main dish
  with the horn's E/H patterns. It gives the PO gain against the GO gain, the opposite-hand cross-polarisation the
  scalar model cannot see, and the sidelobes. Validated against Granet's PO examples
  (`python -m validation.granet_patterns`).
* **Losses:** an itemised budget in `design.json` and the build sheet.
  * Subreflector diffraction: Table 8-4, complete. The taper is clamped to the table's 10–15 dB range. Below 6λ the
    loss is extrapolated by a power law and flagged. For concave (Gregorian, ring-focus) subs it is flagged as an
    upper bound.
  * Kildal's optimum sub size (Sec. 8-13.2) is reported. The raised Cassegrain also tries 1–2λ rim extensions,
    picked by the book's blockage + diffraction gain trade.
  * Struts (Sec. 8-14): IFR of a round PEC strut from the canonical cylinder solution, IFR_M for CP, area × IFR,
    then Eq. 4-111 on the actual aperture field.
  * Surface error: Eq. 8-69 with A from Table 8-6 (path) or 8-7 (normal) by eccentricity and f/D.
  * Feed mismatch from the subreflector vertex: Eq. 8-30. Reported as |Γ| and return loss, and counted as a loss
    (offset Cassegrain: only if the hyperboloid vertex lies inside the used section).
  * Horn ohmic loss and your feed-line loss.
* **CP squint (offset single reflector):** Eq. 8-48, applied as an aperture phase tilt. The operating table assumes
  the dish is aimed to cancel the walk (the correction is reported) and also lists the coverage if it is not.
* **Validity guard:** the build sheet warns when a range is too short for the Fresnel form of Eq. 2-21.
* **Near field:** Fresnel integral of the aperture field, with axisymmetric (Hankel) or 2-D separable kernels.
  Validated against the analytic on-axis result for a uniform aperture.

## Performance

Typical times, 12-core machine, numpy installed, default `--workers` (all cores but one):

| Run | Before | Now |
|---|---|---|
| Phase 1 offset Gregorian, 10 dishes, horn search | 919 s | 30 s |
| Phase 1 shaped Cassegrain, 10 dishes | 1571 s | 358 s |
| Phase 1 ring focus | 244 s | 30 s |
| Phase 3 fan-beam, 6 apertures | 335 s | 78 s |

Every result is identical to before.

**What changed:**
* **Bessel functions:** `em.j0_np`/`j1_np` use the same Abramowitz & Stegun coefficients evaluated by Horner's rule
  (4x faster, identical to 1e-15).
* **Shaped Cassegrain:** traces all rays through its tabulated surfaces at once, with exact ray/segment
  intersections instead of per-ray bisection.
* **Offset Gregorian geometry:** the Mizugutch solve is cached by (clearance/D, feed cone), since it is scale
  invariant, its rim is vectorised and its golden-section search is memoised. `make()` went from 8.9 s to 0.05–1 s.
* **Rectenna metric:** `Rectenna.eval_values` is vectorised (searchsorted window counts, same choices).
* **Aperture fields:** planar fields stay numpy arrays (no list round trips).
* **Shaped search:** stage 1 covers horn × two aperture distributions, and stage 2 sweeps the rest around the best
  horn.
* **Parallelism:** the CLI and the phase runner default to all cores but one (`--workers`, `BEAMDESIGN_WORKERS`).

## Limits

* Scalar GO/Fresnel model. Reflector cross-polarisation and the way diffraction reshapes the aperture field are not
  modelled. Diffraction, struts and mismatch only scale the power. Verify in HFSS (IE/MoM for subreflectors under
  about 10λ).
* Eq. 8-30 uses the horn's far-field gain, but these subreflectors sit in the horn's near field, so the mismatch is
  an upper estimate. Use S11 from HFSS.
* Internal design choices (f/D, feed angles, tapers, clearances) are the ones optimised in this project at 5.79 GHz,
  scaled with wavelength. Re-check them if you move far from 1 m-class dishes at C-band.
* Runtime is seconds to a few minutes (offset Gregorian and `cassegrain_vertex` auto-sizing are the slowest). Use `--workers`.
  The offset Gregorian's final evaluation takes about 2 minutes, for the 2-D subreflector search.

## Tests

```bash
python -m unittest discover -s tests -v
```

The tests reproduce:
* Milligan Table 7-4.
* Table 7-5 (practical phase centre within 20%).
* Table 8-4 points, Tables 8-6/8-7, and the Sec. 8-9 example of Eq. 8-31 (|Γ| = 1.59 λ/D).
* Kildal on the Sec. 8-13 example, and the strut IFR limits.
* The ring-focus taper loss of Table 8-10 (within 0.05 dB).
* The analytic near-field result.
* Gain and beamwidth outputs against the uniform circular aperture (4πA/λ², Airy −3/−10 dB widths, 1.029 λ/D).
* This project's 5.79 GHz designs:
  * the vertex-fed Cassegrain v3 (e = 1.53986, 2c = f + pc)
  * the O8 squint walk (149 mm at 25 m)
* the offset dish O8 (f = 549.1 mm)
* the offset Gregorian (Mizugutch condition and Eq. 8-86)
* the offset Gregorian aperture field with the sub moved, against an independent numpy tracer
  (`validation/exact_gregorian.py`), at 10 m and at a 5 m setting where the ray map folds, plus power conservation
