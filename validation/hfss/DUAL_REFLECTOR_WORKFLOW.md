# Dual-reflector HFSS workflow (Cassegrain / Gregorian) for agents

Purpose: benchmark `beamdesign` dual-reflector designs (horn + subreflector + main reflector + rectenna near-field
plane) in Ansys HFSS, using a hybrid model that stays tractable at electrical size.

Status (AEDT 2026 R1): the selected benchmark is a conventional 1 m Cassegrain
(f/D=0.35, 220 mm subreflector) with the saved compact Phase 1 horn
(93.09 mm aperture, 103.93 mm flare), at 5.79 GHz and 5 m. The operating row
requires `dz_sub_mm=57.991`; the HFSS builders apply it, placing the
secondary vertex at z=349.929 mm.

**Feed bug (fixed).** Every solve before the backshort fix used
`AutoCreatePECCapForWavePort` with `Flip Side=False`, which put the PEC cap on
the horn (+z) side of the port. The source was then an open waveguide end
radiating down at the primary vertex: about 11 dBi, only 1.7% of power within
10 degrees of boresight, and about 7 W/m² peak at 5 m, nearly independent of
the subreflector position. `Flip Side=True` fixes the side but the mesher
then fails ("Tau first attempt and classic second attempt both failed"), as
does a backshort that overhangs the waveguide. The builders now extend the
waveguide sheet 2 mm below the port and fill that section with a flush PEC
`PortBackshort` solid. All earlier HFSS gain and density numbers, including
the larger-horn project, are invalid.

Fixed-feed result (two adaptive passes, `Max Mag. Delta S=0.00848`;
Poynting export matches `0.5 Re(E x H*)` within `2e-4 W/m²`):

| Quantity | Package | HFSS |
|---|---|---|
| Accepted / incident power | - | 159.5 / 160.4 W |
| Far-field LHCP peak gain | 21.02 dBic | 20.25 dBic (2 degree grid; peak at theta=4 degrees) |
| On-axis density at 5 m | 532.9 W/m² | 514.4 W/m² |
| Density, rho 0-0.25 m | 533 to 66 W/m² | within 4% of package |
| Density, rho 0.30-0.50 m plateau | 33-37 W/m² | 34-50 W/m² |
| Max/min density over the 1 m rectenna (20 x 20 cell centres) | 511.6 / 9.2 W/m² | 494.3 / 16.2 W/m² |
| Rectenna power | 66.6 W | 74.8 W |
| Rectenna in 25-35 W/m² band | 45% reported (41% on the same 20 x 20 cell grid) | 10.5% |

The main beam is validated. The remaining discrepancy is the 0.3–0.5 m
shoulder: HFSS is up to about 1.7 dB higher there, so most rectenna cells
leave the narrow 25–35 W/m² band. The package uses ray optics with a uniform
loss budget, so it does not place subreflector diffraction or spillover power
spatially; that is the leading hypothesis, not yet proved. Before changing
the package, confirm the shoulder with a third adaptive pass (S-parameter
convergence does not guarantee near-field convergence) and a horn-alone Stage B
pattern.

The later FEBI + IE + SBR+ workflow remains a plan.

## 1. Why not full FEM

A solve of the 1 m, 5.79 GHz Cassegrain as one FEM volume failed with `SOLVER_OUT_OF_MEMORY`: 954k tetrahedra,
a 5.1 M-unknown matrix, about 16 GB in `hf3d` on a 4-core, 31.5 GB machine. The main reflector is 19 lambda across
and the real designs are far larger. Do not retry full-FEM variants (iterative solver, fewer passes); the
architecture is wrong, not the settings.

## 2. Target architecture

| Component | Solver | Notes |
|---|---|---|
| Horn + feed waveguide | FEM inside a FE-BI hybrid region | No air box or radiation boundary needed |
| Subreflector | IE region, grouped two-way with the horn | It sits in the horn's near field (rho0 < 2D^2/lambda), so a far-field link to it is inaccurate |
| Main reflector | SBR+ region (default) or PO region | One-way, illuminated by horn + sub |
| Rectenna | Near-field rectangle in the solution setup | Must exist before the solve (section 5) |

Requirements from the HFSS Help (documented; implementation status varies by stage):

* Solution type "HFSS with Hybrid and Arrays".
* Group horn + sub with `Set SBR+ Source Regions` so they are solved together before illuminating the SBR+ region.
  An ungrouped source region raises "Each source region should contain at least one excitation".
* SBR+ regions only accept no-solve-inside (metal) objects; supported boundaries are Perfect E/H, impedance, finite
  conductivity, layered impedance. No infinite ground planes. Roughness must be 0.
* FE-BI region at least about lambda/3 from adjacent IE metal.
* PO region is valid only for locally flat structures more than 10 lambda across and more than 10 lambda from the
  source. For the 1 m Cassegrain the sub-to-main distance is about 7.7 lambda, so use SBR+ and treat PO as a
  comparison only.
* SBR+ regions are skipped during adaptive passes and solved at the end. Check mesh convergence on the horn and
  sub only.

Do not use a far-field link of the horn into an SBR+ target for the subreflector illumination. A near-field link
or the in-design FEBI+IE+SBR+ route avoids needing a phase centre; the far-field link is only valid when the
reflector is in the source's far field.

## 3. Build order and checks (do not skip stages)

### Stage A: reference model (all-IE)

For the 1 m benchmark case only: horn as FEBI, **both** reflectors as IE regions. Expensive but is the
accuracy reference. Without it, SBR+ error cannot be quantified. Keep it for the 1 m case; do not attempt at scale.
The current builder uses a solve-inside vacuum volume for the horn's FEM region and PEC boundaries on the metallic
IE reflector sheets; HFSS requires both for this geometry.

### Stage B: horn alone

* Geometry from `design.json` (`horn` block): waveguide, cone flare, mouth height. PEC sheets are acceptable for a
  first pass; use finite conductivity for efficiency studies.
* Wave port, two modes (TE11 in orthogonal polarisations). Integration lines along X and Y.
  * Check TE11 propagates (cutoff in `horn.waveguide_TE11_cutoff_GHz`) and TM01 does not.
  * Check the +90 degree mode-2 phase gives LHCP: GainLHCP > GainRHCP on boresight; flip the sign if not.
  * Each mode gets half the horn input power (`operating[].horn_W`).
* The internal wave port needs metal on exactly one side. Do not use `AutoCreatePECCapForWavePort`: with
  `Flip Side=False` it sealed the horn, and the full model still converged and produced plausible-looking but wrong
  results; with `Flip Side=True` the mesh failed. Use the flush `PortBackshort` described under Status.
* Do not skip this stage. A horn-alone pattern (about 14 dBic toward +z, -14 dB at 38 degrees) would have exposed
  the sealed-horn feed immediately; the full model hid it behind a converged solve.
* Setup: single frequency, then an interpolating sweep with fields saved (needed for gain in a linked design).
* Far field: infinite sphere. Compare directivity and taper to the package horn (`horn.directivity_dBic`,
  `geometry.feed_edge_taper_db`) and the phase centre (`horn.phase_centre_behind_mouth`).

### Stage C: horn + subreflector (FEBI + IE, two-way)

Check subreflector illumination, spillover and feed mismatch (package `feed_reflection_gamma`). The sub rim
extension (`sub_diameter` vs `sub_diameter_GO`) is part of the geometry. Sub is only about 5 lambda in the 1 m case,
so IE is mandatory there.

### Stage D: full hybrid (add SBR+ main reflector)

* Far field first (gain, sidelobes, blockage), then near field.
* SBR+ settings to sweep and converge: ray density per wavelength, maximum bounces (at least 2 for sub then main),
  PTD correction (and optionally UTD rays) for the edges, curvilinear meshing, surface approximation about
  lambda/200.
* Compare Stage D against Stage A; the difference is the SBR+ error bar for this geometry class.

## 4. Package quantities to compare against

From the compact benchmark `design.json`: `operating[]` (`inband_pct`,
`rectenna_W`, `s_min`, `s_max`, `horn_W`, `nf_*_mm`), `geometry`, `horn`, and
`performance`. For 1 m / 5 m, package predictions are 31.86 dBic gain, 41.7%
aperture efficiency, 45.0% in the 25-35 W/m² band, 66.64 W on the rectenna,
and 511.95 W/m² maximum package density. These are comparison targets, not
HFSS results. The package's own near field is **not** ground truth. Also
compare against PyPO output where available.

## 5. Monitors

* **Near-field rectangle:** for SBR+ it must be defined in the solution setup (Hybrid tab, Field Observation
  Domain), **not** in post-processing as for plain HFSS. Centre it at
  `(nf_x_mm, nf_y_mm, nf_z_mm)` from the operating row, with size and spacing from `near_field_setup`. Verify the
  coordinate origin (main vertex, not aperture plane) and orientation (+Z normal). Start with about lambda/2
  sampling, refine only if results change; SBR+ cost scales with sample count.
* **Far field:** infinite sphere in the same setup for gain, axial ratio and sidelobes.
* **Power density:** use the time-average Poynting vector, `Re(S) . n`, not
  `|E|` alone or a plane-wave impedance approximation. The radiation-field
  exporter can produce E, H, or Poynting FFDs. Its Poynting output has been
  cross-checked against `0.5 Re(E x H*)` at all 6084 samples from the earlier
  solved model (maximum absolute error `1.7e-8 W/m^2`). For the configured
  x-y monitor, `--power-density-output` writes `Re(Sz)` in W/m² to CSV.
* Keep raw E/H/Poynting fields and metadata (frequency, source power,
  coordinate system, sample grid). Do not infer this near-field density from
  E magnitude.

## 6. Open items (resolve in this order)

1. Scripting signatures for hybrid-region assignment and `Set SBR+ Source Regions` (GUI-documented; scripting
   form not yet confirmed in `HFSSScriptingGuide.pdf`).
2. Whether the licence in use checks out the hybrid/SBR+ features (the FEBI+IE reference works; SBR+ has not
   yet been tried).
3. How to build the FE-BI region and 3D-component horn so the same horn design can be reused across ranges
   (the Help notes mesh reuse with `Do Mesh Assembly` for placement sweeps).

## 7. Environment and scripting lessons (verified in this repo)

* Python: `/home/gabrielblackett/microwave_env/bin/python`. Generate designs from WSL with a fresh Numba cache, or
  stale cache files that import the old `reflector_design` module fail with `ModuleNotFoundError`:
  `NUMBA_CACHE_DIR=/tmp/<fresh-dir> .../python -m beamdesign --power 200 --freq 5.79GHz --distance 5 --antenna cassegrain --dish 1 --no-horn-search --workers 1 --out <dir>`
* AEDT lives on the Windows host: `C:\Program Files\Ansys Inc\v261\AnsysEM`. Run with the bundled CPython,
  `...\commonfiles\CPython\3_10\winx64\Release\python\python.exe`, from `powershell.exe`.
* The script and `design.json` must be on a Windows-local path (for example `C:\temp\...`). UNC
  `\\wsl.localhost\...` paths fail.
* Headless: `ScriptEnv.InitializeNew(NonGraphical=True)`. Import `PyDesktopPlugin` and call
  `set_print_except_and_stop_on_invoke_error(False)` to get Python exceptions instead of a printed stack and exit.
* AEDT errors are generic (`0x80020009`). Read the real message with
  `desktop.GetMessages(project.GetName(), design_name, 2)`.
* `project.InsertDesign(...)` returns `None`; fetch the design with `project.GetDesign(name)`. A `None` design
  means the HFSS licence checkout failed.
* `GetFaceIDs` returns strings; convert to `int` before `AssignWavePort` / `AssignRadiation`.
* Equation surfaces: `uStart/uEnd/vStart/vEnd` are unitless, so write expressions as `_u*1mm`.
* `MaterialValue` must be a quoted string (`"\"copper\""`); a vacuum object needs `SolveInside` true.
* `Analyze` blocks until the solve ends; run long solves in the background and poll the `.aedtresults` profile
  files rather than waiting on the shell.
* IE sheet objects must have an allowed conducting boundary (for example PEC) assigned before being made IE
  regions. A model-only build may accept the region assignment, but the solve reports an error if the sheet has
  no supported boundary.
* A hybrid FEM design needs at least one material assignment with `SolveInside=True`; the PEC horn and reflector
  sheets alone do not define a FEM solution volume. The Phase 1 builder creates a closed vacuum feed volume
  surrounded by the FE-BI boundary.
* The selected compact case has a 22.7519 mm primary-hole radius, smaller than
  the FE-BI shell's 31.8 mm narrow radius. The shell starts at z=36.36 mm,
  above the primary surface near the feed, then expands before the horn flare;
  the builder checks at least lambda/3 clearance at both reflector-adjacent
  shell sections and rejects horns that cannot satisfy it. Model-only AEDT
  validation passes; verify clearance again in the solved mesh.
* `ansysli_util -checklistexists "electronics3d_gui;hfss_gui"` reported FALSE even after AEDT could check out
  HFSS. Do not use it as proof of licence state; the AEDT launch itself is the test.
* `PyAEDT` is not installed in the AEDT interpreter; the native `ScriptEnv` bridge is what is used here.

## 8. Where the documentation is

Installed Help (PDFs, version-matched): `C:\Program Files\Ansys Inc\v261\AnsysEM\Help\HFSS\`.
`PyMuPDF` is in `microwave_env`; search by text rather than guessing page numbers. In `HFSS.pdf` (PDF page
numbers, not printed ones; they shift between releases):

| Topic | PDF pages |
|---|---|
| Gregorian reflector example (FEBI horn + IE sub + SBR+ main) | 219 to 224 |
| SBR+ region assignment, hybrid tab, PTD/UTD, near-field accuracy | 2405 to 2416 |
| Linked antenna / phase centre / blockage workflow | 2531 to 2540, 2428 to 2429 |
| Hybrid regions in HFSS: IE, PO, FE-BI constraints | 2983 to 2993 |
| Near-field rectangle setup | 3741 to 3743 |
| Complex Poynting vector, peak vs RMS phasors | 4384 |

`HFSSScriptingGuide.pdf` in the same folder has the exact command signatures (`CreateEquationSurface`,
`AssignWavePort`, `InsertNearFieldRectangleSetup`, `EditSources`, `ExportFieldsToFile`, `InsertSetup`).

## 9. Code and data in this repo

* `validation/hfss/cassegrain_smoke.py`: model-only builder (geometry, dual-mode port, region, near-field rectangle,
  single-frequency setup). Reads `design.json`. Full-FEM; use it as the geometry and port-setup starting point,
  not as the benchmark.
* `validation/hfss/cassegrain_phase1_reference.py`: Phase 1 builder (horn FE-BI + sub/primary IE, two-way coupling,
  PEC sheet assignments, solve-inside feed volume, near/far-field setups), with E/H/Poynting exports and a
  plane-normal power-density CSV writer. Both HFSS builders apply the selected operating row's `dz_sub_mm`.
  The fixed-feed solve matches the package main beam; the 0.3–0.5 m shoulder discrepancy is open (see Status).
* `tests/test_hfss_smoke.py`: tests for `design.json` input handling, the subreflector offset, the port backshort
  side, the FE-BI shell, and Poynting post-processing.
* `beamdesign/geometries/cassegrain.py` and `beamdesign/writer.py`: where the HFSS variables, curves and
  `near_field_setup` come from.
* Generated projects and results are gitignored (`validation/hfss/*` except `*.py` and `*.md`); do not commit
  `.aedt` files, mesh results or `design.json` outputs.
