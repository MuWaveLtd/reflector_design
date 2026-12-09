# Native HFSS Cassegrain smoke test

For the planned hybrid (FEBI horn + IE sub + SBR+ main reflector) benchmark workflow, checks and scripting
lessons, read [DUAL_REFLECTOR_WORKFLOW.md](DUAL_REFLECTOR_WORKFLOW.md) first. The model built here is full FEM and
is only a geometry/port-setup starting point.

This first-stage bridge uses AEDT 2026 R1's native `ScriptEnv` CPython interface
in non-graphical mode. It reads the generated `design.json`, builds the reflector
and dual-mode horn, adds a positioned near-field rectangle, and saves an `.aedt` project. The
optional `--solve` flag runs one adaptive frequency solve and applies the
design's two-mode power and phase settings.

The field-export format and Poynting-vector post-processing are intentionally
not part of this first smoke test: those must be confirmed against a solved
near-field result before using it as a quantitative comparison. The generated
monitor is a 2 m square for the current 1 m rectenna design. The small
subreflector is only about 5.4 wavelengths across, so this initial FEM model is
a workflow check, not a validated substitute for an IE/MoM benchmark.

## Generate the design in WSL

From the repository root, use the same `beamdesign` command that generated the
test case:

```bash
NUMBA_CACHE_DIR=/tmp/beamdesign-hfss-smoke-numba-cache \
  /home/gabrielblackett/microwave_env/bin/python -m beamdesign \
  --power 200 --freq 5.79GHz --distance 5 --antenna cassegrain --dish 1 \
  --no-horn-search --workers 1 --out /mnt/c/temp/cassegrain_hfss_smoke
cp validation/hfss/cassegrain_smoke.py /mnt/c/temp/cassegrain_hfss_smoke/
```

## Build the HFSS project from Windows

Run from PowerShell on the Windows host. The script and generated JSON are
staged under `C:\temp` so the AEDT Python process can read both as local files.

```powershell
& 'C:\Program Files\Ansys Inc\v261\AnsysEM\commonfiles\CPython\3_10\winx64\Release\python\python.exe' `
  'C:\temp\cassegrain_hfss_smoke\cassegrain_smoke.py' `
  --design 'C:\temp\cassegrain_hfss_smoke\design.json' `
  --output 'C:\temp\cassegrain_hfss_smoke\cassegrain_smoke.aedt'
```

Add `--solve` to run the one-frequency adaptive solve. This can take
significant time and requires an HFSS license. The default only creates and
saves the project so geometry, port, region, and monitor setup can be checked
first.

## One-command runner

`run_hfss.py` (run from WSL) takes a `beamdesign` output folder and handles staging to `C:\temp`, the AEDT build,
solve, exports and the package comparison:

```bash
PY=/home/gabrielblackett/microwave_env/bin/python
$PY validation/hfss/run_hfss.py check   designs/<case>                       # is a full-wave model practical?
$PY validation/hfss/run_hfss.py run     designs/<case> --work /mnt/c/temp/<case> --solve [--range-m R] [--max-passes 3]
$PY validation/hfss/run_hfss.py compare designs/<case> --work /mnt/c/temp/<case>   # comparison.png + comparison_summary.json
```

`run` refuses (use `--force` to override) when `check` reports a problem: unsupported antenna type (builders are
Cassegrain-only), an IE reflector too large for full wave, or a near-field monitor with too many samples. The Phase 3
35 m Cassegrain (about 677 wavelengths, ~4e7 IE unknowns, 7e6 monitor samples at 15.5 km) fails both size checks;
it needs the SBR+ primary-reflector architecture with a far-field comparison, which the builders do not yet implement.
The compare step assumes the package profile is axisymmetric and uses `spec.s_lo`/`s_hi`/`rectenna_side_m` from
`design.json`.

## Phase 1 compact-horn hybrid reference

The Phase 1 benchmark uses the dual-mode horn in FE-BI and both reflectors in
IE, with two-way coupling. It is an intentionally expensive reference model,
not the later FE-BI + IE + SBR+ production architecture. The setup geometry
and near-field monitor are shown in [phase1_setup.svg](phase1_setup.svg); it is
a schematic, not a screenshot of the AEDT GUI.

The selected classical Cassegrain is 1 m diameter, f/D=0.35, with a 220 mm
hyperbolic subreflector. Its compact horn uses the saved Phase 1 38-degree,
14 dB-taper design (93.09 mm aperture, 103.93 mm flare), at 5.79 GHz and a
5 m range. This pairs the saved horn with the repo's classical Cassegrain
baseline; it is not an exact previously saved full-design JSON. Do not reuse
the generic command above without checking its generated horn and geometry.
For this benchmark the generated `design.json` and scripts are staged under
`C:\temp\cassegrain_hfss_compact`:

```bash
cp validation/hfss/cassegrain_phase1_reference.py /mnt/c/temp/cassegrain_hfss_compact/
cp validation/hfss/cassegrain_smoke.py /mnt/c/temp/cassegrain_hfss_compact/
```

Geometry inputs: primary D=1000 mm, f=350 mm, hole radius=22.7519 mm;
secondary D=220 mm at z=291.938 mm; horn aperture radius=46.5444 mm,
flare=103.9289 mm, waveguide radius=17.7519 mm and length=24.9352 mm,
mouth z=185.221 mm. The FE-BI shell's wavelength is computed in millimetres
from the GHz input; its cylinder, transition, and upper region must be
positive-height and clear of the horn and reflector.

The generated operating row specifies `dz_sub_mm=57.991` for this 5 m case.
The HFSS builders shift the secondary from its baseline vertex z=291.938 mm to
z=349.929 mm when building that row.

The wave port is backed by a flush 2 mm PEC `PortBackshort`. Earlier solves
used an automatic PEC cap that sealed the horn side of the port. Those results
(about 11 dBi and about 7 W/m² peak) are invalid. With the fixed feed, HFSS
gives 20.25 dBic LHCP peak gain versus 21.02 dBic from the package, and
514 W/m² on axis versus 533 W/m². Its main beam within rho=0.25 m agrees within
4%. HFSS is up to about 1.7 dB higher on the 0.3–0.5 m shoulder, so only
10.5% of rectenna cells fall in the 25–35 W/m² band, versus 45% from the
package. See the comparison table and open items in
[DUAL_REFLECTOR_WORKFLOW.md](DUAL_REFLECTOR_WORKFLOW.md).

Build and validate the model without solving first:

```powershell
& 'C:\Program Files\Ansys Inc\v261\AnsysEM\commonfiles\CPython\3_10\winx64\Release\python\python.exe' `
  'C:\temp\cassegrain_hfss_compact\cassegrain_phase1_reference.py' `
  --design 'C:\temp\cassegrain_hfss_compact\design.json' `
  --output 'C:\temp\cassegrain_hfss_compact\cassegrain_phase1_reference.aedt'
```

Add `--solve` to apply the two-mode feed power/phase and run the adaptive solve.
The model-only builder verifies the three hybrid regions, both port modes, and
the analysis setup before saving. After solving, use `--export-existing` to
export fields and antenna parameters without rerunning the solver. The two
orthogonal modes receive half the row's `horn_W` each, with mode 2 at +90
degrees.

After a successful solve, export the rectenna-plane near field and optionally
the infinite-sphere far field without rerunning the solver:

```powershell
& 'C:\Program Files\Ansys Inc\v261\AnsysEM\commonfiles\CPython\3_10\winx64\Release\python\python.exe' `
  'C:\temp\cassegrain_hfss_compact\cassegrain_phase1_reference.py' `
  --design 'C:\temp\cassegrain_hfss_compact\design.json' `
  --output 'C:\temp\cassegrain_hfss_compact\cassegrain_phase1_reference.aedt' `
  --export-existing `
  --fields-output 'C:\temp\cassegrain_hfss_compact\nearfield_e.ffd' `
  --magnetic-fields-output 'C:\temp\cassegrain_hfss_compact\nearfield_h.ffd' `
  --poynting-output 'C:\temp\cassegrain_hfss_compact\nearfield_poynting.ffd' `
  --power-density-output 'C:\temp\cassegrain_hfss_compact\power_density.csv' `
  --nearfield-parameters-output 'C:\temp\cassegrain_hfss_compact\nearfield_parameters.txt' `
  --farfield-output 'C:\temp\cassegrain_hfss_compact\farfield.ffd' `
  --antenna-parameters-output 'C:\temp\cassegrain_hfss_compact\antenna_parameters.txt'
```

The FFD exports contain E, H, or Poynting vector components in magnitude/phase
form. The Poynting export was checked at all 6084 samples of the earlier
solved model against `0.5 Re(E x H*)`; maximum absolute discrepancy was
`1.7e-8 W/m^2`. `power_density.csv` takes the real vector components and
projects onto the +Z normal of the configured x-y plane. Never approximate
this near-field density from `|E|` alone. Keep the raw FFD exports with the
derived CSV so results remain auditable.

The package predicts 31.86 dBic gain, 41.7% aperture efficiency, and 45.0%
of the rectenna in the 25-35 W/m² band at 5 m. These are comparison targets,
not HFSS results. Only mark the benchmark validated after the compact model
converges and its far-field, Poynting density, source power, and coordinate
orientation have been reconciled with those package predictions.
