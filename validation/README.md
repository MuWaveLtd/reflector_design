# validation/

Benchmarks against published results and studies that use the design tool. Run everything from the repo root as
`python -m validation.<script>`; each script's docstring says what it needs and writes. Verdicts are in the
`*_BENCHMARKS.md`, `*_COMPARISON.md` and topic `.md` files here.

* Shared helpers: `_common.py` (repo paths, `env_dir`, `out_dir`, `load_json` / `save_json`, `pmap`, `cached`),
  `_specs.py` (`phase3_spec`, `spec_from_saved`, the fixed Phase 3 constants), `_plotkit.py` (Agg backend, `hpbw`).
* Folders of earlier results are read from environment variables with a default inside `designs/`:
  `BEAMDESIGN_OUT` (result root, default `designs/`), `TS4_TRADE`, `TSP1_DISH`, `TSP5_ROBUST`, `TSP6_PO`,
  `TRADE_DIR`, `TRADE_REF`. `PYPO_SRC` points at a PyPO `src` folder.
* `archive/` holds superseded scripts and is not tested (see `archive/README.md`).
* Checked by `tests/test_validation_imports.py` (every script imports; every `beamdesign` name it uses exists) and
  `tests/test_validation_scripts.py` (pinned numbers of five benchmarks).
