# Contributing

The engineering rules and fixed project decisions are in [`CLAUDE.md`](CLAUDE.md); the map of all documents is
[`docs/INDEX.md`](docs/INDEX.md). This file is the short version for working on the code.

## Setup

```bash
python -m venv .venv && . .venv/bin/activate      # Python 3.10+; CI and the owner use 3.12
pip install -e .[dev]                             # numpy, scipy, numba, pytest, pytest-xdist, ruff, matplotlib
```

Optional: `pip install -e .[cad,plots]` (STEP export, mplhep plots). PyPO checks need PyPO built and the `PYPO_SRC`
environment variable set to its `src` folder.

## Tests and lint

* Fast suite (what CI runs): `ruff check .` and `pytest -m "not slow and not gui and not pypo" -n auto`.
* Golden gate (any change that can move results): `pytest -q tests/test_golden_designs.py` (about a minute, add
  `-n auto` to parallelise). CI runs it only on request (Actions, "ci", Run workflow, tick `goldens`).
* Whole suite: `pytest -q tests` (several minutes). After renaming or deleting a function, run
  `pytest -q tests/test_validation_imports.py tests/test_validation_scripts.py`.
* Tests must assert independent values (published numbers, analytic identities), not numbers copied from the
  code's own output (CLAUDE.md, engineering rules).

## Branches and pull requests

Work on a feature branch. Never push to, merge into or rewrite `main`. Open draft pull requests only and do not merge
them yourself; the owner merges.

## Changing a golden

A golden moves only for an intended physics change. Run `python tests/test_golden_designs.py --update`, then explain
every moved number (before, after, why, evidence) in [`report/REFACTOR_CHANGES.md`](report/REFACTOR_CHANGES.md) in the
same commit as the new `tests/golden_designs.json`. A refactor must reproduce every golden to REL 1e-5.

## Code style

Plain, readable Python: clear names, a short docstring stating units, named constants instead of magic numbers, and
one function per idea. Type hints are welcome on new public functions but are not required. Validation scripts run
from the repo root as `python -m validation.<name>` and take result folders from environment variables (see
`validation/_common.py`), never hard-coded paths.

## Licence

The repository has no licence file yet. The owner has to choose one (it is not something to invent in a pull
request); until then all rights are reserved by the owner.
