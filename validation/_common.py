"""Shared plumbing for the validation scripts: repo paths, output folders, JSON IO, a process pool, a resume helper.

Run scripts from the repo root as `python -m validation.<name>`; then `import beamdesign` and `import validation._common`
resolve without any `sys.path` edit. Folders that hold results are never hard-coded: they come from an environment
variable (`env_dir`) or default to a folder inside the repo's gitignored `designs/` tree.
"""
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]          # repo root
DESIGNS = ROOT / "designs"                           # gitignored result tree (local copies; some files are tracked)
REPORT = ROOT / "report"
OUT_ENV = "BEAMDESIGN_OUT"                           # optional override of the result root used by out_dir()


def env_dir(var, default=None):
    """Folder named by environment variable `var`, else `default`; a clear error if neither exists.
    Paths are not checked for existence here (outputs are created later); only a missing name is an error."""
    val = os.environ.get(var)
    if val:
        return Path(val)
    if default is not None:
        return Path(default)
    raise EnvironmentError("set the environment variable %s to the folder this script reads (no default exists)" % var)


def out_dir(*parts):
    """Create and return `<result root>/<parts...>`; result root is $BEAMDESIGN_OUT or <repo>/designs."""
    path = env_dir(OUT_ENV, DESIGNS).joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path


def _default(o):
    """json fallback: numpy scalars/arrays and Paths."""
    if hasattr(o, "tolist"):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    raise TypeError("not JSON serialisable: %r" % (type(o),))


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def save_json(obj, path, indent=1):
    """Write `obj` as UTF-8 JSON with sorted keys (numpy-safe), creating the folder; returns the path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=indent, sort_keys=True, default=_default)
    return path


def pmap(fn, jobs, workers=None):
    """`[fn(j) for j in jobs]` on a process pool, in order. workers=1 (or one job) runs serially in this process.
    `fn` must be a picklable module-level function. Numba/BLAS threads multiply with workers: keep
    workers * threads <= cores (beamdesign sets BLAS to one thread)."""
    jobs = list(jobs)
    workers = min(workers or os.cpu_count() or 1, len(jobs))
    if workers <= 1:
        return [fn(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(fn, jobs))


def key_hash(*parts):
    """Short stable hash of JSON-able parts (a spec dict, a case id, ...) for `cached`."""
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=_default).encode()).hexdigest()[:16]


def cached(path, key, compute, force=False):
    """Resume helper: return the result stored at `path` if its stored key equals `key`, else run `compute()`,
    store {"key", "result"} there and return the result. `force=True` always recomputes."""
    path = Path(path)
    if not force and path.exists():
        try:
            stored = load_json(path)
            if stored.get("key") == key:
                return stored["result"]
        except (ValueError, AttributeError):
            pass                                     # unreadable or foreign file: recompute
    result = compute()
    save_json(dict(key=key, result=result), path)
    return result
