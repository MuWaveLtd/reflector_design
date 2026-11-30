"""Shared test helpers (importable from any test as ``from helpers import ...``; tests/ is on sys.path)."""
import contextlib
import functools
import json
import os
import threading
import urllib.error
import urllib.request

from reflector_design.beamdesign import horn
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer, em

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Phase 3 (CLAUDE.md): 5.8 GHz, 0.75 dB feed line. Phase 1 kept 5.79 GHz and the Spec default 0.94 dB.
PHASE3_FREQ_HZ, PHASE3_LINE_LOSS_DB = 5.8e9, 0.75
PHASE1_FREQ_HZ = 5.79e9


def requires_design(*folders):
    """Skip marker (unittest classes and pytest functions alike) for tests that read saved designs under designs/,
    which is not fully tracked: one uniform reason when a folder is missing."""
    import pytest
    missing = [f for f in folders if not os.path.isfile(os.path.join(ROOT, f, "design.json"))]
    return pytest.mark.skipif(bool(missing), reason="saved design not available: %s" % ", ".join(missing))


def make_spec(**kw):
    """Phase 3 Spec: 200 W, 5.8 GHz, 10 m, 0.75 dB line loss; any field can be overridden. Not validated."""
    base = dict(power_w=200, freq_hz=PHASE3_FREQ_HZ, distances_m=[10], line_loss_db=PHASE3_LINE_LOSS_DB)
    base.update(kw)
    return Spec(**base)


def phase1_spec(**kw):
    """Phase 1 Spec: 200 W, 5.79 GHz, Spec default line loss (0.94 dB). Not validated."""
    base = dict(power_w=200, freq_hz=PHASE1_FREQ_HZ)
    base.update(kw)
    return Spec(**base)


def load_design(folder, **override):
    """(spec, geo, fp, info) of a saved design (folder relative to the repo root), rebuilt as the designer does.
    Sets the module frequency and horn physics/type; fields in ``override`` replace those of the saved Spec."""
    with open(os.path.join(ROOT, folder, "design.json"), encoding="utf-8") as fh:
        d = json.load(fh)
    sd = {k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}
    sd.update(override)
    spec = Spec(**sd).validate()
    em.set_frequency(spec.freq_hz)
    horn.use_physics("full")
    horn.use(spec.horn_type)
    return (spec,) + tuple(designer._build(spec, d["dish_diameter_m"], tuple(d["choice"])))


@functools.lru_cache(maxsize=None)
def _designed(items):
    from reflector_design.beamdesign import design
    thaw = lambda v: list(v) if isinstance(v, tuple) else v
    return design(Spec(**{k: thaw(v) for k, v in items}), verbose=False)


def designed(**spec):
    """design() of Spec(**spec), cached per process by the Spec arguments (lists are frozen to tuples)."""
    freeze = lambda v: tuple(v) if isinstance(v, list) else v
    return _designed(tuple(sorted((k, freeze(v)) for k, v in spec.items())))


@contextlib.contextmanager
def api_server(root):
    """GUI server on a free local port serving the library under ``root``; yields ``call(path, body=None)`` that
    returns (status, parsed JSON) for GET (no body) or POST (JSON body), HTTP errors included."""
    from reflector_design.beamdesign.gui.server import Library, Jobs, make_handler, _Server
    lib = Library(root)
    httpd = _Server(("127.0.0.1", 0), make_handler(lib, Jobs(lib)))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = "http://127.0.0.1:%d" % httpd.server_address[1]

    def call(path, body=None):
        req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                     headers={"Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())
    call.base = base
    try:
        yield call
    finally:
        httpd.shutdown()
        httpd.server_close()
