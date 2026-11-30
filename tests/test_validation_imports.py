"""Import-and-smoke check of the validation scripts and test files (REFACTOR_PLAN §7 minors, task T10).

The refactor moved every type onto beamdesign.core / search / tolerance and deleted per-type code (designer stage
functions, common.best_setting, ...). A script that still calls a deleted function only fails when someone runs it.
This test catches that cheaply:
  1. import every validation script (module-level code only; the scripts keep their work under __main__), and
  2. for every `mod.name` attribute read in a script or test file where `mod` is a beamdesign module, check that the
     name still exists (AST walk, so calls inside functions that the import does not run are covered too).
"""
import ast
import glob
import importlib
import os
import sys
import types

import pytest

from reflector_design.tests.helpers import ROOT

sys.path.insert(0, os.path.join(ROOT, "validation"))   # run_gregorian_validation etc. import siblings by bare name

# Scripts not imported, with the reason (their attribute references are still checked statically below).
EXCLUDED = {
    # run their work at import (no __main__ guard): slow, print, or write files
    "balanis_benchmarks": "runs the benchmarks and prints ~100 lines at import",
    "goldstone_benchmark": "runs the benchmark at import",
    "slant_validation": "runs the slant validation (~5 s) at import",
    "polarisation_benchmark": "runs the benchmark at import",
    # read argv or missing files at import
    "po_gain_eirp": "reads sys.argv[1:3] (design folder, source W) at import",
    "po_design_plots": "reads sys.argv at import",
}

SCRIPTS = sorted(os.path.basename(f)[:-3] for f in glob.glob(os.path.join(ROOT, "validation", "*.py")))
TESTS = sorted(os.path.basename(f)[:-3] for f in glob.glob(os.path.join(ROOT, "tests", "test_*.py")))


def _bd_modules():
    """name -> module for every beamdesign module (imported, so aliases bound by the scripts resolve)."""
    import pkgutil
    import reflector_design.beamdesign as beamdesign
    out = {}
    for m in pkgutil.walk_packages(beamdesign.__path__, "beamdesign."):
        if ".gui" in m.name:
            continue
        try:
            out[m.name] = importlib.import_module(m.name)
        except Exception:      # optional deps (cadquery, PyPO): the scripts that need them are skipped the same way
            pass
    return out


def _aliases(tree, mods):
    """Names a source file binds to beamdesign modules: `import beamdesign.x as y`, `from beamdesign import x`,
    `from beamdesign.geometries import offset_gregorian as og`."""
    al = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for a in n.names:
                if a.name in mods and a.asname:
                    al[a.asname] = mods[a.name]
        elif isinstance(n, ast.ImportFrom) and n.module and n.module.startswith("beamdesign") and not n.level:
            for a in n.names:
                full = n.module + "." + a.name
                if full in mods:
                    al[a.asname or a.name] = mods[full]
    return al


def _missing(path, mods):
    tree = ast.parse(open(path, encoding="utf-8").read(), path)
    al = _aliases(tree, mods)
    bad = set()
    for n in ast.walk(tree):
        if (isinstance(n, ast.Attribute) and isinstance(n.ctx, ast.Load) and isinstance(n.value, ast.Name)
                and n.value.id in al and not hasattr(al[n.value.id], n.attr)):
            bad.add("%s.%s (line %d)" % (n.value.id, n.attr, n.lineno))
    return sorted(bad)


@pytest.fixture(scope="module")
def mods():
    return _bd_modules()


@pytest.mark.parametrize("name", [s for s in SCRIPTS if s not in EXCLUDED])
def test_import_validation_script(name, monkeypatch):
    monkeypatch.setattr(sys, "argv", [name + ".py"])
    assert isinstance(importlib.import_module("validation." + name), types.ModuleType)


@pytest.mark.parametrize("path", [os.path.join("validation", s + ".py") for s in SCRIPTS]
                         + [os.path.join("tests", t + ".py") for t in TESTS])
def test_beamdesign_names_exist(path, mods):
    assert _missing(os.path.join(ROOT, path), mods) == []


def test_exclusions_are_real_files():
    assert set(EXCLUDED) <= set(SCRIPTS)
