"""Shared pytest fixtures. Helpers live in tests/helpers.py."""
import copy
import os
import shutil

import pytest

from reflector_design.beamdesign import horn
from reflector_design.beamdesign import em
from reflector_design.tests.helpers import ROOT, designed

os.environ.setdefault("MPLBACKEND", "Agg")


@pytest.fixture(autouse=True)
def _restore_global_state():
    """em.cfg (frequency) and the horn module state are process globals; restore them after every test."""
    cfg = copy.copy(em.cfg.__dict__)
    horn_state = [list(s) for s in (horn._KIND, horn._MODEL, horn._GUIDE, horn._PHYS)]
    yield
    em.cfg.__dict__.clear()
    em.cfg.__dict__.update(cfg)
    for cur, saved in zip((horn._KIND, horn._MODEL, horn._GUIDE, horn._PHYS), horn_state):
        cur[:] = saved


@pytest.fixture
def golden_design():
    """golden_design(name) -> absolute folder of a saved design under designs/; skips when the folder is missing
    (designs/ is not fully tracked)."""
    def get(name):
        folder = os.path.join(ROOT, name)
        if not os.path.isfile(os.path.join(folder, "design.json")):
            pytest.skip("saved design %s not available" % name)
        return folder
    return get


# 1 m, 10 m designs shared by the view3d and sankey tests, written once per session under <root>/designs/t/<name>
_SAVED_SPECS = {
    "offset": dict(antenna="offset"),
    "offset_cassegrain": dict(antenna="offset_cassegrain"),
    "cassegrain": dict(antenna="cassegrain"),
    "slant": dict(antenna="offset", geometry="slant", distances_m=[], altitudes_m=[12.0], ground_offsets_m=[3.0],
                  rectenna_shape="square", atmos_zenith_loss_db=0.5),
}


class SavedDesigns:
    def __init__(self, root):
        self.root, self._paths = root, {}

    def __getitem__(self, name):
        if name not in self._paths:
            from reflector_design.beamdesign import write
            spec = dict(power_w=200, freq_hz=5.79e9, distances_m=[10], dish_diameter_m=1.0)
            spec.update(_SAVED_SPECS[name])
            folder = os.path.join(self.root, "designs", "t", name)
            write(designed(**spec), folder)
            self._paths[name] = folder
        return self._paths[name]


@pytest.fixture(scope="session")
def saved_designs(tmp_path_factory):
    """Mapping name -> folder of a freshly designed and written 1 m design (built on first use, once per session);
    the library root for the GUI server is ``saved_designs.root``."""
    root = str(tmp_path_factory.mktemp("saved_designs"))
    yield SavedDesigns(root)
    shutil.rmtree(root, ignore_errors=True)
