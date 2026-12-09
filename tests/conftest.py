"""Shared pytest fixtures. Helpers live in tests/helpers.py."""
import os
import shutil

import pytest

from beamdesign import horn
from beamdesign import em
from helpers import ROOT, designed

os.environ.setdefault("MPLBACKEND", "Agg")


@pytest.fixture(autouse=True)
def _restore_global_state():
    """Restore the current execution context's frequency and horn configuration after every test."""
    frequency = em._snapshot_context()
    horn_configuration = horn._snapshot_context()
    yield
    em._restore_context(frequency)
    horn._restore_context(horn_configuration)


@pytest.fixture
def golden_design():
    """golden_design(name) -> tracked regression fixture under designs/, or skip if unavailable."""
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
            from beamdesign import write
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
