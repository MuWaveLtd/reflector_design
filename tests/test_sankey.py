"""Power flow (beamdesign/sankey.py) and the Beam profile additions to view3d.beam: the flow conserves power at every
node, the line and horn nodes follow from the spec's feed-line loss alone (hand-chained in dB), each loss matches its dB
value from the spec / loss budget, the rectenna node is the saved row's rectenna power, and the band split agrees with
the saved coverage. The design's own loss budget is used for the radiated node, so that step is a bookkeeping check."""
import json
import math
import os
import urllib.request

import pytest

from reflector_design.beamdesign import view3d
from reflector_design.beamdesign import sankey
from reflector_design.tests.helpers import api_server



@pytest.fixture(scope="module")
def f(saved_designs):
    """Saved designs by the names this file uses ("range" is the 1 m offset Cassegrain at 10 m)."""
    return {"range": saved_designs["offset_cassegrain"], "slant": saved_designs["slant"]}


def _d(folder):
    with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
        return json.load(fh)


@pytest.mark.parametrize("k", ["range", "slant"])
def test_conservation_and_losses(f, k):
    d, fl = _d(f[k]), sankey.flows(f[k], 0)
    row, sp = d["operating"][0], d["spec"]
    W = {n["id"]: n["W"] for n in fl["nodes"]}
    for nid, w in W.items():
        out = sum(l["W"] for l in fl["links"] if l["s"] == nid)
        inn = sum(l["W"] for l in fl["links"] if l["t"] == nid)
        if nid != "source":
            assert inn == pytest.approx(w, abs=1e-3 * W["source"]), nid
        if out:
            assert out == pytest.approx(w, abs=1e-3 * W["source"]), nid
    src = row["source_W"]
    assert W["line"] == pytest.approx(src * (1 - 10 ** (-sp["line_loss_db"] / 10)), abs=2e-3 * src)
    # analytic chain: the horn receives the source power less the feed-line loss
    assert W["horn"] == pytest.approx(src * 10 ** (-sp["line_loss_db"] / 10), abs=2e-3 * src)
    tot = d["loss_budget"]["total_db"]
    assert W["rad"] == pytest.approx(W["horn"] * 10 ** (-tot / 10), abs=1e-4 * src)
    assert W["rect"] == pytest.approx(row["rectenna_W"], abs=0.01)
    # band split: in + below + above = rectenna, and the cell share is the saved coverage
    split = sum(W.get(x, 0) for x in ("inband", "below", "above"))
    assert split == pytest.approx(W["rect"], abs=1e-3 * W["rect"])
    assert fl["cells_inband_pct"] == pytest.approx(row["inband_pct"], abs=2.0)


def test_atmosphere_node(f):
    d, fl = _d(f["slant"]), sankey.flows(f["slant"], 0)
    W = {n["id"]: n["W"] for n in fl["nodes"]}
    psi = math.radians(d["operating"][0]["incidence_deg"])
    assert W["air"] / W["rad"] == pytest.approx(10 ** (-0.5 / (10 * math.cos(psi))), abs=1e-4)
    assert "atm" not in {n["id"] for n in sankey.flows(f["range"], 0)["nodes"]}


def test_bad_case(f):
    with pytest.raises(ValueError):
        sankey.flows(f["range"], 3)


def test_png_export(f, tmp_path):
    from reflector_design.beamdesign import plot_export
    r = sankey.export_png(f["slant"], 0)
    assert r["name"] in {x["name"] for x in plot_export.list_files(f["slant"])}   # the GUI can serve it
    out = str(tmp_path / "cli")
    assert sankey.main([f["range"], "--all", "--out", out, "--json"]) == 0
    assert os.path.isfile(os.path.join(out, "sankey_case0.png"))


def test_beam_profile_altitudes(f):
    b = view3d.beam(f["slant"], 0)
    row = _d(f["slant"])["operating"][0]
    assert b["alt_rx"] == pytest.approx(row["altitude_m"], abs=0.05)
    assert b["alt_site"] == pytest.approx(row["altitude_m"] - row["height_above_tx_m"], abs=0.05)
    alts = [p["alt"] for p in b["planes"]]
    assert alts == sorted(alts)
    assert all(len(p["map_full"]) == view3d.N_GRID and len(p["map_full"][0]) == view3d.N_GRID for p in b["planes"])
    assert all(max(max(r) for r in p["map_full"]) == 255 for p in b["planes"])
    assert view3d.beam(f["range"], 0)["alt_rx"] is None          # range geometry: no altitude


@pytest.mark.gui
def test_api(saved_designs, f):
    with api_server(saved_designs.root) as call:
        rid = "designs/t/offset_cassegrain"
        code, fl = call("/api/sankey?id=%s&case=0" % rid)
        assert (code, fl["i"]) == (200, 0)
        assert call("/api/sankey?id=%s&case=9" % rid)[0] == 501
        assert call("/api/sankey?id=designs/nope")[0] == 404
        code, r = call("/api/sankey", {"id": rid, "case": 0})
        assert code == 200
        with urllib.request.urlopen(call.base + "/api/plotfile?id=%s&name=%s" % (rid, r["name"]), timeout=60) as resp:
            assert resp.read(4) == b"\x89PNG"
