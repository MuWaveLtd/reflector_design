"""GO density with the default ray mesh vs refined meshes, against the Tier C PO densities (PyPO + ours)."""
import json, math, os, sys, warnings
import numpy as np

from reflector_design.beamdesign import core
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade
warnings.simplefilter("ignore")
M = os.environ.get("PYPO_FULLSCALE", "/mnt/project-files/pypo_round2/fullscale")   # Tier C densities
d = json.load(open(ROOT + "/designs/compare35_newphysics/offset_cassegrain/design.json"))
for cid, kft, psi in (("C1a", 55, 20.0), ("C1b", 75, 20.0), ("C3", 75, 45.0)):
    R = (kft * 304.8 - 1300.0) / math.cos(math.radians(psi))
    prep = json.load(open(f"{M}/{cid}/prep.json")); s = tuple(x / 1e3 for x in prep["setting_mm"])
    spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=[R], angles=[psi], headings=[0.0])
    ad, rect, cases = trade.build(spec, d["dish_diameter_m"], tuple(d["choice"])); case = cases[0]
    dens = np.load(f"{M}/{cid}/densities.npz"); po = dens["ours_bn"]; ppo = dens["pypo_bn"]
    geo = ad.geo; T = (s[0], 0.0, s[1])
    def go(nm):
        f = geo.aperture_field(T, nmesh=nm)
        fld = core.PlanarField(f, geo.H, 0.0, lambda fct: geo.aperture_field(T, n=96 * fct, nmesh=nm), rect, geo.D)
        return np.asarray(trade._densities(ad, rect, fld, case))
    v0 = go(101)
    print(f"{cid}: stored GO reproduced to {100*np.max(abs(v0/dens['go']-1)):.4f} %; PO power ours {trade.case_power(spec, po)[0]/1e3:.3f} kW, PyPO {trade.case_power(spec, ppo)[0]/1e3:.3f} kW")
    for nm in (101, 201, 401, 801):
        v = go(nm); p = trade.case_power(spec, v)[0]
        r = po / v
        print(f"   GO nmesh {nm}: {p/1e3:.3f} kW, PO/GO mean {r.mean():.5f}, rms {100*np.sqrt(np.mean((r/r.mean()-1)**2)):.3f} % (shape only)", flush=True)
