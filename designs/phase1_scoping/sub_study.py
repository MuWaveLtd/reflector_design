"""Sub-reflector travel and precision for one offset Cassegrain dish over 10-30 m (fine distance set).
usage: python sub_study.py <D> <theta> <taper> <S> <horn_type> <out_dir> [k]
Travel: global settings search per distance; precision: in-band loss (points, at the 150 W cap) when the sub is
off its optimum by delta along / across the walk-free axis and along x / z."""
import sys, json, math, os

from reflector_design.beamdesign import core
sys.path.insert(0, "D:/rd-phase1")
import numpy as np
import reflector_design.beamdesign.__main__ as m
from reflector_design.beamdesign import designer as dz
D, th, tp, S, ht, out = sys.argv[1:7]
k = sys.argv[7] if len(sys.argv) > 7 else None
os.makedirs(out, exist_ok=True)
R = [10 + 2.5 * i for i in range(9)]
argv = ("--power 150 --freq 5.79GHz --antenna offset_cassegrain --rectenna-side 1 --distance %s --dish %s --settings-search global "
        "--horn-type %s --no-horn-search --workers 1" % (" ".join("%g" % r for r in R), D, ht)).split()
p = m.build_parser(); a = p.parse_args(argv); spec = m.spec_from_args(a, p)
choice = (float(th), float(tp), float(S)) + ((int(k),) if k else ())
spec.horn_theta0_deg = [choice[0]]; spec.horn_tapers_db = [choice[1]]; spec.horn_S = [choice[2]]
geo, fp, info, ad, ev = dz._operate(spec, float(D), choice)
rows = ev["rows"]; cases = ad.cases if hasattr(ad, "cases") else None
_, _, _, ad2, rect, cases = dz.build_adapter(spec, float(D), choice)
ua = ad2.ua; pu = (-ua[2], 0.0, ua[0])
def fb(s, c):
    f = ad2.field(s); kk, e = core._aim(ad2, f, c).score(rect, spec, c, ad2.lossf); return 100 * e["f_band"]
res = []
for c, r in zip(cases, rows):
    s = (r["sub_dx_mm"] / 1e3, r["sub_dz_mm"] / 1e3)
    base = fb(s, c); d = dict(R=c.R, dx=r["sub_dx_mm"], dz=r["sub_dz_mm"], along=1e3 * (s[0] * ua[0] + s[1] * ua[2]),
                              across=1e3 * (-s[0] * ua[2] + s[1] * ua[0]), inband=r["inband_pct"], base=base, loss={})
    for name, v in (("along", ua), ("across", pu), ("x", (1, 0, 0)), ("z", (0, 0, 1))):
        for mm in (0.5, 1, 2, 5, 10):
            w = max(base - fb((s[0] + sg * mm / 1e3 * v[0], s[1] + sg * mm / 1e3 * v[2]), c) for sg in (1, -1))
            d["loss"]["%s_%g" % (name, mm)] = round(w, 2)
    res.append(d); print(c.R, d["dx"], d["dz"], round(d["along"], 1), round(base, 1), {k_: v for k_, v in d["loss"].items() if k_.endswith("_1") or k_.endswith("_5")}, flush=True)
json.dump(dict(D=D, choice=choice, ua=ua, rows=res), open(out + "/sub_study.json", "w"), indent=1)
