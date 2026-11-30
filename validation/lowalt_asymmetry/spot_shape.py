"""Spot width and lopsidedness (1-D cuts through the peak, mirrored about the half-power centre) at 55 kft for
today's, re-pointed and y-focus settings of the 35 m offset Cassegrain. Run from the repo root."""
import json, math, os, sys

from reflector_design.beamdesign import em
sys.path.insert(0, os.getcwd())
import numpy as np
from reflector_design.beamdesign import trade
from reflector_design.beamdesign.nearfield import fresnel_map
d = json.load(open(trade.DESIGNS["offset_cassegrain"]+"/design.json"))
R = (55*304.8-1300)/math.cos(math.radians(20))
spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=[R], angles=[20.0], headings=[0.0])
ad, rect, cases = trade.build(spec, d["dish_diameter_m"], d["choice"])
k = em.cfg.k
def cut(xs, ys, A, h, c0, other, n=241, span=60):
    g = np.linspace(-span, span, n)
    return g, np.array([abs(v[0]) for v in fresnel_map(xs, ys, A, h, R, list(c0 + g), [other])])
def metrics(s, shift=0.0, dd=0.0):
    f = ad.field(s); xs, ys, A, h = f.f
    A = np.asarray(A, complex) * np.exp(-0.5j*k*dd*np.asarray(ys)**2)[None, :]
    cx = f.cx + shift
    g, sx = cut(xs, ys, A, h, cx, 0.0)
    i = int(np.argmax(sx)); xc = cx + g[i]
    g, sx = cut(xs, ys, A, h, xc, 0.0)
    g, sy = cut(ys, xs, A.T, h, 0.0, xc)
    out = {}
    for name, sv in (("x", sx), ("y", sy)):
        p = sv / sv.max(); above = g[p >= 0.5]
        w = above.max() - above.min(); m = 0.5*(above.max()+above.min())
        mir = np.interp(2*m - g, g, p)
        sel = np.abs(g - m) <= 0.75*w
        out[name] = (round(w, 1), round(100*np.max(np.abs(p - mir)[sel]), 1))
    return dict(setting_mm=[round(1e3*x,1) for x in s], spot_x_m=round(xc - f.cx - shift, 1), x_w3dB_m_asym_pct=out["x"], y_w3dB_m_asym_pct=out["y"])
C = {"nominal (high-alt) -67/+25": ((-0.0672, 0.0251), 0, 0),
     "55kft h0 sweep robust": ((-0.3556, 0.1197), 0, 0),
     "55kft h90 sweep robust": ((0.2210, -0.1227), 0, 0),
     "55kft h0 re-point robust": ((-0.3278, 0.1227), -2.5, 0),
     "55kft h90 re-point robust": ((-0.2983, -0.1553), 101.0, 0),
     "55kft h90 y-focus robust": (ad.u_to_setting((-0.09, 0.0)), 0, -1.8e-4),
     "55kft h0 y-focus robust": (ad.u_to_setting((0.13, 0.0)), 0, -1.0e-4)}
for kname, (s, sh, dd) in C.items():
    print(kname, metrics(s, sh, dd), flush=True)
