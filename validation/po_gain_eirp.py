"""Gain, beamwidth and EIRP of a fixed-focus offset Gregorian: tool values vs vector PO (horn near-field source)."""
import json, math, os, sys
import numpy as np
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(_HERE))          # repository root (was a hard-coded Linux path)
sys.path.insert(0, _HERE)
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.designer import infer_choice
import reflector_design.validation.po_subreflector as P


def far(th, ph):
    """co-pol CP gain (dBic, per W radiated by the horn) in directions (th, ph) about +z"""
    rh = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)
    N = np.exp(1j * k * rh @ mp.T) @ Jm
    E = -1j * k * eta / (4 * math.pi) * (N - np.einsum("nc,nc->n", N, rh)[:, None] * rh)
    th_h = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], 1)
    ph_h = np.stack([-np.sin(ph), np.cos(ph), 0 * ph], 1)
    et, ep = np.einsum("nc,nc->n", E, th_h), np.einsum("nc,nc->n", E, ph_h)
    hands = [np.abs(et - 1j * s * ep) ** 2 / 2 for s in (1, -1)]
    co = max(hands, key=lambda h: h.max())
    xp = min(hands, key=lambda h: h.max())
    return 10 * np.log10(4 * math.pi * co / (2 * eta)), 10 * np.log10(4 * math.pi * xp / (2 * eta) + 1e-30)


def hpbw(phi_deg):
    t = np.radians(np.linspace(-15, 15, 1201))
    g, _ = far(np.abs(t), np.radians(np.where(t >= 0, phi_deg, phi_deg + 180)) * np.ones_like(t))
    i0 = int(np.argmax(g))
    lvl = g[i0] - 3
    l = i0
    while l > 0 and g[l] > lvl:
        l -= 1
    r = i0
    while r < len(g) - 1 and g[r] > lvl:
        r += 1
    return math.degrees(t[r] - t[l]), math.degrees(t[i0]), g
def cut(obs):
    E, H = P.radiate(obs, mp, J=Jm[None])
    return P.poynting(E[0], H[0])[:, 2] * p_horn * 10 ** (-other_db / 10)
def w3(S):
    i0 = int(np.argmax(S)); a = S >= S[i0] / 2
    l = i0
    while l > 0 and a[l - 1]:
        l -= 1
    r = i0
    while r < len(S) - 1 and a[r + 1]:
        r += 1
    return xs[r] - xs[l]


def main():
    global Jm, eta, g, k, mp, other_db, p_horn, xs
    _HERE = os.path.dirname(os.path.abspath(__file__))

    path, p_src = sys.argv[1], float(sys.argv[2])
    d = json.load(open(os.path.join(path, "design.json")))
    sd = {k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}
    sd["dish_diameter_m"] = d["dish_diameter_m"]
    spec = Spec(**sd).validate()
    lam, k, eta = em.cfg.lam, em.cfg.k, P.ETA
    geo, fp, info = og.make(spec, d["dish_diameter_m"], infer_choice(d))
    items = {i["item"]: i["loss_dB"] for i in d["loss_budget"]["items"]}
    other_db = d["loss_budget"]["total_db"] - items["sub diffraction"]     # PO computes the sub diffraction itself
    line = spec.line_loss_db
    p_horn = p_src * 10 ** (-line / 10)
    R = d["operating"][0]["range_m"]

    sp, sn, sa = P.og_sub_mesh(geo, lam / 12)
    feed = P.make_feed("nf", fp, geo.Fp, geo.feed_axis, 1)              # 1 W radiated by the horn
    Ei, Hi = feed.fields(sp)
    mp, mN = P.main_mesh(geo.f, geo.H, geo.D, lam / 4)
    _, Hm = P.radiate(mp, sp, J=(2 * np.cross(sn, Hi) * sa[:, None])[None])
    Jm = 2 * np.cross(mN, Hm[0])


    # peak search (the beam of an offset dual can squint by a fraction of a degree)
    tt, pp = np.meshgrid(np.radians(np.linspace(0, 2, 41)), np.radians(np.arange(0, 360, 10)))
    g, x = far(tt.ravel(), pp.ravel())
    ipk = int(np.argmax(g))
    g_dir = g[ipk]                                                      # PO directive gain incl. sub diffraction/spillover
    xpd = g_dir - far(np.array([tt.ravel()[ipk]]), np.array([pp.ravel()[ipk]]))[1][0]
    g_po = g_dir - other_db
    hx, sqx, _ = hpbw(0.0)
    hy, sqy, _ = hpbw(90.0)
    uniform = 10 * math.log10((math.pi * geo.D / lam) ** 2)

    # near field: on-axis density and -3 dB spot at the operating range (the beam peak is not at the ff peak direction)
    xs = np.linspace(-2.5, 2.5, 251) * max(1.0, R / 10)
    obs_x = np.stack([geo.H + xs, 0 * xs, np.full(xs.size, geo.z_ap + R)], 1)
    obs_y = np.stack([geo.H + 0 * xs, xs, np.full(xs.size, geo.z_ap + R)], 1)
    Sx, Sy = cut(obs_x), cut(obs_y)
    s_pk = max(Sx.max(), Sy.max())
    g_range = 10 * math.log10(4 * math.pi * R ** 2 * s_pk / p_horn)
    eirp = 10 * math.log10(p_horn) + g_po
    tool = d["performance"]["gain_dBic"]
    b = d["operating"][0]["beam"]
    print("== %s  (D %.2f m = %.1f lambda, 2D^2/lambda = %.1f m, operating range %.0f m = %.2f x 2D^2/lambda)" % (
        os.path.basename(path), geo.D, geo.D / lam, 2 * geo.D ** 2 / lam, R, R / (2 * geo.D ** 2 / lam)))
    print("   uniform-aperture limit %.2f dBi" % uniform)
    print("   gain  tool %.2f dBic | PO %.2f dBic (directive %.2f, minus %.2f dB surface/ohmic/bracket) | aperture eff PO %.1f %%"
          % (tool, g_po, g_dir, other_db, 100 * 10 ** ((g_po - uniform) / 10)))
    print("   HPBW  tool %.2f deg | PO %.2f (offset plane) x %.2f deg (cross plane); half-beamwidth %.2f / %.2f deg; squint %.2f/%.2f deg"
          % (b["bw3_x_deg"], hx, hy, hx / 2, hy / 2, sqx, sqy))
    print("   cross-pol (opposite hand) at peak: -%.1f dB" % xpd)
    print("   source %.1f W -> horn %.1f W (line %.2f dB) | EIRP far field %.2f dBW = %.2f dBm = %.0f W"
          % (p_src, p_horn, line, eirp, eirp + 30, 10 ** (eirp / 10)))
    print("   at %.0f m: peak density %.2f W/m2 -> effective gain %.2f dBic, effective EIRP %.2f dBW (%.0f W); -3 dB spot %.2f x %.2f m (tool %.2f m)"
          % (R, s_pk, g_range, 10 * math.log10(4 * math.pi * R ** 2 * s_pk), 4 * math.pi * R ** 2 * s_pk, w3(Sx), w3(Sy), b["bw3_x_m"]))


if __name__ == "__main__":
    main()
