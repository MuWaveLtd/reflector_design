"""Solar heating and thermal deformation of the 35 m offset Cassegrain (Phase 3) and what it does to the beam.

1 temperatures   steady energy balances (solar absorption, convection h = 5.7 + 3.8 v (McAdams, as in Duffie & Beckman),
                 long-wave exchange with a Swinbank clear sky) for panels (two nodes: front skin, back) and truss
                 members (round tubes, one side sunlit), per coating; thermal time constants
2 deformation    thermoelastic fields, all exact or first order in alpha dT:
                   uniform soak         u = e (P - B)                          (homologous: a pure scaling)
                   linear gradient g    u = a[(g.r) r - r^2 g / 2], w = a g x r (the stress-free field of a free body
                                        with a linear temperature: strain = a (g.r) I)
                   backup front-back    shell curvature change kappa = a dT / h, u = -kappa s^2 / 2 along the hub normal
                   boom bending         the same linear field across the boom depth, evaluated at its tip; the feed
                                        and the sub ride on the tip frame (rigidly attached)
                   panel curl           each panel (corner supported) a spherical cap of curvature a dT_p / t_p
                 Everything is moved into the frame of the feed (the horn and the sub ride the boom), so the main-dish
                 normal map and the sub translation are what the GO trace sees. The sub's own expansion (about its
                 centre) is folded in as the rest of the antenna contracting about the sub centre.
3 effect         validation/tolerance_study machinery: least power for 80 % of the wing in a band narrowed by 0.1 dB
                 each side, with the tracking loop re-pointing the beam (rectenna offset searched), (a) the sub at its
                 re-tuned setting + the thermal move, (b) the sub re-focused (walk-free axis, y and its normal, with
                 re-pointing at each trial). Ratios to the same search on the undeformed beam. Runs in parallel.

    python -m validation.thermal_study > validation/thermal_study.log
Outputs validation/thermal_maps/*.csv (x_m, y_m, normal_mm; + away from the focus; beamdesign/surface_map.py format)
and validation/thermal_maps/summary.json (every case: Zernike content, sub move, power ratios, the CSV name).
"""
import json, math, os, time
import numpy as np
from scipy.optimize import fsolve
from reflector_design.beamdesign import surface_map
from reflector_design.beamdesign import em
from reflector_design.validation.tolerance_study import (DESIGN, FINE, setup, retuned_settings, vals, least_power, best_coverage, cost,
                                        with_path, dish_coords)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "thermal_maps")
SB = 5.670e-8
ALPHA = {"aluminium": 23.6e-6, "steel": 12.0e-6, "CFRP": 1.0e-6}         # 1/K; CFRP quasi-isotropic HM, 0.5-2e-6
RHO_C = {"aluminium": (2700, 900), "steel": (7850, 490), "CFRP": (1600, 900)}
# (solar absorptance, IR emittance). White paints 0.15-0.39 (Henninger 1984, NASA RP-1121); the rest assumed
COATING = {"white paint (new)": (0.25, 0.90), "white paint (aged)": (0.40, 0.90), "etched Al": (0.40, 0.20),
           "galvanised steel": (0.65, 0.25), "bare CFRP (black)": (0.90, 0.85)}
TA_DAY, TA_NIGHT = 293.0, 283.0
G_NOON, G_LOW = 1000.0, 700.0                         # W/m^2 direct normal at the 1300 m site: high sun, ~15 deg sun
H_BACKUP = 2.0                                        # backup-structure depth (m), container-deployable 35 m dish
D_BOOM = 1.0                                          # sub/feed boom depth (m)
PANEL_L, PANEL_T = 2.0, 0.05                          # panel side (container width) and effective depth (m)
K_PANEL = {"aluminium": 30.0, "CFRP": 10.0}           # front-to-back conductance of a panel (W/m^2 K), assumed
ALLOC = 1.03                                          # thermal share of the required-power budget
STEEL_K = (1.0, 3.0, 10.0, 30.0)                      # scan levels in steel-equivalent kelvin (a dT = 12e-6 x K)


# ---------------------------------------------------------------- 1 temperatures
def h_conv(v):
    return 5.7 + 3.8 * v


def t_sky(ta):
    return 0.0552 * ta ** 1.5                          # Swinbank (1963), clear sky


def panel_temps(a_s, eps_f, eps_b, G, v, ta, K):
    """(front - air, back - air, front - back) K of a panel: sun and sky on the front, air and structure (at air) behind."""
    h, ts = h_conv(v), t_sky(ta)

    def F(T):
        tf, tb = T
        return [a_s * G + eps_f * SB * (ts ** 4 - tf ** 4) - h * (tf - ta) - K * (tf - tb),
                K * (tf - tb) - h * (tb - ta) - eps_b * SB * (tb ** 4 - ta ** 4)]
    tf, tb = fsolve(F, [ta, ta])
    return tf - ta, tb - ta, tf - tb


def member_rise(a_s, eps, G, v, ta=TA_DAY):
    """Rise (K) of a round tube lit from one side: a G d = (h_c + h_r) pi d dT."""
    return a_s * G / (math.pi * (h_conv(v) + 4 * eps * SB * ta ** 3))


def time_constant_min(mat, wall_m, v, eps=0.9, ta=TA_DAY):
    rho, c = RHO_C[mat]
    return rho * c * wall_m / (h_conv(v) + 4 * eps * SB * ta ** 3) / 60


# ---------------------------------------------------------------- 2 deformation
class Geo:
    def __init__(self, geo):
        from reflector_design.beamdesign.pypo_link import rim_points
        self.f, self.H, self.D = geo.f, geo.H, geo.D
        self.B = np.array([geo.H, 0.0, geo.H ** 2 / (4 * geo.f)])          # backup hub (mount and boom root)
        self.S = rim_points(geo, 72).mean(0)                               # sub centre (boom tip frame)
        self.Fp = np.array(geo.Fp, float)                                  # feed phase centre (on the tip frame)
        self.n_hub = self.n_in(self.B)
        self.bhat = (self.S - self.B) / np.linalg.norm(self.S - self.B)

    def P(self, X, Y):
        return np.stack([X, Y, (X * X + Y * Y) / (4 * self.f)], -1)

    def n_in(self, P):
        n = np.stack([-P[..., 0] / (2 * self.f), -P[..., 1] / (2 * self.f), np.ones(P.shape[:-1])], -1)
        return n / np.linalg.norm(n, axis=-1, keepdims=True)


def lin_u(P, r0, ag):
    r = P - r0
    return (r @ ag)[..., None] * r - 0.5 * (r * r).sum(-1)[..., None] * ag


def lin_w(P, r0, ag):
    return np.cross(ag, P - r0)


def build(G, par):
    """(delta(X, Y) -> normal deviation m, sub translation 3-vector m) in the feed frame for strain parameters par:
    e_dish, ag_dish (1/m), kappa_fb (1/m), e_boom, ag_boom (1/m), e_sub, kappa_p (1/m), rigid (t, w) for the check."""
    g = dict(e_dish=0.0, ag_dish=np.zeros(3), kappa_fb=0.0, e_boom=0.0, ag_boom=np.zeros(3), e_sub=0.0, kappa_p=0.0,
             rigid=(np.zeros(3), np.zeros(3)))
    g.update(par)
    t_r, w_r = (np.asarray(x, float) for x in g["rigid"])
    B, S, Fp = G.B, G.S, G.Fp

    def u_dish(P):
        r = P - B
        s2 = (r * r).sum(-1) - (r @ G.n_hub) ** 2
        return (g["e_dish"] * r + lin_u(P, B, g["ag_dish"]) - 0.5 * g["kappa_fb"] * s2[..., None] * G.n_hub
                - g["e_sub"] * (P - S) + t_r + np.cross(w_r, r))
    tip_u, tip_w = lin_u(S, B, g["ag_boom"]), lin_w(S, B, g["ag_boom"]) + w_r

    def u_boom(P):
        return g["e_boom"] * (P - B) + tip_u + np.cross(tip_w, P - S) + t_r + np.cross(w_r, S - B)
    uF = u_boom(Fp) - g["e_sub"] * (Fp - S)
    t_sub = u_boom(S) - uF - np.cross(tip_w, S - Fp)

    def delta(X, Y):
        P = G.P(np.asarray(X, float), np.asarray(Y, float))
        up = u_dish(P) - uF - np.cross(tip_w, P - Fp)
        d = -(up * G.n_in(P)).sum(-1)
        if g["kappa_p"]:
            x0, y0 = G.H - G.D / 2, -G.D / 2
            u = np.mod(P[..., 0] - x0, PANEL_L) - PANEL_L / 2
            v = np.mod(P[..., 1] - y0, PANEL_L) - PANEL_L / 2
            d = d - 0.5 * g["kappa_p"] * (PANEL_L ** 2 / 2 - u * u - v * v)      # corners on the adjusters; hot front bulges
        return d
    return delta, t_sub


def self_checks(G):
    rng = np.random.default_rng(0)
    X, Y = np.meshgrid(np.linspace(8, 41, 30), np.linspace(-17, 17, 30), indexing="ij")
    on = np.hypot(X - G.H, Y) <= G.D / 2
    d, t = build(G, dict(rigid=(rng.normal(0, 1e-3, 3), rng.normal(0, 1e-4, 3))))
    assert np.abs(d(X, Y)[on]).max() < 1e-12 and np.abs(t).max() < 1e-12, "rigid motion must leave no deformation"
    d, t = build(G, dict(e_dish=3e-4, e_boom=3e-4, e_sub=3e-4))
    assert np.abs(d(X, Y)[on]).max() < 1e-12 and np.abs(t).max() < 1e-12, "uniform expansion must be homologous"
    ag, P0, hh = rng.normal(0, 1e-5, 3), np.array([20.0, 3.0, 5.0]), 1e-3       # linear field: strain (ag.r) I, w = curl/2
    J = np.array([(lin_u(P0 + hh * e, G.B, ag) - lin_u(P0 - hh * e, G.B, ag)) / (2 * hh) for e in np.eye(3)]).T
    assert np.allclose(0.5 * (J + J.T), (ag @ (P0 - G.B)) * np.eye(3), atol=1e-12), "linear field is not stress free"
    curl = np.array([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]])
    assert np.allclose(0.5 * curl, lin_w(P0, G.B, ag), atol=1e-12), "rotation formula"
    return "self-checks passed: rigid motion -> 0, uniform expansion -> 0 (homology), linear field strain = a (g.r) I, w = curl/2"


def zernike_fit(G, delta, h=0.25):
    xs = np.arange(G.H - G.D / 2 + h / 2, G.H + G.D / 2, h)
    X, Y = np.meshgrid(xs, xs - G.H, indexing="ij")
    r, th = np.hypot(X - G.H, Y) / (G.D / 2), np.arctan2(Y, X - G.H)
    on = r <= 1
    d = delta(X, Y)[on]
    names = list(surface_map.ZERNIKE)
    A = np.stack([surface_map.ZERNIKE[k](r[on], th[on]) for k in names], -1)
    c = np.linalg.lstsq(A, d, rcond=None)[0]
    res = d - A @ c
    no_pt = d - A[:, :3] @ c[:3]
    return dict(rms_mm=round(1e3 * float(d.std()), 4), rms_no_tilt_mm=round(1e3 * float(no_pt.std()), 4),
                residual_mm=round(1e3 * float(res.std()), 4),
                zernike_mm={k: round(1e3 * float(v), 4) for k, v in zip(names, c) if k != "piston"})


def write_csv(G, delta, name, h):
    xs = np.arange(G.H - G.D / 2 - h, G.H + G.D / 2 + 1.5 * h, h)
    ys = np.arange(-G.D / 2 - h, G.D / 2 + 1.5 * h, h)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    on = np.hypot(X - G.H, Y) <= G.D / 2 + 1.01 * h          # one ring outside the rim, so the hull covers the dish
    d = delta(X, Y)
    path = os.path.join(OUT, name + ".csv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("x_m,y_m,normal_mm\n")
        for x, y, v in zip(X[on], Y[on], d[on]):
            fh.write("%.4f,%.4f,%.5f\n" % (x, y, 1e3 * v))
    return os.path.relpath(path, os.path.dirname(OUT)).replace("\\", "/")


# ---------------------------------------------------------------- 3 effect
PT_STEPS = (2.0, 0.8, 0.2, 0.05)                     # rectenna offset steps (m): the tracking loop re-points
PT_INNER = (0.5, 0.1, 0.03)
SUB_STEPS = (0.05, 0.02, 0.005, 0.001)               # sub steps (m) along the walk-free axis, y and its normal


def sub_basis(C):
    a = math.radians(C["d"]["geometry"]["sub_move_axis_deg"])
    return np.array([[math.cos(a), 0, math.sin(a)], [0, 1.0, 0], [-math.sin(a), 0, math.cos(a)]])


def search(C, case, field_at, T, refocus, starts=((0.0, 0.0),), sub0=(0.0, 0.0, 0.0)):
    """Least-power search. Pointing (rectenna offset cx, cy: the tracking loop) from the better of the starts; with
    refocus, an outer pattern search on the sub (offset from T, starting at sub0) along the walk-free axis, y and its
    normal, re-pointing at every trial sub position (a sub move also steers the beam).
    Returns (least power, best coverage, [sub dx, dy, dz, cx, cy])."""
    cache = {}

    def ev(sub, pt):
        k = tuple(round(v, 7) for v in sub)
        if k not in cache:
            cache[k] = field_at(tuple(T[i] + sub[i] for i in range(3)))
        v = vals(C, cache[k], case, pt[0], pt[1])
        return cost(C, v), v

    def pointing(sub, pts, steps):
        cb, vb, pb = math.inf, None, None
        for p in pts:
            c_, v_ = ev(sub, p)
            if c_ < cb:
                cb, vb, pb = c_, v_, list(p)
        for st in steps:
            moved = True
            while moved:
                moved = False
                for ax in (0, 1):
                    for sg in (1, -1):
                        p = list(pb)
                        p[ax] += sg * st
                        c_, v_ = ev(sub, p)
                        if c_ < cb * (1 - 1e-4):
                            cb, vb, pb, moved = c_, v_, p, True
        return cb, vb, pb
    sub = np.asarray(sub0, float)
    cb, vb, pb = pointing(sub, starts, PT_STEPS)
    if refocus:
        E = sub_basis(C)
        for st in SUB_STEPS:
            moved = True
            while moved:
                moved = False
                for ax in range(3):
                    for sg in (1, -1):
                        s_ = sub + sg * st * E[ax]
                        c_, v_, p_ = pointing(s_, (pb,), PT_INNER)
                        if c_ < cb * (1 - 1e-4):
                            sub, cb, vb, pb, moved = s_, c_, v_, p_, True
    return least_power(C, vb), best_coverage(C, vb), list(sub) + list(pb)


def baseline(C, case, T0):
    plain = lambda Tq: C["geo"].aperture_field(Tq)
    return search(C, case, plain, T0, False)[0], search(C, case, plain, T0, True)


def score(C, G, delta, t_sub, settings, delta_fine=None):
    """Per altitude: least power for the target (band narrowed by 0.1 dB each side: no knife edge) with the sub fixed
    (setting + thermal move) and re-focused, each against the same search on the undeformed beam (fixed: the re-tuned
    setting, re-pointed; re-focused: the best sub position near it). The re-tuned setting is not the least-power one,
    so a deformation of one sign can lower the fixed-sub power; the shape scans take the worse of both signs.
    delta_fine: the full map with small-scale (panel) terms; the search runs on the smooth map on the design grid and
    the fine grid gives the extra factor full / smooth at the settings found."""
    geo = C["geo"]
    out = []
    for case, r in zip(C["cases"], C["rows"]):
        alt = round(r["altitude_m"] / 0.3048 / 1e3)
        T0 = (settings[alt][0] / 1e3, 0.0, settings[alt][1] / 1e3)
        if alt not in BASE:
            BASE[alt] = baseline(C, case, T0)
        p0f, (p0r, _, x0r) = BASE[alt]

        def field_at(Tq, d=delta, kw={}):
            fq = geo.aperture_field(Tq, **kw)
            X, Y, ch, _, _, _ = dish_coords(geo, fq[0], fq[1])
            return with_path(fq, 2 * d(X, Y) * ch)
        T = tuple(T0[i] + t_sub[i] for i in range(3))
        # pointing guess: a path slope s moves the spot by s R (plane fit of the path, weighted by |A|^2)
        fq = geo.aperture_field(T)
        X, Y, ch, _, _, _ = dish_coords(geo, fq[0], fq[1])
        w = np.abs(np.asarray(fq[2])).ravel() ** 2
        A_ = np.c_[np.ones(X.size), X.ravel(), Y.ravel()] * np.sqrt(w)[:, None]
        sl = np.linalg.lstsq(A_, (2 * delta(X, Y) * ch).ravel() * np.sqrt(w), rcond=None)[0]
        guess = (sl[1] * case.R, sl[2] * case.R)
        pf, cf, xf = search(C, case, field_at, T, False, ((0.0, 0.0), guess))
        # re-focus: from the undeformed beam's re-focused sub position (the thermal move undone), re-pointed
        sub0 = tuple(x0r[i] - t_sub[i] for i in range(3))
        pr, cr, xr = search(C, case, field_at, T, True, ((xf[3] + x0r[3], xf[4] + x0r[4]), (xf[3], xf[4])), sub0)
        if not pr < pf:
            pr, cr, xr = pf, cf, xf                       # staying at the setting is always an option
        rec = dict(altitude_kft=alt, ratio_fixed=round(pf / p0f, 4) if math.isfinite(pf) else math.inf, best_cov_fixed=round(cf, 4),
                   repoint_m=[round(xf[3], 2), round(xf[4], 2)], repoint_guess_m=[round(guess[0], 2), round(guess[1], 2)],
                   repoint_mdeg=round(1e3 * math.degrees(math.hypot(xf[3], xf[4]) / case.R), 2),
                   ratio_refocused=round(pr / p0r, 4) if math.isfinite(pr) else math.inf, best_cov_refocused=round(cr, 4),
                   sub_command_change_mm=[round(1e3 * (xr[i] - x0r[i]), 1) for i in range(3)],
                   source_kW_fixed=round(pf * C["line"] / 1e3, 1), source_kW_refocused=round(pr * C["line"] / 1e3, 1))
        if delta_fine is not None:
            for lab, x in (("fixed", xf), ("refocused", xr)):
                Tq = tuple(T[i] + x[i] for i in range(3))
                pa = least_power(C, vals(C, field_at(Tq, delta_fine, FINE), case, x[3], x[4]))
                pb = least_power(C, vals(C, field_at(Tq, delta, FINE), case, x[3], x[4]))
                fac = pa / pb if math.isfinite(pa) and math.isfinite(pb) else math.inf
                rec["fine_factor_" + lab] = round(fac, 4)
                rec["ratio_" + lab] = round(rec["ratio_" + lab] * fac, 4)
        out.append(rec)
    return out


BASE = {}
WORK = {}


def worst(rows, k, lo_kft=0):
    return max(r[k] for r in rows if r["altitude_kft"] >= lo_kft)


def run_case(C, G, settings, name, par, csv=None):
    delta, t_sub = build(G, par)
    z = zernike_fit(G, delta)
    if par.get("kappa_p"):
        rows = score(C, G, build(G, dict(par, kappa_p=0.0))[0], t_sub, settings, delta)
    else:
        rows = score(C, G, delta, t_sub, settings)
    rec = dict(name=name, par={k: (list(np.round(np.asarray(v) * 1e6, 4)) if np.ndim(v) else round(v * 1e6, 4))
                               for k, v in par.items()}, par_units="1e-6 (strain) or 1e-6/m (gradient, curvature)",
               sub_thermal_move_mm=[round(1e3 * v, 2) for v in t_sub], **z, altitudes=rows,
               worst_ratio_fixed=worst(rows, "ratio_fixed"), worst_ratio_refocused=worst(rows, "ratio_refocused"),
               worst_65_75_fixed=worst(rows, "ratio_fixed", 65), worst_65_75_refocused=worst(rows, "ratio_refocused", 65))
    if par.get("kappa_p"):          # independent check: the panel pattern scatters far off the wing, so Ruze applies
        rec["ruze_check_panel"] = round(math.exp((2 * em.cfg.k * z["residual_mm"] / 1e3) ** 2 * 0.875), 4)
    if csv:
        rec["csv"] = write_csv(G, delta, csv, 0.25 if par.get("kappa_p") else 0.5)     # 8 points per 2 m panel
    return rec


def prepare():
    C = setup(DESIGN)
    C["lo"], C["hi"] = C["lo"] * 10 ** 0.01, C["hi"] / 10 ** 0.01         # keep a +-0.1 dB level margin (no knife edge)
    return C, Geo(C["geo"]), retuned_settings(DESIGN)


def init_worker(base):
    WORK["ctx"] = prepare()
    BASE.update(base)


def job(args):
    C, G, settings = WORK["ctx"]
    return run_case(C, G, settings, *args)


def perp(v, axis):
    v = np.asarray(v, float) - (np.dot(v, axis)) * axis
    return v / np.linalg.norm(v)


def allowed(levels, ratios, lim=ALLOC):
    """Level (same units) where the ratio reaches lim: sqrt(ln ratio) is ~linear in the deformation amplitude."""
    y = [math.sqrt(max(math.log(r), 0.0)) if math.isfinite(r) else 10.0 for r in ratios]
    yl = math.sqrt(math.log(lim))
    prev = (0.0, 0.0)
    for x_, y_ in zip(levels, y):
        if y_ >= yl:
            return prev[0] + (x_ - prev[0]) * (yl - prev[1]) / (y_ - prev[1])
        prev = (x_, y_)
    return float("inf")


def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    C, G, settings = prepare()
    print(self_checks(G))
    for case, r in zip(C["cases"], C["rows"]):                     # baselines once, shared with the workers
        alt = round(r["altitude_m"] / 0.3048 / 1e3)
        BASE[alt] = baseline(C, case, (settings[alt][0] / 1e3, 0.0, settings[alt][1] / 1e3))
        print("baseline %d kft: fixed %.1f kW, re-focused %.1f kW (sub %s mm from the setting)" % (
            alt, BASE[alt][0] * C["line"] / 1e3, BASE[alt][1][0] * C["line"] / 1e3, [round(1e3 * v, 1) for v in BASE[alt][1][2][:3]]), flush=True)
    print("geometry: hub B %s, sub centre S %s, feed %s m; boom |S - B| %.1f m; feed %.1f m off the boom axis"
          % (np.round(G.B, 2), np.round(G.S, 2), np.round(G.Fp, 2), np.linalg.norm(G.S - G.B),
             np.linalg.norm((G.Fp - G.B) - np.dot(G.Fp - G.B, G.bhat) * G.bhat)))
    summary = dict(design=DESIGN, settings="re-tuned (max margin)", alloc_power_ratio=ALLOC, alpha_per_K=ALPHA)

    # 1 temperatures
    temps = []
    for coat, (a_s, eps) in COATING.items():
        for v in (1.0, 3.0, 8.0):
            pf = panel_temps(a_s, eps, 0.9, G_NOON, v, TA_DAY, 30.0)
            pn = panel_temps(a_s, eps, 0.9, 0.0, v, TA_NIGHT, 30.0)
            temps.append(dict(coating=coat, wind_m_s=v, panel_front_rise_K=round(pf[0], 2), panel_front_back_K=round(pf[2], 2),
                              night_front_K=round(pn[0], 2), night_front_back_K=round(pn[2], 2),
                              member_sunlit_low_sun_K=round(member_rise(a_s, eps, G_LOW, v), 2),
                              member_sunlit_noon_K=round(member_rise(a_s, eps, G_NOON, v), 2)))
            print("temps", json.dumps(temps[-1]))
    summary["temperatures"] = temps
    summary["time_constants_min"] = {"%s wall %g mm, wind %g" % (m, 1e3 * w, v): round(time_constant_min(m, w, v), 1)
                                     for m, w in (("steel", 0.008), ("aluminium", 0.004), ("aluminium", 0.002), ("CFRP", 0.003))
                                     for v in (1.0, 3.0)}
    print("time constants (min):", json.dumps(summary["time_constants_min"]))
    # sun focusing on the feed (specular dish, sun on boresight): the sun's image at the feed focus, diameter |M| f 0.0093
    A_ap = math.pi * (G.D / 2) ** 2
    img = abs(C["d"]["geometry"]["magnification"]) * G.f * math.radians(0.533)
    summary["sun_focusing"] = dict(aperture_m2=round(A_ap, 1), sun_image_at_feed_m=round(img, 2),
                                   suns_at_feed_specular=round(A_ap / (math.pi * img ** 2 / 4), 0),
                                   suns_on_sub_specular=round(A_ap / (5.25 * 4.03 * math.pi / 4), 0))
    print("sun focusing:", json.dumps(summary["sun_focusing"]))

    # 2-3 unit shapes, scanned in steel-equivalent kelvin
    a_st = ALPHA["steel"]
    side_x, side_y = np.array([1.0, 0, 0]), np.array([0, 1.0, 0])
    boom_in = perp([0, 0, 1.0], G.bhat)              # across the boom in the offset plane (its upper face lit by a high sun)
    shapes = {
        "uniform soak, one material (homology check)": lambda K: dict(e_dish=a_st * K, e_boom=a_st * K, e_sub=a_st * K),
        "boom vs backup (boom warmer)": lambda K: dict(e_boom=a_st * K),
        "sub vs structure (sub warmer / higher alpha)": lambda K: dict(e_sub=a_st * K),
        "backup front-back (front warmer)": lambda K: dict(kappa_fb=a_st * K / H_BACKUP),
        "backup side-to-side x (+x warmer)": lambda K: dict(ag_dish=a_st * K / G.D * side_x),
        "backup side-to-side y": lambda K: dict(ag_dish=a_st * K / G.D * side_y),
        "boom across depth, offset plane": lambda K: dict(ag_boom=a_st * K / D_BOOM * boom_in),
        "boom across depth, y": lambda K: dict(ag_boom=a_st * K / D_BOOM * side_y),
        "panel curl (front warmer)": lambda K: dict(kappa_p=a_st * K / PANEL_T),
    }
    jobs, keys = [], []
    for nm, fn in shapes.items():
        for K in ((10.0,) if "homology" in nm else STEEL_K):
            for sg in ((1,) if "homology" in nm else (1, -1)):
                csv = None
                if sg > 0 and (K == 3.0 or "homology" in nm):
                    csv = "shape_" + "".join(ch if ch.isalnum() else "_" for ch in nm.split(" (")[0]).strip("_") + "_steel%gK" % K
                jobs.append(("%s, %+g K steel-equivalent" % (nm, sg * K), fn(sg * K), csv))
                keys.append(("shape", nm, K))
    CONS_JOBS = cons_jobs(G, boom_in, side_x)
    for name, par, csv, meta in CONS_JOBS:
        jobs.append((name, par, csv))
        keys.append(("cons", meta, None))
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=min(11, os.cpu_count() or 1), initializer=init_worker, initargs=(dict(BASE),)) as ex:
        results = list(ex.map(job, jobs))
    for rec in results:
        print(json.dumps(rec), flush=True)
    scans, out_c = {}, []
    for (kind, a_, K), rec in zip(keys, results):
        if kind == "cons":
            rec.update(a_)
            out_c.append(rec)
        else:
            scans.setdefault(a_, dict(cases=[], allowed=None))["cases"].append(rec)
    for nm, sc in scans.items():
        levels = sorted({k for kind, n_, k in keys if kind == "shape" and n_ == nm})
        if len(levels) < 2:
            continue
        wf, wr = [], []
        for K in levels:
            pair = [r for r, (kind, n_, k) in zip(results, keys) if kind == "shape" and n_ == nm and k == K]
            wf.append(max(r["worst_65_75_fixed"] for r in pair))          # 55-60 kft: knife-edge noise ~ +-3 %
            wr.append(max(r["worst_65_75_refocused"] for r in pair))
        fx, rf = allowed(levels, wf), allowed(levels, wr)
        sc["allowed"] = dict(steel_K_fixed=round(fx, 2), steel_K_refocused=round(rf, 2),
                             allowed_K={m: dict(fixed=round(fx * a_st / a, 1), refocused=round(rf * a_st / a, 1)) for m, a in ALPHA.items()})
        print("allowed (power ratio %.2f):" % ALLOC, nm, json.dumps(sc["allowed"]), flush=True)
    summary["shapes"] = scans
    summary["constructions"] = out_c
    summary["elapsed_s"] = round(time.time() - t0, 1)
    json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print("done in %.0f s" % (time.time() - t0))


def cons_jobs(G, boom_in, side_x):
    """Constructions under day / night scenarios (temperatures from part 1, wind 3 m/s)."""
    def mr(coat, G_, v=3.0):
        return member_rise(*COATING[coat], G_, v)
    cons = [  # name, backup alpha, boom alpha, sub alpha, panel (material, coating) or None, structure coating, solid surface
        ("Al panels (white) on steel truss (white), steel boom, Al sub", "steel", "steel", "aluminium", ("aluminium", "white paint (new)"), "white paint (new)", True),
        ("same, aged paint", "steel", "steel", "aluminium", ("aluminium", "white paint (aged)"), "white paint (aged)", True),
        ("etched Al panels on galvanised steel (no paint)", "steel", "steel", "aluminium", ("aluminium", "etched Al"), "galvanised steel", True),
        ("all aluminium (white)", "aluminium", "aluminium", "aluminium", ("aluminium", "white paint (new)"), "white paint (new)", True),
        ("all CFRP (white)", "CFRP", "CFRP", "CFRP", ("CFRP", "white paint (new)"), "white paint (new)", True),
        ("Al panels on steel truss, CFRP boom (mixed), white", "steel", "CFRP", "aluminium", ("aluminium", "white paint (new)"), "white paint (new)", True),
        ("mesh on CFRP truss, bare black CFRP", "CFRP", "CFRP", "CFRP", None, "bare CFRP (black)", False),
        ("mesh on steel truss (white)", "steel", "steel", "aluminium", None, "white paint (new)", False),
    ]
    sun_low = np.array([math.cos(math.radians(15)), 0.0, math.sin(math.radians(15))])
    out = []
    for ci, (cn, mb, mo, ms, panel, scoat, solid) in enumerate(cons):
        ab, ao, asub = ALPHA[mb], ALPHA[mo], ALPHA[ms]
        r_low, r_noon = mr(scoat, G_LOW), mr(scoat, G_NOON)
        soak_day, soak_night = 10.0, -10.0                           # air +-10 K from the rigging (setting) temperature
        scen = {}
        # morning / evening: low sun from +x lights the back structure (front shaded by the panels for a solid dish),
        # the sunward side and the sunward face of the boom
        fb_low = -r_low if solid else -0.5 * r_low
        scen["low sun (+x, 15 deg)"] = dict(
            e_dish=ab * (soak_day + 0.5 * r_low), e_boom=ao * (soak_day + 0.5 * r_low), e_sub=asub * (soak_day + 0.5 * r_low),
            kappa_fb=ab * fb_low / H_BACKUP, ag_dish=ab * r_low / G.D * side_x,
            ag_boom=ao * r_low / D_BOOM * perp(sun_low, G.bhat))
        # noon: high sun on the front: panels heat (curl), the backup under a solid surface is shaded (front chords warmed
        # by the panel backs, ~0.2 of their rise), the boom's upper face lit; mesh: the truss is lit through the mesh
        if panel:
            pm, pc = panel
            p = panel_temps(*COATING[pc], 0.9, G_NOON, 3.0, TA_DAY, K_PANEL[pm])
            kp, fb_noon = ALPHA[pm] * p[2] / PANEL_T, 0.2 * p[1]
        else:
            kp, fb_noon = 0.0, 0.5 * r_noon
        boom_mean = soak_day + 0.5 * r_noon
        dish_mean = soak_day + (0.5 * fb_noon if solid else 0.5 * r_noon)
        scen["noon (high sun on the surface)"] = dict(
            e_dish=ab * dish_mean, e_boom=ao * boom_mean, e_sub=asub * (soak_day + 0.5 * r_noon),
            kappa_fb=ab * fb_noon / H_BACKUP, ag_boom=ao * r_noon / D_BOOM * boom_in, kappa_p=kp)
        # clear night: everything at air -10 K, the front radiating to the sky (panels colder in front)
        if panel:
            pm, pc = panel
            pn = panel_temps(*COATING[pc], 0.9, 0.0, 3.0, TA_NIGHT, K_PANEL[pm])
            kpn, fbn = ALPHA[pm] * pn[2] / PANEL_T, 0.2 * pn[1]
        else:
            kpn, fbn = 0.0, -0.5
        scen["clear night"] = dict(e_dish=ab * soak_night, e_boom=ao * soak_night, e_sub=asub * soak_night,
                                   kappa_fb=ab * fbn / H_BACKUP, kappa_p=kpn)
        for sn, par in scen.items():
            tag = "c%d_%s" % (ci + 1, sn.split(" ")[0].replace("(", ""))
            out.append(("%s | %s" % (cn, sn), par, tag,
                        dict(construction=cn, scenario=sn, member_rise_K=dict(low=round(r_low, 2), noon=round(r_noon, 2)))))
    return out


if __name__ == "__main__":
    main()
