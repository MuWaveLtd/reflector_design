"""Tier C PyPO benchmarks (validation/PYPO_BENCHMARKS_2.md): full-scale Phase 3 cases, PyPO vs our PO vs the design
model (GO aperture field + Fresnel), on the wing's own cells.

Cases (CASES below):
  C1a  35 m offset Cassegrain (compare35_newphysics), 55 kft at 20 deg slant, heading 0 (designs/slant20_55-75kft)
  C1b  the same at 75 kft
  C2   35 m offset Gregorian H2 trade leader (20 deg, 14 dB, S 0.05; rebuilt from the trade spec, GO 93.172 kW =
       report/TRADE_PO_OG.md), 24 km 30 deg heading 90, the matrix worst case
  C3   35 m offset Cassegrain, 75 kft at 45 deg slant, heading 0, its least-power setting (search.dense)

Every case is computed on two observation sets:
  bn   the design model's points: each wing cell projected onto the beam-normal plane at range R (Rectenna.project),
       density = Re(E x H*)_z / 2 x case.factor (cos psi geometric, x the cells' cos^q incidence response)
  lv   the cells where they really are, on the level plane through the aim point (tilted by psi about the beam-plane
       Y axis, radial displacement a -> range + a sin psi), density = Re(E x H*) . n_level / 2 x case.factor / cos psi
so lv - bn tests the foreshortening model independently of either code.

Run time. PyPO's sub -> main step is ~2.6e12 source-target pairs at full scale (sub lambda/5, main lambda/3), about
17 h on the 4-thread cloud machine. The main dish is split into K angular sectors of its uv grid (the v nodes of
the sectors tile the full grid exactly, and runPO's half weights fall on the u ends only), each a separate,
resumable process writing chunk_<k>.npz; the fields are linear in the currents, so 'combine' sums them.

    python -m validation.pypo_fullscale <case> prep          GO + our PO (both point sets) -> prep.json / ours.npz
    python -m validation.pypo_fullscale <case> chunk <k|all>  PyPO sector k of K               -> chunk_<k>.npz
    python -m validation.pypo_fullscale <case> combine        sums the sectors, compares        -> result.json
Output: designs/pypo_fullscale/<case>/ (gitignored).
"""
import json, math, os, sys, time, warnings
import numpy as np

from reflector_design.beamdesign import em, po_dual, search

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "validation"))
from reflector_design.beamdesign import trade                          # noqa: E402
from reflector_design.beamdesign import pypo_link as pl                                      # noqa: E402
from reflector_design.beamdesign.pypo_link import MM, ETA, POL                               # noqa: E402

OUT = os.path.join(ROOT, "designs", "pypo_fullscale")
K = 24
SITE_M = 1300.0
OC = "designs/compare35_newphysics/offset_cassegrain"


def kft_range(kft, psi):
    return (kft * 304.8 - SITE_M) / math.cos(math.radians(psi))


CASES = dict(
    C1a=dict(design="oc", R=kft_range(55, 20), psi=20.0, heading=0.0, setting_mm=(-126.1, 47.2), note="55 kft, 20 deg, h0"),
    C1b=dict(design="oc", R=kft_range(75, 20), psi=20.0, heading=0.0, setting_mm=(-67.2, 25.1), note="75 kft, 20 deg, h0"),
    C2=dict(design="og_h2", R=24e3, psi=30.0, heading=90.0, setting_mm=(-13.1, 17.8), note="OG H2, 24 km 30 deg h90"),
    C3=dict(design="oc", R=kft_range(75, 45), psi=45.0, heading=0.0, setting_mm=None, note="75 kft, 45 deg, h0"),
    T=dict(design="oc", R=kft_range(75, 20), psi=20.0, heading=0.0, setting_mm=(-67.2, 25.1), note="chunking test",
           sub_div=1.0, main_div=0.5, K=4),
    T1=dict(design="oc", R=kft_range(75, 20), psi=20.0, heading=0.0, setting_mm=(-67.2, 25.1), note="chunking test, one sector",
            sub_div=1.0, main_div=0.5, K=1),
)


def build(cid):
    """(spec, adapter, rect, case, setting (m), choice) of a case, as the design model scores it."""
    c = CASES[cid]
    warnings.simplefilter("ignore")
    if c["design"] == "oc":
        d = json.load(open(os.path.join(ROOT, OC, "design.json"), encoding="utf-8"))
        spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=[c["R"]], angles=[c["psi"]], headings=[c["heading"]])
        D, choice = d["dish_diameter_m"], tuple(d["choice"])
    else:
        import reflector_design.validation.trade_study as ts
        p = dict(antenna="offset_gregorian", horn="H2", fd=None, sub=None)
        spec = ts.make_spec(ts.spec_dict(p, [c["R"]], [c["psi"]], [c["heading"]]))
        D, choice = ts.D_M, (20.0, 14.0, 0.05)
    ad, rect, cases = trade.build(spec, D, choice)
    case = cases[0]
    if c["setting_mm"] is None:
        s = tuple(search.dense(ad, case, search.least_power(rect, spec)))
    else:
        s = tuple(x / 1e3 for x in c["setting_mm"])
    return spec, ad, rect, case, s, choice


MIRROR = "/mnt/project-files/pypo_round2/fullscale"     # survives the cloud machine; restored from on a restart


def folder(cid):
    f = os.path.join(OUT, cid)
    os.makedirs(f, exist_ok=True)
    m = os.path.join(MIRROR, cid)
    if os.path.isdir(m):                               # restore files a previous machine saved
        import shutil
        for fn in os.listdir(m):
            if not os.path.exists(os.path.join(f, fn)):
                shutil.copy(os.path.join(m, fn), os.path.join(f, fn))
    return f


def mirror(cid, *names):
    if not os.path.isdir(os.path.dirname(MIRROR)) and not os.path.isdir("/mnt/project-files"):
        return
    import shutil
    m = os.path.join(MIRROR, cid)
    os.makedirs(m, exist_ok=True)
    for n in names:
        shutil.copy(os.path.join(OUT, cid, n), os.path.join(m, n))


def obs_sets(ad, rect, case, field):
    """Regular beam-normal grid holding every projected cell, its cell index map, and the level-plane geometry."""
    XY = np.array(rect.project(case))
    X = np.unique(np.round(XY[:, 0], 9))
    Y = np.unique(np.round(XY[:, 1], 9))
    for a in (X, Y):
        d = np.diff(a)
        assert np.allclose(d, d[0], rtol=1e-6), "projected cells are not on a regular grid (heading must be 0 or 90)"
    ix = np.searchsorted(X, np.round(XY[:, 0], 9))
    iy = np.searchsorted(Y, np.round(XY[:, 1], 9))
    z = ad.geo.z_ap + case.R
    return dict(X=X, Y=Y, ix=ix, iy=iy, cx=field.cx, cy=field.cy, z=z, psi=case.psi)


def grid_points(o, level):
    """Points (nX*nY, 3) in ij order; level: on the level plane (a = X / cos psi, lifted by a sin psi)."""
    Xg, Yg = np.meshgrid(o["X"], o["Y"], indexing="ij")
    dz = Xg * math.tan(o["psi"]) if level else np.zeros_like(Xg)
    return np.stack([o["cx"] + Xg.ravel(), o["cy"] + Yg.ravel(), o["z"] + dz.ravel()], -1)


def level_normal(psi):
    return np.array([-math.sin(psi), 0.0, math.cos(psi)])


def prep(cid):
    f = folder(cid)
    t0 = time.time()
    spec, ad, rect, case, s, choice = build(cid)
    geo, fp = ad.geo, ad.fp
    field = ad.field(s)
    v_go = trade._densities(ad, rect, field, case)
    p_go, inb_go = trade.case_power(spec, v_go)
    diff = next((it["loss_dB"] for it in ad.budget["items"] if it["item"] == "sub diffraction"), 0.0)
    o = obs_sets(ad, rect, case, field)
    info = dict(case=cid, label=case.label, note=CASES[cid]["note"], choice=list(choice), setting_mm=[round(1e3 * x, 2) for x in s],
                go_kW=round(p_go / 1e3, 3), go_inband_pct=round(100 * inb_go, 2), diffraction_item_dB=diff, lossf=ad.lossf,
                factor=case.factor, n_cells=len(v_go), grid=[len(o["X"]), len(o["Y"])], go_s=round(time.time() - t0, 1))
    np.savez(os.path.join(f, "obs.npz"), v_go=v_go, **{k: np.asarray(v) for k, v in o.items()})
    json.dump(info, open(os.path.join(f, "prep.json"), "w"), indent=1)
    mirror(cid, "obs.npz", "prep.json")
    print(json.dumps(info), flush=True)
    if CASES[cid].get("sub_div"):                     # the chunking test needs no full PO of ours
        return
    # our PO with the horn's mouth currents (the same source PyPO gets), both point sets from one set of main currents
    t0 = time.time()
    lam = em.cfg.lam
    T = (s[0], 0.0, s[1])
    ax = np.array(geo.feed_axis)
    inc, Pf = po_dual.horn_aperture_source(fp, np.array(geo.Fp) + fp.pc * ax, ax, POL)
    Xs, Js, dAs = po_dual._sub_currents(geo, po_dual.horn_feed(fp), POL, lam / 5, T, inc)
    P, Jm, dAm = po_dual._main_currents(geo, Xs, Js, dAs, lam / 3 if geo.D / lam > 80 else lam / 4)
    res = {}
    for name, level in (("bn", False), ("lv", True)):
        E, H = po_dual.radiate(P, Jm * dAm[:, None], grid_points(o, level))
        res["E_" + name], res["H_" + name] = E, H
    np.savez(os.path.join(f, "ours.npz"), Pf=Pf, n_sub=len(Xs), n_main=len(P), secs=time.time() - t0, **res)
    mirror(cid, "ours.npz")
    print("ours done: %d sub x %d main, %.0f s" % (len(Xs), len(P), time.time() - t0), flush=True)


def chunk(cid, k):
    f = folder(cid)
    fn = os.path.join(f, "chunk_%d.npz" % k)
    if os.path.exists(fn):
        return
    c = CASES[cid]
    nK = c.get("K", K)
    sub_div, main_div = c.get("sub_div", 5), c.get("main_div", 3)
    t0 = time.time()
    spec, ad, rect, case, s, choice = build(cid)
    g, fp = ad.geo, ad.fp
    O = np.load(os.path.join(f, "obs.npz"))
    o = {kk: O[kk] for kk in ("X", "Y", "cx", "cy", "z", "psi")}
    T = np.array([s[0], 0.0, s[1]])
    sysm = pl.System(verbose=False)
    xf, yf, zf = pl.frame(g)
    p_src = pl.add_feed(sysm, fp, g.Fp, xf, yf, zf)
    lay = pl.sub_layout(g, sysm)
    sub_grid, main_grid = pl.po_grids(g, lay, sub_div, main_div)
    nv = int(math.ceil(main_grid[1] / nK)) * nK
    F, Fq = np.array(g.F, float), np.array(g.Fp, float)
    pl.add_sub(sysm, g, dict(name="sub", pmode="focus", gmode="uv", focus_1=(F + T) * MM, focus_2=(Fq + T) * MM, ecc=float(g.e),
                             lims_u=np.array([0.0, lay["s_ax"]]), lims_v=np.array([0.0, 360.0]), ecc_uv=lay["ecc_uv"],
                             rot_uv=math.degrees(lay["ang"]), gcenter=np.array(lay["c"][:2]), gridsize=np.array(sub_grid)), lay["rim"] + T * MM)
    dv = 360.0 / nK
    sysm.addParabola(dict(name="main", pmode="focus", gmode="uv", vertex=np.zeros(3), focus_1=np.array([0.0, 0.0, g.f * MM]),
                          lims_u=np.array([0.0, g.D / 2 * MM]), lims_v=np.array([k * dv, (k + 1) * dv]), gcenter=np.array([g.H * MM, 0.0]),
                          gridsize=np.array([main_grid[0], nv // nK])))
    nX, nY = len(o["X"]), len(o["Y"])
    for name, level in (("bn", False), ("lv", True)):
        a = o["X"] / math.cos(float(o["psi"])) if level else o["X"]
        sysm.addPlane(dict(name=name, gmode="xy", lims_x=np.array([a[0], a[-1]]) * MM, lims_y=np.array([o["Y"][0], o["Y"][-1]]) * MM,
                           gridsize=np.array([nX, nY])))
        if level:
            sysm.rotateGrids(name, np.array([0.0, -math.degrees(float(o["psi"])), 0.0]), pivot=np.zeros(3))
        sysm.translateGrids(name, np.array([float(o["cx"]), float(o["cy"]), float(o["z"])]) * MM)
        gr = sysm.generateGrids(name)
        pts = np.stack([gr.x, gr.y, gr.z], -1).reshape(-1, 3) / MM
        assert np.allclose(pts, grid_points(o, level), atol=1e-6), "PyPO %s grid does not match the cells" % name
    th = pl.THREADS
    sysm.runPO(dict(t_name="sub", s_current="src", mode="JM", name_JM="JM_sub", device="CPU", nThreads=th))
    t1 = time.time()
    sysm.runPO(dict(t_name="main", s_current="JM_sub", mode="JM", name_JM="JM_main", device="CPU", nThreads=th))
    t2 = time.time()
    res = {}
    for name in ("bn", "lv"):
        sysm.runPO(dict(t_name=name, s_current="JM_main", mode="EH", name_EH="EH_" + name, device="CPU", nThreads=th))
        eh = sysm.fields["EH_" + name]
        res["E_" + name] = np.stack([eh.Ex, eh.Ey, eh.Ez], -1).reshape(-1, 3)
        res["H_" + name] = np.stack([eh.Hx, eh.Hy, eh.Hz], -1).reshape(-1, 3)
    gs, gm = sysm.generateGrids("sub"), sysm.generateGrids("main")
    np.savez(fn + ".tmp.npz", p_src=p_src, k=k, K=nK, n_sub=gs.x.size, n_main_sector=gm.x.size, secs=time.time() - t0,
             secs_sub_main=t2 - t1, **res)
    os.replace(fn + ".tmp.npz", fn)
    mirror(cid, os.path.basename(fn))
    print("chunk %d/%d: sub %d x main sector %d, sub->main %.0f s, total %.0f s" % (k, nK, gs.x.size, gm.x.size, t2 - t1, time.time() - t0), flush=True)


def _dens(E, H, n, h_eta):
    return 0.5 * np.real(np.cross(E, np.conj(H))) @ n / h_eta


def combine(cid):
    f = folder(cid)
    info = json.load(open(os.path.join(f, "prep.json")))
    O = np.load(os.path.join(f, "obs.npz"))
    nK = CASES[cid].get("K", K)
    ch = [np.load(os.path.join(f, "chunk_%d.npz" % k)) for k in range(nK)]
    p_src = float(ch[0]["p_src"])
    psi = float(O["psi"])
    cell = O["ix"] * len(O["Y"]) + O["iy"]
    po_scale = info["lossf"] * 10 ** (info["diffraction_item_dB"] / 10)
    spec = build(cid)[0]
    out = dict(info)
    fac = info["factor"]
    v = dict(go=O["v_go"])
    for name, n, scale in (("bn", np.array([0.0, 0.0, 1.0]), fac), ("lv", level_normal(psi), fac / math.cos(psi))):
        E = sum(c["E_" + name] for c in ch)
        H = sum(c["H_" + name] for c in ch)
        v["pypo_" + name] = _dens(E, H, n, ETA)[cell] / p_src * po_scale * scale      # PyPO's H is eta H
    if os.path.exists(os.path.join(f, "ours.npz")):
        U = np.load(os.path.join(f, "ours.npz"))
        for name, n, scale in (("bn", np.array([0.0, 0.0, 1.0]), fac), ("lv", level_normal(psi), fac / math.cos(psi))):
            v["ours_" + name] = _dens(U["E_" + name], U["H_" + name], n, 1.0)[cell] / float(U["Pf"]) * po_scale * scale
        out["ours_secs"] = round(float(U["secs"]), 1)
    out["pypo_secs_total"] = round(sum(float(c["secs"]) for c in ch), 1)
    out["pypo_n"] = dict(sub=int(ch[0]["n_sub"]), main=int(sum(int(c["n_main_sector"]) for c in ch)))
    lo, hi = spec.s_lo, spec.s_hi
    out["power_kW"], out["best_inband_pct"] = {}, {}
    for kk, vv in v.items():
        p, _ = trade.case_power(spec, vv)
        out["power_kW"][kk] = round(p / 1e3, 3)
        out["best_inband_pct"][kk] = round(100 * search.best_coverage(vv, lo, hi), 2)

    def cmp(a, b):
        return dict(mean_ratio=round(float(a.mean() / b.mean()), 5), peak_ratio=round(float(a.max() / b.max()), 5),
                    rms_pct=round(100 * float(np.sqrt(np.mean((a - b) ** 2)) / b.mean()), 3))
    pairs = [("pypo_bn", "go"), ("pypo_lv", "pypo_bn")]
    if "ours_bn" in v:
        pairs += [("pypo_bn", "ours_bn"), ("pypo_lv", "ours_lv"), ("ours_bn", "go"), ("ours_lv", "ours_bn")]
    out["compare"] = {"%s_vs_%s" % p: cmp(v[p[0]], v[p[1]]) for p in pairs}
    np.savez(os.path.join(f, "densities.npz"), **v)
    json.dump(out, open(os.path.join(f, "result.json"), "w"), indent=1)
    mirror(cid, "result.json", "densities.npz")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    pl.pypo()
    a = sys.argv[1:]
    cid, step = a[0], a[1]
    if step == "prep":
        prep(cid)
    elif step == "chunk":
        nK = CASES[cid].get("K", K)
        ks = range(nK) if a[2] == "all" else [int(x) for x in a[2:]]
        for k in ks:
            chunk(cid, k)
    elif step == "combine":
        combine(cid)
