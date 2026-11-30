"""Pictures of the 35 m offset Cassegrain and the 35 m axisymmetric (Kildal) Cassegrain as set up in PyPO (validation/pypo_crosscheck.py builds the same elements):
feed mouth plane, subreflector (hyperboloid, fitted rim), main dish (offset circular aperture), plus a fan of PyPO
ray-traced rays from the feed. Full scale, coarse grids (geometry only, no PO).

    python -m validation.pypo_setup_plot      -> validation/pypo_setup/*.png
"""
import math, os
import numpy as np
import matplotlib

from reflector_design.beamdesign import designer, em
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.validation import pypo_crosscheck as X

OUT = os.path.join("validation", "pypo_setup")
MM = 1e3


def build_system():
    from PyPO.System import System   # PyPO is optional: import here so the module imports without it
    d, geo, g, fp = X.build(1.0)
    s = System(verbose=False)
    xf, yf, zf = X.frame(g)
    a = fp.a
    s.addPlane(dict(name="feed_mouth", gmode="uv", lims_u=np.array([0.0, a]) * MM, lims_v=np.array([0.0, 360.0]), gridsize=np.array([6, 40])))
    s.rotateGrids("feed_mouth", np.array([0.0, math.degrees(math.atan2(zf[0], zf[2])), 0.0]), pivot=np.zeros(3))
    origin = np.array(g.Fp, float) + fp.pc * zf
    s.translateGrids("feed_mouth", origin * MM)
    F, Fq = np.array(g.F, float), np.array(g.Fp, float)
    s.addHyperbola(dict(name="sub0", pmode="focus", gmode="uv", flip=True, focus_1=F * MM, focus_2=Fq * MM, ecc=float(g.e),
                        lims_u=np.array([0.0, 1.0]), lims_v=np.array([0.0, 360.0]), gridsize=np.array([3, 3])))
    Minv = np.linalg.inv(s.system["sub0"]["transf"])
    rim = X.rim_points(g) * MM
    loc = (Minv @ np.c_[rim, np.ones(len(rim))].T).T[:, :3]
    c, s_ax, l_ax, ang = X.fit_ellipse(loc[:, 0], loc[:, 1])
    s.removeElement("sub0")
    s.addHyperbola(dict(name="subreflector", pmode="focus", gmode="uv", flip=True, focus_1=F * MM, focus_2=Fq * MM, ecc=float(g.e),
                        lims_u=np.array([0.0, s_ax]), lims_v=np.array([0.0, 360.0]), ecc_uv=math.sqrt(1 - (s_ax / l_ax) ** 2),
                        rot_uv=math.degrees(ang), gcenter=np.array(c[:2]), gridsize=np.array([12, 60])))
    s.addParabola(dict(name="main_dish", pmode="focus", gmode="uv", vertex=np.zeros(3), focus_1=np.array([0.0, 0.0, g.f * MM]),
                       lims_u=np.array([0.0, g.D / 2 * MM]), lims_v=np.array([0.0, 360.0]), gcenter=np.array([g.H * MM, 0.0]),
                       gridsize=np.array([20, 90])))
    return s, g, fp, (F, Fq, origin, zf)


def ray_fan(g, zf, n=9):
    """GO rays from the feed (phase centre at F') in the offset plane: feed -> sub -> main -> 3 m past the aperture."""
    from reflector_design.beamdesign import po_dual
    xf, _, _ = X.frame(g)
    paths = []
    for th in np.linspace(-0.97 * g.theta_e, 0.97 * g.theta_e, n):
        d = (math.cos(th) * zf + math.sin(th) * xf)[None, :]
        Xs, nv = po_dual.sub_hit(g, d)
        Xs, nv, d = Xs[0], nv[0], d[0]
        d2 = d - 2 * (d @ nv) * nv
        f = g.f
        qa = (d2[0] ** 2 + d2[1] ** 2) / (4 * f); qb = (Xs[0] * d2[0] + Xs[1] * d2[1]) / (2 * f) - d2[2]
        qc = (Xs[0] ** 2 + Xs[1] ** 2) / (4 * f) - Xs[2]
        roots = [r for r in np.roots([qa, qb, qc]) if np.isreal(r) and r.real > 1e-6]
        Pm = Xs + min(r.real for r in roots) * d2
        paths.append(np.array([g.Fp, Xs, Pm, Pm + np.array([0.0, 0.0, 6.0])]))
    return paths


def main():
    os.makedirs(OUT, exist_ok=True)
    s, g, fp, (F, Fq, origin, zf) = build_system()
    paths = ray_fan(g, zf)
    for name, (elev, azim) in {"side": (0, -90), "oblique": (22, -125), "top": (88, -90)}.items():
        fig, ax = s.plotSystem(show=False, ret=True, foc1=False, foc2=False)
        for p in paths:
            ax.plot(*(p * MM).T, color="0.15", lw=0.7)
        ax.scatter(*(np.array([F, Fq]) * MM).T, color="red", s=18)
        ax.text(*(F * MM), "  main focus F", color="red", fontsize=8)
        ax.text(*(Fq * MM), "  feed focus F'", color="red", fontsize=8)
        ax.view_init(elev=elev, azim=azim)
        ax.set_title("35 m offset Cassegrain in PyPO (%s view)\nD = %.0f m, offset H = %.2f m, f = %.2f m, sub e = %.3f, feed cone %.1f deg"
                     % (name, g.D, g.H, g.f, g.e, math.degrees(g.theta_e)), fontsize=9)
        fig.set_size_inches(9, 7)
        fig.savefig(os.path.join(OUT, "pypo_35m_offset_cassegrain_%s.png" % name), dpi=130, bbox_inches="tight")
        plt.close(fig)
    print("wrote", OUT)


def axisym_cassegrain():
    """The 35 m axisymmetric Cassegrain of designs/compare35_newphysics/cassegrain (CassGeom, raised 'kildal' feed)."""
    import json
    from reflector_design.beamdesign import horn
    from reflector_design.beamdesign.spec import Spec
    d = json.load(open("designs/compare35_newphysics/cassegrain/design.json", encoding="utf-8"))
    sp = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(sp.freq_hz)
    horn.use(sp.horn_type, sp.feed_model)
    geo, fp, info = designer._build(sp, d["dish_diameter_m"], tuple(d["choice"]))
    from PyPO.System import System
    s = System(verbose=False)
    F, Fq = np.array([0.0, 0.0, geo.f]), np.array([0.0, 0.0, geo.z_feed])
    s.addPlane(dict(name="feed_mouth", gmode="uv", lims_u=np.array([0.0, fp.a]) * MM, lims_v=np.array([0.0, 360.0]), gridsize=np.array([6, 40])))
    s.translateGrids("feed_mouth", np.array([0.0, 0.0, geo.z_feed + fp.pc]) * MM)
    s.addHyperbola(dict(name="subreflector", pmode="focus", gmode="uv", flip=True, focus_1=F * MM, focus_2=Fq * MM, ecc=float(geo.e),
                        lims_u=np.array([0.0, geo.Ds_phys / 2]) * MM, lims_v=np.array([0.0, 360.0]), gridsize=np.array([10, 60])))
    s.addParabola(dict(name="main_dish", pmode="focus", gmode="uv", vertex=np.zeros(3), focus_1=F * MM,
                       lims_u=np.array([0.0, geo.D / 2]) * MM, lims_v=np.array([0.0, 360.0]), gridsize=np.array([20, 240])))
    paths = []
    for th in np.linspace(0.05, 0.97 * geo.theta0, 5):
        pl = []
        geo.trace(th, 0.0, path=pl)
        for sg in (1, -1):
            pts = np.array([[sg * r, 0.0, z] for r, z in pl])
            pts[-1, 2] = pts[-2, 2] + 6.0                    # carry the outgoing ray 6 m above the dish rim point
            paths.append(pts)
    views = {"side": (0, -90, None), "oblique": (22, -125, None),
             "feed_zoom": (0, -90, ((-1.6, 1.6), (9.8, 12.4)))}       # metres: x range, z range around the sub
    for name, (elev, azim, zoom) in views.items():
        fig, ax = s.plotSystem(show=False, ret=True, foc1=False, foc2=False,
                               select=["feed_mouth", "subreflector"] if zoom else None)
        for c in ax.collections:
            c.set_alpha(0.35)                                          # see the rays through the dish
        for pth in paths:
            if zoom:                                                   # mplot3d does not clip: stop rays 1.4 m after the sub
                v = pth[2] - pth[1]
                pth = np.array([pth[0], pth[1], pth[1] + 1.4 * v / np.linalg.norm(v)])
            ax.plot(*(pth * MM).T, color="0.15", lw=0.7)
        ax.plot([0, 0], [0, 0], [(zoom[1][0] if zoom else 0) * MM, geo.z_feed * MM], color="0.4", lw=2)  # feed support
        ax.scatter(*(np.array([F, Fq]) * MM).T, color="red", s=18)
        ax.text(*(F * MM), "  main focus F", color="red", fontsize=8)
        ax.text(*(Fq * MM), "  feed focus F' (raised horn)", color="red", fontsize=8)
        ax.view_init(elev=elev, azim=azim)
        if zoom:
            ax.set_xlim(*(np.array(zoom[0]) * MM)); ax.set_zlim(*(np.array(zoom[1]) * MM)); ax.set_ylim(-1.6 * MM, 1.6 * MM)
        ax.set_title("35 m axisymmetric Cassegrain (Kildal) in PyPO (%s view)\nD = %.0f m, f = %.2f m (f/D %.2f), sub %.2f m, e = %.3f, "
                     "feed cone %.0f deg, horn %.0f mm" % (name, geo.D, geo.f, geo.f / geo.D, geo.Ds_phys, geo.e,
                                                        math.degrees(geo.theta0), 2e3 * fp.a), fontsize=9)
        fig.set_size_inches(9, 7)
        fig.savefig(os.path.join(OUT, "pypo_35m_axisym_cassegrain_%s.png" % name), dpi=130, bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    import sys
    os.makedirs(OUT, exist_ok=True)
    (axisym_cassegrain if "axisym" in sys.argv else main)()
