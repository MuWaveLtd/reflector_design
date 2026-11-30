"""Trade study for the ring-focus (displaced-axis) dual reflector."""
import math, json
from reflector_design.design.rfmath import LAM, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper
from reflector_design.design.ringfocus import RingFocus, aperture_rays_rf
from reflector_design.design.tables import diffraction_loss_db

HORN_S = 0.12
WALL = 0.003


def ap_eff(D, rays):
    s = sum(w for r, w in rays) * 2 * math.pi
    return abs(s) ** 2 / (math.pi * (D / 2) ** 2)


def evaluate(D, fD, t0, taper, dsD, feed):
    Ds = dsD * D
    a_h = feed.a
    if Ds / 2 < a_h + WALL + 0.25 * LAM:
        return None
    g = RingFocus(D, fD * D, t0, Ds)
    z_h = g.z_feed + feed.pc
    if z_h > g.f - 0.25 * LAM:   # horn mouth must sit below the ring focus
        return None
    rays, _ = aperture_rays_rf(g, feed, 0.0, nray=500)
    eta = ap_eff(D, rays)
    feff = 1 / (4 * math.tan(math.radians(t0) / 2))
    dl = diffraction_loss_db(Ds / LAM, feff, taper)
    return dict(D=D, fD=fD, theta0=t0, taper=taper, dsD=dsD, Ds=Ds, eta_db=db10(eta), diff_db=dl,
                total_db=db10(eta) - dl, horn_a=a_h, z_feed=g.z_feed, z_horn_ap=z_h, feffD=feff)


if __name__ == "__main__":
    feeds = {}
    for t0 in [20, 24, 28, 32]:
        for taper in [12, 15, 18]:
            a = horn_for_taper(t0, -taper, HORN_S)
            feeds[(t0, taper)] = FeedPattern(a, HORN_S)
            fp = feeds[(t0, taper)]
            print("theta0 %d taper %d: horn dia %.0f mm, pc %.0f mm, XOL %.2f dB" % (t0, taper, 2e3 * a, 1e3 * fp.pc, -db10(fp.xol())))
    best = {}
    for D in [0.6, 0.8, 1.0, 1.2, 1.5]:
        rows = []
        for fD in [0.25, 0.30, 0.35]:
            for (t0, taper), feed in feeds.items():
                for dsD in [0.15, 0.18, 0.21, 0.24, 0.27, 0.30]:
                    r = evaluate(D, fD, t0, taper, dsD, feed)
                    if r:
                        rows.append(r)
        rows.sort(key=lambda r: -r['total_db'])
        print("\nD = %.1f m" % D)
        for r in rows[:5]:
            print("  f/D %.2f th0 %d taper %d Ds/D %.2f (%.0f mm, %.1f lam) eta %.2f diff %.2f total %.2f horn %.0f mm zfeed %.0f mm zh %.0f mm"
                  % (r['fD'], r['theta0'], r['taper'], r['dsD'], 1e3 * r['Ds'], r['Ds'] / LAM, r['eta_db'], r['diff_db'],
                     r['total_db'], 2e3 * r['horn_a'], 1e3 * r['z_feed'], 1e3 * r['z_horn_ap']))
        best[D] = rows[0] if rows else None
    json.dump(best, open('trade_rf_best.json', 'w'), indent=1)
