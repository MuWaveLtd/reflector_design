"""Trade study: choose theta0 (feed half-angle) and subreflector diameter for
each main-reflector diameter, maximising far-field aperture efficiency
including blockage + Table 8-4 diffraction loss."""
import math, sys, json
from reflector_design.design.rfmath import LAM, db10
from reflector_design.design.cassegrain import Cassegrain, FeedPattern, horn_for_taper, aperture_rays, aperture_efficiency
from reflector_design.design.tables import diffraction_loss_db

F_OVER_D = 0.35
HORN_S = 0.12
WALL = 0.003  # horn wall thickness (m) for shadow


def horn_shadow_radius(cas, a_h, pc):
    z_ap = cas.z_feed + pc                       # horn aperture plane
    rr = a_h + WALL
    alpha = math.atan(rr / (cas.f - z_ap))       # Fig. 8-15 projected blockage
    return max(2 * cas.f * math.tan(alpha / 2), rr)


def evaluate(D, theta0, ds_lam, feeds):
    Ds = ds_lam * LAM
    cas = Cassegrain(D, F_OVER_D, theta0, Ds)
    feed = feeds[theta0]
    a_h = feed.a
    rb = max(Ds / 2, horn_shadow_radius(cas, a_h, feed.pc))
    # horn aperture must stay below the subreflector vertex (clearance 0.5 lambda)
    z_h = cas.z_feed + feed.pc
    if z_h > cas.z_subvertex - 0.5 * LAM:
        return None
    rays, pw = aperture_rays(cas, feed, 0.0, nray=600, r_block=rb)
    eta = aperture_efficiency(cas, rays)
    feff = cas.M * F_OVER_D
    dl = diffraction_loss_db(ds_lam, feff)
    return dict(D=D, theta0=theta0, ds_lam=ds_lam, Ds=Ds, eta_db=db10(eta), diff_db=dl,
                total_db=db10(eta) - dl, block_pct=100 * rb / (D / 2), feff=feff,
                horn_a=a_h, z_feed=cas.z_feed, z_horn_ap=z_h, z_subv=cas.z_subvertex,
                shadow_r=horn_shadow_radius(cas, a_h, feed.pc))


if __name__ == "__main__":
    thetas = [14, 16, 18, 20, 22, 24, 26, 28]
    feeds = {}
    for t in thetas:
        a = horn_for_taper(t, -12.0, HORN_S)
        feeds[t] = FeedPattern(a, HORN_S)
        fp = feeds[t]
        print("theta0 %2d  horn dia %.1f mm (%.2f lam)  pc %.1f mm  XOL %.3f dB  spill(theta0) %.3f dB"
              % (t, 2e3 * a, 2 * a / LAM, 1e3 * fp.pc, -db10(fp.xol()), -db10(fp.frac_within(t) / fp.xol())))
    best = {}
    for D in [0.6, 0.8, 1.0, 1.2, 1.5]:
        rows = []
        for t in thetas:
            for k in range(6, 25):
                r = evaluate(D, t, k * 0.5, feeds)
                if r:
                    rows.append(r)
        rows.sort(key=lambda r: -r['total_db'])
        print("\nD = %.1f m (%.1f lambda): top designs" % (D, D / LAM))
        for r in rows[:5]:
            print("  th0 %2d Ds %.1f lam (%.0f mm) eta %.2f dB diff %.2f dB total %.2f dB block %.0f%% feff/D %.2f horn %.0f mm zfeed %.0f mm"
                  % (r['theta0'], r['ds_lam'], 1e3 * r['Ds'], r['eta_db'], r['diff_db'], r['total_db'],
                     r['block_pct'], r['feff'], 2e3 * r['horn_a'], 1e3 * r['z_feed']))
        best[D] = rows[0]
    json.dump(best, open('trade_best.json', 'w'), indent=1)
