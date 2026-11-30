"""Measured power-beaming link benchmark: Rodenbeck et al., "Terrestrial Microwave Power Beaming", IEEE J. Microwaves
2(1):28-43, 2022 (CC BY 4.0), doi:10.1109/JMW.2021.3130765. Note: literature/hfss_benchmarks/nearfield/rodenbeck2022_*.md.

Published: 5.4 m prime-focus paraboloid (Cassegrain reconfigured to an axial feed), focal length 2 m; horn feed giving a
17 dB centre-to-edge amplitude taper, on a linear actuator (100 mm axial travel) that focuses the beam in the near
field; 9.73 GHz; RF into the antenna 91.2 kW (pulsed); rectenna 4.49 m^2 (2 x 2 quadrants of 1.02 m x 1.09 m) at
1046 m, centre 5.5 m above ground. Measured: focused-beam HPBW 0.40 / 0.42 deg (azimuth, 5.5 / 11 m heights; their
free-space simulation 0.40 deg); with the feed defocused by 40 mm, 552 W/m^2 at the centre and 2265 W incident on the
rectenna; ground bounce at 5.5 m adds 2.3 dB measured (2.7 dB predicted).

The model: the package's own centred paraboloid (geometries.offset.OffsetReflector, feed on axis), GO aperture field
and Fresnel near-field integral, free space. Unknowns bracketed, not fitted: the horn (conical TE11 vs ideal cos^q, both
giving the published taper), the defocus direction (+-40 mm), the ground bounce (0 or the measured +2.3 dB).

    python -m validation.power_beaming_benchmarks     -> validation/power_beaming_benchmarks.json
"""
import json, math, os
import numpy as np
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries.offset import OffsetReflector
from reflector_design.beamdesign import em

F, D, FOC, R, P_TX = 9.73e9, 5.4, 2.0, 1046.0, 91.2e3
RX_W, RX_H = 2.04, 2.18
OUT = os.path.join("validation", "power_beaming_benchmarks.json")


class CosQ:
    """Ideal BOR feed with co-pol field cos^q (theta < 90), in the FeedPattern interface aperture_field uses."""
    def __init__(self, q):
        self.th = list(np.arange(0, 90.01, 0.1))
        self.co = [math.cos(math.radians(t)) ** q for t in self.th]
        self.total = sum(c * c * math.sin(math.radians(t)) for c, t in zip(self.co, self.th)) * math.radians(0.1)
        self.pc = 0.0

    def co_pow(self, t):
        return float(np.interp(math.degrees(t), self.th, np.array(self.co) ** 2, right=0.0)) / self.total


def reflector():
    lo, hi = 5.0, 89.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if OffsetReflector(D, -D / 2 + 1e-6, mid).f > FOC else (lo, mid)
    return OffsetReflector(D, -D / 2 + 1e-6, 0.5 * (lo + hi))


def run():
    em.set_frequency(F)
    g = reflector()
    psi0 = math.degrees(2 * math.atan(D / (4 * FOC)))
    spread = 40 * math.log10(1 / math.cos(math.radians(psi0 / 2)))
    feed_taper = 17.0 - spread                         # feed level at the rim that gives 17 dB at the aperture edge
    q = math.log(10 ** (-feed_taper / 20)) / math.log(math.cos(math.radians(psi0)))
    feeds = {"conical TE11 horn (S 0.12)": horn.feed(psi0, feed_taper, 0.12, "conical"), "ideal cos^q": CosQ(q)}
    g_axis = np.linspace(-6, 6, 241)
    res = dict(source="Rodenbeck et al. 2022, IEEE J. Microwaves, CC BY", reflector=dict(D=D, f=FOC, rim_half_angle_deg=round(psi0, 2)),
               feed_taper_at_rim_db=round(feed_taper, 2), measured=dict(hpbw_deg_az=[0.40, 0.42], hpbw_deg_free_space_sim=0.40,
               defocus_40mm_centre_W_m2=552, defocus_40mm_rectenna_W=2265, ground_bounce_db=2.3, p_tx_W=P_TX), models={})
    for name, fp in feeds.items():
        def field(d, n=200):
            xs, ys, A, h = g.aperture_field(fp, d, n=n, squint=False)
            return xs, ys, np.asarray(A), h

        def centre(d):
            xs, ys, A, h = field(d)
            return float(np.asarray(fresnel_map(xs, ys, A, h, R, [0.0], [0.0]))[0][0])
        # focus: the axial feed displacement maximising the centre density at 1046 m (paraxial estimate f^2/R)
        ds = np.linspace(-0.02, 0.02, 41)
        dc = [centre(d) for d in ds]
        d0 = float(ds[int(np.argmax(dc))])
        row = dict(focus_displacement_mm=round(1e3 * d0, 2), focus_paraxial_estimate_mm=round(1e3 * FOC ** 2 / R, 2))
        xs, ys, A, h = field(d0)
        cut = np.asarray(fresnel_map(xs, ys, A, h, R, list(g_axis), [0.0]))[:, 0]
        half = cut >= cut.max() / 2
        w = (g_axis[half][-1] - g_axis[half][0])
        row.update(focused_peak_W_m2_per_91kW=round(P_TX * float(cut.max()), 1), focused_hpbw_m=round(float(w), 3),
                   focused_hpbw_deg=round(math.degrees(w / R), 4), spillover_eff=round(float(np.sum(np.abs(A) ** 2) * h * h), 4))
        for sgn in (+1, -1):
            d = d0 + sgn * 0.040
            xs, ys, A, h = field(d)
            gx = np.linspace(-RX_W / 2, RX_W / 2, 41)
            gy = np.linspace(-RX_H / 2, RX_H / 2, 43)
            S = np.asarray(fresnel_map(xs, ys, A, h, R, list(gx), list(gy))) * P_TX
            c = float(np.asarray(fresnel_map(xs, ys, A, h, R, [0.0], [0.0]))[0][0]) * P_TX
            tot = float(S.mean()) * RX_W * RX_H
            row["defocus_%+d_mm" % (40 * sgn)] = dict(centre_W_m2=round(c, 1), rectenna_W=round(tot, 1),
                                                     centre_W_m2_with_bounce=round(c * 10 ** 0.23, 1),
                                                     rectenna_W_with_bounce=round(tot * 10 ** 0.23, 1))
        res["models"][name] = row
        print(name, json.dumps(row), flush=True)
    res["assumptions"] = ["horn type not published: conical TE11 (S 0.12) and ideal cos^q, both giving 17 dB at the aperture edge",
                          "'17 dB amplitude taper from the centre to the edge' = aperture edge taper incl. spherical spreading",
                          "defocus direction not stated: +-40 mm from the focus that maximises the centre density",
                          "free space; the measured ground bounce at the 5.5 m receiver height (+2.3 dB) shown separately",
                          "no horn, waveguide or surface losses (the paper's 91.2 kW is RF into the antenna)",
                          "HPBW: spatial -3 dB width of the focused spot / range (the measurement scanned the reflector)"]
    json.dump(res, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    run()
