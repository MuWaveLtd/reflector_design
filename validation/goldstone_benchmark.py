"""Benchmark against a measured power-beaming link: JPL Goldstone (Venus site, DSS-13), 1975.

Source: R. M. Dickinson, "Evaluation of a microwave high-power reception-conversion array for wireless power
transmission", JPL TM 33-741 (NASA CR-145625), Sept. 1975, https://ntrs.nasa.gov/citations/19760004119
  - transmitter: 26 m (85 ft) parabolic reflector (DSS-13, Cassegrain), 2.388 GHz, klystron up to 450 kW
  - range 1.54 km (collimation tower), rectenna 3.4 m x 7.2 m (24 m^2), linear polarisation
  - "only about 11.3% of the klystron transmitter output is incident on the array" (Sec. VIII, Fig. 12)
  - Fig. 13: 27.5 kW DC at 160 mW/cm^2 incident peak flux with 82% collection-conversion efficiency
    -> RF on the array ~ 33.5 kW, i.e. (RF on array) / (peak density) ~ 20.9 m^2
  - Fig. 12: 1-dB incident beam contours, array drawn to scale -> -1 dB contour half-width ~2.4 m (horizontal)
    and ~3.15 m (vertical); -3 dB ~4.4 m (horizontal)
The DSS-13 feed taper and f/D are not given, so the beam is computed with the package's raised-Cassegrain model
for a range of horn edge tapers and two f/D values, focused at infinity (nominal pointing), and the
measured, transmitter-power-independent quantities are compared with the predicted band.

    python validation/goldstone_benchmark.py
"""
import math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.geometries import cassegrain as cg
from reflector_design.beamdesign.geometries.common import axisym_rays
from reflector_design.beamdesign.nearfield import density_profile


def main():
    F, D, R = 2.388e9, 26.0, 1540.0
    W, H = 3.4, 7.2                                     # rectenna
    em.set_frequency(F)
    spec = Spec(power_w=4.5e5, freq_hz=F, distances_m=[R], antenna="cassegrain", horn_search=False).validate()

    print("measured: fraction of transmitter output on the array 11.3%%; (RF on array)/(peak density) ~20.9 m^2; "
          "-1 dB half-width ~2.4 m (H) / 3.15 m (V), -3 dB ~4.4 m (H)")
    print("far-field distance 2D^2/lambda = %.1f km, R / (2D^2/lambda) = %.2f" % (2 * D * D / em.cfg.lam / 1e3, R / (2 * D * D / em.cfg.lam)))
    print("%-7s %-7s %10s %12s %14s %12s %12s %10s" % ("f/D", "taper", "eta_ap", "frac_array", "Parray/Speak", "-1dB r (m)", "-3dB r (m)", "eff_GO"))
    for fd in (0.35, 0.42):
        for taper in (8, 10, 12, 14, 16, 18):
            built = cg.make_raised(spec, D, "equal_blockage", 0.0, 32.0, taper, 0.12, fd)
            if built is None:
                continue
            geo, fp, info = built
            rb, _ = cg._block(geo, fp, info["z_mouth"])
            rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, rb, nray=800)
            s = sum(w for _, w in rays) * 2 * math.pi
            eta = abs(s) ** 2 / (math.pi * (D / 2) ** 2)
            # radial profile (per W into the feed), then integrate over the 3.4 x 7.2 m rectangle
            rmax = math.hypot(W, H)
            rhos = [rmax * i / 400 for i in range(401)]
            prof = density_profile(rays, R, rhos)
            peak = max(prof)
            n = 120
            tot = 0.0
            for i in range(n):
                x = -W / 2 + (i + 0.5) * W / n
                for j in range(2 * n):
                    y = -H / 2 + (j + 0.5) * H / (2 * n)
                    r = math.hypot(x, y) / rmax * 400
                    k = min(int(r), 399)
                    tot += prof[k] + (prof[k + 1] - prof[k]) * (r - k)
            tot *= (W / n) * (H / (2 * n))
            def radius(level_db):
                thr = prof[0] * 10 ** (-level_db / 10)
                k = next(k for k in range(len(prof)) if prof[k] < thr)
                return rhos[k - 1] + (prof[k - 1] - thr) / (prof[k - 1] - prof[k]) * (rhos[k] - rhos[k - 1])
            print("%-7.2f %-7d %10.3f %11.1f%% %13.1f %12.2f %12.2f %10.3f" % (fd, taper, eta, 100 * tot, tot / peak, radius(1), radius(3), eta))


if __name__ == "__main__":
    main()
