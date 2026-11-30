"""Check the slant-geometry approximation: the tilted rectenna's cells are evaluated at their beam-plane
projection at the single range R (Fresnel kernel). Here every cell is instead placed at its true 3-D
position (a*sin(psi) nearer/further along the beam) and the field is summed with the exact first
Rayleigh-Sommerfeld kernel (1/r, obliquity, no Fresnel expansion).

    python validation/slant_validation.py
"""
import math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.geometries import offset as off
from reflector_design.beamdesign.geometries.common import case_values


def main():
    em.set_frequency(5.79e9)
    k = em.cfg.k
    spec = Spec(power_w=1e5, freq_hz=5.79e9, distances_m=[], antenna="offset", rectenna_side_m=1.0, rectenna_shape="rectangle",
                rectenna_height_m=25.5, geometry="slant", altitudes_m=[16764.0, 22860.0], ground_offsets_m=[0.0, 10000.0, 20000.0],
                horn_search=False).validate()
    rect = Rectenna.from_spec(spec)
    for D in (20.0, 35.0):
        geo, fp, info = off.make(spec, D)
        xs, ys, A, h = geo.aperture_field(fp, 0.0, squint=False)
        xa, ya = np.meshgrid(np.asarray(xs) - geo.H, np.asarray(ys), indexing="ij")
        Aa = np.asarray(A, dtype=complex)
        m = Aa != 0
        xa, ya, Aa = xa[m], ya[m], Aa[m]
        for case in spec.cases():
            approx = np.asarray(case_values(rect, (xs, ys, A, h), case, geo.H))
            cp, sp, c, s = math.cos(case.phi), math.sin(case.phi), math.cos(case.psi), math.sin(case.psi)
            exact = []
            for u, v in rect.cells:
                a = v * cp - u * sp
                b = v * sp + u * cp
                X, Y, Z = a * c, b, case.R + a * s                     # true position in the beam frame
                r = np.sqrt((X - xa) ** 2 + (Y - ya) ** 2 + Z * Z)
                E = (k / (2 * math.pi)) * h * h * np.sum(Aa * np.exp(-1j * k * r) / r * (Z / r))
                exact.append(abs(E) ** 2)
            exact = np.asarray(exact)
            err = np.abs(approx / exact - 1)
            print("D %4.1f m  %-22s psi %5.1f deg: projected-at-R vs exact 3-D RS: max %.4f, mean %.4f" %
                  (D, case.label, math.degrees(case.psi), err.max(), err.mean()), flush=True)


if __name__ == "__main__":
    main()
