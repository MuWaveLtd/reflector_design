"""Input-guide radius of the Phase 1 horns against S11 (mode matching, beamdesign.horn_mm) - prompted by HFSS showing
poor S11 at the designed radius (circular_waveguide default f/fc = 1.17) and better S11 with the TE11 cutoff 30 % lower.

For each horn (designs/phase1_final_1m_5-25m_200W/*/hfss_variables.csv: aperture ah, flare length Lh as delivered) the
input radius aw is varied; the flare runs from aw to ah over Lh. Reported: S11 over 5.6-6.0 GHz, the cutoffs of the
next modes in the input guide (TM01, TE21: not excited by a symmetric TE11 feed, but they propagate if below f), and
the evanescent TM01 decay over the delivered waveguide length Lw (an HFSS wave port that close to the throat sees it).
Mouth reflection is NOT in horn_mm (matched aperture): the mouth term is estimated separately.

    python -m validation.horn_input_radius_study      -> validation/horn_input_radius_study.log
"""
import csv, math, os
import numpy as np
from reflector_design.beamdesign import horn_mm

C0 = 299_792_458.0
X11, X01, X21 = 1.841184, 2.404826, 3.054237
F0 = 5.79e9                                             # the delivered horns were designed at 5.79 GHz
FREQS = np.array([5.7e9, 5.8e9, 5.9e9])
DESIGNS = "designs/phase1_final_1m_5-25m_200W"


def mm(s):
    return float(s.replace("mm", "")) / 1e3


def horn(name):
    v = {r["name"]: r["value"] for r in csv.DictReader(open(os.path.join(DESIGNS, name, "hfss_variables.csv")))}
    return mm(v["ah"]), mm(v["Lh"]), mm(v["aw"]), mm(v["Lw"])


def s11_db(aw, ah, Lh, f):
    lam = C0 / f
    l_in = 0.6 * lam                                    # enough feed guide for evanescent modes to decay in the model
    res = horn_mm.solve([(0.0, aw), (l_in, aw), (l_in + Lh, ah)], f, n_evan=10)
    return 20 * math.log10(abs(res.s11) + 1e-30)


def main():
    lam0 = C0 / F0
    for name in ("offset", "cassegrain", "cassegrain_vertex"):
        ah, Lh, aw0, Lw = horn(name)
        print("\n== %s: aperture radius %.1f mm (2a = %.2f lambda), flare %.1f mm, delivered aw %.2f mm, Lw %.1f mm"
              % (name, ah * 1e3, 2 * ah / lam0, Lh * 1e3, aw0 * 1e3, Lw * 1e3))
        print("  f/fc   aw mm  fc TE11  TM01   TE21 GHz | TM01 decay over Lw | S11 dB at " + " ".join("%.2f" % (f / 1e9) for f in FREQS))
        for ffc in (1.10, 1.17, 1.25, 1.30, 1.40, 1.50, 1.67):
            aw = ffc * X11 * lam0 / (2 * math.pi)
            if aw >= ah:
                continue
            fc = lambda x: x * C0 / (2 * math.pi * aw) / 1e9
            kc = X01 / aw
            alpha = kc * math.sqrt(max(0.0, 1 - (2 * math.pi * F0 / C0 / kc) ** 2))
            decay = "propagates" if fc(X01) < F0 / 1e9 else "%.3f" % math.exp(-alpha * Lw)
            s = [s11_db(aw, ah, Lh, f) for f in FREQS]
            print("  %.2f  %6.2f  %5.2f   %5.2f  %5.2f | %-18s | %s" % (ffc, aw * 1e3, fc(X11), fc(X01), fc(X21), decay,
                                                                     " ".join("%6.1f" % x for x in s)), flush=True)
        # mouth reflection of the open end (TE11, Levine-Schwinger-type estimate: |G| ~ 0.2 at 2a = 1 lambda falling
        # roughly as 1/(ka)^1.5 is NOT computed here; we only flag horns whose mouth is under ~1.5 lambda)
        if 2 * ah / lam0 < 1.6:
            print("  note: mouth 2a = %.2f lambda < ~1.6 lambda: the open-end reflection (not modelled) can dominate S11" % (2 * ah / lam0))


if __name__ == "__main__":
    main()
