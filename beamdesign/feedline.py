"""Feed-line loss from the source container output flange to the horn input (Spec.line_loss_db).

Conductor loss of the guide (Pozar, Microwave Engineering 4th ed., Eq. 3.96 rectangular TE10, Eq. 3.133 circular
TE11; Collin, Foundations for Microwave Engineering, Sec. 3.7-3.8), a Hammerstad-Bekkadal roughness factor, an ideal
corrugated-guide HE11 estimate (Clarricoats & Olver, Corrugated Horns for Microwave Antennas, Ch. 3; Doane 1985),
plus per-component insertion losses (vendor data, see COMPONENTS) and the line + horn mismatch loss.
The source side (magnetrons, combiner, circulators, harmonic filter) is out of scope: source_W is the power at
the container output flange. See report/FEED_LINE.md."""
import math

from .em import C0

MU0, ETA0 = 4e-7 * math.pi, 376.730313
SIGMA = {"copper": 5.8e7, "aluminium_1100": 3.5e7, "aluminium_6061": 2.5e7}   # S/m (6061-T6 ~43 % IACS)
RECT = {"WR159": (40.386e-3, 20.193e-3), "WR187": (47.549e-3, 22.149e-3),      # inner a x b (m), EIA RS-261
        "WR229": (58.166e-3, 29.083e-3), "WR284": (72.136e-3, 34.036e-3)}
P11, X01 = 1.8412, 2.4048                    # first zero of J1' (TE11) and J0 (HE11 transverse field)
NP_DB = 20 / math.log(10)

# (low, likely, high) insertion loss in dB, each over and above the guide length it occupies; source of the numbers.
COMPONENTS = {
    "polariser": (0.03, 0.05, 0.10, "septum / ridge CP polariser: <0.1 dB typical (US 8248178); 0.07-0.08 dB "
                  "measured on the L-BASS polariser (arXiv 2506.03900)"),
    "transition": (0.01, 0.02, 0.03, "rect -> square/circular step or taper, VSWR <= 1.05; mostly its length"),
    "coupler": (0.01, 0.02, 0.05, "dual directional coupler for forward/reflected monitoring, -50 dB arms"),
    "window": (0.01, 0.03, 0.05, "pressure window: Microtech 219822 WR159 0.03 dB; Sylatech PW12003 WR187 0.05 dB"),
    "bend": (0.005, 0.01, 0.03, "rigid E/H bend, VSWR <= 1.05; excess over its arc length"),
    "flange": (0.002, 0.005, 0.01, "mated CPR/cover flange pair with conductive gasket"),
    "flex": (0.0, 0.0, 0.10, "short flexible section; a fixed horn needs none (high case only)"),
    "taper": (0.01, 0.03, 0.10, "single-mode <-> oversized taper incl. mode conversion (oversized guide only)"),
}
VSWR = (1.05, 1.10, 1.20)                     # whole line + horn input, seen by the source


def surface_resistance(f, sigma):
    return math.sqrt(math.pi * f * MU0 / sigma)


def roughness_factor(f, sigma, rms):
    """Hammerstad-Bekkadal: 1 + (2/pi) atan(1.4 (rms/delta)^2); 1 for a smooth wall, -> 2 for a rough one."""
    delta = 1 / math.sqrt(math.pi * f * MU0 * sigma)
    return 1 + 2 / math.pi * math.atan(1.4 * (rms / delta) ** 2)


def rect_te10_db_per_m(f, a, b, sigma, rms=0.0):
    """Pozar Eq. 3.96: alpha_c = Rs (2 b pi^2 + a^3 k^2) / (a^3 b beta k eta)."""
    k = 2 * math.pi * f / C0
    beta = math.sqrt(k * k - (math.pi / a) ** 2)
    a_np = surface_resistance(f, sigma) * (2 * b * math.pi ** 2 + a ** 3 * k ** 2) / (a ** 3 * b * beta * k * ETA0)
    return a_np * roughness_factor(f, sigma, rms) * NP_DB


def circ_te11_db_per_m(f, radius, sigma, rms=0.0):
    """Pozar Eq. 3.133: alpha_c = Rs (kc^2 + k^2 / (p'^2 - 1)) / (a k eta beta)."""
    k, kc = 2 * math.pi * f / C0, P11 / radius
    beta = math.sqrt(k * k - kc * kc)
    a_np = surface_resistance(f, sigma) * (kc ** 2 + k ** 2 / (P11 ** 2 - 1)) / (radius * k * ETA0 * beta)
    return a_np * roughness_factor(f, sigma, rms) * NP_DB


def corrugated_he11_db_per_m(f, radius, sigma, rms=0.0, wall_factor=2.0):
    """Ideal balanced-hybrid HE11: the wall field vanishes to first order, so the loss scales like TE01,
    Rs (X01/ka)^2 / (eta a sqrt(1 - (X01/ka)^2)) (Doane 1985). shortcut: wall_factor 2 stands in for the
    extra fin area and the residual axial current of real lambda/4 corrugations; use a full surface-impedance
    model if this option is picked."""
    u = X01 / (2 * math.pi * f / C0 * radius)
    a_np = surface_resistance(f, sigma) * u * u / (ETA0 * radius * math.sqrt(1 - u * u))
    return wall_factor * a_np * roughness_factor(f, sigma, rms) * NP_DB


def guide_db_per_m(f, guide, material, rms=0.0):
    """guide: a RECT key (TE10), ("circ", radius_m) for TE11 or ("he11", radius_m) for corrugated HE11."""
    s = SIGMA[material]
    if isinstance(guide, str):
        return rect_te10_db_per_m(f, *RECT[guide], s, rms)
    kind, r = guide
    return (circ_te11_db_per_m if kind == "circ" else corrugated_he11_db_per_m)(f, r, s, rms)


def mismatch_db(vswr):
    g = (vswr - 1) / (vswr + 1)
    return -10 * math.log10(1 - g * g)


def line_loss(f, length_m, guide, material, rms, parts, case=1):
    """Total source -> horn loss (dB) and its breakdown. parts: {component: count}; case 0/1/2 = low/likely/high."""
    items = {"guide %.1f m" % length_m: guide_db_per_m(f, guide, material, rms) * length_m}
    for name, n in parts.items():
        if n:
            items["%d x %s" % (n, name)] = n * COMPONENTS[name][case]
    items["mismatch (VSWR %.2f)" % VSWR[case]] = mismatch_db(VSWR[case])
    return sum(items.values()), items


def te10_peak_field(P, f, a, b, vswr=1.0):
    """Peak E (V/m) at the centre of the broad wall for TE10 power P: P = E0^2 a b / (4 Z_TE) (Pozar Eq. 3.90);
    a standing wave raises the peak by (1 + |Gamma|)."""
    zte = ETA0 / math.sqrt(1 - (C0 / (2 * a * f)) ** 2)
    g = (vswr - 1) / (vswr + 1)
    return math.sqrt(4 * P * zte / (a * b)) * (1 + g)


def heat_w_per_m(P, db_per_m):
    return P * (1 - 10 ** (-db_per_m / 10))


# Phase 3 runs (report/FEED_LINE.md): port face 25.15 m above the main vertex, ground taken 2 m below it.
LAYOUTS = {
    "on_structure": dict(length_m=4.0, bends=2, note="source on the feed platform beside the horn"),
    "tower_base": dict(length_m=30.0, bends=4, note="container at the foot of the feed tower"),
    "remote": dict(length_m=60.0, bends=6, note="container 30 m away, outside the back-radiation zone"),
}


def layout_loss(f, layout, guide, material, rms, case=1, section_m=3.0, end_m=0.0, end_guide="WR187"):
    """Line loss of a LAYOUTS entry: horn-end chain (window, polariser, transition, coupler), its bends, one
    flange per section_m of straight plus one per component, a flex in the high case. end_m > 0 makes `guide`
    an oversized straight run: end_m of single-mode end_guide (bends, polariser) and two tapers."""
    L = LAYOUTS[layout]
    taper = 2 if end_m else 0
    parts = dict(window=1, polariser=1, transition=1, coupler=1, bend=L["bends"], taper=taper, flex=1,
                 flange=math.ceil(L["length_m"] / section_m) + 4 + L["bends"] + taper)
    tot, items = line_loss(f, L["length_m"] - end_m, guide, material, rms, parts, case)
    if end_m:
        items["%s %.1f m" % (end_guide, end_m)] = guide_db_per_m(f, end_guide, material, rms) * end_m
        tot = sum(items.values())
    return tot, items


RMS = (0.2e-6, 0.4e-6, 1.0e-6)                 # wall roughness, low/likely/high (drawn / extruded guide)
OPTIONS = {                                    # name: (guide, material, end_m of single-mode WR187 if oversized)
    "WR159 Al 6061": ("WR159", "aluminium_6061", 0.0),
    "WR187 Al 6061": ("WR187", "aluminium_6061", 0.0),
    "WR187 Cu": ("WR187", "copper", 0.0),
    "circ TE11 100 mm Al 6061": (("circ", 0.05), "aluminium_6061", 4.0),
    "corrugated HE11 100 mm Al 6061": (("he11", 0.05), "aluminium_6061", 4.0),
}


def table(f=5.79e9):
    """{(layout, option): (low, likely, high) dB}; oversized options only where the run is long."""
    out = {}
    for lay in LAYOUTS:
        for name, (g, m, end) in OPTIONS.items():
            if end and LAYOUTS[lay]["length_m"] <= 2 * end:
                continue
            out[lay, name] = tuple(layout_loss(f, lay, g, m, RMS[c], c, end_m=end)[0] for c in range(3))
    return out


if __name__ == "__main__":
    for (lay, name), v in table().items():
        print("%-13s %-32s %.2f / %.2f / %.2f dB" % ((lay, name) + v))
    for c in range(3):
        print(layout_loss(5.79e9, "tower_base", ("circ", 0.05), "aluminium_6061", RMS[c], c, end_m=4.0))
