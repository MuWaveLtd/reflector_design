"""Multi-panel rectenna: flat rectangles in a horizontal plane under an aircraft.

Rectenna frame: x chordwise, y spanwise from the aircraft centreline (port negative, starboard positive). The beam is
aimed at the origin (0 m span, 0 m chord). Each panel is one rectangle of chord area / span, centred on
chord_offset_m. Dihedral, wing bending, roll and pitch are not modelled: the panels lie in one level plane."""
import math

# Phase 3 wing coverage (docs/data/rectenna_area_assumptions.csv): name, side, root span, tip span (m), available area (m^2)
PHASE3_WING = (
    ("WG1 Outer", "port", 15.57, 17.58, 0.764),
    ("WG1 Mid", "port", 13.56, 15.57, 1.220),
    ("WG1 Inner", "port", 12.06, 13.56, 1.041),
    ("WG2 Outer", "port", 8.04, 12.06, 3.045),
    ("WG2 Inner", "port", 4.02, 8.04, 3.213),
    ("WG3 PORT", "port", 0.00, 4.02, 3.198),
    ("WG3 STBD", "starboard", 0.00, 4.02, 3.798),
    ("WG4 Inner", "starboard", 4.02, 8.04, 3.213),
    ("WG4 Outer", "starboard", 8.04, 12.06, 3.045),
    ("WG5 Inner", "starboard", 12.06, 13.56, 1.041),
    ("WG5 Mid", "starboard", 13.56, 15.57, 1.220),
    ("WG5 Outer", "starboard", 15.57, 17.58, 0.764),
)
PRESETS = {"phase3_wing": PHASE3_WING}
PRESET_LABELS = {"phase3_wing": "Phase 3 wing (12 panels, 25.56 m²)"}
DEFAULT_PRESET = "phase3_wing"
SIDES = ("port", "starboard")
ORIENTATIONS = ("span_along_beam", "span_across_beam", "custom")
MAX_PANELS = 40
MAX_SPAN_M = 100.0
MAX_CHORD_M = 20.0


def preset(name=DEFAULT_PRESET):
    if name not in PRESETS:
        raise ValueError("unknown rectenna preset %r (known: %s)" % (name, ", ".join(PRESETS)))
    return [dict(name=n, side=s, span_root_m=r, span_tip_m=t, area_m2=a, chord_offset_m=0.0) for n, s, r, t, a in PRESETS[name]]


def _num(v, what):
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise ValueError("%s must be a finite number" % what)
    return float(v)


def chord(p):
    return p["area_m2"] / (p["span_tip_m"] - p["span_root_m"])


def rect(p):
    """(x0, x1, y0, y1) of a normalised panel in the rectenna frame."""
    half = chord(p) / 2
    y0, y1 = (-p["span_tip_m"], -p["span_root_m"]) if p["side"] == "port" else (p["span_root_m"], p["span_tip_m"])
    return p["chord_offset_m"] - half, p["chord_offset_m"] + half, y0, y1


def normalise(panels):
    """Checked copy of a panel list (name, side, span_root_m, span_tip_m, area_m2, chord_offset_m). Raises ValueError."""
    if not isinstance(panels, (list, tuple)) or not 1 <= len(panels) <= MAX_PANELS:
        raise ValueError("rectenna_panels must be a list of 1-%d panels" % MAX_PANELS)
    out = []
    for i, p in enumerate(panels):
        if not isinstance(p, dict):
            raise ValueError("each rectenna panel must be an object")
        name = str(p.get("name") or "Panel %d" % (i + 1)).strip()[:40] or "Panel %d" % (i + 1)
        side = str(p.get("side", "")).strip().lower()
        if side not in SIDES:
            raise ValueError("%s: side must be port or starboard" % name)
        q = dict(name=name, side=side,
                 span_root_m=_num(p.get("span_root_m"), "%s: root span" % name),
                 span_tip_m=_num(p.get("span_tip_m"), "%s: tip span" % name),
                 area_m2=_num(p.get("area_m2"), "%s: area" % name),
                 chord_offset_m=_num(p.get("chord_offset_m", 0.0), "%s: chord offset" % name))
        if not 0 <= q["span_root_m"] < q["span_tip_m"] <= MAX_SPAN_M:
            raise ValueError("%s: need 0 <= root span < tip span <= %g m" % (name, MAX_SPAN_M))
        if not 0 < q["area_m2"] or chord(q) > MAX_CHORD_M:
            raise ValueError("%s: area must be > 0 with an equivalent chord (area / span) <= %g m" % (name, MAX_CHORD_M))
        if abs(q["chord_offset_m"]) > MAX_CHORD_M:
            raise ValueError("%s: chord offset must be within +-%g m" % (name, MAX_CHORD_M))
        out.append(q)
    if len({p["name"] for p in out}) != len(out):
        raise ValueError("rectenna panel names must be unique")
    rects = [rect(p) for p in out]
    for i in range(len(out)):
        for j in range(i):
            a, b = rects[i], rects[j]
            if min(a[1], b[1]) - max(a[0], b[0]) > 1e-9 and min(a[3], b[3]) - max(a[2], b[2]) > 1e-9:
                raise ValueError("rectenna panels %s and %s overlap" % (out[j]["name"], out[i]["name"]))
    return out


def total_area(panels):
    return sum(p["area_m2"] for p in panels)


def heading_deg(orientation, custom_deg=0.0):
    """Angle of the span (rectenna y) axis to the transmitter direction for an orientation."""
    return {"span_along_beam": 0.0, "span_across_beam": 90.0}.get(orientation, custom_deg)
