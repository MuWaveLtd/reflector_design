"""Beam-collection ceiling (Goubau-Schwering tau) as a sizing check.

    tau = sqrt(A_t A_r) / (lambda R),      eta_max = 1 - exp(-tau^2)

eta_max is the largest share of the radiated power that any aperture distribution on a transmit aperture of area
A_t can put on a receive area A_r at range R (optimal, Gaussian-like illumination; the relation used throughout
the JPL / Brown power-beaming work). For tau << 1 it reduces to Friis with the uniform-aperture gain
(eta = A_t A_r / (lambda R)^2); for tau >~ 2 nearly all the power can be collected.

The sizing floor follows from it. To hold at least `target` of the rectenna area at >= s_lo (surface density),
the rectenna must intercept at least target x s_lo x A x cos(psi) / factor of beam-normal power (factor = surface
/ beam-normal density, Case.factor; A cos(psi) is the area the beam sees). So the radiated power is at least that
divided by eta_max (with A_r = A cos(psi)), and the source power at least that times the feed-line loss. No
antenna can do better. A real design also loses spillover, taper and the parts of the beam that overshoot s_hi;
the ratio required / floor shows how far a design is from the ceiling. For a rectenna much longer than it is
wide the ceiling (which assumes a matched beam shape) is optimistic, so the floor is a hard lower bound, not a
target."""
import math

from . import em


def tau_eta(A_t, A_r, lam, R):
    """(tau, eta_max) for transmit/receive areas A_t, A_r (m^2) at range R (m)."""
    tau = math.sqrt(A_t * A_r) / (lam * R)
    return tau, -math.expm1(-tau * tau)


def rectenna_area(spec):
    if spec.rectenna_shape == "panels":
        from .rectenna_panels import total_area, preset
        return total_area(spec.rectenna_panels or preset(spec.rectenna_preset))
    w = spec.rectenna_side_m
    if spec.rectenna_shape == "circle":
        return math.pi * w * w / 4
    return w * (spec.rectenna_height_m if spec.rectenna_shape == "rectangle" else w)


def tau_check(spec, D, cases=None, A_t=None):
    """Ceiling and power floor for dish diameter D (aperture area A_t, default pi D^2 / 4) at every operating case
    of the spec. Returns dict(rows=[...], floor_source_W, worst_case, target_pct, ...)."""
    lam = em.C0 / spec.freq_hz
    A_t = A_t or math.pi * D * D / 4
    A = rectenna_area(spec)
    frac = spec.coverage_target_pct / 100.0
    line = spec.line_factor
    rows = []
    for c in (cases if cases is not None else spec.cases()):
        cpsi = math.cos(c.psi)
        tau, eta = tau_eta(A_t, A * cpsi, lam, c.R)
        p_rect = frac * spec.s_lo * A * cpsi / c.factor          # beam-normal power the rectenna must intercept
        rows.append(dict(label=c.label, range_m=round(c.R, 3), tau=round(tau, 4), eta_max_pct=round(100 * eta, 3),
                         rectenna_W_min=round(p_rect, 2), floor_radiated_W=round(p_rect / eta, 1),
                         floor_source_W=round(p_rect / eta * line, 1)))
    worst = max(rows, key=lambda r: r["floor_source_W"])
    return dict(dish_diameter_m=D, rectenna_area_m2=round(A, 4), target_pct=spec.coverage_target_pct,
                floor_source_W=worst["floor_source_W"], worst_case=worst["label"], tau_min=min(r["tau"] for r in rows),
                eta_max_min_pct=min(r["eta_max_pct"] for r in rows), rows=rows,
                note=("Goubau-Schwering ceiling eta_max = 1 - exp(-tau^2), tau = sqrt(A_t A_r)/(lambda R): the least "
                      "source power any aperture of %.4g m^2 could use to hold %.0f%% of the rectenna at >= %.4g W/m^2 "
                      "(ideal illumination, no antenna losses, feed-line loss %.2f dB included; free space%s)"
                      % (A_t, spec.coverage_target_pct, spec.s_lo, spec.line_loss_db,
                         " - with the ground reflection the density can rise by up to (1 + |rho|)^2, so this floor is "
                         "then indicative, not a hard bound" if getattr(spec, "multipath", False) else "")))
