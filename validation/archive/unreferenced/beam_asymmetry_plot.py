"""Why the 35 m offset Cassegrain's beam is lopsided in x but mirror-symmetric in y (designs/range15_30/offset_cassegrain,
the model behind the 15-30 km CSVs: GO aperture field + Fresnel, beam-normal plane at range R).

The antenna has one mirror plane (y = 0), so y-symmetry is exact for any sub setting in that plane. Nothing forces
x-symmetry; with the sub at its design position the beam is still x-symmetric to about 0.1 %, and the per-range sub move
(rigid, in the x-z plane) is what makes it lopsided. Asymmetry = max |S(x) - S(-x)| / peak along the cut through the aim
point (and the same in y). Densities at each range's design source power, all losses.

    python -m validation.beam_asymmetry_plot      -> validation/pypo_setup/beam_asymmetry_15-30km.png
"""
import json, os
import numpy as np
import matplotlib

from reflector_design.beamdesign import designer
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map

FOLDER = os.path.join("designs", "range15_30", "offset_cassegrain")
OUT = os.path.join("validation", "pypo_setup", "beam_asymmetry_15-30km.png")
CUT = np.linspace(-40.0, 40.0, 321)


def setup():
    d = json.load(open(os.path.join(FOLDER, "design.json"), encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    return d, geo, 10 ** (-d["loss_budget"]["total_db"] / 10)


def cuts(geo, T, R, scale):
    axs, ays, A, h = geo.aperture_field(T)
    sx = np.asarray(fresnel_map(axs, ays, A, h, R, list(geo.H + CUT), [0.0]))[:, 0] * scale
    sy = np.asarray(fresnel_map(axs, ays, A, h, R, [geo.H], list(CUT)))[0, :] * scale
    return sx, sy


def asym(s):
    return float(np.max(np.abs(s - s[::-1])) / s.max())


def main():
    d, geo, lossf = setup()
    rows = sorted(d["operating"], key=lambda r: r["range_m"])
    stats = []
    for r in rows:
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        sx, sy = cuts(geo, T, r["range_m"], lossf * r["horn_W"])
        nx, ny = cuts(geo, (0.0, 0.0, 0.0), r["range_m"], 1.0)
        stats.append(dict(R=r["range_m"], move=float(np.hypot(r["sub_dx_mm"], r["sub_dz_mm"])), ax=asym(sx), ay=asym(sy),
                          ax0=asym(nx), sx=sx, T=T))
        print("%6.0f m  move %5.0f mm  x-asym %.4f  y-asym %.6f  (sub at design position: x-asym %.4f)"
              % (r["range_m"], stats[-1]["move"], stats[-1]["ax"], stats[-1]["ay"], stats[-1]["ax0"]))
    worst = max(stats, key=lambda s: s["ax"])
    R = worst["R"]
    axs, ays, A, h = geo.aperture_field(worst["T"])
    g2 = np.linspace(-40.0, 40.0, 161)
    r0 = next(r for r in rows if r["range_m"] == R)
    S = np.asarray(fresnel_map(axs, ays, A, h, R, list(geo.H + g2), list(g2))).T * lossf * r0["horn_W"]   # S[y, x]

    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(17, 5.4))
    im = a1.imshow(S, origin="lower", extent=[g2[0], g2[-1], g2[0], g2[-1]], cmap="inferno")
    a1.contour(g2, g2, S, levels=[25, 40], colors=["cyan", "white"], linewidths=1)
    a1.contour(-g2, g2, S, levels=[25], colors=["cyan"], linewidths=1, linestyles="--")
    a1.axhline(0, color="green", ls=":", lw=1); a1.axvline(0, color="0.7", ls=":", lw=1)
    fig.colorbar(im, ax=a1, shrink=0.85, label="W/m²")
    a1.set(xlabel="x (m), in the antenna's plane of symmetry", ylabel="y (m)",
           title="%.0f km: density (25 W/m² contour solid,\nits mirror in x dashed; 40 W/m² white)" % (R / 1e3))
    sx = worst["sx"]
    a2.plot(CUT, sx, color="C0", label="x cut")
    a2.plot(CUT, sx[::-1], color="C0", ls="--", label="x cut mirrored (x -> -x)")
    a2.axhspan(25, 40, color="green", alpha=0.08, label="25-40 W/m² band")
    a2.set(xlabel="x (m)", ylabel="W/m²", title="%.0f km: x cut through the aim point\n(sub moved %.0f mm: max difference %.1f %% of peak)"
           % (R / 1e3, worst["move"], 100 * worst["ax"]))
    a2.legend(fontsize=8)
    Rk = [s["R"] / 1e3 for s in stats]
    a3.plot(Rk, [100 * s["ax"] for s in stats], "o-", color="C3", label="x asymmetry, sub as designed")
    a3.plot(Rk, [100 * s["ax0"] for s in stats], "s--", color="0.4", label="x asymmetry, sub at design position (no move)")
    a3.plot(Rk, [100 * s["ay"] for s in stats], "^:", color="green", label="y asymmetry, sub as designed")
    a3.set(xlabel="propagation distance (km)", ylabel="max |S(u) - S(-u)| / peak (%)",
           title="Asymmetry against distance, with the sub move")
    t = a3.twinx()
    t.bar(Rk, [s["move"] for s in stats], width=0.5, alpha=0.18, color="C1")
    t.set_ylabel("sub move (mm)", color="C1")
    a3.legend(fontsize=8, loc="upper right")
    fig.suptitle("35 m offset Cassegrain: one mirror plane (y = 0), and the sub move breaks the x symmetry", fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT, dpi=130, bbox_inches="tight")
    assert max(s["ay"] for s in stats) < 1e-3 and max(s["ax0"] for s in stats) < 0.01      # self-check of the claim
    print("wrote", OUT)


if __name__ == "__main__":
    main()
