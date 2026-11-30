"""Phase 1 offset Gregorian (0.90 m): full final evaluation of shorter feed horns that fit beside the ray bundles,
against the chosen long horn (32 deg / 22 dB / S 0.08). The horn search only sweeps S at the winning taper, and at
22 dB the short horns are too wide to fit, so the lighter-taper short horns are evaluated here explicitly.

    python validation/compact_horn_trade.py
"""
import json, pathlib, sys, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

ROOT = pathlib.Path(__file__).resolve().parents[1]
HORNS = [(32.0, 22.0, 0.08), (32.0, 22.0, 0.12), (32.0, 20.0, 0.12), (32.0, 20.0, 0.16),
         (32.0, 18.0, 0.12), (32.0, 18.0, 0.16), (32.0, 18.0, 0.20)]


def one(h):
    from reflector_design.beamdesign import em
    from reflector_design.beamdesign.spec import Spec
    from reflector_design.beamdesign.designer import finalise
    from reflector_design.beamdesign.horn import feed, horn_geometry
    d0 = json.load(open(ROOT / "designs/phase1_final_shorthorns_1m_5-25m_200W/offset_gregorian/design.json"))
    spec = Spec(**d0["spec"]).validate()
    em.set_frequency(spec.freq_hz)
    t = time.time()
    d = finalise(spec, 0.9, h)
    g = horn_geometry(feed(*h))
    ops = d["operating"]
    return dict(horn=h, aperture_mm=round(2e3 * g["aperture_radius"], 1), flare_mm=round(1e3 * g["flare_length"], 1),
                total_mm=round(1e3 * (g["flare_length"] + g["waveguide_length"]), 1), gain_dbic=round(g["gain_dbic"], 2),
                mean=d["performance"]["mean_inband_pct"], worst=min(r["inband_pct"] for r in ops),
                per_range=[r["inband_pct"] for r in ops], eff=d["performance"]["aperture_efficiency_pct"],
                secs=round(time.time() - t))


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=7) as ex:
        rows = list(ex.map(one, HORNS))
    out = ROOT / "designs/phase1_final_shorthorns_1m_5-25m_200W/compact_horn_trade.json"
    json.dump(rows, open(out, "w"), indent=1)
    print("| Horn (θ0 / taper / S) | Aperture | Flare | Flare + waveguide | Horn gain | Mean in band | Worst range | Per range 5…25 m |")
    print("|---|---|---|---|---|---|---|---|")
    for r in rows:
        th, tp, S = r["horn"]
        print("| %g° / %g dB / %g | %.0f mm | %.0f mm | %.0f mm | %.1f dBic | **%.1f%%** | %.1f%% | %s |" % (
            th, tp, S, r["aperture_mm"], r["flare_mm"], r["total_mm"], r["gain_dbic"], r["mean"], r["worst"],
            " ".join("%.0f" % v for v in r["per_range"])))
