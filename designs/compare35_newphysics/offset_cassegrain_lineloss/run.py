"""Re-evaluate the Phase 3 offset Cassegrain with the feed-line loss of report/FEED_LINE.md (no re-sizing)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, ROOT)
import reflector_design.beamdesign as beamdesign                                          # noqa: E402

old = json.load(open(os.path.join(ROOT, "designs/compare35_newphysics/offset_cassegrain/design.json"), encoding="utf-8"))
loss = float(sys.argv[1]) if len(sys.argv) > 1 else 0.75
d = beamdesign.evaluate_existing(old, {"line_loss_db": loss}, verbose=True)
beamdesign.write(d, HERE)
for o, n in zip(old["operating"], d["operating"]):
    print("%8.0f m  old %8.1f W  new %8.1f W  (%+.1f %%)  in-band %.1f / %.1f %%"
          % (o["altitude_m"], o["source_W"], n["source_W"], 100 * (n["source_W"] / o["source_W"] - 1), o["inband_pct"], n["inband_pct"]))
print("required", old["performance"]["required_source_W"], "->", d["performance"]["required_source_W"])
print("warnings", d["warnings"][:3])
