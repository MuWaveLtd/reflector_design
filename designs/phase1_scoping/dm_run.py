import sys
sys.path.insert(0, "D:/rd-phase1")
import reflector_design.beamdesign.__main__ as m
from reflector_design.beamdesign.designer import design
d = sys.argv[1]
argv = ("--power 150 --freq 5.79GHz --antenna offset_gregorian --rectenna-side 1 --distance 10 15 20 25 30 --dish %s "
        "--settings-search global --horn-type dual_mode --no-horn-search --workers 1 --out D:/rd-phase1-out/dm_og_D%s" % (d, d)).split()
p = m.build_parser(); a = p.parse_args(argv); spec = m.spec_from_args(a, p)
# best guess from the horn-optimised conical D=2.0 design: 38 deg half-angle, ~20 dB edge taper, S 0.19
spec.horn_theta0_deg = [38.0]; spec.horn_tapers_db = [20.0]; spec.horn_S = [0.19]
dd = design(spec)
m.write(dd, a.out)
print("wrote", a.out, "choice", dd["choice"])
