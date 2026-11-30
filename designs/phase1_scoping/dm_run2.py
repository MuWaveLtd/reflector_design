import sys
sys.path.insert(0, "D:/rd-phase1")
import reflector_design.beamdesign.__main__ as m
from reflector_design.beamdesign.designer import design
typ, d, th, tp, S, ss, tag = sys.argv[1:8]
argv = ("--power 150 --freq 5.79GHz --antenna %s --rectenna-side 1 --distance 10 15 20 25 30 --dish %s "
        "--settings-search %s --horn-type dual_mode --no-horn-search --workers 1 --out D:/rd-phase1-out/%s" % (typ, d, ss, tag)).split()
p = m.build_parser(); a = p.parse_args(argv); spec = m.spec_from_args(a, p)
spec.horn_theta0_deg = [float(th)]; spec.horn_tapers_db = [float(tp)]; spec.horn_S = [float(S)]
dd = design(spec); m.write(dd, a.out); print("wrote", a.out)
