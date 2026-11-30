import sys

from reflector_design.beamdesign import core; sys.path.insert(0,"D:/rd-phase1")
import reflector_design.beamdesign.__main__ as m, numpy as np
from reflector_design.beamdesign import designer as dz
typ,D,th,tp,S=sys.argv[1:6]
argv=("--power 150 --freq 5.79GHz --antenna %s --rectenna-side 1 --distance 10 15 20 25 30 --dish %s --horn-type dual_mode --no-horn-search --workers 1"%(typ,D)).split()
p=m.build_parser(); a=p.parse_args(argv); spec=m.spec_from_args(a,p)
spec.horn_theta0_deg=[float(th)]; spec.horn_tapers_db=[float(tp)]; spec.horn_S=[float(S)]
dz._apply_process_settings(spec) if hasattr(dz,"_apply_process_settings") else None
geo,fp,info,ad,rect,cases=dz.build_adapter(spec,float(D),(float(th),float(tp),float(S)),False)
print("ua",ad.ua,"mv*lam",ad.mv*ad.__class__.__mro__[0].__dict__.get('x',1) if False else ad.mv)
import reflector_design.beamdesign.geometries.offset_gregorian as og
lam=og.em.cfg.lam; span=ad.mv*lam; ua=ad.ua; pu=(-ua[2],0,ua[0])
print("span m",span)
for t in np.linspace(-3,3,13):
    s=(t*span*ua[0],t*span*ua[2]); f=ad.field(s)
    if t==-3: print(type(ev).__name__ if False else "")
    row=[]
    for c in cases:
        k,ev=core._aim(ad,f,c).score(rect,spec,c,ad.lossf); row.append("%5.1f"%(100*ev["f_band"]))
    print("along %+.1f (%.0f,%.0f mm)"%(t,s[0]*1e3,s[1]*1e3)," ".join(row))
