import sys; sys.path.insert(0,"D:/rd-phase1")
import reflector_design.beamdesign.__main__ as m, numpy as np
from reflector_design.beamdesign import designer as dz
argv="--power 150 --freq 5.79GHz --antenna offset_cassegrain --rectenna-side 1 --distance 10 15 20 25 30 --dish 3.2 --horn-type dual_mode --no-horn-search --workers 1".split()
p=m.build_parser(); a=p.parse_args(argv); spec=m.spec_from_args(a,p)
geo,fp,info,ad,rect,cases=dz.build_adapter(spec,3.2,(20.0,16.0,0.12),False)
P=np.array(geo.rim)*1e3; print("rim x %.0f..%.0f y %.0f..%.0f z %.0f..%.0f"%(P[:,0].min(),P[:,0].max(),P[:,1].min(),P[:,1].max(),P[:,2].min(),P[:,2].max()), "major",geo.Ds_major*1e3)
