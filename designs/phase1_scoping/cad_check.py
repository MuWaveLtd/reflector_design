import sys,json,math; sys.path.insert(0,"D:/rd-phase1")
from reflector_design.beamdesign import cad
d=json.load(open(sys.argv[1]+"/design.json"))
parts=cad.build_parts(d)
for k,(pos,surf) in parts.items():
    bb=pos.BoundingBox(); print(k,"x %.0f..%.0f y %.0f..%.0f z %.0f..%.0f"%(bb.xmin,bb.xmax,bb.ymin,bb.ymax,bb.zmin,bb.zmax), "area",round(pos.Area()))
g=d["geometry"]; print("sub_rim_chord",g["sub_rim_chord"]["mm"],"F-Fp xF,zF",g["feed_phase_centre_xyz"])
