import sys, json, os, csv
sys.path.insert(0, "D:/rd-phase1")
from reflector_design.beamdesign import cad
src = "D:/rd-phase1-out/dmopt_oc_D3.2"; out = "D:/reflector_design/designs/phase1_scoping/STEP"
d = json.load(open(src + "/design.json"))
row = [r for r in csv.DictReader(open(src + "/operating_table.csv")) if float(r["range_m"]) == 20.0][0]
for v in d["hfss"]["variables"]:
    if v[0] == "sub_dx": v[1] = "%smm" % row["sub_dx_mm"]
    if v[0] == "sub_dz": v[1] = "%smm" % row["sub_dz_mm"]
cq = cad._cq(); parts = cad.build_parts(d, cq)
pre = "oc_D3.2_dualmode"
for name, (pos, surf) in parts.items():
    cq.exporters.export(pos, "%s/%s_%s.step" % (out, pre, name), exportType="STEP")
cq.exporters.export(parts["subreflector"][1], "%s/%s_subreflector_local_frame.step" % (out, pre), exportType="STEP")
asm = cq.Assembly()
for name, (pos, surf) in parts.items(): asm.add(pos, name=name)
asm.save("%s/%s_assembly_sub_at_20m.step" % (out, pre))
print(row["sub_dx_mm"], row["sub_dz_mm"]); print(os.listdir(out))
