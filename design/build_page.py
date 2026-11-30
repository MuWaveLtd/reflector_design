"""Inject results/plot_data.json + design facts into the chart page."""
import json, os
ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
data = json.load(open(ROOT + "/results/plot_data.json"))
summ = json.load(open(ROOT + "/results/design_summary.json"))
facts = []
for name, label in (("B2_D900", "0.9 m dish (200 W, recommended)"), ("B_D800", "0.8 m dish (200 W, smallest)"), ("A_D1200", "1.2 m dish (100 W)")):
    g = summ["designs"][name]["geometry"]
    d = summ["designs"][name]
    facts.append(dict(title=label, rows=[
        ["Main Ø / focal length", "%.0f / %.0f mm" % (g["D_mm"], g["f_mm"])],
        ["Main depth", "%.1f mm" % g["main_depth_mm"]],
        ["Subreflector Ø", "%.0f mm" % g["Ds_mm"]],
        ["Sub vertex z", "%.1f mm" % g["sub_vertex_z_mm"]],
        ["Ellipse 2a", "%.1f mm" % (2 * g["ellipse_a_mm"])],
        ["Ellipse e / axis tilt", "%.3f / %.1f°" % (g["ellipse_e"], g["ellipse_axis_tilt_deg"])],
        ["Feed phase centre z", "%.1f mm" % g["feed_phase_centre_z_mm"]],
        ["Horn mouth z", "%.1f mm" % g["horn_aperture_z_mm"]],
        ["Antenna efficiency", "%.1f %%" % d["aperture_efficiency_pct"]],
    ]))
h = summ["horn"]
facts.append(dict(title="Feed horn (all designs)", rows=[
    ["Aperture Ø", "%.1f mm" % h["aperture_diameter_mm"]],
    ["Flare length", "%.1f mm" % h["flare_axial_length_mm"]],
    ["Flare half-angle", "%.1f°" % h["flare_half_angle_deg"]],
    ["Throat (WC150)", "Ø %.1f mm" % h["throat_diameter_mm"]],
    ["CP taper at 32°", "%.0f dB" % h["cp_edge_taper_at_theta0_dB"]],
    ["Phase centre behind mouth", "%.1f mm" % h["phase_centre_behind_aperture_mm"]],
    ["Cross-pol loss", "%.2f dB" % h["cross_pol_loss_dB"]],
]))
data["facts"] = facts
data["offset"] = json.load(open(ROOT + "/results/offset_design.json"))
data["greg"] = json.load(open(ROOT + "/results/offset_gregorian_design.json"))
data["cass"] = json.load(open(ROOT + "/results/cassegrain_design.json"))
data["cassv"] = json.load(open(ROOT + "/results/cassegrain_vertexfeed_design.json"))
tpl = open(os.path.join(ROOT, "design/page_template.html")).read()
out = tpl.replace("/*DATA*/", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
os.makedirs(ROOT + "/report", exist_ok=True)
open(ROOT + "/report/design_charts.html", "w").write(out)
print("written", len(out))
