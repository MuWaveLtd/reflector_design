"""Builds report/design_review/trade_path.html from its template, designs/design_review/summary.json and the
figures (images inlined).

    python -m validation.design_review_build
"""
import base64, json, re, os
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    src=open(R+'/report/design_review/trade_path_template.html').read()
    S=json.load(open(R+'/designs/design_review/summary.json'))
    rep=S['repoint']
    def img(m):
        return 'data:image/png;base64,'+base64.b64encode(open(R+'/designs/design_review/figures/'+m.group(1),'rb').read()).decode()
    src=re.sub(r'\{\{IMG:([^}]+)\}\}', img, src)
    def c(v, cap=85.0):
        return '<td class="n %s">%.1f</td>' % ('over' if v>cap else 'under', v)
    T=S['type']
    t2=json.load(open(R+'/designs/design_review/type/OC_H2_10_16_least_power.json'))
    t2r=json.load(open(R+'/designs/design_review/type/OC_H2_10_16_robust.json'))
    rows=[('Offset Cassegrain, dual-mode 14°/12 dB (chosen)',T['OC_H2_least_power']['h0'],T['OC_H2_least_power']['h90'],T['OC_H2_robust']['h0'],T['OC_H2_robust']['h90'],'%d'%T['OC_H2_least_power']['n_under']),
          ('… same, with mount re-pointing at 55–65 kft',T['OC_H2_least_power']['h0'],T['OC_H2_least_power']['h90_repoint'],T['OC_H2_robust']['h0'],T['OC_H2_robust']['h90_repoint'],'30'),
          ('Offset Cassegrain, dual-mode 10°/16 dB',t2['worst_h0_kW'],t2['worst_h90_kW'],t2r['worst_h0_kW'],t2r['worst_h90_kW'],'%d'%t2['n_under_cap']),
          ('Offset Gregorian, dual-mode 20°/14 dB',T['OG_H2_least_power']['h0'],T['OG_H2_least_power']['h90'],T['OG_H2_robust']['h0'],T['OG_H2_robust']['h90'],'%d'%T['OG_H2_least_power']['n_under']),
          ('Axisymmetric Cassegrain f/D 0.35, Kildal sub, dual-mode',T['CASS_H2_least_power']['h0'],T['CASS_H2_least_power']['h90'],T['CASS_H2_robust']['h0'],T['CASS_H2_robust']['h90'],'%d'%T['CASS_H2_least_power']['n_under']),
          ('Offset Cassegrain, conical 18°/22 dB',T['OC_H1_least_power']['h0'],T['OC_H1_least_power']['h90'],T['OC_H1_robust']['h0'],T['OC_H1_robust']['h90'],'%d'%T['OC_H1_least_power']['n_under'])]
    tt='<div class="tbl"><table><tr><th>35 m design</th><th>Least, wing along</th><th>Least, wing across</th><th>Robust, wing along</th><th>Robust, wing across</th><th>Cases ≤ 85 kW (least) /30</th></tr>'
    for r in rows: tt+='<tr><td>%s</td>%s%s%s%s<td class="n">%s</td></tr>'%(r[0],c(r[1]),c(r[2]),c(r[3]),c(r[4]),r[5])
    tt+='</table></div><p class="note">Worst-case source power in kW over 55–75 kft × 0/10/20° slant. Re-pointing was evaluated at 0° and 20° slant (55/60/65 kft); 70–75 kft cases need none.</p>'
    rp='<div class="tbl"><table><tr><th>Wing across, kft / slant</th><th>As built, least kW</th><th>Re-pointed, least kW</th><th>Re-pointed, robust kW</th><th>Aim shift at the aircraft (least / robust)</th></tr>'
    TY=json.load(open(R+'/designs/design_review/type/OC_H2_least_power.json'))['rows']
    for r in rep:
        if r['heading_deg']!=90: continue
        asb=[x['kW'] for x in TY if abs(x['alt_kft']-r['alt_kft'])<0.1 and x['slant_deg']==r['slant_deg'] and x['heading_deg']==90][0]
        rp+='<tr><td>%g kft / %g°</td>%s%s%s<td class="n">%.0f m / %.0f m</td></tr>'%(r['alt_kft'],r['slant_deg'],c(asb),c(r['repoint_least_kW']),c(r['repoint_robust_kW']),r['repoint_least_shift_m'],r['repoint_robust_shift_m'])
    rp+='</table></div><p class="note">100 m at 15.5 km is a 0.37° re-point of the mount. Method from the 7 Nov low-altitude study: 2-D sub grid (25 mm) with the aim moved in the offset plane.</p>'
    fill={}
    fill['VERDICT']='''<li><b>The 35 m offset Cassegrain is the right architecture once a ±0.25 dB power margin is required.</b> With the wing along the slant it needs 83.5 kW at worst over 55–75 kft and 0–20° slant. It is the only 35 m design under 85 kW on that basis: the offset Gregorian needs 117 kW and the axisymmetric Cassegrain 110 kW. With no margin it needs 78.8 kW, the lowest of the four types.</li>
<li><b>Its one weakness is the wing across the slant at 55–60 kft</b>, where it needs 131 kW as built. Two fixes work in the design model. Mount re-pointing by 0.15–0.4° brings those cases to 55–67 kW (67–74 kW with margin). A narrower, heavier-taper horn (10°, 16 dB) puts all 30 cases under 85 kW without re-pointing (worst 83.8 kW) but gives back the margin.</li>
<li><b>85 kW is a cap, not an optimum.</b> Against it the design has 7 % headroom with the wing along the slant and 4 % with it across (78.8 / 81.8 kW at 75 kft, 20°). With the ±0.25 dB margin, the wing-along case fits (83.5 kW) and the wing-across case at 75 kft, 20° is 1.9 % over (86.6 kW).</li>
<li><b>35 m is the smallest dish that meets the cap, not the lowest-power one.</b> 30 m needs 101 kW and 32.5 m needs 88 kW, while 37.5 m needs 71 kW and 40 m 65 kW (wing along). Above 35 m the choice is about cost and transport, not power.</li>
<li><b>The 12 dB horn taper is the optimum</b> at the long-range corner that sets the source size (79 kW, against 81–87 kW at 8, 16 and 20 dB). The feed angle (10–18°) moves it by under 0.5 kW. This matches the textbook maximum-gain edge taper of about 11–12 dB (Milligan §8-2).</li>'''
    fill['TYPE_TABLE']=tt
    fill['TYPE_TEXT']='''<p>Without a margin, the offset Gregorian and offset Cassegrain tie (80 and 79 kW), and only the Gregorian has no wing-heading problem. That is why the October trade over the old 15–24 km × 0–30° envelope ranked the Gregorian first.</p>
<p>The margin changes the ranking. At 55 kft, the Gregorian's and axisymmetric Cassegrain's least-power settings sit on a narrow spike, so holding coverage for ±0.25 dB costs them 45–50 % more power (the October trade measured +37–48 % at 15 km). The offset Cassegrain's large sub moves give a broad optimum with the wing along the slant, so its margin costs only about 6 %, close to the 0.25 dB itself. The conical horn costs 20–25 kW on the same dish, as it did in October.</p>'''
    fill['DIAM_TEXT']='''<ul><li><b>Wing along the slant:</b> the offset Cassegrain with the chosen 12 dB horn needs 100.6, 88.4, 78.9, 71.3 and 65.3 kW at 30, 32.5, 35, 37.5 and 40 m. <b>35 m is the first size under 85 kW.</b> The offset Gregorian follows the same path up to 35 m (99.8, 87.5, 81.5 kW).</li>
<li>A bigger dish keeps helping only if the horn taper rises with it. The Gregorian with its 14 dB horn gets worse above 35 m (88.7 kW at 37.5 m) because the beam becomes too narrow at short range. With a 22 dB horn it falls to 71 kW at 40 m, which is the same finding as the October dish-size check.</li>
<li><b>Wing across:</b> the offset Cassegrain's short-range problem grows with diameter (113 → 143 kW from 32.5 to 40 m with the 12 dB horn), because larger dishes need larger sub moves at short range. A 22 dB horn removes it at 37.5–40 m (83.5–84 kW).</li>
<li>Physical reason for the knee: at 75 kft and 20° (22.9 km) the diffraction spot λR/D is 33.9 m for a 35 m dish, about the 35 m wing span. A smaller dish spreads the power wider than the wing; a larger one has to be defocused at short range.</li></ul>'''
    fill['HORN_TEXT']='''<ul><li><b>Edge taper sets the long-range power.</b> With the wing along the slant the worst case is 78.6–79.2 kW at 12–14 dB for any feed angle, rising to 80.5–81.5 kW at 16 dB, 83–85 kW at 8 dB and 86–87 kW at 20 dB. The chosen 14°/12 dB is within 0.3 kW of the best point.</li>
<li><b>Taper also sets the short-range wing-across case</b> (right panel): heavier taper and a narrower feed cone shrink it from 131 kW (14°, 12 dB) to 84 kW (10°, 16 dB) and 83 kW (8°, 16 dB, at the grid edge). On the full 30 cases the 10°/16 dB horn has every case under 85 kW (worst 83.8 kW), but its robust wing-across power is still 136 kW at 55 kft, so it does not replace re-pointing if a margin is required.</li>
<li>The feed flare S (0.05–0.12) was not re-swept here. In October it changed the result by under 1.3 %.</li></ul>'''
    fill['POWER_TEXT']='''<ul><li>Inside 20° slant, the largest least powers are 78.8 kW (wing along) and 81.8 kW (wing across), both at 75 kft and 20°. The exception is the wing across at 55–60 kft (83–131 kW), which re-pointing fixes (table below).</li>
<li>The 85 kW line is crossed at 75 kft at about 25° slant with the wing along and about 22° with it across. That agrees with the 5 Nov slant-limit study (25° and 22°).</li>
<li>At the sizing case (75 kft, 20°), 85 kW gives 89 % coverage with the wing along and 85 % with it across, at the least-power sub setting. At shorter range, extra power at the same setting lowers coverage, because the beam centre goes over 40 W/m². The sub has to be re-tuned for the power actually used.</li></ul>'''+rp
    fill['PHYS']='''<li><b>Spot size.</b> Beamwidth scales as λ/D (Balanis §15.4, Milligan Ch. 8). λR/D at 75 kft and 20° is 39.5 / 33.9 / 29.6 m for 30 / 35 / 40 m dishes, against a 35 m wing. This matches the knee in the diameter sweep.</li>
<li><b>Near field.</b> R / (2D²/λ) is 0.33–0.48 for the 35 m dish over the envelope, so the wing is in the Fresnel region. Fresnel propagation is used for every number here, not a far-field gain formula.</li>
<li><b>Edge taper.</b> Milligan §8-2 (Scale 8-2 and the defocus example on p. 388) gives an optimum aperture edge taper of about 11–12 dB for maximum gain. The long-range corner is gain-limited, and the sweep's optimum there is 12 dB.</li>
<li><b>Geometry.</b> The OC is Granet 2002 Example 1 scaled, and the Mizuguchi condition holds (no cross-pol, no CP squint). The sweep found no Mizuguchi solution for a 22° feed cone with this sub and clearance, which is consistent with Granet's sizing limits.</li>
<li><b>Surface.</b> Ruze (Milligan Eq. 8-21): 0.5 mm rms main at λ = 51.7 mm costs 0.064 dB. It is in the loss budget.</li>
<li><b>Model accuracy.</b> Full-scale GO vs PO: ±0.8 % on power over three cases and 1.1 % at the 75 kft, 45° far corner. Our PO matches PyPO to 0.06 %. Fields agree to 1–2.5 % rms.</li>'''
    fill['CAVEATS']='''<li>All new numbers come from the GO + Fresnel design model. Re-pointing and the 10°/16 dB horn have no PO check yet. In October, PO found the OC's 15 km wing-across least-power setting marginal (77.9 % coverage vs GO's 80 %).</li>
<li>The diameter and horn sweeps used the 6 corner cases (time-boxed). In every 30-case run, those cases set the worst case. The diameter sweep tried two horn tapers per type, with the feed angle and geometry fractions held fixed, so the larger-dish values are upper bounds.</li>
<li>With the ±0.25 dB margin, the wing-across case at 75 kft and 20° is 86.6 kW, 1.9 % over the cap. 70 kft, 0°, wing across is 84.8 kW.</li>
<li>Pointing and surface were not re-run on this envelope. From October: 5 mdeg of pointing error breaks coverage at short range for every offset design, and the OC allows 1.33 mm rms on the main surface for +10 % power.</li>
<li>Mount re-pointing is not in the main code yet; it exists as scripts from the 7 Nov study.</li>
<li>The geometry-trial (F/D) sweep was dropped for time. The 9 Nov check found that geometry trials span about 1 % in power (74.0–75.0 kW).</li>'''
    fill['METHOD']='''Code: branch <code>claude/project-thread-ar7vat</code>, built on draft PR #10 (commit a3571bc: speed-ups, byte-identical goldens), which contains the PR #8 GO ray-sampling fix. Scripts: <code>validation/design_review_sweeps.py</code>, <code>design_review_repoint.py</code>, <code>design_review_covpower.py</code>, <code>design_review_figures.py</code>. Inputs: 5.8 GHz, LHCP, 0.75 dB feed line, WC175 input guide, main 0.5 mm / sub 0.3 mm rms, ≥ 80 % of the 12-panel wing in 25–40 W/m², site 1300 m. Each point uses <code>trade.power_matrix</code> (walk-free line plus band plus per-case pattern search) and quotes F2, the least power with a free sub move per case. Robust is <code>robust.score</code> at ±0.25 dB. Run time was about 40 minutes on 4 cloud cores. Raw results are in <code>designs/design_review/</code> (not committed), with a copy in the project files.'''
    for k,v in fill.items(): src=src.replace('{{%s}}'%k, v)
    assert '{{' not in src, re.findall(r'\{\{[^}]+\}\}',src)
    open(R+'/report/design_review/trade_path.html','w').write(src)
    print(len(src))


if __name__ == "__main__":
    main()
