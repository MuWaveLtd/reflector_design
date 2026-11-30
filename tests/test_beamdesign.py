"""Regression and validation tests of the design pipeline (topic files: test_horn, test_losses, test_ground_reflection,
test_granet, test_fanbeam, test_tau)."""
import math, os, sys, tempfile, unittest


from reflector_design.beamdesign import Spec, design, write
from reflector_design.beamdesign.geometries import cassegrain as cg, offset as of
from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import em
from reflector_design.beamdesign.nearfield import density_profile, fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency


class NearField(unittest.TestCase):
    def test_uniform_aperture_on_axis(self):
        em.set_frequency(5.79e9)
        a, n = 0.5, 1500
        dr = a / n
        A0 = 1 / math.sqrt(math.pi * a * a)
        rays = [((i + 0.5) * dr, A0 * (i + 0.5) * dr * dr) for i in range(n)]
        for z in (5, 25):
            num = density_profile(rays, z, [0.0])[0]
            ana = 4 / (math.pi * a * a) * math.sin(math.pi * a * a / (2 * em.cfg.lam * z)) ** 2
            self.assertAlmostEqual(num / ana, 1.0, places=3)


class SlantGeometry(unittest.TestCase):
    """Level rectenna at altitude h, ground offset x, beam tracking it: R = sqrt(h^2+x^2), psi = atan(x/h),
    surface density = beam density x cos(psi), footprint foreshortened by cos(psi) along the radial direction."""

    def setUp(self):
        em.set_frequency(5.79e9)
        from reflector_design.beamdesign.nearfield import Rectenna
        self.rect = Rectenna(1.0, 25.0, 35.0, shape="rectangle", height=25.5)

    def _spec(self, **kw):
        base = dict(power_w=1e5, freq_hz=5.79e9, distances_m=[], antenna="offset", rectenna_side_m=1.0,
                    rectenna_shape="rectangle", rectenna_height_m=25.5, geometry="slant", horn_search=False)
        base.update(kw)
        return Spec(**base).validate()

    def test_cases_geometry(self):
        s = self._spec(altitudes_m=[16764.0], ground_offsets_m=[0.0, 20000.0])
        c0, c1 = s.cases()
        self.assertEqual((c0.R, c0.psi, c0.factor), (16764.0, 0.0, 1.0))
        self.assertAlmostEqual(c1.R, math.hypot(16764.0, 20000.0), places=6)
        self.assertAlmostEqual(math.degrees(c1.psi), math.degrees(math.atan(20000 / 16764)), places=9)
        self.assertAlmostEqual(c1.factor, 16764.0 / c1.R, places=12)                  # cos(psi) = h / R

    def test_projection_by_hand(self):
        from reflector_design.beamdesign.spec import Case
        psi = math.radians(50.0)
        fp0 = self.rect.footprint(Case(R=1.0, altitude=1.0, offset=0.0, psi=psi, phi=0.0))
        # heading 0: the 25.5 m height axis is radial -> X extent 25.5 cos(50) = 16.391, Y extent 1.0
        self.assertAlmostEqual(max(p[0] for p in fp0) - min(p[0] for p in fp0), 25.5 * math.cos(psi), places=3)
        self.assertAlmostEqual(max(p[1] for p in fp0) - min(p[1] for p in fp0), 1.0, places=3)
        fp90 = self.rect.footprint(Case(R=1.0, altitude=1.0, offset=0.0, psi=psi, phi=math.pi / 2))
        self.assertAlmostEqual(max(p[0] for p in fp90) - min(p[0] for p in fp90), 1.0 * math.cos(psi), places=3)
        self.assertAlmostEqual(max(p[1] for p in fp90) - min(p[1] for p in fp90), 25.5, places=3)

    def test_zero_offset_equals_range(self):
        from reflector_design.beamdesign.geometries.offset import evaluate as off_eval
        from reflector_design.beamdesign.geometries import offset as off
        sl = self._spec(altitudes_m=[16764.0], ground_offsets_m=[0.0])
        rg = Spec(power_w=1e5, freq_hz=5.79e9, distances_m=[16764.0], antenna="offset", rectenna_side_m=1.0,
                  rectenna_shape="rectangle", rectenna_height_m=25.5, horn_search=False).validate()
        geo, fp, info = off.make(rg, 20.0)
        a, b = off_eval(rg, geo, fp, info)["rows"][0], off_eval(sl, geo, fp, info)["rows"][0]
        # at x = 0 the slant case is the range case with the rectenna turned 90 deg (height axis radial):
        # same coverage and power for this symmetric-enough beam to within one cell
        self.assertAlmostEqual(a["source_W"], b["source_W"], delta=0.02 * a["source_W"])
        self.assertAlmostEqual(a["inband_pct"], b["inband_pct"], delta=1.0)

    def test_far_field_surface_density_and_paths(self):
        from reflector_design.beamdesign.spec import Case
        from reflector_design.beamdesign.geometries.common import case_values
        from reflector_design.beamdesign.nearfield import fresnel_points
        lam, a, n = em.cfg.lam, 0.5, 80
        h = 2 * a / n
        xs = [-a + (i + 0.5) * h for i in range(n)]
        A0 = 1 / math.sqrt(math.pi * a * a)
        A = [[A0 if x * x + y * y <= a * a else 0j for y in xs] for x in xs]
        area = sum(1 for r in A for v in r if v) * h * h
        G = 4 * math.pi * (A0 * area) ** 2 / lam ** 2                                   # 4 pi |int A|^2 / lambda^2
        hgt, x = 3000.0, 4000.0                                                         # far field: 2D^2/lambda = 39 m
        c = Case(R=math.hypot(hgt, x), altitude=hgt, offset=x, psi=math.atan2(x, hgt), phi=0.0, factor=hgt / math.hypot(hgt, x))
        vals = case_values(self.rect, (xs, xs, A, h), c, 0.0)
        centre = min(range(len(self.rect.cells)), key=lambda i: math.hypot(*self.rect.cells[i]))
        expect = G * math.cos(c.psi) / (4 * math.pi * c.R ** 2)
        self.assertAlmostEqual(vals[centre] * c.factor / expect, 1.0, delta=0.005)
        pts = self.rect.project(c)                                                      # general path = grid path
        direct = fresnel_points(xs, xs, A, h, c.R, [p[0] for p in pts], [p[1] for p in pts])
        self.assertLess(max(abs(u - v) for u, v in zip(vals, direct)) / max(vals), 1e-9)


class GoldstoneMeasured(unittest.TestCase):
    """Measured link: JPL Goldstone 1975 (JPL TM 33-741): 26 m dish, 2.388 GHz, 1.54 km, 3.4 m x 7.2 m rectenna.
    Measured: 11.3 % of the transmitter output on the array (incl. feed-line losses, which the model excludes),
    (RF on array)/(peak density) ~ 20.9 m^2 (from Fig. 13), -1 dB half-width 2.4-3.15 m (Fig. 12).
    Model: the package's raised Cassegrain, 26 m, f/D 0.35, 12 dB horn, focused at infinity."""

    def test_beam_on_the_array(self):
        from reflector_design.beamdesign.geometries import cassegrain as cg
        em.set_frequency(2.388e9)
        spec = Spec(power_w=4.5e5, freq_hz=2.388e9, distances_m=[1540.0], antenna="cassegrain", horn_search=False).validate()
        geo, fp, info = cg.make_raised(spec, 26.0, "equal_blockage", 0.0, 32.0, 12.0, 0.12, 0.35)
        rb, _ = cg._block(geo, fp, info["z_mouth"])
        rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, rb, nray=600)
        W, H, R = 3.4, 7.2, 1540.0
        rmax = math.hypot(W, H)
        rhos = [rmax * i / 300 for i in range(301)]
        prof = density_profile(rays, R, rhos)
        n = 60
        tot = 0.0
        for i in range(n):
            for j in range(2 * n):
                r = math.hypot(-W / 2 + (i + 0.5) * W / n, -H / 2 + (j + 0.5) * H / (2 * n)) / rmax * 300
                k = min(int(r), 299)
                tot += prof[k] + (prof[k + 1] - prof[k]) * (r - k)
        tot *= (W / n) * (H / (2 * n))
        self.assertAlmostEqual(tot, 0.113, delta=0.010)                 # share of the power on the array
        self.assertAlmostEqual(tot / max(prof), 20.9, delta=1.5)        # m^2
        thr = prof[0] * 10 ** -0.1
        k = next(k for k in range(len(prof)) if prof[k] < thr)
        self.assertTrue(2.4 <= rhos[k] <= 3.2)                           # -1 dB half-width (m)
        em.set_frequency(5.79e9)


class ShapedCassegrain(unittest.TestCase):
    """Dual-shaped Cassegrain synthesis (Milligan Sec. 8-20.4)."""

    def setUp(self):
        em.set_frequency(5.79e9)
        self.spec = phase1_spec(distances_m=[10.0], antenna="cassegrain").validate()

    def test_classical_mapping_reproduces_classical_surfaces(self):
        from reflector_design.beamdesign.geometries import cassegrain_shaped as cs
        geo0, fp, info = cg.make_raised(self.spec, 2.0, "equal_blockage", 0.0, 32.0, 12.0, 0.12, 0.35)
        sh = cs.ShapedCassegrain(geo0, fp, 0.0, mapping=lambda t: (geo0.trace(t, 0.0) or (0.0, 0.0))[0])
        self.assertLess(max(abs(z - r * r / (4 * geo0.f)) for r, z in sh.main[5:]), 1e-8)
        self.assertLess(max(abs(z - (geo0.z_hc + geo0.a * math.sqrt(1 + x * x / geo0.b ** 2))) for x, z in sh.sub), 1e-8)
        self.assertAlmostEqual(sh.Rv, geo0.b ** 2 / geo0.a, places=4)

    def test_prescribed_aperture_and_equal_path(self):
        from reflector_design.beamdesign.geometries import cassegrain_shaped as cs
        geo, fp, info = cs.make(self.spec, 2.0, (32.0, 12.0, 0.12, 0.0))
        Ls = [geo.trace(geo.theta0 * i / 10, 0.0)[1] for i in range(1, 10)]
        self.assertLess((max(Ls) - min(Ls)) / em.cfg.lam, 1e-4)
        rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, 0.0)
        self.assertGreater(aperture_efficiency(rays, 2.0), 0.8)          # uniform aperture: spillover only
        pts = cs.describe(self.spec, geo, fp, info, dict(r_block=0.15, mismatch=dict(return_loss_db=20.0)))["profiles"]
        for k in ("main_mm", "sub_mm"):
            p = pts[k]
            self.assertTrue(all(p[i + 1][0] > p[i][0] for i in range(len(p) - 1)), msg=k)   # no duplicate / folded points


class MinPowerFallback(unittest.TestCase):
    def test_missing_designs_ranked_by_coverage_not_power(self):
        # when no candidate meets the target, the better-covering one must win even though it needs more power
        from reflector_design.beamdesign.designer import _merit
        spec = Spec(power_w=1e9, freq_hz=5.79e9, distances_m=[160.0], antenna="offset", sizing_objective="min_power")
        poor = dict(meets_target=False, worst_inband_pct=36.8, mean=36.8, required_source_W=464.0)
        good = dict(meets_target=False, worst_inband_pct=79.5, mean=79.5, required_source_W=1500.0)
        ok = dict(meets_target=True, worst_inband_pct=90.1, mean=90.1, required_source_W=5000.0)
        self.assertGreater(_merit(spec, good), _merit(spec, poor))
        self.assertGreater(_merit(spec, ok), _merit(spec, good))


class PublishedBeamwidth(unittest.TestCase):
    """Far-field HPBW of the models' own aperture fields vs the published law HPBW = (1.02 + 0.0135 Te) lambda/D
    (Goldsmith; used by the GBT, whose 100 m offset Gregorian measures 1.222 lambda/D at Te 14 +- 2 dB).
    Full table: validation/beamwidth_benchmark.py."""

    def setUp(self):
        sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "validation"))
        import beamwidth_benchmark as bb
        self.bb = bb
        ctx = bb.no_clearance_check()
        ctx.__enter__()
        self.addCleanup(ctx.__exit__, None, None, None)
        em.set_frequency(5.79e9)
        self.spec = phase1_spec(power_w=200.0, distances_m=[100.0], antenna="offset_gregorian", horn_search=False).validate()

    def test_offset_gregorian_gbt(self):
        bb = self.bb
        geo, fp, _ = og.make(self.spec, bb.D, (32.0, 14.0, 0.12))
        kx, ky = bb.planar_k(geo.aperture_field((0.0, 0.0, 0.0), n=160))
        te = 14.0 + 40 * math.log10(1 / math.cos(geo.theta_e / 2))
        for k in (kx, ky):
            self.assertAlmostEqual(k / bb.goldsmith(te), 1.0, delta=0.01)
        self.assertTrue(1.18 <= kx <= 1.25)          # GBT measured 1.222 at Te 14 +- 2 dB

    def test_offset_and_cassegrain(self):
        bb = self.bb
        geo, fp, _ = of.make(self.spec, bb.D, (32.0, 14.0, 0.12))
        kx, ky = bb.planar_k(geo.aperture_field(fp, 0.0, n=160, squint=False))
        te = bb.offset_edge_taper(geo, fp)
        self.assertAlmostEqual(kx / bb.goldsmith(te), 1.0, delta=0.01)
        self.assertAlmostEqual(ky / bb.goldsmith(te), 1.0, delta=0.01)
        geo, fp, info = cg.make_raised(self.spec, bb.D, "equal_blockage", 0.0, 32.0, 14.0, 0.12, 0.40)
        k = bb.axisym_k(axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, 0.0, nray=1500))
        self.assertAlmostEqual(k / bb.goldsmith(14.0 + 40 * math.log10(1 / math.cos(geo.theta0 / 2))), 1.0, delta=0.01)


class SizingObjective(unittest.TestCase):
    """Least-power evaluation of the rectenna metric on hand-worked cell values (band 25-35, ratio 1.4)."""

    def test_least_power_vs_best_coverage(self):
        from reflector_design.beamdesign.nearfield import Rectenna
        vals = [float(v) for v in range(1, 11)]               # density per W at the horn in 10 cells
        cov = Rectenna(1.0, 25.0, 35.0)
        ev = cov.eval_values(vals, 1e9)
        self.assertAlmostEqual(ev["f_band"], 0.3)              # best is 3 cells: {5,6,7}...{8,9,10}
        self.assertAlmostEqual(ev["p_horn"], 25.0 / 5)         # tie -> more power (window starting at 5)
        mp = Rectenna(1.0, 25.0, 35.0, target=0.3)
        ev = mp.eval_values(vals, 1e9)
        self.assertTrue(ev["meets"])
        self.assertAlmostEqual(ev["p_horn"], 25.0 / 8)         # least power with 3 cells: window {8, 9, 10}
        ev = mp.eval_values(vals, 2.0)                          # limit below 25/8: falls back to best coverage
        self.assertFalse(ev["meets"])
        self.assertLessEqual(ev["p_horn"], 2.0)
        self.assertGreater(mp.rank(mp.eval_values(vals, 1e9)), mp.rank(ev))
        # hot-spot guard: a beam whose peak beside the rectenna is 20 per W (vs 8-10 on it) would put
        # 20 * 25/8 = 62.5 W/m^2 beside it at the least power, > 1.25 * 35, so the target cannot be met
        # and the fallback power is capped at 1.25 * 35 / 20
        ev = mp.eval_values(vals, 1e9, guard=20.0)
        self.assertFalse(ev["meets"])
        self.assertLessEqual(ev["p_horn"], 1.25 * 35 / 20 + 1e-12)
        ev = mp.eval_values(vals, 1e9, guard=5.0)                # beside-peak below the cells: no effect
        self.assertTrue(ev["meets"])
        self.assertAlmostEqual(ev["p_horn"], 25.0 / 8)

    def test_spec_limits(self):
        Spec(power_w=5e5, freq_hz=5.79e9, distances_m=[15240, 22860], antenna="offset", rectenna_side_m=1.0,
             rectenna_shape="rectangle", rectenna_height_m=29.0, sizing_objective="min_power",
             dish_candidates_m=[20, 35, 60]).validate()
        with self.assertRaises(ValueError):
            Spec(power_w=1, freq_hz=5.79e9, distances_m=[10], antenna="offset", sizing_objective="cheapest").validate()


class BeamMetrics(unittest.TestCase):
    """Gain and beamwidth outputs against the analytic uniform circular aperture (Airy pattern):
    gain 4 pi A / lambda^2, and full widths 2 R u / (k a) with [2 J1(u)/u]^2 = 0.5 or 0.1."""

    @staticmethod
    def _airy_u(level):
        lo, hi = 1e-6, 3.8
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if (2 * em.j1(mid) / mid) ** 2 > level:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def setUp(self):
        em.set_frequency(5.79e9)
        self.a = 0.5
        self.G = 4 * math.pi * math.pi * self.a ** 2 / em.cfg.lam ** 2
        self.R = 3000.0                        # 78 x 2D^2/lambda: far field

    def _check(self, b, R):
        ka = em.cfg.k * self.a
        self.assertAlmostEqual(b["gain_ff_dBic"], em.db10(self.G), delta=0.02)
        self.assertAlmostEqual(b["gain_at_range_dBic"], em.db10(self.G), delta=0.05)    # Friis in the far field
        for lvl, level in ((3, 0.5), (10, 0.1)):
            w = 2 * R * math.tan(math.asin(self._airy_u(level) / ka))
            for ax in ("x", "y"):
                self.assertAlmostEqual(b["bw%d_%s_m" % (lvl, ax)] / w, 1.0, delta=0.01, msg="bw%d_%s" % (lvl, ax))

    def test_axisymmetric(self):
        from reflector_design.beamdesign.geometries.common import axisym_beam
        n = 1500
        dr = self.a / n
        A0 = 1 / math.sqrt(math.pi * self.a ** 2)
        rays = [((i + 0.5) * dr, A0 * (i + 0.5) * dr * dr) for i in range(n)]
        b = axisym_beam(rays, self.R, 1.0, 1.0)
        self._check(b, self.R)
        self.assertAlmostEqual(b["bw3_x_deg"], math.degrees(1.029 * em.cfg.lam / (2 * self.a)), delta=0.01)   # 1.029 lambda/D

    def test_planar(self):
        from reflector_design.beamdesign.geometries.common import planar_beam
        n = 120
        h = 2 * self.a / n
        xs = [-self.a + (i + 0.5) * h for i in range(n)]
        A0 = 1 / math.sqrt(math.pi * self.a ** 2)
        A = [[A0 if x * x + y * y <= self.a ** 2 else 0j for y in xs] for x in xs]
        area = sum(1 for r in A for v in r if v) * h * h          # the stair-cased disc's own area
        b = planar_beam((xs, xs, A, h), self.R, 1.0, 1.0, 0.0)
        self.G = 4 * math.pi * area * (A0 * A0 * area) / em.cfg.lam ** 2
        self._check(b, self.R)


class ProjectDesignGeometry(unittest.TestCase):
    """Geometry of the Phase 1 project designs at 5.79 GHz against the defining equations (Milligan Ch. 8), plus two
    regression pins that are code output, not independent values (marked as such)."""
    def setUp(self):
        em.set_frequency(5.79e9)
        self.spec = phase1_spec(distances_m=[25], antenna="offset").validate()

    def test_vertex_cassegrain_v3(self):
        """CV100 v3 horn (24 deg, -8 dB, S 0.16): e from Eq. 8-63 is unchanged; 2c = f + pc
        now uses the practical phase centre (v1 catalogue: 273.3 mm with the LSQ centre)."""
        geo, fp, info = cg.make_vertex(self.spec, 1.0, 24, 8, 0.16)
        psi0 = 2 * math.atan(geo.D / (4 * geo.f))
        e_863 = math.sin((psi0 + geo.theta0) / 2) / math.sin((psi0 - geo.theta0) / 2)   # Milligan Eq. 8-63
        self.assertAlmostEqual(geo.e, e_863, places=12)
        self.assertAlmostEqual(geo.e, 1.53986, places=4)       # regression pin (code output, not independent)
        self.assertAlmostEqual(2 * geo.c, geo.f + fp.pc, places=9)
        self.assertAlmostEqual(2 * geo.c * 1e3, 273.3, delta=3.0)   # v1 catalogue value (HFSS build sheet of the v1 design)

    def test_offset_squint_walk(self):
        geo, fp, info = of.make(self.spec, 0.8)
        squint = math.asin(em.cfg.lam * math.sin(geo.psi0) / (4 * math.pi * geo.f))          # Milligan Eq. 8-48
        self.assertAlmostEqual(25e3 * math.tan(geo.g["squint"]), 25e3 * math.tan(squint), places=6)
        self.assertAlmostEqual(25e3 * math.tan(geo.g["squint"]), 149.1, delta=0.5)   # regression pin (code output, not independent)

    def test_offset_focal_length_of_the_0p8_m_dish(self):
        geo, fp, info = of.make(self.spec, 0.8)
        self.assertAlmostEqual(geo.f * 1e3, 549.1, delta=0.3)   # regression pin (code output, not independent): O8 = 0.8 m offset

    def test_offset_gregorian_mizugutch(self):
        geo, fp, info = og.make(self.spec, 0.85)
        lhs, rhs = geo.M * math.tan(geo.g / 2), math.tan(geo.alpha / 2)
        self.assertAlmostEqual(lhs, rhs, places=9)
        self.assertLess(math.degrees(geo.circ_err), 0.1)
        self.assertAlmostEqual(math.degrees(geo.theta_e), 32.0, delta=0.3)
        H86 = -2 * geo.f * (math.tan(geo.g / 2) - geo.M * math.tan(geo.alpha / 2)) / (1 + geo.M * math.tan(geo.g / 2) * math.tan(geo.alpha / 2))
        self.assertAlmostEqual(H86, geo.H, places=6)


class GregorianExactFocus(unittest.TestCase):
    """Offset Gregorian G85 aperture field from the exact trace of the translated sub.
    Reference densities come from validation/exact_gregorian.py, an independent numpy tracer that
    integrates over polar feed angles (330 x 360 rays) with no beamdesign field code."""

    @classmethod
    def setUpClass(cls):
        em.set_frequency(5.79e9)
        cls.spec = phase1_spec(distances_m=[25], antenna="offset_gregorian").validate()
        cls.geo, cls.fp, _ = og.make(cls.spec, 0.85)

    def test_nominal_energy_and_efficiency(self):
        geo = self.geo
        # energy conservation end to end (Eq. 8-84 ray tubes + Fresnel propagation): the power crossing a
        # +-5 m plane at 20 m equals the feed co-pol power inside the 32 deg sub cone (minus a small tail).
        # (Not sum |A|^2 h^2: the gridded field is a quadrature representation, not a pointwise sample.)
        g = [-5.0 + 0.1 * i for i in range(101)]
        m = fresnel_map(*geo.aperture_field(), 20.0, [geo.H + x for x in g], g)
        self.assertAlmostEqual(sum(map(sum, m)) * 0.01, self.fp.frac_within(32.0), delta=0.01)
        eta = abs(geo.aperture_integral()) ** 2 / (math.pi * (geo.D / 2) ** 2)
        self.assertAlmostEqual(eta, 0.66076, delta=0.002)   # regression pin (code output, not independent)

    def _check(self, T, R, ref):
        xs, ys, A, h = self.geo.aperture_field(T)
        pts = [(0.0, 0.0), (0.475, 0.475), (-0.475, 0.0), (0.0, 0.475)]
        for (x, y), s_ref in zip(pts, ref):
            s = fresnel_map(xs, ys, A, h, R, [self.geo.H + x], [y])[0][0]
            self.assertAlmostEqual(s / s_ref, 1.0, delta=0.015, msg="(%g, %g) at %g m" % (x, y, R))

    def test_moved_sub_10m(self):
        self._check((0.0531616, 0.0, -0.0480227), 10.0, (2.940241e-01, 1.865348e-01, 2.196189e-01, 2.388734e-01))

    def test_moved_sub_5m_folded_ray_map(self):
        # this v2 setting folds the ray map (a caustic crosses the aperture plane); both sheets must add
        self._check((0.0697041, 0.0, -0.073333), 5.0, (3.405794e-01, 1.992099e-01, 1.666236e-01, 2.613224e-01))


class EndToEnd(unittest.TestCase):
    def test_cli_style_run(self):
        d = design(phase1_spec(distances_m=[20], antenna="offset", dish_diameter_m=0.8), verbose=False)
        self.assertGreater(d["performance"]["mean_inband_pct"], 90)
        with tempfile.TemporaryDirectory() as tmp:
            write(d, tmp)
            for fn in ("design.json", "HFSS_BUILD.md", "operating_table.csv", "hfss_variables.csv"):
                self.assertTrue(os.path.exists(os.path.join(tmp, fn)))

    def test_other_frequency(self):
        d = design(Spec(power_w=100, freq_hz=2.45e9, distances_m=[10], antenna="offset", dish_diameter_m=1.5), verbose=False)
        self.assertAlmostEqual(d["wavelength_mm"], 122.364, places=2)
        self.assertGreater(d["performance"]["aperture_efficiency_pct"], 55)
