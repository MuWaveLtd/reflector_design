"""STEP export tests: files only on request, sheets for the reflectors, 3 mm horn wall, the two frames, the API
(python -m unittest discover -s tests). Skipped without cadquery."""
import json, os, shutil, tempfile, threading, unittest, urllib.request, urllib.error
from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import design, write

try:
    import cadquery as cq
except ImportError:                                  # pragma: no cover
    cq = None


def _load(path):
    return cq.importers.importStep(path).val()


@unittest.skipIf(cq is None, "cadquery not installed")
class CadExport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from reflector_design.beamdesign import cad
        cls.cad = cad
        cls.root = tempfile.mkdtemp()
        cls.d = design(phase1_spec(distances_m=[10], antenna="cassegrain", dish_diameter_m=0.8), verbose=False)
        cls.folder = os.path.join(cls.root, "designs", "t", "cass")
        write(cls.d, cls.folder)
        cls.cad_after_write = os.path.exists(os.path.join(cls.folder, "CAD"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def test_not_written_by_a_design_run(self):
        self.assertFalse(self.cad_after_write)

    def test_both_modes_files_and_shapes(self):
        files = self.cad.export_folder(self.folder, "both")
        self.assertEqual(len(files), 6)
        names = {f["name"] for f in files}
        for part in ("main_reflector", "subreflector", "horn"):
            for mode in ("positioned", "surface"):
                self.assertIn("cass_%s_%s.step" % (part, mode), names)
        cdir = os.path.join(self.folder, "CAD")
        main = _load(os.path.join(cdir, "cass_main_reflector_positioned.step"))
        sub_pos = _load(os.path.join(cdir, "cass_subreflector_positioned.step"))
        sub_surf = _load(os.path.join(cdir, "cass_subreflector_surface.step"))
        horn_pos = _load(os.path.join(cdir, "cass_horn_positioned.step"))
        horn_surf = _load(os.path.join(cdir, "cass_horn_surface.step"))
        self.assertEqual((len(main.Solids()), len(sub_pos.Solids())), (0, 0))        # sheets
        self.assertEqual(len(horn_pos.Solids()), 1)
        g = self.d["geometry"]
        self.assertAlmostEqual(main.BoundingBox().zmin, 0.0, delta=g["primary_hole_radius"]["mm"] ** 2 / (4 * g["primary_focal_length"]["mm"]) + 0.01)
        self.assertAlmostEqual(main.BoundingBox().xmax, g["primary_diameter"]["mm"] / 2, places=2)
        self.assertAlmostEqual(sub_pos.BoundingBox().zmin, g["sub_vertex_height"]["mm"], places=1)
        self.assertAlmostEqual(sub_pos.BoundingBox().zmax, g["sub_rim_height"]["mm"], places=1)
        self.assertAlmostEqual(sub_surf.BoundingBox().zmin, 0.0, places=3)                # vertex at the origin
        hb, hs = horn_pos.BoundingBox(), horn_surf.BoundingBox()
        self.assertAlmostEqual(hs.zmin, 0.0, places=6)                                  # port face at the origin
        self.assertAlmostEqual(hb.zmax - hb.zmin, hs.zmax - hs.zmin, places=6)
        self.assertAlmostEqual(hb.zmax, self.d["horn"]["mouth_height_above_main_vertex"]["mm"], places=3)
        self.assertAlmostEqual(hs.xmax, self.d["horn"]["aperture_radius"]["mm"] + 3.0, delta=0.2)   # 3 mm wall

    def test_single_mode(self):
        shutil.rmtree(os.path.join(self.folder, "CAD"), ignore_errors=True)
        files = self.cad.export_folder(self.folder, "surface")
        self.assertEqual({f["name"].rsplit("_", 1)[1] for f in files}, {"surface.step"})
        with self.assertRaises(ValueError):
            self.cad.export_folder(self.folder, "bogus")

    def test_unsupported_antenna(self):
        d = json.loads(json.dumps(self.d))
        d["spec"]["antenna"] = "ring_focus"
        with self.assertRaises(ValueError):
            self.cad.build_parts(d)

    def test_horn_wall_and_dual_mode(self):
        m = lambda x: {"mm": x, "in": x / 25.4}
        h = dict(type="dual_mode", waveguide_radius=m(17.75), aperture_radius=m(55.0), waveguide_length=m(25.0), flare_length=m(150.0),
                 pre_step_radius=m(15.0), step_radius=m(22.0), phasing_section_length=m(10.0))
        solid, length = self.cad._horn_solid(cq, h)
        self.assertTrue(solid.isValid())
        self.assertAlmostEqual(length, 175.0)
        bb = solid.BoundingBox()
        self.assertAlmostEqual(bb.zmin, 0.0, places=6)
        self.assertAlmostEqual(bb.zmax, 175.0, places=6)


@unittest.skipIf(cq is None, "cadquery not installed")
class CadApi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from reflector_design.beamdesign.gui.server import Library, Jobs, make_handler, _Server
        cls.root = tempfile.mkdtemp()
        d = design(phase1_spec(distances_m=[10], antenna="cassegrain", dish_diameter_m=0.8), verbose=False)
        write(d, os.path.join(cls.root, "designs", "t", "cass"))
        lib = Library(cls.root)
        cls.httpd = _Server(("127.0.0.1", 0), make_handler(lib, Jobs(lib)))
        cls.port = cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        shutil.rmtree(cls.root, ignore_errors=True)

    def _req(self, path, body=None):
        url = "http://127.0.0.1:%d%s" % (self.port, path)
        hdr = {"Content-Type": "application/json"}
        req = urllib.request.Request(url, data=None if body is None else json.dumps(body).encode(), headers=hdr)
        try:
            with urllib.request.urlopen(req) as r:
                return r.status, r.read(), r.headers
        except urllib.error.HTTPError as e:
            return e.code, e.read(), e.headers

    def test_export_list_download(self):
        did = "designs/t/cass"
        code, body, _ = self._req("/api/cad?id=" + did)
        self.assertEqual(code, 200)
        info = json.loads(body)
        self.assertEqual((info["files"], info["supported"], info["available"]), ([], True, True))
        code, body, _ = self._req("/api/cad", dict(id=did, mode="positioned"))
        self.assertEqual(code, 200)
        files = json.loads(body)["files"]
        self.assertEqual(len(files), 3)
        code, data, hdr = self._req("/api/cadfile?id=%s&name=%s" % (did, files[0]["name"]))
        self.assertEqual(code, 200)
        self.assertIn(b"ISO-10303", data[:200])
        self.assertEqual(self._req("/api/cadfile?id=%s&name=../design.json" % did)[0], 404)
        self.assertEqual(self._req("/api/cad", dict(id=did, mode="nope"))[0], 400)
        self.assertEqual(self._req("/api/cad", dict(id="designs/none", mode="both"))[0], 404)
