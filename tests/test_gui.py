"""GUI back-end tests: rectenna shapes, re-evaluation, and the HTTP API (python -m unittest discover -s tests)."""
import json, math, os, shutil, subprocess, sys, tempfile, threading, time, unittest, urllib.request, urllib.error
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from beamdesign import Spec, design, evaluate_existing, write
from beamdesign.nearfield import Rectenna
from beamdesign.gui.server import Library


def test_gui_imports_from_installed_package(tmp_path):
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    result = subprocess.run(
        [sys.executable, "-c", "import beamdesign.gui.server"],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


class RectennaShapes(unittest.TestCase):
    def test_square_unchanged(self):
        r = Rectenna(1.0)
        self.assertEqual(len(r.cells), 400)
        self.assertAlmostEqual(r.area, 1.0)

    def test_circle(self):
        r = Rectenna(1.2, shape="circle")
        self.assertAlmostEqual(r.area, math.pi * 0.36)
        self.assertTrue(all(math.hypot(x, y) <= 0.6 for x, y in r.cells))
        self.assertAlmostEqual(len(r.cells) * r.cw * r.ch / r.area, 1.0, delta=0.05)

    def test_long_rectangle_resolution(self):
        r = Rectenna(3.0, shape="rectangle", height=0.3)
        self.assertGreaterEqual(r.ny, 8)
        self.assertAlmostEqual(r.area, 0.9)

    def test_spec_validation(self):
        base = dict(power_w=200, freq_hz=5.79e9, distances_m=[10], antenna="offset")
        for bad in (dict(power_w=float("nan")), dict(rectenna_shape="rectangle"), dict(distances_m=[]), dict(freq_hz=1e3)):
            with self.assertRaises(ValueError):
                Spec(**{**base, **bad}).validate()


class ReEvaluate(unittest.TestCase):
    def test_offset_circle_rectenna(self):
        d = design(Spec(power_w=200, freq_hz=5.79e9, distances_m=[12], antenna="offset", dish_diameter_m=0.8), verbose=False)
        e = evaluate_existing(d, dict(rectenna_shape="circle", rectenna_side_m=1.1, distances_m=[8, 16]))
        self.assertEqual([r["range_m"] for r in e["operating"]], [8.0, 16.0])
        self.assertEqual(e["rectenna"]["shape"], "circle")
        r = e["operating"][0]
        self.assertIn("map", r)
        self.assertAlmostEqual(r["nf_z_mm"], e["geometry"]["aperture_plane_z"]["mm"] + 8000, places=1)
        self.assertGreater(r["nf_y_mm"], 0)               # squint walk is reported in the set-up
        self.assertFalse(any("differs from the saved file" in w for w in e["warnings"]))


class StudyFolder(unittest.TestCase):
    def test_sanitise(self):
        from beamdesign.gui.server import _study_folder as f
        self.assertEqual(f("Phase 2: 160 m!"), "Phase_2_160_m")
        for bad in ("..", "../..", "/", "  ", "gui_runs", ".hidden/.."):
            self.assertNotIn("/", f(bad))
            self.assertFalse(f(bad).startswith("."))
        self.assertEqual(f("../../etc"), "etc")
        self.assertEqual(f("a/b" + chr(92) + "c"), "abc")
        self.assertEqual(f("CON"), "study_CON")             # Windows reserved device name
        self.assertEqual(f("gui_runs"), "")
        self.assertEqual(len(f("x" * 200)), 80)


class Api(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from beamdesign.gui.server import Library, Jobs, make_handler, _Server
        cls.root = tempfile.mkdtemp()
        d = design(Spec(power_w=150, freq_hz=5.79e9, distances_m=[10], antenna="offset", dish_diameter_m=0.8), verbose=False)
        write(d, os.path.join(cls.root, "designs", "v2_test", "offset"))           # a study whose name starts with "v2"
        write(d, os.path.join(cls.root, "designs", "v2_post_audit", "offset"))     # the frozen catalogue folder
        os.makedirs(os.path.join(cls.root, "designs", "broken"))
        with open(os.path.join(cls.root, "designs", "broken", "design.json"), "w") as fh:
            fh.write("[1, 2]")
        lib = Library(cls.root)
        cls.httpd = _Server(("127.0.0.1", 0), make_handler(lib, Jobs(lib)))
        cls.port = cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        shutil.rmtree(cls.root, ignore_errors=True)

    def req(self, path, body=None, host=None):
        url = "http://127.0.0.1:%d%s" % (self.port, path)
        data = None if body is None else (body if isinstance(body, bytes) else json.dumps(body).encode())
        r = urllib.request.Request(url, data=data, method="POST" if data is not None else "GET")
        if host:
            r.add_header("Host", host)
        try:
            with urllib.request.urlopen(r, timeout=30) as resp:
                return resp.status, resp.read()
        except urllib.error.HTTPError as e:
            return e.code, e.read()

    def test_library_and_design(self):
        code, body = self.req("/api/designs")
        self.assertEqual(code, 200)
        lib = json.loads(body)
        self.assertEqual([x["id"] for x in lib], ["designs/v2_test/offset", "designs/v2_post_audit/offset"])   # broken file skipped; studies first
        by = {x["id"]: x for x in lib}
        self.assertEqual((by["designs/v2_test/offset"]["group"], by["designs/v2_test/offset"]["group_kind"]), ("v2_test", "study"))
        self.assertEqual((by["designs/v2_post_audit/offset"]["group"], by["designs/v2_post_audit/offset"]["group_kind"]), ("v2 (post-audit)", "catalogue"))
        x = by["designs/v2_test/offset"]
        self.assertEqual((x["n_cases"], x["case_span"]), (1, "10 m"))
        for k in ("worst_inband", "meets_target", "tau_floor_w", "fb_db", "elapsed_s", "n_dishes", "n_hs", "spec_sig", "kind"):
            self.assertIn(k, x)
        self.assertIsNone(x["meets_target"])                         # best-coverage goal: no target to miss
        code, body = self.req("/api/design?id=designs/v2_test/offset")
        self.assertEqual(code, 200)
        self.assertIn("operating", json.loads(body))
        self.assertEqual(self.req("/")[0], 200)

    def test_study_json(self):
        folder = os.path.join(self.root, "designs", "v2_test")
        with open(os.path.join(folder, "study.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(title="Test study", phase=2, status="superseded", superseded_by="v9_new"), fh)
        time.sleep(2.1)                                  # the listing is cached for 2 s
        x = {r["id"]: r for r in json.loads(self.req("/api/designs")[1])}["designs/v2_test/offset"]
        self.assertEqual((x["study_title"], x["phase"], x["study_status"], x["superseded_by"]), ("Test study", 2, "superseded", "v9_new"))
        st = {r["name"]: r for r in json.loads(self.req("/api/studies")[1])}
        self.assertEqual((st["v2_test"]["title"], st["v2_test"]["n"]), ("Test study", 1))
        code, body = self.req("/api/study", {"study": "v2_test", "title": "Renamed", "status": "current", "phase": 3})
        self.assertEqual(code, 200, body)
        self.assertEqual(json.loads(body), dict(title="Renamed", phase=3, status="current", superseded_by="v9_new"))
        with open(os.path.join(folder, "study.json"), encoding="utf-8") as fh:
            self.assertEqual(json.load(fh)["title"], "Renamed")
        for bad in ({"study": "../v2_test", "title": "x"}, {"study": "v2_post_audit", "title": "x"}, {"study": "nope", "title": "x"},
                    {"study": "v2_test", "status": "old"}, {"study": "v2_test", "phase": "two"}):
            self.assertEqual(self.req("/api/study", bad)[0], 400, bad)
        with open(os.path.join(folder, "study.json"), "w", encoding="utf-8") as fh:   # a broken file is ignored
            fh.write("{not json")
        lib = Library(self.root)
        self.assertEqual(lib.study_meta("v2_test")["status"], "current")
        os.remove(os.path.join(folder, "study.json"))

    def test_granet_calculator(self):
        code, body = self.req("/api/meta")
        self.assertEqual(json.loads(body)["granet"]["options"]["9"], ["Dm", "theta0", "theta_e", "Dsx", "beta"])
        # Granet Table 5, example 2 through option 9
        code, body = self.req("/api/granet", {"type": "gregorian", "option": 9,
                                              "params": {"Dm": 100, "theta0": -39.0356, "theta_e": 11.9131, "Dsx": 15, "beta": 5.4}})
        self.assertEqual(code, 200)
        r = json.loads(body)
        g = {row[0]: row[1] for row in r["rows"]}
        self.assertAlmostEqual(g["F"], 82.8, delta=0.01)
        self.assertAlmostEqual(g["Lm"], 109.249, delta=0.01)
        self.assertEqual([p[0] for p in r["points"]][:2], ["F0", "P0"])
        self.assertEqual(self.req("/api/granet", {"type": "gregorian", "option": 1, "params": {"Dm": 100}})[0], 400)
        self.assertEqual(self.req("/api/granet", {"type": "parabola", "option": 1, "params": {}})[0], 400)
        code, body = self.req("/api/granet", {"type": "gregorian", "option": 1,
                                              "params": {"Dm": 100, "F": 82.8, "h": 58.7, "Dsx": -15, "beta": 5.4}})
        self.assertEqual(code, 400)
        self.assertIn("non-physical", json.loads(body)["error"])

    def test_meta_and_lite(self):
        code, body = self.req("/api/meta")
        meta = json.loads(body)
        self.assertEqual(meta["limits"]["lists"]["distances_m"], 60)
        self.assertIn("average", meta["grounds"])
        self.assertIn("offset_fanbeam", meta["antennas"])
        self.assertEqual(len(meta["rectenna_presets"]["phase3_wing"]["panels"]), 12)
        code, body = self.req("/api/design?lite=1&id=designs/v2_test/offset")
        d = json.loads(body)
        self.assertEqual(code, 200)
        self.assertNotIn("map", d["operating"][0])
        self.assertNotIn("schematic", d)
        self.assertIn("inband_pct", d["operating"][0])

    def test_static_content_types(self):
        """Windows registries often map .js to text/plain; the server must not rely on mimetypes."""
        import mimetypes
        orig = mimetypes.guess_type
        mimetypes.guess_type = lambda *a, **k: ("text/plain", None)
        try:
            for name, want in (("app.js", "text/javascript"), ("style.css", "text/css"), ("index.html", "text/html")):
                url = "http://127.0.0.1:%d/static/%s" % (self.port, name)
                with urllib.request.urlopen(url, timeout=10) as r:
                    self.assertTrue(r.headers["Content-Type"].startswith(want), (name, r.headers["Content-Type"]))
        finally:
            mimetypes.guess_type = orig

    def test_plot_export_is_scoped_to_one_design_plot(self):
        import importlib.util
        did = "designs/v2_test/offset"
        plot = {"kind": "line", "title": "Test density", "xlabel": "Range (m)", "ylabel": "Density (W/m²)",
                "series": [{"name": "Density", "pts": [[1, 2], [2, 4]]}]}
        code, body = self.req("/api/plot", {"id": did, "plot": plot})
        if importlib.util.find_spec("matplotlib") is None or importlib.util.find_spec("mplhep") is None:
            self.assertEqual(code, 501)
            return
        self.assertEqual(code, 200, body)
        result = json.loads(body)
        self.assertTrue(result["name"].endswith(".png"))
        path = os.path.join(self.root, "designs", "v2_test", "offset", "plots", result["name"])
        self.assertTrue(os.path.isfile(path))
        code, image = self.req("/api/plotfile?id=%s&name=%s" % (did, result["name"]))
        self.assertEqual(code, 200)
        self.assertTrue(image.startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertEqual(self.req("/api/plotfile?id=%s&name=../design.json" % did)[0], 404)
        self.assertEqual(self.req("/api/plot", {"id": did, "plot": {"kind": "unknown"}})[0], 400)

    def test_security(self):
        self.assertEqual(self.req("/api/meta", host="evil.example:%d" % self.port)[0], 403)
        self.assertEqual(self.req("/api/file?id=designs/v2_test/offset&name=../../x")[0], 404)
        self.assertEqual(self.req("/api/design?id=../etc")[0], 404)
        self.assertEqual(self.req("/static/../server.py")[0], 404)
        self.assertEqual(self.req("/api/run", b'{"spec": {"power_w": NaN}}')[0], 400)
        self.assertEqual(self.req("/api/run", b"[1, 2]")[0], 400)
        self.assertEqual(self.req("/api/delete", {"id": "designs/v2_test/offset"})[0], 403)
        self.assertEqual(self.req("/api/rename", {"id": "designs/v2_test/offset", "label": "x"})[0], 403)
        spec = dict(power_w=120, freq_hz=5.79e9, distances_m=[9], antenna="offset", dish_diameter_m=0.8)
        self.assertEqual(self.req("/api/run", {"spec": spec, "study": "../.."})[0], 400)       # nothing usable in the name
        self.assertEqual(self.req("/api/run", {"spec": spec, "study": "v2_post_audit"})[0], 400)  # frozen catalogue folder

    def test_run_job(self):
        spec = dict(power_w=120, freq_hz=5.79e9, distances_m=[9], antenna="offset", dish_diameter_m=0.8,
                    rectenna_shape="rectangle", rectenna_side_m=1.2, rectenna_height_m=0.6)
        code, body = self.req("/api/run", {"spec": spec, "label": "api test", "study": "API test: study/../1"})
        self.assertEqual(code, 200)
        jid = json.loads(body)["job"]["id"]
        for _ in range(240):
            job = json.loads(self.req("/api/job?id=" + jid)[1])
            if job["status"] not in ("running", "queued"):
                break
            time.sleep(0.5)
        self.assertEqual(job["status"], "done", job.get("error"))
        self.assertEqual(job["result_id"], "designs/API_test_study..1/offset")       # one folder under designs/
        lib = {x["id"]: x for x in json.loads(self.req("/api/designs")[1])}
        self.assertEqual(lib[job["result_id"]]["group"], "API_test_study..1")
        self.assertTrue(lib[job["result_id"]]["deletable"])
        code, body = self.req("/api/design?id=" + job["result_id"])
        d = json.loads(body)
        self.assertEqual(d["rectenna"]["shape"], "rectangle")
        self.assertEqual(self.req("/api/zip?id=" + job["result_id"])[0], 200)
        self.assertEqual(self.req("/api/delete", {"id": job["result_id"]})[0], 200)   # also stops its automatic PyPO check
        self.assertFalse(os.path.exists(os.path.join(self.root, job["result_id"])))

    def test_slant_envelope_limits(self):
        """The form mirrors the envelope list limits (T3a: ranges 20, angles 15, headings 8); MAX_CASES = 60 bounds only
        altitudes x ground offsets, so a 20 x 7 = 140-case envelope is accepted and a 2 x 31 = 62-pair grid is not."""
        lim = json.loads(self.req("/api/meta")[1])["limits"]
        self.assertEqual({k: lim["lists"][k] for k in ("slant_ranges_m", "slant_angles_deg", "rectenna_headings_deg")},
                         dict(slant_ranges_m=20, slant_angles_deg=15, rectenna_headings_deg=8))
        self.assertEqual(lim["max_cases"], 60)
        self.assertEqual(lim["settings_searches"], ["coarse", "refine", "dense", "global"])
        base = dict(power_w=120, freq_hz=5.8e9, antenna="offset", dish_diameter_m=0.8, geometry="slant", distances_m=[])
        env = dict(base, slant_ranges_m=[15e3 + 450 * k for k in range(20)], slant_angles_deg=[0, 5, 10, 15, 20, 25, 30],
                   settings_search="refine")
        code, body = self.req("/api/run", {"spec": env, "label": ""})
        self.assertEqual(code, 200, body)
        job = json.loads(body)["job"]
        self.req("/api/cancel", {"job": job["id"]})          # only the validation and the default label are under test
        self.assertIn("20 ranges × 7 angles", job["label"])
        grid = dict(base, altitudes_m=[18e3, 20e3], ground_offsets_m=[500.0 * k for k in range(31)])
        self.assertIn("at most 60", json.loads(self.req("/api/run", {"spec": grid})[1])["error"])
        bad = (dict(env, altitudes_m=[18e3], ground_offsets_m=[0.0]),            # envelope and altitudes x offsets together
               dict(env, slant_ranges_m=[15e3 + 100 * k for k in range(21)]),    # 21 > 20 ranges
               dict(env, slant_angles_deg=[0, 90]),                              # grazing
               dict(env, rectenna_headings_deg=list(range(9))),                  # 9 > 8 headings
               dict(env, settings_search="exhaustive"))
        for b in bad:
            self.assertEqual(self.req("/api/run", {"spec": b})[0], 400, b)

    def test_pypo(self):
        from beamdesign.pypo_link import available
        if not available()[0]:
            self.skipTest("PyPO not available")
        did = "designs/v2_test/offset"
        st = json.loads(self.req("/api/pypo?id=" + did)[1])
        self.assertTrue(st["available"] and st["supported"])
        self.assertGreater(st["estimate"]["total_s"], 0)
        g = json.loads(self.req("/api/pypo/geometry?id=" + did)[1])
        self.assertEqual([e["name"] for e in g["elements"]], ["horn", "main"])
        self.assertTrue(g["rays"])
        self.assertEqual(self.req("/api/pypo", {"id": "designs/nope"})[0], 404)
        code, body = self.req("/api/pypo", {"id": did})
        self.assertEqual(code, 200, body)
        jid = json.loads(body)["job"]["id"]
        for _ in range(240):
            job = json.loads(self.req("/api/job?id=" + jid)[1])
            if job["status"] not in ("running", "queued"):
                break
            time.sleep(0.5)
        self.assertEqual(job["status"], "done", job.get("error"))
        self.assertEqual(job["result_id"], did)                                       # the design itself, not a new folder
        c = json.loads(self.req("/api/pypo?id=" + did)[1])["results"]["cases"][0]
        self.assertEqual(c["row"], 0)
        self.assertLess(c["rms_pct"]["pypo_vs_package"], 3.0)                         # two PO codes, same horn mouth currents
        self.assertEqual(len(c["map"]["pypo"]), len(c["map"]["x_m"]))


    def test_margins(self):
        """Margins job (beamdesign/margins.py): input checks, written into the design folder, read back."""
        did = "designs/v2_test/offset"
        st = json.loads(self.req("/api/margins?id=" + did)[1])
        self.assertIsNone(st["results"])
        self.assertEqual(st["settings_modes"], ["saved", "robust"])
        self.assertEqual(self.req("/api/margins", {"id": "designs/nope"})[0], 404)
        for bad in (dict(delta_db=-1), dict(mdeg=[0]), dict(sub_mm=["x"]), dict(settings="best"), dict(mdeg=[1] * 7)):
            self.assertEqual(self.req("/api/margins", dict({"id": did}, **bad))[0], 400, bad)
        code, body = self.req("/api/margins", {"id": did, "delta_db": 0.25, "mdeg": [5], "sub_mm": [1]})
        self.assertEqual(code, 200, body)
        jid = json.loads(body)["job"]["id"]
        for _ in range(240):
            job = json.loads(self.req("/api/job?id=" + jid)[1])
            if job["status"] not in ("running", "queued"):
                break
            time.sleep(0.5)
        self.assertEqual(job["status"], "done", job.get("error"))
        self.assertEqual(job["result_id"], did)                                       # the design itself, not a new folder
        res = json.loads(self.req("/api/margins?id=" + did)[1])["results"]
        self.assertEqual((res["mdeg"], res["sub_mm"], res["axes"]), ([5.0], [], []))  # the single offset dish has no focus axes
        self.assertEqual(len(res["cases"]), 1)
        self.assertIn("5", res["cases"][0]["pointing_kW"])


class EnvelopeLibrary(unittest.TestCase):
    def test_case_span_and_label(self):
        from beamdesign.gui.server import _span, _cases_label
        s = dict(geometry="slant", slant_ranges_m=[24e3, 15e3, 20e3], slant_angles_deg=[30, 0], rectenna_headings_deg=[0, 90])
        self.assertEqual(_span(s, []), "15–24 km × 0–30° × 2 headings")
        self.assertEqual(_span(dict(s, rectenna_headings_deg=None), []), "15–24 km × 0–30°")
        self.assertEqual(_span(dict(geometry="slant", altitudes_m=[18288.0], ground_offsets_m=[0, 1e4]), []), "60 kft × 0–10 km")
        sp = Spec(power_w=1e3, freq_hz=5.8e9, antenna="offset", geometry="slant", distances_m=[],
                  slant_ranges_m=[15e3, 24e3], slant_angles_deg=[0], rectenna_headings_deg=[0, 45, 90])
        sp.validate()
        self.assertEqual(_cases_label(sp), "2 ranges × 1 angle × 3 headings")

    def test_old_and_new_design_json_load(self):
        """An older design.json (no choice, no settings_search) and one with the additive settings_search block both list."""
        root = tempfile.mkdtemp()
        try:
            d = design(Spec(power_w=150, freq_hz=5.79e9, distances_m=[10], antenna="offset", dish_diameter_m=0.8), verbose=False)
            for name in ("old", "new"):
                folder = os.path.join(root, "designs", "s", name)
                write(d, folder)
                with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
                    dd = json.load(fh)
                if name == "old":
                    dd.pop("choice", None); dd.pop("settings_search", None)
                else:
                    dd["settings_search"] = dict(mode="refine", objective="rank", method="pattern search", applies_to="finalists")
                with open(os.path.join(folder, "design.json"), "w", encoding="utf-8") as fh:
                    json.dump(dd, fh)
            rows = {r["id"]: r for r in Library(root).list()}
            self.assertEqual(sorted(rows), ["designs/s/new", "designs/s/old"])
            self.assertEqual({r["case_span"] for r in rows.values()}, {"10 m"})
        finally:
            shutil.rmtree(root, ignore_errors=True)


class PypoSupport(unittest.TestCase):
    def test_reasons(self):
        from beamdesign.pypo_link import support
        base = dict(power_w=200, freq_hz=5.79e9, distances_m=[10])
        for ant in ("offset_gregorian", "offset_cassegrain", "offset"):
            self.assertEqual(support(Spec(antenna=ant, **base))[0], True)
        for ant in ("cassegrain", "ring_focus", "cassegrain_shaped", "offset_fanbeam"):
            ok, why = support(Spec(antenna=ant, **base))
            self.assertFalse(ok)
            self.assertTrue(why)


# ----------------------------------------------------------------------------- static JS checks (no node.js needed)
FUNCS = ("FunctionExpression", "ArrowFunctionExpression", "FunctionDeclaration")



def _js_children(node):
    for k, v in node.__dict__.items():
        if k in ("range", "loc", "type"):
            continue
        if isinstance(v, list):
            for x in v:
                if hasattr(x, "type"):
                    yield x
        elif hasattr(v, "type"):
            yield v


def _js_block_decls(stmts):
    names = set()
    for st in stmts:
        if st.type == "VariableDeclaration" and st.kind in ("const", "let"):
            names |= {d.id.name for d in st.declarations if d.id.type == "Identifier"}
    return names


def _js_eager_ids(node, out, calls=None, shadow=frozenset()):
    """identifier names read while this node is evaluated (nested function bodies are not entered; names declared
    in a nested block shadow the outer ones). calls collects identifiers that are called."""
    if node is None:
        return out
    if node.type in FUNCS:
        return out
    if node.type == "BlockStatement":
        shadow = shadow | _js_block_decls(node.body)
    if node.type == "Identifier":
        if node.name not in shadow:
            out.append(node.name)
        return out
    if node.type == "CallExpression" and node.callee.type == "Identifier" and calls is not None and node.callee.name not in shadow:
        calls.append(node.callee.name)
    if node.type == "MemberExpression" and not node.computed:
        _js_eager_ids(node.object, out, calls, shadow)
        return out
    if node.type == "Property" and not node.computed and not node.shorthand:
        _js_eager_ids(node.value, out, calls, shadow)
        return out
    for c in _js_children(node):
        _js_eager_ids(c, out, calls, shadow)
    return out


def _js_check_block(stmts, problems, fname):
    decl = {}                          # name -> (index, kind, node)
    funcs = {}                         # name -> function node defined in this block
    for i, st in enumerate(stmts):
        if st.type == "VariableDeclaration" and st.kind in ("const", "let"):
            for d in st.declarations:
                if d.id.type == "Identifier":
                    decl[d.id.name] = i
                    if d.init is not None and d.init.type in FUNCS:
                        funcs[d.id.name] = d.init
        elif st.type == "FunctionDeclaration" and st.id:
            funcs[st.id.name] = st
    for i, st in enumerate(stmts):
        if st.type == "FunctionDeclaration":
            continue
        calls = []
        refs = _js_eager_ids(st, [], calls)
        # one level of calls: a function of this block called eagerly reads its own free names now
        for name in calls:
            f = funcs.get(name)
            if f is not None and f.body is not None:
                refs += _js_eager_ids(f.body, [], None, frozenset(p.name for p in f.params if p.type == "Identifier"))
        for name in refs:
            j = decl.get(name)
            if j is not None and j > i:
                problems.append("%s: '%s' used in statement %d before its declaration (statement %d)" % (fname, name, i, j))


def _js_walk(node, problems, fname="<top>"):
    if node is None:
        return
    if node.type in FUNCS:
        nm = getattr(node, "id", None)
        fname = nm.name if nm else fname
        if node.body is not None and node.body.type == "BlockStatement":
            _js_check_block(node.body.body, problems, fname)
    for c in _js_children(node):
        _js_walk(c, problems, fname)


def _js_tdz_problems(src):
    t = src.replace("?.", ".").replace("??", "||")
    import esprima
    tree = esprima.parseModule(t)
    probs = []
    _js_walk(tree, probs)
    return sorted(set(probs))



class StaticJs(unittest.TestCase):
    STATIC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "beamdesign", "gui", "static")
    SPECFORM = os.path.join(STATIC, "specform.js")

    def test_spec_form_declares_before_use(self):
        """Regression (round 6): openSpecForm called mkUnitSegD() before `const mkUnitSegD`, a TDZ ReferenceError."""
        src = open(self.SPECFORM, encoding="utf-8").read()
        body = src[src.index("function openSpecForm("):]
        self.assertLess(body.index("const mkUnitSegD"), body.index("mkUnitSegD()"))

    def test_no_temporal_dead_zone(self):
        """In every ES module, each const / let read eagerly (not inside a later-called function) is declared first."""
        try:
            import esprima  # noqa: F401
        except ImportError:
            self.skipTest("esprima not installed")
        for root, _dirs, files in os.walk(self.STATIC):
            for f in files:
                if f.endswith(".js"):
                    path = os.path.join(root, f)
                    src = open(path, encoding="utf-8").read()
                    if "import " not in src and "export " not in src:
                        continue          # classic scripts (charts.js, md.js, equations.js) are not modules
                    with self.subTest(file=os.path.relpath(path, self.STATIC)):
                        self.assertEqual(_js_tdz_problems(src), [])


if __name__ == "__main__":
    unittest.main()
