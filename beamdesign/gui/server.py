"""Local web GUI for beamdesign (standard library only).

    python -m beamdesign.gui [--root PATH] [--port 8765] [--no-browser]

Serves a single-page app from ./static and a small JSON API:

    GET  /api/meta                       antennas, defaults, version
    GET  /api/designs                    design library (every design.json under the root)
    GET  /api/design?id=<id>             one design.json
    GET  /api/file?id=<id>&name=<file>   a file from a design folder (download)
    GET  /api/plotfile?id=<id>&name=<f>  a generated PNG plot from the design's plots folder
    GET  /api/cad?id=<id>                STEP files already in the design's CAD folder, and whether export is available
    GET  /api/cadfile?id=<id>&name=<f>   one STEP file from the design's CAD folder (download)
    POST /api/cad        {id, mode}      write STEP files (mode: positioned | surface | both) to <design>/CAD/ on request
    POST /api/plot       {id, plot}      render one submitted chart as a Matplotlib PNG in <design>/plots/
    GET  /api/docs                       reference documents (build sheets, catalogues, audit)
    GET  /api/doc?path=<path>            one reference document (markdown text)
    POST /api/run        {spec, label, note, study}          start a full design (sizing search)  -> {job}
    POST /api/evaluate   {id, overrides, label, note, study} re-evaluate a saved design           -> {job}
    GET  /api/job?id=<job>               job status, log and result id
    POST /api/cancel     {job}           stop a running job
    POST /api/delete     {id}            delete a design made in the GUI
    POST /api/rename     {id, label, note}  rename a design made in the GUI
    GET  /api/studies                    study folders with their study.json metadata
    POST /api/study      {study, title, status, phase}   write designs/<study>/study.json
    GET  /api/view3d?id=<id>             3-D scene: reflectors, horn, GO rays, operating cases (beamdesign/view3d.py)
    GET  /api/view3d/beam?id=<id>&case=<i>  beam model of one operating case: outlines and slices to the rectenna
    GET  /api/sankey?id=<id>&case=<i>    power flow of one operating case, source to rectenna (beamdesign/sankey.py)
    POST /api/sankey     {id, case}      write that power flow as a PNG in <design>/plots/ (download: /api/plotfile)
    GET  /api/pypo?id=<id>               PyPO link: availability, support, run-time estimate, results, latest job
    GET  /api/pypo/geometry?id=<id>      PyPO's surface grids of the design and a GO ray fan (3-D view)
    POST /api/pypo       {id, allow_long}  run every operating case through PyPO (background job)
    GET  /api/margins?id=<id>            margins of a design (margins.json), the latest margins job, input limits
    POST /api/margins    {id, delta_db, mdeg, sub_mm, n_dir, settings}  robust power, pointing and sub-position
                                         margins of every operating case (background job; beamdesign/margins.py)

PyPO (optional; beamdesign/pypo_link.py): a finished design job queues a PyPO check of its cases when PyPO is
available, the antenna is supported and the estimated run time is under AUTO_PYPO_S; longer runs need allow_long.
Results go to <design>/pypo/ (results.json, geometry.json).

Designs created in the GUI are written to <root>/designs/gui_runs/<stamp>_<antenna>/, or, when the request
names a study, to <root>/designs/<study>/<antenna>[_eval][_n]/ (the study name is sanitised to a single folder
name: letters, digits, '.', '_' and '-'), with the same files the command-line tool writes. Designs made in the
GUI carry a gui_meta.json; only those can be renamed or deleted. The server binds to 127.0.0.1.
"""
import fnmatch, gzip, json, math, os, re, sys, tempfile, time, signal, threading, uuid, shutil, mimetypes, traceback, webbrowser, zipfile
import multiprocessing as mp
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlparse, parse_qs, quote

from reflector_design.beamdesign import cad, granet, margins, nearfield, plot_export, pypo_link, sankey

PKG_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # folder holding the beamdesign package
if PKG_DIR not in sys.path:                  # appended, not prepended: a stray file next to the package must not shadow the stdlib
    sys.path.append(PKG_DIR)

import reflector_design.beamdesign as beamdesign
from reflector_design.beamdesign import view3d
from reflector_design.beamdesign import rectenna_panels as rp
from reflector_design.beamdesign import spec as spec_mod
from reflector_design.beamdesign.spec import Spec, ANTENNAS

STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")
SKIP_DIRS = {".git", "__pycache__", "node_modules", ".venv", "venv"}
TOP_SKIP = {"examples"}          # <root>/examples duplicates designs/v2_post_audit

# Fixed content types. Python's mimetypes reads the Windows registry, which often maps .js to
# text/plain; with "nosniff" the browser then refuses to run the app's scripts.
MIME = {".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".json": "application/json",
        ".md": "text/markdown", ".csv": "text/csv", ".svg": "image/svg+xml", ".png": "image/png",
        ".txt": "text/plain", ".zip": "application/zip", ".stl": "model/stl", ".step": "model/step",
        ".woff2": "font/woff2"}


def content_type(name):
    ext = os.path.splitext(name)[1].lower()
    return MIME.get(ext) or mimetypes.guess_type(name)[0] or "application/octet-stream"


ANTENNA_INFO = {
    "cassegrain": dict(tagline="Hyperboloid sub, horn raised to its focus", label="Classical Cassegrain", short="Cassegrain (raised horn)",
                       blurb="Paraboloid + hyperboloid, horn raised so its phase centre sits at the second focus. "
                             "Milligan Sec. 8-13.", ref="sec8-13"),
    "cassegrain_vertex": dict(tagline="Horn mouth flush with the dish vertex", label="Cassegrain, horn at vertex", short="Cassegrain (vertex feed)",
                              blurb="Horn mouth flush with the main-dish vertex (Antenna Toolkit layout); 2c = f + pc. "
                                    "Milligan Sec. 8-13.", ref="sec8-13"),
    "cassegrain_shaped": dict(tagline="Both reflectors shaped for a chosen aperture distribution", label="Shaped Cassegrain",
                              short="Cassegrain (shaped)",
                              blurb="Dual-shaped Cassegrain: sub and main reflector synthesised (GO, equal path + power "
                                    "mapping) for a prescribed aperture distribution. Milligan Sec. 8-20.4.", ref="sec8-20"),
    "gregorian": dict(tagline="Ellipsoid sub beyond the focus, horn at its far focus", label="Classical Gregorian",
                      short="Gregorian (regular)",
                      blurb="Paraboloid + ellipsoid on axis; the sub images the feed through the real main focus "
                            "(inverted illumination). Milligan Sec. 8-13.", ref="sec8-13"),
    "ring_focus": dict(tagline="Ellipse sub, unlit centre instead of blockage", label="Ring focus (displaced axis)", short="Ring focus",
                       blurb="Axially displaced ellipse dual reflector; no on-axis blockage of the main beam. "
                             "Milligan Sec. 8-16.", ref="sec8-16"),
    "offset": dict(tagline="No blockage; CP squint to aim out", label="Offset paraboloid", short="Offset single",
                   blurb="Single offset-fed reflector, no blockage; CP squint (Eq. 8-48). Milligan Sec. 8-11.",
                   ref="sec8-11"),
    "offset_gregorian": dict(tagline="No blockage, no CP squint", label="Offset Gregorian", short="Offset Gregorian",
                             blurb="Offset paraboloid + tilted ellipsoid, Mizugutch condition (no CP squint); geometry "
                                   "from Granet's closed form (2002). Milligan Sec. 8-17.", ref="sec8-17"),
    "offset_cassegrain": dict(tagline="No blockage, no CP squint, shorter than the Gregorian", label="Offset Cassegrain",
                              short="Offset Cassegrain",
                              blurb="Offset paraboloid + tilted convex hyperboloid, Mizugutch condition (no CP squint); "
                                    "classical offset Cassegrain from Granet's closed form (2002). Milligan Sec. 8-17.",
                              ref="sec8-17"),
    "offset_fanbeam": dict(tagline="Elongated aperture for long, thin rectennas", label="Offset fan-beam (elongated)",
                           short="Offset fan-beam",
                           blurb="Elliptical-rim offset reflector, long across the rectenna strip and short along it, with an "
                                 "optional doubly curved correction and an elliptical-beam CP feed. Milligan Sec. 8-20.3.",
                           ref="sec8-20"),
}


def _granet_meta():
    """Granet (2002) calculator: the twelve options' prescribed parameters and every parameter's meaning."""
    return dict(options={str(k): list(v) for k, v in granet.OPTIONS.items()}, descriptions=granet.DESCRIPTIONS,
                parameters=list(granet.PARAMETERS))


# frozen catalogue folders under designs/ (their own library groups; a study may not reuse these names)
CATALOGUE = {"v1_pre_audit": "v1 (pre-audit, saved)", "v2_post_audit": "v2 (post-audit)", "v3_exact_focus": "v3 (exact Gregorian focus)"}

_WIN_RESERVED = {"CON", "PRN", "AUX", "NUL"} | {"COM%d" % i for i in range(1, 10)} | {"LPT%d" % i for i in range(1, 10)}


def _study_folder(name):
    """A study name -> one safe folder name under designs/ ('' = no study: designs/gui_runs).
    Mirrored by studyFolder() in static/util/format.js (the frozen CATALOGUE names come from /api/meta). No separators, no leading dots (so no '..'), at most 80 chars."""
    s = re.sub(r"\s+", "_", (name or "").strip())
    s = re.sub(r"[^A-Za-z0-9._-]", "", s)
    s = re.sub(r"^[._-]+", "", s)[:80].rstrip(".")
    if s.split(".")[0].upper() in _WIN_RESERVED:
        s = "study_" + s
    return "" if s == "gui_runs" else s


# ----------------------------------------------------------------------------- library groups
# beamdesign/gui/library_groups.json (tracked, so it travels with a checkout) names the top library groups and the
# archive. "scoping" groups: {name, phase, match: [globs on the design folder, relative to the root, e.g.
# "designs/oc35_*"]}. "archive": globs of old results shown under one collapsed "Archive" group. A folder that
# matches nothing keeps its normal group (study folder / My designs / catalogue). First match wins: scoping, then archive.
# <root>/designs/library_groups.json, when present, replaces the shipped file (a local override).
GROUPS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "library_groups.json")


def _load_groups(root):
    for p in (os.path.join(root, "designs", "library_groups.json"), GROUPS_FILE):
        try:
            with open(p, encoding="utf-8") as fh:
                g = json.load(fh)
            if isinstance(g, dict):
                return g
        except (OSError, ValueError):
            continue
    return {}


def _glob_hit(rel, patterns):
    """Glob match of a design folder id; 'dir/**' (or a plain 'dir') also covers everything below it."""
    for pat in patterns or []:
        pat = str(pat).rstrip("/")
        if pat.endswith("/**"):
            pat = pat[:-3]
        if fnmatch.fnmatchcase(rel, pat) or any(fnmatch.fnmatchcase("/".join(rel.split("/")[:i]), pat) for i in range(1, rel.count("/") + 1)):
            return True
    return False


def write_json_atomic(path, obj):
    """Write JSON through <path>.tmp and rename, so a crash or a concurrent reader never sees a truncated file."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


# ----------------------------------------------------------------------------- library
class Library:
    def __init__(self, root):
        self.root = os.path.abspath(root)
        self.runs = os.path.join(self.root, "designs", "gui_runs")
        self.lock = threading.RLock()            # guards the caches below (one handler thread per request)
        self._rows = {}                          # design.json path -> (mtime, library row or None if not a valid design)
        self._study_cache = {}
        self.groups = _load_groups(self.root)
        self._list_cache = None                  # (time, rows)
        self._design_cache = {}                  # (design.json path, lite) -> (mtime, JSON bytes)

    def study_meta(self, name):
        """designs/<name>/study.json: {title, phase, status ('current' | 'superseded'), superseded_by}; GUI-made
        studies have none and count as current. Invalid files are ignored."""
        path = os.path.join(self.root, "designs", name, "study.json")
        try:
            mt = os.stat(path).st_mtime
        except OSError:
            return dict(title=None, phase=None, status="current", superseded_by=None)
        with self.lock:
            return self._study_meta_locked(name, path, mt)

    def _study_meta_locked(self, name, path, mt):
        if self._study_cache.get(name, (None,))[0] != mt:
            m = {}
            try:
                with open(path, encoding="utf-8") as fh:
                    m = json.load(fh)
                if not isinstance(m, dict):
                    m = {}
            except (OSError, ValueError):
                m = {}
            ph = m.get("phase")
            self._study_cache[name] = (mt, dict(
                title=m.get("title") if isinstance(m.get("title"), str) else None,
                phase=ph if isinstance(ph, int) and not isinstance(ph, bool) else None,
                status="superseded" if m.get("status") == "superseded" else "current",
                superseded_by=m.get("superseded_by") if isinstance(m.get("superseded_by"), str) else None))
        return self._study_cache[name][1]

    def studies(self):
        """One entry per study folder that holds designs: metadata, design count, newest design time."""
        out = {}
        for r in self.list():
            if r["group_kind"] != "study":
                continue
            e = out.setdefault(r["group"], dict(name=r["group"], title=r["study_title"], phase=r["phase"], status=r["study_status"],
                                                 superseded_by=r["superseded_by"], n=0, newest=0))
            e["n"] += 1
            e["newest"] = max(e["newest"], r["created"] or 0)
        return list(out.values())

    def write_study_meta(self, name, title=None, status=None, phase=None):
        folder = os.path.join(self.root, "designs", name)
        if not name or name in CATALOGUE or name == "gui_runs" or not os.path.isdir(folder) or not self._has_designs(folder):
            raise ValueError("unknown study")
        path = os.path.join(folder, "study.json")
        cur = {}
        if os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as fh:
                    cur = json.load(fh)
            except ValueError:
                cur = {}
        if title is not None:
            cur["title"] = title.strip()[:160] or None
        if status is not None:
            if status not in ("current", "superseded"):
                raise ValueError("status must be current or superseded")
            cur["status"] = status
        if phase is not None:
            if phase != "" and not (isinstance(phase, int) and not isinstance(phase, bool) and 0 <= phase <= 99):
                raise ValueError("phase must be a whole number 0-99 or empty")
            cur["phase"] = phase if phase != "" else None
        cur = {k: v for k, v in cur.items() if v is not None}
        write_json_atomic(path, cur)
        with self.lock:
            self._study_cache.pop(name, None)
        self.invalidate()
        return self.study_meta(name)

    def _has_designs(self, folder):
        """True if the folder holds at least one valid library design (a walk of that folder only)."""
        return any(self._row(p) is not None for p in self._walk(lambda dp, fn: fn == "design.json", folder))

    def _walk(self, pattern_fn, start=None):
        for dp, dns, fns in os.walk(start or self.root):
            top = os.path.abspath(dp) == self.root
            dns[:] = sorted(d for d in dns if d not in SKIP_DIRS and not d.startswith(".")
                            and not (top and d in TOP_SKIP) and not d.endswith((".tmp", ".claim")))
            for fn in sorted(fns):
                if pattern_fn(dp, fn):
                    yield os.path.join(dp, fn)

    def _group(self, rel):
        """(library group, kind): kind is 'mine' (designs/gui_runs), 'study' (designs/<study>/...), 'catalogue'
        (the frozen designs/v1_pre_audit, v2_post_audit, v3_exact_focus folders, matched exactly), 'examples' or 'other'."""
        parts = rel.split("/")
        for g in self.groups.get("scoping") or []:
            if _glob_hit(rel, g.get("match")):
                return g["name"], "scoping"
        if _glob_hit(rel, self.groups.get("archive")):
            return "Archive", "archive"
        if parts[0] == "designs" and len(parts) > 2:
            if parts[1] == "gui_runs":
                return "My designs", "mine"
            if parts[1] in CATALOGUE:
                return CATALOGUE[parts[1]], "catalogue"
            return parts[1], "study"                # e.g. designs/phase2_1x5m_100-150m/offset -> its study folder
        if parts[0] == "examples":
            return "Examples", "examples"
        return "Other", "other"

    def _build_row(self, path, mtime):
        """Library row of one design.json (None if the file is not a usable design). Raises on malformed content."""
        folder = os.path.dirname(path)
        rel = os.path.relpath(folder, self.root).replace(os.sep, "/")
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        meta = {}
        mp_ = os.path.join(folder, "gui_meta.json")
        if os.path.exists(mp_):
            with open(mp_, encoding="utf-8") as fh:
                meta = json.load(fh)
        if not isinstance(d, dict) or not isinstance(d.get("spec"), dict) or d["spec"].get("antenna") not in ANTENNA_INFO:
            return None
        s = d["spec"]
        perf = d.get("performance", {})
        float(d["dish_diameter_m"])
        g = d.get("geometry") or {}
        ax, ay = g.get("aperture_x"), g.get("aperture_y")
        aperture = None                 # fan-beam: long × short, whatever the axes
        if isinstance(ax, dict) and isinstance(ay, dict):
            lo_, hi_ = sorted((ax["mm"] / 1000, ay["mm"] / 1000))
            aperture = "%.2f\u00a0\u00d7\u00a0%.2f" % (hi_, lo_)
        gui_made = rel.startswith("designs/gui_runs/") or bool(meta.get("kind"))
        group, gkind = self._group(rel)
        ops = d.get("operating") or []
        worst = min((r.get("inband_pct", 0) for r in ops), default=None)
        tc, br = d.get("tau_check") or {}, d.get("back_radiation") or {}
        target = s.get("coverage_target_pct", 90.0)
        bd = [(k, v) for k, v in (br.get("back_density_W_m2") or {}).items()]
        b10 = (br.get("distance_to_m") or {}).get("10 W/m2")
        meets = None                    # only meaningful for the least-power goal
        if s.get("sizing_objective") == "min_power":
            meets = perf.get("meets_target")
            if meets is None and worst is not None:
                meets = worst >= target - 0.05
        return dict(
            id=rel, group=group, group_kind=gkind, antenna=s["antenna"],
            label=meta.get("label") or ("%s · %s\u00a0m" % (ANTENNA_INFO[s["antenna"]]["short"], aperture) if aperture else
                                           "%s · D\u00a0%.2f\u00a0m" % (ANTENNA_INFO[s["antenna"]]["short"], d["dish_diameter_m"])),
            note=meta.get("note", ""), created=meta.get("created", mtime),
            dish_m=d["dish_diameter_m"], power_w=s["power_w"], freq_ghz=d["frequency_GHz"],
            distances=s["distances_m"], mean_inband=perf.get("mean_inband_pct"),
            gain=perf.get("gain_dBic"), rectenna=_rect_label(s),
            objective=s.get("sizing_objective", "coverage"), required_w=perf.get("required_source_W"),
            has_maps=bool(d.get("operating") and "map" in d["operating"][0]),
            aperture=aperture, geometry_kind=s.get("geometry", "range"),
            # summary for the Studies dashboard / Study page / run-time calibration (no full-file fetches)
            n_cases=len(ops), case_span=_span(s, ops), worst_inband=worst, meets_target=meets,
            target_pct=target, tau_floor_w=tc.get("floor_source_W", perf.get("tau_floor_source_W")),
            fb_db=br.get("front_to_back_dB"), horn_type=s.get("horn_type", "conical"),
            elapsed_s=d.get("elapsed_s"), n_dishes=max(1, len(d.get("sizing") or [])),
            n_hs=len(d.get("horn_search") or d.get("feed_search") or []), workers=s.get("workers", 1),
            kind=meta.get("kind") or ("evaluate" if rel.endswith("_eval") or "_eval_" in rel.rsplit("/", 1)[-1] else "run"),
            spec_sig=_spec_sig(s), multipath=bool(s.get("multipath")),
            back_first=list(bd[0]) if bd else None,
            back_10=dict(m=b10, inside=bool((br.get("inside_near_zone") or {}).get("10 W/m2")),
                         near_zone_m=br.get("near_zone_m")) if br else None,
            deletable=gui_made)

    def _row(self, path):
        """Cached library row of a design.json path (parsed again only when the file changes), or None."""
        with self.lock:
            try:
                mt = os.stat(path).st_mtime
            except OSError:
                self._rows.pop(path, None)
                return None
            hit = self._rows.get(path)
            if hit is None or hit[0] != mt:
                try:
                    row = self._build_row(path, mt)
                except Exception:                   # one bad file must not break the library
                    row = None
                hit = self._rows[path] = (mt, row)
            row = hit[1]
            if row is not None:
                if row["group_kind"] == "scoping":
                    g = next((x for x in self.groups.get("scoping") or [] if x.get("name") == row["group"]), {})
                    row.update(study_title=row["group"], phase=g.get("phase"), study_status="current", superseded_by=None, scoping=True)
                elif row["group_kind"] == "study":     # study.json can change without the design changing
                    sm = self.study_meta(row["group"])
                    row.update(study_title=sm["title"], phase=sm["phase"], study_status=sm["status"], superseded_by=sm["superseded_by"])
                else:
                    row.update(study_title=None, phase=None, study_status=None, superseded_by=None)
            return row

    def list(self, max_age=2.0):
        """All library rows in display order (cached for max_age seconds).
        Order: current studies (by phase, newest first), your runs (newest first), superseded studies, the frozen
        catalogue, examples, other."""
        with self.lock:
            now = time.time()
            if self._list_cache and now - self._list_cache[0] < max_age:
                return self._list_cache[1]
            out = [r for r in (self._row(p) for p in self._walk(lambda dp, fn: fn == "design.json")) if r is not None]
            newest = {}
            order = {g["name"]: i for i, g in enumerate(self.groups.get("scoping") or [])}
            for r in out:
                newest[r["group"]] = max(newest.get(r["group"], 0), r["created"] or 0)

            def gkey(r):
                k = r["group_kind"]
                if k == "scoping":
                    return (-1, order.get(r["group"], 99), 0, r["group"])
                if k == "archive":
                    return (3, 99, 0, "")
                if k == "study":
                    sup = r["study_status"] == "superseded"
                    return (2 if sup else 0, r["phase"] if r["phase"] is not None else 99, -newest[r["group"]], r["group"].lower())
                if k == "mine":
                    return (1, 0, 0, "")
                if k == "catalogue":
                    return (3, -int(r["group"][1]) if r["group"][1:2].isdigit() else 0, 0, r["group"])
                return ({"examples": 4, "other": 5}.get(k, 6), 0, 0, r["group"])
            out.sort(key=lambda r: (gkey(r), -r["created"] if r["group_kind"] == "mine" else 0, r["id"]))
            live = {os.path.join(self.root, *r["id"].split("/"), "design.json") for r in out}
            for p in [p for p in self._rows if p not in live]:        # forget deleted or invalid designs
                del self._rows[p]
            self._design_cache = {k: v for k, v in self._design_cache.items() if k[0] in live}
            self._list_cache = (now, out)
            return out

    def invalidate(self):
        with self.lock:
            self._list_cache = None

    def design_path(self, design_id):
        """design.json path for a library id, or None. Validates the path itself (no library walk): the same
        folders the listing skips are refused, and the file must parse as a usable design."""
        if not isinstance(design_id, str):
            return None
        parts = design_id.split("/")
        if len(parts) < 2 or any(not p or p.startswith(".") or p in SKIP_DIRS or p.endswith((".tmp", ".claim")) or "\\" in p or ":" in p
                                 for p in parts) or parts[0] in TOP_SKIP:
            return None
        path = os.path.join(self.root, *parts, "design.json")
        return path if self._row(path) is not None else None

    def row(self, design_id):
        """Library row for an id (dict lookup, no walk), or None."""
        path = self.design_path(design_id)
        return self._row(path) if path else None

    def gui_made(self, design_id):
        """True for a library design made in the GUI (it may be renamed / deleted)."""
        r = self.row(design_id)
        return bool(r and r.get("deletable"))

    def resolve(self, design_id):
        """Folder for a library id, or None."""
        path = self.design_path(design_id)
        return os.path.dirname(path) if path else None

    def design_json(self, folder, lite=False):
        """design.json as bytes, cached per (path, mtime). lite: without the field maps, profiles and schematic
        (Compare / Study pages)."""
        path = os.path.join(folder, "design.json")
        mt = os.path.getmtime(path)
        with self.lock:
            hit = self._design_cache.get((path, lite))
            if hit and hit[0] == mt:
                return hit[1]
        with open(path, "rb") as fh:
            data = fh.read()
        if lite:
            d = json.loads(data)
            d.pop("schematic", None)
            for r in d.get("operating") or []:
                for k in ("map", "profile_rho_m", "profile_W_m2"):
                    r.pop(k, None)
            data = json.dumps(d, allow_nan=False).encode()
        with self.lock:
            if len(self._design_cache) > 32:
                self._design_cache.clear()
            self._design_cache[(path, lite)] = (mt, data)
        return data

    def docs(self):
        out = []
        for path in self._walk(lambda dp, fn: fn.endswith(".md")):
            rel = os.path.relpath(path, self.root).replace(os.sep, "/")
            if rel.startswith("designs/gui_runs/") or "/node_modules/" in rel:
                continue
            if rel.endswith("/HFSS_BUILD.md") and os.path.exists(os.path.join(os.path.dirname(path), "design.json")):
                continue                          # shown with its design instead
            title = rel
            try:
                with open(path, encoding="utf-8") as fh:
                    for line in fh:
                        if line.startswith("#"):
                            title = line.lstrip("#").strip().replace("`", "").replace("**", "").replace("*", "")
                            break
            except OSError:
                continue
            archive = rel.startswith("designs/v1_pre_audit/")
            group = ("Archive (v1, pre-audit)" if archive
                     else "Reports" if rel.startswith("report/")
                     else "HFSS build sheets (hand-built)" if rel.startswith("hfss/") or "/hfss/" in rel
                     else "Catalogues & audit" if rel.split("/")[-1] in ("CATALOGUE.md", "AUDIT.md") else "Project notes")
            out.append(dict(path=rel, title=title + (" (v1 archive)" if archive else ""), group=group,
                            default=rel == "report/FINAL_DESIGNS_V4.md"))
        order = {"Reports": 0, "Catalogues & audit": 1, "HFSS build sheets (hand-built)": 2, "Project notes": 3, "Archive (v1, pre-audit)": 4}
        out.sort(key=lambda d: (order.get(d["group"], 5), d["path"]))
        return out

    def doc_path(self, rel):
        allowed = {d["path"] for d in self.docs()}
        return os.path.join(self.root, *rel.split("/")) if rel in allowed else None


def _span(s, ops):
    """Case span for the library: '5–25 m', '160 m', '15–20 km', '55–75 kft × 0–20 km' or, for the slant
    envelope, '15–24 km × 0–30° × 3 headings'."""
    rng = lambda v, f: f(v[0]) if v[0] == v[-1] else "%s–%s" % (f(v[0]), f(v[-1]))
    if s.get("geometry") == "slant" and s.get("slant_ranges_m"):
        r, a, n = sorted(s["slant_ranges_m"]), sorted(s.get("slant_angles_deg") or [0]), len(s.get("rectenna_headings_deg") or [0])
        return "%s km × %s°%s" % (rng(r, lambda v: "%g" % round(v / 1000, 2)), rng(a, lambda v: "%g" % v),
                                  " × %d headings" % n if n > 1 else "")
    if s.get("geometry") == "slant" and s.get("altitudes_m"):
        a, o = sorted(s["altitudes_m"]), sorted(s.get("ground_offsets_m") or [0])
        kft = lambda v: "%g" % round(v / 0.3048 / 1000, 1)
        km = lambda v: "%g" % round(v / 1000, 2)
        return "%s kft × %s km" % (kft(a[0]) if a[0] == a[-1] else "%s–%s" % (kft(a[0]), kft(a[-1])),
                                   km(o[0]) if o[0] == o[-1] else "%s–%s" % (km(o[0]), km(o[-1])))
    ds = sorted(s.get("distances_m") or [r.get("range_m", 0) for r in ops])
    if not ds:
        return ""
    km = ds[-1] >= 1e4
    f = (lambda m: "%g" % round(m / 1e3, 3)) if km else (lambda m: "%g" % round(m, 2))
    return (f(ds[0]) if ds[0] == ds[-1] else "%s–%s" % (f(ds[0]), f(ds[-1]))) + (" km" if km else " m")


def _spec_sig(s):
    """Designs with the same signature answer the same question (rectenna, band, cases, goal)."""
    keys = ("freq_hz", "rectenna_shape", "rectenna_side_m", "rectenna_height_m", "s_lo", "s_hi", "geometry", "distances_m",
            "altitudes_m", "ground_offsets_m", "site_altitude_m", "sizing_objective", "coverage_target_pct",
            "rectenna_polarization", "multipath", "tx_height_m", "rectenna_centre_height_m", "ground_type",
            "rectenna_panels", "rectenna_orientation", "slant_ranges_m", "slant_angles_deg", "rectenna_headings_deg")
    return json.dumps([s.get(k) for k in keys])


def _power_label(w):
    """200 W, 50 kW, 1.5 MW (like fmtPower in app.js, 3 significant figures)."""
    for div, unit in ((1e9, "GW"), (1e6, "MW"), (1e3, "kW"), (1.0, "W")):
        if abs(w) >= div or unit == "W":
            return "%s\u00a0%s" % ("%.3g" % (w / div), unit)


def _cases_label(spec):
    """'5–25 m', '160 m', '15–20 km', '5 alt. × 1 offset' or '10 ranges × 4 angles' for a default run label."""
    if spec.envelope:
        nr, na, nh = len(spec.slant_ranges_m), len(spec.slant_angles_deg), len(spec.rectenna_headings_deg or [0])
        return "%d range%s × %d angle%s%s" % (nr, "" if nr == 1 else "s", na, "" if na == 1 else "s",
                                             " × %d headings" % nh if nh > 1 else "")
    if spec.geometry == "slant":
        na, no = len(spec.altitudes_m or []), len(spec.ground_offsets_m or [])
        return "%d alt. × %d offset%s" % (na, no, "" if no == 1 else "s")
    ds = sorted(spec.distances_m)
    km = ds[-1] >= 1e4
    num = (lambda m: "%g" % (m / 1e3)) if km else (lambda m: "%g" % m)
    unit = "\u00a0km" if km else "\u00a0m"
    return (num(ds[0]) if len(ds) == 1 else "%s–%s" % (num(ds[0]), num(ds[-1]))) + unit


def _rect_label(s):
    shape = s.get("rectenna_shape", "square")
    w = s.get("rectenna_side_m", 1.0)
    if shape == "panels":
        ps = s.get("rectenna_panels") or []
        return "%d wing panels, %.2f m²" % (len(ps), sum(p.get("area_m2", 0) for p in ps))
    if shape == "circle":
        return "Ø%.2f\u00a0m circle" % w
    if shape == "rectangle":
        return "%.2f×%.2f\u00a0m" % (w, s.get("rectenna_height_m") or w)
    return "%.2f\u00a0m square" % w


# ----------------------------------------------------------------------------- jobs
def _cancel_watch(ev):
    """Child-side cancel (Windows has no process groups): stop the worker pool, then exit."""
    ev.wait()
    for c in mp.active_children():
        try:
            c.terminate()
        except Exception:
            pass
    os._exit(3)


IN_PLACE = dict(pypo="PyPO check", margins="margins analysis")   # job kinds that write into an existing design folder
AUTO_PYPO_S = 600          # a finished design is checked through PyPO automatically when the estimate is below this


def _job_main(kind, payload, out_dir, label, q, cancel_ev=None):
    """Runs in a child process (its own process group, so Cancel also stops the worker pool).
    Results are written to <out_dir>.tmp and renamed only when complete."""
    if hasattr(os, "setsid"):
        try:
            os.setsid()
        except OSError:
            pass
    if cancel_ev is not None:
        threading.Thread(target=_cancel_watch, args=(cancel_ev,), daemon=True).start()
    tmp = out_dir + ".tmp"
    try:
        log = lambda m: q.put(("log", m))
        if kind == "pypo":                                     # out_dir is the design folder; results go to <design>/pypo/
            pypo_link.run(out_dir, log=log)
            q.put(("done", out_dir))
            return
        if kind == "margins":                                  # out_dir is the design folder; writes <design>/margins.json
            a = payload["args"]
            res = margins.analyse(out_dir, a["delta_db"], a["mdeg"], a["sub_mm"], a["n_dir"], a["settings"], log=log)
            margins.write(res, out_dir)
            log("margins written (%.0f s)" % res["elapsed_s"])
            q.put(("done", out_dir))
            return
        from reflector_design.beamdesign import Spec, design, evaluate_existing, write
        if kind == "run":
            spec = Spec(**payload["spec"])
            d = design(spec, verbose=False, log=log)
        else:
            d = evaluate_existing(payload["design"], payload.get("overrides"), log=log)
        write(d, tmp)
        write_json_atomic(os.path.join(tmp, "gui_meta.json"), dict(label=label, created=time.time(), kind=kind,
                                                                    source=payload.get("source_id"), note=payload.get("note", "")))
        os.replace(tmp, out_dir)
        q.put(("done", out_dir))
    except Exception as exc:                                  # report everything to the GUI
        shutil.rmtree(tmp, ignore_errors=True)
        q.put(("log", traceback.format_exc(limit=3)))
        q.put(("error", "%s: %s" % (type(exc).__name__, exc)))


class Jobs:
    """Background design jobs: queued, at most MAX_RUNNING at a time, each in its own process."""
    MAX_RUNNING = 2
    KEEP_FINISHED = 50            # finished jobs (and their logs) kept in memory

    def __init__(self, lib):
        self.lib = lib
        self.jobs = {}
        self.lock = threading.RLock()      # guards self.jobs and every job dict (request threads read, watcher threads write)
        self.slots = threading.Semaphore(self.MAX_RUNNING)
        self.ctx = mp.get_context("spawn")

    def _claim_folder(self, antenna, kind, study=""):
        """Reserve a unique result folder name (atomic mkdir of '<name>.claim', under the lock):
        designs/gui_runs/<stamp>_<antenna>[_eval], or designs/<study>/<antenna>[_eval], then _2, _3, ..."""
        study = _study_folder(study)
        parent = os.path.join(self.lib.root, "designs", study) if study else self.lib.runs
        os.makedirs(parent, exist_ok=True)
        suffix = "_eval" if kind == "evaluate" else ""
        base = os.path.join(parent, ("%s%s" % (antenna, suffix)) if study
                            else "%s_%s%s" % (time.strftime("%Y%m%d-%H%M%S"), antenna, suffix))
        n = 1
        while True:
            out_dir = base if n == 1 else "%s_%d" % (base, n)
            n += 1
            if os.path.exists(out_dir) or os.path.exists(out_dir + ".tmp"):
                continue
            try:
                os.makedirs(out_dir + ".claim")
            except FileExistsError:
                continue
            return out_dir

    def start(self, kind, payload, label, antenna, study=""):
        with self.lock:
            if kind in IN_PLACE:                               # writes into the design folder: one check per design at a time
                out_dir = payload["folder"]
                if any(j["kind"] == kind and j["_dir"] == out_dir and j["status"] in ("queued", "running") for j in self.jobs.values()):
                    raise ValueError("a %s of this design is already running" % IN_PLACE[kind])
            else:
                out_dir = self._claim_folder(antenna, kind, study)
            jid = uuid.uuid4().hex[:10]
            job = dict(id=jid, kind=kind, label=label, status="queued", log=[], started=time.time(),
                       finished=None, result_id=None, error=None, _proc=None, _dir=out_dir)
            self.jobs[jid] = job
            self._evict_finished()
        threading.Thread(target=self._run, args=(jid, kind, payload, label, out_dir), daemon=True).start()
        return job

    def _evict_finished(self):
        """Drop the oldest finished jobs beyond KEEP_FINISHED (caller holds the lock)."""
        done = sorted((j for j in self.jobs.values() if j["status"] not in ("queued", "running")),
                      key=lambda j: j["finished"] or j["started"])
        for j in done[:-self.KEEP_FINISHED]:
            del self.jobs[j["id"]]

    def latest(self, kind, out_dir):
        with self.lock:
            js = [j for j in self.jobs.values() if j["kind"] == kind and j["_dir"] == out_dir]
            return self.get(max(js, key=lambda j: j["started"])["id"]) if js else None

    def _auto_pypo(self, job, out_dir):
        """Queue a PyPO check of a finished design when it is quick enough; the design job reports it as pypo_job."""
        try:
            ok, err, _ = pypo_link.available()
            if not ok:
                return
            with PYPO_LOCK:
                est = pypo_link.estimate(out_dir)
            if not est.get("supported"):
                self._log(job, "PyPO check: not run (%s)" % est.get("reason"))
            elif not est.get("maps"):
                self._log(job, "PyPO check: not run (no stored maps)")
            elif est["total_s"] > AUTO_PYPO_S:
                self._log(job, "PyPO check: not started automatically (estimated %.1f h); start it from the PyPO tab" % (est["total_s"] / 3600))
            else:
                pj = self.start("pypo", dict(folder=out_dir), "PyPO check · " + job["label"], "")
                job["pypo_job"] = dict(id=pj["id"], label=pj["label"])
                self._log(job, "PyPO check queued (estimated %.0f s)" % est["total_s"])
        except Exception as exc:                               # the design itself is fine
            self._log(job, "PyPO check: not started (%s: %s)" % (type(exc).__name__, exc))

    def _release(self, out_dir):
        try:
            os.rmdir(out_dir + ".claim")
        except OSError:
            pass

    def _run(self, jid, kind, payload, label, out_dir):
        job = self.jobs[jid]
        self.slots.acquire()
        try:
            with self.lock:
                if job["status"] == "cancelled":
                    return
                q, ev = self.ctx.Queue(), self.ctx.Event()
                p = self.ctx.Process(target=_job_main, args=(kind, payload, out_dir, label, q, ev), daemon=False)
                job["_proc"], job["_ev"] = p, ev
                job["status"], job["started"] = "running", time.time()
            p.start()
            if job["status"] == "cancelled":            # cancelled while starting
                self._kill(job)
            self._watch(job, p, q, out_dir)
        except Exception as exc:
            with self.lock:
                job["status"], job["error"], job["finished"] = "error", "could not start the worker: %s" % exc, time.time()
        finally:
            self._release(out_dir)
            self.lib.invalidate()
            self.slots.release()

    def _log(self, job, msg):
        with self.lock:
            job["log"].append(dict(t=round(time.time() - job["started"], 1), msg=msg))
            del job["log"][:-400]

    def _finish(self, job, status, error=None):
        """Set a final status unless the job was cancelled (under the lock)."""
        with self.lock:
            job["status"], job["finished"] = status, time.time()
            if error is not None:
                job["error"] = error

    def _watch(self, job, p, q, out_dir):
        while True:
            try:
                kind, msg = q.get(timeout=0.5)
            except Exception:
                if not p.is_alive():
                    if job["status"] == "running":
                        self._finish(job, "error", job["error"] or "the worker stopped unexpectedly (exit code %s)" % p.exitcode)
                    break
                continue
            if job["status"] == "cancelled":
                continue
            if kind == "log":
                self._log(job, msg)
            elif kind == "done":
                job["result_id"] = os.path.relpath(out_dir, self.lib.root).replace(os.sep, "/")
                self.lib.invalidate()
                if job["kind"] in ("run", "evaluate"):
                    self._auto_pypo(job, out_dir)          # before 'done', so the client sees the follow-up job
                self._finish(job, "done")
            elif kind == "error":
                self._finish(job, "error", msg)
            if job["status"] in ("done", "error"):
                p.join(timeout=10)
                try:
                    while True:
                        k2, m2 = q.get_nowait()
                        if k2 == "log":
                            self._log(job, m2)
                except Exception:
                    pass
                break
        job["_proc"] = None
        if job["status"] == "cancelled" and job["kind"] not in IN_PLACE:     # a PyPO / margins job's folder is the design itself
            shutil.rmtree(out_dir + ".tmp", ignore_errors=True)
            shutil.rmtree(out_dir, ignore_errors=True)       # finished just before the cancel: discard

    def cancel(self, jid):
        with self.lock:
            job = self.jobs.get(jid)
            if not job or job["status"] not in ("running", "queued"):
                return False
            job["status"], job["finished"], job["error"] = "cancelled", time.time(), "cancelled by user"
        self._kill(job)
        return True

    def stop_in_place(self, folder, timeout=10):
        """Cancel the running PyPO / margins jobs that write into a design folder and wait for them to exit;
        False if one is still alive after the timeout."""
        for kind in IN_PLACE:
            pj = self.latest(kind, folder)
            if pj and pj["status"] in ("running", "queued"):
                self.cancel(pj["id"])
                with self.lock:
                    p = self.jobs[pj["id"]].get("_proc")
                if p is not None:
                    p.join(timeout=timeout)
                    if p.is_alive():
                        return False
        return True

    def _kill(self, job):
        p, ev = job.get("_proc"), job.get("_ev")
        if ev is not None:
            ev.set()                                     # child stops its own pool (all platforms)
        if p is not None and p.is_alive():
            try:
                if hasattr(os, "killpg"):
                    os.killpg(p.pid, signal.SIGTERM)      # job process and its worker pool
                else:
                    p.join(timeout=2)
                    if p.is_alive():
                        p.terminate()
            except (ProcessLookupError, PermissionError, OSError):
                p.terminate()

    def cancel_all(self):
        """Stop every job (server shutdown) and remove their reservation folders."""
        with self.lock:
            jobs = list(self.jobs.items())
        for jid, job in jobs:
            if job["status"] in ("running", "queued"):
                self.cancel(jid)
                p = job.get("_proc")
                if p is not None:
                    p.join(timeout=3)
                d = job.get("_dir")
                if d:
                    shutil.rmtree(d + ".tmp", ignore_errors=True)
                    try:
                        os.rmdir(d + ".claim")
                    except OSError:
                        pass

    def get(self, jid):
        """A snapshot of one job (log copied), or None."""
        with self.lock:
            job = self.jobs.get(jid)
            if job is None:
                return None
            return {k: (list(v) if k == "log" else v) for k, v in job.items() if not k.startswith("_")}

    def all(self):
        """Snapshots of every kept job, oldest first."""
        with self.lock:
            return [self.get(k) for k in self.jobs]


# ----------------------------------------------------------------------------- HTTP
PYPO_LOCK = threading.Lock()     # one PyPO run-time estimate at a time (it reads the design's maps)
CAD_LOCK = threading.Lock()      # one STEP export at a time (OpenCASCADE shapes are built in the request thread)
PLOT_LOCK = threading.Lock()     # mplhep styles use Matplotlib rcParams while each plot is rendered

MAX_BODY_BYTES = 2_000_000       # largest accepted POST body
GZIP_MIN_BYTES = 1024            # smaller bodies are not worth compressing
GZIP_TYPES = ("text/", "application/json", "application/javascript", "image/svg+xml")
COPY_CHUNK = 1 << 20             # file streaming chunk (bytes)

# input limits the form mirrors (Spec.validate is the authority). lists = spec.LIST_LIMITS, including the slant
# envelope lists; max_cases (MAX_CASES) bounds only the altitudes x ground offsets path, the envelope has its own limits
LIMITS = dict(max_power_w=1e9, max_distance_m=spec_mod.MAX_DISTANCE_M, min_dish_m=0.05, max_dish_m=spec_mod.MAX_DISH_M,
              max_rectenna_m=100.0, max_aspect=spec_mod.MAX_ASPECT, max_cases=spec_mod.MAX_CASES,
              lists=dict(spec_mod.LIST_LIMITS), settings_searches=list(spec_mod.SETTINGS_SEARCHES),
              settings_objectives=list(spec_mod.SETTINGS_OBJECTIVES))
GROUNDS = {k: list(v) for k, v in spec_mod.GROUNDS.items()}
SPEC_DEFAULTS = {k: (v.default if not callable(getattr(v, "default_factory", None)) else v.default_factory())
                 for k, v in Spec.__dataclass_fields__.items() if k not in ("power_w", "freq_hz", "distances_m", "antenna")}


class NotFound(Exception):
    """A request names something that does not exist (-> 404 with the message)."""


_SENT = object()                 # returned by a handler that already wrote its own response


def attachment(name):
    """Content-Disposition header value for a download: an ASCII-safe fallback name plus the exact UTF-8 name
    (RFC 6266), so quotes, CR/LF or non-ASCII characters in a file name cannot break the header."""
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", name) or "download"
    return "attachment; filename=\"%s\"; filename*=UTF-8''%s" % (safe, quote(name, safe=""))


def _cad_status(lib, design_id):
    """Whether a design's STEP export can run: its antenna is supported and cadquery is installed."""
    import importlib.util
    row = lib.row(design_id)
    ant = row["antenna"] if row else None
    return dict(supported=ant in cad.SUPPORTED, supported_antennas=list(cad.SUPPORTED),
                available=importlib.util.find_spec("cadquery") is not None)


def _same_names(files, name):
    return name in {f["name"] for f in files}


class Handler(BaseHTTPRequestHandler):
    """Routes are table-driven (GET_ROUTES, POST_ROUTES); a route method returns the JSON payload (or bytes), raises
    NotFound / ValueError for client errors, or writes its own response and returns _SENT.
    `lib` and `jobs` are set on the subclass by make_handler."""
    server_version = "beamdesign-gui"
    lib = None
    jobs = None
    est_cache = None             # design folder -> (design.json mtime, PyPO estimate)

    def log_message(self, fmt, *args):            # quiet console
        pass

    # -- response helpers
    def _send(self, code, body, ctype="application/json; charset=utf-8", extra=None, etag=None):
        if isinstance(body, (dict, list)):
            body = json.dumps(body, allow_nan=False).encode()
        elif isinstance(body, str):
            body = body.encode()
        headers = dict(extra or {})
        if len(body) >= GZIP_MIN_BYTES and ctype.startswith(GZIP_TYPES) and "gzip" in self.headers.get("Accept-Encoding", ""):
            body = gzip.compress(body, compresslevel=5)
            headers["Content-Encoding"] = "gzip"
        headers["Vary"] = "Accept-Encoding"
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-cache" if etag else "no-store")
        if etag:
            self.send_header("ETag", etag)
        self.send_header("X-Content-Type-Options", "nosniff")
        for k, v in headers.items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _err(self, code, msg):
        self._send(code, dict(error=msg))

    def _send_file(self, path, ctype, name=None):
        """Stream a file (download when name is given) without reading it into memory."""
        with open(path, "rb") as fh:
            self.send_response(200)
            self.send_header("Content-Type", ctype + ("; charset=utf-8" if ctype.startswith("text") else ""))
            self.send_header("Content-Length", str(os.fstat(fh.fileno()).st_size))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            if name:
                self.send_header("Content-Disposition", attachment(name))
            self.end_headers()
            shutil.copyfileobj(fh, self.wfile, COPY_CHUNK)
        return _SENT

    def _body(self):
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            raise ValueError("bad Content-Length")
        if n < 0 or n > MAX_BODY_BYTES:
            raise ValueError("request too large")
        body = json.loads(self.rfile.read(n) or b"{}",
                          parse_constant=lambda c: (_ for _ in ()).throw(ValueError("NaN/Infinity not allowed")))
        if not isinstance(body, dict):
            raise ValueError("request body must be a JSON object")
        return body

    def _host_ok(self):
        """Only answer requests addressed to this machine (blocks DNS-rebinding pages)."""
        host = (self.headers.get("Host") or "").lower()
        port = self.server.server_address[1]
        if host not in ("127.0.0.1:%d" % port, "localhost:%d" % port, "[::1]:%d" % port):
            self._err(403, "unexpected Host header")
            return False
        return True

    def _same_origin(self):
        origin = self.headers.get("Origin")
        host = self.headers.get("Host", "")
        return origin is None or origin.split("://", 1)[-1] == host

    @staticmethod
    def _text(body, key, n):
        v = body.get(key) or ""
        if not isinstance(v, str):
            raise ValueError("%s must be a string" % key)
        return v.strip()[:n]

    def _study(self, body):
        raw = self._text(body, "study", 200)
        st = _study_folder(raw)
        if raw and not st and raw.strip().lower() != "gui_runs":
            raise ValueError("the study name needs at least one letter or digit")
        if st in CATALOGUE:
            raise ValueError("'%s' is a frozen catalogue folder; choose another study name" % st)
        return st

    def _design(self, q, what="unknown design"):
        """Folder of the design named by q['id'] (query or body); NotFound if there is none."""
        folder = self.lib.resolve(q.get("id", ""))
        if not folder:
            raise NotFound(what)
        return folder

    def _label_of(self, design_id):
        row = self.lib.row(design_id)
        return (row or {}).get("label") or design_id

    # -- dispatch
    def do_HEAD(self):
        self._err(405, "use GET")

    def do_GET(self):
        self._dispatch(post=False)

    def do_POST(self):
        self._dispatch(post=True)

    def _dispatch(self, post):
        """One request: host / origin checks, route lookup and the exception -> status mapping (shared by GET and POST)."""
        try:
            if not self._host_ok():
                return
            u = urlparse(self.path)
            if post and not self._same_origin():
                return self._err(403, "cross-origin request refused")
            try:
                if post:
                    out = self._route(self.POST_ROUTES, u.path, self._body())
                elif u.path in ("/", "/index.html"):
                    out = self._static("index.html")
                elif u.path.startswith("/static/"):
                    out = self._static(u.path[len("/static/"):])
                else:
                    out = self._route(self.GET_ROUTES, u.path, {k: v[0] for k, v in parse_qs(u.query).items()})
                if out is not _SENT:
                    self._send(200, out)
            except NotFound as exc:
                self._err(404, str(exc))
            except (TypeError, ValueError, KeyError, AttributeError) as exc:
                if post:
                    self._err(400, str(exc))
                else:
                    self._err(500, "%s: %s" % (type(exc).__name__, exc))
            except Exception as exc:
                self._err(500, "%s: %s" % (type(exc).__name__, exc))
        except (BrokenPipeError, ConnectionResetError):
            pass                                  # the client went away

    def _route(self, table, path, args):
        name = table.get(path)
        if name is None:
            raise NotFound("not found")
        return getattr(self, name)(args)

    def _static(self, rel):
        """A file of static/ with an ETag (revalidated on every load: 304 when unchanged) and gzip."""
        path = os.path.normpath(os.path.join(STATIC, rel))
        if not path.startswith(STATIC + os.sep) or not os.path.isfile(path):
            raise NotFound("not found")
        st = os.stat(path)
        etag = '"%x-%x"' % (st.st_mtime_ns, st.st_size)
        if self.headers.get("If-None-Match") == etag:
            self.send_response(304)
            self.send_header("ETag", etag)
            self.send_header("Cache-Control", "no-cache")
            self.end_headers()
            return _SENT
        with open(path, "rb") as fh:
            data = fh.read()
        ctype = content_type(path)
        if ctype.startswith("text") or ctype.endswith("javascript"):
            ctype += "; charset=utf-8"
        self._send(200, data, ctype, etag=etag)
        return _SENT

    # -- GET routes
    GET_ROUTES = {"/api/meta": "_get_meta", "/api/designs": "_get_designs", "/api/studies": "_get_studies",
                  "/api/design": "_get_design", "/api/file": "_get_file", "/api/cad": "_get_cad",
                  "/api/cadfile": "_get_cadfile", "/api/plotfile": "_get_plotfile", "/api/files": "_get_files",
                  "/api/zip": "_get_zip", "/api/docs": "_get_docs", "/api/doc": "_get_doc",
                  "/api/view3d": "_get_view3d", "/api/view3d/beam": "_get_view3d_beam", "/api/sankey": "_get_sankey",
                  "/api/pypo": "_get_pypo", "/api/pypo/geometry": "_get_pypo_geometry", "/api/margins": "_get_margins",
                  "/api/job": "_get_job", "/api/jobs": "_get_jobs"}

    def _get_meta(self, q):
        return dict(version=beamdesign.__version__, antennas=list(ANTENNAS), antenna_info=ANTENNA_INFO,
                    defaults=SPEC_DEFAULTS, root=self.lib.root, granet=_granet_meta(), cpu=os.cpu_count() or 1,
                    fast=bool(nearfield.USE_NUMPY), limits=LIMITS, grounds=GROUNDS, catalogue=list(CATALOGUE),
                    rectenna_presets={k: dict(label=rp.PRESET_LABELS.get(k, k), panels=rp.preset(k)) for k in rp.PRESETS})

    def _get_designs(self, q):
        return self.lib.list()

    def _get_studies(self, q):
        return self.lib.studies()

    def _get_design(self, q):
        return self.lib.design_json(self._design(q), bool(q.get("lite")))

    def _get_file(self, q):
        folder = self.lib.resolve(q.get("id", ""))
        name = q.get("name", "")
        if not folder or "/" in name or "\\" in name or name.startswith("."):
            raise NotFound("unknown file")
        path = os.path.join(folder, name)
        if not os.path.isfile(path):
            raise NotFound("unknown file")
        return self._send_file(path, content_type(name), name if q.get("download") else None)

    def _get_cad(self, q):
        folder = self._design(q)
        return dict(files=cad.list_files(folder), **_cad_status(self.lib, q["id"]))

    def _get_cadfile(self, q):
        folder, name = self.lib.resolve(q.get("id", "")), q.get("name", "")
        if not folder or not _same_names(cad.list_files(folder), name):
            raise NotFound("unknown file")
        return self._send_file(os.path.join(folder, cad.CAD_DIR, name), content_type(name), name)

    def _get_plotfile(self, q):
        folder, name = self.lib.resolve(q.get("id", "")), q.get("name", "")
        if not folder or not _same_names(plot_export.list_files(folder), name):
            raise NotFound("unknown plot")
        return self._send_file(os.path.join(folder, "plots", name), "image/png", name)

    def _get_files(self, q):
        folder = self._design(q)
        files = sorted(f for f in os.listdir(folder) if os.path.isfile(os.path.join(folder, f)) and not f.startswith("."))
        return [dict(name=f, bytes=os.path.getsize(os.path.join(folder, f))) for f in files]

    def _get_zip(self, q):
        folder = self._design(q)
        name = os.path.basename(folder)
        with tempfile.SpooledTemporaryFile(max_size=32 << 20) as tmp:            # spills to disk when large
            with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
                for f in sorted(os.listdir(folder)):
                    fp = os.path.join(folder, f)
                    if os.path.isfile(fp) and not f.startswith("."):
                        z.write(fp, "%s/%s" % (name, f))
            size = tmp.tell()
            tmp.seek(0)
            self.send_response(200)
            self.send_header("Content-Type", "application/zip")
            self.send_header("Content-Length", str(size))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Content-Disposition", attachment(name + ".zip"))
            self.end_headers()
            shutil.copyfileobj(tmp, self.wfile, COPY_CHUNK)
        return _SENT

    def _get_docs(self, q):
        return self.lib.docs()

    def _get_doc(self, q):
        path = self.lib.doc_path(q.get("path", ""))
        if not path:
            raise NotFound("unknown document")
        with open(path, encoding="utf-8") as fh:
            return dict(path=q["path"], text=fh.read())

    def _get_view3d(self, q):
        folder = self._design(q)
        try:
            return view3d.scene(folder)
        except (RuntimeError, ValueError) as exc:
            return self._err(501, str(exc)) or _SENT

    def _get_view3d_beam(self, q):
        folder = self._design(q)
        try:
            return view3d.beam(folder, int(q.get("case", "0")))
        except (RuntimeError, ValueError) as exc:
            return self._err(501, str(exc)) or _SENT

    def _get_sankey(self, q):
        folder = self._design(q)
        try:
            return sankey.flows(folder, int(q.get("case", "0")))
        except (RuntimeError, ValueError, KeyError) as exc:
            return self._err(501, str(exc)) or _SENT

    def _get_pypo(self, q):
        return self.pypo_status(self._design(q))

    def _get_pypo_geometry(self, q):
        folder = self._design(q)
        try:
            return self.pypo_geometry(folder)
        except RuntimeError as exc:
            return self._err(501, str(exc)) or _SENT

    def _get_margins(self, q):
        folder = self._design(q)
        return dict(results=margins.load(folder), job=self.jobs.latest("margins", folder), limits=margins.LIMITS,
                    defaults=dict(delta_db=0.25, mdeg=list(margins.DEFAULT_MDEG), sub_mm=list(margins.DEFAULT_SUB_MM),
                                  n_dir=8, settings="saved"),
                    settings_modes=list(margins.SETTINGS_MODES))

    def _get_job(self, q):
        j = self.jobs.get(q.get("id", ""))
        if not j:
            raise NotFound("unknown job")
        return j

    def _get_jobs(self, q):
        return self.jobs.all()

    # -- PyPO helpers
    def pypo_status(self, folder, results=True):
        """PyPO availability, support and run-time estimate for a design, its stored results and its latest job."""
        ok, err, ver = pypo_link.available()
        out = dict(available=ok, error=err, version=ver, auto_limit_s=AUTO_PYPO_S, job=self.jobs.latest("pypo", folder))
        mt = os.path.getmtime(os.path.join(folder, "design.json"))
        hit = self.est_cache.get(folder)
        if not hit or hit[0] != mt:
            with PYPO_LOCK:
                hit = self.est_cache[folder] = (mt, pypo_link.estimate(folder))
        est = hit[1]
        out.update(supported=est.get("supported", False), reason=est.get("reason"), estimate=est if est.get("supported") else None)
        if results:
            out["results"] = pypo_link.read_json(folder, "results.json")
        return out

    @staticmethod
    def pypo_geometry(folder):
        """PyPO surface grids for the 3-D view, cached in <design>/pypo/geometry.json (rebuilt when the design changes)."""
        g = pypo_link.read_json(folder, "geometry.json")
        p = os.path.join(folder, pypo_link.RESULTS, "geometry.json")
        if g is None or os.path.getmtime(p) < os.path.getmtime(os.path.join(folder, "design.json")):
            with CAD_LOCK:
                g = pypo_link.geometry(folder)
            pypo_link._write_json(folder, "geometry.json", g)
        return g

    # -- POST routes
    POST_ROUTES = {"/api/granet": "_post_granet", "/api/run": "_post_run", "/api/evaluate": "_post_evaluate",
                   "/api/cad": "_post_cad", "/api/plot": "_post_plot", "/api/sankey": "_post_sankey",
                   "/api/pypo": "_post_pypo", "/api/margins": "_post_margins", "/api/cancel": "_post_cancel",
                   "/api/delete": "_post_delete", "/api/study": "_post_study", "/api/rename": "_post_rename"}

    def _post_granet(self, body):
        """Granet (2002) closed form: {type: cassegrain | gregorian, option: 1-12, params: {name: value}}"""
        try:
            sigma = {"cassegrain": granet.CASSEGRAIN, "gregorian": granet.GREGORIAN}[body.get("type")]
            opt = int(body.get("option"))
            prm = body.get("params") or {}
            if not isinstance(prm, dict) or opt not in granet.OPTIONS:
                raise ValueError("give an option 1-12 and its parameters")
            vals = {}
            for k in granet.OPTIONS[opt]:
                v = prm.get(k)
                if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
                    raise ValueError("%s must be a finite number" % k)
                vals[k] = float(v)
            g = granet.design(sigma, opt, **vals)
            pts = granet.points(g)
        except (KeyError, TypeError, ValueError, ZeroDivisionError, OverflowError) as exc:
            return self._err(400, str(exc) if isinstance(exc, ValueError) else "invalid input (%s)" % type(exc).__name__) or _SENT
        return dict(rows=granet.table(g, digits=9), given=list(granet.OPTIONS[opt]),
                    points=[[k, pts[k][0], pts[k][1], granet.POINT_DESCRIPTIONS[k]] for k in granet.POINT_ORDER])

    def _post_run(self, body):
        sd = body.get("spec") or {}
        spec = Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__})
        spec.validate()
        spec.workers = max(1, min(int(spec.workers or 1), os.cpu_count() or 1))
        goal = ("least power for %g %%" % spec.coverage_target_pct if spec.sizing_objective == "min_power"
                else _power_label(spec.power_w))           # in least-power runs the power is only a search limit
        label = self._text(body, "label", 120) or "%s · %s · %s · %s" % (
            ANTENNA_INFO[spec.antenna]["short"], goal, _rect_label(spec.to_dict()), _cases_label(spec))
        job = self.jobs.start("run", dict(spec=spec.to_dict(), note=self._text(body, "note", 2000)), label, spec.antenna,
                              self._study(body))
        return dict(job=self.jobs.get(job["id"]))

    def _post_evaluate(self, body):
        folder = self._design(body)
        with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
            d = json.load(fh)
        if not isinstance(body.get("overrides") or {}, dict):
            raise ValueError("overrides must be an object")
        ov = {k: v for k, v in (body.get("overrides") or {}).items() if k in Spec.__dataclass_fields__
              and k not in ("antenna", "dish_diameter_m", "dish_candidates_m")}
        sd = dict(d["spec"])
        sd.update(ov)
        sd["dish_diameter_m"] = d["dish_diameter_m"]
        Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()
        d.pop("operating", None)                   # not needed by the worker
        src = self.lib.row(body["id"]) or {}
        label = self._text(body, "label", 120) or ("%s · re-evaluated" % src["label"] if not ov and src.get("label") else
                                                  "%s · re-evaluated · %s · %s" % (ANTENNA_INFO[d["spec"]["antenna"]]["short"], _rect_label(sd),
                                                                                   time.strftime("%d %b %H:%M")))[:120]
        job = self.jobs.start("evaluate", dict(design=d, overrides=ov, source_id=body["id"], note=self._text(body, "note", 2000)), label,
                              d["spec"]["antenna"], self._study(body))
        return dict(job=self.jobs.get(job["id"]))

    def _post_cad(self, body):
        folder = self._design(body)
        mode = body.get("mode", "both")
        if mode not in cad.MODES:
            raise ValueError("mode must be one of %s" % (", ".join(cad.MODES),))
        try:
            with CAD_LOCK:
                files = cad.export_folder(folder, mode)
        except RuntimeError as exc:
            return self._err(501, str(exc)) or _SENT
        return dict(files=files, **_cad_status(self.lib, body["id"]))

    def _post_plot(self, body):
        folder = self._design(body)
        try:
            with PLOT_LOCK:
                return plot_export.export_plot(folder, body.get("plot"))
        except RuntimeError as exc:
            return self._err(501, str(exc)) or _SENT

    def _post_sankey(self, body):
        folder = self._design(body)
        try:
            with PLOT_LOCK:
                return sankey.export_png(folder, int(body.get("case", 0)))
        except (RuntimeError, ValueError, KeyError, TypeError) as exc:
            return self._err(501, str(exc)) or _SENT

    def _post_pypo(self, body):
        folder = self._design(body)
        st = self.pypo_status(folder, results=False)
        if not st["available"]:
            return self._err(501, "PyPO is not available: %s" % st["error"]) or _SENT
        if not st["supported"]:
            return self._err(501, st["reason"]) or _SENT
        if st["estimate"]["total_s"] > AUTO_PYPO_S and not body.get("allow_long"):
            return self._err(409, "estimated %.1f h of PyPO time; confirm to run it" % (st["estimate"]["total_s"] / 3600)) or _SENT
        job = self.jobs.start("pypo", dict(folder=folder), "PyPO check · " + self._label_of(body["id"]), "")
        return dict(job=self.jobs.get(job["id"]))

    def _post_margins(self, body):
        folder = self._design(body)
        try:
            a = dict(delta_db=float(body.get("delta_db", 0.25)),
                     mdeg=[float(x) for x in body.get("mdeg", margins.DEFAULT_MDEG)],
                     sub_mm=[float(x) for x in body.get("sub_mm", margins.DEFAULT_SUB_MM)],
                     n_dir=int(body.get("n_dir", 8)), settings=str(body.get("settings", "saved")))
            margins.check_inputs(a["delta_db"], a["mdeg"], a["sub_mm"], a["n_dir"], a["settings"])
        except (TypeError, ValueError) as exc:
            return self._err(400, str(exc)) or _SENT
        try:
            job = self.jobs.start("margins", dict(folder=folder, args=a), "Margins · " + self._label_of(body["id"]), "")
        except ValueError as exc:
            return self._err(409, str(exc)) or _SENT
        return dict(job=self.jobs.get(job["id"]))

    def _post_cancel(self, body):
        return dict(ok=self.jobs.cancel(body.get("job", "")))

    def _post_delete(self, body):
        rid = body.get("id", "")
        folder = self.lib.resolve(rid)
        if not folder or not self.lib.gui_made(rid):
            return self._err(403, "only designs made in the GUI can be deleted") or _SENT
        if not self.jobs.stop_in_place(folder):         # a running PyPO / margins job writes into the folder: stop it first
            return self._err(409, "a job of this design is still stopping; try again in a moment") or _SENT
        errors = []
        shutil.rmtree(folder, onerror=lambda fn, path, exc: errors.append(path))
        self.lib.invalidate()
        if errors or os.path.exists(folder):
            return self._err(500, "could not delete %s" % (errors[0] if errors else folder)) or _SENT
        return dict(ok=True)

    def _post_study(self, body):
        name = body.get("study", "")
        if not isinstance(name, str) or _study_folder(name) != name:
            return self._err(400, "unknown study") or _SENT
        t = body.get("title")
        if t is not None and not isinstance(t, str):
            raise ValueError("title must be a string")
        return self.lib.write_study_meta(name, t, body.get("status"), body.get("phase"))

    def _post_rename(self, body):
        rid = body.get("id", "")
        folder = self.lib.resolve(rid)
        if not folder or not self.lib.gui_made(rid):
            return self._err(403, "only designs made in the GUI can be renamed") or _SENT
        mpath = os.path.join(folder, "gui_meta.json")
        meta = {}
        if os.path.exists(mpath):
            with open(mpath, encoding="utf-8") as fh:
                meta = json.load(fh)
        meta["label"] = self._text(body, "label", 120) or meta.get("label", "")
        meta["note"] = self._text(body, "note", 2000)
        write_json_atomic(mpath, meta)
        os.utime(os.path.join(folder, "design.json"))
        self.lib.invalidate()
        return dict(ok=True)


def make_handler(lib, jobs):
    """The request handler class bound to one Library and one Jobs manager."""
    return type("BoundHandler", (Handler,), dict(lib=lib, jobs=jobs, est_cache={}))



def default_root():
    """The project folder if beamdesign runs from a checkout, else the current folder."""
    if os.path.isdir(os.path.join(PKG_DIR, "designs")) or os.path.isdir(os.path.join(PKG_DIR, "hfss")):
        return PKG_DIR
    return os.getcwd()


class _Server(ThreadingHTTPServer):
    allow_reuse_address = os.name != "nt"     # on Windows SO_REUSEADDR would let two servers share a port
    daemon_threads = True


def serve(root=None, port=8765, open_browser=True):
    requested = port
    lib = Library(root or default_root())
    jobs = Jobs(lib)
    httpd = None
    for p in range(port, port + 20):
        try:
            httpd = _Server(("127.0.0.1", p), make_handler(lib, jobs))
            port = p
            break
        except OSError:
            continue
    if httpd is None:
        raise SystemExit("no free port in %d-%d" % (port, port + 19))
    if port != requested:
        print("port %d is busy; using %d" % (requested, port))
    url = "http://127.0.0.1:%d/" % port
    print("beamdesign GUI: %s  (library root: %s)  Ctrl+C to stop" % (url, lib.root))
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopping (cancelling running jobs)")
    finally:
        jobs.cancel_all()
        httpd.server_close()
