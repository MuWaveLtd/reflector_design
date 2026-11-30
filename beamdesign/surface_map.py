"""Deterministic main-dish deformation maps (structural FE output: gravity at elevation, thermal, deployment), applied
explicitly as a path error in the aperture field of the offset duals instead of as a Ruze loss (Milligan Eq. 8-69
covers only the residual random, small-scale error: Spec.surface_rms_main_m). See report/SURFACE_MAPS.md.

Antenna frame: x in the offset plane, y across it, z along boresight; the paraboloid x^2 + y^2 = 4 f z, the projected
aperture a circle of diameter D centred at (H, 0). normal = deviation along the surface normal, positive AWAY from the
focus (behind the design surface: the reflected path gets longer).

  CSV       Spec.main_surface_map: columns x_m, y_m, normal_mm (header row), points over the projected aperture;
            interpolated linearly on their Delaunay triangulation (scipy LinearNDInterpolator), zero outside the points' hull.
  Zernike   Spec.main_surface_zernike: {mode: rms_mm}, rms-normalised (Noll) on the projected aperture circle,
            rho = |(x - H, y)| / (D/2), theta = atan2(y, x - H); zero outside rho = 1. Same shapes and normalisation as
            validation/tolerance_study.zernike (zero mean, unit rms over the aperture).

Path error of a normal deviation delta at the paraboloid point at angle psi from the focus: 2 delta cos(psi/2), with
cos(psi/2) = sqrt(f / (f + z)) (rho_focal = f + z) (Milligan Sec. 8-11; Ruze's normal-to-path factor)."""
import csv, math
import numpy as np

ZERNIKE = {
    "piston": lambda r, t: np.ones_like(r),
    "tilt x": lambda r, t: 2 * r * np.cos(t),
    "tilt y": lambda r, t: 2 * r * np.sin(t),
    "defocus": lambda r, t: math.sqrt(3) * (2 * r ** 2 - 1),
    "astigmatism 0": lambda r, t: math.sqrt(6) * r ** 2 * np.cos(2 * t),
    "astigmatism 45": lambda r, t: math.sqrt(6) * r ** 2 * np.sin(2 * t),
    "coma x": lambda r, t: math.sqrt(8) * (3 * r ** 3 - 2 * r) * np.cos(t),
    "coma y": lambda r, t: math.sqrt(8) * (3 * r ** 3 - 2 * r) * np.sin(t),
    "trefoil 0": lambda r, t: math.sqrt(8) * r ** 3 * np.cos(3 * t),
    "trefoil 30": lambda r, t: math.sqrt(8) * r ** 3 * np.sin(3 * t),
    "spherical": lambda r, t: math.sqrt(5) * (6 * r ** 4 - 6 * r ** 2 + 1),
}
_CSV = {}


def read_csv(path):
    """(x_m, y_m, normal_m) arrays of a map file. Raises ValueError on a malformed file."""
    if path not in _CSV:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
        need = ("x_m", "y_m", "normal_mm")
        if not rows or any(k not in rows[0] for k in need):
            raise ValueError("main_surface_map %s: need a header row with columns %s" % (path, ", ".join(need)))
        try:
            a = np.array([[float(r[k]) for k in need] for r in rows])
        except (TypeError, ValueError):
            raise ValueError("main_surface_map %s: every x_m, y_m, normal_mm must be a number" % path)
        if len(a) < 3 or not np.all(np.isfinite(a)):
            raise ValueError("main_surface_map %s: need at least 3 finite points" % path)
        from scipy.interpolate import LinearNDInterpolator
        _CSV[path] = LinearNDInterpolator(a[:, :2], a[:, 2] / 1e3, fill_value=0.0)     # triangulated once per file
    return _CSV[path]


def check_zernike(z):
    if not isinstance(z, dict) or not z:
        raise ValueError("main_surface_zernike must be a non-empty {mode: rms_mm} object")
    for k, v in z.items():
        if k not in ZERNIKE:
            raise ValueError("main_surface_zernike: unknown mode %r (modes: %s)" % (k, ", ".join(ZERNIKE)))
        if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v) or abs(v) > 100:
            raise ValueError("main_surface_zernike[%r] must be a finite rms in mm, |rms| <= 100" % k)


class SurfaceMap:
    """Normal deviation of the main dish (CSV and / or Zernike terms, summed) for a dish (D, H, f). A plain object, so
    a geometry carrying it still pickles for the parallel search."""

    def __init__(self, D, H, f, csv_path=None, zernike=None):
        self.D, self.H, self.f = D, H, f
        self.csv_path = csv_path
        if csv_path:
            read_csv(csv_path)              # fail early; the interpolant stays in the module cache (keeps this picklable)
        self.zernike = dict(zernike or {})
        self.label = "; ".join(([csv_path] if csv_path else []) +
                               (["Zernike " + ", ".join("%s %g mm" % kv for kv in self.zernike.items())] if self.zernike else []))

    def normal(self, x, y):
        """Normal deviation (m) at projected points (x, y), any array shape."""
        x, y = np.asarray(x, float), np.asarray(y, float)
        out = np.zeros(np.broadcast(x, y).shape)
        if self.csv_path:
            out = out + read_csv(self.csv_path)(x, y)
        if self.zernike:
            r, t = np.hypot(x - self.H, y) / (self.D / 2), np.arctan2(y, x - self.H)
            z = sum(v / 1e3 * ZERNIKE[k](r, t) for k, v in self.zernike.items())
            out = out + np.where(r <= 1.0, z, 0.0)
        return out

    def path(self, P):
        """Extra reflected path (m) for dish points P (..., 3) on the paraboloid: 2 delta cos(psi/2)."""
        P = np.asarray(P, float)
        return 2 * self.normal(P[..., 0], P[..., 1]) * np.sqrt(self.f / (self.f + P[..., 2]))


def from_spec(spec, geo):
    """The spec's map for this dish, or None (no map: the code paths stay bit-identical)."""
    path, z = getattr(spec, "main_surface_map", None), getattr(spec, "main_surface_zernike", None)
    if not path and not z:
        return None
    return SurfaceMap(geo.D, geo.H, geo.f, path, z)
