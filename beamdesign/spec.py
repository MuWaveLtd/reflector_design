"""Design specification."""
import math
import warnings
from dataclasses import dataclass, field, asdict
from typing import List, Optional
from . import rectenna_panels as panels_mod

ANTENNAS = ("cassegrain", "cassegrain_vertex", "cassegrain_shaped", "ring_focus", "offset", "offset_gregorian",
            "offset_cassegrain", "offset_fanbeam", "gregorian")
OBJECTIVES = ("coverage", "min_power")
MAX_DISTANCE_M = 500e3       # 500 km
MAX_DISH_M = 100.0
MAX_ASPECT = 100.0           # rectangle rectenna, long side / short side
RECTENNA_SHAPES = ("square", "rectangle", "circle", "panels")
GEOMETRIES = ("range", "slant")
MAX_CASES = 60
POLARISATIONS = ("incident", "cp", "linear_h", "linear_v")
LIST_LIMITS = dict(distances_m=60, dish_candidates_m=25, sub_rim_extensions_lambda=5, altitudes_m=30, ground_offsets_m=60,
                   horn_tapers_db=10, horn_theta0_deg=8, horn_S=8, fanbeam_aspects=8,
                   slant_ranges_m=20, slant_angles_deg=15, rectenna_headings_deg=8)
# slant envelope (slant_ranges_m x slant_angles_deg x rectenna_headings_deg): bounded by its own per-list limits
# above (at most 20 x 15 x 8 = 2400 cases); MAX_CASES applies to the altitudes x offsets path only
# fields that must be finite numbers, and those that must be finite numbers or null (Spec.validate)
FINITE_SCALARS = ("power_w", "freq_hz", "rectenna_side_m", "s_lo", "s_hi", "line_loss_db", "coverage_tolerance_pct",
                  "coverage_target_pct", "power_tolerance_pct", "rectenna_heading_deg", "element_cos_exponent",
                  "atmos_zenith_loss_db", "site_altitude_m", "tx_height_m", "rectenna_centre_height_m",
                  "ground_eps_r", "ground_sigma", "surface_rms_main_m", "surface_rms_sub_m", "strut_diameter_m",
                  "horn_ohmic_db")
FINITE_OR_NULL = ("rectenna_height_m", "dish_diameter_m", "max_horn_length_m", "max_horn_aperture_m", "strut_loss_db",
                  "max_length_m", "max_height_m", "min_feed_clearance_m", "min_sub_clearance_m",
                  "coverage_shortfall_penalty_pct", "horn_input_radius_m", "main_f_over_d", "sub_diameter_m")


def _is_num(v):
    """A finite int or float (not a bool)."""
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


SETTINGS_SEARCHES = ("coarse", "refine", "dense", "global")
HORN_OPTIMISERS = (None, "cma", "nelder", "auto")
# what the per-case focus (sub-move) setting and its operating power optimise (designer._operate, core.evaluate):
#   "rank"   : the designer's ranking (least power at the min_power target / best coverage): the knife-edge optimum
#   "robust" : the least ROBUST operating power, robust.score's p_min_tol_w: the least horn power at which one set of
#              >= target cells stays in band for any common level error within +-robust_delta_db (power, gain,
#              atmosphere, range); TS2's robust operating power (report/TRADE_RESULTS.md, TRADE_ROBUST.md)
#   "margin" : the largest robust.score margin whose operating power fits the power limit (power_w), as
#              validation/robust_design.retune
SETTINGS_OBJECTIVES = ("rank", "robust", "margin")
# Milligan Table 1-3, typical ground constants: (relative permittivity, conductivity S/m)
GROUNDS = dict(dry=(5.5, 0.001), average=(15.0, 0.005), wet=(27.5, 0.020), fresh_water=(81.0, 0.010),
               sea_water=(81.0, 5.0))
HORN_LIMITS_LAMBDA = dict(aperture_diameter=8.0, flare_length=25.0)   # default horn-search size limits (wavelengths)
# default feed half-angles (deg) searched; the offset Cassegrain needs a narrower feed cone than its main-rim cone
# (magnification (e+1)/(e-1) > 1), so its geometries exist only below ~24 deg
HORN_THETA0_DEFAULT = dict(default=[26.0, 32.0, 38.0], offset_cassegrain=[14.0, 18.0, 22.0])


@dataclass
class Case:
    """One operating case: the beam (antenna boresight, tracking the target) has range R to the rectenna centre.

    range geometry: the rectenna faces the beam squarely (psi = 0).
    slant geometry: the rectenna is level at altitude h, a horizontal distance x from the transmitter, so
    R = sqrt((h - h_site)^2 + x^2), h_site the transmitter (aperture) elevation on the same datum and the beam arrives at psi = atan(x/h) from the rectenna normal (elevation 90 - psi).
    heading phi: angle between the rectenna's height (y) axis and the horizontal direction from the
    transmitter to the rectenna (the 'radial' direction).
    factor: surface density / beam-normal density = cos(psi)^(1+q) x slant atmospheric loss (x 1/2 for a linearly
            polarised rectenna on the CP beam when there is no ground reflection).
    pol: rectenna polarisation (Spec.rectenna_polarization); mp: ground-reflection (two-ray image) parameters for a
         range-geometry case, dict(hT, hR, eps_r, sigma, axis), or None for free space.
    envelope: built from the slant envelope lists (Spec.slant_ranges_m ...); only changes the label, which then
              names range, angle and heading (several headings share one altitude / offset)."""
    R: float
    altitude: Optional[float] = None
    offset: Optional[float] = None
    psi: float = 0.0
    phi: float = 0.0
    factor: float = 1.0
    height: Optional[float] = None      # slant: rectenna height above the transmitter (altitude - site elevation)
    pol: str = "incident"
    mp: Optional[dict] = None
    envelope: bool = False

    @property
    def slant(self):
        return self.altitude is not None

    @property
    def label(self):
        if not self.slant:
            return "%g m" % self.R
        if self.envelope:
            return "R %.1f km / psi %.1f deg / phi %.0f deg" % (self.R / 1e3, math.degrees(self.psi),
                                                               math.degrees(self.phi))
        return "h %.1f km / x %.1f km" % (self.altitude / 1e3, self.offset / 1e3)


@dataclass
class Spec:
    power_w: float                      # source power (W)
    freq_hz: float                      # operating frequency (Hz)
    distances_m: List[float]            # propagation distance(s), from the antenna aperture plane (m)
    antenna: str                        # one of ANTENNAS
    rectenna_side_m: float = 1.0        # square side, rectangle width or circle diameter (m)
    rectenna_shape: Optional[str] = None             # square | rectangle | circle | panels; None: panels (slant), square (range)
    rectenna_height_m: Optional[float] = None        # rectangle height (m)
    rectenna_panels: Optional[List[dict]] = None     # panels: see rectenna_panels.normalise; None: the preset
    rectenna_preset: str = panels_mod.DEFAULT_PRESET
    rectenna_orientation: str = "span_along_beam"   # panels: span_along_beam | span_across_beam | custom (rectenna_heading_deg)
    rectenna_cell_m: Optional[float] = None          # panels: sampling cell size (m); None: chord / 16 x span <= 0.1 m
    geometry: str = "range"             # "range": distances_m, rectenna square to the beam; "slant": altitudes x offsets
    altitudes_m: Optional[List[float]] = None        # slant: rectenna altitude(s) (m), same datum as site_altitude_m
    site_altitude_m: float = 0.0        # slant: transmitter (aperture) elevation on the altitudes' datum (0: altitudes are above the transmitter)
    ground_offsets_m: Optional[List[float]] = None   # slant: horizontal distance(s) from the transmitter (m)
    rectenna_heading_deg: float = 0.0   # slant: angle of the rectenna height axis to the transmitter->rectenna horizontal
    # slant envelope, the alternative to altitudes_m x ground_offsets_m (the two are mutually exclusive): every
    # range R x angle psi x heading phi is one case, altitude = site_altitude_m + R cos psi, offset = R sin psi
    slant_ranges_m: Optional[List[float]] = None     # envelope: propagation (slant) range(s) to the rectenna centre (m)
    slant_angles_deg: Optional[List[float]] = None   # envelope: beam angle(s) from vertical, 0-89 deg
    rectenna_headings_deg: Optional[List[float]] = None  # envelope: rectenna heading(s) (deg, as rectenna_heading_deg);
                                                     # None: the single heading_deg (rectenna_orientation / _heading_deg)
    element_cos_exponent: float = 0.0   # slant: extra element-pattern factor cos(psi)^q on top of the projected area
    atmos_zenith_loss_db: float = 0.0   # slant: zenith atmospheric loss (dB), applied as loss / cos(psi)
    rectenna_polarization: str = "incident"   # what the band applies to: "incident" power density (any rectenna),
                                        # or the power a "cp" (same-hand), "linear_h" or "linear_v" rectenna captures
    multipath: bool = False             # range geometry: add the ground-reflected wave (two-ray image, Milligan Sec. 1-18)
    tx_height_m: float = 3.0            # multipath: height of the antenna aperture centre above the ground (m)
    rectenna_centre_height_m: float = 3.0   # multipath: height of the rectenna centre above the ground (m)
    ground_type: str = "average"        # multipath: Milligan Table 1-3 ground (dry/average/wet/fresh_water/sea_water) or "custom"
    ground_eps_r: float = 15.0          # multipath, ground_type "custom": relative permittivity
    ground_sigma: float = 0.005         # multipath, ground_type "custom": conductivity (S/m)
    vertical_axis: str = "x"            # multipath: which beam-plane axis is vertical: "x" (rectenna width / offset plane) or "y"
    s_lo: float = 25.0                  # target power-density band, lower (W/m^2)
    s_hi: float = 35.0                  # target power-density band, upper (W/m^2)
    line_loss_db: float = 0.94          # source -> horn feed-line loss (dB)
    dish_diameter_m: Optional[float] = None          # fix the main dish; None = automatic
    dish_candidates_m: Optional[List[float]] = None  # candidates for automatic sizing
    coverage_tolerance_pct: float = 2.0  # auto sizing (coverage objective): smallest dish within this of the best
    sizing_objective: str = "coverage"   # "coverage": best in-band share at power_w; "min_power": least source power
                                         # (power_w is then only the search limit) that keeps every range at the target
    coverage_target_pct: float = 90.0    # min_power objective: required in-band share at every range (%)
    # min_power: None = the target is a hard requirement; a value turns it into a cost, % of source power per
    # percentage point of coverage below the target (a setting just short of the target is no longer beaten by a
    # distant one that meets it at twice the power); the achieved coverage is still reported as is
    coverage_shortfall_penalty_pct: Optional[float] = None
    power_tolerance_pct: float = 5.0     # min_power auto sizing: smallest dish within this of the least power
    max_horn_length_m: Optional[float] = None        # horn flare-length limit (horn search; default 25 lambda)
    # offset dual reflectors (offset_gregorian / offset_cassegrain): Granet (2002) parameters as design limits, i.e.
    # his options with the envelope (Lt, Ht: Options 4/5/11/12) or the clearances (d_f-mr, d_sr-mr: Options 3/6/7/10)
    # prescribed. Geometries outside the limits are skipped like blocked ones. None: no limit.
    max_length_m: Optional[float] = None              # Lt: reflector envelope along the main axis
    max_height_m: Optional[float] = None              # Ht: reflector envelope across it (in the offset plane)
    min_feed_clearance_m: Optional[float] = None      # d_f-mr: feed phase centre below the dish's lower edge
    min_sub_clearance_m: Optional[float] = None       # d_sr-mr: sub rim below the dish's lower edge
    max_horn_aperture_m: Optional[float] = None      # horn aperture-diameter limit (horn search; default 8 lambda)
    horn_search: bool = True            # optimise the feed horn (taper, feed half-angle, flare) for each design
    # after the horn grid search: optimise the horn continuously on each candidate dish (beamdesign.horn_opt), within
    # the box the horn lists span, warm-started from the previous dish's optimum. None (default): grid only;
    # "cma" (needs the optional `cma` package), "nelder" (scipy) or "auto" (cma if installed). Costs about
    # horn_opt_budget design evaluations per dish with settings_search (use "global" or "dense")
    horn_optimiser: Optional[str] = None
    # mount re-pointing as a focus-search axis: the beam aim may shift up to +-repoint_max_m along x (offset plane, at
    # the rectenna) to absorb the beam walk of an off-line sub move (core.Repointed). None (default): aim at the
    # rectenna centre. Planar (offset) types only; needs settings_search "global"
    repoint_max_m: Optional[float] = None
    horn_opt_budget: int = 40
    fixed_focus: bool = False           # dual reflectors: sub (and ring-focus horn) stay at the designed position at every range
    fixed_feed: bool = False            # ring focus: refocus with the sub only (no moving feed or waveguide)
    fanbeam_aspects: List[float] = field(default_factory=lambda: [1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0])  # offset_fanbeam: D_across / D_along
    horn_type: str = "conical"          # smooth-wall feed: "conical" (TE11) or "dual_mode" (Potter TE11 + TM11, Milligan Sec. 7-9)
    feed_model: str = "analytic"        # feed patterns: "analytic" (aperture model) or "mode_matching" (horn_mm, slower)
    sub_diffraction: str = "table"      # offset duals: "table" (Milligan Table 8-4) or "po" (po_dual.sub_diffraction_db, final evaluation)
    horn_tapers_db: List[float] = field(default_factory=lambda: [10.0, 14.0, 18.0, 22.0])
    horn_theta0_deg: Optional[List[float]] = None    # feed half-angles searched; None: HORN_THETA0_DEFAULT by antenna
    horn_S: List[float] = field(default_factory=lambda: [0.08, 0.12, 0.20])
    surface_rms_main_m: float = 0.5e-3
    surface_rms_sub_m: float = 0.3e-3
    surface_rms_is_normal: bool = False  # True: tolerances are normal to the surface (Table 8-7), else path length (Table 8-6)
    # offset duals: deterministic main-dish deformation applied in the field (surface_map.py, report/SURFACE_MAPS.md);
    # surface_rms_main_m is then the residual random (small-scale) part only
    main_surface_map: Optional[str] = None           # CSV x_m,y_m,normal_mm (antenna frame, + away from the focus)
    main_surface_zernike: Optional[dict] = None      # {mode: rms_mm}, rms-normalised on the projected aperture
    strut_count: int = 3                # centre-fed designs: struts from the main rim to the sub rim (Sec. 8-14)
    strut_diameter_m: float = 0.010     # round struts
    strut_loss_db: Optional[float] = None            # override the Sec. 8-14 strut calculation (dB)
    sub_rim_extensions_lambda: List[float] = field(default_factory=lambda: [0.0, 1.0, 2.0])  # Cassegrain rim extension trials (Sec. 8-13.2)
    horn_ohmic_db: float = 0.03
    # sub-reflector setting search per case: "coarse" (the designer's grid, unchanged), "refine" (pattern search
    # from the coarse best), "dense" (fine scan, then refine) or "global" (Sobol sample + seeds, local polish on a
    # smooth form of the objective; search.global_search)
    settings_search: str = "coarse"
    # robust focus settings (SETTINGS_OBJECTIVES above). "robust" / "margin" also set each case's operating power to
    # the robust operating power (rows gain margin_dB, least_source_W, robust_ok); they need settings_search
    # "refine" or "dense" for the types with focus axes. "rank" keeps today's results exactly.
    settings_objective: str = "rank"
    robust_delta_db: float = 0.25        # common level error (dB, +-) the robust operating power must absorb
    # physics options (None: the automatic choice, i.e. no change)
    horn_input_radius_m: Optional[float] = None      # horn input (throat) guide RADIUS (m); WC175 is 44.418 mm DIAMETER -> 0.022209
    main_f_over_d: Optional[float] = None            # centre-fed duals: main-dish focal length / diameter
    sub_diameter_m: Optional[float] = None           # centre-fed duals: sub-reflector diameter (m)
    workers: int = 1                    # parallel processes for the search

    def __post_init__(self):
        if self.rectenna_shape is None:
            self.rectenna_shape = "panels" if self.geometry == "slant" else "square"
        if self.rectenna_shape == "panels" and self.rectenna_panels is None and self.rectenna_preset in panels_mod.PRESETS:
            self.rectenna_panels = panels_mod.preset(self.rectenna_preset)

    @property
    def heading_deg(self):
        """Rectenna heading used by the slant cases (panels: from rectenna_orientation)."""
        if self.rectenna_shape == "panels":
            return panels_mod.heading_deg(self.rectenna_orientation, self.rectenna_heading_deg)
        return self.rectenna_heading_deg

    def validate(self):
        """Check every input (finite, in range, bounded list lengths) and normalise it (sort the slant lists, derive
        distances_m, fill the horn range, panel and heading defaults). Raises ValueError; returns self.

        The check_* methods only read the spec; the _normalise_* methods only write it. They run in the order below
        because later checks read what earlier normalisation derived (distances_m)."""
        self._check_numbers()
        self._check_choices()
        self._check_slant()
        self._normalise_slant()
        self._normalise_horn_defaults()
        self._check_horn_ranges()
        self._check_distances_and_dishes()
        self._check_rectenna()
        self._check_misc()
        self._check_multipath()
        self._check_surface_map()
        self._normalise_panels()
        self.distances_m = sorted(float(d) for d in self.distances_m)
        return self

    def _check_numbers(self):
        """Antenna type, finite numbers, positive / non-negative limits and list lengths."""
        if self.antenna not in ANTENNAS:
            raise ValueError("antenna must be one of %s" % (ANTENNAS,))
        for k in FINITE_SCALARS:
            if not _is_num(getattr(self, k)):
                raise ValueError("%s must be a finite number" % k)
        for k in FINITE_OR_NULL:
            v = getattr(self, k)
            if v is not None and not _is_num(v):
                raise ValueError("%s must be a finite number or null" % k)
        for k in ("max_length_m", "max_height_m", "horn_input_radius_m", "main_f_over_d", "sub_diameter_m"):
            if getattr(self, k) is not None and not getattr(self, k) > 0:
                raise ValueError("%s must be > 0" % k)
        for k in ("min_feed_clearance_m", "min_sub_clearance_m"):
            if getattr(self, k) is not None and getattr(self, k) < 0:
                raise ValueError("%s must be >= 0" % k)
        for k, n in LIST_LIMITS.items():
            v = getattr(self, k)
            if v is None:
                continue
            if not isinstance(v, (list, tuple)) or len(v) > n or not all(_is_num(x) for x in v):
                raise ValueError("%s must be a list of at most %d finite numbers" % (k, n))

    def _check_choices(self):
        """Power, sizing objective, coverage, frequency and the enumerated options."""
        if not (0 < self.power_w <= 1e9):
            raise ValueError("power_w must be in (0, 1e9] W")
        if self.sizing_objective not in OBJECTIVES:
            raise ValueError("sizing_objective must be one of %s" % (OBJECTIVES,))
        if not (0 < self.coverage_target_pct <= 100):
            raise ValueError("coverage_target_pct must be in (0, 100]")
        if self.power_tolerance_pct < 0:
            raise ValueError("power_tolerance_pct must be >= 0")
        if self.sub_diffraction not in ("table", "po"):
            raise ValueError("sub_diffraction must be table or po")
        if self.feed_model not in ("analytic", "mode_matching"):
            raise ValueError("feed_model must be analytic or mode_matching")
        if self.coverage_shortfall_penalty_pct is not None and self.coverage_shortfall_penalty_pct < 0:
            raise ValueError("coverage_shortfall_penalty_pct must be >= 0 (or null for a hard target)")
        if not (1e8 <= self.freq_hz <= 3e11):
            raise ValueError("freq_hz must be 100 MHz - 300 GHz")
        if self.geometry not in GEOMETRIES:
            raise ValueError("geometry must be one of %s" % (GEOMETRIES,))
        if self.settings_search not in SETTINGS_SEARCHES:
            raise ValueError("settings_search must be one of %s" % (SETTINGS_SEARCHES,))
        if self.settings_objective not in SETTINGS_OBJECTIVES:
            raise ValueError("settings_objective must be one of %s" % (SETTINGS_OBJECTIVES,))
        if not (isinstance(self.robust_delta_db, (int, float)) and math.isfinite(self.robust_delta_db)
                and 0 <= self.robust_delta_db <= 3):
            raise ValueError("robust_delta_db must be 0-3 dB")
        if self.repoint_max_m is not None:
            if not (isinstance(self.repoint_max_m, (int, float)) and 0 < self.repoint_max_m <= 2000):
                raise ValueError("repoint_max_m must be 0-2000 m (or null for no re-pointing)")
            if self.settings_search != "global":
                raise ValueError("repoint_max_m needs settings_search 'global' (the aim is a third search axis)")
        if self.horn_optimiser not in HORN_OPTIMISERS:
            raise ValueError("horn_optimiser must be one of %s" % (HORN_OPTIMISERS,))
        if not (isinstance(self.horn_opt_budget, int) and 4 <= self.horn_opt_budget <= 1000):
            raise ValueError("horn_opt_budget must be an integer 4-1000")
        if self.settings_objective != "rank" and self.settings_search == "coarse":
            raise ValueError("settings_objective '%s' needs settings_search 'refine', 'dense' or 'global' (the robust valley is "
                             "narrower than the coarse sub-move grid)" % self.settings_objective)
        if self.settings_search != "coarse" and self.sizing_objective == "coverage" and self.power_w >= 1e6:
            # The coverage objective ranks settings by in-band share at ANY horn power up to power_w (then rectenna
            # power), not by power. With an effectively unlimited power_w a fine search finds strongly defocused
            # settings that hold 100 % in band at megawatts (35 m Cassegrain, 15 km 20 deg: 197 mm, 4.7 MW against
            # 0.16 MW coarse; validation/REGULAR_GREGORIAN.md). Least source power is sizing_objective "min_power".
            warnings.warn("settings_search '%s' with sizing_objective 'coverage' and power_w %.3g W maximises the "
                          "in-band share at any power up to power_w and can pick settings that need megawatts; use "
                          "sizing_objective 'min_power' for least source power" % (self.settings_search, self.power_w),
                          stacklevel=3)

    def _check_slant(self):
        """The slant envelope (ranges x angles x headings) or the altitudes x ground offsets of the slant geometry."""
        if self.envelope:
            if self.geometry != "slant":
                raise ValueError("slant_ranges_m / slant_angles_deg / rectenna_headings_deg need geometry 'slant'")
            if self.altitudes_m or self.ground_offsets_m:
                raise ValueError("give either the envelope (slant_ranges_m x slant_angles_deg) or altitudes_m x "
                                 "ground_offsets_m, not both")
            if not self.slant_ranges_m or not self.slant_angles_deg:
                raise ValueError("the slant envelope needs both slant_ranges_m and slant_angles_deg")
            if self.rectenna_headings_deg is not None and not self.rectenna_headings_deg:
                raise ValueError("rectenna_headings_deg must not be empty (null: the single rectenna heading)")
            if not all(0 < R <= MAX_DISTANCE_M for R in self.slant_ranges_m):
                raise ValueError("slant_ranges_m must be in (0, %g km]" % (MAX_DISTANCE_M / 1e3))
            if not all(0 <= a <= 89 for a in self.slant_angles_deg):
                raise ValueError("slant_angles_deg must be 0-89 deg from vertical (above 89 is grazing)")
            if not all(-360 <= a <= 360 for a in self.rectenna_headings_deg or []):
                raise ValueError("rectenna_headings_deg must be in [-360, 360] deg")
        elif self.geometry == "slant":
            if not self.altitudes_m or not self.ground_offsets_m:
                raise ValueError("slant geometry needs altitudes_m and ground_offsets_m")
            if min(self.altitudes_m) - self.site_altitude_m <= 0 or min(self.ground_offsets_m) < 0:
                raise ValueError("altitudes must be above the transmitter (site_altitude_m) and ground offsets >= 0")
            if len(self.altitudes_m) * len(self.ground_offsets_m) > MAX_CASES:
                raise ValueError("at most %d altitude x offset cases" % MAX_CASES)
        else:
            return
        if self.element_cos_exponent < 0 or self.atmos_zenith_loss_db < 0:
            raise ValueError("element_cos_exponent and atmos_zenith_loss_db must be >= 0")
        if not self.envelope and any(math.atan2(x, h - self.site_altitude_m) > math.radians(89.0)
                                     for h in self.altitudes_m for x in self.ground_offsets_m):
            raise ValueError("slant incidence above 89 deg (grazing): reduce the ground offset or raise the altitude")

    def _normalise_slant(self):
        """Sort the slant lists and derive distances_m from the cases (slant geometry only)."""
        if self.envelope:
            for k in ("slant_ranges_m", "slant_angles_deg", "rectenna_headings_deg"):
                if getattr(self, k) is not None:
                    setattr(self, k, sorted(float(v) for v in getattr(self, k)))
        elif self.geometry == "slant":
            self.altitudes_m = sorted(float(v) for v in self.altitudes_m)
            self.ground_offsets_m = sorted(float(v) for v in self.ground_offsets_m)
        else:
            return
        self.distances_m = sorted({round(c.R, 6) for c in self.cases()})

    def _normalise_horn_defaults(self):
        """Horn half-angle range: the antenna type's default when not given."""
        if self.horn_theta0_deg is None:
            self.horn_theta0_deg = list(HORN_THETA0_DEFAULT.get(self.antenna, HORN_THETA0_DEFAULT["default"]))

    def _check_horn_ranges(self):
        for k in ("horn_tapers_db", "horn_theta0_deg", "horn_S"):
            if not getattr(self, k):
                raise ValueError("%s must not be empty" % k)
        if not (all(3 <= t <= 30 for t in self.horn_tapers_db) and all(10 <= t <= 70 for t in self.horn_theta0_deg)
                and all(0 < t <= 0.4 for t in self.horn_S)):
            raise ValueError("horn search ranges: taper 3-30 dB, half-angle 10-70 deg, S in (0, 0.4]")

    def _check_distances_and_dishes(self):
        if not self.distances_m or min(self.distances_m) <= 0 or max(self.distances_m) > MAX_DISTANCE_M:
            raise ValueError("distances_m must be a non-empty list of positive distances (<= %g km)" % (MAX_DISTANCE_M / 1e3))
        for D in ([self.dish_diameter_m] if self.dish_diameter_m else []) + list(self.dish_candidates_m or []):
            if not (0.05 <= D <= MAX_DISH_M):
                raise ValueError("dish diameters must be 0.05-%g m" % MAX_DISH_M)

    def _check_rectenna(self):
        if not (0 < self.rectenna_side_m <= 100) or (self.rectenna_height_m is not None and not (0 < self.rectenna_height_m <= 100)):
            raise ValueError("rectenna dimensions must be in (0, 100] m")
        if self.rectenna_shape == "rectangle":
            if not self.rectenna_height_m:
                raise ValueError("a rectangle rectenna needs rectenna_height_m > 0")
            ar = max(self.rectenna_side_m, self.rectenna_height_m) / min(self.rectenna_side_m, self.rectenna_height_m)
            if ar > MAX_ASPECT:
                raise ValueError("rectangle aspect ratio must be <= %g (got %.1f)" % (MAX_ASPECT, ar))

    def _check_misc(self):
        """Struts, workers, loss inputs, band, rectenna shape / panels, fan-beam aspects, flags, ground, polarisation."""
        if not isinstance(self.strut_count, int) or isinstance(self.strut_count, bool) or not (0 <= self.strut_count <= 12):
            raise ValueError("strut_count must be an integer 0-12")
        if not isinstance(self.workers, int) or isinstance(self.workers, bool) or self.workers < 1:
            raise ValueError("workers must be an integer >= 1")
        if min(self.surface_rms_main_m, self.surface_rms_sub_m, self.strut_diameter_m, self.horn_ohmic_db,
               self.coverage_tolerance_pct) < 0:
            raise ValueError("loss, tolerance and rms inputs must be >= 0")
        if not (0 < self.s_lo < self.s_hi):
            raise ValueError("need 0 < s_lo < s_hi")
        if self.rectenna_shape not in RECTENNA_SHAPES:
            raise ValueError("rectenna_shape must be one of %s" % (RECTENNA_SHAPES,))
        if self.rectenna_shape == "panels":
            if self.geometry != "slant":
                raise ValueError("the panel rectenna applies to the altitude + ground offset (slant) geometry only")
            if self.rectenna_orientation not in panels_mod.ORIENTATIONS:
                raise ValueError("rectenna_orientation must be one of %s" % (panels_mod.ORIENTATIONS,))
            if self.rectenna_cell_m is not None and not (_is_num(self.rectenna_cell_m) and 0.005 <= self.rectenna_cell_m <= 1.0):
                raise ValueError("rectenna_cell_m must be 0.005-1 m or null")
        if self.line_loss_db < 0:
            raise ValueError("line_loss_db must be >= 0")
        if not self.fanbeam_aspects or not all(1.0 <= a <= 10.0 for a in self.fanbeam_aspects):
            raise ValueError("fanbeam_aspects must be 1-10 (aperture long / short dimension)")
        for k in ("multipath", "horn_search", "surface_rms_is_normal", "fixed_focus", "fixed_feed"):
            if not isinstance(getattr(self, k), bool):
                raise ValueError("%s must be true or false" % k)
        if not isinstance(self.ground_type, str) or (self.ground_type not in GROUNDS and self.ground_type != "custom"):
            raise ValueError("ground_type must be one of %s or custom" % (tuple(GROUNDS),))
        if self.vertical_axis not in ("x", "y"):
            raise ValueError("vertical_axis must be x or y")
        if self.horn_type not in ("conical", "dual_mode"):
            raise ValueError("horn_type must be conical or dual_mode")
        if self.rectenna_polarization not in POLARISATIONS:
            raise ValueError("rectenna_polarization must be one of %s" % (POLARISATIONS,))

    def _check_multipath(self):
        """Ground reflection (range geometry only): heights, ground constants, ranges above the height difference."""
        if not self.multipath:
            return
        if self.geometry == "slant":
            raise ValueError("multipath (ground reflection) applies to the range geometry (a ground-level link) only")
        if not (0 < self.tx_height_m <= 1000 and 0 < self.rectenna_centre_height_m <= 1000):
            raise ValueError("antenna and rectenna heights must be in (0, 1000] m")
        if not (1 <= self.ground_eps_r <= 200 and 0 <= self.ground_sigma <= 100):
            raise ValueError("ground_eps_r must be 1-200 and ground_sigma 0-100 S/m")
        half = 0.5 * (self.rectenna_side_m if self.vertical_axis == "x" or self.rectenna_shape != "rectangle"
                      else self.rectenna_height_m)
        if self.distances_m and min(self.distances_m) <= abs(self.rectenna_centre_height_m - self.tx_height_m):
            raise ValueError("each range must exceed the height difference between the antenna and the rectenna")
        if self.rectenna_centre_height_m <= half:
            raise ValueError("the rectenna (half-size %.3g m along the vertical) must be above the ground: "
                             "raise rectenna_centre_height_m" % half)

    def _check_surface_map(self):
        """The main-reflector surface map / Zernike inputs (offset Gregorian and Cassegrain only)."""
        if self.main_surface_map is None and self.main_surface_zernike is None:
            return
        from . import surface_map
        if self.antenna not in ("offset_gregorian", "offset_cassegrain"):
            raise ValueError("main_surface_map / main_surface_zernike apply to offset_gregorian and offset_cassegrain only")
        if self.main_surface_map is not None:
            if not isinstance(self.main_surface_map, str) or not self.main_surface_map:
                raise ValueError("main_surface_map must be a CSV file path or null")
            try:
                surface_map.read_csv(self.main_surface_map)
            except OSError as exc:
                raise ValueError("main_surface_map: %s" % exc)
        if self.main_surface_zernike is not None:
            surface_map.check_zernike(self.main_surface_zernike)

    def _normalise_panels(self):
        """The panel rectenna: the preset when no panels are given, then the panel list in canonical form."""
        if self.rectenna_shape == "panels":
            if self.rectenna_panels is None:
                self.rectenna_panels = panels_mod.preset(self.rectenna_preset)
            self.rectenna_panels = panels_mod.normalise(self.rectenna_panels)

    @property
    def ground(self):
        """(eps_r, sigma) of the ground for multipath."""
        return GROUNDS.get(self.ground_type, (self.ground_eps_r, self.ground_sigma))

    def case_at(self, R):
        """A range-geometry case at range R with this spec's rectenna polarisation and ground reflection."""
        lin = self.rectenna_polarization.startswith("linear")
        if not self.multipath:
            return Case(R=float(R), factor=0.5 if lin else 1.0, pol=self.rectenna_polarization)
        er, sg = self.ground
        return Case(R=float(R), factor=0.5 if lin else 1.0, pol=self.rectenna_polarization,
                    mp=dict(hT=self.tx_height_m, hR=self.rectenna_centre_height_m, eps_r=er, sigma=sg,
                            axis=self.vertical_axis))

    @property
    def envelope(self):
        """True when any slant envelope list is set (validate() then requires geometry 'slant' and both
        slant_ranges_m and slant_angles_deg)."""
        return any(v is not None for v in (self.slant_ranges_m, self.slant_angles_deg, self.rectenna_headings_deg))

    def _slant_case(self, h, x, phi, envelope=False):
        """The slant case of a level rectenna at altitude h, horizontal distance x, heading phi (rad)."""
        dh = h - self.site_altitude_m
        R = math.hypot(dh, x)
        psi = math.atan2(x, dh)
        c = math.cos(psi)
        factor = c ** (1 + self.element_cos_exponent) * 10 ** (-self.atmos_zenith_loss_db / (10 * c))
        if self.rectenna_polarization.startswith("linear"):
            factor *= 0.5                       # a linear element captures half of the CP beam
        return Case(R=R, altitude=h, offset=x, psi=psi, phi=phi, factor=factor, height=dh,
                    pol=self.rectenna_polarization, envelope=envelope)

    def cases(self):
        """The operating cases (see Case), in order: distances (range geometry); altitude-major altitude x offset
        pairs (slant geometry); or, for the slant envelope, range-major, then angle, then heading (each ascending).

        An envelope case is the altitudes x offsets case at altitude site + R cos psi, offset R sin psi (the
        construction of validation/slant_dense_scan.py), so R, psi and factor come from the same formulas."""
        if self.geometry != "slant":
            return [self.case_at(d) for d in sorted(self.distances_m)]
        if self.envelope:
            headings = self.rectenna_headings_deg if self.rectenna_headings_deg is not None else [self.heading_deg]
            out = []
            for R in sorted(self.slant_ranges_m):
                for a in sorted(self.slant_angles_deg):
                    h = self.site_altitude_m + R * math.cos(math.radians(a))
                    x = R * math.sin(math.radians(a))
                    out += [self._slant_case(h, x, math.radians(p), envelope=True) for p in sorted(headings)]
            return out
        phi = math.radians(self.heading_deg)
        return [self._slant_case(h, x, phi) for h in sorted(self.altitudes_m) for x in sorted(self.ground_offsets_m)]

    @property
    def inband_target(self):
        """Required in-band fraction per range for the min_power objective, else None."""
        return self.coverage_target_pct / 100.0 if self.sizing_objective == "min_power" else None

    @property
    def line_factor(self):
        """Linear feed-line loss factor: source W = horn W x line_factor."""
        return 10 ** (self.line_loss_db / 10)

    @property
    def p_horn_max(self):
        return self.power_w * 10 ** (-self.line_loss_db / 10)

    def to_dict(self):
        return asdict(self)
