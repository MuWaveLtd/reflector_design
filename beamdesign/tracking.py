"""Tracking and pointing-error model for the Phase 3 power beam: a ground dish (site at 1300 m) beaming to a level
wing rectenna on an aircraft orbiting at 55-75 kft. Pure numpy; the RF parts that need the reflector model (sub
fine steering, rectenna-sensed beam position) are in validation/tracking_study.py.

Pieces (each a small function, combined by `budget`):
  trajectory    a level circular orbit (radius r, speed v) about a centre offset from the site, plus a Gauss-Markov
                lateral deviation (turbulence, autopilot); look angles, LOS rate and the axis angles of an az-el or
                an X-Y mount (the az-el keyhole is at the zenith, where this link works: az rate = v / r)
  servo         a type-2 position loop (PI on a rate loop of bandwidth wr, rate and acceleration limits), time
                domain (`simulate`) and frequency domain (`mount_loop`); steady error to a constant acceleration
                alpha is alpha / Ki = alpha / wn^2 (the acceleration error constant Ka = Ki)
  wind          a gust torque PSD: linearised drag torque 2 Tbar u / U, von Karman gust spectrum, Davenport-form
                aerodynamic admittance for the dish size; into the mount servo (rigid body, seen by the encoders)
                and into the structure (a compliance with one mode f_s, not seen by the encoders)
  fine loop     a type-2 loop with a pure delay (sensor + link + processing latency) closed on an RF error sensor
                (pilot-beacon monopulse or the rectenna's own panel powers) and acting through the sub-reflector;
                residual = |S|^2 x (everything the mount leaves) + |T|^2 x (sensor noise)
  sensors       monopulse angle noise theta3 / (km sqrt(2 C/N0 / Bn)) (Barton; Skolnik, Radar Handbook ch. 9);
                beacon C/N0 from EIRP, range and the tracking antenna; GNSS/INS knowledge as an angle at range R

Units SI, angles in rad unless a name ends in _deg. PSDs are one-sided (integral over 0..inf = variance).
"""
import math
import numpy as np

from . import em

G0 = 9.80665
K_B_DBW = -228.6                                         # Boltzmann constant, dBW/(K Hz)


# ---------------------------------------------------------------- trajectory
def orbit(t, alt_m, v, radius_m=2000.0, site_alt_m=1300.0, centre_en=(0.0, 0.0), phase=0.0):
    """ENU position (m) from the site of an aircraft on a level circle (counter-clockwise), shape (len(t), 3)."""
    a = phase + v / radius_m * np.asarray(t, float)
    return np.stack([centre_en[0] + radius_m * np.cos(a), centre_en[1] + radius_m * np.sin(a),
                     np.full_like(a, alt_m - site_alt_m)], -1)


def bank_deg(v, radius_m):
    """Coordinated-turn bank angle of the orbit, tan(phi) = v^2 / (g r)."""
    return math.degrees(math.atan(v * v / (G0 * radius_m)))


def gauss_markov(rng, n, dt, sigma, tau, order=1):
    """Gauss-Markov sequence, stationary rms sigma, correlation time tau. order 1: exact discretisation, one-sided PSD
    4 sigma^2 tau / (1 + (2 pi f tau)^2) (white velocity: fine for a sensor error, too rough for an aircraft path).
    order 2: two such filters in cascade, PSD 8 sigma^2 tau / (1 + (2 pi f tau)^2)^2 (white acceleration)."""
    a = math.exp(-dt / tau)
    w = rng.standard_normal(n) * sigma * math.sqrt(1 - a * a)
    x = np.empty(n)
    x[0] = sigma * rng.standard_normal()
    for i in range(1, n):
        x[i] = a * x[i - 1] + w[i]
    if order == 1:
        return x
    y = np.empty(n)
    y[0] = x[0]
    for i in range(1, n):
        y[i] = a * y[i - 1] + (1 - a) * x[i]
    return y * sigma / y.std()       # shortcut: rescaled to the sample rms; exact only for n*dt >> tau


def gm_psd(f, sigma, tau, order=1):
    r = 1 + (2 * np.pi * np.asarray(f) * tau) ** 2
    return 4 * sigma ** 2 * tau / r if order == 1 else 8 * sigma ** 2 * tau / (r * r)


def look(p):
    """Unit line-of-sight vectors and ranges for ENU positions p (..., 3)."""
    p = np.asarray(p, float)
    R = np.linalg.norm(p, axis=-1)
    return p / R[..., None], R


def axis_angles(u, mount="azel"):
    """Mount axis angles (rad) for LOS unit vectors u (..., 3) = (east, north, up).
    azel: (az from north to east, el). xy: X about the north-south axis (lower), Y about the tilted east-west axis
    (upper); the X-Y keyhole is at the horizon, so it is singularity-free over the zenith."""
    e, n, z = u[..., 0], u[..., 1], u[..., 2]
    if mount == "azel":
        return np.arctan2(e, n), np.arcsin(np.clip(z, -1, 1))
    if mount == "xy":
        return np.arctan2(e, z), np.arcsin(np.clip(n, -1, 1))
    raise ValueError(mount)


def derivs(x, dt):
    """First and second time derivatives by central differences (angles unwrapped)."""
    x = np.unwrap(np.asarray(x, float))
    d1 = np.gradient(x, dt)
    return d1, np.gradient(d1, dt)


# ---------------------------------------------------------------- servo
def type2_gains(wn, zeta=0.707):
    """(Kp, Ki) of the PI position loop: closed-loop s^2 + Kp s + Ki (ideal rate loop), Ka = Ki = wn^2."""
    return 2 * zeta * wn, wn * wn


def simulate(ref, dt, wn, zeta=0.707, wr=None, rate_ff=None, rate_max=math.inf, acc_max=math.inf,
             torque=None, J=None, meas=None, w0=None):
    """Time-domain type-2 position loop: rate command wc = Kp e + Ki int(e) + rate_ff; the axis follows wc through a
    first-order rate loop of bandwidth wr (rad/s; None = ideal), clipped at acc_max and rate_max; a disturbance
    torque (N m) on inertia J enters the rate loop. `meas` adds sensor noise to the measured position; w0 is the
    initial axis rate (default: the feed-forward's, else 0), so a run can start on track.
    Returns (theta, error = ref - theta) arrays."""
    ref = np.asarray(ref, float)
    n = len(ref)
    Kp, Ki = type2_gains(wn, zeta)
    th, I = ref[0], 0.0
    w = w0 if w0 is not None else (0.0 if rate_ff is None else rate_ff[0])
    if rate_ff is None and w0:
        I = w0 / Ki                       # integrator pre-loaded so the loop starts in steady tracking
    out = np.empty(n)
    for i in range(n):
        out[i] = th
        e = ref[i] - th - (0.0 if meas is None else meas[i])
        I += e * dt
        wc = Kp * e + Ki * I + (0.0 if rate_ff is None else rate_ff[i])
        acc = (wc - w) / dt if wr is None else wr * (wc - w)
        if torque is not None:
            acc += torque[i] / J
        acc = max(-acc_max, min(acc_max, acc))
        w = max(-rate_max, min(rate_max, w + acc * dt))
        th += w * dt
    return out, ref - out


def accel_error(alpha, wn):
    """Steady error of a type-2 loop to a constant acceleration alpha (rad/s^2): alpha / Ka, Ka = wn^2."""
    return alpha / (wn * wn)


def loop_gain(f, wn, zeta=0.707, wr=None, delay=0.0):
    """Open-loop gain L(j 2 pi f) = (Kp s + Ki) / s^2 x wr / (s + wr) x exp(-s delay)."""
    s = 2j * np.pi * np.asarray(f, float)
    Kp, Ki = type2_gains(wn, zeta)
    L = (Kp * s + Ki) / (s * s) * np.exp(-s * delay)
    return L if wr is None else L * wr / (s + wr)


def sensitivity(L):
    """(S, T): error and noise transfer functions of a unity-feedback loop."""
    return 1 / (1 + L), L / (1 + L)


def phase_margin_deg(wn, zeta=0.707, wr=None, delay=0.0):
    """Phase margin (deg) at the gain crossover (|L| falls monotonically, so bisect on it); the phase is taken
    analytically, -180 + atan(Kp w / Ki) - atan(w / wr) - w delay, to avoid branch cuts."""
    Kp, Ki = type2_gains(wn, zeta)
    lo, hi = 1e-6, 1e6
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if abs(loop_gain(mid / (2 * math.pi), wn, zeta, wr, 0.0)) > 1 else (lo, mid)
    w = lo
    ph = math.atan2(Kp * w, Ki) - (0.0 if wr is None else math.atan(w / wr)) - w * delay
    return math.degrees(ph)


def max_wn_for_delay(delay, pm_deg=45.0, zeta=0.707, wr=None):
    """Largest wn (rad/s) whose loop keeps pm_deg of phase margin with the given pure delay (bisection)."""
    lo, hi = 1e-3, 1e3
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if phase_margin_deg(mid, zeta, wr, delay) >= pm_deg else (lo, mid)
    return lo


def mount_torque_tf(f, wn, J, zeta=0.707, wr=None):
    """Axis angle per unit disturbance torque (rad / N m) under the type-2 servo with a rate loop of bandwidth wr:
    theta / Td = s / (J (s^3 + wr s^2 + wr Kp s + wr Ki)); the rate loop is what resists torque (its stiffness
    J wr), the integral term removes the steady part."""
    s = 2j * np.pi * np.asarray(f, float)
    Kp, Ki = type2_gains(wn, zeta)
    wr = 10 * wn if wr is None else wr
    return s / (J * (s ** 3 + wr * s * s + wr * Kp * s + wr * Ki))


def structure_tf(f, K, f_s, zeta_s=0.02):
    """Beam deflection per unit torque (rad / N m) of the reflector/sub support, not seen by the axis encoders:
    one mode at f_s, static compliance 1/K."""
    r = np.asarray(f, float) / f_s
    return 1 / (K * (1 - r * r + 2j * zeta_s * r))


# ---------------------------------------------------------------- wind
def von_karman_u(f, U, sigma_u, L=100.0):
    """One-sided longitudinal gust PSD (m^2/s^2/Hz), von Karman form (ESDU 85020 / EN 1991-1-4 Annex B type)."""
    x = np.asarray(f, float) * L / U
    return 4 * sigma_u ** 2 * (L / U) / (1 + 70.8 * x * x) ** (5 / 6)


def admittance(f, U, D):
    """Aerodynamic admittance chi^2 (Davenport/Vickery form): gusts shorter than the dish do not act coherently."""
    return 1 / (1 + (2 * np.asarray(f, float) * D / U) ** (4 / 3)) ** 2


def wind_torque(U, D=35.0, Cd=1.5, rho=1.07, lever_frac=0.2):
    """Mean wind torque (N m) about an axis, drag 1/2 rho U^2 Cd A at a lever lever_frac D (TOLERANCES.md sec. 7)."""
    return 0.5 * rho * U * U * Cd * math.pi * D * D / 4 * lever_frac * D


def wind_torque_psd(f, U, intensity=0.15, D=35.0, L=100.0, **kw):
    """One-sided gust torque PSD (N^2 m^2 / Hz): T = Tbar (1 + u/U)^2 ~ Tbar (1 + 2u/U), so S_T = (2 Tbar / U)^2
    S_u chi^2."""
    Tb = wind_torque(U, D, **kw)
    return (2 * Tb / U) ** 2 * von_karman_u(f, U, intensity * U, L) * admittance(f, U, D)


# ---------------------------------------------------------------- sensors
def monopulse_noise_psd(theta3, cn0_dbhz, km=1.6):
    """One-sided angle-noise density (rad^2/Hz) of an amplitude monopulse, so that sigma^2 = N Bn:
    sigma = theta3 / (km sqrt(2 C/(N0 Bn))) (Barton; Skolnik ch. 9). km ~ 1.6 normalised slope."""
    return theta3 ** 2 / (2 * km * km * 10 ** (cn0_dbhz / 10))


def cn0_dbhz(eirp_dbw, R, f_hz, G_r_dbi, T_sys_k=300.0, loss_db=3.0):
    """Beacon carrier-to-noise density at the ground tracking receiver."""
    fspl = 20 * math.log10(4 * math.pi * R * f_hz / em.C0)
    return eirp_dbw - fspl + G_r_dbi - K_B_DBW - 10 * math.log10(T_sys_k) - loss_db


def dish_gain_dbi(D, f_hz, eff=0.6):
    return 10 * math.log10(eff * (math.pi * D * f_hz / em.C0) ** 2)


def beamwidth(D, f_hz, k=70.0):
    """-3 dB beamwidth (rad), k lambda / D degrees (about 70 for a tapered dish; Balanis Sec. 15.4)."""
    return math.radians(k * em.C0 / f_hz / D)


def white_psd(sigma, rate_hz):
    """One-sided PSD of white measurement noise of rms sigma per sample at rate_hz (flat to Nyquist)."""
    return 2 * sigma ** 2 / rate_hz


def rms(f, psd):
    return math.sqrt(float(np.trapezoid(psd, f)))


def mount_sensitivity(f, wn, zeta=0.707, wr=None, ff=True):
    """Error per unit command of the mount loop. With rate feed-forward of the command the PI loop only sees what
    the rate loop fails to follow: E / ref = S s / (s + wr) (ideal rate loop: zero)."""
    S, _ = sensitivity(loop_gain(f, wn, zeta, wr))
    if not ff:
        return S
    if wr is None:
        return np.zeros_like(S)
    s = 2j * np.pi * np.asarray(f, float)
    return S * s / (s + wr)


def wind_psds(f, U, intensity, J, wn, K_struct, f_struct, wr=None, zeta_s=0.02):
    """Beam-error PSDs (rad^2/Hz) from gusts: rigid-body servo error (encoder) and structural deflection."""
    Td = wind_torque_psd(f, U, intensity)
    return {"wind gust, servo": np.abs(mount_torque_tf(f, wn, J, wr=wr)) ** 2 * Td,
            "wind gust, structure": np.abs(structure_tf(f, K_struct, f_struct, zeta_s)) ** 2 * Td}


def budget(f, mount_psd, mount_bias=None, fine=None, sensor_psd=0.0, sensor_bias=0.0, unseen=()):
    """Per-axis beam pointing error (rad, 1 sigma) by contribution.
    mount_psd   {name: PSD} of the beam error the mount leaves (servo, structure, telemetry, aircraft)
    mount_bias  {name: rad} slow/static errors of the mount path (pointing model, thermal, mean-wind deflection)
    fine        None (open loop: everything stays) or dict(wn, delay, wr) of the RF fine loop through the sub:
                mount errors pass its sensitivity S (S(0) = 0 removes the biases), the sensor noise passes T
    sensor_psd  angle-noise PSD of the RF sensor; sensor_bias its own static error (passes T(0) = 1)
    unseen      names (of mount_psd or mount_bias) the sensor cannot see, e.g. dish deformation for a separate
                tracking antenna: they stay in the beam unchanged."""
    mount_bias = mount_bias or {}
    if fine is None:
        out = {k: rms(f, v) for k, v in mount_psd.items()}
        out.update(mount_bias)
        return out
    S, T = sensitivity(loop_gain(f, fine["wn"], fine.get("zeta", 0.707), fine.get("wr"), fine.get("delay", 0.0)))
    out = {k: rms(f, v if k in unseen else np.abs(S) ** 2 * v) for k, v in mount_psd.items()}
    out.update({k: (v if k in unseen else 0.0) for k, v in mount_bias.items()})
    out["sensor noise"] = rms(f, np.abs(T) ** 2 * np.broadcast_to(sensor_psd, f.shape))
    out["sensor bias"] = sensor_bias
    return out


def total(parts):
    return math.sqrt(sum(v * v for v in parts.values()))
