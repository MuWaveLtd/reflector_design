"""Model pieces of beamdesign.tracking against closed-form theory."""
import math
import numpy as np
from reflector_design.beamdesign import tracking as tk


def test_type2_steady_error_to_constant_acceleration():
    dt, wn, alpha = 1e-3, 2 * math.pi * 0.5, 1e-3            # rad/s^2
    t = np.arange(0, 30, dt)
    _, e = tk.simulate(0.5 * alpha * t * t, dt, wn)
    assert abs(e[-1] / tk.accel_error(alpha, wn) - 1) < 0.01
    _, e = tk.simulate(0.5 * alpha * t * t, dt, wn, wr=10 * wn)  # a finite rate loop keeps type 2 (same Ka)
    assert abs(e[-1] / tk.accel_error(alpha, wn) - 1) < 0.02


def test_type2_tracks_ramp_with_zero_error_and_ff_removes_lag():
    dt, wn = 1e-3, 2 * math.pi * 0.3
    t = np.arange(0, 40, dt)
    _, e = tk.simulate(0.01 * t, dt, wn)
    assert abs(e[-1]) < 1e-6
    ref = 1e-3 * np.sin(2 * math.pi * 0.05 * t)
    _, e0 = tk.simulate(ref, dt, wn)
    _, e1 = tk.simulate(ref, dt, wn, rate_ff=np.gradient(ref, dt))
    assert np.abs(e1[5000:]).max() < 0.05 * np.abs(e0[5000:]).max()


def test_rate_limit_caps_the_axis_rate():
    dt = 1e-3
    t = np.arange(0, 10, dt)
    th, _ = tk.simulate(0.1 * t, dt, 2 * math.pi, rate_max=0.05)
    assert np.diff(th).max() / dt <= 0.05 + 1e-9


def test_frequency_domain_matches_time_domain():
    """|S| of the loop at 0.2 Hz vs the simulated steady sinusoidal error."""
    dt, wn, f0 = 1e-3, 2 * math.pi * 0.3, 0.2
    t = np.arange(0, 60, dt)
    _, e = tk.simulate(np.sin(2 * math.pi * f0 * t), dt, wn, wr=8 * wn)
    S, _ = tk.sensitivity(tk.loop_gain(np.array([f0]), wn, wr=8 * wn))
    assert abs(np.abs(e[-20000:]).max() / abs(S[0]) - 1) < 0.02


def test_phase_margin_no_delay_and_delay_limit():
    # ideal type-2 PI loop, zeta 0.707: crossover where |L| = 1, PM = atan(2 zeta wc / wn) ... check against direct
    wn = 1.0
    w = np.logspace(-3, 3, 200001)
    L = (2 * 0.707 * wn * 1j * w + wn * wn) / (1j * w) ** 2
    wc = w[np.argmax(np.abs(L) < 1)]
    assert abs(tk.phase_margin_deg(wn) - math.degrees(math.atan(2 * 0.707 * wc / wn))) < 0.2
    # a pure delay costs wc * tau of phase
    tau = 0.1
    assert abs(tk.phase_margin_deg(wn, delay=tau) - (tk.phase_margin_deg(wn) - math.degrees(wc * tau))) < 0.3
    wmax = tk.max_wn_for_delay(tau, 45.0)
    assert abs(tk.phase_margin_deg(wmax, delay=tau) - 45.0) < 0.5


def test_gauss_markov_rms_and_psd():
    rng = np.random.default_rng(0)
    x = tk.gauss_markov(rng, 400000, 0.05, 2.0, 5.0)
    assert abs(x.std() / 2.0 - 1) < 0.05
    f = np.linspace(0, 50, 200001)
    assert abs(tk.rms(f, tk.gm_psd(f, 2.0, 5.0)) / 2.0 - 1) < 0.01
    assert abs(tk.rms(f, tk.gm_psd(f, 2.0, 5.0, order=2)) / 2.0 - 1) < 0.001
    y = tk.gauss_markov(rng, 400000, 0.05, 2.0, 5.0, order=2)        # the cascade's spectrum has the order-2 shape
    fy = np.fft.rfftfreq(len(y), 0.05)
    P = np.abs(np.fft.rfft(y)) ** 2
    lo, hi = P[(fy > 0.005) & (fy < 0.01)].mean(), P[(fy > 0.1) & (fy < 0.2)].mean()
    th = tk.gm_psd(np.array([0.0075, 0.15]), 1.0, 5.0, order=2)
    assert 0.5 < (lo / hi) / (th[0] / th[1]) < 2.0


def test_von_karman_integrates_to_variance():
    f = np.logspace(-6, 3, 200001)
    assert abs(tk.rms(f, tk.von_karman_u(f, 10.0, 1.5)) / 1.5 - 1) < 0.01


def test_wind_torque_matches_tolerances_report():
    assert abs(tk.wind_torque(10.0) / 0.54e6 - 1) < 0.02      # report/TOLERANCES.md sec. 7


def test_monopulse_noise_formula():
    th3, cn0, km, Bn = math.radians(2.0), 60.0, 1.6, 10.0
    sigma = math.sqrt(tk.monopulse_noise_psd(th3, cn0, km) * Bn)
    assert abs(sigma - th3 / (km * math.sqrt(2 * 10 ** (cn0 / 10) / Bn))) < 1e-15


def test_orbit_geometry_and_axis_rates():
    dt = 0.1
    t = np.arange(0, 200, dt)
    p = tk.orbit(t, 16764.0, 60.0, 2000.0)
    u, R = tk.look(p)
    assert abs(R[0] - 15592.8) < 1.0                         # the 55 kft case range
    az, el = tk.axis_angles(u, "azel")
    assert abs(abs(np.median(tk.derivs(az, dt)[0])) - 60.0 / 2000.0) < 1e-6     # az rate = v / r, independent of el
    X, Y = tk.axis_angles(u, "xy")
    sky = np.hypot(tk.derivs(X, dt)[0] * np.cos(Y), tk.derivs(Y, dt)[0])[5:-5]
    assert np.allclose(sky, 60.0 / R[0], rtol=1e-3)           # X-Y axis rates ~ the LOS rate v / R over the zenith
    assert np.allclose(np.hypot(tk.derivs(az, dt)[0] * np.cos(el), tk.derivs(el, dt)[0])[5:-5], 60.0 / R[0], rtol=1e-3)
    assert abs(tk.bank_deg(60.0, 2000.0) - 10.4) < 0.1


def test_budget_fine_loop_removes_bias_and_slow_errors():
    f = np.logspace(-4, 2, 4000)
    psd = {"slow": tk.gm_psd(f, 1e-4, 100.0)}
    ol = tk.budget(f, psd, {"model": 1e-4})
    cl = tk.budget(f, psd, {"model": 1e-4}, fine=dict(wn=2 * math.pi * 1.0, delay=0.02), sensor_bias=2e-5)
    assert abs(ol["slow"] - 1e-4) < 3e-6 and cl["slow"] < 0.05 * ol["slow"] and cl["model"] == 0.0
    assert tk.total(cl) < 3e-5
