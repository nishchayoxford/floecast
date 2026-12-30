"""Independent analytical and numerical checks for the trajectory kernels."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

# Mean Earth radius of the sphere used by the trajectory contract, in metres.
_RADIUS = 6_371_000.0


def _unused(*args):
    raise AssertionError("this model should not sample forcing")


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_stationary_keeps_positions_without_sampling(method):
    from floecast.models import simulate

    lat, lon = simulate(
        "stationary", 1234, [72, 85, -90], [179, 181, 540], [0.4, -0.2],
        _unused, [0, 0.1, 6], method=method, current=_unused,
    )
    assert lat.shape == lon.shape == (3, 3)
    assert lat.dtype == lon.dtype == np.float64
    assert_array_equal(lat, [[72, 85, -90]] * 3)
    assert_array_equal(lon, [[179, -179, -180]] * 3)


@pytest.mark.parametrize(
    ("args", "kwargs", "message"),
    [
        (("unknown", 0, 0, 0, [0, 0], None, [0]), {}, "model"),
        (("stationary", 0, 91, 0, [0, 0], None, [0]), {}, "latitude"),
        (("stationary", 0, 0, 0, [0, 0], None, [1, 2]), {}, "hours"),
        (("stationary", 0, 0, 0, [0, 0], None, [0, 0]), {}, "hours"),
        (("stationary", 0, 0, 0, [0, 0], None, [0]), {"method": "rk45"}, "method"),
        (("stationary", 0, 0, 0, [0, 0], None, [0]), {"max_step_s": 0}, "max_step_s"),
    ],
)
def test_invalid_controls_raise_value_error(args, kwargs, message):
    from floecast.models import simulate

    with pytest.raises(ValueError, match=message):
        simulate(*args, **kwargs)


def _great_circle(lat, lon, bearing, distance):
    """Direct navigation from angular distance and clockwise bearing from north."""
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    delta = distance / _RADIUS
    phi2 = np.arcsin(np.sin(phi) * np.cos(delta)
                     + np.cos(phi) * np.sin(delta) * np.cos(bearing))
    lam2 = lam + np.arctan2(np.sin(bearing) * np.sin(delta) * np.cos(phi),
                            np.cos(delta) - np.sin(phi) * np.sin(phi2))
    return np.rad2deg(phi2), (np.rad2deg(lam2) + 180) % 360 - 180


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_persistence_follows_geodesic_across_dateline(method):
    from floecast.models import simulate

    hours = np.array([0, 1.25, 36, 72])
    uv = np.array([[7, 0], [4, 5], [0, 0]])
    lat0 = [80, -78, 89]
    lon0 = [179.5, -170, -143]
    lat, lon = simulate("persistence", 0, lat0, lon0, uv, _unused, hours,
                        method=method, max_step_s=77, current=_unused)
    bearing = np.arctan2(uv[:, 0], uv[:, 1])
    expected = _great_circle(lat0, lon0, bearing,
                             (hours[:, None] * 3600) * np.linalg.norm(uv, axis=1))
    assert_allclose(lat, expected[0], rtol=0, atol=8e-12)
    assert_allclose(lon, expected[1], rtol=0, atol=8e-12)
    assert lon[1, 0] < -178
    assert lat[-1, 0] < lat[0, 0] - 8  # constant east EN would follow a parallel
    assert_array_equal(lat[:, 2], [89] * len(hours))
    assert_array_equal(lon[:, 2], [-143] * len(hours))


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_empirical_rotates_wind_clockwise_then_adds_current(method):
    from floecast.models import Parameters, simulate

    params = Parameters(wind_factor=[0.02, 0.03], turn_deg=[90, -90])
    lat, lon = simulate("empirical", 0, 76, [15, 25], [5, 9],
                        lambda *_: [8, 0], [0, 0.5], params=params,
                        current=lambda *_: [0, 0.03], method=method, max_step_s=10)
    # East wind turned right is south; the unrotated current is north.
    assert_allclose(lat[-1], 76 + np.rad2deg(1800 * np.array([-0.13, 0.27]) / _RADIUS),
                    rtol=0, atol=2e-11)
    assert_allclose(lon[-1], [15, 25], rtol=0, atol=2e-11)


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_forcing_stages_use_actual_substeps_and_case_times(method):
    from floecast.models import Parameters, simulate

    epochs = np.array([1_570_000_000., 1_570_100_000.])
    seconds = np.array([0, 900, 1350])
    sampled = []

    def wind(t_s, lat, lon):
        assert t_s.shape == lat.shape == lon.shape == (2,)
        sampled.append(t_s - epochs)
        return [1, 0]

    simulate("empirical", epochs, 73, [12, 62], [0, 0], wind,
             seconds / 3600, params=Parameters(turn_deg=0), method=method, max_step_s=400)
    edges = [0, 300, 600, 900, 1125, 1350]
    starts = edges[:-1]
    if method == "euler":
        stages = starts
    else:
        stages = [t for a, b in zip(starts, edges[1:])
                  for t in [a, (a + b) / 2, (a + b) / 2, b]]
    assert_array_equal(sampled, np.column_stack([stages, stages]))


@pytest.mark.parametrize(("method", "min_ratio"), [("euler", 1.8), ("rk4", 13.0)])
def test_spatiotemporal_forcing_converges_at_expected_order(method, min_ratio):
    from floecast.models import Parameters, simulate

    epoch = 1_570_000_000.0
    t_end = 12000.0
    k = 1.7e-5
    offset, lon0 = 20.0, 2.0

    def wind(t_s, lat, lon):
        lon_rate = k * (lon + offset) * (1 + (t_s - epoch) / t_end)
        east = np.deg2rad(lon_rate) * _RADIUS
        return np.stack((east, np.zeros_like(east)), axis=-1)

    exact = (lon0 + offset) * np.exp(1.5 * k * t_end) - offset
    errors = []
    stage_times = []

    def record_wind(t_s, lat, lon):
        stage_times.append(t_s.item() - epoch)
        return wind(t_s, lat, lon)

    for dt in (1200, 600, 300):
        stage_times.clear()
        lat, lon = simulate("empirical", epoch, 0, lon0, [0, 0], record_wind, [0, t_end / 3600],
                            params=Parameters(wind_factor=1, turn_deg=0),
                            max_step_s=dt, method=method)
        assert_array_equal(stage_times[::(1 if method == "euler" else 4)], np.arange(0, t_end, dt))
        assert_array_equal(lat, [[0], [0]])
        errors.append(abs(lon[-1, 0] - exact))
    print(f"{method} forced longitude errors (deg), dt=1200,600,300 s: {errors}")
    assert errors[2] > 1e-12  # not a roundoff-dominated comparison
    for coarse, fine in zip(errors, errors[1:]):
        assert min_ratio < coarse / fine < min_ratio + (0.3 if method == "euler" else 6)


def test_dynamic_relative_drag_matches_closed_form_for_heterogeneous_cases():
    from floecast.models import Parameters, simulate

    # Isolate wind or water drag in each case, including slip of both signs and zero.
    ice = np.array([1.1, -1.0, -0.6, 0.75, 0.33])
    ua = np.array([0.3, -0.3, 7.0, -8.0, 0.33])
    uw = np.array([1.2, -2.3, 0.45, 0.1, 0.33])
    ca = np.array([0.18, 0.28, 0.0, 0.0, 0.17])
    cw = np.array([0.0, 0.0, 0.002, 0.006, 0.0])
    ra = np.array([1.1, 1.3, 1.4, 1.2, 1.2])
    rw = np.array([1023, 1025, 1024, 1026, 1029])
    ri = np.array([904, 907, 911, 917, 922])
    h = np.array([0.5, 1.25, 2, 1, 2.75])
    params = Parameters(thickness_m=h, ca=ca, cw=cw, rho_air=ra,
                        rho_water=rw, rho_ice=ri, omega=0)
    seconds = np.array([0, 60, 240, 840, 1800.])
    origin = np.array([3, 20, 40, -171, 65.])
    lat, lon = simulate("dynamic", 0, 0, origin, np.column_stack((ice, 0 * ice)),
                        lambda *_: np.column_stack((ua, 0 * ua)), seconds / 3600,
                        params=params, max_step_s=5,
                        current=lambda *_: np.column_stack((uw, 0 * uw)))
    medium = np.where(ca > 0, ua, uw)
    k = (ra * ca + rw * cw) / (ri * h)
    slip = ice - medium
    t = seconds[:, None]
    distance = t * medium + np.sign(slip) * np.log1p(t * k * np.abs(slip)) / k
    error_m = np.max(np.abs(np.deg2rad(lon - origin) * _RADIUS - distance))
    print(f"RK4 heterogeneous analytical drag max absolute along-track error: {error_m:.3g} m")
    assert error_m < 2e-5
    assert_array_equal(lat, np.zeros_like(lat))


@pytest.mark.parametrize("method", ["euler", "rk4"])
def test_dynamic_default_current_is_zero_but_water_drag_is_active(method):
    from floecast.models import Parameters, simulate

    params = Parameters(ca=0, cw=0.001, rho_water=1000, rho_ice=1000,
                        thickness_m=2, omega=0)
    args = ("dynamic", 0, 0, 179.999, [1, 0], _unused, [0, 600 / 3600])
    options = dict(params=params, method=method, max_step_s=0.5)
    lat, lon = simulate(*args, **options)
    other_lat, other_lon = simulate(*args, **options, current=lambda *_: [0, 0])
    assert_array_equal(lat, other_lat)
    assert_array_equal(lon, other_lon)
    assert lon[-1, 0] < -179.99
    distance = np.deg2rad(lon[-1, 0] + 360 - 179.999) * _RADIUS
    assert distance == pytest.approx(np.log1p(0.0005 * 600) / 0.0005, abs=0.065)


def test_dynamic_both_relative_stresses_balance_at_analytic_equilibrium():
    from floecast.models import Parameters, simulate

    # In one direction, defining sqrt(stress coefficients) as 1 and 2 sets u_eq=1.
    params = Parameters(ca=0.01, cw=0.004, rho_air=1, rho_water=10, omega=0)
    lat, lon = simulate("dynamic", 0, 0, 90, [1, 0], lambda *_: [5, 0], [0, 2],
                        params=params, current=lambda *_: [-1, 0], max_step_s=300)
    assert_array_equal(lat, [[0], [0]])
    assert_allclose(lon[-1], 90 + np.rad2deg(7200 / _RADIUS), rtol=0, atol=2e-12)


def test_oblique_quadratic_drag_follows_a_slowing_great_circle():
    from floecast.models import Parameters, simulate

    seconds = np.array([0, 1800, 3600, 7200])
    east, north = 4., 3.
    k = 0.0003
    params = Parameters(ca=0, cw=k, rho_ice=1000., rho_water=1000., omega=0)
    lat, lon = simulate("dynamic", 0, 86, 176, [east, north], _unused, seconds / 3600,
                        max_step_s=5, params=params)
    distance = np.log1p(k * np.hypot(east, north) * seconds) / k
    expected = _great_circle(86, 176, np.arctan2(east, north), distance)
    error_m = _RADIUS * np.max(np.linalg.norm(_from_angles(lat[:, 0], lon[:, 0])
                                              - _from_angles(*expected), axis=-1))
    print(f"RK4 oblique drag max chord error vs analytic slowing great circle: {error_m:.3g} m")
    assert error_m < 2e-5


@pytest.mark.parametrize("field_name", ["wind", "current"])
def test_dynamic_stage_variable_forcing_matches_manufactured_motion(field_name):
    from floecast.models import Parameters, simulate

    # The moving medium prescribes U(t)=v(t)+sqrt(a(t)/k), for a linear a(t)>0.
    # Then x(t) is cubic and the quadratic force is exactly k*(U-v)**2=a(t).
    start, end = 1_570_000_000.0, 2000
    v0, a0, jerk, k = 0.2, 0.00025, 2e-7, 0.002
    ca, cw = (k, 0) if field_name == "wind" else (0, k)
    params = Parameters(ca=ca, cw=cw, rho_air=1000, rho_ice=1000, rho_water=1000, omega=0)
    clocks = []

    def forcing(t_s, lat, lon):
        t = t_s.item() - start
        clocks.append(t)
        return [v0 + a0 * t + jerk * t**2 / 2 + np.sqrt((a0 + jerk * t) / k), 0]

    kwargs = {"current": forcing} if field_name == "current" else {}
    wind = forcing if field_name == "wind" else _unused
    exact_x = v0 * end + a0 * end**2 / 2 + jerk * end**3 / 6
    errors = []
    for dt in (100, 50, 25):
        clocks.clear()
        lat, lon = simulate("dynamic", start, 0, 10, [v0, 0], wind, [0, end / 3600],
                            params=params, max_step_s=dt, **kwargs)
        assert_array_equal(clocks[::4], np.arange(0, end, dt))
        assert clocks[-1] == end
        errors.append(abs(np.deg2rad(lon[-1, 0] - 10) * _RADIUS - exact_x))
        assert_array_equal(lat, [[0], [0]])
    print(f"RK4 manufactured variable {field_name} endpoint errors (m), dt=100,50,25 s: {errors}")
    assert 1e-7 < errors[-1] < 2e-6  # resolved truncation error
    for coarse, fine in zip(errors, errors[1:]):
        assert 13 < coarse / fine < 19


@pytest.mark.parametrize("model", ["empirical", "dynamic"])
def test_missing_forcing_does_not_contaminate_other_cases(model):
    from floecast.models import simulate

    def wind(t_s, lat, lon):
        return np.stack((np.where(t_s < 1000, 2.0, np.nan), np.zeros_like(t_s)), axis=-1)

    starts = [0, 975]
    lat, lon = simulate(model, starts, 0, [0, 1], [0, 0], wind,
                        [0, 10 / 3600, 60 / 3600, 120 / 3600], max_step_s=5)
    assert np.isfinite(lat[:2]).all() and np.isfinite(lon[:2]).all()
    assert np.isfinite(lat[:, 0]).all() and np.isfinite(lon[:, 0]).all()
    assert np.isnan(lat[2:, 1]).all() and np.isnan(lon[2:, 1]).all()


@pytest.mark.parametrize("changes", [{"thickness_m": 0}, {"rho_ice": np.nan},
                                      {"cw": -0.001}, {"omega": np.inf}])
def test_invalid_dynamic_parameters_are_rejected_before_forcing(changes):
    from floecast.models import Parameters, simulate

    with pytest.raises(ValueError, match=next(iter(changes))):
        simulate("dynamic", 0, 0, 0, [0, 0], _unused, [0, 1], params=Parameters(**changes))


def _from_angles(lat, lon):
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack((np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)), axis=-1)


def _heading_oracle(seconds, lat0, lon0, speed, omega):
    """Intrinsic spherical equations with constant speed and heading east toward north."""
    from scipy.integrate import solve_ivp

    def rhs(t, y):
        phi, _, heading = y
        dlon = speed * np.cos(heading) / (_RADIUS * np.cos(phi))
        # The east/north basis itself rotates at sin(phi)*dlon; its rate is
        # subtracted from clockwise inertial turning in the tangent plane.
        return (speed * np.sin(heading) / _RADIUS, dlon,
                -np.sin(phi) * (2 * omega + dlon))

    result = solve_ivp(rhs, (0, seconds[-1]), np.deg2rad([lat0, lon0, 0]),
                       method="DOP853", t_eval=seconds, rtol=3e-14, atol=3e-15)
    assert result.success
    return _from_angles(*np.rad2deg(result.y[:2]))


def test_coriolis_rotates_right_in_north_left_in_south_and_does_no_work():
    from floecast.models import Parameters, simulate

    lat0 = [87., -87., 87.]
    lon0 = 179.5
    omega = [7.292115e-5, 7.292115e-5, 0.]
    speed = 18.0  # Stress test to resolve curvature, not a representative drift speed.
    seconds = np.arange(0, 21601, 60)
    lat, lon = simulate("dynamic", 0, lat0, lon0, [speed, 0], _unused, seconds / 3600,
                        params=Parameters(omega=omega, ca=0, cw=0), max_step_s=60.1)
    xyz = _from_angles(lat, lon)
    expected = np.stack([_heading_oracle(seconds, phi, lon0, speed, rate)
                         for phi, rate in zip(lat0, omega)], axis=1)
    position_error_m = np.max(np.linalg.norm(xyz - expected, axis=-1)) * _RADIUS
    print(f"RK4 Coriolis/transport max chord error vs heading oracle: {position_error_m:.3g} m")
    assert position_error_m < 2e-4
    # Signed deflection relative to the physically curved unforced reference.
    assert lat[30, 0] < lat[30, 2] - 0.03
    assert lat[30, 1] > -lat[30, 2] + 0.03
    free = _great_circle(lat0[2], lon0, np.pi / 2, speed * seconds)
    geodesic_error_m = _RADIUS * np.max(np.linalg.norm(xyz[:, 2] - _from_angles(*free), axis=-1))
    print(f"RK4 free-dynamic max chord error vs exact geodesic: {geodesic_error_m:.3g} m")
    assert geodesic_error_m < 2e-5
    assert lon[30, 0] < -170  # crosses eastward while integrating forces
    # Fourth-order centered derivative of public positions, not the integrator's state.
    velocities = (xyz[:-4] - 8 * xyz[1:-3] + 8 * xyz[3:-1] - xyz[4:]) * (_RADIUS / (12 * 60))
    relative_ke_error = np.max(np.abs(np.sum(velocities**2, axis=-1) / speed**2 - 1))
    print(f"RK4 Coriolis max relative kinetic-energy deviation: {relative_ke_error:.3g}")
    assert relative_ke_error < 3e-9


@pytest.mark.parametrize(("method", "ratio_bounds"), [("euler", (1.7, 2.3)), ("rk4", (13, 19))])
def test_dynamic_curvature_and_coriolis_converge_with_timestep(method, ratio_bounds):
    from floecast.models import Parameters, simulate

    speed, omega = 18., 7.292115e-5
    lat0, lon0, end = 87., 179.5, 21600
    expected = _heading_oracle([end], lat0, lon0, speed, omega)[-1]
    errors = []
    for dt in (600, 300, 150):
        lat, lon = simulate("dynamic", 0, lat0, lon0, [speed, 0], _unused, [0, end / 3600],
                            params=Parameters(omega=omega, ca=0, cw=0),
                            max_step_s=dt, method=method)
        errors.append(_RADIUS * np.linalg.norm(_from_angles(lat[-1, 0], lon[-1, 0]) - expected))
    print(f"{method} dynamic end-position chord errors (m), dt=600,300,150 s: {errors}")
    for coarse, fine in zip(errors, errors[1:]):
        assert ratio_bounds[0] < coarse / fine < ratio_bounds[1]


def test_euler_coriolis_gains_energy_as_predicted_in_the_local_limit():
    from floecast.models import Parameters, simulate

    lat0, speed, omega = 75., 0.2, 7.292115e-5
    output_dt, duration = 60, 21600
    seconds = np.arange(0, duration + 1, output_dt)
    f = 2 * omega * np.sin(np.deg2rad(lat0))
    for dt in (60., 30.):
        lat, lon = simulate("dynamic", 0, lat0, 0, [speed, 0], _unused, seconds / 3600,
                            params=Parameters(omega=omega, ca=0, cw=0), method="euler",
                            max_step_s=dt + 0.1)  # avoid roundoff splitting a 60 s output interval
        # The final chord speed from position outputs approximates step-mean speed.
        xyz = _from_angles(lat, lon)
        final_velocity = (xyz[-1] - xyz[-2]) * (_RADIUS / output_dt)
        gain = np.sum(final_velocity**2) / speed**2 - 1
        flat_euler_gain = np.expm1((duration / dt - 1) * np.log1p((f * dt)**2))
        print(f"Euler Coriolis relative KE gain at dt={dt:.0f} s: {gain.item():.5g}")
        assert gain == pytest.approx(flat_euler_gain, rel=0.01)
