"""Vectorized single-floe drift models on a sphere of radius 6,371 km.

The empirical model uses the steady free-drift form in Brunette et al. (2022),
Sect. 3.1, Eq. (5): current plus a scaled and clockwise-rotated 10 m wind.
The dynamic model instead integrates transient inertia and uses ice-relative
velocities in both unrotated quadratic stresses. Its mass per area is
``rho_ice * thickness_m`` and its Coriolis acceleration is ``-f * r_hat × v``
with ``f = 2 * omega * sin(latitude)`` (cf. CICE Science Guide, Dynamics,
Eqs. 1–2). It omits sea-surface slope, internal and seabed stress, sea-ice
concentration effects, and thermodynamic changes. A supplied current does not
imply a compensating pressure gradient or balanced geostrophic forcing.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from math import ceil

import numpy as np
from numpy.typing import ArrayLike


EARTH_RADIUS_M = 6_371_000.0
_MODELS = {"stationary", "persistence", "empirical", "dynamic"}


@dataclass(frozen=True)
class Parameters:
    """Fixed per trajectory; each field is scalar or broadcasts across cases.

    ``wind_factor`` and ``ca``/``cw`` are dimensionless; ``turn_deg`` is
    clockwise from the downwind vector. ``thickness_m`` is in metres and is
    an illustrative assumption unless separately supplied from observations.
    ``rho_*`` are in kg m⁻³ and ``omega`` is in rad s⁻¹.
    """

    wind_factor: ArrayLike = 0.02
    turn_deg: ArrayLike = 25.0
    thickness_m: ArrayLike = 1.0
    ca: ArrayLike = 1.2e-3
    cw: ArrayLike = 5.5e-3
    rho_air: ArrayLike = 1.3
    rho_water: ArrayLike = 1025.0
    rho_ice: ArrayLike = 917.0
    omega: ArrayLike = 7.292115e-5


def _wrap(lon):
    return np.where((-180 <= lon) & (lon < 180), lon, (lon + 180) % 360 - 180)


def _basis(lat, lon):
    """Outward unit normal and local east/north in Earth-fixed XYZ."""
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    sp, cp, sl, cl = np.sin(phi), np.cos(phi), np.sin(lam), np.cos(lam)
    return (np.stack((cp * cl, cp * sl, sp), axis=-1),
            np.stack((-sl, cl, np.zeros_like(lam)), axis=-1),
            np.stack((-sp * cl, -sp * sl, cp), axis=-1))


def _coordinates(r):
    x, y, z = np.moveaxis(r, -1, 0)
    return np.rad2deg(np.arctan2(z, np.hypot(x, y))), _wrap(np.rad2deg(np.arctan2(y, x)))


def _unit(r):
    return r / np.linalg.norm(r, axis=-1, keepdims=True)


def _tangent(r, v):
    return v - np.sum(r * v, axis=-1, keepdims=True) * r


def _xyz(east, north, uv):
    return uv[:, :1] * east + uv[:, 1:] * north


def _sample(field, t_s, lat, lon):
    return np.broadcast_to(np.asarray(field(t_s, lat, lon), dtype=float), (lat.size, 2))


def _advance(rhs, state, start, end, method):
    dt = end - start
    k1 = rhs(start, state)
    if method == "euler":
        return state + dt * k1
    half = dt / 2
    k2 = rhs(start + half, state + half * k1)
    k3 = rhs(start + half, state + half * k2)
    k4 = rhs(end, state + dt * k3)
    return state + (dt / 6) * (k1 + 2 * (k2 + k3) + k4)


def simulate(
    model, t0_s, lat0, lon0, initial_uv, wind, hours, *, params=None,
    max_step_s=300, method="rk4", current=None,
):
    """Return float64 (latitude, longitude) arrays of shape ``(len(hours), N)``.

    Inputs are POSIX seconds UTC and geographic degrees north/east. Initial EN
    velocity (m/s, shape broadcastable to ``(N, 2)``) is used only for the
    persistence and dynamic models. Output longitudes are in [-180, 180).
    ``wind(t_s, lat, lon)`` and optional ``current(t_s, lat, lon)`` are sampled
    with one entry per case and return broadcastable EN velocities in m/s.
    ``current=None`` prescribes zero current; it is not an observation and
    does not turn off dynamic water drag. Missing samples (NaN) in active
    forcing propagate to the affected trajectories.

    ``hours`` is an increasing sequence starting at zero. Stationary is
    exact; persistence transports its fixed initial velocity along a great
    circle exactly. The empirical and dynamic models use explicit Euler or
    classical RK4, on equal substeps within each requested interval. Take
    sufficiently small steps for the local drag response and Coriolis time
    scales; the cap is not an adaptive stability control. Euler introduces
    spurious kinetic-energy growth under pure Coriolis in the flat limit.
    """
    if model not in _MODELS:
        raise ValueError(f"unknown model: {model!r}")
    if method not in ("euler", "rk4"):
        raise ValueError(f"unknown method: {method!r}")
    if not np.isfinite(max_step_s) or max_step_s <= 0:
        raise ValueError("max_step_s must be finite and positive")
    elapsed = 3600 * np.asarray(hours, dtype=float)
    if (elapsed.ndim != 1 or not elapsed.size or not np.all(np.isfinite(elapsed))
            or elapsed[0] != 0 or np.any(np.diff(elapsed) <= 0)):
        raise ValueError("hours must start at zero and be finite and strictly increasing")

    params = Parameters() if params is None else params
    inputs = [np.asarray(x, dtype=float) for x in (t0_s, lat0, lon0)]
    values = {field.name: np.asarray(getattr(params, field.name), dtype=float)
              for field in fields(Parameters)}
    uv = np.asarray(initial_uv, dtype=float)
    shape = np.broadcast_shapes((1,), uv.shape[:-1], *(a.shape for a in inputs),
                                *(a.shape for a in values.values()))
    if len(shape) != 1:
        raise ValueError("inputs and parameters must broadcast to a single case axis")
    t0_s, lat0, lon0 = (np.broadcast_to(a, shape) for a in inputs)
    uv = np.broadcast_to(uv, (*shape, 2))
    if not np.all(np.isfinite(lat0)) or np.any(np.abs(lat0) > 90):
        raise ValueError("initial latitude must be finite and in [-90, 90]")
    if not np.all(np.isfinite(lon0)) or not np.all(np.isfinite(t0_s)):
        raise ValueError("initial longitude and time must be finite")

    lon0 = _wrap(lon0)
    lat = np.empty((elapsed.size, *shape), dtype=float)
    lon = np.empty_like(lat)
    lat[0], lon[0] = lat0, lon0
    if model == "stationary" or elapsed.size == 1 or not lat0.size:
        lat[1:], lon[1:] = lat0, lon0
        return lat, lon

    if model in ("persistence", "dynamic") and not np.all(np.isfinite(uv)):
        raise ValueError("initial_uv must be finite for persistence and dynamic")
    r, east, north = _basis(lat0, lon0)
    if model == "persistence":
        v = _xyz(east, north, uv)
        speed = np.hypot(uv[:, 0], uv[:, 1])
        unit_v = v / np.where(speed > 0, speed, 1)[:, None]
        angle = elapsed[1:, None, None] * speed[None, :, None] / EARTH_RADIUS_M
        lat[1:], lon[1:] = _coordinates(np.cos(angle) * r + np.sin(angle) * unit_v)
        lat[:, speed == 0], lon[:, speed == 0] = lat0[speed == 0], lon0[speed == 0]
        return lat, lon

    def parameter(name, *, positive=False, nonnegative=False):
        value = np.broadcast_to(values[name], shape)
        if not np.isfinite(value).all():
            raise ValueError(f"{name} must be finite")
        if positive and np.any(value <= 0):
            raise ValueError(f"{name} must be positive")
        if nonnegative and np.any(value < 0):
            raise ValueError(f"{name} must be nonnegative")
        return value

    if model == "empirical":
        alpha = parameter("wind_factor")
        theta = np.deg2rad(parameter("turn_deg"))
        c, s = np.cos(theta), np.sin(theta)

        def rhs(t, state):
            phi, lam = _coordinates(state)
            _, e, n = _basis(phi, lam)
            w_e, w_n = _sample(wind, t0_s + t, phi, lam).T
            u_e = alpha * (c * w_e + s * w_n)
            u_n = alpha * (c * w_n - s * w_e)
            if current is not None:
                o_e, o_n = _sample(current, t0_s + t, phi, lam).T
                u_e += o_e
                u_n += o_n
            return (u_e[:, None] * e + u_n[:, None] * n) / EARTH_RADIUS_M

        state = r
    else:
        mass = parameter("rho_ice", positive=True) * parameter("thickness_m", positive=True)
        ka = (parameter("rho_air", positive=True) * parameter("ca", nonnegative=True) / mass)[:, None]
        kw = (parameter("rho_water", positive=True) * parameter("cw", nonnegative=True) / mass)[:, None]
        twice_omega = 2 * parameter("omega")[:, None]
        use_air, use_water = np.any(ka != 0), np.any(kw != 0)

        def drag(k, slip):
            # Unforced members stay independent of the shared forcing sample.
            slip = np.where(k != 0, slip, 0.0)
            return k * np.linalg.norm(slip, axis=-1, keepdims=True) * slip

        def rhs(t, state):
            radial = _unit(state[:, :3])
            v = _tangent(radial, state[:, 3:])
            # Normal acceleration is geometric: (r·v)'=0 with r'=v/R.
            acceleration = -np.sum(v * v, axis=-1, keepdims=True) * radial / EARTH_RADIUS_M
            # f = 2 Ω sin(latitude). In EN components -f r×v is (+f v_N, -f v_E).
            acceleration -= (twice_omega * radial[:, 2:3]) * np.cross(radial, v)
            if use_air or (use_water and current is not None):
                phi, lam = _coordinates(radial)
                _, e, n = _basis(phi, lam)
            if use_air:
                w = _xyz(e, n, _sample(wind, t0_s + t, phi, lam))
                acceleration += drag(ka, w - v)
            if use_water:
                o = 0.0 if current is None else _xyz(e, n, _sample(current, t0_s + t, phi, lam))
                acceleration += drag(kw, o - v)
            return np.concatenate((v / EARTH_RADIUS_M, acceleration), axis=-1)

        state = np.concatenate((r, _xyz(east, north, uv)), axis=-1)

    for row, (start, end) in enumerate(zip(elapsed[:-1], elapsed[1:]), start=1):
        # Equal substeps hit each requested endpoint without an accumulated clock.
        count = ceil((end - start) / max_step_s)
        edges = np.linspace(start, end, count + 1)
        for a, b in zip(edges[:-1], edges[1:]):
            state = _advance(rhs, state, a, b, method)
            state[:, :3] = _unit(state[:, :3])
            if model == "dynamic":
                state[:, 3:] = _tangent(state[:, :3], state[:, 3:])
        lat[row], lon[row] = _coordinates(state[:, :3])
    return lat, lon
