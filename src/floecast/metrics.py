"""Paired WGS84 endpoint and displacement-based velocity scores."""

from collections.abc import Mapping

import numpy as np
from numpy.typing import ArrayLike
from pyproj import Geod

_GEOD = Geod(ellps="WGS84")


def _inverse(lon1, lat1, lon2, lat2):
    """Keep the shape of broadcast coordinates, including single-element arrays."""
    shape = lon1.shape
    if lon1.size == 1:
        result = _GEOD.inv(*(x.item() for x in (lon1, lat1, lon2, lat2)))
        return tuple(np.reshape(a, shape) for a in result)
    return _GEOD.inv(lon1, lat1, lon2, lat2)


def endpoint_metrics(
    start_lat: ArrayLike,
    start_lon: ArrayLike,
    observed_lat: ArrayLike,
    observed_lon: ArrayLike,
    predicted_lat: ArrayLike,
    predicted_lon: ArrayLike,
    elapsed_s: ArrayLike,
    *,
    min_heading_speed_ms: float = 0.01,
) -> dict[str, np.ndarray]:
    """Score matched endpoints; headings are clockwise from local north.

    Velocity is net-displacement velocity at the origin, not instantaneous
    buoy velocity. Along/cross error is the observed-to-predicted geodesic
    resolved relative to the observed arrival bearing, positive forward/right.
    An undefined azimuth (velocity below the speed threshold) is never scored.
    """
    arguments = np.broadcast_arrays(*(np.asarray(x, dtype=float) for x in (
        start_lat, start_lon, observed_lat, observed_lon, predicted_lat,
        predicted_lon, elapsed_s,
    )))
    slat, slon, olat, olon, plat, plon, dt = arguments
    if not all(np.all(np.isfinite(x)) for x in arguments):
        raise ValueError("Endpoint coordinates and elapsed time must be finite")
    if any(np.any(np.abs(lat) > 90) for lat in (slat, olat, plat)):
        raise ValueError("Latitude must lie in [-90, 90] degrees")
    if np.any(dt <= 0) or not np.isfinite(min_heading_speed_ms) or min_heading_speed_ms <= 0:
        raise ValueError("Elapsed time and the minimum heading speed must be positive")

    obs_angle, obs_back, obs_m = _inverse(slon, slat, olon, olat)
    pred_angle, _, pred_m = _inverse(slon, slat, plon, plat)
    error_angle, _, error_m = _inverse(olon, olat, plon, plat)
    observed_speed, predicted_speed = obs_m / dt, pred_m / dt
    bearing_diff = (pred_angle - obs_angle + 180) % 360 - 180
    observed_moving = observed_speed >= min_heading_speed_ms
    predicted_moving = predicted_speed >= min_heading_speed_ms
    along_angle = np.deg2rad(error_angle - obs_back - 180)
    obs_rad, pred_rad = np.deg2rad(obs_angle), np.deg2rad(pred_angle)
    return {
        "error_km": error_m / 1000,
        "observed_displacement_km": obs_m / 1000,
        "predicted_displacement_km": pred_m / 1000,
        "abs_displacement_error_km": np.abs(pred_m - obs_m) / 1000,
        "observed_speed_ms": observed_speed,
        "predicted_speed_ms": predicted_speed,
        "east_error_ms": predicted_speed * np.sin(pred_rad) - observed_speed * np.sin(obs_rad),
        "north_error_ms": predicted_speed * np.cos(pred_rad) - observed_speed * np.cos(obs_rad),
        "speed_bias_ms": predicted_speed - observed_speed,
        "heading_error_deg": np.where(observed_moving & predicted_moving, bearing_diff, np.nan),
        "along_km": np.where(observed_moving, error_m / 1000 * np.cos(along_angle), np.nan),
        "cross_km": np.where(observed_moving, error_m / 1000 * np.sin(along_angle), np.nan),
    }


def _finite_stat(x: np.ndarray, reducer) -> float:
    x = x[np.isfinite(x)]
    return float(reducer(x)) if x.size else float("nan")


def _rms(x: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(x))))


def summarise_errors(
    rows: Mapping[str, ArrayLike], persistence_error_km: ArrayLike,
) -> dict[str, float | int]:
    """Summarise one matched sample; skill = 1 - RMSE / RMSE_persistence."""
    def to_array(field: str) -> np.ndarray:
        return np.asarray(rows[field], dtype=float).ravel()

    error = to_array("error_km")
    reference = np.asarray(persistence_error_km, dtype=float).ravel()
    if error.size == 0 or error.shape != reference.shape:
        raise ValueError("Skill requires nonempty aligned model and reference arrays")
    if not (np.isfinite(error).all() and np.isfinite(reference).all()) or (error < 0).any() or (reference < 0).any():
        raise ValueError("Matched endpoint errors must be finite and nonnegative")
    median, p90, p95 = np.quantile(error, [0.50, 0.90, 0.95])
    mean = float(np.mean(error))
    rmse, ref_rmse = _rms(error), _rms(reference)
    angle = to_array("heading_error_deg")
    heading = np.deg2rad(angle[np.isfinite(angle)])
    resultant = np.mean(np.exp(1j * heading)) if heading.size else 0j
    return {
        "n": int(error.size),
        "mean_km": mean,
        "rmse_km": rmse,
        "median_km": float(median),
        "p90_km": float(p90),
        "p95_km": float(p95),
        "mean_abs_displacement_error_km": (
            _finite_stat(to_array("abs_displacement_error_km"), np.mean)
            if "abs_displacement_error_km" in rows else float("nan")
        ),
        "east_rmse_ms": _finite_stat(to_array("east_error_ms"), _rms),
        "north_rmse_ms": _finite_stat(to_array("north_error_ms"), _rms),
        "speed_bias_ms": _finite_stat(to_array("speed_bias_ms"), np.mean),
        "heading_n": int(heading.size),
        "mean_heading_deg": float(np.rad2deg(np.angle(resultant))) if abs(resultant) > 1e-12 else float("nan"),
        "heading_resultant": float(abs(resultant)) if heading.size else float("nan"),
        "heading_rmse_deg": _finite_stat(angle, _rms),
        "mean_along_km": _finite_stat(to_array("along_km"), np.mean),
        "mean_cross_km": _finite_stat(to_array("cross_km"), np.mean),
        "skill_rmse": 1 - rmse / ref_rmse if ref_rmse > 0 else float("nan"),
    }
