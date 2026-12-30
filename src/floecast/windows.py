"""Align nominal issue schedules to native GPS and keep all comparisons paired."""

from collections import Counter
from dataclasses import dataclass

import numpy as np
import pandas as pd
from pyproj import Geod

from .metrics import _inverse

_GEOD = Geod(ellps="WGS84")


def epoch(value) -> int:
    """Return integer POSIX seconds without assuming Pandas' native resolution."""
    return int(pd.Timestamp(value).timestamp())


@dataclass(frozen=True)
class Track:
    """Monotonic native positions within one observed continuity segment."""

    time: np.ndarray
    lat: np.ndarray
    lon: np.ndarray

    def positions(self, query):
        """Return lat/lon rows, with geodesic interpolation only inside support."""
        targets = np.asarray(query)
        if np.any(targets < self.time[0]) or np.any(targets > self.time[-1]):
            return None
        j = np.searchsorted(self.time, targets)
        exact = self.time[j] == targets
        lat, lon = self.lat[j].copy(), self.lon[j].copy()
        if not np.all(exact):
            high = j[~exact]
            low = high - 1
            az, _, d = _inverse(self.lon[low], self.lat[low], self.lon[high], self.lat[high])
            dist = d * ((targets[~exact] - self.time[low]) / (self.time[high] - self.time[low]))
            if high.size == 1:
                x, y, _ = _GEOD.fwd(self.lon[low].item(), self.lat[low].item(), az.item(), dist.item())
            else:
                x, y, _ = _GEOD.fwd(self.lon[low], self.lat[low], az, dist)
            lon[~exact], lat[~exact] = x, y
        return np.column_stack((lat, lon))


def local_complex(origin_lat, origin_lon, positions):
    """Geodesic displacements from origin as east + i*north in metres."""
    lat, lon = np.asarray(positions, dtype=float).T
    a, _, d = _inverse(np.broadcast_to(float(origin_lon), lon.shape),
                       np.broadcast_to(float(origin_lat), lat.shape), lon, lat)
    return d * (np.sin(np.deg2rad(a)) + 1j * np.cos(np.deg2rad(a)))


def velocity_history(track, issue_index, windows, max_end_lag_s):
    """Use preceding fixes only; the initialisation fix sets only the local origin."""
    if issue_index < 2 or track.time[issue_index] - track.time[issue_index - 1] > max_end_lag_s:
        return None
    prior = Track(track.time[:issue_index], track.lat[:issue_index], track.lon[:issue_index])
    end = prior.time[-1]
    previous = prior.positions(np.r_[end, end - np.asarray(windows) * 3600])
    if previous is None:
        return None
    p = local_complex(track.lat[issue_index], track.lon[issue_index], previous)
    v = (p[0] - p[1:]) / (np.asarray(windows) * 3600)
    return list(zip(v.real.tolist(), v.imag.tolist()))


def choose_cases(
    observations, split, spec, *, horizons, windows, issue_hour, stride_h, max_lag_s,
    max_end_lag_s=5400,
):
    """Return a cohort of complete hourly paths, plus disjoint rejection counts.

    Time splits are applied before selection; history and verification cannot
    cross split or native segment boundaries. The latest fix at or before a
    nominal issue is the actual origin and clock for all relative leads.
    """
    start, stop = epoch(spec["start"]), epoch(spec["stop"])
    last_h = max(horizons)
    cases, truth, rejected = [], [], Counter()
    leads = np.arange(last_h + 1) * 3600
    group_rows = observations[observations.group == spec["group"]]
    for buoy, whole in group_rows.groupby("buoy", sort=True):
        seconds = np.asarray([epoch(t) for t in whole.time], dtype=np.int64)
        keep = (seconds >= start) & (seconds < stop)
        seconds = seconds[keep]
        track_rows = whole.loc[keep]
        lat, lon = track_rows.lat.to_numpy(float), track_rows.lon.to_numpy(float)
        segments = track_rows.segment.to_numpy()
        if np.any(np.diff(seconds) <= 0):
            raise ValueError(f"nonmonotonic as-of input for {buoy}")
        edges = np.r_[0, np.flatnonzero(segments[1:] != segments[:-1]) + 1, len(seconds)]
        for nominal in range(start + issue_hour * 3600, stop, stride_h * 3600):
            j = np.searchsorted(seconds, nominal, side="right") - 1
            if j < 0 or nominal - seconds[j] > max_lag_s:
                rejected["no_asof_fix"] += 1
                continue
            left = np.searchsorted(edges, j, side="right") - 1
            a, b = edges[left:left + 2]
            t0 = int(seconds[j])
            track = Track(seconds[a:b], lat[a:b], lon[a:b])
            if t0 + leads[-1] >= stop or t0 - max(windows) * 3600 < start:
                rejected["split_boundary"] += 1
                continue
            v = velocity_history(track, j - a, windows, max_end_lag_s)
            if v is None:
                rejected["incomplete_prior_history"] += 1
                continue
            points = track.positions(t0 + leads)
            if points is None:
                rejected["incomplete_future_segment"] += 1
                continue
            day = pd.Timestamp(nominal, unit="s", tz="UTC").date().isoformat()
            case = {
                "case_id": f"{split}-{buoy}-{day}", "split": split, "group": spec["group"],
                "buoy": buoy, "nominal_day": day,
                "issue_utc": pd.Timestamp(t0, unit="s", tz="UTC").isoformat(),
                "t0_s": t0, "lat0": lat[j], "lon0": lon[j], "timing_lag_s": nominal - t0,
                "segment": segments[j],
            }
            for hours, (u, w) in zip(windows, v):
                case[f"u{hours}_ms"], case[f"v{hours}_ms"] = u, w
            cases.append(case)
            truth.append(points)
    return cases, truth, dict(rejected)
