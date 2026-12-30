from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pytest
from pyproj import Geod

from floecast.windows import Track, choose_cases, velocity_history


def test_endpoint_match_interpolates_geodesic_at_the_correct_time_across_dateline():
    geod = Geod(ellps="WGS84")
    lon0, lat0 = 179.9, 80.0
    lon1, lat1, _ = geod.fwd(lon0, lat0, 90.0, 20_000)
    track = Track(np.array([0, 3600]), np.array([lat0, lat1]), np.array([lon0, lon1]))
    lat, lon = track.positions([1800])[0]
    _, _, distance = geod.inv(lon0, lat0, lon, lat)
    assert distance == pytest.approx(10_000, abs=1e-5)
    assert lon < 0
    assert track.positions([-1]) is None


def test_velocity_excludes_initialisation_and_all_later_fixes():
    t = np.arange(0, 11 * 3600, 3600)
    g = Geod(ellps="WGS84")
    lon, lat, _ = g.fwd(np.zeros(11), np.full(11, 80.0), np.full(11, 90.0), t * 0.2)
    a = Track(t, lat, lon)
    future = lon.copy()
    future[9:] += 1
    b = Track(t, lat, future)
    # The position at t0 is allowed to define the local axes, but not the
    # velocity difference. Changing times strictly after t0 changes nothing.
    _, back, _ = g.inv(lon[0], lat[0], lon[8], lat[8])
    az = np.deg2rad(back + 180)
    assert velocity_history(a, 8, [6], 5400)[0] == pytest.approx((.2 * np.sin(az), .2 * np.cos(az)), abs=1e-8)
    assert velocity_history(a, 8, [6], 5400) == velocity_history(b, 8, [6], 5400)
    assert velocity_history(a, 8, [6], 5400)[0] == pytest.approx(
        velocity_history(Track(t, lat, np.where(t == t[8], lon[8] + .001, lon)), 8, [6], 5400)[0],
        abs=2e-5,
    )
    assert velocity_history(a, 3, [6], 5400) is None


def test_asof_uses_no_future_fix_and_rejects_segments_and_split_crossings():
    start = datetime(2020, 1, 1, tzinfo=timezone.utc)
    time = pd.date_range(start, periods=7 * 24, freq="1h") + pd.Timedelta(seconds=20)
    frame = pd.DataFrame({"group": "x", "buoy": "A", "time": time, "lat": 80., "lon": 20.,
                          "segment": np.where(np.arange(len(time)) < 60, "A:1", "A:2")})
    spec = {"group": "x", "start": start, "stop": start + pd.Timedelta(days=7)}
    args = dict(horizons=[6, 12, 24, 48, 72], windows=[6, 12, 24], issue_hour=0, stride_h=24,
                max_lag_s=4500)
    cases, truth, rejection = choose_cases(frame, "test", spec, **args)
    assert len(cases) == 1
    assert len(truth) == 1
    assert cases[0]["nominal_day"] == "2020-01-05"
    assert cases[0]["issue_utc"].startswith("2020-01-04T23:00:20")
    assert cases[0]["timing_lag_s"] == 3580
    assert sum(rejection.values()) == 6
