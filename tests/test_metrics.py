import numpy as np
import pytest
from pyproj import Geod

from floecast.metrics import endpoint_metrics, summarise_errors


def test_identical_match_across_dateline_has_zero_error_and_undefined_stationary_heading():
    out = endpoint_metrics(80.0, 179.9, 80.0, 179.9, 80.0, 179.9, 6 * 3600)
    assert out["error_km"] == 0.0
    assert np.isnan(out["heading_error_deg"])
    assert np.isnan(out["along_km"])
    assert np.isnan(out["cross_km"])


def test_forward_and_right_errors_resolve_at_the_observed_endpoint():
    g = Geod(ellps="WGS84")
    lon1, lat1, back = g.fwd(179.9, 80.0, 90.0, 20_000)
    assert lon1 < 0
    lon2, lat2, _ = g.fwd(lon1, lat1, back + 180 + 45, np.sqrt(2) * 1000)
    out = endpoint_metrics(80.0, 179.9, lat1, lon1, lat2, lon2, 24 * 3600)
    assert out["error_km"] == pytest.approx(np.sqrt(2), abs=1e-8)
    assert out["along_km"] == pytest.approx(1.0, abs=1e-8)
    assert out["cross_km"] == pytest.approx(1.0, abs=1e-8)
    assert out["heading_error_deg"] > 0


def test_summary_uses_matched_sample_skills_and_circular_mean():
    result = summarise_errors(
        dict(error_km=[1., 3.], east_error_ms=[0.1, -0.1], north_error_ms=[0.0, 0.2],
             speed_bias_ms=[-0.1, 0.1], heading_error_deg=[179., -179.],
             along_km=[0., 2.], cross_km=[1., -1.]), [2., 6.]
    )
    assert result["n"] == 2
    assert result["mean_km"] == 2
    assert result["rmse_km"] == pytest.approx(np.sqrt(5))
    assert result["skill_rmse"] == pytest.approx(0.5)
    assert result["speed_bias_ms"] == 0
    assert abs(result["mean_heading_deg"]) == pytest.approx(180)
    assert result["east_rmse_ms"] == pytest.approx(0.1)
    assert result["north_rmse_ms"] == pytest.approx(np.sqrt(0.02))


def test_no_skill_is_asserted_if_reference_error_is_zero():
    r = summarise_errors({k: [0.0] for k in (
        "error_km", "east_error_ms", "north_error_ms", "speed_bias_ms",
        "heading_error_deg", "along_km", "cross_km"
    )}, [0.0])
    assert np.isnan(r["skill_rmse"])
