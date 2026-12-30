import json
from pathlib import Path

import pytest

from floecast.demo import run_demo


def test_vendored_real_demo_matches_frozen_full_run(tmp_path):
    source = Path(__file__).resolve().parents[1] / 'data' / 'sample'
    baseline = json.loads((source / 'case.json').read_text())
    output = run_demo(source, tmp_path / 'score.csv')
    assert len(output) == len(baseline['expected_endpoint_error_km'])
    for item in output:
        k = f"{item['model']}:{item['horizon_h']}"
        assert item['error_km'] == pytest.approx(baseline['expected_endpoint_error_km'][k], abs=2e-7)
    assert (tmp_path / 'score.csv').stat().st_size > 100
