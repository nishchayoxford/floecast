import numpy as np
import pandas as pd
import pytest

from floecast.experiment import _export_trajectories, block_interval, fit_wind_factor, screen_concentration


def test_complex_fit_recovers_right_turn_without_intercept():
    wind = np.array([3 + 4j, 3 - 2j, 0 - 2j])
    turn = np.deg2rad(37)
    displacement = .017 * wind * np.exp(-1j * turn)
    p = fit_wind_factor(wind, displacement)
    assert p.wind_factor == pytest.approx(.017)
    assert p.turn_deg == pytest.approx(37)


def test_sic_keeps_open_water_separate_from_missing():
    present, low = screen_concentration(np.array([[.8, 0.1, np.nan], [.70, np.nan, .55],
                                                 [.95, .89, .7], [np.nan, np.nan, np.nan]]), .15)
    assert present.tolist() == ['probable_open', 'missing', 'supported', 'missing']
    assert low[:3] == pytest.approx([.1, .55, .7])
    assert np.isnan(low[3])


def test_block_interval_preserves_paired_ratio_with_repeated_contemporary_buoys():
    days = pd.date_range('2020-01-01', periods=20, freq='D').repeat(3)
    ref = np.arange(1, 61, dtype=float)
    r = block_interval(days, ref * .75, ref, 7, 300, seed=199)
    assert r['skill_lo95'] == pytest.approx(.25)
    assert r['skill_hi95'] == pytest.approx(.25)
    assert r['rmse_hi95'] > r['rmse_lo95']
    assert r['n_days'] == 20
    assert r['n'] == 60


def test_trajectory_export_contains_only_heldout_time_and_model_rows(tmp_path):
    from floecast.forcing import WindField

    u = np.ones((2, 2, 2))
    field = WindField([0, 3600], [79, 81], [0, 180], u, u * 0, u)
    cohort = pd.DataFrame(dict(split=['calibration', 'external_test'], case_id=['train', 'held'],
                               t0_s=[0, 0], lat0=[80., 80.], lon0=[0., 0.]))
    path = np.array([[[80., 0.], [80., .01]], [[80., 0.], [80., .01]]])
    destination = tmp_path / 'paths.csv'
    _export_trajectories(destination, cohort, path, {'persistence': path}, field, np.array([0, 1]))
    export = pd.read_csv(destination)
    assert set(export.case_id) == {'held'}
    assert export.model.tolist() == ['observed', 'observed', 'persistence', 'persistence']
    assert export.error_km.tolist() == [0., 0., 0., 0.]
