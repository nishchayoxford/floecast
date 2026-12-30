import numpy as np
import pytest

from floecast.models import simulate


def test_dynamic_propagation_changes_real_rk4_steps():
    from floecast.uncertainty import Case, Perturbation, propagate

    case = Case('fixture-a', 'temporal_test', 'mosaic', '001', '2020-04-01',
                0.0, 82.0, 179.98, 0.63, 0.06)
    calls = []

    def wind(t_s, lat, lon):
        calls.append(t_s.item())
        return [12.0, 3.0]

    coarse = propagate([case], [Perturbation()], wind, [0, 1], step_s=60)
    assert len(calls) == 4 * 60
    np.testing.assert_array_equal(calls[:4], [0, 30, 30, 60])
    calls.clear()
    fine = propagate([case], [Perturbation()], wind, [0, 1], step_s=30)
    assert len(calls) == 4 * 120
    np.testing.assert_array_equal(calls[:4], [0, 15, 15, 30])
    expected = simulate('dynamic', 0, 82, 179.98, [0.63, 0.06], wind, [0, 1], max_step_s=30)
    np.testing.assert_array_equal(fine, expected)
    assert np.max(np.abs(np.asarray(fine) - coarse)) > 1e-9


def test_current_sensitivity_runs_as_a_prescribed_vector():
    from floecast.uncertainty import Case, Perturbation, propagate

    case = Case('fixture-b', 'external_test', 'icebird', '01', '2019-05-01',
                0.0, 83.0, -179.9, 0.0, 0.0)

    def wind(t, p, l):
        return [0., 0.]

    def current(t, p, l):
        return [0.08, 0.]

    actual = propagate([case, case], [Perturbation(), Perturbation(current_e_ms=0.08)], wind, [0, 1])
    expected = simulate('dynamic', 0, 83, -179.9, [0., 0.], wind, [0, 1],
                        max_step_s=60, current=current)
    np.testing.assert_allclose(np.asarray(actual)[:, :, 1:2], expected, atol=1e-12, rtol=0)
    np.testing.assert_allclose(np.asarray(actual)[:, 1, 0], [83, -179.9], atol=1e-12, rtol=0)
    assert actual[1][1, 1] > actual[1][1, 0]


def test_nonfinite_native_trajectory_is_not_silently_accepted():
    from floecast.uncertainty import Case, Perturbation, propagate

    case = Case('fixture-missing', 'temporal_test', 'mosaic', '001', '2020-04-01',
                0.0, 82.0, 179.98, 0.63, 0.06)
    with pytest.raises(ValueError, match=r'fixture-missing.*1 h'):
        propagate([case], [Perturbation()], lambda *_: [np.nan, np.nan], [0, 1])


def test_uniform_design_is_seeded_bounded_and_exercises_all_inputs():
    from floecast.uncertainty import RANGES, draw_members

    a, b = draw_members(128, 578254), draw_members(128, 578254)
    assert len(a) == len(set(a)) == 128 and a == b
    assert a != draw_members(128, 7)
    for field, (lo, hi) in RANGES.items():
        x = np.array([getattr(p, field) for p in a])
        assert lo <= x.min() < lo + (hi - lo) * .1
        assert hi - (hi - lo) * .1 < x.max() <= hi


def test_systematic_selection_ignores_calibration_and_spaces_issues():
    from datetime import date, timedelta
    from floecast.uncertainty import Case, select_systematic

    start = date(2020, 4, 1)
    rows = [Case(f'{split}-{i}-{b}', split, group, b, str(start + timedelta(days=i)),
                 86400 * i, 82, 0, 0, 0)
            for split, group in [('temporal_test', 'mosaic'), ('external_test', 'icebird'),
                                 ('calibration', 'mosaic'), ('validation', 'mosaic')]
            for i in range(28) for b in ['a', 'b']]
    chosen = select_systematic(rows[::-1], 4)
    assert chosen == select_systematic(rows, 4)
    for split in ('temporal_test', 'external_test'):
        sample = [case for case in chosen if case.split == split]
        assert len(sample) == 4
        assert sample[0].t0_s < 7 * 86400 and sample[-1].t0_s >= 21 * 86400
        assert np.min(np.diff([case.t0_s for case in sample])) >= 72 * 3600
    assert {case.split for case in chosen} == {'temporal_test', 'external_test'}


def test_12h_thinning_omits_intermediate_peaks_without_bridging_gaps():
    from floecast.forcing import WindField
    from floecast.uncertainty import thin_forcing

    times = np.array([0., 6., 12., 30., 36., 42., 48.]) * 3600
    shape = (times.size, 2, 2)
    u = np.broadcast_to(np.array([0, 12, 0, 11, 6, 11, 6])[:, None, None], shape).astype(float)
    wind = WindField(times, [80, 85], [0, 180], u, np.zeros(shape), np.ones(shape), cadence_s=21600)
    thin = thin_forcing(wind)
    np.testing.assert_array_equal(thin.time_s / 3600, [0, 12, 36, 48])
    assert thin.cadence_s == 43200
    assert wind.sample(6 * 3600, 80, 0)[0] == pytest.approx(12)
    assert thin.sample(6 * 3600, 80, 0)[0] == pytest.approx(0)
    assert np.isnan(thin.sample(30 * 3600, 80, 0)).all()


def test_radial_coverage_handles_the_antimeridian_and_known_miss():
    from pyproj import Geod
    from floecast.uncertainty import radial_diagnostics

    g = Geod(ellps='WGS84')
    lons = [g.fwd(180, 0, direction, 2000)[0] for direction in (90, 270)]
    _, _, distances = g.inv([180., 180.], [0., 0.], lons, [0., 0.])
    close = radial_diagnostics(np.zeros(2), lons, 0, g.fwd(180, 0, 90, 1000)[0])
    far = radial_diagnostics(np.zeros(2), lons, 0, g.fwd(180, 0, 90, 3000)[0])
    assert abs(close['center_lon']) == pytest.approx(180)
    assert close['radius_p90_km'] == pytest.approx(np.quantile(distances, .9) / 1000)
    assert close['center_error_km'] == pytest.approx(1)
    assert close['hit_p90'] is True and far['hit_p90'] is False


def test_study_roles_follow_primary_protocol_not_dynamic_error():
    from floecast.uncertainty import study_roles

    run = {'case_studies': {'changing_wind': {'case_id': 'c'}, 'physical_win': {'case_id': 'a'},
                            'persistence_win': {'case_id': 'b'}}}
    assert list(study_roles(run).items()) == [('a', 'physical_win'), ('b', 'persistence_win'),
                                             ('c', 'changing_wind')]
    with pytest.raises(ValueError, match='three distinct'):
        study_roles(run, ['a', 'b', 'a'])


def test_cli_runs_native_fixture_and_writes_auditable_member_paths(tmp_path):
    import csv
    import json
    from datetime import datetime, timezone
    from pathlib import Path

    from floecast.uncertainty import main

    issues = [('f-dynamic', 'temporal_test', 'mosaic', '2020-04-01'),
              ('f-persistence', 'external_test', 'icebird', '2019-05-01'),
              ('f-turn', 'temporal_test', 'mosaic', '2020-04-05'),
              ('f-sample', 'external_test', 'icebird', '2019-05-05'),
              ('f-train', 'calibration', 'mosaic', '2020-01-10')]
    horizons = [6, 12, 24, 48, 72]
    cases, paired, times = [], [], []
    for cid, split, group, day in issues:
        t = datetime.fromisoformat(day).replace(tzinfo=timezone.utc).timestamp()
        cases.append(dict(case_id=cid, split=split, group=group, buoy='001', nominal_day=day,
                          t0_s=t, lat0=82.0, lon0=179.95, u0_ms=0.43, v0_ms=0.07,
                          sic_status='missing' if cid == 'f-turn' else 'supported'))
        for h in horizons:
            paired.append(dict(case_id=cid, split=split, group=group, buoy='001', horizon_h=h,
                               model='dynamic', obs_lat=82 + 0.0007 * h, obs_lon=-179.95,
                               pred_lat=82.0, pred_lon=179.95, error_km=5.0))
        if split != 'calibration':
            times.extend(t + np.arange(-12, 85, 6) * 3600)
    for name, rows in [('cases', cases), ('paired', paired)]:
        with (tmp_path / f'{name}.csv').open('w', newline='') as out:
            w = csv.DictWriter(out, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    time_s = np.unique(times)
    shape = (time_s.size, 2, 4)
    wind = np.broadcast_to((10. + 7. * (time_s % 43200 == 21600))[:, None, None], shape).copy()
    np.savez(tmp_path / 'wind.npz', time_s=time_s, lat=[80., 85.], lon=[0., 90., 180., 270.],
             u10=wind, v10=np.full(shape, 3.), sic=np.ones(shape), cadence_s=21600)
    output = tmp_path / 'output'
    main(['--cases', str(tmp_path / 'cases.csv'), '--paired', str(tmp_path / 'paired.csv'),
          '--forcing', str(tmp_path / 'wind.npz'), '--config', str(Path('configs/study.toml')),
          '--output', str(output), '--fixture', '--selected-case', 'f-dynamic',
          '--selected-case', 'f-persistence', '--selected-case', 'f-turn'])

    def table(file):
        with (output / file).open(newline='') as f:
            return list(csv.DictReader(f))

    meta = json.loads((output / 'summary.json').read_text())
    assert (meta['evidence'], meta['members'], meta['systematic_cases']) == ('synthetic_fixture', 128, 4)
    data = table('ensembles.csv')
    assert list(data[0]) == ['case_id', 'lead_h', 'member', 'lat', 'lon']
    assert len(data) == len({(r['case_id'], r['lead_h'], r['member']) for r in data}) == (73 * 3 + 6) * 128
    for cid, *_ in issues[:4]:
        rows = [r for r in data if r['case_id'] == cid]
        assert {int(r['lead_h']) for r in rows} == set(range(73) if cid != 'f-sample' else [0, *horizons])
        assert {int(r['member']) for r in rows} == set(range(128))
        assert np.all(np.isfinite([[float(r[k]) for k in ('lat', 'lon')] for r in rows]))
    assert {r['case_id'] for r in data} == {v[0] for v in issues[:4]}
    coverage = [r for r in table('coverage.csv') if r['split'] == 'pooled' and r['radial_percentile'] == '90']
    assert [int(r['lead_h']) for r in coverage] == horizons
    assert all(int(r['n_cases']) == 4 and 0 <= float(r['coverage_fraction']) <= 1 for r in coverage)
    scenario = table('sensitivity_cases.csv')
    for split in ('external_test', 'temporal_test'):
        ends = [r for r in scenario if r['split'] == split and r['lead_h'] == '72']
        for factor in ('wind_scale', 'wind_clockwise_deg', 'ca_scale', 'cw_scale', 'thickness_m',
                       'current_e_ms', 'start_e_m', 'velocity_n_ms', 'rk4_step_s', 'forcing_interval_h'):
            assert any(r['factor'] == factor and float(r['endpoint_shift_km']) > 0 for r in ends), factor
        coarse = [r for r in ends if r['scenario'] == 'rk4_step_s:75']
        assert coarse and all(int(r['rk4_substeps']) == 3456 and float(r['rk4_step_s']) == 75 for r in coarse)
        fine = [r for r in ends if r['scenario'] == 'rk4_step_s:30']
        assert fine and all(int(r['rk4_substeps']) == 8640 and float(r['rk4_step_s']) == 30 for r in fine)
    assert all(int(r['n_sic_missing']) == 1 for r in coverage)


def test_real_export_readback_when_requested():
    import csv
    import json
    import os
    from collections import defaultdict
    from pathlib import Path

    from pyproj import Geod

    if not (path := os.environ.get('FLOECAST_VERIFY_UNCERTAINTY')):
        pytest.skip('set FLOECAST_VERIFY_UNCERTAINTY to the completed real result directory')
    directory = Path(path)

    def table(file):
        with (directory / file).open(newline='') as stream:
            return list(csv.DictReader(stream))

    summary = json.loads((directory / 'summary.json').read_text())
    assert summary['evidence'] == 'collocated_holdout_hindcast'
    sample = {r['case_id']: r for r in table('sample.csv')}
    assert len(sample) == summary['total_unique_cases']
    assert {c for c, r in sample.items() if r['selected_role']} == set(summary['selected_cases'].values())
    assert {c for c, r in sample.items() if r['systematic'] == 'True'} == set(summary['systematic_case_ids'])
    for split in ('temporal_test', 'external_test'):
        clocks = sorted(float(r['t0_s']) for r in sample.values()
                        if r['split'] == split and r['systematic'] == 'True')
        assert len(clocks) >= 1 and np.all(np.diff(clocks) >= 72 * 3600)
    traj = table('ensembles.csv')
    members = defaultdict(dict)
    for r in traj:
        key, ident = (r['case_id'], int(r['lead_h'])), int(r['member'])
        assert ident not in members[key]
        members[key][ident] = float(r['lat']), float(r['lon'])
    expected_experiments = {(cid, h) for cid, r in sample.items()
                            for h in (range(73) if r['selected_role'] else (0, 6, 12, 24, 48, 72))}
    assert set(members) == expected_experiments
    assert len(traj) == len(members) * summary['members'] == summary['trajectory_rows']
    assert all(set(cell) == set(range(summary['members'])) for cell in members.values())
    assert np.all(np.isfinite(np.asarray([c for cell in members.values() for c in cell.values()])))

    scores = table('coverage_cases.csv')
    judge = Geod(ellps='WGS84')
    for r in scores:
        key = (r['case_id'], int(r['lead_h']))
        lat, lon = np.array(list(members[key].values())).T
        bearing = np.deg2rad(lon)
        incl = np.deg2rad(90 - lat)
        xyz = np.array([np.sin(incl) * np.cos(bearing), np.sin(incl) * np.sin(bearing), np.cos(incl)]).sum(axis=1)
        pc = 90 - np.rad2deg(np.arccos(xyz[2] / np.linalg.norm(xyz)))
        lc = np.rad2deg(np.angle(complex(xyz[0], xyz[1])))
        repeated = np.ones(lat.size)
        dist = judge.inv(lon, lat, lc * repeated, pc * repeated)[2] / 1000
        miss = judge.inv(float(r['obs_lon']), float(r['obs_lat']), lc, pc)[2] / 1000
        assert miss == pytest.approx(float(r['center_error_km']), abs=1e-7)
        for q in (50, 80, 90, 95):
            radius = np.quantile(dist, q / 100)
            assert radius == pytest.approx(float(r[f'radius_p{q}_km']), abs=1e-7)
            assert (miss <= radius) == (r[f'hit_p{q}'] == 'True')

    for r in table('coverage.csv'):
        chosen = [cell for cell in scores if cell['systematic'] == 'True' and cell['lead_h'] == r['lead_h']
                  and r['split'] in (cell['split'], 'pooled')]
        n_hits = sum(cell[f"hit_p{r['radial_percentile']}"] == 'True' for cell in chosen)
        assert len(chosen) == int(r['n_cases']) and n_hits == int(r['n_hits'])
        assert n_hits / len(chosen) == float(r['coverage_fraction'])
        assert sum(cell['sic_status'] == 'missing' for cell in chosen) == int(r['n_sic_missing'])
