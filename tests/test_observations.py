"""Deterministic synthetic tests for the native observation ingestion contract."""

import csv
import hashlib
import json
from datetime import datetime, timezone

import pytest


def test_adc_preserves_report_time_and_dateline_endpoint(tmp_path):
    from floecast import observations as obs

    source = tmp_path / 'track.csv'
    source.write_text('latitude,longitude,datetime\n85.125,180,2019-11-01 00:01:03\n')
    [fix] = obs.read_fixes(source, 'adc')
    assert (fix.time, fix.lat, fix.lon) == (
        datetime(2019, 11, 1, 0, 1, 3, tzinfo=timezone.utc), 85.125, -180.0,
    )
    assert fix.line == 2
    assert fix.reason is None


def test_pangaea_reads_position_flags_without_using_body_temperature(tmp_path):
    from floecast import observations as obs

    source = tmp_path / 'track.tab'
    source.write_text('/* DATA DESCRIPTION:\nMetadata\n*/\n'
                      'Date/Time\tLatitude\tLongitude\tT tech [°C]\tQF pos\n'
                      '2019-04-06T00:00\t82\t-40\t-9.3\t0\n'
                      '2019-04-06T01:00\t82\t-40\t-9.2\t5\n'
                      '2019-04-06T02:00\t82\t-40\t-9.1\t\n', encoding='utf-8')
    fixes = obs.read_fixes(source, 'pangaea_qf')
    assert tuple((f.line, f.reason, f.flag) for f in fixes) == (
        (5, None, '0'), (6, 'position_flag', '5'), (7, 'invalid_position_flag', ''),
    )
    assert fixes[0].time == datetime(2019, 4, 6, tzinfo=timezone.utc)


@pytest.mark.parametrize(('middle', 'reason', 'lines', 'segments'), [
    ('01:00,85,179.96', None, [2, 3, 4], [1, 1, 1]),
    ('01:00,,179.96', 'missing_coordinate', [2, 4], [1, 2]),
    ('01:00,nan,179.96', 'invalid_coordinate', [2, 4], [1, 2]),
    ('01:00,85,999', 'invalid_coordinate', [2, 4], [1, 2]),
    ('oops,85,179.96', 'invalid_timestamp', [2, 4], [1, 2]),
    ('00:30,85,179.96', None, [2, 3, 4], [1, 1, 1]),
    ('00:29,85,179.96', 'native_gap', [2, 3, 4], [1, 1, 2]),
    ('02:00,85,179.96', 'duplicate_timestamp', [2], [1]),
    ('01:00,85,90', 'isolated_speed_spike', [2, 4], [1, 2]),
])
def test_qc_preserves_only_contiguous_unrejected_fixes(tmp_path, middle, reason, lines, segments):
    from floecast import observations as obs

    source = tmp_path / 'track.csv'
    rows = ['00:00,85,179.95', middle, '02:00,85,-179.96']
    source.write_text('latitude,longitude,datetime\n' + ''.join(
        f'{lat},{lon},2019-11-01 {hour}\n' for hour, lat, lon in map(lambda row: row.split(','), rows)
    ))
    track, events = obs.quality_control(obs.read_fixes(source, 'adc'), cadence_s=3600)
    assert [point.fix.line for point in track] == lines
    assert [point.segment for point in track] == segments
    assert {event.reason for event in events} == ({reason} if reason else set())


def test_qc_breaks_instead_of_assigning_blame_on_ambiguous_speed_jump(tmp_path):
    from floecast import observations as obs

    source = tmp_path / 'track.csv'
    source.write_text('latitude,longitude,datetime\n'
                      '85,0,2020-01-01 00:00\n85,1,2020-01-01 01:00\n'
                      '85,1,2020-01-01 02:00\n85,1,2020-01-01 01:30\n'
                      '85,1,2020-01-01 03:00\n')
    track, events = obs.quality_control(obs.read_fixes(source, 'adc'), cadence_s=3600)
    assert [p.segment for p in track] == [1, 2, 2, 3]
    assert [(e.action, e.reason, e.fix.line) for e in events] == [
        ('break', 'speed_discontinuity', 3), ('reject', 'nonmonotonic_time', 5),
    ]
    assert 2.6 < events[0].speed_m_s < 2.8


@pytest.fixture
def package(tmp_path):
    payload = ('latitude,longitude,datetime\n'
               '85,0,2019-10-31 23:00:00\n85,0,2019-11-01 00:00:00\n'
               ',0,2019-11-01 01:00:00\n85,0,2019-11-01 02:00:00\n'
               '85,0,2019-11-01 03:00:00\n').encode()
    upstream = tmp_path / 'archive_source.csv'
    upstream.write_bytes(payload)
    manifest = tmp_path / 'observations.json'
    manifest.write_text(json.dumps({
        'schema_version': 1,
        'windows_utc': {'mosaic': ['2019-11-01T00:00:00Z', '2019-11-01T03:00:00Z']},
        'tracks': [{'group': 'mosaic', 'buoy': 'L1-2019T67', 'file': 'native.csv',
                    'format': 'adc', 'cadence_s': 3600, 'url': upstream.as_uri(),
                    'sha256': hashlib.sha256(payload).hexdigest(), 'size_bytes': len(payload)}],
    }))
    raw, output = tmp_path / 'raw', tmp_path / 'processed'
    args = ['--manifest', str(manifest), '--raw-dir', str(raw), '--output-dir', str(output)]
    return raw, output, args, payload


def test_cli_writes_fixed_schema_and_auditable_counts(package):
    from floecast import observations as obs

    raw, output, args, payload = package
    assert obs.main([*args, '--download']) == 0
    assert (raw / 'native.csv').read_bytes() == payload
    with (output / 'observations.csv').open() as stream:
        rows = csv.DictReader(stream)
        assert rows.fieldnames == ['group', 'buoy', 'time', 'lat', 'lon', 'temp_c', 'pressure_hpa', 'segment']
        a, b = tuple(rows)
    assert [a['time'], b['time']] == ['2019-11-01T00:00:00Z', '2019-11-01T02:00:00Z']
    assert a['segment'] != b['segment']
    assert a['temp_c'] == a['pressure_hpa'] == ''
    qc = json.loads((output / 'observations_qc.json').read_text())
    [track] = qc['tracks']
    assert (track['source_rows'], track['outside_window'], track['rejected_rows'], track['retained_rows']) == (5, 2, 1, 2)
    assert qc['ice_screen']['status'] == 'not_applied'
    with (output / 'observations_qc_events.csv').open() as stream:
        [event] = list(csv.DictReader(stream))
    assert (event['source_line'], event['action'], event['reason']) == ('4', 'reject', 'missing_coordinate')


def test_cli_refuses_modified_payload_before_publishing(package, capsys):
    from floecast import observations as obs

    raw, output, args, payload = package
    raw.mkdir()
    (raw / 'native.csv').write_bytes(payload.replace(b'85,0', b'86,0'))
    with pytest.raises(SystemExit) as failure:
        obs.main(args)
    assert failure.value.code == 2
    assert 'SHA-256 mismatch' in capsys.readouterr().err
    assert not output.exists()
