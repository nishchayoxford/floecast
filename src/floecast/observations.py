"""Ingest native Arctic buoy GPS reports without temporal reconstruction."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import tempfile
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.request import urlopen

GAP_FACTOR = 1.5
SPEED_LIMIT_M_S = 2.0
EARTH_RADIUS_M = 6_371_008.8
OBS_COLUMNS = ('group', 'buoy', 'time', 'lat', 'lon', 'temp_c', 'pressure_hpa', 'segment')
EVENT_COLUMNS = ('group', 'buoy', 'source_file', 'source_line', 'time', 'action', 'reason',
                 'source_flag', 'previous_time', 'interval_s', 'speed_m_s')


@dataclass(frozen=True)
class Fix:
    """One source row, including a physical line number for the QC receipt."""

    line: int
    time: datetime | None
    lat: float | None = None
    lon: float | None = None
    reason: str | None = None
    flag: str = ""


@dataclass(frozen=True)
class Point:
    fix: Fix
    segment: int


@dataclass(frozen=True)
class QCEvent:
    fix: Fix
    action: str
    reason: str
    previous_time: datetime | None = None
    interval_s: float | None = None
    speed_m_s: float | None = None


def _utc(raw: str) -> datetime:
    value = datetime.fromisoformat(raw)
    # Both archives document UTC for timestamps printed without an offset.
    return value.replace(tzinfo=timezone.utc) if value.tzinfo is None else value.astimezone(timezone.utc)


def _fix(line: int, fields: dict, columns: tuple[str, str, str], *, flag_column: str | None) -> Fix:
    time_key, lat_key, lon_key = columns
    flag = (fields.get(flag_column) or "").strip() if flag_column else ""
    try:
        timestamp = fields[time_key].strip()
        if "T" not in timestamp and " " not in timestamp:
            raise ValueError("missing time-of-day")
        time = _utc(timestamp)
    except (AttributeError, ValueError):
        return Fix(line, None, reason="invalid_timestamp", flag=flag)
    if None in fields or any(value is None for value in fields.values()):
        return Fix(line, time, reason="malformed_row", flag=flag)
    if flag_column and flag != "0":
        reason = "position_flag" if flag.isdecimal() else "invalid_position_flag"
        return Fix(line, time, reason=reason, flag=flag)
    lat, lon = (fields[key].strip() for key in (lat_key, lon_key))
    if not lat or not lon:
        return Fix(line, time, reason="missing_coordinate", flag=flag)
    try:
        lat, lon = float(lat), float(lon)
        if not (math.isfinite(lat) and 50 <= lat <= 90 and math.isfinite(lon) and -180 <= lon <= 180):
            raise ValueError("out of bounds")
    except ValueError:
        return Fix(line, time, reason="invalid_coordinate", flag=flag)
    # Preserve parsed longitude precision instead of modulo-shifting valid values.
    return Fix(line, time, lat, -180.0 if lon == 180 else lon, flag=flag)


def read_fixes(path: Path, format_name: str) -> list[Fix]:
    """Read ADC CSV or PANGAEA TAB observations, preserving actual UTC samples."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        flag, skip, delimiter = None, 0, ","
        if format_name == "adc":
            columns = ("datetime", "latitude", "longitude")
        elif format_name in {"pangaea", "pangaea_qf"}:
            columns = ("Date/Time", "Latitude", "Longitude")
            flag = "QF pos" if format_name == "pangaea_qf" else None
            delimiter = "\t"
            for skip, line in enumerate(stream, 1):
                if line.strip() == "*/":
                    break
            else:
                raise ValueError(f"{path.name}: no PANGAEA metadata terminator")
        else:
            raise ValueError(f"Unsupported observation format: {format_name}")
        rows = csv.DictReader(stream, delimiter=delimiter)
        header = rows.fieldnames
        if (not header or not set(columns).issubset(header) or
                ("QF pos" in header) != (flag is not None)):
            raise ValueError(f"{path.name}: unexpected observation columns")
        return [_fix(skip + rows.line_num, row, columns, flag_column=flag) for row in rows]


def _elapsed(a: Fix, b: Fix) -> float:
    assert a.time is not None and b.time is not None
    return (b.time - a.time).total_seconds()


def _speed(a: Fix, b: Fix, elapsed: float) -> float:
    assert a.lat is not None and a.lon is not None and b.lat is not None and b.lon is not None
    a_lat, b_lat = math.radians(a.lat), math.radians(b.lat)
    dlon = math.radians(math.remainder(b.lon - a.lon, 360.0))
    x = math.sin((b_lat - a_lat) / 2) ** 2
    x += math.cos(a_lat) * math.cos(b_lat) * math.sin(dlon / 2) ** 2
    return 2.0 * EARTH_RADIUS_M * math.asin(math.sqrt(min(x, 1.0))) / elapsed


def quality_control(fixes: list[Fix], *, cadence_s: int) -> tuple[list[Point], list[QCEvent]]:
    """Return strictly increasing fixes and break support at rejected rows or gaps.

    Use original row order. Reject all rows sharing a duplicate timestamp. Reject
    an isolated speed spike only when its two flanking fixes agree; otherwise a
    high-speed step breaks the track without assigning blame to either endpoint.
    """
    if cadence_s <= 0:
        raise ValueError("Native cadence must be positive")
    gap = GAP_FACTOR * cadence_s
    duplicate_counts = Counter(f.time for f in fixes if f.time is not None)
    reasons, latest = [], None
    for f in fixes:
        reason = f.reason
        if f.time is not None:
            if duplicate_counts[f.time] > 1:
                reason = "duplicate_timestamp"
            elif latest is not None and f.time < latest:
                reason = "nonmonotonic_time"
            latest = f.time if latest is None else max(f.time, latest)
        reasons.append(reason)

    points: list[Point] = []
    events: list[QCEvent] = []
    previous, segment = None, 0
    for i, (fix, reason) in enumerate(zip(fixes, reasons)):
        if reason:
            events.append(QCEvent(fix, "reject", reason, previous.time if previous else None))
            previous = None
            continue
        if previous is not None:
            dt = _elapsed(previous, fix)
            if dt > gap:
                events.append(QCEvent(fix, "break", "native_gap", previous.time, dt))
                previous = None
            else:
                speed = _speed(previous, fix, dt)
                if speed > SPEED_LIMIT_M_S:
                    if i + 1 < len(fixes) and reasons[i + 1] is None:
                        following = fixes[i + 1]
                        next_dt = _elapsed(fix, following)
                        if (next_dt <= gap and _speed(fix, following, next_dt) > SPEED_LIMIT_M_S
                                and _speed(previous, following, dt + next_dt) <= SPEED_LIMIT_M_S):
                            events.append(QCEvent(fix, "reject", "isolated_speed_spike", previous.time, dt, speed))
                            previous = None
                            continue
                    events.append(QCEvent(fix, "break", "speed_discontinuity", previous.time, dt, speed))
                    previous = None
        if previous is None:
            segment += 1
        points.append(Point(fix, segment))
        previous = fix
    return points, events


def _iso(value: datetime | None) -> str | None:
    return value.isoformat().replace('+00:00', 'Z') if value is not None else None


def _verify(payload: bytes, spec: dict[str, Any]) -> None:
    if len(payload) != spec['size_bytes']:
        raise ValueError(f"{spec['file']}: byte count mismatch (received {len(payload)})")
    if hashlib.sha256(payload).hexdigest() != spec['sha256']:
        raise ValueError(f"{spec['file']}: SHA-256 mismatch")


def _input_file(raw_dir: Path, spec: dict[str, Any], download: bool) -> Path:
    name = spec['file']
    if not name or Path(name).name != name or name == '..':
        raise ValueError(f'Invalid raw filename: {name!r}')
    path = raw_dir / name
    size = spec['size_bytes']
    if not isinstance(size, int) or size <= 0:
        raise ValueError(f'{name}: manifest size must be a positive integer')
    if path.exists():
        with path.open('rb') as stream:
            _verify(stream.read(size + 1), spec)
    elif download:
        with urlopen(spec['url'], timeout=30) as response:
            data = response.read(size + 1)
        _verify(data, spec)
        raw_dir.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as stream:
            stream.write(data)
    else:
        raise FileNotFoundError(f'{name}: missing raw file; run again with --download')
    return path


def _process_track(path: Path, spec: dict[str, Any], start: datetime, end: datetime):
    fixes = read_fixes(path, spec['format'])
    source_times = [f.time for f in fixes if f.time is not None]
    if not source_times:
        raise ValueError(f'{path.name}: no valid source timestamps')
    first, last = _iso(min(source_times)), _iso(max(source_times))
    for key, endpoint in [('source_start_utc', first), ('source_end_utc', last)]:
        if key in spec and endpoint != spec[key]:
            raise ValueError(f'{path.name}: {key} disagrees with manifest')

    cadence = spec['cadence_s']
    in_window = [f for f in fixes if f.time is None or start <= f.time < end]
    points, events = quality_control(in_window, cadence_s=cadence)
    if not points:
        raise ValueError(f'{path.name}: no QC-passing observations in the campaign window')
    reasons = Counter(event.reason for event in events if event.action == 'reject')
    breaks = Counter(event.reason for event in events if event.action == 'break')
    intervals = Counter(_elapsed(a.fix, b.fix) for a, b in zip(points, points[1:]) if a.segment == b.segment)
    counts = Counter(point.segment for point in points)
    return points, events, {
        'group': spec['group'], 'buoy': spec['buoy'], 'source_file': path.name, 'sha256': spec['sha256'],
        'source_rows': len(fixes), 'source_start_utc': first, 'source_end_utc': last,
        'outside_window': len(fixes) - len(in_window), 'rejected_rows': sum(reasons.values()),
        'rejection_reasons': dict(reasons), 'break_reasons': dict(breaks), 'retained_rows': len(points),
        'first_utc': _iso(points[0].fix.time), 'last_utc': _iso(points[-1].fix.time),
        'lat_bounds_deg': [min(p.fix.lat for p in points), max(p.fix.lat for p in points)],
        'segments': len(counts), 'longest_segment_rows': max(counts.values()),
        'cadence_s': cadence, 'gap_cutoff_s': GAP_FACTOR * cadence,
        'native_gap_max_s': max((e.interval_s for e in events if e.reason == 'native_gap'), default=None),
        'most_common_retained_intervals_s': intervals.most_common(5),
    }


def ingest(manifest: Path, raw_dir: Path, output_dir: Path, *, download: bool = False) -> dict[str, Any]:
    """Acquire/check pinned files and produce deterministic observations and QC receipts."""
    definition = manifest.read_bytes()
    config = json.loads(definition)
    if config['schema_version'] != 1 or not config['tracks']:
        raise ValueError('Unsupported or empty observation manifest')
    windows = {group: tuple(map(_utc, bounds)) for group, bounds in config['windows_utc'].items()}
    keys = [(s['group'], s['buoy']) for s in config['tracks']]
    raw_names = [s['file'] for s in config['tracks'] + config.get('metadata_files', [])]
    if len(set(keys)) != len(keys) or len(set(raw_names)) != len(raw_names):
        raise ValueError('Repeated track or raw filename in observation manifest')
    for group, (start, end) in windows.items():
        if group not in {'mosaic', 'icebird'} or end <= start:
            raise ValueError(f'Invalid group or analysis window: {group}')
    metadata = config.get('metadata_files', [])
    for entry in metadata:
        _input_file(raw_dir, entry, download)

    all_tracks = []
    for entry in sorted(config['tracks'], key=lambda e: (e['group'], e['buoy'])):
        path = _input_file(raw_dir, entry, download)
        all_tracks.append(_process_track(path, entry, *windows[entry['group']]))
    stats = [s for _, _, s in all_tracks]
    group_stats = {}
    for group in sorted({s['group'] for s in stats}):
        sites = [s for s in stats if s['group'] == group]
        group_stats[group] = {
            'buoys': len(sites), 'first_utc': min(s['first_utc'] for s in sites),
            'last_utc': max(s['last_utc'] for s in sites),
            **{key: sum(s[key] for s in sites) for key in
               ('source_rows', 'outside_window', 'rejected_rows', 'retained_rows', 'segments')},
        }
    report = {
        'schema_version': 1, 'manifest_sha256': hashlib.sha256(definition).hexdigest(),
        'windows_utc': config['windows_utc'], 'groups': group_stats, 'tracks': stats,
        'qc': {'gap_factor': GAP_FACTOR, 'speed_limit_m_s': SPEED_LIMIT_M_S,
               'sphere_radius_m': EARTH_RADIUS_M, 'interpolation': 'none'},
        'ice_screen': {'status': 'not_applied', 'probable_open_water_observations': None,
                       'missing_concentration_observations': None,
                       'note': 'Position QC does not establish continued ice attachment. Apply an '
                               'independent support-aware retrospective SIC screen in analysis and '
                               'distinguish probable open water from missing concentration.'},
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.observation-stage-', dir=output_dir) as tmp:
        stage = Path(tmp)
        with ((stage / 'observations.csv').open('w', encoding='utf-8', newline='') as obs_file,
              (stage / 'observations_qc_events.csv').open('w', encoding='utf-8', newline='') as event_file):
            out, audit = (csv.writer(f, lineterminator='\n') for f in (obs_file, event_file))
            out.writerow(OBS_COLUMNS)
            audit.writerow(EVENT_COLUMNS)
            for points, events, s in all_tracks:
                group, buoy = s['group'], s['buoy']
                out.writerows((group, buoy, _iso(p.fix.time), p.fix.lat, p.fix.lon,
                               '', '', f'{group}:{buoy}:{p.segment:04d}') for p in points)
                audit.writerows((group, buoy, s['source_file'], e.fix.line, _iso(e.fix.time),
                                 e.action, e.reason, e.fix.flag, _iso(e.previous_time),
                                 e.interval_s, e.speed_m_s) for e in events)
        report['artifacts_sha256'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in stage.iterdir()}
        (stage / 'observations_qc.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n', encoding='utf-8')
        for name in ('observations.csv', 'observations_qc_events.csv', 'observations_qc.json'):
            (stage / name).replace(output_dir / name)
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=Path('data/observations_manifest.json'))
    parser.add_argument('--raw-dir', type=Path, default=Path('data/raw'))
    parser.add_argument('--output-dir', type=Path, default=Path('data/processed'))
    parser.add_argument('--download', action='store_true', help='Fetch missing checksum-pinned source files')
    args = parser.parse_args(argv)
    try:
        receipt = ingest(args.manifest, args.raw_dir, args.output_dir, download=args.download)
    except (OSError, KeyError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    for group, stats in receipt['groups'].items():
        print(f"{group}: {stats['retained_rows']} retained observations from {stats['buoys']} buoys")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
