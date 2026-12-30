"""Uncalibrated dynamic drift scenario experiments."""

from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import tomllib
from collections import defaultdict
from dataclasses import asdict, dataclass
from datetime import date
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyproj
from pyproj import Geod

from .forcing import WindField
from .models import Parameters, simulate

_GEOD = Geod(ellps='WGS84')
REFERENCE_STEP_S = 60
MAX_STEP_S = 75
HOLDOUTS = {'temporal_test': 'mosaic', 'external_test': 'icebird'}
MIN_ISSUE_SPACING_S = 72 * 3600
RADIAL_PERCENTILES = (50, 80, 90, 95)
RANGES = {
    'wind_scale': (0.80, 1.20), 'wind_clockwise_deg': (-15, 15),
    'ca_scale': (0.75, 1.25), 'cw_scale': (0.75, 1.25), 'thickness_m': (0.65, 1.60),
    'current_e_ms': (-0.08, 0.08), 'current_n_ms': (-0.08, 0.08),
    'start_e_m': (-500, 500), 'start_n_m': (-500, 500),
    'velocity_e_ms': (-0.04, 0.04), 'velocity_n_ms': (-0.04, 0.04),
}


@dataclass(frozen=True)
class Case:
    case_id: str
    split: str
    group: str
    buoy: str
    nominal_day: str
    t0_s: float
    lat0: float
    lon0: float
    u0_ms: float
    v0_ms: float
    sic_status: str = ''


@dataclass(frozen=True)
class Perturbation:
    """Fixed quantities applied per trajectory in its local tangent frame."""

    wind_scale: float = 1
    wind_clockwise_deg: float = 0
    ca_scale: float = 1
    cw_scale: float = 1
    thickness_m: float = 1
    current_e_ms: float = 0
    current_n_ms: float = 0
    start_e_m: float = 0
    start_n_m: float = 0
    velocity_e_ms: float = 0
    velocity_n_ms: float = 0


def _geod(method, *args):
    """WGS84 operations with explicit broadcasting and stable singleton shape."""
    args = np.broadcast_arrays(*args)
    if args[0].size == 1:
        return tuple(np.reshape(x, args[0].shape) for x in method(*(x.item() for x in args)))
    return method(*args)


def propagate(cases, perturbations, wind, leads, *, step_s=REFERENCE_STEP_S):
    """Run the native dynamic RK4 model for aligned case/scenario columns."""
    if len(cases) != len(perturbations) or not cases:
        raise ValueError('case and perturbation axes must be aligned and nonempty')
    if not np.isfinite(step_s) or not 0 < step_s <= MAX_STEP_S:
        raise ValueError(f'RK4 step cap must lie in (0, {MAX_STEP_S}] s')
    t, p, l, u, v = (np.array([getattr(case, field) for case in cases], dtype=float)
                     for field in ('t0_s', 'lat0', 'lon0', 'u0_ms', 'v0_ms'))
    columns = {name: np.array([getattr(s, name) for s in perturbations])
               for name in Perturbation.__dataclass_fields__}
    if not np.all(np.isfinite(list(columns.values()))):
        raise ValueError('scenario inputs must be finite')
    e, n = columns['start_e_m'], columns['start_n_m']
    shifted = (e != 0) | (n != 0)
    if shifted.any():
        bearing = np.rad2deg(np.arctan2(e[shifted], n[shifted]))
        l[shifted], p[shifted], _ = _geod(_GEOD.fwd, l[shifted], p[shifted], bearing,
                                          np.hypot(e[shifted], n[shifted]))
    uv = np.column_stack((u + columns['velocity_e_ms'], v + columns['velocity_n_ms']))
    currents = np.column_stack((columns['current_e_ms'], columns['current_n_ms']))
    current_sample = None
    if np.any(currents):
        def current_sample(t_s, lat, lon):
            return currents

    factor, angle = columns['wind_scale'], np.deg2rad(columns['wind_clockwise_deg'])
    wind_sample = wind
    if np.any(factor != 1) or np.any(angle):
        c, s = factor * np.cos(angle), factor * np.sin(angle)

        def wind_sample(t_s, lat, lon):
            east, north = np.asarray(wind(t_s, lat, lon)).T
            return np.column_stack((c * east + s * north, c * north - s * east))

    nominal = Parameters()
    params = Parameters(ca=nominal.ca * columns['ca_scale'], cw=nominal.cw * columns['cw_scale'],
                        thickness_m=columns['thickness_m'])
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        lat, lon = simulate('dynamic', t, p, l, uv, wind_sample, leads, params=params,
                            max_step_s=step_s, method='rk4', current=current_sample)
    bad = ~(np.isfinite(lat) & np.isfinite(lon) & (np.abs(lat) <= 90) & (np.abs(lon) <= 180))
    if bad.any():
        row, col = np.argwhere(bad)[0]
        raise ValueError(f'unsupported or nonfinite trajectory for {cases[col].case_id}, '
                         f'column {col}, at {leads[row]:g} h (step cap {step_s:g} s)')
    return lat, lon


def draw_members(n, seed):
    """Independent uniform draws in declared column order, shared across cases."""
    if n < 2:
        raise ValueError('at least two ensemble members are required')
    lo, hi = np.asarray(list(RANGES.values())).T
    draws = np.random.Generator(np.random.PCG64(seed)).uniform(lo, hi, size=(n, len(lo)))
    return [Perturbation(**dict(zip(RANGES, row))) for row in draws]


def select_systematic(cases, per_split):
    """Use 72 h spacing on the issue clock and rank midpoints on the day grid."""
    if per_split < 1:
        raise ValueError('per_split must be positive')
    chosen = []
    for split, group in HOLDOUTS.items():
        by_day = {}
        for c in cases:
            if c.split == split and c.group == group:
                by_day.setdefault(c.nominal_day, []).append(c)
        spaced, last_start = [], -np.inf
        for day in sorted(by_day):
            available = sorted((c for c in by_day[day] if c.t0_s - last_start >= MIN_ISSUE_SPACING_S),
                               key=lambda c: (c.buoy, c.case_id))
            if available:
                picked = available[len(spaced) % len(available)]
                spaced.append(picked)
                last_start = picked.t0_s
        n = min(len(spaced), per_split)
        chosen.extend(spaced[(2 * i + 1) * len(spaced) // (2 * n)] for i in range(n))
    return chosen


def thin_forcing(wind):
    """Retain every second archive row; native time gaps remain unsupported."""
    if len(wind.time_s[::2]) < 2 or np.any(np.diff(wind.time_s) < wind.cadence_s):
        raise ValueError('need at least two retained knots and nominal-or-longer source separations')
    return WindField(wind.time_s[::2], wind.lat, wind.lon,
                     wind.u10[::2], wind.v10[::2], wind.sic[::2], cadence_s=2 * wind.cadence_s)


def _distance_km(lat, lon, lat2, lon2):
    return _geod(_GEOD.inv, lon, lat, lon2, lat2)[2] / 1000


def radial_diagnostics(lat, lon, obs_lat, obs_lon):
    """Empirical radial quantiles around spherical vector mean; WGS84 distances."""
    lat, lon = np.asarray(lat), np.asarray(lon)
    if lat.ndim != 1 or lat.size < 2 or lat.shape != lon.shape:
        raise ValueError('radial diagnostics require an aligned member axis with at least two members')
    if not np.all(np.isfinite([obs_lat, obs_lon])) or not np.all(np.isfinite([lat, lon])):
        raise ValueError('radial diagnostics require finite points')
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    x = np.mean(np.cos(phi) * np.cos(lam))
    y = np.mean(np.cos(phi) * np.sin(lam))
    z = np.mean(np.sin(phi))
    if np.linalg.norm((x, y, z)) < 1e-10:
        raise ValueError('spherical ensemble center is undefined')
    p, l = np.rad2deg([np.arctan2(z, np.hypot(x, y)), np.arctan2(y, x)])
    l = (l + 180) % 360 - 180
    radii = np.percentile(_distance_km(p, l, lat, lon), RADIAL_PERCENTILES, method='linear')
    error = float(_distance_km(p, l, obs_lat, obs_lon))
    out = {'center_lat': float(p), 'center_lon': float(l), 'center_error_km': error}
    for q, radius in zip(RADIAL_PERCENTILES, radii):
        out[f'radius_p{q}_km'] = float(radius)
        out[f'hit_p{q}'] = bool(error <= radius)
    return out


HORIZONS = (6, 12, 24, 48, 72)
ROLES = ('physical_win', 'persistence_win', 'changing_wind')
HOURLY = tuple(range(HORIZONS[-1] + 1))
ENSEMBLE_CASE_BATCH = 4


def study_roles(run, explicit=None):
    """Take the study's preselected IDs, or three explicit IDs in role order."""
    ids = explicit if explicit is not None else [run['case_studies'][r]['case_id'] for r in ROLES]
    if len(ids) != len(ROLES) or len(set(ids)) != len(ROLES) or not all(ids):
        raise ValueError('need three distinct case IDs in physical win, persistence win, changing wind order')
    return dict(zip(ids, ROLES))


def _case_rows(path):
    text_fields = ('case_id', 'split', 'group', 'buoy', 'nominal_day')
    float_fields = ('t0_s', 'lat0', 'lon0', 'u0_ms', 'v0_ms')
    cases = {}
    with path.open(newline='', encoding='utf8') as stream:
        reader = csv.DictReader(stream)
        if not set((*text_fields, *float_fields, 'sic_status')).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: missing case columns')
        for row in reader:
            if row['case_id'] in cases or not all(row[k] for k in text_fields):
                raise ValueError(f'{path}:{reader.line_num}: duplicate or empty case identity')
            c = Case(*(row[k] for k in text_fields), *(float(row[k]) for k in float_fields), row['sic_status'])
            date.fromisoformat(c.nominal_day)
            if (not np.all(np.isfinite([getattr(c, k) for k in float_fields]))
                    or abs(c.lat0) > 90 or abs(c.lon0) > 180):
                raise ValueError(f'{path}:{reader.line_num}: invalid numeric initialization')
            if c.split in HOLDOUTS and c.group != HOLDOUTS[c.split]:
                raise ValueError(f'{path}:{reader.line_num}: inconsistent campaign and holdout split')
            if c.sic_status not in ('supported', 'missing'):
                raise ValueError(f'{path}:{reader.line_num}: invalid SIC status for accepted case')
            cases[c.case_id] = c
    return cases


def _observations(path, targets):
    required = {'case_id', 'split', 'group', 'buoy', 'model', 'horizon_h', 'obs_lat', 'obs_lon'}
    obs = {}
    with path.open(newline='', encoding='utf8') as stream:
        reader = csv.DictReader(stream)
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: missing paired endpoint columns')
        for row in reader:
            cid = row['case_id']
            if cid not in targets or row['model'] != 'dynamic':
                continue
            case = targets[cid]
            if any(row[k] != getattr(case, k) for k in ('split', 'group', 'buoy')):
                raise ValueError(f'{path}:{reader.line_num}: paired case metadata disagrees with case table')
            lead = int(row['horizon_h'])
            lat, lon = float(row['obs_lat']), float(row['obs_lon'])
            if ((cid, lead) in obs or lead not in HORIZONS or not np.all(np.isfinite([lat, lon]))
                    or abs(lat) > 90 or abs(lon) > 180):
                raise ValueError(f'{path}:{reader.line_num}: duplicate or invalid dynamic endpoint')
            obs[cid, lead] = lat, lon
    missing = {(cid, lead) for cid in targets for lead in HORIZONS} - obs.keys()
    if missing:
        raise ValueError(f'{path}: missing dynamic endpoints (case_id, horizon_h): {sorted(missing)}')
    return obs


def _csv(path, rows):
    with path.open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def _case_meta(case, systematic, roles):
    return {'case_id': case.case_id, 'split': case.split, 'group': case.group, 'buoy': case.buoy,
            'nominal_day': case.nominal_day, 'sic_status': case.sic_status, 'systematic': case.case_id in systematic,
            'selected_role': roles.get(case.case_id, '')}


def _ensemble_output(path, cases, system_ids, roles, members, wind, obs):
    output, row_count = [], 0
    with path.open('w', newline='', encoding='utf8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['case_id', 'lead_h', 'member', 'lat', 'lon'])
        for start in range(0, len(cases), ENSEMBLE_CASE_BATCH):
            batch = cases[start:start + ENSEMBLE_CASE_BATCH]
            lat, lon = propagate([c for c in batch for _ in members], members * len(batch),
                                 wind, HOURLY)
            for i, case in enumerate(batch):
                columns = slice(i * len(members), (i + 1) * len(members))
                cid = case.case_id
                saved_leads = HOURLY if cid in roles else (0, *HORIZONS)
                for lead in saved_leads:
                    writer.writerows((cid, lead, j, float(p), float(l)) for j, (p, l) in enumerate(
                        zip(lat[lead, columns], lon[lead, columns])))
                row_count += len(saved_leads) * len(members)
                for lead in HORIZONS:
                    p, l = obs[cid, lead]
                    diag = radial_diagnostics(lat[lead, columns], lon[lead, columns], p, l)
                    output.append({**_case_meta(case, system_ids, roles), 'lead_h': lead,
                                   'n_members': len(members), 'obs_lat': p, 'obs_lon': l, **diag})
    return output, row_count


def _scenario_output(cases, system_ids, roles, wind, thin, obs):
    nominal = Perturbation()
    oat = [('nominal', 'nominal', 0, nominal)]
    for factor, limits in RANGES.items():
        for side, value in zip(('low', 'high'), limits):
            oat.append((f'{factor}:{side}', factor, value, Perturbation(**{factor: value})))
    lat, lon = propagate([c for c in cases for _ in oat], [s[3] for s in oat] * len(cases),
                         wind.sample, HOURLY)
    lat, lon = (x.reshape(len(HOURLY), len(cases), len(oat)) for x in (lat, lon))
    reference = (lat[:, :, 0], lon[:, :, 0])
    cadence_h = wind.cadence_s / 3600
    evaluations = [(tag, factor, value, REFERENCE_STEP_S, cadence_h, lat[:, :, i], lon[:, :, i])
                   for i, (tag, factor, value, _) in enumerate(oat)]
    for step_s in (30, 75):
        p, l = propagate(cases, [nominal] * len(cases), wind.sample, HOURLY, step_s=step_s)
        evaluations.append((f'rk4_step_s:{step_s}', 'rk4_step_s', step_s, step_s, cadence_h, p, l))
    p, l = propagate(cases, [nominal] * len(cases), thin.sample, HOURLY)
    thin_h = thin.cadence_s / 3600
    evaluations.append(('forcing_interval_h:2x', 'forcing_interval_h', thin_h,
                        REFERENCE_STEP_S, thin_h, p, l))

    result = []
    for tag, factor, value, step_s, forcing_h, lat, lon in evaluations:
        if 3600 % step_s:
            raise ValueError('reporting exact uniform steps requires a divisor of one hour')
        for lead in HORIZONS:
            pref, lref = reference[0][lead], reference[1][lead]
            op, ol = np.array([obs[c.case_id, lead] for c in cases]).T
            shift = _distance_km(pref, lref, lat[lead], lon[lead])
            ref_error = _distance_km(pref, lref, op, ol)
            error = _distance_km(lat[lead], lon[lead], op, ol)
            for i, case in enumerate(cases):
                result.append({**_case_meta(case, system_ids, roles), 'lead_h': lead,
                               'scenario': tag, 'factor': factor, 'scenario_value': value,
                               'rk4_step_s': step_s, 'rk4_substeps': lead * (3600 // step_s),
                               'forcing_interval_h': forcing_h, 'lat': float(lat[lead, i]),
                               'lon': float(lon[lead, i]), 'endpoint_shift_km': float(shift[i]),
                               'nominal_error_km': float(ref_error[i]), 'error_km': float(error[i]),
                               'error_change_km': float(error[i] - ref_error[i])})
    return result


def _coverage_summary(rows):
    report = []
    for split, group in [*HOLDOUTS.items(), ('pooled', 'pooled')]:
        for lead in HORIZONS:
            cells = [r for r in rows if r['systematic'] and r['lead_h'] == lead
                     and split in ('pooled', r['split'])]
            center_errors = [r['center_error_km'] for r in cells]
            for q in RADIAL_PERCENTILES:
                hits = sum(r[f'hit_p{q}'] for r in cells)
                report.append({'split': split, 'group': group, 'lead_h': lead, 'radial_percentile': q,
                               'n_cases': len(cells), 'n_hits': hits, 'coverage_fraction': hits / len(cells),
                               'n_sic_missing': sum(r['sic_status'] == 'missing' for r in cells),
                               'median_radius_km': float(np.median([r[f'radius_p{q}_km'] for r in cells])),
                               'median_center_error_km': float(np.median(center_errors))})
    return report


def _sensitivity_summary(rows):
    groups = defaultdict(list)
    for row in rows:
        if row['systematic']:
            key = (row['scenario'], row['factor'], row['scenario_value'], row['lead_h'])
            groups[(row['split'], *key)].append(row)
            groups[('pooled', *key)].append(row)
    report = []
    for (split, scenario, factor, value, lead), cells in sorted(groups.items()):
        shift = [r['endpoint_shift_km'] for r in cells]
        report.append({'split': split, 'group': HOLDOUTS.get(split, 'pooled'), 'lead_h': lead,
                       'scenario': scenario, 'factor': factor, 'scenario_value': value,
                       'n_cases': len(cells), 'median_shift_km': float(np.median(shift)),
                       'p90_shift_km': float(np.percentile(shift, 90)),
                       'median_error_change_km': float(np.median([r['error_change_km'] for r in cells]))})
    return report


def _output_path(path):
    if '..' in path.parts:
        raise ValueError('output must not contain parent traversal')
    path = path.absolute()
    if any(x.is_symlink() for x in (path, *path.parents)) or (path.exists() and not path.is_dir()):
        raise ValueError('output must be a real directory path without symlinks')
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cases', type=Path, default=Path('results/cases.csv'))
    parser.add_argument('--paired', type=Path, default=Path('results/paired.csv'))
    parser.add_argument('--forcing', type=Path, default=Path('data/processed/era5_wb2.npz'))
    parser.add_argument('--config', type=Path, default=Path('configs/study.toml'))
    parser.add_argument('--run', type=Path, default=Path('results/run.json'),
                        help='primary manifest with selected case IDs and parent-input hashes')
    parser.add_argument('--output', type=Path, default=Path('results/uncertainty'))
    parser.add_argument('--members', type=int, default=128, help='128–256')
    parser.add_argument('--per-split', type=int, default=8, help='maximum spaced issues per holdout, 1–16')
    parser.add_argument('--selected-case', action='append',
                        help='override with three: physical win, persistence win, then changing wind')
    parser.add_argument('--fixture', action='store_true', help='label synthetic test material explicitly')
    args = parser.parse_args(argv)
    if not 128 <= args.members <= 256 or not 1 <= args.per_split <= 16:
        parser.error('use 128–256 members and 1–16 systematic cases per split')
    out = _output_path(args.output)
    if args.fixture and out == Path('results/uncertainty').absolute():
        parser.error('--fixture requires a separate --output directory')
    inputs = {'cases': args.cases, 'paired': args.paired, 'forcing': args.forcing, 'config': args.config}
    if args.selected_case is None:
        inputs['run'] = args.run
    pins = {}
    for key, path in inputs.items():
        with path.open('rb') as f:
            pins[key] = {'file': path.name, 'sha256': file_digest(f, 'sha256').hexdigest()}
    config = tomllib.loads(args.config.read_text(encoding='utf8'))['experiment']
    if tuple(config['horizons_h']) != HORIZONS:
        parser.error(f'config horizons must be {HORIZONS}')
    run = None
    if args.selected_case is None:
        run = json.loads(args.run.read_text(encoding='utf8'))
        expected = {'cases': run['outputs_sha256']['cases.csv'], 'paired': run['outputs_sha256']['paired.csv'],
                    'forcing': run['inputs_sha256']['era5_wb2.npz'], 'config': run['inputs_sha256']['study.toml']}
        for key, digest in expected.items():
            if pins[key]['sha256'] != digest:
                raise ValueError(f'{key} input does not match the primary run manifest')
    roles = study_roles(run, args.selected_case)
    cases = _case_rows(args.cases)
    if any(cid not in cases or cases[cid].split not in HOLDOUTS for cid in roles):
        parser.error('selected case IDs must all exist in the held-out case table')
    systematic = {c.case_id: c for c in select_systematic(cases.values(), args.per_split)}
    if {c.split for c in systematic.values()} != HOLDOUTS.keys():
        parser.error('both campaigns require eligible holdout cases')
    targets = systematic | {cid: cases[cid] for cid in roles}
    obs = _observations(args.paired, targets)
    order = sorted(targets.values(), key=lambda c: (c.split, c.t0_s, c.case_id))
    members = draw_members(args.members, config['random_seed'])
    wind = WindField.from_npz(args.forcing)
    thin = thin_forcing(wind)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.staging-', dir=out) as tmp:
        tmp = Path(tmp)
        coverage_rows, n_trajectory_rows = _ensemble_output(tmp / 'ensembles.csv', order, systematic,
                                                              roles, members, wind.sample, obs)
        scenario_rows = _scenario_output(order, systematic, roles, wind, thin, obs)
        coverage, sensitivity = _coverage_summary(coverage_rows), _sensitivity_summary(scenario_rows)
        for file, rows in [('members.csv', [{'member': j, **asdict(x)} for j, x in enumerate(members)]),
                           ('coverage_cases.csv', coverage_rows), ('coverage.csv', coverage),
                           ('sensitivity_cases.csv', scenario_rows), ('sensitivity.csv', sensitivity),
                           ('sample.csv', [_case_meta(c, systematic, roles) | {'t0_s': c.t0_s} for c in order])]:
            _csv(tmp / file, rows)
        meta = {
            'schema_version': 1, 'evidence': 'synthetic_fixture' if args.fixture else 'collocated_holdout_hindcast',
            'model': 'uncalibrated dynamic scenario ensemble; spread is not probability',
            'current': 'zero-current nominal, hypothetical prescribed EN offsets only; no observed current',
            'inputs': pins, 'horizons_h': HORIZONS, 'members': len(members), 'seed': config['random_seed'],
            'design': 'independent uniform PCG64 draws, shared across cases, fixed per trajectory',
            'range_column_order': list(RANGES), 'ranges': RANGES, 'nominal': asdict(Parameters()),
            'rk4_step_s': REFERENCE_STEP_S, 'rk4_control_steps_s': [30, 75],
            'native_forcing_interval_h': wind.cadence_s / 3600, 'thinned_forcing_interval_h': thin.cadence_s / 3600,
            'primary_rk4_step_s': None if run is None else run['settings']['dynamic_step_s'],
            'available_holdouts': {split: {
                'n_cases': sum(c.split == split for c in cases.values()),
                'n_sic_missing': sum(c.split == split and c.sic_status == 'missing' for c in cases.values()),
            } for split in HOLDOUTS},
            'minimum_issue_spacing_h': MIN_ISSUE_SPACING_S // 3600,
            'requested_systematic_per_split': args.per_split, 'systematic_cases': len(systematic),
            'systematic_case_ids': list(systematic), 'selected_cases': {role: cid for cid, role in roles.items()},
            'total_unique_cases': len(order), 'trajectory_rows': n_trajectory_rows,
            'coverage': coverage, 'sensitivity': sensitivity,
            'versions': {'python': platform.python_version(), 'numpy': np.__version__,
                         'pyproj': pyproj.__version__, 'proj': pyproj.proj_version_str},
        }
        (tmp / 'summary.json').write_text(json.dumps(meta, sort_keys=True, indent=2, allow_nan=False) + '\n',
                                          encoding='utf8')
        for p in sorted(tmp.iterdir(), key=lambda p: (p.name == 'summary.json', p.name)):
            os.replace(p, out / p.name)
    print(f"{meta['evidence']}: {len(order)} cases ({len(systematic)} systematic), "
          f"{len(members)} members/case, {n_trajectory_rows} trajectory rows in {out}")


if __name__ == '__main__':
    main()
