#!/usr/bin/env python3
"""Build the technical report from validated hindcast artifacts, not copied scores."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Geod

from floecast.models import EARTH_RADIUS_M, Parameters, simulate

ROOT = Path(__file__).resolve().parents[1]
MODELS = ('stationary', 'persistence', 'wind_reference', 'wind_calibrated', 'dynamic')
LABELS = dict(zip(MODELS, ('Stationary', 'Persistence', 'Wind reference', 'Wind calibrated', 'Dynamic')))
COLORS = dict(zip(MODELS, ('#53616e', '#664c9a', '#3a75a3', '#007768', '#a34525')))
STYLES = dict(zip(MODELS, (':', '--', '-.', '-', (0, (7, 2)))))
TESTS = {'temporal_test': 'MOSAiC temporal test', 'external_test': 'IceBird external test'}
SPLITS = {'calibration': 'Calibration', 'validation': 'Validation', **TESTS}
FILES = ('run.json', 'cases.csv', 'paired.csv', 'metrics.csv', 'bootstrap.csv', 'regimes.csv', 'trajectories.csv')
SAT = tuple(f'satellite_icebird_{suffix}' for suffix in ('manifest.json', 'windows.csv', 'metrics.csv'))
UQ = tuple(f'uncertainty/{name}' for name in ('summary.json', 'coverage_cases.csv', 'coverage.csv',
                                            'sensitivity_cases.csv', 'sensitivity.csv'))
KEY = ['split', 'model', 'horizon_h']
GEO = Geod(ellps='WGS84')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(path, columns):
    frame = pd.read_csv(path, dtype={k: str for k in ('case_id', 'buoy')}, keep_default_na=False,
                        na_values=['', 'nan', 'NaN'])
    require(set(columns) <= set(frame), f'{path.name}: missing columns {sorted(set(columns)-set(frame))}')
    require(not frame.empty, f'{path.name}: no records')
    return frame


def find_number(obj, names):
    if isinstance(obj, dict):
        for name in names:
            value = obj.get(name)
            if isinstance(value, (int, float)) and not isinstance(value, bool) and np.isfinite(value):
                return value
        for value in obj.values():
            result = find_number(value, names)
            if result is not None:
                return result
    return None


def read_results(source, config, fixture):
    missing = [p for p in FILES if not (source/p).is_file()]
    require(not missing, 'Missing evidence: ' + ', '.join(missing) if missing else '')
    meta = json.loads((source/'run.json').read_text())
    require((meta.get('evidence_kind') == 'fixture') == fixture,
            'Fixture evidence requires --fixture and may not enter a production build')
    cases = read_csv(source/'cases.csv', ['case_id', 'split', 'group', 'buoy', 'nominal_day',
                                         'issue_utc', 'sic_status', 'wind_turn_deg', 'lat0', 'lon0'])
    pairs = read_csv(source/'paired.csv', KEY+['case_id', 'error_km'])
    metrics = read_csv(source/'metrics.csv', KEY+['n', 'rmse_km', 'median_km', 'p90_km', 'p95_km', 'skill_rmse'])
    blocks = read_csv(source/'bootstrap.csv', KEY+['block_days'])
    regimes = read_csv(source/'regimes.csv', KEY+['regime_axis', 'regime', 'n', 'rmse_km', 'skill_rmse'])
    tracks = read_csv(source/'trajectories.csv', ['case_id', 'model', 'lead_h', 'lat', 'lon'])
    require(cases.case_id.notna().all() and cases.case_id.is_unique, 'Invalid/duplicate case IDs')
    require(set(cases.split) == set(SPLITS), 'Case splits do not match the study')
    require(set(cases.sic_status) <= {'supported', 'missing'}, 'Invalid SIC status in accepted cases')
    require(all((cases[cases.split == name].group == spec['group']).all() for name, spec in config['split'].items()),
            'Case campaign does not match the split')
    require(np.isfinite(pairs.error_km).all() and (pairs.error_km >= 0).all(), 'Invalid paired error')
    hz = config['experiment']['horizons_h']
    wide = pairs.pivot(index=['case_id', 'split'], columns=['model', 'horizon_h'], values='error_km')
    require(set(wide.columns) == {(m, h) for m in MODELS for h in hz} and wide.notna().all().all(),
            'Incomplete common case/model/horizon matrix')
    require(set(wide.index) == set(cases[['case_id', 'split']].itertuples(index=False, name=None)),
            'Pairing does not match cases')
    metrics = metrics.set_index(KEY).sort_index()
    require(metrics.index.is_unique, 'Duplicate metric keys')
    require(set(metrics.index) == {(s, m, h) for s in SPLITS for m in MODELS for h in hz},
            'Missing model metrics for the study matrix')
    for (split, model, h), table_row in metrics.iterrows():
        some = wide.xs(split, level='split')
        error = some[model, h]
        rmse, baseline = np.sqrt([np.mean(error**2), np.mean(some['persistence', h]**2)])
        median, p90, p95 = error.quantile([0.5, 0.9, 0.95])
        expected = dict(n=len(error), rmse_km=rmse, median_km=median, p90_km=p90, p95_km=p95,
                        skill_rmse=1-rmse/baseline if baseline else np.nan)
        for name, value in expected.items():
            require(np.isclose(value, table_row[name], rtol=1e-5, atol=1e-7, equal_nan=True),
                    f'{split}/{model}/{h}: inconsistent {name} in metrics.csv')
    blocks = blocks.set_index([*KEY, 'block_days'])
    require(blocks.index.is_unique, 'Duplicate block bootstrap keys')
    for split in TESTS:
        require(all((split, m, h, b) in blocks.index for m in MODELS for h in hz
                    for b in config['bootstrap']['block_days']), 'Incomplete held-out block bootstrap')
    match = meta.get('empirical_fit', meta.get('wind_fit', meta.get('calibration', meta)))
    alpha = find_number(match, ('alpha', 'wind_factor', 'fitted_alpha', 'wind_factor_fitted'))
    angle = find_number(match, ('turn_deg', 'theta_deg', 'fitted_turn_deg', 'turn_angle_deg', 'turn_deg_clockwise'))
    window = find_number(meta, ('persistence_window_h', 'selected_window_h', 'selected_persistence_window_h',
                               'selected_history_h', 'window_h'))
    require(alpha is not None and alpha >= 0 and angle is not None and abs(angle) <= 180,
            'Missing fitted empirical coefficient/turn in run.json')
    require(window in config['experiment']['persistence_windows_h'], 'Missing selected persistence window in run.json')
    if not fixture:
        require(set(meta['outputs_sha256']) == set(FILES) - {'run.json'}, 'Unbound result artifacts')
        require(all(sha(source / p) == d for p, d in meta['outputs_sha256'].items()), 'Results checksum mismatch')
        require(meta['n_initialisations'] == len(cases) and meta['n_valid_model_comparisons'] == len(pairs),
                'Run counts do not match the accepted case/model records')
        require(meta['settings'] == config['experiment'], 'Study config differs from executed settings')
    return cases, wide, metrics, blocks, regimes, tracks, alpha, angle, window, meta


def tex(s):
    escapes = {'\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#',
               '_': r'\_', '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}
    return ''.join(escapes.get(c, c) for c in str(s))


def number(x, places=2, sign=False):
    return f'{x:{"+" if sign else ""}.{places}f}' if np.isfinite(x) else '--'


def table(directory, name, rows):
    (directory/f'{name}.tex').write_text(''.join(' & '.join(map(str, row)) + r' \\' + '\n'
                                                 for row in rows) + '\\bottomrule\n')


def save(fig, directory, name):
    fig.savefig(directory/f'{name}.pdf', metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)


def diagnostics(directory):
    # Actual kernel executions on a controlled problem with analytic terminal longitude.
    t_end, k, offset, lon0 = 12_000., 1.7e-5, 20., 2.
    dt = np.array([1200, 600, 300])
    exact = (lon0+offset)*np.exp(1.5*k*t_end)-offset
    def wind(t, lat, lon):
        return np.stack((np.deg2rad(k*(lon+offset)*(1+t/t_end))*EARTH_RADIUS_M,
                         np.zeros_like(lon)), axis=-1)

    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.55), layout='constrained')
    vals = {}
    for method, color in [('euler', '#664c9a'), ('rk4', '#007768')]:
        error = []
        for step in dt:
            _, lons = simulate('empirical', 0, 0, lon0, [0, 0], wind, [0, t_end/3600],
                               params=Parameters(wind_factor=1, turn_deg=0), method=method, max_step_s=step)
            error.append(abs(np.deg2rad(lons[-1, 0]-exact))*EARTH_RADIUS_M)
        p = np.log2(error[-2]/error[-1])
        vals['EulerOrder' if method == 'euler' else 'RkOrder'] = number(p, 2)
        axes[0].loglog(dt, error, 'o-', label=f'{method.upper()} ($p={p:.2f}$)', color=color)
    axes[0].set(xlabel='Uniform step (s)', ylabel='Endpoint error (m)', title='A  Manufactured wind field')
    axes[0].legend(frameon=False)
    wind_speeds = np.array([8, 15, 25.])
    uv = np.column_stack((wind_speeds, np.zeros_like(wind_speeds)))
    points = {}
    for step in [300, 150, 75, 37.5, 2.5]:
        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            lat, lon = np.deg2rad(np.asarray(simulate('dynamic', 0, 84, [170]*len(uv), [0, 0], lambda *_: uv, [0, 6],
                params=Parameters(thickness_m=.3), max_step_s=step))[:, -1])
            points[step] = np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))
    for j, speed in enumerate(wind_speeds):
        steps = [37.5, 75, 150, 300]
        error = [EARTH_RADIUS_M*np.linalg.norm(points[s][j]-points[2.5][j]) for s in steps]
        axes[1].loglog(steps, error, ('o-', 's--', '^-.')[j], label=f'{speed:g} m/s')
        vals[f'Probe{["Light", "Medium", "Strong"][j]}'] = number(error[-1], 2)
    vals['ProbeStrongStatus'] = 'non-finite' if vals['ProbeStrong'] == '--' else vals['ProbeStrong'] + ' m'
    axes[1].set(xlabel='Uniform step (s)', ylabel='Endpoint difference (m)', title='B  Thin-ice stability probe')
    axes[1].legend(frameon=False)
    for ax in axes:
        ax.grid(alpha=.2, which='major')
    save(fig, directory, 'verification')
    return vals


def interval_columns(blocks):
    for lo, hi in [('skill_lo', 'skill_hi'), ('skill_low', 'skill_high'),
                   ('skill_rmse_lo', 'skill_rmse_hi'), ('skill_rmse_low', 'skill_rmse_high'),
                   ('skill_q025', 'skill_q975'), ('skill_rmse_q025', 'skill_rmse_q975'),
                   ('skill_lo95', 'skill_hi95')]:
        if {lo, hi} <= set(blocks):
            return lo, hi
    raise ValueError('Bootstrap table lacks recognised skill interval columns')


def performance(directory, metrics, blocks, hz, block_days):
    lo, hi = interval_columns(blocks)
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.25), sharex=True, sharey='row', layout='constrained')
    for j, (s, title) in enumerate(TESTS.items()):
        for m in MODELS:
            rows = metrics.loc[s, m].loc[hz]
            opts = dict(color=COLORS[m], ls=STYLES[m], marker='o', ms=3.1, lw=1.35, label=LABELS[m])
            axes[0, j].plot(hz, rows.rmse_km, **opts)
            axes[1, j].plot(hz, rows.skill_rmse, **opts)
            if m == 'wind_calibrated':
                ci = [blocks.loc[(s, m, h, block_days), [lo, hi]].to_numpy(dtype=float) for h in hz]
                axes[1, j].fill_between(hz, *np.asarray(ci).T, color=COLORS[m], alpha=.16, linewidth=0)
        axes[1, j].axhline(0, color='#222222', lw=.55)
        axes[0, j].set_title(title)
        axes[1, j].set(xlabel='Elapsed lead (h)', xticks=hz)
    axes[0, 0].set_ylabel('Endpoint RMSE (km)')
    axes[1, 0].set_ylabel('Skill relative to persistence')
    for ax in axes.flat:
        ax.grid(alpha=.24)
    axes[0, 0].legend(frameon=False, fontsize=7, loc='upper left', ncols=2)
    save(fig, directory, 'performance')


def cases_plot(directory, observed_cases, wide, tracks, metadata, fixture):
    long = wide.xs(72, axis=1, level='horizon_h').reset_index().merge(observed_cases, on=['case_id', 'split'])
    test = long[long.split.isin(TESTS) & long.case_id.isin(tracks.case_id)].copy()
    require(len(test) > 0, 'No held-out trajectory exports')
    test['advantage'] = test.persistence - test.wind_calibrated
    test = test.sort_values('case_id', kind='stable')
    by_id = test.set_index('case_id', drop=False)
    if fixture:
        selected = [(f'Layout example {i+1}', row) for i, (_, row) in enumerate(test.iterrows())]
    else:
        selected = []
        for key, label in [('physical_win', 'Wind-model win'), ('persistence_win', 'Persistence win'),
                           ('changing_wind', 'High turning / large error')]:
            if key in metadata['case_studies']:
                item = metadata['case_studies'][key]
                row = by_id.loc[item['case_id']]
                require(all(np.isclose(row[m], item['errors_km'][m]) for m in MODELS),
                        'Case-study scores disagree with paired observations')
                selected.append((label, row))
        require(selected, 'No scored held-out case studies')
    fig = plt.figure(figsize=(7.1, 2.82), layout='constrained')
    grid = fig.add_gridspec(2, len(selected), height_ratios=(1, 9))
    legend_ax = fig.add_subplot(grid[0, :])
    legend_ax.axis('off')
    axes = [fig.add_subplot(grid[1, j]) for j in range(len(selected))]
    result = []
    for i, (ax, (caption, row)) in enumerate(zip(axes, selected, strict=True)):
        local = tracks[tracks.case_id == row.case_id]
        for m in ('observed', 'persistence', 'wind_calibrated', 'dynamic'):
            path = local[local.model == m].sort_values('lead_h')
            require(list(path.lead_h) == list(range(73)), f'{row.case_id}/{m}: incomplete hourly trajectory')
            az, _, dist = GEO.inv(np.full(len(path), row.lon0), np.full(len(path), row.lat0),
                                  path.lon.to_numpy(), path.lat.to_numpy())
            x, y = dist*np.sin(np.deg2rad(az))/1000, dist*np.cos(np.deg2rad(az))/1000
            require(np.isfinite(x).all() and np.isfinite(y).all(), 'Invalid case track coordinates')
            color = COLORS.get(m, '#142739')
            ax.plot(x, y, linestyle=STYLES.get(m, '-'), color=color, lw=1.45, label=LABELS.get(m, 'Observed'))
            ax.plot(x[-1], y[-1], 'o', color=color, ms=3)
        ax.plot(0, 0, '+', color='#142739', ms=7)
        ax.set(xlabel='East offset (km)', title=f'{chr(65+i)}  {row.buoy}\n{str(row.issue_utc)[:10]} UTC')
        ax.set_aspect('equal', adjustable='box')
        ax.grid(alpha=.22)
        if i == 0:
            ax.set_ylabel('North offset (km)')
            legend_ax.legend(*ax.get_legend_handles_labels(), frameon=False, fontsize=8.1,
                             loc='center', ncols=4, columnspacing=1.35)
        result.append((f'{chr(65+i)}: {tex(caption)}', tex(row.buoy), str(row.issue_utc)[:10],
                       number(row.persistence), number(row.wind_calibrated), number(row.dynamic),
                       number(row.wind_turn_deg, 0)))
    save(fig, directory, 'cases')
    table(directory, 'case_rows', result)


def best(metrics, split, h=72):
    rows = metrics.xs((split, h), level=('split', 'horizon_h'))
    name = rows.rmse_km.idxmin()
    return LABELS[name], rows.loc[name]


def supplementary(directory, source, fixture, cases, wide, meta):
    if fixture:
        return {'Supplementary': 0}, []
    missing = [name for name in (*SAT, *UQ) if not (source/name).is_file()]
    require(not missing, 'Missing evidence: ' + ', '.join(missing) if missing else '')
    satellite = json.loads((source/SAT[0]).read_text())
    windows = read_csv(source/SAT[1], ['case_id', 'satellite_status', 'n_supported_hourly_positions'])
    external_wide = wide.xs('external_test', level='split')
    require(windows.case_id.is_unique and set(windows.case_id) == set(external_wide.index),
            'Satellite case identities differ from external cohort')
    require(windows.satellite_status.value_counts().to_dict() == satellite['status_counts'],
            'Satellite status totals differ from the manifest')
    indexed = windows.set_index('case_id')
    sat_metrics = read_csv(source/SAT[2], ['satellite_status', 'model', 'horizon_h', 'n', 'rmse_km'])
    sat_metrics = sat_metrics.set_index(['satellite_status', 'model', 'horizon_h'])
    rows = []
    summary = {}
    for status, label in [('supported_ice', 'Supported ice'), ('missing', 'Unknown'),
                          ('probable_open', 'Probable open water')]:
        keys = indexed.index[indexed.satellite_status == status]
        values = [label, len(keys), cases.set_index('case_id').loc[keys].nominal_day.nunique()]
        for model in ['persistence', 'wind_calibrated', 'dynamic']:
            if len(keys):
                score = np.sqrt(np.mean(external_wide.loc[keys, (model, 72)]**2))
                row = sat_metrics.loc[(status, model, 72)]
                require(row.n == len(keys) and np.isclose(row.rmse_km, score), 'Satellite subset metrics mismatch')
                values.append(number(score))
            else:
                values.append('--')
        rows.append(values)
        summary[status] = values[1:]
    table(directory, 'satellite_rows', rows)
    um = json.loads((source/UQ[0]).read_text())
    require(um['evidence'] == 'collocated_holdout_hindcast', 'Invalid uncertainty evidence class')
    for k in ('cases', 'paired', 'run'):
        p = source/um['inputs'][k]['file']
        require(p in {source/'cases.csv', source/'paired.csv', source/'run.json'} and sha(p) == um['inputs'][k]['sha256'],
                'Uncertainty products are not bound to the active study inputs')
    detail, cov, sd, sensitivity = [read_csv(source/name, ['split', 'lead_h']) for name in UQ[1:]]
    systematic = detail[detail.systematic]
    require(set(systematic.case_id) == set(um['systematic_case_ids']) and (detail.n_members == um['members']).all(),
            'Uncertainty member count or systematic sample mismatch')
    coverage_rows, sensitivity_rows = [], []
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.1, 2.55), layout='constrained')
    for split, color in zip(TESTS, ['#007768', '#664c9a'], strict=True):
        c = cov[(cov.split == split) & (cov.radial_percentile == 90)].sort_values('lead_h')
        require(list(c.lead_h) == um['horizons_h'], 'Incomplete 90% scenario coverage')
        for row in c.itertuples():
            obs = systematic[(systematic.split == split) & (systematic.lead_h == row.lead_h)]
            require(len(obs) == row.n_cases and obs.hit_p90.sum() == row.n_hits
                    and (obs.sic_status == 'missing').sum() == row.n_sic_missing
                    and np.isclose(obs.radius_p90_km.median(), row.median_radius_km), 'Scenario coverage table mismatch')
            coverage_rows.append((TESTS[split].split()[0], row.lead_h, f'{row.n_hits}/{row.n_cases}',
                                  row.n_sic_missing, number(row.median_radius_km), number(row.median_center_error_km)))
        ax1.plot(c.lead_h, c.median_radius_km, 'o-', color=color, label=TESTS[split].split()[0], ms=3)
        ax2.plot(c.lead_h, c.coverage_fraction*100, 'o-', color=color, label=TESTS[split].split()[0], ms=3)
        series = sensitivity[(sensitivity.split == split) & (sensitivity.lead_h == 72)]
        for factor in ('current_e_ms', 'current_n_ms', 'wind_scale', 'wind_clockwise_deg', 'thickness_m',
                       'ca_scale', 'cw_scale', 'start_e_m', 'start_n_m', 'velocity_e_ms', 'velocity_n_ms',
                       'forcing_interval_h', 'rk4_step_s'):
            subset = series[series.factor == factor]
            winner = subset.loc[subset.median_shift_km.idxmax()]
            vals = sd[(sd.split == split) & sd.systematic & (sd.lead_h == 72) & (sd.scenario == winner.scenario)]
            require(len(vals) == winner.n_cases and np.isclose(vals.endpoint_shift_km.median(), winner.median_shift_km),
                    'Scenario shift table mismatch')
            sensitivity_rows.append((factor, split, winner.median_shift_km))
    ax1.set(ylabel='Median radius (km)', title='A  90th-percentile spread')
    ax2.axhline(90, color='#697985', linestyle=':', lw=.8)
    ax2.set(ylabel='Observed endpoints enclosed (%)', ylim=(0,106), title='B  Empirical enclosure')
    for ax in (ax1, ax2):
        ax.set(xlabel='Elapsed lead (h)', xticks=um['horizons_h'])
        ax.grid(alpha=.24)
    ax1.legend(frameon=False)
    save(fig, directory, 'uncertainty')
    table(directory, 'coverage_rows', [r for r in coverage_rows if r[1] == 72])
    label = {'current_e_ms':'Eastward current', 'current_n_ms':'Northward current', 'wind_scale':'Wind magnitude',
             'wind_clockwise_deg':'Wind direction', 'thickness_m':'Thickness','ca_scale':'Air drag', 'cw_scale':'Ocean drag',
             'start_e_m':'Initial east offset', 'start_n_m':'Initial north offset',
             'velocity_e_ms':'Initial east velocity', 'velocity_n_ms':'Initial north velocity',
             'forcing_interval_h':'6 h to 12 h forcing', 'rk4_step_s':'RK4 step (30 and 75 s vs 60 s)'}
    shifts = pd.DataFrame(sensitivity_rows, columns=['factor', 'split', 'shift']).pivot(index='factor', columns='split', values='shift')
    def physical_fmt(x):
        if x < .001:
            return r'\num{' + f'{x:.1e}' + '}'
        return number(x,3)
    table(directory, 'sensitivity_rows', [(label[k], *(physical_fmt(shifts.loc[k, s]) for s in TESTS)) for k in label])
    supported, unknown = summary['supported_ice'], summary['missing']
    sat_text = []
    for name, row in [('with complete satellite coverage', supported), ('with gaps in satellite coverage', unknown)]:
        if row[0]:
            relation = ('is smaller than' if float(row[3]) < float(row[2]) else
                        'is larger than' if float(row[3]) > float(row[2]) else 'matches')
            sat_text.append(f'For the {row[0]} windows {name}, the 72 h RMSE for calibrated wind '
                            f'({row[3]} km) {relation} that for persistence ({row[2]} km).')
    sat_note = (' No valid satellite sample fell below the ice threshold.'
                if not summary['probable_open'][0] else '')
    hit_rows = [r for r in coverage_rows if r[1] == 72]
    return {'Supplementary': 1, 'SatelliteFiles': len(satellite['inputs']), 'EnsembleMembers': um['members'],
            'EnsembleCaseCount': um['systematic_cases'], 'ScenarioStep': um['rk4_step_s'],
            'SatelliteReading': ' '.join(sat_text) + sat_note,
            'SatelliteBrief': f'Post hoc satellite groups: wind fit vs persistence {supported[3]} vs {supported[2]} km '
                              f'(supported, {supported[0]} cases); {unknown[3]} vs {unknown[2]} km (unknown, {unknown[0]} cases).',
            'CoverageBrief': f'72 h 90th-member-percentile radii enclosed {hit_rows[0][2]} MOSAiC and '
                             f'{hit_rows[1][2]} IceBird systematic outcomes; not calibrated probabilities.'}, list((*SAT, *UQ))


def build_products(directory, source, config, fixture, data):
    cases, wide, metrics, blocks, regimes, tracks, alpha, angle, window, meta = data
    hz = config['experiment']['horizons_h']
    block_days = config['bootstrap']['block_days']
    directory.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 9.1, 'axes.labelcolor': '#172c3a', 'text.color': '#172c3a',
                         'axes.edgecolor': '#8798a1', 'pdf.fonttype': 42})
    vals = diagnostics(directory)
    performance(directory, metrics, blocks, hz, block_days[0])
    cases_plot(directory, cases, wide, tracks, meta, fixture)
    qc_path = ROOT/'data/processed/observations_qc.json'
    era_path = ROOT/'scripts/era5_verification.json'
    if fixture:
        qc = {group: dict(buoys=rows.buoy.nunique(), source_rows=len(rows), outside_window=0,
                          rejected_rows=0, retained_rows=len(rows), segments=len(rows))
              for group, rows in cases.groupby('group')}
        era = {'baseline': {'sic_finite_fraction': 0.0}}
    else:
        require(qc_path.is_file(), 'Missing evidence: data/processed/observations_qc.json')
        qc = json.loads(qc_path.read_text())['groups']
        era = json.loads(era_path.read_text())
    vals.update(RunNotice='SYNTHETIC LAYOUT FIXTURE -- NOT RESEARCH FINDINGS' if fixture else 'Retrospective benchmark',
                FitAlpha=number(100*alpha), FitAngle=number(angle, 1, True), PersistenceWindow=window,
                RefAlpha=number(100*config['empirical']['reference_wind_factor'], 1),
                RefAngle=number(config['empirical']['reference_turn_deg'], 0),
                DynamicStep=config['experiment']['dynamic_step_s'], EmpiricalStep=config['experiment']['empirical_step_s'],
                SmallBlock=block_days[0], LargeBlock=block_days[-1], BootstrapReps=config['bootstrap']['replicates'],
                SupportedWind=number(100*era['baseline']['sic_finite_fraction'], 1))
    for run, tag in [('temporal_test', 'Temporal'), ('external_test', 'External')]:
        model, row = best(metrics, run)
        vals.update({f'{tag}Best': model, f'{tag}BestError': number(row.rmse_km),
                     f'{tag}BestSkill': number(row.skill_rmse, 2, True), f'{tag}N': int(row.n)})
        vals[f'{tag}Persistence'] = number(metrics.loc[(run, 'persistence', 72), 'rmse_km'])
        vals[f'{tag}Calibrated'] = number(metrics.loc[(run, 'wind_calibrated', 72), 'rmse_km'])
    table(directory, 'qc_rows', [(campaign, *(f'{qc[key][field]:,}' for field in
          ('buoys', 'source_rows', 'outside_window', 'rejected_rows', 'retained_rows', 'segments')))
          for key, campaign in [('mosaic', 'MOSAiC'), ('icebird', 'IceBird')]])
    cohort = []
    for s in SPLITS:
        group = cases[cases.split == s]
        span = config['split'][s]
        cohort.append((SPLITS[s], span['start'].date(), span['stop'].date(), group.buoy.nunique(),
                       group.nominal_day.nunique(), len(group), int((group.sic_status == 'missing').sum())))
    table(directory, 'cohort_rows', cohort)
    scores = []
    direction = []
    other_rows = []
    for s in TESTS:
        for m in MODELS:
            row = metrics.loc[(s, m, 72)]
            scores.append((TESTS[s].split()[0], LABELS[m], number(metrics.loc[(s, m, 24), 'rmse_km']),
                           number(metrics.loc[(s, m, 48), 'rmse_km']), number(row.rmse_km), number(row.median_km),
                           number(row.p95_km), number(row.skill_rmse, 2, True)))
            direction.append((TESTS[s].split()[0], LABELS[m], number(row.get('speed_bias_ms', np.nan), 3, True),
                              number(row.get('east_rmse_ms', np.nan), 3), number(row.get('north_rmse_ms', np.nan), 3),
                              int(row.get('heading_n', 0)), number(row.get('mean_heading_deg', np.nan), 1, True),
                              number(row.get('heading_resultant', np.nan)), number(row.get('mean_cross_km', np.nan), 2, True)))
            other_rows.append((TESTS[s].split()[0], LABELS[m], number(row.get('mean_km', np.nan)),
                               number(row.p90_km), number(row.get('mean_abs_displacement_error_km', np.nan)),
                               number(row.get('mean_along_km', np.nan), 2, True),
                               number(row.get('heading_rmse_deg', np.nan), 1)))
    table(directory, 'scores_rows', scores)
    table(directory, 'direction_rows', direction)
    table(directory, 'additional_rows', other_rows)
    if not fixture:
        reasons = ['no_asof_fix', 'split_boundary', 'incomplete_prior_history', 'incomplete_future_segment',
                   'probable_open', 'wind_unavailable']
        table(directory, 'exclusion_rows', [(SPLITS[s], *[meta['splits'][s]['rejections'].get(k, 0) for k in reasons],
                                            meta['splits'][s]['n_initialisations']) for s in SPLITS])
    wind = ('wind_reference', 'wind_calibrated', 'dynamic')
    score = lambda s, m, h, k: metrics.loc[(s,m,h),k]
    p = 'persistence'
    t = 'temporal_test'
    e = 'external_test'
    vals['RunReading'] = ' '.join(msg for ok, msg in [
        (all(score(t,m,72,'rmse_km') < score(t,p,72,'rmse_km') for m in wind),
         'All three wind-driven models reduced the 72 h RMSE relative to persistence on MOSAiC.'),
        (score(t,'dynamic',72,'rmse_km') >= score(t,'wind_calibrated',72,'rmse_km'),
         'Including inertia and Coriolis acceleration did not reduce it further than the calibrated wind law.'),
        (all(score(e,p,24,'rmse_km') < score(e,m,24,'rmse_km') for m in wind),
         'On IceBird, persistence had a lower RMSE than any wind-driven model at 24 h.'),
        (all(score(e,m,72,'rmse_km') < score(e,p,72,'rmse_km') and
             all(score(e,m,72,k) > score(e,p,72,k) for k in ('median_km','p95_km')) for m in wind),
         'At 72 h the wind-driven models had slightly lower RMSE, but persistence still had the smaller median and 95th-percentile errors.') ] if ok)
    lo, hi = interval_columns(blocks)
    interval = []
    for s in TESTS:
        for m in ('wind_reference', 'wind_calibrated', 'dynamic'):
            cells = []
            for b in block_days:
                row = blocks.loc[(s, m, 72, b)]
                a, z = row[lo], row[hi]
                require(not (np.isfinite(a) and np.isfinite(z)) or a <= z, 'Reversed skill interval')
                cells.append(f'{number(a,2,True)} to {number(z,2,True)}')
            if m == 'wind_calibrated':
                tag = 'Temporal' if s == 'temporal_test' else 'External'
                vals[f'{tag}CalibratedInterval'] = cells[0]
            interval.append((TESTS[s].split()[0], LABELS[m], *cells))
    table(directory, 'interval_rows', interval)
    reg = regimes[(regimes.split.isin(TESTS)) & (regimes.model == 'wind_calibrated') & (regimes.horizon_h == 72)]
    vals['RegimeRows'] = len(reg)
    rrows = []
    for (s, axis), sub in reg.groupby(['split', 'regime_axis'], sort=True):
        for _, row in sub.sort_values('regime').iterrows():
            rrows.append((TESTS[s].split()[0], tex(str(axis).replace('_', ' ')),
                          tex(str(row.regime).replace('_', ' ')), int(row.n), number(row.rmse_km), number(row.skill_rmse,2,True)))
    table(directory, 'regime_rows', rrows)
    extra, additional = supplementary(directory, source, fixture, cases, wide, meta)
    vals.update(extra)
    vals['HasRegimes'] = int(bool(rrows))
    (directory/'numbers.tex').write_text(''.join(f'\\newcommand{{\\{k}}}{{{v}}}\n' for k, v in vals.items()))
    srcs = [(f'results/{name}', source/name) for name in FILES]
    srcs += [(f'results/{name}', source/name) for name in additional]
    qc_sources = [] if fixture else [qc_path, era_path, ROOT/'data/observations_manifest.json']
    srcs += [(str(p.relative_to(ROOT)), p) for p in [*qc_sources, ROOT/'configs/study.toml',
            ROOT/'src/floecast/satellite.py', ROOT/'src/floecast/uncertainty.py',
            ROOT/'reports/technical_report.tex', ROOT/'reports/references.bib', ROOT/'scripts/build_report.py',
            ROOT/'src/floecast/models.py'] if p.exists()]
    (directory/'inputs.json').write_text(json.dumps({'evidence_kind': 'fixture' if fixture else 'study',
        'inputs_sha256': {label: sha(p) for label,p in srcs},
        'products_sha256': {p.name: sha(p) for p in sorted(directory.iterdir())
                            if p.is_file() and p.name != 'inputs.json'}}, indent=2) + '\n')
    return vals, metrics, len(cases), cases.buoy.nunique(), cases.group.nunique()


def sha(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def compile_pdf(work, output, fixture):
    for name in ('technical_report.tex', 'references.bib'):
        shutil.copyfile(ROOT/'reports'/name, work/name)
    log = work/'latexmk.stdout'
    with log.open('w') as stream:
        result = subprocess.run(['latexmk', '-pdf', '-g', '-interaction=nonstopmode', '-halt-on-error',
                                 'technical_report.tex'], cwd=work, stdout=stream, stderr=subprocess.STDOUT,
                                env={**os.environ, 'SOURCE_DATE_EPOCH': '1767225600'}, check=False)
    require(not result.returncode, f'LaTeX failed; inspect {log}')
    last = (work/'technical_report.log').read_text(errors='replace')
    require(not re.search(r'undefined (references|citations)|(?:Citation|Reference) .* undefined|Overfull \\[hv]box', last),
            f'Unresolved citation/reference or overfull box: {work / "technical_report.log"}')
    pdf = work/'technical_report.pdf'
    info = subprocess.check_output(['pdfinfo', pdf], text=True)
    pages = int(re.search(r'^Pages:\s+(\d+)', info, re.M)[1])
    require(12 <= pages <= 20, f'Expected 12–20 pages, got {pages}')
    if not fixture:
        output.parent.mkdir(parents=True, exist_ok=True)
        receipt = json.loads((work/'generated/inputs.json').read_text())
        receipt.update(pdf_sha256=sha(pdf), pages=pages)
        with tempfile.NamedTemporaryFile(dir=output.parent, suffix='.pdf', delete=False) as tmp:
            temporary = Path(tmp.name)
        try:
            shutil.copyfile(pdf, temporary)
            temporary.replace(output)
        finally:
            temporary.unlink(missing_ok=True)
        manifest = output.with_suffix('.manifest.json')
        with tempfile.NamedTemporaryFile(dir=output.parent, suffix='.json', delete=False, mode='w', encoding='utf-8') as tmp:
            temporary = Path(tmp.name)
            json.dump(receipt, tmp, indent=2, sort_keys=True)
            tmp.write('\n')
        try:
            temporary.replace(manifest)
        finally:
            temporary.unlink(missing_ok=True)
    print(f'{pdf if fixture else output}: {pages} pages ({"synthetic layout fixture" if fixture else "production evidence"})')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results', type=Path, default=ROOT/'results')
    ap.add_argument('--work-dir', type=Path, default=None)
    ap.add_argument('--output', type=Path, default=ROOT/'reports/technical_report.pdf')
    ap.add_argument('--fixture', action='store_true', help='Isolated, watermarked synthetic layout QA only')
    ap.add_argument('--figures-only', action='store_true', help='Generate/check assets but skip LaTeX')
    ap.add_argument('--briefing', action='store_true', help='Print five verified study statements for private use')
    args = ap.parse_args()
    source = args.results.resolve()
    output = args.output.resolve()
    work = (args.work_dir or ROOT/('build/report-fixture' if args.fixture else 'build/report')).resolve()
    try:
        require(not args.fixture or not args.briefing, 'Private briefing cannot be generated from fixture data')
        require(not args.fixture or (work != ROOT/'reports' and ROOT/'reports' not in work.parents),
                'Fixture work directory must not be inside reports/')
        require(work != source and source not in work.parents, 'Work directory must be separate from evidence inputs')
        config = tomllib.loads((ROOT/'configs/study.toml').read_text())
        data = read_results(source, config, args.fixture)
        vals, metrics, count, buoys, campaigns = build_products(work/'generated', source, config, args.fixture, data)
        if not args.figures_only:
            compile_pdf(work, output, args.fixture)
        if args.briefing:
            print(f'1. The paired design retained {count:,} initializations across {buoys} buoys in {campaigns} campaigns. '
                  f'The wind fit was {vals["FitAlpha"]}% and {vals["FitAngle"]} degrees; validation chose a {vals["PersistenceWindow"]} h history.')
            for i, (split, tag) in enumerate(zip(TESTS, ('Temporal', 'External'), strict=True), start=2):
                p = metrics.loc[(split, 'persistence', 72), 'rmse_km']
                print(f'{i}. {TESTS[split]}: lowest 72 h RMSE {vals[tag+"BestError"]} km ({vals[tag+"Best"]}); persistence {p:.2f} km on matching cases.')
            print(f'4. {vals["SatelliteBrief"]}\n5. {vals["CoverageBrief"]}')
        return 0
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
        print(f'Report not built: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
