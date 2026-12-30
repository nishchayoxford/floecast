"""Run paired, retrospective ERA5-forced Arctic ice trajectory hindcasts."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import tomllib

import numpy as np
import pandas as pd

from .forcing import WindField
from .metrics import endpoint_metrics, summarise_errors
from .models import Parameters, simulate
from .windows import choose_cases, local_complex

MODEL_NAMES = ('stationary', 'persistence', 'wind_reference', 'wind_calibrated', 'dynamic')
TEST_SPLITS = ('temporal_test', 'external_test')


def fit_wind_factor(wind, observed) -> Parameters:
    """No-intercept complex least squares, east + i*north; right turns positive."""
    x, y = np.asarray(wind, complex), np.asarray(observed, complex)
    if x.shape != y.shape or not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError('Calibration requires aligned, finite complex vectors')
    denom = np.vdot(x, x).real
    if denom <= 0:
        raise ValueError('Calibration winds contain no information')
    a = np.vdot(x, y) / denom
    return Parameters(wind_factor=float(abs(a)), turn_deg=float(-np.rad2deg(np.angle(a))))


def screen_concentration(sic, open_threshold):
    """Separate probable open-water support from missing reanalysis cells."""
    sic = np.asarray(sic, dtype=float)
    finite = np.isfinite(sic)
    low = np.min(np.where(finite, sic, np.inf), axis=1)
    low[~finite.any(axis=1)] = np.nan
    label = np.where(low < open_threshold, 'probable_open', np.where(finite.all(axis=1), 'supported', 'missing'))
    return label, low


def block_interval(days, error, reference, block_days, replicates, *, seed):
    """Resample overlapping contiguous days, keeping all same-day buoys together."""
    dates = np.asarray(days, dtype='datetime64[D]')
    if dates.size == 0 or np.isnat(dates).any():
        raise ValueError('Nonempty UTC nominal days are required')
    idx = (dates - dates.min()).astype(int)
    ncalendar = int(idx.max()) + 1
    if ncalendar < 2 * block_days:
        raise ValueError('Insufficient time span for at least two full blocks')
    count = np.bincount(idx, minlength=ncalendar)
    mse = np.bincount(idx, weights=np.square(error), minlength=ncalendar)
    ref = np.bincount(idx, weights=np.square(reference), minlength=ncalendar)
    rng = np.random.default_rng(seed)
    nblocks = (ncalendar + block_days - 1) // block_days
    starts = rng.integers(0, ncalendar - block_days + 1, size=(replicates, nblocks, 1))
    samples = (starts + np.arange(block_days)).reshape(replicates, -1)[:, :ncalendar]
    n = count[samples].sum(axis=1)
    err = mse[samples].sum(axis=1)
    baseline = ref[samples].sum(axis=1)
    rmse = np.sqrt(err[n > 0] / n[n > 0])
    skill = 1 - np.sqrt(err[baseline > 0] / baseline[baseline > 0])
    lo, hi = np.quantile(rmse, (.025, .975)) if rmse.size else (np.nan, np.nan)
    sklo, skhi = np.quantile(skill, (.025, .975)) if skill.size else (np.nan, np.nan)
    return dict(n=int(dates.size), n_days=int(np.count_nonzero(count)),
                rmse_lo95=float(lo), rmse_hi95=float(hi), skill_lo95=float(sklo),
                skill_hi95=float(skhi), replicates_valid=int(skill.size))


def _calendar_fields(field, cohort, tracks):
    leads = np.arange(tracks.shape[1])
    clocks = cohort.t0_s.to_numpy()[:, None] + leads * 3600
    lat, lon = tracks[:, :, 0], tracks[:, :, 1]
    return field.sample(clocks, lat, lon), field.concentration(clocks, lat, lon)


def _basis(lat, lon):
    p, l = np.deg2rad(lat), np.deg2rad(lon)
    sp, cp, sl, cl = np.sin(p), np.cos(p), np.sin(l), np.cos(l)
    return (np.stack((cp * cl, cp * sl, sp), axis=-1),
            np.stack((-sl, cl, np.zeros_like(l)), axis=-1),
            np.stack((-sp * cl, -sp * sl, cp), axis=-1))


def _common_tangent(wind, tracks):
    """Parallel-transport vectors to origin on the short arc of a sphere."""
    r, e, n = _basis(tracks[:, :, 0], tracks[:, :, 1])
    w = wind[:, :, :1] * e + wind[:, :, 1:] * n
    origin = r[:, :1]
    transport = w - (np.sum(w * origin, axis=-1, keepdims=True)
                     / (1 + np.sum(r * origin, axis=-1, keepdims=True))) * (r + origin)
    return np.sum(transport * e[:, :1], axis=-1) + 1j * np.sum(transport * n[:, :1], axis=-1)


def _velocity(cohort, hours):
    return cohort[[f'u{hours}_ms', f'v{hours}_ms']].to_numpy()


def _simulate(cohort, field, model, leads, uv, cfg, params=None):
    step = cfg['dynamic_step_s'] if model == 'dynamic' else cfg['empirical_step_s']
    lat, lon = simulate(model, cohort.t0_s.to_numpy(), cohort.lat0.to_numpy(), cohort.lon0.to_numpy(),
                        uv, field.sample, leads, params=params, max_step_s=step)
    return np.stack((lat.T, lon.T), axis=-1)


def _scores(cohort, truth, predicted, hours):
    return endpoint_metrics(cohort.lat0.to_numpy()[:, None], cohort.lon0.to_numpy()[:, None],
                            truth[:, hours, 0], truth[:, hours, 1], predicted[:, hours, 0],
                            predicted[:, hours, 1], 3600 * np.asarray(hours))


def _labels(cohort, transported, cfg):
    speed = np.abs(transported)
    cohort['wind_mean_ms'] = speed.mean(axis=1)
    delta = np.abs(np.rad2deg(np.angle(transported[:, 6:] * transported[:, :-6].conj())))
    usable_turns = (speed[:, 6:] >= cfg['direction_min_wind_ms']) & (speed[:, :-6] >= cfg['direction_min_wind_ms'])
    direction_change = np.max(np.where(usable_turns, delta, -np.inf), axis=1)
    cohort['wind_turn_deg'] = np.where(np.isfinite(direction_change), direction_change, np.nan)
    cohort['wind_regime'] = np.select([cohort.wind_mean_ms < 5, cohort.wind_mean_ms < 10], ['low', 'moderate'], default='strong')
    cohort['turn_regime'] = np.select([cohort.wind_turn_deg.isna(), cohort.wind_turn_deg >= 45],
                                      ['unavailable', 'rapid'], default='other')
    cohort['sic_regime'] = np.select([cohort.sic_status == 'missing', cohort.sic_min < cfg['sic_low_threshold']],
                                     ['missing', 'lower'], default='high')


def _select_cases(cohort, paired):
    verify = paired[(paired.horizon_h == 72) & paired.split.isin(TEST_SPLITS)]
    ranked = verify.pivot(index='case_id', columns='model', values='error_km').join(cohort.set_index('case_id'))
    ranked['skill_delta'] = ranked['persistence'] - ranked['wind_calibrated']
    chosen = {}
    used = []
    policies = (
        ('physical_win', ranked[ranked.skill_delta > 0].sort_values('skill_delta', ascending=False, kind='stable'),
         'Largest 72 h absolute calibrated-wind improvement over persistence'),
        ('persistence_win', ranked[ranked.skill_delta < 0].sort_values('skill_delta', kind='stable'),
         'Largest 72 h absolute persistence improvement over calibrated wind'),
        ('changing_wind', ranked[(ranked.wind_turn_deg >= 45) & (ranked.wind_calibrated >= ranked.wind_calibrated.quantile(.75))]
         .sort_values(['wind_turn_deg', 'wind_calibrated'], ascending=False, kind='stable'),
         'Largest 6 h wind turn among 72 h calibrated-wind errors in the upper quartile, turning winds >= 2 m/s'),
    )
    for name, candidates, criterion in policies:
        for key, row in candidates.iterrows():
            nominal = pd.Timestamp(row.nominal_day)
            if any(row.group == g and abs((nominal - d).days) < 7 for g, d in used):
                continue
            used.append((row.group, nominal))
            chosen[name] = dict(case_id=key, criterion=criterion, split=row.split, buoy=row.buoy,
                                issue_utc=row.issue_utc, wind_turn_deg=float(row.wind_turn_deg),
                                errors_km={m: float(row[m]) for m in MODEL_NAMES})
            break
    return chosen


def _record_pairs(cohort, truth, predictions, hours):
    nlead = len(hours)
    keys = cohort.loc[cohort.index.repeat(nlead), ['case_id', 'split', 'group', 'buoy']].reset_index(drop=True)
    keys['horizon_h'] = np.tile(hours, len(cohort))
    keys['obs_lat'] = truth[:, hours, 0].ravel()
    keys['obs_lon'] = truth[:, hours, 1].ravel()
    frames = []
    for model, predicted in predictions.items():
        out = keys.assign(model=model, pred_lat=predicted[:, hours, 0].ravel(),
                          pred_lon=predicted[:, hours, 1].ravel())
        for name, values in _scores(cohort, truth, predicted, hours).items():
            out[name] = values.ravel()
        frames.append(out)
    return pd.concat(frames, ignore_index=True)


def _aggregate(cohort, paired, config):
    ref = paired[paired.model == 'persistence'].set_index(['case_id', 'horizon_h']).error_km
    scores, regimes, boot = [], [], []
    meta = cohort.set_index('case_id')
    test_days = {key: meta[key] for key in ('nominal_day', 'wind_regime', 'turn_regime', 'sic_regime')}
    for (split, model, hours), frame in paired.groupby(['split', 'model', 'horizon_h'], sort=True):
        ids = frame.case_id
        referr = ref.reindex(pd.MultiIndex.from_arrays([ids, frame.horizon_h])).to_numpy()
        entry = dict(split=split, model=model, horizon_h=int(hours))
        scores.append(entry | summarise_errors(frame, referr))
        if split not in TEST_SPLITS:
            continue
        days = test_days['nominal_day'].reindex(ids).to_numpy()
        for block in config['bootstrap']['block_days']:
            boot.append(entry | {'block_days': block} | block_interval(
                days, frame.error_km.to_numpy(), referr, block, config['bootstrap']['replicates'],
                seed=config['experiment']['random_seed'],
            ))
        for axis in ('wind_regime', 'turn_regime', 'sic_regime'):
            labels = test_days[axis].reindex(ids).to_numpy()
            for category in sorted(set(labels) - {'missing', 'unavailable'}):
                keep = labels == category
                n_days = np.unique(days[keep]).size
                if n_days >= 12 and np.count_nonzero(keep) >= 20:
                    regimes.append(entry | dict(regime_axis=axis, regime=category, n_days=n_days)
                                   | summarise_errors(frame.loc[keep], referr[keep]))
    return map(pd.DataFrame, (scores, regimes, boot))


def _export_trajectories(path, cohort, truth, predictions, field, leads):
    test = cohort.split.isin(TEST_SPLITS).to_numpy()
    held = cohort.loc[test].reset_index(drop=True)
    obs = truth[test]
    keys = pd.DataFrame(dict(case_id=np.repeat(held.case_id.to_numpy(), len(leads)),
                             lead_h=np.tile(leads, len(held))))
    for i, (model, positions) in enumerate(({'observed': truth} | predictions).items()):
        predicted = positions[test]
        wind, sic = _calendar_fields(field, held, predicted)
        scores = _scores(held, obs, predicted, leads[1:])
        def starts_with(values, value):
            return np.column_stack((np.full(len(held), value), values)).ravel()
        table = keys.assign(model=model, lat=predicted[:, :, 0].ravel(), lon=predicted[:, :, 1].ravel(),
                            wind_e_ms=wind[:, :, 0].ravel(), wind_n_ms=wind[:, :, 1].ravel(), sic=sic.ravel(),
                            error_km=starts_with(scores['error_km'], 0.0),
                            drift_speed_ms=starts_with(scores['predicted_speed_ms'], np.nan))
        table.to_csv(path, index=False, mode='w' if i == 0 else 'a', header=i == 0, float_format='%.11g')


def _hash(path):
    with path.open('rb') as reader:
        return hashlib.file_digest(reader, 'sha256').hexdigest()


def run(config_path, observations_path, forcing_path, result_dir):
    with config_path.open('rb') as f:
        config = tomllib.load(f)
    cfg = config['experiment']
    hours = np.asarray(cfg['horizons_h'], dtype=int)
    leads = np.arange(int(max(hours)) + 1)
    windows = cfg['persistence_windows_h']
    observations = pd.read_csv(observations_path, dtype={'buoy': str}, usecols=['group', 'buoy', 'time', 'lat', 'lon', 'segment'])
    field = WindField.from_npz(forcing_path)
    cohort, targets, rejection = [], [], {}
    for split, spec in config['split'].items():
        rows, paths, excluded = choose_cases(
            observations, split, spec, horizons=hours, windows=windows, issue_hour=cfg['issue_hour_utc'],
            stride_h=cfg['issue_stride_h'], max_lag_s=60 * cfg['max_asof_lag_min'],
            max_end_lag_s=60 * cfg['max_history_end_lag_min'],
        )
        rejection[split] = excluded
        cohort.extend(rows)
        targets.extend(paths)
    cohort, truth = pd.DataFrame(cohort), np.stack(targets)
    wind, sic = _calendar_fields(field, cohort, truth)
    cohort['sic_status'], cohort['sic_min'] = screen_concentration(sic, cfg['sic_open_threshold'])
    wind_finite = np.isfinite(wind).all(axis=(1, 2))
    eligible = (cohort.sic_status != 'probable_open').to_numpy() & wind_finite
    for split in config['split']:
        here = (cohort.split == split).to_numpy()
        low = (cohort.sic_status == 'probable_open').to_numpy()
        rejection[split]['probable_open'] = int(np.count_nonzero(here & low))
        rejection[split]['wind_unavailable'] = int(np.count_nonzero(here & ~low & ~wind_finite))
    cohort, truth, wind = cohort[eligible].reset_index(drop=True), truth[eligible], wind[eligible]
    transported = _common_tangent(wind, truth)
    _labels(cohort, transported, cfg)
    train, validation = [(cohort.split == s).to_numpy() for s in ('calibration', 'validation')]
    if not train.any() or not validation.any() or not set(TEST_SPLITS).issubset(cohort.split):
        raise ValueError('Input screening left at least one study split empty')
    wind_train = ((transported[train, :6] + transported[train, 1:7]) / 2).sum(axis=1) * 3600
    obs_train = np.array([local_complex(p[0, 0], p[0, 1], p[6:7])[0] for p in truth[train]])
    fitted = fit_wind_factor(wind_train, obs_train)
    val = cohort[validation].reset_index(drop=True)
    val_rmse = {}
    for window in windows:
        p = _simulate(val, field, 'persistence', np.r_[0, hours], _velocity(val, window), cfg)
        metric = endpoint_metrics(val.lat0.to_numpy()[:, None], val.lon0.to_numpy()[:, None],
                                  truth[validation][:, hours, 0], truth[validation][:, hours, 1],
                                  p[:, 1:, 0], p[:, 1:, 1], 3600 * hours)
        val_rmse[window] = float(np.sqrt(np.mean(np.square(metric['error_km']))))
    selected = min(windows, key=val_rmse.__getitem__)
    uv = _velocity(cohort, selected)
    cohort['u0_ms'], cohort['v0_ms'] = uv.T
    reference = Parameters(wind_factor=config['empirical']['reference_wind_factor'],
                           turn_deg=config['empirical']['reference_turn_deg'])
    print(f'{len(cohort)} complete GPS windows after retrospective support screening; integrating', flush=True)
    predictions = {}
    for name in MODEL_NAMES:
        model = 'empirical' if name.startswith('wind_') else name
        params = fitted if name == 'wind_calibrated' else reference if name == 'wind_reference' else None
        predictions[name] = _simulate(cohort, field, model, leads, uv, cfg, params)
        if not np.isfinite(predictions[name]).all():
            raise ValueError(f'Unsupported or unstable {name} paths: refuse to score unmatched subsets')
        print(f'  {name}', flush=True)
    paired = _record_pairs(cohort, truth, predictions, hours)
    metrics, regimes, bootstrap = _aggregate(cohort, paired, config)
    result_dir.mkdir(parents=True, exist_ok=True)
    products = dict(cases=cohort, paired=paired, metrics=metrics, regimes=regimes, bootstrap=bootstrap)
    for name, table in products.items():
        table.to_csv(result_dir / f'{name}.csv', index=False, float_format='%.12g')
    path = result_dir / 'trajectories.csv'
    _export_trajectories(path, cohort, truth, predictions, field, leads)
    metadata = {
        'experiment_type': 'Retrospective ERA5-forced hindcast (not operational)',
        'horizons_h': hours.tolist(), 'models': list(MODEL_NAMES), 'independent_campaign_count': int(cohort.group.nunique()),
        'n_observations': len(observations), 'n_buoys': int(cohort.buoy.nunique()), 'n_initialisations': len(cohort),
        'n_valid_model_comparisons': len(paired), 'n_heldout_cases': int(cohort.split.isin(TEST_SPLITS).sum()),
        'selected_persistence_window_h': selected, 'persistence_window_h': selected,
        'validation_persistence_rmse_km': val_rmse,
        'calibrated_wind_factor': fitted.wind_factor, 'calibrated_turn_deg': fitted.turn_deg,
        'empirical_fit': {'wind_factor': fitted.wind_factor, 'turn_deg': fitted.turn_deg, 'fit_count': int(train.sum())},
        'reference_parameters': asdict(reference), 'dynamic_parameters': asdict(Parameters()),
        'settings': cfg,
        'splits': {split: dict(n_initialisations=len(part), n_days=int(part.nominal_day.nunique()),
                               n_buoys=int(part.buoy.nunique()), n_sic_missing=int((part.sic_status == 'missing').sum()),
                               n_observations=int(sum((observations.group == config['split'][split]['group']) &
                                   (pd.to_datetime(observations.time, utc=True) >= config['split'][split]['start']) &
                                   (pd.to_datetime(observations.time, utc=True) < config['split'][split]['stop']))),
                               rejections=rejection[split]) for split, part in cohort.groupby('split')},
        'case_studies': _select_cases(cohort, paired),
        'inputs_sha256': {p.name: _hash(p) for p in (config_path, observations_path, forcing_path)},
        'outputs_sha256': {name: _hash(result_dir / name) for name in
                           [*(f'{key}.csv' for key in products), path.name]},
    }
    (result_dir / 'run.json').write_text(json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + '\n')
    return metadata


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, default=Path('configs/study.toml'))
    p.add_argument('--observations', type=Path, default=Path('data/processed/observations.csv'))
    p.add_argument('--forcing', type=Path, default=Path('data/processed/era5_wb2.npz'))
    p.add_argument('--output', type=Path, default=Path('results'))
    args = p.parse_args()
    state = run(args.config, args.observations, args.forcing, args.output)
    print(f"Wrote {state['n_valid_model_comparisons']} model/horizon comparisons to {args.output}")


if __name__ == '__main__':
    main()
