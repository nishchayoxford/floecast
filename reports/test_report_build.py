"""Isolated report-input and layout tests. The fixture is not research data."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tomllib

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts/build_report.py'
MODELS = ['stationary', 'persistence', 'wind_reference', 'wind_calibrated', 'dynamic']
CFG = tomllib.loads((ROOT / 'configs/study.toml').read_text())


def write_csv(path, records):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def make_fixture(path):
    """Synthetic values for checking report bindings, never scientific findings."""
    path.mkdir(parents=True)
    (path / 'run.json').write_text(json.dumps({'evidence_kind': 'fixture',
        'persistence_window_h': 12, 'wind_fit': {'alpha': 0.0135, 'turn_deg': 29}}))
    cases, rows, summaries, blocks, regimes, tracks = [], [], [], [], [], []
    for i, (split, split_config) in enumerate(CFG['split'].items()):
        group = split_config['group']
        day = split_config['start'].date().isoformat()
        case = f'fixture_{i}'
        cases.append(dict(case_id=case, split=split, group=group, buoy=f'fixture-{i}',
                          nominal_day=day, issue_utc=day + 'T00:00:00Z', sic_status='supported',
                          wind_mean_ms=5, wind_turn_deg=70, lat0=84, lon0=160))
        for h in CFG['experiment']['horizons_h']:
            for j, model in enumerate(MODELS):
                e = (10 - j) * h / 72
                rows.append(dict(case_id=case, split=split, model=model, horizon_h=h,
                                 error_km=e, pred_lat=84 - j*h*0.00005, pred_lon=160 + h*0.005,
                                 obs_lat=84 - 4*h*0.00005, obs_lon=160 + h*0.005))
                summary = dict(split=split, horizon_h=h, model=model, n=1, rmse_km=e,
                               median_km=e, p90_km=e, p95_km=e, skill_rmse=1-e/(9*h/72),
                               speed_bias_ms=0, east_rmse_ms=0, north_rmse_ms=0, heading_n=1,
                               mean_heading_deg=0, heading_resultant=1, mean_cross_km=0,
                               mean_along_km=0, mean_abs_displacement_error_km=0)
                summaries.append(summary)
                regimes.append(dict(summary, regime_axis='wind', regime='moderate'))
                for b in CFG['bootstrap']['block_days']:
                    blocks.append(dict(split=split, model=model, horizon_h=h, block_days=b,
                                       rmse_lo_km=e, rmse_hi_km=e, skill_lo=summary['skill_rmse'],
                                       skill_hi=summary['skill_rmse']))
        for model in ['observed', *MODELS]:
            for h in range(73):
                j = MODELS.index(model) if model in MODELS else 4
                tracks.append(dict(case_id=case, lead_h=h, model=model, lat=84-j*h*0.00005,
                                   lon=160+h*0.005, wind_e_ms=0, wind_n_ms=5, sic=.95))
    for name, records in [('cases', cases), ('paired', rows), ('metrics', summaries),
                          ('bootstrap', blocks), ('regimes', regimes), ('trajectories', tracks)]:
        write_csv(path / (name + '.csv'), records)


def build(tmp_path, *, fixture=False, source=None, figures_only=True):
    argv = [sys.executable, str(SCRIPT), '--results', str(source or tmp_path/'results'),
            '--output', str(tmp_path/'technical_report.pdf'), '--work-dir', str(tmp_path/'report')]
    if fixture:
        argv += ['--fixture']
    if figures_only:
        argv += ['--figures-only']
    return subprocess.run(argv, cwd=ROOT, text=True, capture_output=True)


def test_missing_results_does_not_create_pdf(tmp_path):
    result = build(tmp_path)
    assert result.returncode == 2 and 'missing evidence' in result.stderr.lower(), result.stderr
    assert not (tmp_path/'technical_report.pdf').exists()


def test_labelled_fixture_cannot_enter_production(tmp_path):
    make_fixture(tmp_path/'results')
    result = build(tmp_path)
    assert result.returncode == 2 and 'fixture' in result.stderr.lower(), result.stderr


def test_integrated_generator_checks_claims_and_makes_vector_figures(tmp_path):
    make_fixture(tmp_path/'results')
    result = build(tmp_path, fixture=True)
    assert result.returncode == 0, result.stdout + result.stderr
    generated = tmp_path/'report/generated'
    tex = (generated/'numbers.tex').read_text()
    assert r'\newcommand{\RunNotice}{SYNTHETIC LAYOUT FIXTURE' in tex
    assert r'\newcommand{\FitAlpha}{1.35}' in tex
    assert r'\newcommand{\TemporalBest}{Dynamic}' in tex
    assert r'\newcommand{\TemporalBestError}{6.00}' in tex
    for split in ('Temporal', 'External'):
        assert rf'\newcommand{{\{split}Persistence}}{{9.00}}' in tex
        assert rf'\newcommand{{\{split}Calibrated}}{{7.00}}' in tex
        assert rf'\newcommand{{\{split}CalibratedInterval}}{{+0.22 to +0.22}}' in tex
    assert (generated/'performance.pdf').read_bytes().startswith(b'%PDF')
    assert (generated/'verification.pdf').read_bytes().startswith(b'%PDF')
    p = tmp_path/'results/metrics.csv'
    text = p.read_text()
    assert ',1,10.0,10.0,' in text
    p.write_text(text.replace(',1,10.0,10.0,', ',1,111.0,10.0,', 1))
    result = build(tmp_path, fixture=True)
    assert result.returncode == 2 and 'rmse' in result.stderr.lower(), result.stderr
