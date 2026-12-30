"""Replay one bundled real MOSAiC hindcast without fetching data."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from .forcing import WindField
from .metrics import endpoint_metrics
from .models import Parameters, simulate


def _digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def run_demo(source: Path, output: Path) -> list[dict]:
    case = json.loads((source / 'case.json').read_text())
    wind_file = source / 'wind.npz'
    if _digest(wind_file) != case['wind_sha256']:
        raise ValueError('Demo forcing does not match its manifest')
    wind = WindField.from_npz(wind_file)
    lat, lon, t, uv = case['lat0'], case['lon0'], case['t0_s'], case['uv0']
    leads = np.asarray(case['leads_h'])
    obs_lat, obs_lon = np.asarray(case['obs_latlon']).T
    rows = []
    for name, model, step, params in (
        ('stationary', 'stationary', 900, None), ('persistence', 'persistence', 900, None),
        ('wind_reference', 'empirical', case['empirical_dt_s'], Parameters(**case['reference_parameters'])),
        ('wind_calibrated', 'empirical', case['empirical_dt_s'], Parameters(**case['calibrated_parameters'])),
        ('dynamic', 'dynamic', case['dynamic_dt_s'], Parameters(**case['dynamic_parameters'])),
    ):
        py, px = simulate(model, t, lat, lon, uv, wind.sample, leads, params=params, max_step_s=step)
        metrics = endpoint_metrics(lat, lon, obs_lat, obs_lon, py[1:, 0], px[1:, 0], leads[1:] * 3600)
        for le, err, y, x in zip(leads[1:], metrics['error_km'], py[1:, 0], px[1:, 0]):
            rows.append(dict(model=name, horizon_h=int(le), error_km=float(err), pred_lat=float(y), pred_lon=float(x)))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, default=Path('data/sample'))
    p.add_argument('--output', type=Path, default=Path('build/demo/endpoint_errors.csv'))
    a = p.parse_args()
    rows = run_demo(a.input, a.output)
    print('Bundled observed MOSAiC case; retrospective, not operational.'); print('72 h position errors:')
    for row in rows:
        if row['horizon_h'] == 72:
            print(f"  {row['model']:<17} {row['error_km']:7.3f} km")
    print(f'Wrote {len(rows)} matched model/horizon rows to {a.output}')


if __name__ == '__main__':
    main()
