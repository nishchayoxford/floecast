"""Extract a licensed, small MOSAiC replay from the complete benchmark."""
import json
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    output = Path('data/sample')
    result = Path('results')
    output.mkdir(parents=True, exist_ok=True)
    run = json.loads((result / 'run.json').read_text())
    cases = pd.read_csv(result / 'cases.csv')
    cases = cases[(cases.split == 'temporal_test') & (cases.lat0 >= 82)]
    case = cases.sort_values(['nominal_day', 'buoy']).iloc[0]
    table = pd.read_csv(result / 'paired.csv')
    table = table[table.case_id == case.case_id].sort_values(['model', 'horizon_h'])
    truth = table[table.model == 'stationary']
    force = output / 'wind.npz'
    with np.load('data/processed/era5_wb2.npz', allow_pickle=False) as d:
        t = d['time_s']
        start = np.searchsorted(t, case.t0_s, side='right') - 1
        stop = np.searchsorted(t, case.t0_s + 72 * 3600) + 1
        keep = d['lat'] >= 78
        np.savez_compressed(force, time_s=t[start:stop], lat=d['lat'][keep], lon=d['lon'], cadence_s=d['cadence_s'],
                            **{key: d[key][start:stop, keep, :] for key in ('u10', 'v10', 'sic')})
    entry = {
        'case_id': case.case_id, 't0_s': int(case.t0_s), 'issue_utc': case.issue_utc,
        'lat0': float(case.lat0), 'lon0': float(case.lon0), 'uv0': [float(case.u0_ms), float(case.v0_ms)],
        'obs_latlon': truth[['obs_lat', 'obs_lon']].to_numpy().tolist(), 'leads_h': [0, *run['horizons_h']],
        'reference_parameters': run['reference_parameters'], 'dynamic_parameters': run['dynamic_parameters'],
        'calibrated_parameters': {'wind_factor': run['calibrated_wind_factor'], 'turn_deg': run['calibrated_turn_deg']},
        'empirical_dt_s': run['settings']['empirical_step_s'], 'dynamic_dt_s': run['settings']['dynamic_step_s'],
        'expected_endpoint_error_km': {f'{r.model}:{r.horizon_h}': r.error_km for r in table.itertuples()},
        'wind_sha256': hashlib.sha256(force.read_bytes()).hexdigest(),
        'parent_inputs_sha256': run['inputs_sha256'], 'parent_output_sha256': run['outputs_sha256']['paired.csv'],
        'observations_doi': '10.18739/A21N7XP19',
        'dataset_credit': 'Bliss et al. (2022), MOSAiC Distributed Network, Arctic Data Center, CC BY 4.0; '
                          'initialisation and WGS84 interpolation from original GPS fixes.',
        'forcing_credit': 'Contains modified Copernicus Climate Change Service information (2020), '
                          'ERA5 via WeatherBench 2. Neither the European Commission nor ECMWF is responsible '
                          'for any use that may be made of the Copernicus information or data it contains.',
    }
    (output / 'case.json').write_text(json.dumps(entry, indent=2, allow_nan=False) + '\n')
    print(f'Retained real case {case.case_id}; {force.stat().st_size} byte wind subset')


if __name__ == '__main__':
    main()
