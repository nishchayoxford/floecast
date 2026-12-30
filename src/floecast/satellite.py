"""Post-hoc IceBird coverage audit with daily, flag-screened OSI-450-a1 cells."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from pyproj import Transformer

from .metrics import summarise_errors

_BASE = 'https://thredds.met.no/thredds/fileServer/osisaf/met.no/reprocessed/ice/conc_450a1_files'
_EASE = Transformer.from_crs(4326, 6931, always_xy=True)
_BAD_FLAGS = 1 | 2 | 8 | 16 | 32 | 64 | 128


def _nearest(axis, points):
    order = np.argsort(axis)
    increasing = axis[order]
    if not np.allclose(np.diff(increasing), 25):
        raise ValueError('Expected 25 km OSI-450-a1 grid spacing')
    i = np.clip(np.rint((points - increasing[0]) / 25).astype(int), 0, len(axis) - 1)
    return order[i], np.abs(points - increasing[i]) <= 12.5


def pixels(xc_km, yc_km, percent, flags, lat, lon):
    """Map fixes to the containing EASE2 cell; reject unreliable/land values."""
    x, y = _EASE.transform(lon, lat)
    i, ix = _nearest(np.asarray(xc_km), np.asarray(x) / 1000)
    j, jy = _nearest(np.asarray(yc_km), np.asarray(y) / 1000)
    raw = np.asarray(np.ma.asarray(percent, dtype=float).filled(np.nan))[j, i]
    f = np.asarray(np.ma.asarray(flags, dtype=np.int32).filled(-1))[j, i]
    valid = ix & jy & (f >= 0) & ((f & _BAD_FLAGS) == 0) & (raw >= 0) & (raw <= 100)
    return np.where(valid, raw / 100, np.nan)


def reduce_window(sic):
    """Known low fraction takes precedence over missing support."""
    a = np.asarray(sic, dtype=float)
    measured = a[np.isfinite(a)]
    n = measured.size
    minimum = float(measured.min()) if n else float('nan')
    label = 'probable_open' if minimum < .15 else 'supported_ice' if n == a.size else 'missing'
    return label, minimum, n


def _file(day, cache, offline):
    filename = f'ice_conc_nh_ease2-250_cdr-v3p1_{day:%Y%m%d}1200.nc'
    url = f'{_BASE}/{day:%Y/%m}/{filename}'
    dest = cache / filename
    if not dest.is_file():
        if offline:
            raise FileNotFoundError(dest)
        # MET Norway requests sequential access; do not parallelise these objects.
        with urlopen(url, timeout=30) as response:
            payload = response.read(10_000_001)
        if not payload.startswith(b'\x89HDF\r\n\x1a\n') or len(payload) > 10_000_000:
            raise ValueError(f'Unexpected size or binary signature: {url}')
        tmp = dest.with_suffix('.partial')
        tmp.write_bytes(payload)
        tmp.replace(dest)
    with dest.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    return dest, {'url': url, 'bytes': dest.stat().st_size, 'sha256': digest}


def run(results, cache, offline=False):
    from netCDF4 import Dataset

    cases = pd.read_csv(results / 'cases.csv')
    cases = cases[cases.split == 'external_test']
    tracks = pd.read_csv(results / 'trajectories.csv', usecols=['case_id', 'model', 'lat', 'lon', 'lead_h'])
    tracks = tracks[(tracks.model == 'observed') & tracks.case_id.isin(cases.case_id)].drop(columns='model')
    times = tracks.case_id.map(cases.set_index('case_id').t0_s) + 3600 * tracks.lead_h
    tracks['day'] = pd.to_datetime(times, unit='s', utc=True).dt.floor('D')
    cache.mkdir(parents=True, exist_ok=True)
    tracks['satellite_sic'] = np.nan
    inputs = {}
    for day, rows in tracks.groupby('day'):
        path, receipt = _file(day, cache, offline)
        with Dataset(path) as f:
            assert f.geospatial_bounds_crs == 'EPSG:6931' and f.product_version == '3.1'
            assert f.time_coverage_start[:10] == day.date().isoformat()
            assert f['xc'].units == f['yc'].units == 'km' and f['ice_conc'].units == '%'
            values = pixels(f['xc'][:], f['yc'][:], f['ice_conc'][0, :, :], f['status_flag'][0, :, :],
                            rows.lat.to_numpy(), rows.lon.to_numpy())
        tracks.loc[rows.index, 'satellite_sic'] = values
        inputs[day.date().isoformat()] = receipt
    support = pd.DataFrame((dict(case_id=key, satellite_status=status, satellite_sic_min=minimum,
                                 n_supported_hourly_positions=n) for key, col in tracks.groupby('case_id').satellite_sic
                            for status, minimum, n in [reduce_window(col.to_numpy())]))
    support = support.merge(cases[['case_id','sic_status','nominal_day','buoy']], validate='one_to_one')
    support.to_csv(results / 'satellite_icebird_windows.csv', index=False, float_format='%.12g')
    pair = pd.read_csv(results / 'paired.csv')
    pair = pair[pair.split == 'external_test'].merge(support[['case_id','satellite_status']], on='case_id', validate='many_to_one')
    all_metrics = []
    for status, matched in pair.groupby('satellite_status'):
        ref = matched[matched.model == 'persistence'].set_index(['case_id','horizon_h']).error_km
        for (model, h), frame in matched.groupby(['model','horizon_h']):
            p = ref.reindex(pd.MultiIndex.from_frame(frame[['case_id','horizon_h']])).to_numpy()
            all_metrics.append({'satellite_status': status, 'model': model, 'horizon_h': h}
                               | summarise_errors(frame, p))
    pd.DataFrame(all_metrics).to_csv(results / 'satellite_icebird_metrics.csv', index=False, float_format='%.12g')
    print(support.groupby(['sic_status', 'satellite_status']).size().to_string())
    summary = {
        'dataset': 'EUMETSAT OSI SAF OSI-450-a1 daily 25 km, CC BY 4.0',
        'doi': '10.15770/EUM_SAF_OSI_0023',
        'access_day_utc': datetime.now(timezone.utc).date().isoformat(),
        'uses': 'post-hoc IceBird subset, not a replacement for the primary comparison or proof of tethering',
        'status_counts': support.satellite_status.value_counts().to_dict(),
        'supplied_positions': len(tracks), 'inputs': inputs,
    }
    (results / 'satellite_icebird_manifest.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('results'))
    parser.add_argument('--cache', type=Path, default=Path('data/raw/osi450'))
    parser.add_argument('--offline', action='store_true')
    args = parser.parse_args()
    run(args.results, args.cache, args.offline)


if __name__ == '__main__':
    main()
