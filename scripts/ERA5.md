# ERA5 forcing

Run from the project root in the project's Python environment (`numpy`, `numcodecs`). The baseline is WeatherBench 2 ERA5 at 6-hour cadence and 1.5° spacing; WeatherBench 2 uses first-order conservative regridding.[1] This is atmospheric reanalysis, not real-time forecasts or native-hourly forcing.

```sh
python scripts/acquire_era5.py                  # plan (coordinate/metadata reads only)
python scripts/acquire_era5.py --execute        # retrieve both study windows
PYTHONPATH=src python scripts/verify_era5.py    # read back the real baseline
```

The baseline preserves the IceBird and contiguous MOSAiC windows with 72 hours of padding at both ends. This is storage support, not permission to cross evaluation split boundaries. The visible coordinates are original values (approximately 69–90°N and 0–358.5°E with a periodic seam). The NPZ has `time_s` in UTC POSIX seconds, increasing `lat` and `lon`, scalar `cadence_s`, and float32 `u10`, `v10`, `sic` in `(time, latitude, longitude)` order. Wind is in m/s and sea ice concentration (SIC) is a unit fraction. The stored timestamps are inclusive; study evaluation windows retain their separate exclusive end rules.

The downloader uses anonymous HTTPS and decodes checked Zarr v2 Blosc/LZ4 chunks. The source chunks span the globe, so the geographic subset is taken **after** download and decoding. Transfers are bounded by `--max-chunks` and by per-object size; only small batches are decoded concurrently. Repeat the same command to resume. Under each source-specific cache, every object has a receipt with source URL, byte count, SHA-256 and a generation/last-modified/ETag where provided. A checksum mismatch is an error, not an invitation to silently replace the data. Each successful NPZ is checked before replacement and accompanied by a `.manifest.json` with the complete inventory, hash and coverage. Avoid concurrent jobs writing to the same cache/output. Use separate explicit `--output` paths for nondefault baseline windows.

```sh
python scripts/acquire_era5.py --offline --execute \
  --output data/raw/wb2/offline-replay/era5_wb2.npz
```

`WindField` interpolates in Earth-centered Cartesian components and projects to the local east/north frame at the query. Query longitude defines the coordinate basis at the exact pole; the source pole row is retained, not forced to be uniform. The native archive's coastal and land masks are not treated as open water. SIC queries use only stencils whose positively weighted corners all contain valid fractions; even one missing corner makes the result missing. This does not resolve mixed coast cells or identify land, sea ice attachment or buoy motion; a finite fraction near coasts still has coarse spatial support. Neither wind nor SIC bridges the missing interval between campaigns or extrapolates outside the retained latitude or time range.

## Bounded hourly check

The anonymous ARCO-ERA5 option uses the provider's hourly 0.25° product.[3] The following pilot fetches 25 hours × 3 variables and covers 80–90°N, all longitudes. The full padded two-window plan would require 22,398 globally chunked field objects and is rejected by the default hourly limit (150); no study-wide hourly acquisition is implied. The WeatherBench 2 hourly mirror is a metadata-checked alternative, not used for the pilot.

```sh
python scripts/acquire_era5.py --source arco-hourly \
  --window 2019-04-06T00:00 2019-04-07T00:00 --min-lat 80 --max-chunks 75 --execute
PYTHONPATH=src python scripts/verify_era5.py \
  --hourly data/raw/arco-hourly/era5_arco_hourly.npz \
  --offline-replay data/raw/wb2/offline-replay/era5_wb2.npz \
  --report scripts/era5_verification.json
```

The retained real-data readback is `scripts/era5_verification.json`. Baseline wind is finite at all grid records; 69.1% of SIC entries are finite (unweighted over archived grid records, not a geographic area or buoy-track fraction). The one-day ARCO pilot gave a wind vector RMS difference of 0.42 m/s between hourly forcing and linear interpolation of the same data thinned to six hours. At the shared six-hour timestamps, ARCO vs WeatherBench 2 gave 0.62 m/s RMS; that comparison includes differences in spatial resolution and source preprocessing. Neither diagnostic represents a hindcast accuracy estimate or an uncertainty distribution over the full campaign.

## Data credit

Contains modified Copernicus Climate Change Service information (2019–2020). Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.[2][4]

## Sources

[1] https://weatherbench2.readthedocs.io/en/latest/data-guide.html — WeatherBench 2 Data Guide
[2] https://storage.googleapis.com/weatherbench2/datasets/era5/LICENSE — WeatherBench 2 ERA5 bucket licence
[3] https://github.com/google-research/arco-era5/blob/main/README.md — ARCO-ERA5 provider documentation
[4] https://cds.climate.copernicus.eu/licences/licence-to-use-copernicus-products — CDS Licence to Use Copernicus Products
