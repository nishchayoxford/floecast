#!/usr/bin/env python3
"""Fetch checked ERA5 Zarr-v2 objects and stream the Arctic subset to NPZ."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from numcodecs import get_codec

WB2_BASE = "https://storage.googleapis.com/weatherbench2/datasets/era5/"
LICENCE = WB2_BASE + "LICENSE"
SOURCES = {
    "wb2": (WB2_BASE + "1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr", 6, 700),
    "wb2-hourly": (WB2_BASE + "1959-2023_01_10-full_37-1h-0p25deg-chunk-1.zarr", 1, 150),
    "arco-hourly": ("https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
                    "full_37-1h-0p25deg-chunk-1.zarr-v3", 1, 150),
}
STUDY = [("2019-04-06", "2019-07-01"), ("2019-11-01", "2020-06-01")]
VARIABLES = {"u10": "10m_u_component_of_wind", "v10": "10m_v_component_of_wind", "sic": "sea_ice_cover"}
NONRESPONSIBILITY = ("Neither the European Commission nor ECMWF is responsible for any use "
                     "that may be made of the Copernicus information or data it contains.")


def seconds(value):
    dt = datetime.fromisoformat(value)
    return int((dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)).timestamp())


def utc(value):
    return datetime.fromtimestamp(int(value), timezone.utc).isoformat().replace("+00:00", "Z")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def file_sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def json_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def atomic(path, writer, check=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=path.name + ".", suffix=".part", delete=False) as f:
        staged = Path(f.name)
        try:
            writer(f)
            f.close()
            if check is not None:
                check(staged)
            os.replace(staged, path)
        finally:
            staged.unlink(missing_ok=True)


class ObjectCache:
    def __init__(self, root, path, offline=False):
        self.root = root.rstrip("/")
        self.path = Path(path)
        self.offline = offline
        self.records = {}

    def get(self, key, *, url=None, limit=16 << 20):
        url = url or f"{self.root}/{key}"
        path = self.path / key
        receipt_path = path.with_name(path.name + ".receipt.json")
        if path.exists() and receipt_path.exists():
            receipt = json.loads(receipt_path.read_bytes())
            if receipt["url"] != url:
                raise ValueError(f"cache URL mismatch for {key}; use a distinct cache for each source")
            if path.stat().st_size > limit or path.stat().st_size != receipt["bytes"]:
                raise ValueError(f"cached checksum mismatch for {key} (size changed)")
            data = path.read_bytes()
            if sha256(data) != receipt["sha256"]:
                raise ValueError(f"cached checksum mismatch for {key}")
        else:
            if self.offline:
                raise FileNotFoundError(f"offline cache has no checked object: {key}")
            for attempt in range(4):
                try:
                    request = Request(url, headers={"Accept-Encoding": "identity", "User-Agent": "FloeCast-ERA5/1"})
                    with urlopen(request, timeout=30) as obj:
                        length = obj.headers.get("Content-Length")
                        if length is not None and int(length) > limit:
                            raise ValueError(f"object exceeds byte limit: {url}")
                        data = obj.read(limit + 1)
                        if len(data) > limit:
                            raise ValueError(f"object exceeds byte limit: {url}")
                        if length is not None and len(data) != int(length):
                            raise OSError(f"incomplete HTTP object: {url}")
                        receipt = {"url": url, "bytes": len(data), "sha256": sha256(data)}
                        for header in ("ETag", "Last-Modified", "x-goog-generation"):
                            if obj.headers.get(header) is not None:
                                receipt[header.lower()] = obj.headers[header]
                    break
                except (OSError, URLError) as exc:
                    if attempt == 3 or (isinstance(exc, HTTPError) and exc.code not in (408, 429, 500, 502, 503, 504)):
                        raise
                    time.sleep(0.5 * 2**attempt)
            atomic(path, lambda f: f.write(data))
            atomic(receipt_path, lambda f: f.write(json_bytes(receipt)))
        self.records[key] = receipt
        return data


class ZarrV2:
    def __init__(self, cache):
        self.cache = cache
        consolidated = json.loads(cache.get(".zmetadata"))
        if consolidated["zarr_consolidated_format"] != 1:
            raise ValueError("expected Zarr-v2 consolidated metadata")
        self.metadata = consolidated["metadata"]

    def spec(self, name):
        spec = self.metadata[f"{name}/.zarray"]
        attrs = self.metadata[f"{name}/.zattrs"]
        if (spec["zarr_format"] != 2 or spec["order"] != "C" or spec["filters"]
                or spec.get("dimension_separator", ".") != "."
                or spec["compressor"]["id"] != "blosc" or spec["compressor"]["cname"] != "lz4"
                or len(spec["shape"]) != len(spec["chunks"]) or len(spec["shape"]) != len(attrs["_ARRAY_DIMENSIONS"])):
            raise ValueError(f"unsupported Zarr encoding for {name}")
        return spec, attrs

    def chunk(self, name, index, spec):
        dtype = np.dtype(spec["dtype"])
        shape = spec["chunks"]
        key = ".".join([str(index)] + ["0"] * (len(shape) - 1))
        nbytes = int(np.prod(shape, dtype=np.int64)) * dtype.itemsize
        data = self.cache.get(f"{name}/{key}", limit=nbytes + 16)
        raw = get_codec(spec["compressor"]).decode(data)
        if len(raw) != nbytes:
            raise ValueError(f"incorrect decoded chunk size for {name}/{key}: {len(raw)} != {nbytes}")
        return np.frombuffer(raw, dtype=dtype).reshape(shape)

    def coordinate(self, name):
        spec, attrs = self.spec(name)
        if attrs["_ARRAY_DIMENSIONS"] != [name] or spec["shape"] != list(spec["chunks"]):
            raise ValueError(f"unsupported coordinate chunks: {name}")
        return self.chunk(name, 0, spec).astype(np.float64)


def intervals(windows, *, stride, padding, origin, records):
    if not windows:
        raise ValueError("at least one UTC window is required")
    spans = []
    for left, right in sorted(windows):
        if left >= right:
            raise ValueError("window start must precede its exclusive end")
        start = (left - padding - origin) // stride
        end = -((origin - right - padding) // stride)  # ceil, inclusive index
        if start < 0 or end >= records:
            raise ValueError("padded window is outside the source time axis")
        if spans and start <= spans[-1][1] + 1:
            spans[-1][1] = max(end, spans[-1][1])
        else:
            spans.append([start, end])
    return spans


def acquire(*, root, licence_url, cache, output, windows, cadence_hours, licence_key="LICENSE", min_lat=68,
            padding_hours=72, max_chunks=700, workers=6, offline=False, dry_run=False, quiet=True):
    if not (1 <= workers <= 12 and 0 <= padding_hours and 0 < cadence_hours and 0 < max_chunks
            and -90 <= min_lat < 90):
        raise ValueError("invalid worker count, cadence, padding, chunk limit or min latitude")
    stride = cadence_hours * 3600
    objects = ObjectCache(root, cache, offline)
    zarr = ZarrV2(objects)
    t_spec, t_attrs = zarr.spec("time")
    if (t_attrs["_ARRAY_DIMENSIONS"] != ["time"] or t_attrs["calendar"] != "proleptic_gregorian"
            or not t_attrs["units"].startswith("hours since ") or np.dtype(t_spec["dtype"]).kind != "i"):
        raise ValueError("unsupported ERA5 time coordinate")
    epoch_s = seconds(t_attrs["units"].removeprefix("hours since "))
    time_chunks = {0: zarr.chunk("time", 0, t_spec)}
    origin = epoch_s + 3600 * int(time_chunks[0][0])
    spans = intervals(windows, stride=stride, padding=padding_hours * 3600, origin=origin,
                      records=t_spec["shape"][0])
    i_time = np.concatenate([np.arange(start, end + 1) for start, end in spans])
    time_s = origin + stride * i_time
    lat_full, lon_full = (zarr.coordinate(name) for name in ("latitude", "longitude"))
    i_lat = np.flatnonzero(lat_full >= min_lat)
    i_lat = i_lat[np.argsort(lat_full[i_lat])]
    i_lon = np.argsort(lon_full)
    lat, lon = lat_full[i_lat], lon_full[i_lon]
    if (len(lat) < 2 or len(lon) < 2 or not np.all(np.isfinite(lat_full))
            or not np.all(np.diff(lat) > 0) or lat[-1] > 90 or not 0 <= lon[0] < lon[-1] < 360
            or not np.allclose(np.diff(np.r_[lon, lon[0] + 360]), 360 / len(lon))):
        raise ValueError("expected a valid Arctic latitude subset and complete periodic longitude grid")
    dims = {"time": t_spec["shape"][0], "latitude": len(lat_full), "longitude": len(lon_full)}
    specs, tasks = {}, []
    for short, native in VARIABLES.items():
        spec, attrs = zarr.spec(native)
        order = attrs["_ARRAY_DIMENSIONS"]
        expected_unit = "(0 - 1)" if short == "sic" else "m s**-1"
        if (order not in (["time", "latitude", "longitude"], ["time", "longitude", "latitude"])
                or spec["shape"] != [dims[axis] for axis in order]
                or spec["chunks"][1:] != spec["shape"][1:]
                or np.dtype(spec["dtype"]) != np.dtype("<f4") or attrs["units"] != expected_unit):
            raise ValueError(f"unexpected ERA5 shape, dimension order, or units for {native}")
        specs[short] = spec, order
        tasks += [(short, int(index)) for index in np.unique(i_time // spec["chunks"][0])]
    if len(tasks) > max_chunks:
        raise ValueError(f"chunk limit exceeded: plan needs {len(tasks)} field objects, limit is {max_chunks}")
    t_chunk = t_spec["chunks"][0]
    for chunk in np.unique(i_time // t_chunk):
        if chunk not in time_chunks:
            time_chunks[chunk] = zarr.chunk("time", int(chunk), t_spec)
        select = i_time // t_chunk == chunk
        if not np.array_equal(epoch_s + 3600 * time_chunks[chunk][i_time[select] % t_chunk], time_s[select]):
            raise ValueError("decoded ERA5 times do not match every planned UTC record")
    if not quiet:
        print(f"{len(tasks)} field objects; shape {(len(i_time), len(lat), len(lon))}; {root}", flush=True)
    first_year, last_year = utc(time_s[0])[:4], utc(time_s[-1])[:4]
    years = first_year if first_year == last_year else f"{first_year}–{last_year}"
    receipt = dict(schema_version=1, source=root.rstrip("/"), licence_url=licence_url,
                   attribution=f"Contains modified Copernicus Climate Change Service information ({years}).",
                   nonresponsibility=NONRESPONSIBILITY, variables=VARIABLES,
                   units={"u10": "m/s", "v10": "m/s", "sic": "fraction"},
                   cadence_hours=cadence_hours, min_lat_requested=min_lat, padding_hours=padding_hours,
                   chunks=len(tasks), shape=[len(i_time), len(lat), len(lon)],
                   latitude=[float(lat[0]), float(lat[-1])], longitude=[float(lon[0]), float(lon[-1])],
                   windows_unpadded_utc=[list(map(utc, window)) for window in windows],
                   coverage=[dict(start_utc=utc(origin + stride * start), end_utc=utc(origin + stride * end),
                                  n=end - start + 1) for start, end in spans])
    if dry_run:
        return receipt
    objects.get(licence_key, url=licence_url)
    fields = {short: np.empty(receipt["shape"], dtype=np.float32) for short in VARIABLES}

    def download(task):
        short, index = task
        spec, order = specs[short]
        width = spec["chunks"][0]
        lo, hi = np.searchsorted(i_time, [index * width, (index + 1) * width])
        offsets = i_time[lo:hi] - index * width
        decoded = zarr.chunk(VARIABLES[short], index, spec)
        if order[1] == "longitude":
            decoded = decoded.transpose(0, 2, 1)
        return short, lo, hi, decoded[np.ix_(offsets, i_lat, i_lon)]

    # Only bounded batches of decoded subsets remain in memory.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for first in range(0, len(tasks), workers * 2):
            batch = tasks[first:first + workers * 2]
            for short, lo, hi, subset in pool.map(download, batch):
                fields[short][lo:hi] = subset
            if not quiet and ((first // (workers * 2)) % 10 == 0 or first + len(batch) == len(tasks)):
                print(f"Checked {first + len(batch)}/{len(tasks)} field objects", flush=True)

    # Conservative regridding can round beyond 1 by a few float32 ULPs.
    # Reject gross invalid values; never fill missing data.
    field_stats = {}
    for short, field in fields.items():
        finite = np.isfinite(field)
        if not np.any(finite) or np.any(np.isinf(field)):
            raise ValueError(f"empty or infinite values in {short}")
        low, high = float(field[finite].min()), float(field[finite].max())
        stats = {"raw_range": [low, high], "finite": int(finite.sum()), "missing": int((~finite).sum())}
        if short == "sic":
            eps = 16 * np.finfo(np.float32).eps
            if low < -eps or high > 1 + eps:
                raise ValueError(f"SIC is not a unit fraction: {(low, high)}")
            stats["roundoff_clipped"] = int(np.count_nonzero((field < 0) | (field > 1)))
            np.clip(field, 0, 1, out=field)
            stats["exact_zero"] = int(np.count_nonzero(field == 0))
        field_stats[short] = stats

    output = Path(output)
    payload = dict(time_s=time_s, lat=lat, lon=lon, cadence_s=np.int64(stride), **fields)

    def verify_npz(path):
        with np.load(path, allow_pickle=False) as saved:
            for key, arr in payload.items():
                if not np.array_equal(saved[key], arr, equal_nan=True):
                    raise ValueError(f"NPZ read-back differs at {key}")

    atomic(output, lambda f: np.savez_compressed(f, **payload), check=verify_npz)
    receipt.update(status="complete", field_stats=field_stats, output_file=output.name,
                   output_bytes=output.stat().st_size, output_sha256=file_sha256(output),
                   raw_bytes=sum(obj["bytes"] for obj in objects.records.values()), objects=objects.records)
    atomic(output.with_suffix(".manifest.json"), lambda f: f.write(json_bytes(receipt)))
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=SOURCES, default="wb2")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--window", action="append", nargs=2, metavar=("START_UTC", "END_EXCLUSIVE_UTC"),
                        help="repeatable ISO 8601 UTC window; defaults to both study periods for wb2")
    parser.add_argument("--min-lat", type=float, default=68)
    parser.add_argument("--padding-hours", type=int, default=None, help="default: 72 for WB2, 0 for hourly")
    parser.add_argument("--max-chunks", type=int, help="maximum planned field objects, counted before downloading")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--offline", action="store_true", help="read only verified cached objects")
    parser.add_argument("--execute", action="store_true", help="without this option only plan, no field downloads")
    args = parser.parse_args()
    if args.source != "wb2" and not args.window:
        parser.error("hourly sources require an explicit bounded --window")
    root, cadence, default_limit = SOURCES[args.source]
    # ARCO documents the Copernicus Products licence. Its historical PDF link
    # no longer resolves; use the corresponding live CDS licence page.
    arco = args.source == "arco-hourly"
    licence = "https://cds.climate.copernicus.eu/licences/licence-to-use-copernicus-products" if arco else LICENCE
    name = args.source.replace("-", "_")
    cache = args.cache or Path(f"data/raw/{args.source}")
    output = args.output or ((Path("data/processed") if args.source == "wb2" else cache) / f"era5_{name}.npz")
    try:
        receipt = acquire(root=root, licence_url=licence, cache=cache, output=output,
                          licence_key="LICENSE.cds.html" if arco else "LICENSE",
                          windows=[tuple(map(seconds, window)) for window in (args.window or STUDY)],
                          min_lat=args.min_lat, cadence_hours=cadence,
                          padding_hours=(72 if args.source == "wb2" else 0) if args.padding_hours is None else args.padding_hours,
                          max_chunks=default_limit if args.max_chunks is None else args.max_chunks,
                          workers=args.workers, offline=args.offline, dry_run=not args.execute, quiet=False)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"Acquisition failed: {exc}\n")
    print(json_bytes({key: value for key, value in receipt.items() if key != "objects"}).decode(), end="")


if __name__ == "__main__":
    main()
