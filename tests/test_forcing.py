"""Forcing contracts exercised with independent synthetic fixtures, not live files."""
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal


@pytest.mark.parametrize("longitude_first", [True, False])
def test_acquisition_transposes_and_selects_exact_padded_records(tmp_path, longitude_first):
    from numcodecs import Blosc

    from scripts.acquire_era5 import acquire

    origin = int(datetime(1970, 1, 1, tzinfo=timezone.utc).timestamp())
    native = tmp_path / "native"
    metadata = {}
    codec = Blosc()
    lon = np.array([0.0, 90.0, 180.0, 270.0])
    lat = np.array([90.0, 82.0, 70.0, 60.0])
    hours = np.arange(0, 48, 6, dtype="<i8")
    values = (
        np.arange(hours.size)[:, None, None] * 100
        + np.arange(lat.size)[None, :, None] * 10
        + np.arange(lon.size)[None, None, :]
    ).astype("<f4")

    def write_array(name, array, dims, chunk, attrs=None):
        shape = (chunk, *array.shape[1:])
        metadata[name + "/.zarray"] = dict(
            zarr_format=2, shape=list(array.shape), chunks=shape, dtype=array.dtype.str,
            compressor=codec.get_config(), order="C", filters=None, fill_value="NaN",
        )
        metadata[name + "/.zattrs"] = {"_ARRAY_DIMENSIONS": dims, **(attrs or {})}
        (native / name).mkdir(parents=True)
        for first in range(0, len(array), chunk):
            key = ".".join([str(first // chunk)] + ["0"] * (array.ndim - 1))
            (native / name / key).write_bytes(codec.encode(array[first:first + chunk].copy()))

    write_array("time", hours, ["time"], 4,
                {"units": "hours since 1970-01-01", "calendar": "proleptic_gregorian"})
    write_array("latitude", lat, ["latitude"], 4)
    write_array("longitude", lon, ["longitude"], 4)
    dims = ["time", "longitude", "latitude"] if longitude_first else ["time", "latitude", "longitude"]
    for name, array, units in [("10m_u_component_of_wind", values, "m s**-1"),
                               ("10m_v_component_of_wind", -values, "m s**-1"),
                               ("sea_ice_cover", values / 1000, "(0 - 1)")]:
        array = array.transpose(0, 2, 1) if longitude_first else array
        write_array(name, array, dims, 2, {"units": units})
    (native / ".zmetadata").write_text(json.dumps({"zarr_consolidated_format": 1, "metadata": metadata}))
    licence = tmp_path / "LICENCE"
    licence.write_text("test fixture only\n")
    output = tmp_path / "subset.npz"
    cache = tmp_path / "cache"
    options = dict(root=native.as_uri(), licence_url=licence.as_uri(), cache=cache,
                   output=output, windows=[(origin + 12 * 3600, origin + 18 * 3600)],
                   cadence_hours=6, min_lat=68, padding_hours=6, workers=2)
    with pytest.raises(ValueError, match="chunk limit"):
        acquire(**options, max_chunks=2)
    assert not output.exists()
    assert not (cache / "10m_u_component_of_wind").exists()

    receipt = acquire(**options, max_chunks=9)
    assert receipt["coverage"][0]["n"] == 4
    assert receipt["shape"] == [4, 3, 4]
    assert receipt["chunks"] == 9
    with np.load(output, allow_pickle=False) as npz:
        assert_array_equal(npz["time_s"], [21600, 43200, 64800, 86400])
        assert_array_equal(npz["lat"], [70, 82, 90])
        assert_array_equal(npz["lon"], lon)
        expected = values[1:5, 2::-1, :]
        assert_array_equal(npz["u10"], expected)
        assert_array_equal(npz["v10"], -expected)
        assert_allclose(npz["sic"], expected / 1000)
    assert acquire(**options, max_chunks=9, offline=True)["output_sha256"] == receipt["output_sha256"]
    object_path = cache / "10m_u_component_of_wind/0.0.0"
    object_path.write_bytes(object_path.read_bytes() + b"tampered")
    with pytest.raises(ValueError, match="cached checksum mismatch"):
        acquire(**options, max_chunks=9, offline=True)


def write_field(tmp_path, *, u=1, v=0, sic=0, time=(0, 6, 12, 48, 54),
                lat=(80, 85, 90), lon=(0, 90, 180, 270), **extra):
    path = tmp_path / "field.npz"
    shape = (len(time), len(lat), len(lon))
    fields = {name: np.broadcast_to(np.asarray(value, dtype=np.float32), shape)
              for name, value in [("u10", u), ("v10", v), ("sic", sic)]}
    np.savez(path, time_s=time, lat=lat, lon=lon, **fields, **extra)
    return path


def test_wind_rotation_on_either_side_of_periodic_seam(tmp_path):
    from floecast.forcing import WindField

    # Equal EN vectors on different meridians are NOT parallel in Earth space.
    # Two symmetric unit-east directions separated by 90° project to cos(45°)
    # times the query's east direction; projected north cancels by symmetry.
    field = WindField.from_npz(write_field(tmp_path, u=np.arange(1, 6)[:, None, None]))
    result = field.sample(np.array([0, 3, 6])[:, None], 84, [-45, 315, 675, 45])
    assert result.shape == (3, 4, 2)
    east = np.broadcast_to((np.array([1, 1.5, 2]) * np.sqrt(0.5))[:, None], result.shape[:2])
    assert_allclose(result[..., 0], east, atol=2e-15)
    assert_allclose(result[..., 1], 0, atol=2e-15)
    assert_allclose(field.sample(0, 85, 270), [1, 0], atol=2e-15)


def test_exact_pole_uses_query_longitude_as_local_frame(tmp_path):
    from floecast.forcing import WindField

    # At 90N a Cartesian +X vector is tangent. Its component changes with
    # longitude even though the physical vector is the same everywhere.
    u = [0, -1, 0, 1]
    v = [-1, 0, 1, 0]
    field = WindField.from_npz(write_field(tmp_path, u=u, v=v))
    qlon = [-135, -45, 30, 45, 145]
    expected = -np.stack([np.sin(np.deg2rad(qlon)), np.cos(np.deg2rad(qlon))], axis=-1)
    assert_allclose(field.sample(12, 90, qlon), expected, atol=2e-15)


def test_meridional_vectors_are_projected_onto_query_tangent(tmp_path):
    from floecast.forcing import WindField

    field = WindField.from_npz(write_field(tmp_path, u=0, v=1))
    assert_allclose(field.sample(0, 82.5, 0), [0, np.cos(np.deg2rad(2.5))], atol=2e-15)


def test_uncovered_time_and_latitude_are_not_extrapolated(tmp_path):
    from floecast.forcing import WindField

    field = WindField.from_npz(write_field(tmp_path))
    times = [-1, 13, 30, 47, 55, 12, 48, 54, 12, 12, np.nan]
    lats = [85] * 8 + [79.999, 90.001, 85]
    values = field.sample(times, lats, 0)
    supported = [False] * 5 + [True] * 3 + [False] * 3
    assert_array_equal(np.isfinite(values).all(axis=-1), supported)
    assert_array_equal(np.isfinite(field.concentration(times, lats, 0)), supported)
    assert np.isnan(field.sample(12, 85, np.inf)).all()


def test_explicit_cadence_rejects_gap_even_with_two_records(tmp_path):
    from floecast.forcing import WindField

    field = WindField.from_npz(write_field(tmp_path, time=(0, 12), cadence_s=6))
    assert np.isnan(field.sample(6, 85, 0)).all()
    assert_allclose(field.sample(12, 85, 0), [1, 0], atol=2e-15)


def test_missing_wind_component_invalidates_vector_only_with_positive_weight(tmp_path):
    from floecast.forcing import WindField

    field = WindField.from_npz(write_field(tmp_path, v=[0, np.nan, 0, 0]))
    assert np.isnan(field.sample(3, 85, 1)).all()
    assert_allclose(field.sample(3, 85, 0), [1, 0], atol=2e-15)


def test_sic_retains_open_water_and_rejects_any_weighted_missing_corner(tmp_path):
    from floecast.forcing import WindField

    sic = np.zeros((5, 3, 4), dtype=np.float32)
    sic[:, :, 1] = np.nan  # unclassified, NOT open water
    sic[:2, :, 3] = 0.5
    sic[1, 2, 3] = 1
    sic[2, 2, 3] = np.nan  # missing only in second temporal slice at this point
    field = WindField.from_npz(write_field(tmp_path, sic=sic))
    assert_allclose(field.concentration([0, 3, 6], 87.5, [-45, 315, 675]), [0.25, 0.3125, 0.375])
    assert field.concentration(3, 85, 0) == 0
    assert field.concentration(6, 90, -90) == 1
    assert np.isnan(field.concentration(9, 90, -90))
    assert np.isnan(field.concentration(3, 85, 45))
    assert field.concentration(0, 85, 180) == 0
