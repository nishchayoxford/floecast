#!/usr/bin/env python3
"""Read back the study forcing and quantify a bounded hourly sensitivity."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from acquire_era5 import atomic, file_sha256, json_bytes, seconds, utc
from floecast.forcing import WindField


def load_checked(path):
    receipt = json.loads(path.with_suffix(".manifest.json").read_bytes())
    if receipt["status"] != "complete" or file_sha256(path) != receipt["output_sha256"]:
        raise ValueError(f"incomplete archive or bad digest: {path}")
    field = WindField.from_npz(path)
    assert_array_equal(field.u10.shape, receipt["shape"])
    assert_array_equal(field.cadence_s, receipt["cadence_hours"] * 3600)
    stride = int(field.cadence_s)
    for key in ("u10", "v10", "sic"):
        values = getattr(field, key)
        finite = np.isfinite(values)
        assert_array_equal([int(finite.sum()), int((~finite).sum())],
                           [receipt["field_stats"][key][name] for name in ("finite", "missing")])
        if key != "sic" and not np.all(finite):
            raise ValueError(f"missing wind: {path} {key}")
    assert_array_equal(int(np.count_nonzero(field.sic == 0)), receipt["field_stats"]["sic"]["exact_zero"])
    for start, stop in _spans(field.time_s, stride):
        if not np.isfinite(field.sample(start, field.lat[-1], -0.3)).all():
            raise ValueError(f"non-finite first wind at pole: {path}, {utc(start)}")
        if not np.isfinite(field.sample(stop, field.lat[0], 0.3)).all():
            raise ValueError(f"non-finite last wind at lower latitude: {path}, {utc(stop)}")
    return field, receipt


def _spans(time_s, stride):
    indices = np.flatnonzero(np.diff(time_s) != stride)
    return list(zip(time_s[np.r_[0, indices + 1]], time_s[np.r_[indices, len(time_s) - 1]]))


def summarize(field, receipt):
    sic_finite = np.isfinite(field.sic)
    return {k: receipt[k] for k in (
        "source", "licence_url", "attribution", "nonresponsibility", "field_stats", "latitude", "longitude",
        "coverage", "cadence_hours", "chunks", "shape", "output_sha256", "output_bytes", "raw_bytes"
    )} | {
        "sic_finite_fraction": float(sic_finite.mean()),
        "pole_sic_finite_fraction": float(sic_finite[:, -1].mean()),
    }


def difference(left_wind, right_wind, left_sic, right_sic):
    dv = np.linalg.norm(left_wind - right_wind, axis=-1)
    if not np.isfinite(dv).all():
        raise ValueError("wind comparison is not fully supported")
    mask = np.isfinite(left_sic) & np.isfinite(right_sic)
    ds = left_sic[mask] - right_sic[mask]
    return dict(n_wind=int(dv.size), wind_vector_rms_m_s=float(np.sqrt(np.mean(dv**2))),
                wind_vector_max_m_s=float(np.max(dv)), n_sic_common=int(mask.sum()),
                n_sic_left_missing=int((~np.isfinite(left_sic)).sum()),
                n_sic_right_missing=int((~np.isfinite(right_sic)).sum()),
                sic_rms_fraction=float(np.sqrt(np.mean(ds**2))) if ds.size else None)


def hourly_sensitivity(base, fine):
    begin = seconds("2019-04-06T00:00:00")
    hours = np.arange(25)
    time_s = begin + hours * 3600
    assert_array_equal(fine.time_s, time_s)
    assert_array_equal(fine.lat, np.arange(80, 90.25, 0.25))
    assert_array_equal(fine.lon, np.arange(0, 360, 0.25))
    lats = np.array([81.125, 83.625, 86.125, 88.625])
    lons = np.arange(0.875, 360, 3)
    matched = hours % 6 == 0
    fine_6h = WindField(time_s[matched], fine.lat, fine.lon, fine.u10[matched], fine.v10[matched],
                        fine.sic[matched], cadence_s=21600)

    def sample(field, clock):
        query = clock[:, None, None], lats[None, :, None], lons
        return field.sample(*query), field.concentration(*query)

    # Same fine spatial grid, only thinning of time. At the shared timestamps
    # decimation must change nothing; only off-six-hour samples enter the score.
    for hourly, thinned in zip(sample(fine, time_s[matched]), sample(fine_6h, time_s[matched])):
        assert_allclose(hourly, thinned, atol=1e-12, rtol=0, equal_nan=True)
    fw, fs = sample(fine, time_s[~matched])
    dw, ds = sample(fine_6h, time_s[~matched])
    # Same timestamps only, but both source grid and grid preprocessing differ.
    cw, cs = sample(base, time_s[matched])
    mw, ms = sample(fine, time_s[matched])
    return dict(
        time_range_utc=[utc(time_s[0]), utc(time_s[-1])], latitude_deg_n=lats.tolist(),
        longitude_deg_e=dict(first=float(lons[0]), last=float(lons[-1]), step=3, n=len(lons)),
        temporal_only_arco_hourly_vs_arco_thinned6h=difference(fw, dw, fs, ds),
        matched_time_arco_vs_wb2_spatial_and_processing=difference(mw, cw, ms, cs),
    )


def verify(base_path, hourly_path=None, replay_path=None):
    base, receipt = load_checked(base_path)
    start_end = [("2019-04-03", "2019-07-04"), ("2019-10-29", "2020-06-04")]
    expected = np.concatenate([np.arange(seconds(a), seconds(b) + 1, 21600) for a, b in start_end])
    assert_array_equal(base.time_s, expected)
    assert_allclose(base.lat, np.arange(69, 91, 1.5), atol=1e-12, rtol=0)
    assert_allclose(base.lon, np.arange(0, 360, 1.5), atol=1e-12, rtol=0)
    time = seconds("2019-04-06T03:00:00")
    seam_a = base.sample(time, 86.25, -0.75)
    seam_b = base.sample(time, 86.25, 359.25)
    assert_allclose(seam_a, seam_b, atol=1e-12, rtol=0)
    i, j, k = np.searchsorted(base.time_s, time) - 1, 12, 239
    assert_allclose(base.sample(base.time_s[i], base.lat[j], base.lon[k]),
                    [base.u10[i, j, k], base.v10[i, j, k]], atol=1e-12, rtol=0)
    gap = seconds("2019-08-01")
    if not (np.isnan(base.sample(gap, 86.25, 359.25)).all()
            and np.isnan(base.concentration(gap, 86.25, 359.25))):
        raise ValueError("interpolator bridged the study's unarchived time gap")
    baseline = summarize(base, receipt)
    sic = base.concentration(time, 86.25, -0.75)
    baseline["seam_probe"] = dict(time_utc=utc(time), lat=86.25, lon=[-0.75, 359.25],
                                  wind_en_m_s=seam_a.tolist(), sic=float(sic) if np.isfinite(sic) else None)
    if replay_path is not None:
        replay, r = load_checked(replay_path)
        for key in ("time_s", "lat", "lon", "u10", "v10", "sic"):
            assert_array_equal(getattr(replay, key), getattr(base, key))
        baseline["offline_replay"] = {"arrays_equal": True, "same_npz_sha256": r["output_sha256"] == receipt["output_sha256"]}
    result = {"baseline": baseline}
    if hourly_path is not None:
        fine, r = load_checked(hourly_path)
        result.update(hourly_pilot=summarize(fine, r), sensitivity=hourly_sensitivity(base, fine))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline", type=Path, default=Path("data/processed/era5_wb2.npz"))
    p.add_argument("--hourly", type=Path)
    p.add_argument("--offline-replay", type=Path)
    p.add_argument("--report", type=Path, help="optional JSON verification report")
    args = p.parse_args()
    report = json_bytes(verify(args.baseline, args.hourly, args.offline_replay))
    if args.report is not None:
        atomic(args.report, lambda f: f.write(report))
    print(report.decode(), end="")


if __name__ == "__main__":
    main()
