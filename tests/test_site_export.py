"""Synthetic exporter contract. No fixture data may enter a deployable tree."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
MODELS = ("stationary", "persistence", "wind_reference", "wind_calibrated", "dynamic")
HORIZONS = (6, 12, 24, 48, 72)


def table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def producer(tmp_path):
    folder = tmp_path / "SYNTHETIC-FIXTURE"
    folder.mkdir()
    case = dict(case_id="fixture/α", split="external_test", group="icebird", buoy="FIXTURE",
                nominal_day="2019-04-06", issue_utc="2019-04-06T00:00:00Z", t0_s=1554508800,
                lat0=81, lon0=16, sic_status="missing", sic_min="nan")
    table(folder / "cases.csv", [case])
    index = {"case_id": case["case_id"], "split": case["split"], "group": case["group"], "buoy": case["buoy"]}
    table(folder / "paired.csv", [dict(index, model=m, horizon_h=h, error_km=idx + h / 100,
                                    pred_lat=81.1, pred_lon=16.2, obs_lat=81.2, obs_lon=16.3,
                                    heading_error_deg="nan", observed_speed_ms=.22, predicted_speed_ms=.2)
                                 for h in HORIZONS for idx, m in enumerate(MODELS)])
    table(folder / "metrics.csv", [dict(split=case["split"], model=m, horizon_h=h, n=1,
                                       rmse_km=idx + h / 100, skill_rmse="nan")
                                  for h in HORIZONS for idx, m in enumerate(MODELS)])
    table(folder / "trajectories.csv", [dict(case_id=case["case_id"], model=m, lead_h=h,
                                          lat=81+h/1000, lon=16+h/1000, wind_e_ms=3,
                                          wind_n_ms=4 if h != 1 else "", sic="",
                                          error_km=0, drift_speed_ms=.2 if h else "")
                                       for h in range(73) for m in (*MODELS, "observed")])
    (folder / "run.json").write_text(json.dumps({"evidence_kind": "synthetic_fixture"}))
    return folder


def builder():
    path = ROOT / "scripts/build_website.py"
    assert path.is_file(), "website exporter is not implemented"
    spec = importlib.util.spec_from_file_location("site_export", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_export_preserves_arrays_and_null_support(producer):
    package, tracks = builder().export_results(producer, allow_fixture=True)
    case, = package["cases"]
    assert package["evidence"] == "synthetic_fixture"
    assert case["case_id"] == "fixture/α" and "/" not in case["asset"]
    assert package["counts"]["paired"] == 25
    idx = {key: i for i, key in enumerate(package["track_columns"])}
    row = tracks[case["asset"]]["observed"][1]
    xy = Transformer.from_crs(4326, 3413, always_xy=True).transform(16.001,81.001)
    assert row[idx["x_km"]] == pytest.approx(xy[0]/1000, abs=1e-6)
    assert row[idx["y_km"]] == pytest.approx(-xy[1]/1000, abs=1e-6)
    assert row[idx["wind_n_ms"]] is None and row[idx["sic"]] is None
    assert tracks[case["asset"]]["dynamic"][0][idx["drift_speed_ms"]] is None
    assert package["metrics"][0]["skill_rmse"] is None
    assert all(t["case_id"] == "fixture/α" for t in package["cases"])


def test_refuses_fixture_release(producer, tmp_path):
    output = tmp_path / "deploy"
    with pytest.raises(ValueError, match="fixture"):
        builder().build(output, producer)
    assert not output.exists()


def test_incomplete_trajectory_rejected(producer):
    path = producer / "trajectories.csv"
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    table(path, rows[:-1])
    with pytest.raises(ValueError, match="trajectory"):
        builder().export_results(producer, allow_fixture=True)


def test_basemap_scale_verified():
    from pyproj import Proj
    atlas = builder().cartography()
    assert atlas["projection"] == "EPSG:3413" and len(atlas["land"]) > 2000
    assert len(atlas["coast"]) > 2000 and "naturalearthdata.com" in atlas["license_url"]
    projection = Proj("EPSG:3413")
    sample = next(sample for sample in atlas["scale_table"] if sample[2] == 80)
    assert sample[0] == pytest.approx(abs(projection(-45,80)[1])/1000)
    assert sample[1] == pytest.approx(projection.get_factors(-45,80).meridional_scale)


def test_staged_site_includes_original_code_permission_notice(tmp_path):
    output = tmp_path / 'preview'
    builder().build(output, tmp_path / 'unused', pending=True)
    assert (output / 'LICENSE').read_bytes() == (ROOT / 'LICENSE').read_bytes()


def test_staged_site_exposes_only_public_contact_channels(tmp_path):
    output = tmp_path / 'preview'
    builder().build(output, tmp_path / 'unused', pending=True)
    page = (output / 'index.html').read_text(encoding='utf-8')
    assert 'href="#contact"' in page and 'id="contact"' in page
    assert 'Nishchay Tiwari' in page and 'MSc in Aeronautical Engineering' in page
    assert 'href="https://github.com/nishchayoxford"' in page
    assert 'href="https://github.com/nishchayoxford/floecast/issues"' in page
    assert 'mailto:' not in page and 'tel:' not in page


def test_report_receipt_binds_pdf_and_complete_inputs(producer, tmp_path):
    site = builder()
    report = tmp_path / 'fixture.pdf'
    report.write_bytes(b'%PDF-1.5 unrendered dummy test bytes')
    selected = (*site.RESULT_TABLES, 'run.json')
    for name in selected:
        if not (producer / name).exists():
            (producer / name).write_text('test-boundary\n')
    files = {f'results/{name}': hashlib.sha256((producer / name).read_bytes()).hexdigest() for name in selected}
    (tmp_path / 'fixture.manifest.json').write_text(json.dumps({
        'evidence_kind': 'study', 'pdf_sha256': hashlib.sha256(report.read_bytes()).hexdigest(),
        'inputs_sha256': files,
    }))
    site.verify_report(report, producer, None, None)
    report.write_bytes(b'%PDF-1.5 changed dummy test bytes')
    with pytest.raises(ValueError, match='PDF checksum'):
        site.verify_report(report, producer, None, None)
    report.write_bytes(b'%PDF-1.5 unrendered dummy test bytes')
    (producer / 'run.json').write_text('{}')
    with pytest.raises(ValueError, match='run.json'):
        site.verify_report(report, producer, None, None)


def test_cli_pending_build_ignores_unverifiable_report(tmp_path):
    report = tmp_path / 'unverified.pdf'
    report.write_bytes(b'%PDF-1.5 dummy bytes intentionally missing a receipt')
    target = tmp_path / 'preview'
    command = [sys.executable, str(ROOT / 'scripts/build_website.py'), '--pending',
               '--report', str(report), '--output', str(target)]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert json.loads((target / 'data/status.json').read_text()) == {'state': 'pending', 'report': False}
    assert not (target / 'reports').exists()
    rejected = subprocess.run([*command, '--require-report'], cwd=tmp_path, capture_output=True, text=True)
    assert rejected.returncode == 2 and 'cannot be combined' in rejected.stderr
