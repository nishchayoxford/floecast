#!/usr/bin/env python3
"""Build the offline-input, subpath-safe FloeCast research atlas."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from pathlib import PurePosixPath
import shutil
import struct
import tempfile
from collections import defaultdict
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from pyproj import Geod, Proj, Transformer

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "website"
MODELS = ("stationary", "persistence", "wind_reference", "wind_calibrated", "dynamic")
HORIZONS = (6, 12, 24, 48, 72)
PROJECT = Transformer.from_crs(4326, 3413, always_xy=True)
GEOD = Geod(ellps="WGS84")
TERMS = "https://www.naturalearthdata.com/about/terms-of-use/"
NE = {
    "land": "0b8e670cf80dce9cbebe2a193bc44ba5602758c22e1fa603980553646d7ff162",
    "coastline": "640f805509b822f57f4840a2e18d9ff2412cf1cf6976124701c2789436166fde",
}
CASE_TEXT = ("case_id", "split", "group", "buoy", "nominal_day", "issue_utc", "sic_status")
CASE_NUM = ("t0_s", "lat0", "lon0", "u0_ms", "v0_ms", "wind_mean_ms", "wind_turn_deg", "sic_min", "timing_lag_s",
            "u6_ms", "v6_ms", "u12_ms", "v12_ms", "u24_ms", "v24_ms")
TRACK = ("lat", "lon", "wind_e_ms", "wind_n_ms", "sic", "error_km", "drift_speed_ms")
TRACK_COLUMNS = (*TRACK, "x_km", "y_km")
RESULT_TABLES = ("cases.csv", "paired.csv", "metrics.csv", "regimes.csv", "bootstrap.csv", "trajectories.csv")


def get_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        yield from csv.DictReader(handle)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def number(text):
    if text is None or text == "" or str(text).lower() in ("na", "null", "none"):
        return None
    value = float(text)
    return value if math.isfinite(value) else None


def numeric_row(row, text_keys):
    return {key: (value if key in text_keys else number(value)) for key, value in row.items()}


def xy(lon, lat):
    if lon is None or lat is None or not -90 <= lat <= 90 or not -180 <= lon <= 360:
        raise ValueError("Invalid geographic coordinates")
    x, y = PROJECT.transform(lon, lat)
    return x / 1000, -y / 1000


def shapefile_parts(path, stem, expected):
    """Read only the pinned Natural Earth polygon/polyline geometry (no GIS runtime)."""
    if sha(path) != expected:
        raise ValueError(f"Natural Earth checksum mismatch: {path.name}")
    with ZipFile(path) as archive:
        version = archive.read(f"{stem}.VERSION.txt").decode().strip()
        content = archive.read(f"{stem}.shp")
    if version != "4.1.0":
        raise ValueError(f"Unexpected Natural Earth archive version: {version}")
    offset = 100
    while offset < len(content):
        _, length = struct.unpack_from(">ii", content, offset)
        record = memoryview(content)[offset + 8:offset + 8 + 2 * length]
        offset += 8 + 2 * length
        kind, = struct.unpack_from("<i", record)
        if kind == 0:
            continue
        if kind not in (3, 5):
            raise ValueError("Unsupported Natural Earth shape type")
        _, _, _, ymax = struct.unpack_from("<4d", record, 4)
        if ymax < 44:
            continue
        parts, points = struct.unpack_from("<2i", record, 36)
        indexes = (*struct.unpack_from(f"<{parts}i", record, 44), points)
        coords = list(struct.iter_unpack("<2d", record[44 + 4 * parts:]))
        for start, end in zip(indexes, indexes[1:]):
            yield coords[start:end]


def crossing(a, b, cutoff):
    lon_a, lat_a = a
    lon_b, lat_b = b
    delta = (lon_b - lon_a + 180) % 360 - 180
    return ((lon_a + delta * (cutoff - lat_a) / (lat_b - lat_a) + 180) % 360 - 180, cutoff)


def clip(parts, polygon, cutoff=44):
    """Clip only outside the atlas view; polygons keep their source ring orientation."""
    for part in parts:
        if not part:
            continue
        current = []
        for a, b in zip([part[-1], *part[:-1]] if polygon else part[:-1], part if polygon else part[1:]):
            if a[1] >= cutoff and not current:
                current.append(a)
            if (a[1] < cutoff) != (b[1] < cutoff):
                current.append(crossing(a, b, cutoff))
                if not polygon and b[1] < cutoff:
                    yield current
                    current = []
            if b[1] >= cutoff:
                current.append(b)
        if len(current) >= (3 if polygon else 2):
            yield current


def svg_path(points, *, close=False):
    return "M" + "L".join(f"{x:.2f},{y:.2f}" for x, y in points) + ("Z" if close else "")


def projectable_land(parts):
    """Keep complete northern polygon rings; let the projected view clip them.

    Clipping latitude before projection closes clipped rings across their
    intersections with a lon/lat segment, not along the view's circular edge.
    A straight projected chord between those intersections can remove real land.
    """
    for ring in parts:
        if not ring or max(lat for _, lat in ring) < 44:
            continue
        points = [ring[0]]
        for (lon_a, lat_a), (lon_b, lat_b) in zip(ring, ring[1:]):
            dl = (lon_b - lon_a + 180) % 360 - 180
            n = max(1, math.ceil(max(abs(dl), abs(lat_b - lat_a))))
            points.extend((((lon_a + dl * i / n + 180) % 360 - 180), lat_a + (lat_b - lat_a) * i / n)
                          for i in range(1, n + 1))
        yield points


def cartography():
    paths = {}
    for key, digest in NE.items():
        stem = f"ne_50m_{key}"
        parts = shapefile_parts(SOURCE / "cartography" / f"{stem}.zip", stem, digest)
        segments = projectable_land(parts) if key == "land" else clip(parts, False)
        paths[key] = "".join(svg_path([xy(lon, lat) for lon, lat in ring], close=key == "land")
                             for ring in segments)
    polar = Proj("EPSG:3413")
    labels = [
        ("ARCTIC OCEAN", -150, 83, "water"), ("BEAUFORT SEA", -142, 74, "water"),
        ("BAFFIN BAY", -63, 70, "water"), ("FRAM STRAIT", -1, 79, "water"),
        ("BARENTS SEA", 39, 74, "water"), ("LAPTEV SEA", 121, 76, "water"),
        ("GREENLAND", -42, 73, "land"), ("CANADIAN ARCTIC", -99, 73, "land"),
        ("ALASKA", -153, 65, "land"), ("SIBERIA", 105, 64, "land"),
        ("SVALBARD", 17, 80, "land"), ("NORTH POLE", -45, 90, "pole"),
    ]
    rings = [(lat, xy(-45, lat)[1]) for lat in (50, 60, 70, 80, 85)]
    return {"projection": "EPSG:3413", "license_url": TERMS, "source": "Natural Earth, 1:50m v4.1.0",
            "land": paths["land"], "coast": paths["coastline"], "rings": rings,
            "rays": [(lon, *xy(lon, 50)) for lon in range(-180, 180, 30)],
            "labels": [(name, *xy(lon, lat), kind) for name, lon, lat, kind in labels],
            "scale_table": [(xy(-45, lat / 10)[1], polar.get_factors(-45, lat / 10).meridional_scale, lat / 10)
                            for lat in range(900, 199, -1)]}


def exported_observations(path):
    if not path.is_file():
        return []
    keys = ("buoys", "first_utc", "last_utc", "outside_window", "rejected_rows", "retained_rows", "segments", "source_rows")
    return [dict(group=group, **{k: row[k] for k in keys})
            for group, row in sorted(json.loads(path.read_text())["groups"].items())]


def selected_cases(run, case_ids):
    """Read structured study selections; leave undescribed cases unclassified."""
    raw = run.get("case_selections", run.get("selected_cases", run.get("case_studies", [])))
    if isinstance(raw, dict):
        raw = [dict({"role": role}, **value) if isinstance(value, dict) and "role" not in value
               else value if isinstance(value, dict) else {"role": role, "case_id": value}
               for role, value in raw.items()]
    result = []
    for row in raw if isinstance(raw, list) else []:
        if not isinstance(row, dict) or not isinstance(row.get("case_id"), str) or row["case_id"] not in case_ids:
            continue
        description = {k: row[k] for k in ("role", "label", "criterion", "criteria", "title", "reason", "selection_rule")
                       if isinstance(row.get(k), str)}
        errors = row.get("errors_km", {})
        result.append({"case_id": row["case_id"], **description,
                       "errors_km": {m: number(errors.get(m)) for m in MODELS} if isinstance(errors, dict) and errors else None})
    return result


def export_results(folder, *, allow_fixture=False, observation_qc=None):
    run = json.loads((folder / "run.json").read_text())
    evidence = run.get("evidence_kind", "study_results")
    if evidence not in ("study_results", "synthetic_fixture", "retrospective_hindcast", "native_study_results"):
        raise ValueError(f"Unsupported result evidence kind: {evidence}")
    if evidence == "synthetic_fixture" and not allow_fixture:
        raise ValueError("A synthetic fixture cannot be built into the release site")
    receipts = run.get("outputs_sha256", {})
    if not allow_fixture and (not all(name in receipts for name in RESULT_TABLES) or
                              any(sha(folder / name) != receipts[name] for name in RESULT_TABLES)):
        raise ValueError("Study output hashes differ from the completed run receipt")

    cases = {}
    for row in get_rows(folder / "cases.csv"):
        cid = row["case_id"]
        if not cid or cid in cases:
            raise ValueError(f"Empty or repeated case ID: {cid!r}")
        if not all(row.get(k) for k in CASE_TEXT[:-1]):
            raise ValueError("Incomplete case key or chronology")
        case = {k: row.get(k) for k in CASE_TEXT}
        case.update({k: number(row.get(k)) for k in CASE_NUM})
        case["xy"] = xy(case["lon0"], case["lat0"])
        case["asset"] = hashlib.sha256(cid.encode()).hexdigest()[:18]
        cases[cid] = case

    endpoints = defaultdict(dict)
    distributions = defaultdict(lambda: defaultdict(list))
    paired = 0
    for row in get_rows(folder / "paired.csv"):
        cid, model, h = row["case_id"], row["model"], int(row["horizon_h"])
        key = (model, h)
        if cid not in cases or key in endpoints[cid] or model not in MODELS or h not in HORIZONS:
            raise ValueError("Unmatched or duplicate paired endpoint")
        values = numeric_row(row, {"case_id", "split", "group", "buoy", "model"})
        for field in ("split", "group", "buoy"):
            if row[field] != cases[cid][field]:
                raise ValueError(f"Paired {field} does not match case")
        if values["error_km"] is None or values["error_km"] < 0:
            raise ValueError("Paired endpoint error must be finite and nonnegative")
        values["pred_xy"] = xy(values["pred_lon"], values["pred_lat"])
        values["obs_xy"] = xy(values["obs_lon"], values["obs_lat"])
        endpoints[cid][key] = values
        dist = distributions[row["split"]][f"{model}:{h}"]
        dist.append([values.get(name) for name in ("error_km", "observed_speed_ms", "predicted_speed_ms", "heading_error_deg")])
        paired += 1
    if not cases or any(set(endpoints[cid]) != {(m, h) for m in MODELS for h in HORIZONS} for cid in cases):
        raise ValueError("Paired endpoints do not cover identical case/model/horizon sets")

    positions = defaultdict(lambda: defaultdict(dict))
    for row in get_rows(folder / "trajectories.csv"):
        cid, model, h = row["case_id"], row["model"], int(row["lead_h"])
        if cid not in cases or model not in (*MODELS, "observed") or not 0 <= h <= 72 or h in positions[cid][model]:
            raise ValueError("Invalid or duplicate trajectory sample")
        values = [number(row[k]) for k in TRACK]
        positions[cid][model][h] = [*values, *xy(values[1], values[0])]
    held_out = {cid for cid, row in cases.items() if row["split"] in ("temporal_test", "external_test")}
    if not held_out or not held_out <= positions.keys():
        raise ValueError("Missing held-out trajectory cases")
    if any(set(models) != {*MODELS, "observed"} or any(set(rows) != set(range(73)) for rows in models.values())
           for models in positions.values()):
        raise ValueError("Incomplete hourly trajectory arrays")
    ordered = sorted((cases[cid] for cid in positions), key=lambda c: (c["group"], c["buoy"], c["t0_s"]))
    tracks = {}
    for case in ordered:
        cid = case["case_id"]
        tracks[case["asset"]] = {m: [positions[cid][m][h] for h in range(73)] for m in (*MODELS, "observed")}
        tracks[case["asset"]]["paired"] = {f"{m}:{h}": endpoints[cid][m,h] for m in MODELS for h in HORIZONS}
    summary = {}
    for name in ("metrics", "bootstrap", "regimes"):
        path = folder / f"{name}.csv"
        summary[name] = [numeric_row(row, {"split", "group", "model", "regime_axis", "regime", "status", "interval_kind"})
                         for row in get_rows(path)] if path.is_file() else []
    obs = exported_observations(observation_qc) if observation_qc else []
    campaign_cases = [{"group": group, "buoys": len({row["buoy"] for row in cases.values() if row["group"] == group}),
                       "cases": sum(row["group"] == group for row in cases.values()),
                       "sic_supported": sum(row["group"] == group and row["sic_status"] == "supported" for row in cases.values()),
                       "first": min(row["nominal_day"] for row in cases.values() if row["group"] == group),
                       "last": max(row["nominal_day"] for row in cases.values() if row["group"] == group)}
                      for group in sorted({row["group"] for row in cases.values()})]
    package = {"schema": 1, "evidence": evidence, "cases": ordered, "models": MODELS, "horizons": HORIZONS,
               "track_columns": TRACK_COLUMNS, "selections": selected_cases(run, positions),
               "counts": {"initialisations": len(cases), "paired": paired, "explorable": len(ordered),
                          "buoys": len({(row["group"], row["buoy"]) for row in cases.values()}),
                          "gps_fixes": sum(row["retained_rows"] for row in obs) if obs else None},
               "observations": obs, "campaigns": campaign_cases, **summary}
    external = run.get("splits", {}).get("external_test", {})
    package["campaign_screen"] = {"icebird": {"probable_open": external.get("rejections", {}).get("probable_open")}}
    package["settings"] = {"persistence_h": run.get("persistence_window_h"), "independent_campaigns": run.get("independent_campaign_count"),
                           "wind_factor": run.get("calibrated_wind_factor"), "turn_deg": run.get("calibrated_turn_deg"),
                           "dynamic_step_s": run.get("settings", {}).get("dynamic_step_s"), "outputs_sha256": receipts}
    audit = folder / "satellite_icebird_manifest.json"
    audit_metrics = folder / "satellite_icebird_metrics.csv"
    if audit.is_file() and audit_metrics.is_file():
        info = json.loads(audit.read_text())
        package["satellite_audit"] = {"counts": info["status_counts"],
            "rmse": [{"status": r["satellite_status"], "model": r["model"], "km": number(r["rmse_km"])}
                     for r in get_rows(audit_metrics) if r["horizon_h"] == "72" and r["model"] in ("wind_calibrated", "persistence")]}
    # Hold-out distribution payload is independent from case tracks and lazy-loaded.
    package["distribution_splits"] = sorted(distributions)
    package["distributions"] = distributions
    return package, tracks


def attach_ensembles(directory, package, tracks, results):
    path = directory / "ensembles.csv"
    if not path.is_file():
        return
    summary = directory / "summary.json"
    info = json.loads(summary.read_text()) if summary.is_file() else {}
    if info and (info.get("evidence") != "collocated_holdout_hindcast" or
                 any(info["inputs"][k]["sha256"] != sha(results / f"{k}.csv") for k in ("cases", "paired"))):
        raise ValueError("Uncertainty inputs do not match the primary completed study")
    by_id = {row["case_id"]: row for row in package["cases"]}
    members = defaultdict(lambda: defaultdict(dict))
    for row in get_rows(path):
        cid, member, lead = row["case_id"], row["member"], number(row["lead_h"])
        if cid not in by_id:
            continue
        if lead is None or lead < 0 or lead > 72 or lead in members[cid][member]:
            raise ValueError("Invalid or duplicate ensemble sample")
        lat, lon = number(row["lat"]), number(row["lon"])
        if lat is not None and lon is not None:
            members[cid][member][lead] = [lead, *xy(lon, lat)]
    optional = directory / "website.json"
    override = json.loads(optional.read_text()) if optional.is_file() else {}
    allowed = {"description", "coverage", "growth", "sensitivity"}
    if info:
        records = info["coverage"]
        growth = [r for r in records if r["radial_percentile"] == 90 and r["split"] in ("temporal_test", "external_test")]
        sensitivity = [r for r in info["sensitivity"] if r["split"] in ("temporal_test", "external_test") and r["lead_h"] == 72]
        strongest = [r for split in ("temporal_test", "external_test") for r in
                     sorted((r for r in sensitivity if r["split"] == split), key=lambda r: r["median_shift_km"], reverse=True)[:3]]
        package["uncertainty"] = {
            "description": f"The uncalibrated dynamic ensemble uses {info['members']} scenarios per initialisation. Coverage below uses only the systematically selected holdout subset; it is not a reliability estimate for all cases.",
            "coverage": {"columns": ["Sample", "Lead", "Observed in p90 radius", "Median radius (km)"],
                         "rows": [[r["group"], f"{r['lead_h']} h", f"{r['n_hits']}/{r['n_cases']}", f"{r['median_radius_km']:.2f}"]
                                  for r in growth if r["lead_h"] == 72]},
            "growth": {"columns": ["Sample", "Lead", "Median p90 radius (km)"],
                       "rows": [[r["group"], f"{r['lead_h']} h", f"{r['median_radius_km']:.2f}"]
                                for r in growth if r["lead_h"] in (6, 24, 72)]},
            "sensitivity": {"columns": ["Sample", "Scenario (72 h)", "Median shift (km)"],
                            "rows": [[r["group"], r["scenario"], f"{r['median_shift_km']:.2f}"] for r in strongest]},
        }
    if override:
        package.setdefault("uncertainty", {}).update({k: v for k, v in override.items() if k in allowed})
    for cid, entries in members.items():
        valid = {m: [points[h] for h in sorted(points)] for m, points in sorted(entries.items()) if len(points) > 1}
        if valid:
            case = by_id[cid]
            case["ensemble_members"] = len(valid)
            tracks[case["asset"]]["ensemble"] = valid
    coverage_cases = directory / "coverage_cases.csv"
    if coverage_cases.is_file():
        for row in get_rows(coverage_cases):
            if row["case_id"] not in by_id:
                continue
            case = by_id[row["case_id"]]
            if "ensemble_members" not in case:
                continue
            lon, lat, radius = (number(row[k]) for k in ("center_lon", "center_lat", "radius_p90_km"))
            if any(value is None for value in (lon, lat, radius)):
                continue
            boundary = [xy(*GEOD.fwd(lon, lat, azimuth, radius * 1000)[:2]) for azimuth in range(0, 360, 6)]
            tracks[case["asset"]].setdefault("envelopes", []).append({"lead_h": int(row["lead_h"]), "points": boundary, "radius_km": radius})


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def archive_results(path, folder, package, uncertainty):
    manifest = {"title": "FloeCast derived research results", "evidence": package["evidence"],
                "reference": "https://github.com/nishchayoxford/floecast", "forcing_note": "Retrospective, not operational.",
                "attribution": (SOURCE / "ATTRIBUTION.txt").read_text(), "files": {}}
    inputs = {name: folder / name for name in RESULT_TABLES if (folder / name).is_file()}
    if any(case.get("ensemble_members") for case in package["cases"]):
        inputs.update({f"uncertainty/{name}": uncertainty / name for name in
                       ("ensembles.csv", "coverage.csv", "coverage_cases.csv", "sensitivity.csv", "sensitivity_cases.csv", "sample.csv")
                       if (uncertainty / name).is_file()})
    if package.get("satellite_audit"):
        inputs.update({name: folder / name for name in ("satellite_icebird_windows.csv", "satellite_icebird_metrics.csv", "satellite_icebird_manifest.json")
                       if (folder / name).is_file()})
    manifest["files"] = {name: sha(source) for name, source in inputs.items()}
    with ZipFile(path, "w", ZIP_DEFLATED, compresslevel=9) as archive:
        for name, data in sorted({**{name: src.read_bytes() for name, src in inputs.items()},
                                  "manifest.json": json.dumps(manifest, indent=2).encode()}.items()):
            archive.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=9)


def plate(atlas, *, social=False):
    radius = atlas["rings"][0][1]
    rings = "".join(f'<circle r="{r:.2f}"/>' for _, r in atlas["rings"])
    rays = "".join(f'<path d="M0,0L{x:.2f},{y:.2f}"/>' for _, x, y in atlas["rays"])
    clip_id = 'edge'
    map_group = (f'<defs><clipPath id="{clip_id}"><circle r="{radius:.2f}"/></clipPath></defs>'
                 f'<g clip-path="url(#{clip_id})"><circle r="{radius:.2f}" fill="#0b2133"/>'
                 f'<path fill="#263d4b" fill-rule="evenodd" d="{atlas["land"]}"/>'
                 f'<g fill="none" stroke="#365565" stroke-width="12">{rings}{rays}</g>'
                 f'<path fill="none" stroke="#638b98" stroke-width="9" d="{atlas["coast"]}"/>'
                 f'</g><circle r="{radius:.2f}" fill="none" stroke="#567582" stroke-width="18"/>')
    if not social:
        return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-5400 -5400 10800 10800">{map_group}</svg>'
    return ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 630" width="1200" height="630">'
            '<rect width="1200" height="630" fill="#081522"/><path d="M60 50H1140M60 580H1140" stroke="#324d5d"/>'
            f'<g transform="translate(923 318) scale(.047)">{map_group}</g>'
            '<text x="66" y="120" fill="#8de5e7" font-family="monospace" font-size="20" letter-spacing="4">ARCTIC DRIFT ATLAS</text>'
            '<text x="60" y="277" fill="#eff7f9" font-family="Georgia,serif" font-size="108">FloeCast</text>'
            '<text x="65" y="349" fill="#c0d3de" font-family="sans-serif" font-size="29">Predicting the motion of Arctic sea ice</text>'
            '<text x="66" y="503" fill="#8da5b4" font-family="monospace" font-size="17">NISHCHAY TIWARI  /  INDEPENDENT RESEARCH</text></svg>')


def verify_report(report, results, observation_qc, uncertainty):
    """Require the report PDF and study evidence to match its build receipt."""
    receipt_path = report.with_suffix('.manifest.json')
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    if receipt.get('evidence_kind') != 'study' or receipt.get('pdf_sha256') != sha(report):
        raise ValueError('Technical report PDF checksum or evidence kind mismatch')
    inputs = receipt['inputs_sha256']
    required = {f'results/{name}' for name in (*RESULT_TABLES, 'run.json')}
    if not required.issubset(inputs):
        raise ValueError('Technical report receipt is missing primary study inputs')
    for name, digest in inputs.items():
        p = PurePosixPath(name)
        if p.is_absolute() or '..' in p.parts or str(p) != name:
            raise ValueError('Invalid technical report receipt path')
        if p.parts[:2] == ('results', 'uncertainty'):
            origin = (uncertainty or results/'uncertainty').joinpath(*p.parts[2:])
        elif p.parts[0] == 'results':
            origin = results.joinpath(*p.parts[1:])
        elif name == 'data/processed/observations_qc.json' and observation_qc is not None:
            origin = observation_qc
        else:
            origin = ROOT.joinpath(*p.parts)
        if not origin.is_file() or sha(origin) != digest:
            raise ValueError(f'Technical report evidence checksum mismatch: {name}')
    return receipt_path


def build(output, results, *, report=None, pending=False, observation_qc=None, uncertainty=None):
    if output.exists():
        raise ValueError("Output must not exist; choose a fresh directory before staging")
    if pending:
        package, tracks = None, {}
        report = None
    else:
        package, tracks = export_results(results, observation_qc=observation_qc)
        uncertainty = uncertainty or results / "uncertainty"
        attach_ensembles(uncertainty, package, tracks, results)
    if report is not None:
        with report.open("rb") as stream:
            if stream.read(5) != b"%PDF-":
                raise ValueError("Technical report does not have a PDF header")
        report_receipt = verify_report(report, results, observation_qc, uncertainty)
    atlas = cartography()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".floecast-") as staging:
        product = Path(staging) / "site"
        product.mkdir()
        for name in ("index.html", "style.css", "cartography.css", "explorer.js", "favicon.svg", "ATTRIBUTION.txt"):
            shutil.copyfile(SOURCE / name, product / name)
        shutil.copyfile(ROOT / "LICENSE", product / "LICENSE")
        (product / ".nojekyll").touch()
        (product / "assets").mkdir()
        for name, data in (("polar-plate.svg", plate(atlas)), ("social-card.svg", plate(atlas, social=True))):
            (product / "assets" / name).write_text(data, encoding="utf-8")
        # GitHub Pages social crawlers commonly require raster Open Graph imagery.
        raster = SOURCE / "social-card.png"
        if raster.is_file():
            shutil.copyfile(raster, product / "assets/social-card.png")
        elif not pending:
            raise ValueError("The Open Graph PNG is missing")
        write_json(product / "assets/atlas.json", atlas)
        write_json(product / "data/status.json", {"state": "pending" if pending else "ready", "report": report is not None})
        if not pending:
            for name in ("drift-preview.mp4", "drift-preview.png"):
                shutil.copyfile(ROOT / "docs/assets" / name, product / "assets" / name)
        if report is not None:
            (product / "reports").mkdir()
            shutil.copyfile(report, product / "reports/technical_report.pdf")
            shutil.copyfile(report_receipt, product / "reports/technical_report.manifest.json")
        if package is not None:
            for split, dist in package.pop("distributions").items():
                if not split.replace("_", "").isalnum():
                    raise ValueError("Invalid distribution split")
                write_json(product / "data/distributions" / f"{split}.json", dist)
            write_json(product / "data/research.json", package)
            for asset, track in tracks.items():
                write_json(product / "data/tracks" / f"{asset}.json", track)
            archive_results(product / "data/floecast-results.zip", results, package, uncertainty)
        product.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "build/site/floecast")
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--report", type=Path, default=ROOT / "reports/technical_report.pdf")
    parser.add_argument("--observations-qc", type=Path, default=ROOT / "data/processed/observations_qc.json")
    parser.add_argument("--uncertainty", type=Path, help="Defaults to RESULTS/uncertainty")
    parser.add_argument("--pending", action="store_true", help="Build local basemap-only QA mode; never publish this mode")
    parser.add_argument("--require-report", action="store_true", help="Reject missing PDF instead of omitting its link")
    args = parser.parse_args()
    if args.pending and args.require_report:
        parser.error('--pending and --require-report cannot be combined')
    if args.require_report and not args.report.is_file():
        parser.error("technical report PDF is not available")
    try:
        build(args.output, args.results, report=args.report if args.report.is_file() else None, pending=args.pending,
              observation_qc=args.observations_qc, uncertainty=args.uncertainty)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(args.output)


if __name__ == "__main__":
    main()
