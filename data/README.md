# FloeCast observations

## Reproduce

From the project root, in an activated project environment:

```sh
PYTHONPATH=src python -m floecast.observations --download
PYTHONPATH=src python -m pytest tests/test_observations.py -q
```

`--download` fetches missing, checksum-pinned public files into `data/raw/` (~8.1 MB for the selected observations and their two ADC metadata files). An existing file is verified, never overwritten by acquisition. Without `--download`, the run uses local files only. Paths are configurable with `--manifest`, `--raw-dir` and `--output-dir`. The default manifest, [`observations_manifest.json`](observations_manifest.json), fixes source URLs, licence, access date, IDs, deployment/source times, nominal cadence, byte sizes and SHA-256. Original and derived data are generated locally; the software licence does not replace the individual data licences.

The outputs in `data/processed/` are:

- `observations.csv`: `group,buoy,time,lat,lon,temp_c,pressure_hpa,segment`. `time` is reported GPS position time in UTC, `lat` is degrees north, `lon` is degrees east in `[-180, 180)`. A `segment` identifies a continuous run of accepted fixes within one buoy deployment.
- `observations_qc.json`: original and retained time extents and counts, outside-window exclusions, reject/break reasons, native cadence and observed interval summaries, an explicit ice-screen status, and output hashes.
- `observations_qc_events.csv`: one row per QC rejection or continuity break within a campaign window, with physical source line, previous fix time and step size/speed when defined. Outside-window exclusions are counted in the JSON; they are not QC errors.

## Sources and cohort

**MOSAiC** — Bliss et al. (2022), *Sea ice drift tracks from the Distributed Network of autonomous buoys deployed during the Multidisciplinary drifting Observatory for the Study of Arctic Climate (MOSAiC) expedition 2019–2021*, Arctic Data Center, DOI `10.18739/A21N7XP19`, CC BY 4.0.[1] The study uses the project-QC deployment CSVs, not the pre-deployment/raw collections and not the hourly site summaries. The source authors describe UTC timestamps, basic QC, and cropping at documented deployment and recovery/instrument failure; they did not remove every GPS outlier or constrain tracks to remain in sea ice.[2]

The fixed panel is one leg-1 deployment at each of nine distinct remote DN ice stations (L1–L3 and M1–M6), with nominal sampling at most hourly and native reports in all three splits. Deployment evidence comes from the campaign's documented placement of these remote stations on ice and the individual deployment records in `DN_buoy_list_v2.csv`, not from concentration.[1][2] Candidate records were checked for coverage and continuity; the manifest freezes the actual IDs. CO and ship observations, the CO-adjacent LM station, later redeployments and co-located duplicate instruments are not in the panel. M7 had no qualifying long track; the one long M8 track nominally reports every two hours.[1] Distinct sites are not independent Arctic realizations. The unused MOSAiC PANGAEA site archive merges some instruments, resamples to an hourly grid and fills gaps by linear interpolation; those positions are not used here.[9][10]

The three suggested IABP IMEIs are documented as TUT GPS instruments from MOSAiC, and were matched to the ADC station/sensor triplets through the IMEI field in the buoy list.[1][3] **Use the EML physical object name, not the display `entityName`:** for these three records, the labels disagree. The correctly matched files were verified against the physical name, pinned bytes and the catalogued first/last UTC fixes. Despite a nominal 60-minute metadata interval, gaps longer than 90 minutes dominated in the analysis window, so these tracks were excluded rather than regularized.

| IABP IMEI | ADC station / deployment | Native intervals >90 min / total |
|---|---|---:|
| `300234065090840` | P026 / 2019P137 | 1,519 / 2,313 |
| `300234065091110` | P034 / 2019P146 | 1,911 / 2,570 |
| `300234065094850` | P035 / 2019P148 | 1,833 / 2,976 |

**IceBird Winter 2019** — three MetOcean Compact Air-Launched Ice Beacons (CALIB), deployed onto Arctic sea ice via aircraft gravity launcher in the same campaign. They provide an external campaign comparison, not three independent campaigns.[4][5][6]
The AWI buoy inventory maps C29, C30 and C31 to distinct IMEIs.[8]
The manifest uses the per-beacon PANGAEA event times.[4][5][6]
C29's deployment longitude differs from its first GPS longitude; no synthetic deployment fix or longitude offset correction was applied.[4][7]
The deployment and the first partial UTC day are outside the external test window.

- Hendricks, Stefan; Nicolaus, Marcel (2021): *Sea ice drift and surface temperature from autonomous measurements from buoy 2019C29, deployed during IceBird 2019* [dataset]. Alfred Wegener Institute, Helmholtz Centre for Polar and Marine Research, Bremerhaven, PANGAEA, DOI `10.1594/PANGAEA.936083`.[4]
- Hendricks, Stefan; Ricker, Robert (2019): *Sea ice drift and surface temperature from autonomous measurements from buoy 2019C30, deployed during IceBird 2019 Winter* [dataset]. Alfred Wegener Institute, Helmholtz Centre for Polar and Marine Research, Bremerhaven, PANGAEA, DOI `10.1594/PANGAEA.905709`.[5]
- Hendricks, Stefan; Ricker, Robert (2019): *Sea ice drift and surface temperature from autonomous measurements from buoy 2019C31, deployed during IceBird 2019 Winter* [dataset]. Alfred Wegener Institute, Helmholtz Centre for Polar and Marine Research, Bremerhaven, PANGAEA, DOI `10.1594/PANGAEA.905710`.[6]

All three IceBird files are CC BY 4.0. The C29 temperature is an equipment-body measurement; C30 and C31 are catalogued as surface-water temperatures.[4][5][6]
None enters `temp_c` as atmospheric temperature. The selected ADC files provide GPS only. `temp_c` and `pressure_hpa` are blank throughout the export.
The IceBird files use nominal hourly reports; C29 supplies position quality flags (bit values 1/2/4); C30 and C31 are upstream-processed and provide no row-level position flag in these exports.[4][5][6]

## Quality control and timing

- Keep source seconds/minutes and source order, with no rounding, interpolation, time filling, smoothing, or cadence conversion. Map exactly `+180°` to `-180°`; require latitude in `[50, 90]° N` and source longitude in `[-180, 180]°`. Missing/invalid timestamps and coordinates, non-monotonic fixes, duplicate timestamps (all occurrences), malformed records and supplied nonzero or invalid position flags are rejected. Any rejected row ends the current continuity segment. MOSAiC selection and GPS windowing do not use hindcast performance.
- Split when the time step is **strictly greater than 1.5× nominal cadence** (15/45/90 minutes for 10/30/60-minute records). The policy tolerates timestamp jitter but does not bridge a scheduled missing report. GPS displacements are checked with spherical great-circle distance (`R = 6,371,008.8 m`) and actual elapsed time: `>2 m/s` on a cadence-supported edge is a plausibility flag, not a physical definition of ice drift. Reject a single isolated spike if both edges exceed the threshold and its two neighbours are mutually plausible; otherwise break the segment without assuming which fix was wrong. Neither method recovers missing data.
- The MOSAiC descriptor reports nominal GPS positioning accuracy of order 3 m for capable equipment in the Arctic, not a calibrated uncertainty for each fix, and warns that occasional position outliers remain.[2] No per-fix accuracy is available in the selected exports. IceBird geometry precision in the TAB files is not a receiver-accuracy specification. Non-integer-hour reports, near-stationary fixes, time-matching offsets, missed transmissions and potential melt-out all affect interpretation; position QC cannot identify persistent attachment, open-water drift or land contamination on its own.

### Verified output

| Group | Buoys | Source rows | Outside window | QC rejected | Retained | Segments | Actual first → last UTC |
|---|---:|---:|---:|---:|---:|---:|---|
| MOSAiC | 9 | 181,109 | 48,950 | 0 | 132,159 | 512 | 2019-11-01 00:00:00 → 2020-05-31 23:58:08 |
| IceBird | 3 | 7,287 | 1,155 | 0 | 6,132 | 8 | 2019-04-06 00:00:00 → 2019-06-30 23:00:00 |

There were **503 MOSAiC and 5 IceBird gap breaks** and no other within-window QC events. The longest gap was 32,399 s for M2 (IceBird: 7,200 s). Missed reports in M4's 10-minute sampling caused many breaks; a near-complete daily inventory is not evidence of continuous 72 h support. IceBird C30 ends on 2019-06-28 at 16:00 UTC.

| UTC split `[start, end)` | Retained GPS fixes | Buoys with fixes |
|---|---:|---:|
| MOSAiC calibration `[2019-11-01, 2020-02-01)` | 57,319 | 9 |
| MOSAiC validation `[2020-02-01, 2020-04-01)` | 37,385 | 9 |
| MOSAiC final temporal test `[2020-04-01, 2020-06-01)` | 37,455 | 9 |
| IceBird external test `[2019-04-06, 2019-07-01)` | 6,132 | 3 |

These are GPS fixes, **not** eligible hindcast cases or independent samples.

### Analysis handoff

Consume real UTC timestamps, enforce buoy-local segment and split containment for history, initialization and targets, and report any timing match/offset or within-segment endpoint interpolation used by the analysis. Some near-hour fixes occur *after* midnight (e.g. MOSAiC thermistor fixes at 00:00:14 and snow-buoy fixes at 00:01–00:03); never substitute their future GPS positions for an as-of initialization. Estimate initial velocity only from fixes strictly before initialization.

No sea-ice concentration (SIC) test is performed by this ingestion. A suitable independent, support-aware retrospective SIC screen is needed for cases claiming occupied ice. Mask land, unsupported spatial/temporal samples and pole holes as missing; report missing SIC separately from low-SIC probable open water, document the threshold and resolution, and keep an unscreened-label distinction if no reliable SIC product is available. SIC is not proof that a beacon remained attached to a particular floe; neither a gap nor a high-speed flag is itself proof of open water.

## Sources

[1] https://arcticdata.io/catalog/view/doi:10.18739/A21N7XP19 — Bliss et al. MOSAiC Distributed Network, Arctic Data Center
[2] https://www.nature.com/articles/s41597-023-02311-y — Bliss et al. (2023), MOSAiC GPS data descriptor
[3] https://iabp.apl.uw.edu/TABLES/ArcticTable_2019.txt — IABP Arctic 2019 inventory
[4] https://doi.pangaea.de/10.1594/PANGAEA.936083 — Hendricks and Nicolaus (2021), IceBird 2019C29
[5] https://doi.pangaea.de/10.1594/PANGAEA.905709 — Hendricks and Ricker (2019), IceBird 2019C30
[6] https://doi.pangaea.de/10.1594/PANGAEA.905710 — Hendricks and Ricker (2019), IceBird 2019C31
[7] https://download.pangaea.de/reference/109948/attachments/2019C29_deployment.pdf — AWI 2019C29 deployment sheet
[8] https://data.seaiceportal.de/data/buoys/processed/Arctic/arctic_buoy_list.csv — AWI sea ice portal Arctic buoy crosswalk
[9] https://epic.awi.de/id/eprint/54911/1/Nicolaus_ReportDNsites.pdf — Nicolaus et al. main sites technical report
[10] https://doi.org/10.1594/PANGAEA.937204 — Nicolaus et al. hourly site trajectories on PANGAEA
