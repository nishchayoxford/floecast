# IceBird satellite-support audit

The primary experiment is unchanged. Along the IceBird trajectories, ERA5's 1.5° sea-ice fraction was missing at one or more hourly verification positions in 204 of 225 cases. These masks are not evidence of open water or a loss of the tether. To determine whether those gaps also occur in a satellite-derived product, the study compared the observed path positions with the EUMETSAT OSI SAF passive-microwave climate data record (OSI-450-a1, daily, 25 km, Northern Hemisphere EPSG:6931 grid).[1][2]

Each hourly, within-segment geodesic verification position selects the EASE2 cell containing the position on the corresponding UTC day; the cell's daily fraction is used without temporal or spatial interpolation. Require a finite 0–100% concentration and valid status bits. Land, lakes, spill-over correction, high 2 m temperature, spatial or temporal interpolation, and maximum climatology masks (bits 1, 2, 8, 16, 32, 64, 128) are excluded. Open-water filter values (bit 4) are retained to permit a documented zero. A window is `probable_open` if any valid value is below 15%, `supported_ice` if all hourly positions are supported and at least 15%, and `missing` otherwise. The 15% criterion is a practical footprint screen, not a statement about floe integrity. The daily source files include concentration uncertainty, which was not propagated in the trajectory analysis. Retrieval uses atmospheric corrections from ERA5, so this is a distinct satellite-derived product, not wholly independent of ERA5 inputs.[2]

Of 225 IceBird windows, 189 had support at every hourly position, 36 had incomplete support, and none contained a supported fraction below 15%. This is an exploratory subset analysis of the *same* model predictions, not a new fit or an independent experiment. All 21 windows that had complete ERA5 SIC are among the 189 with complete OSI SAF support.

| IceBird subset | Windows | Persistence 72 h RMSE | Calibrated wind 72 h RMSE | Dynamic 72 h RMSE |
|---|---:|---:|---:|---:|
| Complete OSI SAF support, all ≥15% | 189 | 47.14 km | 33.68 km | 33.45 km |
| Incomplete OSI SAF support | 36 | 80.62 km | 99.28 km | 101.47 km |

The stronger result on the fully supported subset does **not** establish a causal ice-concentration effect: coastal retrieval limitations, different drift regimes, sampling dependence and the omissions in the dynamical models can all contribute. A gridded daily concentration also cannot confirm that individual beacons remained ice attached. The primary, pre-specified full-campaign results and their block intervals take precedence.

```sh
uv sync --locked --extra satellite
uv run --no-sync python -m floecast.satellite
uv run --no-sync python -m floecast.satellite --offline
```

Run after the primary hindcast. The first command to analyse the study fetches the daily source files serially when absent, as requested by the archive provider. The source inventory and hashes are in `results/satellite_icebird_manifest.json`; the matched window classifications and per-model metrics are published as separate supplemental CSVs. Original data remain in `data/raw/` and retain the provider licence. Credit: EUMETSAT OSI SAF, *Global sea ice concentration climate data record 1978–2020 (v3.1, 2025)*, OSI-450-a1, DOI 10.15770/EUM_SAF_OSI_0023, CC BY 4.0; this project performs a spatial and temporal subset and applies additional quality screening.

## Sources

[1] https://osi-saf.eumetsat.int/products/osi-450-a1 — OSI SAF product description and data licence
[2] https://osisaf-hl.met.no/sites/osisaf-hl/files/user_manuals/osisaf_pum_sea-ice-conc-climate-data-record_3.4.pdf — OSI SAF product user manual, §§5.1–5.2
