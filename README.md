# FloeCast

![FloeCast, with observed and simulated Arctic drift trajectories for a held-out MOSAiC case](docs/assets/floecast-banner.png)

**Physics-based Arctic sea ice drift modelling and forecast validation** · Nishchay Tiwari · Independent research

[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-347fac)](pyproject.toml) [![Tests](https://github.com/nishchayoxford/floecast/actions/workflows/tests.yml/badge.svg)](https://github.com/nishchayoxford/floecast/actions/workflows/tests.yml) [![Methods](https://img.shields.io/badge/docs-methods-0b766d)](docs/methods.md) [![MIT code](https://img.shields.io/badge/code-MIT-345b7e)](LICENSE) [![GitHub Pages status](https://img.shields.io/website?url=https%3A%2F%2Fnishchayoxford.github.io%2Ffloecast%2F&label=GitHub%20Pages)](https://nishchayoxford.github.io/floecast/)

[Arctic Drift Explorer](https://nishchayoxford.github.io/floecast/) · [Technical report](reports/technical_report.pdf) · [Methods](docs/methods.md) · [Observation provenance](data/README.md) · [Atmospheric forcing](scripts/ERA5.md) · [Metrics](results/metrics.csv) · [Uncertainty](docs/uncertainty.md)

How far can wind-driven models track drifting Arctic ice over 6–72 hours, and when do they stop improving on persistence? FloeCast tests that question on documented ice-deployed GPS tracks from MOSAiC and IceBird Winter 2019. It compares stationary and persistence baselines, two empirical wind-response models, and an inertial model with relative quadratic drag and Coriolis acceleration. The experiments use **future-valid ERA5 winds** and are retrospective hindcasts, not operational forecasts. Do not use them for navigation or safety decisions.

## Results

The primary experiment used 138,291 quality-controlled native fixes from 12 buoy deployments in two campaigns. It yielded 1,582 eligible initialisations, including 592 in the two test sets. Each model is scored at 6, 12, 24, 48 and 72 h on the same eligible cases. Initialisations share weather and time windows; individual buoy and model comparisons are not independent replications.

| Held-out cohort | Lead | Windows | Stationary | Persistence | Fixed wind | Calibrated wind | Dynamic |
|---|---:|---:|---:|---:|---:|---:|---:|
| MOSAiC temporal holdout | 24 h | 367 | 10.65 | 7.40 | 4.10 | **3.75** | 4.11 |
| MOSAiC temporal holdout | 48 h | 367 | 18.84 | 18.81 | 7.39 | **6.71** | 7.14 |
| MOSAiC temporal holdout | 72 h | 367 | 25.19 | 30.58 | 10.45 | **9.45** | 9.61 |
| IceBird external holdout | 24 h | 225 | 20.47 | **17.23** | 18.73 | 18.77 | 18.84 |
| IceBird external holdout | 48 h | 225 | 38.22 | 35.69 | **34.53** | 34.63 | 34.96 |
| IceBird external holdout | 72 h | 225 | 55.46 | 53.92 | **50.15** | 50.30 | 50.87 |

*WGS84 endpoint RMSE, km. Bold indicates the smallest point estimate in each row, not significant superiority.*

- **Strong skill in the MOSAiC holdout did not transfer clearly.** At 72 h, calibrated-wind skill versus persistence was +69% in MOSAiC (paired 7-day block interval +56% to +78%) and +7% in IceBird (−23% to +27%). At 24 h in IceBird, persistence had the lowest RMSE. The dynamic model did not produce a consistent improvement on the simpler wind response.
- **Missing sea-ice support matters for interpretation.** The coarse ERA5 fraction was incomplete for 204 of 225 IceBird windows. A separate, post-hoc [OSI SAF satellite audit](docs/satellite.md) found full daily-grid support at ≥15% for 189 windows, with calibrated/persistence 72 h RMSE of 33.68/47.14 km. The 36 incompletely supported windows had 99.28/80.62 km. This does not establish an ice-concentration mechanism or continuous attachment of the instruments.
- **The uncertainty scenarios exposed a structural sensitivity.** The 128-member dynamic ensemble's 72 h P90 radius enclosed 8 of 8 systematic MOSAiC observations and 6 of 8 IceBird observations; these are hit counts, not calibrated probabilities. The +0.08 m/s eastward current scenario shifted the median endpoint by 19.54 km, versus 0.55 km for thinning wind from 6 to 12 h. These shifts measure the chosen perturbations, not the cause of errors.
- **What is not modelled:** observed under-ice currents, sea surface slope, floe interactions, ice rheology, grounded ridges and changing thickness. The results do not establish pan-Arctic performance. The full tables expose directional, component, displacement, error quantile and bootstrap diagnostics alongside endpoint RMSE.

<details>
<summary>Play one held-out trajectory (animated)</summary>

![Time progression of genuine MOSAiC GPS and hindcast trajectories from issue to 72 hours](docs/assets/drift-preview.gif)

The trajectories share the same origin. Positions are shown as WGS84 geodesic displacements resolved in local east and north, not as uncorrected projected distances. Frames advance in three-hour steps.
</details>

## Model hierarchy

| Model | Governing rule | Inputs |
|---|---|---|
| Stationary | No displacement | Initial GPS position |
| Persistence | Great-circle advection with constant transported speed | Initial position and prior GPS velocity; 6 h window chosen on validation |
| Fixed wind | $\mathbf u_i=\alpha R(-\theta)\mathbf U_{10}$ | Atmospheric wind, $\alpha=0.02$, 25° clockwise from downwind |
| Calibrated wind | Same law, complex coefficient fitted through the origin | MOSAiC calibration only: 1.895%, 22.41° clockwise |
| Dynamic | $\rho_i h\dot{\mathbf u}_i=\boldsymbol\tau_a+\boldsymbol\tau_o-\rho_i h f\hat{\mathbf r}\times\mathbf u_i$ | Relative air and water drag, inertia at fixed thickness, latitude-dependent Coriolis; still-water scenario |

$\boldsymbol\tau_j=\rho_j C_j|\mathbf U_j-\mathbf u_i|(\mathbf U_j-\mathbf u_i)$ for air and water. Prescribing zero current does not remove water drag and does not represent an observation. Model definitions and units are in [the experimental design](docs/methods.md); the free-drift formulation follows [Brunette et al. (2022)](https://doi.org/10.5194/tc-16-533-2022), which discusses differences between near-surface and geostrophic wind formulations originally compared by [Thorndike and Colony (1982)](https://doi.org/10.1029/JC087iC08p05845).

## Reproduce

Python 3.11 or newer, [uv](https://docs.astral.sh/uv/), and GNU Make. The demo requires no dataset transfer or account and uses a licensed observation and forcing subset. The full study requires anonymous network access for the GPS, ERA5 and OSI SAF inputs. Allow at least 1 GB of disk for the raw caches and intermediates, plus the Python environment. Use `uv sync --locked --extra test --extra figures --extra satellite` for an exact dependency resolution.

```sh
make demo           # one real held-out case, all models and five horizons
make test           # numerical, data, and matched-case regression tests
make model-replay   # acquire data, reproduce full hindcasts and satellite support audit
make reproduce      # also run ensembles, build the PDF and package the website
```

The complete target requires TeX Live (`latexmk`, `pdflatex`, `bibtex`) and Poppler (`pdfinfo`). On a repeat site build, set `SITE_OUT=build/site/new-floecast` to choose a fresh destination. Individual targets: `make uncertainty`, `make report`, and `make website`. The [website guide](website/README.md) describes local serving and Chromium acceptance.

For a stage-by-stage replay, see [observations](data/README.md), [ERA5 acquisition](scripts/ERA5.md), [case design and scoring](docs/methods.md) and [satellite coverage](docs/satellite.md). The large paired and trajectory tables are generated locally; compact metrics and SHA-256 receipts are versioned. [CITATION.cff](CITATION.cff) records the software citation; original data retain their own licences and citations.

- `configs/` — documented split dates and experiment settings.
- `src/floecast/` — observations, forcing, dynamics, verification, uncertainty, and the offline demo.
- `data/` — provenance manifest and a small licensed replay case.
- `results/` — compact summary and supporting diagnostic products.
- `reports/` and `website/` — editable report and static polar explorer.

## Data credit and disclosure

MOSAiC observations: Bliss et al. (2022), Arctic Data Center, [10.18739/A21N7XP19](https://doi.org/10.18739/A21N7XP19). IceBird observations: Hendricks and Nicolaus and Hendricks and Ricker, PANGAEA, [per-buoy citations](data/README.md), CC BY 4.0. Attribution for the subset use and modifications is provided with the data and report. Satellite data: EUMETSAT OSI SAF [10.15770/EUM_SAF_OSI_0023](https://doi.org/10.15770/EUM_SAF_OSI_0023), CC BY 4.0. Atmospheric data: [Hersbach et al. (2020)](https://doi.org/10.1002/qj.3803), ERA5 via WeatherBench 2. Contains modified Copernicus Climate Change Service information (2019–2020). Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

Nishchay Tiwari's background is in computational fluid dynamics, multiphase flows, coastal hydrodynamics and numerical modelling. This independent technical project has not been peer reviewed and does not imply institutional endorsement. AI-assisted development supported software implementation, data processing, debugging, documentation and scientific visualisation. The governing equations, data provenance, numerical checks and validation procedures are provided for independent verification.
