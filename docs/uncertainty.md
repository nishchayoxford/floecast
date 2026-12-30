# Drift uncertainty and sensitivity

These are **uncalibrated scenario hindcasts** driven by the same retrospectively available WeatherBench 2 ERA5 winds as the primary comparison. The ensemble spread is not a probability of buoy location, and its retrospective coverage is not operational forecast reliability. No distribution was fitted to buoy errors. Missing model physics, correlated forcing error and measurement error are not characterized by this design.

## Matched issues and ensemble design

The input is the primary run's accepted cases, with actual issue positions/times, the selected strictly pre-issue velocity estimate, and paired observed endpoints at 6/12/24/48/72 h. For reproducible selection without looking at errors, each held-out split is processed separately: traverse nominal UTC dates in order; retain at most one issue per date, at least 72 h after the last retained actual issue time. On a date with several eligible issues, cycle through the sorted `(buoy, case_id)` list using the number of already retained dates modulo that day's candidate count. Then take the midpoint rank of each of up to eight equally sized bands in the retained sequence. Cases within a split can still be dependent. The three examples in the primary manifest were selected by outcome using prespecified rules, and are included for illustration, without duplicating cases already in the systematic sample. Outcome-selected cases do not enlarge the pooled coverage denominator. The `physical_win` label in the primary manifest refers to calibrated wind versus persistence, not a dynamic-model win criterion.

The run used 128 members for each of 18 distinct issues: eight systematic MOSAiC temporal-test issues, eight systematic IceBird external-test issues, and two additional issues from the three selected cases (one selected case overlapped the systematic subset). A single PCG64 draw matrix (seed `578254` from `configs/study.toml`) is reused across cases. Every column is an independently sampled uniform variable over the bounds below; each draw is held fixed through all integration stages and leads. These are exploratory scenario bounds, not measured uncertainties or calibrated priors. The member table retains the actual draws.

| Perturbation | Nominal | Uniform range / interpretation |
|---|---:|---|
| 10 m wind speed multiplier | 1 | 0.80–1.20, applied to local interpolated wind |
| 10 m wind direction offset | 0° | −15° to +15°, clockwise positive from the original wind |
| Air drag multiplier | 1 | 0.75–1.25 × 0.0012 |
| Water drag multiplier | 1 | 0.75–1.25 × 0.0055 |
| Ice thickness | 1 m | 0.65–1.60 m, fixed per trajectory |
| Prescribed current east and north | 0 m/s each | −0.08 to +0.08 m/s per component, a constant local EN scenario |
| Initial position east and north | 0 m each | −500 to +500 m per component, applied as a WGS84 geodesic offset |
| Initial ice velocity east and north | 0 m/s offset each | −0.04 to +0.04 m/s per component, added to the case's initial EN velocity |

The current offsets enter ice-relative quadratic water drag. Nominal current is zero, not an observation; no independently verified current fields were used. Prescribed currents are not geostrophically balanced by a derived pressure gradient. Drag, thickness, wind perturbations and the initial state all change the dynamic solve; none merely translates its endpoint after integration. Perturbations do not change the matched observations. Missing sea-ice concentration (SIC) is not filled or used as proof of ice cover. The primary accepted cohort includes 204 of 225 IceBird windows with some missing ERA5 SIC, and all eight systematic IceBird issues have this flag. ERA5 SIC also is not an independent ice-cover or buoy-attachment check where supported. Do not describe the IceBird result as independently confirmed ice-covered.

## Coverage and matched sensitivity

For each case and lead, normalize the mean of the members' Earth-centred unit vectors to define a centre robust to the longitude seam. The P50/P80/P90/P95 radii are linear empirical percentiles of WGS84 distances from this point to the member endpoints. An observation is counted inside if its WGS84 distance to the centre is no greater than the radius. The aggregate divides hits by the number of systematic issues (not member count), separately per split and pooled. These circles do not represent directional density or capture ensemble shape.

| Lead (h) | MOSAiC P90 hits | IceBird P90 hits | Pooled P90 hits | Pooled median P90 radius (km) |
|---:|---:|---:|---:|---:|
| 6 | 8/8 | 5/8 | 13/16 | 1.93 |
| 12 | 8/8 | 5/8 | 13/16 | 3.78 |
| 24 | 8/8 | 6/8 | 14/16 | 7.48 |
| 48 | 8/8 | 6/8 | 14/16 | 15.17 |
| 72 | 8/8 | 6/8 | 14/16 | 22.57 |

At 72 h the selected changing-wind case was inside the P90 radius (10.54 km centre error, 23.32 km radius). The selected physical-win and persistence-win cases were outside it (45.34 vs. 22.33 km and 155.27 vs. 20.45 km, respectively). Counts are descriptive for the sampled issues; the small sample and SIC limitation preclude reliability or calibration claims.

The one-at-a-time sensitivities use both bounds in the table with the other inputs held nominal. `endpoint_shift_km` is the WGS84 separation from the matched 60 s nominal endpoint; `error_change_km` is scenario minus nominal WGS84 error against the **same** buoy endpoint (negative is lower error). At 72 h, pooled median shifts for an illustrative +0.08 m/s eastward current, +20% wind speed, and 1.60 m thickness were 19.54, 2.53, and 1.47 km. These shifts depend on the chosen perturbations and do not identify the causes of observed errors.

**Numerical controls.** The primary benchmark used 120 s. This uncertainty branch uses the native dynamic RK4 integrator at 60 s, with additional runs of the nominal parameter set at 30 s and 75 s. All divide the common hourly output interval, giving 120, 60 and 48 actual equal substeps per hour, respectively. A fixture counts native RK4 stage evaluations at different step sizes. In the real nominal controls, matched endpoint differences from 60 s stayed below 0.14 m across evaluated cases and leads; this is not a formal convergence order or a stability proof for untested parameter ranges. Every saved trajectory passed finite-coordinate checks; an unsupported perturbation causes the run to fail rather than silently dropping a member. A matched forcing control retains every second archived wind timestamp and uses the original spatial interpolation and the resulting 12 h interpolation cadence; it preserves native archive gaps (no extrapolation) and does not change the integrator step or spatial grid. Its 72 h pooled median shift was 0.55 km. This is a temporal thinning comparison, not a comparison against native hourly winds.

## Reproduce and use the outputs

From the project root, with the primary run artifacts and processed forcing available:

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python -m floecast.uncertainty
```

The default command validates the primary case/paired/config/forcing hashes against `results/run.json` and loads its selected roles. It runs serially, with at most four case ensembles per native batch. `--output` selects a separate replay directory. `--selected-case` can be supplied three times for a custom matched input set, in physical-win, persistence-win, changing-wind order; this explicit override does not use the primary manifest. For synthetic integration inputs use `--fixture` and a separate output path.

- `results/uncertainty/summary.json`: input hashes, seed, settings, selected IDs, and the two aggregate tables for site consumption.
- `sample.csv`, `members.csv`: case scope/SIC flags and the perturbation value for every member ID.
- `ensembles.csv`: `case_id,lead_h,member,lat,lon`. For each of the three selected cases, filter on `case_id` and group on `member` to plot 0–72 h hourly tracks; other cases expose lead 0 and the five evaluation leads. Coordinates are degrees north/east. Regenerate this larger local asset with the command above if absent.
- `coverage.csv`, `coverage_cases.csv`: aggregate hit fractions and per-issue centres, observed coordinates, radii and hits.
- `sensitivity.csv`, `sensitivity_cases.csv`: by-split/pooled scenario summaries and matched case-level endpoints, differences, error changes and RK4 step counts.

The real output was replayed byte-for-byte. The synthetic CLI fixture and opt-in real result read-back are in `tests/test_uncertainty.py`; set `FLOECAST_VERIFY_UNCERTAINTY=results/uncertainty` to verify the real member keys, recompute the radii and reconcile the hit counts.
