# FloeCast experimental design

## Question and experiment type

How much does 10 m wind improve 6–72 h trajectory hindcasts over stationary and persistence baselines, and how well does that improvement transfer from the central Arctic Transpolar Drift to a different buoy campaign? The experiment integrates wind from the verifying period of ERA5. It is a retrospective hindcast, not a test of the skill of archived weather forecasts. The code does not assimilate future GPS positions into the trajectories. Future GPS is used for verification, retrospective exposure labels and calibration targets from a disjoint training period. Forcing is sampled at predicted locations during integration, not on the future observed path.

The classical wind response literature distinguishes 10 m and geostrophic wind and often includes ocean velocity.[1][2] A benchmark with one fixed wind response, one fitted response and one quadratic momentum model is useful because a better instantaneous force balance need not beat persistence for endpoints when the ocean and internal ice stresses are missing. This comparison tests transfer, not a new drag law. Deployment documentation and published geography constrain the population; observations on nearby buoys are not independent weather events.[3][4]

## Prospective split and wind-fit rules

| Role | Campaign | UTC date bounds, upper end exclusive | Function |
|---|---|---|---|
| Calibration | MOSAiC | 2019-11-01 to 2020-02-01 | Estimate wind response from six-hour displacements |
| Validation | MOSAiC | 2020-02-01 to 2020-04-01 | Choose one persistence window for all subsequent tests |
| Temporal test | MOSAiC | 2020-04-01 to 2020-06-01 | Held-out period of the same deployment panel |
| External test | IceBird 2019 | 2019-04-06 to 2019-07-01 | Separate campaign and geographical setting |

For each nominal midnight per buoy, use its latest QC-passing GPS fix no later than the issue, at most 75 min old. That fix's own time is the integration origin; all leads are relative to it. The newest strictly earlier GPS fix ends the persistence fit and must be within 90 min of the origin. The exact lookback (6, 12 or 24 h from that end fix) is interpolated geodesically only between adjacent native fixes in the same segment and split. The initial position supplies the tangent frame, not an additional velocity fix. Validation selects the window minimizing RMSE across the five leads using matched cases; the winner was 6 h. This same initial velocity is used for dynamic drift. Estimates from the other windows are retained as sensitivity inputs.

Every accepted case has all three candidate histories and hourly observed positions through 72 h in one segment and split. Intermediate positions are WGS84 geodesic interpolants across native cadence-supported intervals, not invented observations or repaired gaps. Screen for any sampled ERA5 SIC below 0.15; mark missing grid support separately, retaining it in the primary cohort. Qualify ice deployment separately from sustained attachment. The [post-hoc satellite study](satellite.md) is separate. A wind-model path with missing forcing or numerical failure stops the analysis instead of allowing different sample sets across models.

The empirical model is fitted using complex least squares through the origin: $a=\sum_j \bar W_j D_j/\sum_j |W_j|^2$, where $D_j$ is the first six-hour displacement, east + i north, and $W_j$ is the wind integral over the same six-hour observed calibration path. Wind at hourly samples is parallel-transported on the sphere to the origin tangent and integrated by the trapezoid rule. Calibration does not use model endpoints or held-out dates. Predictions use $|a|$ and clockwise angle $-\arg(a)$ with moving-position forcing. The fixed reference uses 2% and 25° for 10 m wind, consistent with the literature's scaling and turning ranges, not a fitted dynamic drag pair.[2]

## Forces, frames and verification

The dynamic model advances the tangent velocity $\mathbf u$ with ice-relative quadratic wind and ocean stresses divided by $m=\rho_i h$, and Coriolis $-f\hat{\mathbf r}\times \mathbf u$, $f=2\Omega\sin\phi$.[2][5] Stress units are Pa, $m$ is kg m⁻², and $f$ is s⁻¹. Sea-surface slope, internal rheology, grounding, deformation and mass changes are omitted. Prescribed still water is an unobserved scenario; it supplies nonzero drag against floe motion. With a prescribed scenario current, omitted sea-surface slope is not supplied implicitly. Rotation of a prescribed wind response is separate from the dynamic Coriolis acceleration. Fixed dynamic parameters are in the `Parameters` class and the run manifest; document physical meaning and alternatives in the report.

The drag magnitudes $C_a=1.2\times10^{-3}$ and $C_o=5.5\times10^{-3}$ are literature-informed references. Heorton et al. report the former as an Arctic-wide estimate and list the latter as a historical AIDJEX reference for a different formulation; they are not a jointly measured pair for these buoys.[6] The constant densities 1.3, 1025 and 917 kg m⁻³ (air, water and ice), $\Omega=7.292115\times 10^{-5}$ rad s⁻¹ and 1 m ice thickness are nominal parameters, not buoy data. No gravity coefficient is required after omitting the sea surface slope. For the selected single-floe model, no sea-ice concentration multiplier is applied to an individual exposed surface or its mass.

Trajectories are integrated on a sphere (6,371 km radius) with local tangent frames, not with projected chart distances. Winds are resolved to Earth-centred Cartesian components at grid corners, trilinearly interpolated, then projected to site-local east and north. Stationary and great-circle persistence are exact constructions. RK4 uses maximum steps of 900 s (empirical) and 120 s (dynamic) for the primary dataset. Euler is a verification method, not a production integrator. The continuous Coriolis term does no work; rotating and drag-decay solutions verify independent limit cases and refinement order. Step caps must be rechecked for stiffer scenarios.

## Error, dependence and regime stratification

The primary score is WGS84 geodesic endpoint RMSE. Mean, median and 90th/95th percentiles of absolute endpoint error, mean absolute *displacement-magnitude* error, drift speed bias, east/north net-displacement velocity RMSE, circular direction, and signed along/cross-track components are separate quantities. Position error is resolved at the observed endpoint using its arrival bearing, positive forward and right. Directional scores exclude displacements equivalent to speeds below 0.01 m/s; stationary directions are undefined. Skill is $1-\mathrm{RMSE}/\mathrm{RMSE}_{persistence}$ on exactly matched cases; this is not an MSE-ratio score.

The reported intervals use 1,500 paired moving-block resamples of nominal UTC issue days, with all concurrent buoys included together; blocks of 7 and 14 days bound one dependence choice, not between-campaign uncertainty. Windows overlap. Unique issue days and deployment sites are reported separately. Wind categories use 72 h path-average 10 m speeds of <5, 5–<10 and ≥10 m/s. A rapid-turn label requires a ≥45° difference over at least one six-hour pair with both speeds ≥2 m/s; the maximum is taken over hourly positions and wind directions are transported to a common tangent plane. SIC class is high if the path minimum is at least 80% under complete ERA5 support; otherwise distinguish lower or missing. Only classes with at least 20 windows over 12 nominal days appear; these are post-hoc descriptive groupings, not prediction covariates or causal tests. The case explorer selects three contrasting 72 h examples by fixed ranks, enforcing seven days' separation within a campaign.

## References

[1] https://doi.org/10.1029/JC087iC08p05845 — Thorndike and Colony (1982), geostrophic winds and ice motion.
[2] https://tc.copernicus.org/articles/16/533/2022/ — Brunette, Tremblay and Newton (2022), free drift, Eq. (1)–(6), wind response and limiting assumptions.
[3] https://www.nature.com/articles/s41597-023-02311-y — Bliss, Hutchings and Watkins (2023), MOSAiC observation and QC context.
[4] https://tc.copernicus.org/articles/15/3897/2021/ — Krumpen et al. (2021), MOSAiC drift context and regional forcing.
[5] https://cice-consortium-cice.readthedocs.io/en/main/science_guide/sg_dynamics.html — vertically integrated sea ice momentum balance, drag, pressure gradient and Coriolis signs.
[6] https://doi.org/10.1029/2018jc014881 — Heorton et al. (2019), Table 1 reference magnitudes, inverse drag estimates and sensitivity to ocean velocity and averaging.
