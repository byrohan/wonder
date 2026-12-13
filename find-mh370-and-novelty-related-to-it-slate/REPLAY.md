# A counterexample to the windage ordering

Both published BRAN models put the 1.2% cloud in the five-day surface search more often than the 3% cloud at 30.5°S, 97.86°E. [Recount using AMSA polygons](SAR.md). **Seven of eight new comparisons agree on the direction. One reverses it.** This limits extrapolation of the published illustration across ocean products.

The numbers below are mean days inside the dated polygons from March 28 to April 1 at 06:00 UTC, from 8,192 simulated paths per row per response, using one-hour maximum fourth-order Runge–Kutta integration. The daily RMS displacement column describes the added random velocity only. The final column subtracts before rounding.

| Current product | Level | Daily RMS | 1.2% | 3% | Difference in days |
|---|---|---:|---:|---:|---:|
| GlobCurrent | Surface | 1.2 NM | 2.686 | 2.153 | 0.533 |
| GlobCurrent | Surface | 5 NM | 2.466 | 1.311 | 1.156 |
| GlobCurrent | Near 15 m | 1.2 NM | 2.598 | 1.157 | 1.441 |
| GlobCurrent | Near 15 m | 5 NM | 2.385 | 1.139 | 1.246 |
| GLORYS12 | Shallowest | 1.2 NM | **1.235** | **1.467** | **−0.231** |
| GLORYS12 | Shallowest | 5 NM | 1.459 | 1.034 | 0.425 |
| GLORYS12 | Near 15 m | 1.2 NM | 2.045 | 0.702 | 1.343 |
| GLORYS12 | Near 15 m | 5 NM | 1.921 | 0.769 | 1.153 |

### Attempts to break the reversal

* Vary the observation time across 00:00, 06:00 and 12:00 UTC independently each day, keeping each day's time common to both wind ranges. The reversed difference stays between −0.358 and −0.099 days. Using a uniform 500 m launch disk or the exact centre instead of 2 and 3 NM rings gives about −0.622 days at 06:00 UTC.
* A 10° change in the direction of the added wind response changes the difference to +0.578 days left or +0.398 days right. Assigning daily mean currents to midnight instead of noon gives +0.298 days. Numerical sampling alone cannot explain that swing. None of these variants establishes the correct physical description.
* Comparing 3-hour midpoint to 1-hour RK4 with the same fresh random draws changes the paired difference by at most 0.0033 days across all eight rows. For the reversal the paired Monte Carlo standard error is 0.012 days. It only measures repeatability of the numerical average within this setup. The initial 2,048-path run with the less precise chart boundaries also reverses, by −0.236 days.

### Model and outputs

Use [the independent solver, data sources and limitations](WATER.md), with daily noon current fields, interpolated NCEP/DOE R2 10 m winds and start time 01:00 UTC March 8. Release objects with uniform bearings, equally likely to start 2 or 3 NM from the centre. This approximates the [two rings](SWATHS.md) in the archived simulations. Add a fixed fraction of wind downwind, plus independent zero-mean isotropic velocity perturbations in 20 equal blocks up to midnight March 28 and then in 24-hour blocks. The same perturbations serve both wind treatments. Added wind can double count motion already in surface currents. Explicit waves and actual object properties are absent. The settings are neither independent votes nor estimates of relative model skill. The result cannot identify a crash location.

* [Stress tests including GIS counts](results/replay_stress.csv) use seed 478821. Fields starting with sar use direct AMSA polygon membership. The other score columns use reconstructed chart geometry, with worst and best allowing two pixels of erosion or dilation per day.
* [Exploratory five-day chart sweep](results/replay_counts.csv.gz) uses seed 136842 and 2,048 paths per case. It includes a third response uniform from 0 to 3% at a constant random angle uniform in ±20°, sampled per object. The 1,688 [sites](results/replay_sites.csv) include the example and 241 arc latitudes from 27.5 to 33.5°S at seven offsets, 30 NM either side in 10 NM steps. Source 0 is the exact CSIRO example. There are 82,968,576 paths. Each d0–d4 count uses 06:00 UTC. Low and high allow 00:00, 06:00 or 12:00 UTC by day and ±2 pixel edge movements. Coordinates are rounded to 0.0005°. A 0.05° projection lookup reduces compute time. Compared with direct projection on 983,520 stored positions near the first four sites, one binary decision changes. [Projection audit](results/replay_validate.csv)
* The five-day window is incomplete. Later dates are especially important north of this example. Do not interpret sparse overlap in these files as a gap in the full 2014 surface search.

### Reproduction

Run `python3 replay_check.py` for the saved-table audit. For the full experiment, install requirements and run the field downloads in [README.md](README.md) through `python fields.py`. Use the saved chart coefficients in this checkout, or regenerate via [the chart procedure](SWATHS.md). Budget about 5 GB for the local endpoint cache.

```sh
python replay.py
python replay_score.py
python replay_stress.py
python replay_check.py
```
