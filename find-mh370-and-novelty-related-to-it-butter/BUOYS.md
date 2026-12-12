# Real drifters test the temperature idea

**A sequence of temperatures can help locate a drifting instrument in a large ocean region. A single best location remains uncertain by hundreds of kilometres.** I measured this on 234 records from 172 instruments with known positions. This is a different task from [predicting the 2014 source of a 2015 shell record](HOLDOUT.md).

## Blind position recovery

Hide the starting position and give the estimator a 15-day record of temperatures from a real drifter. Predict where the buoy was on 25 February, then compare with its published position that day. The inputs are the same elapsed days as the early shell readings. There is no destination or launch arc condition.

| Information used | OISST median error | CoralTemp median error |
|---|---:|---:|
| Centre of available starts | 1,438 km | 1,438 km |
| Another instrument's record | 1,465 km | 1,449 km |
| First temperature only | 1,035 km | 1,038 km |
| First 15 days | **502 km** | **424 km** |
| First 15 days with a free offset | 1,029 km | 786 km |

These estimates average the 20 closest grid points in temperature space after moving the points with the 15 m current analysis. They land within 200 km on 53 and 57 occasions. If only the single best cell is used the medians are 367 and 374 km, with larger average errors than at 20 cells for CoralTemp. Stationary points and 20 neighbours give medians of 492 and 407 km. The results do not establish a consistently better motion model. With currents and 20 neighbours, the 2015 medians are much smaller, 236 and 211 km (42 records). In 2013 both exceed 800 km (20 records). Years and instruments here are not interchangeable or independent.

A preliminary CoralTemp test had 19 records in a smaller 2015 box. It gave a median of 151 km with the current model. The table above uses a matched domain and all five years instead. [Initial diagnostic](results/buoy_summary.csv) · [Full comparison](results/real_summary.csv) · [Per-record errors](results/realtest.csv)

## Application to A2-G1 as a stress test

Using the nominal 25 February 2015 start date and the same current-only comparison, the average of the 20 best points is about 53°E, 31°S with CoralTemp versus 59°E, 29°S with OISST. Fitting a free temperature offset moves the averages to about 65°E, 35–36°S. Individual best cells can be far from their averages. Some averaged points need not even be good fits. **None is an aircraft location or a reliable fix for the flaperon.** These are temperatures only, and do not require reaching Réunion. Imposing the endpoint and a different wind model [changes the picture again](LATE.md).

[Year, metric and model tests](results/early.csv) · [Best 80 grid positions per 2015 scenario](results/early_candidates.csv)

## How to check

The [NOAA Global Drifter Program](https://doi.org/10.25921/7ntx-z961) provides quality-controlled six-hourly interpolated data (Lumpkin and Centurioni). Use 25 February plus 15 elapsed days in each year 2013–17. Require 64 finite temperature fixes out of 64 including the final day, within 42–107°E and 43–9°S. Average each four-fix UTC day, retain dates of the shell samples from day 0 through 15, and use the midnight first position as truth. Include all drogue states. Start inside 48–100°E and 40–14°S. This regional test uses position for sample membership and validation only. Some instruments recur across years. Time-series shuffling uses a one-position roll in lexicographic ID order in each year.

Use 21,632 quarter-degree cell centres across the same starting box. Either hold them fixed or move them with six-hour midpoint integration through daily 15 m GlobCurrent. Sample each date's temperature at the midnight positions and discard incomplete grid histories. Rank by RMS error, optionally after removing a series mean. The 1, 20 and 80 cell options are exploratory. Spatial averaging can blur separate groups. The [OISST analysis](https://www.ncei.noaa.gov/products/optimum-interpolation-sst) incorporates buoy observations and may therefore share inputs with these drifters. [CoralTemp](https://coralreefwatch.noaa.gov/product/5km_v3.1_op/index_5km_sst.php) is based on nighttime satellite analyses. Neither product is a direct measurement of barnacle shell temperature. Real buoys have different motion, measurement error and timing from the wing component.

After the [README](README.md) setup, use the commands below. For the full test only, the second and third commands suffice. Additional ocean and shell data credits in [FLEET.md](FLEET.md) and [WAKE.md](WAKE.md) apply. [Drifter input hashes](results/buoy_inputs.csv) · [CoralTemp fields](results/crw_daily.csv)

```sh
.venv/bin/python actual.py
.venv/bin/python realtest.py
.venv/bin/python early.py
```
