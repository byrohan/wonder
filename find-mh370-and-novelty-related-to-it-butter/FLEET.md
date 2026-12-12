# Can a model match the early cooling AND end near Réunion?

**A substantial mismatch survives the motion tests.** All eleven model medians warm over the first 15 days of the 154-day shell chronology. The shell reconstruction cools by 3.8 °C. Across 71,060 usable model arrivals, 80 cool by at least 3 °C and nine by at least 3.8 °C. That discrepancy argues against inferring a crash latitude by selecting a handful of best fits. It cannot tell us which assumptions are wrong.

![Early shell cooling, sector shares and trajectory divergence](results/fleet.png)

## How often does the early change turn up?

I used a new forward simulation all the way from the reference arc, separate from the [study's particle files](LEPAS.md). Count a hit when the day-508 endpoint falls within 200 km of 55.65°E, 20.94°S. This is a loose proximity test. The known find date need not be the landing date. This model does not simulate shoreline stranding, waves near shore, recovery, or the island's actual outline.

| Motion assumption | Usable hits | Median change °C | Drop ≥3 °C | Drop ≥3.8 °C |
|---|---:|---:|---:|---:|
| Nominal, 15° left | 8,975 | +0.59 | 9 | 1 |
| 10° left | 8,427 | +0.58 | 3 | 0 |
| 20° left | 6,977 | +0.64 | 4 | 0 |
| 0° left | 3,438 | +0.54 | 11 | 3 |
| Half added speed | 5,664 | +0.65 | 4 | 0 |
| Downwind fraction only | 3,647 | +0.80 | 4 | 0 |
| Less random motion | 9,433 | +0.64 | 2 | 0 |
| More random motion | 6,717 | +0.43 | 18 | 3 |
| Adjusted surface, 10° | 9,283 | +0.49 | 11 | 1 |
| Adjusted surface, 20° | 7,678 | +0.56 | 11 | 1 |
| Surface water and noise only | 821 | +0.72 | 3 | 0 |

* Of 17,301,504 starts, 10,582,736 reach day 508 without leaving the grid or encountering a masked interpolation stencil. Of 71,091 close endpoints, 31 lack one or more temperatures in the final 194 daily samples. All reported temperature tests require that entire interval. Attrition can select among tracks, particularly close to shore. See [counts including losses](results/fleet_counts.csv).
* At 100 and 300 km the 3.8 °C counts are 1/7,216 and 73/218,394. Averaging the first three days and days 14–16 instead gives 18/71,060 meeting the similarly averaged shell change at 200 km. The exact thresholds and early window were chosen after inspecting the record. These are diagnostics, not p-values. The same launch and random draw are reused across models, so pooled counts are a summary of experiments with unequal arrival rates.
* Compressing or expanding the chronology to 115 or 193 elapsed days while retaining the same end date gives 4 or 31 drops of at least 3 °C at 200 km, respectively. Linear interpolation samples the simulated series at the rescaled shell days. This timing sensitivity is not a reconstruction of individual growth rates. [All radius, age and threshold tests](results/fleet_cooling.csv).
* For each model, take the lowest 5% RMS errors on the 49 dated values in the source file, using the February chronology. Only 10 of the 3,558 selected paths cool by 3 °C or more. Matching average temperature well does not ensure matching this feature.

The best nominal fit on dated values starts in **34.5–35°S**, versus **31.5–32°S** for the same error with a freely fitted constant offset, and **38–38.5°S** weighting every interpolated day equally. The last measure uses the archive's daily series with its documented [two knot mismatches](LEPAS.md). The nominal best 5% on dated values includes all four sectors, with counts 108, 161, 110, 70 from north to south. These are frequencies in this design. The dated samples are correlated and unevenly spaced. No calibrated likelihood or independent age is available here.

[Model rankings](results/fleet_ranking.csv) · [Individual minima for sensitivity only](results/fleet_best.csv)

## A paired numerical test

Starting from exactly the same positions and drawing the same random velocities each day, changing from six-hour to three-hour integration gives **1,191 vs 1,184** nominal 200 km endpoints from 196,608 launches. **Only 13** of those launches succeed in both. For 10° and 20° the overlaps are 14 and 8. Even the 3 h and 1.5 h runs on a smaller paired subset separate by a median 0.49 km after 30 days, 219 km after 180 days, and 1,158 km after 508 days among surviving pairs. This measures instability in these fields. It does not estimate the error of a real drift track. Twelve-hour steps also change the aggregate rates appreciably, so the comparison is not a guarantee of convergence.

Two implementations of the same six-hour step (SciPy and C++ with zero random motion) have identical valid counts at the tested times. Among 218 common survivors after 508 days, median separation is 0.195 m and 90th percentile 6.6 m, but six differ by over 1 km and one by 333 km. Even tiny numerical differences can amplify. Independent checks cover constant fields, boundaries, 2,500 grid velocities (maximum difference 1.3 × 10⁻⁷ m/s or less on this build), and interpolated temperatures (maximum difference below 0.00002 °C). A boundary check led to correcting the failure label at a midpoint outside the domain. All analyses pool both failure labels. The change cannot turn failure into success or change any trajectory.

[Paired hits](results/convergence.csv) · [Separation by day](results/path_separation.csv) · [Numerical check](results/integrator.csv)

## Model and sources

* Equal draws per half-degree launch band between 28°S and 40°S on a [pinned reference arc](https://github.com/lilani-dk/mh370-open-search-map/blob/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/arc7.geojson). Uniform latitude within each band, plus uniform offset ±20 nautical miles along the WGS84 local normal. The band records the point before the offset. This is a sampling design, with no aircraft dynamics or prior on the arc.
* Start at 00 UTC 8 March 2014, advance 508 days using the midpoint method, convert velocities using WGS84 metrics. Six-hour winds and daily current means are interpolated in time at substep midpoints. Centre daily currents at noon and also test midnight. Regrid winds onto ocean nodes, apply leeway there, then use bilinear interpolation. Domain 40–112°E and 50–6°S, cell centres on quarter degrees. Stop when a required velocity interpolation fails. Add a stationary Gaussian random velocity per axis updated daily with SD 0.10 m/s and exponential memory time two days. Low noise uses 0.05 m/s and high uses 0.15 m/s with three days. These are scenarios.
* Inspired by [CSIRO Part II, §2.3](https://www.atsb.gov.au/sites/default/files/2024-02/mh370_ocean_driftii_final.pdf#page=16) and Cobalt's Wonder R25–26. Nominal leeway relative to the 15 m analysis is 1.2% of 10 m wind speed plus 0.10 m/s at 15° left of downwind. Use half the constant in the slow run. The downwind fraction control omits the constant and rotation. Adjusted surface runs subtract 0.669% of wind along and 0.225% to the left using R26. This proxy lacks explicit wave forcing. R25 used a different first-passage target. All integration and analysis code here is independent.
* Contains modified [Copernicus Marine Service information](https://doi.org/10.48670/mds-00327), MULTIOBS_GLO_PHY_MYNRT_015_003, daily GlobCurrent reprocessed release 202411. [NCEP-DOE Reanalysis 2](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis2.html) and [daily OISST](https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html) provided by NOAA PSL, Boulder, Colorado. Use SST for the stated calendar date at each 00 UTC model position. Crop all products. Source checksums for current subsets and annual NOAA files print during acquisition.
* Temperature targets derived from [Herbert, USF (2023), V4](https://doi.org/10.17632/nr4vt4h8gt.4), [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/), with ages informed by [Al-Qattan et al. (2023)](https://doi.org/10.1029/2023AV000915). Scale the record in time and compute differences and summary statistics. Calibration, salinity, habitat, growth, missing physical processes and timing can affect the comparison.

## Reproduce

From this directory, use the [README](README.md) environment and a C++17 compiler available as c++. Use a machine with at least 12 GB available memory and about 7 GB free disk. The scripts fetch and cache data. The two commands can run separately.

```sh
.venv/bin/python experiments.py main
.venv/bin/python fleet_plot.py
.venv/bin/python experiments.py step
.venv/bin/python precision.py
```

Python 3.13 and Apple's C++ standard library were used. A fixed per-launch seed makes thread count immaterial. C++ normal draws can differ across standard libraries, and tiny rounding differences can change individual trajectories even with identical draws. Compare population statistics on another platform. Delete affected files under cache/fleet before rerunning with modified parameters.

## Counterexample with the wrong years

Repeat the transport experiments for three leeway angles with starts on 8 March 2012, 2013, 2014 and 2016, and finish 508 days later. Score all of them against the **same** dated shell temperatures, aligning dates by elapsed days from the end. The 2012–13 runs match the record **better than the actual calendar** in all three cases by both median error and the near-best tail. The 2013–14 and 2016–17 fifth percentiles are worse in each case. This is an empirical specificity check. It does not suggest alternative flight dates.

I repeated the comparison with the strongest counterexample using new random draws, doubling the sample to 65,536 per half-degree band. See the fifth percentile of the raw 49-point RMS temperature error in °C below. Smaller values indicate better matches. This repeat addresses sampling variability only. The same ocean fields, proxies and post-hoc choice of the counterexample remain.

| Leeway | 2014–15 initial | 2012–13 initial | 2014–15 repeat | 2012–13 repeat |
|---|---:|---:|---:|---:|
| 10° | 0.971 | 0.860 | 0.957 | 0.859 |
| 15° | 1.007 | 0.818 | 0.991 | 0.827 |
| 20° | 0.997 | 0.794 | 1.018 | 0.783 |

For the repeat, **54 / 24,313** usable 2014–15 arrivals match within 0.7 °C RMS, compared with **493 / 27,923** in 2012–13. The models share launches so these counts are descriptive. See [initial rankings](results/other_ranking.csv), [counts](results/other_counts.csv), [cooling](results/other_cooling.csv), [individual minima](results/other_best.csv), [repeat](results/calendar_repeat.csv). In the initial sample the cutoff is the last of ceil(5% × n) selected observations. The repeat uses the linear quantile. Both analyses use the same definition for both calendars within a comparison. Run the following from the configured environment.

```sh
.venv/bin/python experiments.py years
.venv/bin/python calendar_test.py
```
