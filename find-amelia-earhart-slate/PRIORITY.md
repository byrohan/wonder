# A repeatable priority southwest of Baker under one wind assumption

This is the control calculation. **The crosswind after descent can change the answer.** Here the simulated weather error at the 18:15 Sun sight persists during the whole island search. Even for this choice, the southwest peak depends on how much credit we give a chart of earlier sonar work.

## Choose locations, then test with fresh flights

Use [NIGHT](NIGHT.md) and the software from [CHOICE](CHOICE.md). The main set keeps 13 hypothetical predawn fixes or controls without an intentional 30 NM offset. Allow sight errors with equally likely signs, timed intercepts, 20° bank, forecast correction, a random first turn and repeated legs. Give the [gray chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg) 90% detection throughout. Coordinates are centers in the usual frame from Howland, s toward 337° and b toward 067°, in nautical miles. Each square has 20 NM sides parallel to these axes. Rank by maximizing the minimum fraction of the best weight each model could obtain with that many disjoint squares. The optimizer uses the 2 NM grid. Adding the case that fares worst checks when the solution for a subset attains its upper bound on all cases.

| Centres on the first twelve runs | Smallest fraction of each optimum | Range of modeled weight covered |
| --- | ---: | ---: |
| (−48, −26) | 99.07% | 3.17–3.81% |
| (−48, −26), (72, −28) | 97.34% | 6.12–6.98% |
| (−48, −26), (58, −34), (78, −26) | 96.49% | 8.93–9.92% |

The first square, B26, is centered at approximately 0.099° S, 176.703° W, about 22 NM southwest of Baker. Its two-square companion N28 is at 1.729° N, 177.515° W. The models share source data, flight histories and assumptions. A 99% efficiency can describe a square with **only 3%** of the weight.

* Retest the chosen locations with twelve new flight and weather resampling seeds, 13,782,348 dependent approach rows. Check every centre at 1 NM spacing. B26 captures 3.105–3.744% and achieves 98.39–100% of the individual optima. The 13 best **centres** all fall within 2.24 NM of B26. This is precision of an optimization under fixed assumptions. It gives no such radius for the plane.
* At 10 NM sides the earlier choice (−43, −25) retains 95.73–99.98% of the optima and 0.880–1.063% of total weight. Some individual maxima are 113 NM away. Nearly equal results at different locations persist.
* Broaden to 881 scenarios, including steering alternatives, holds, different interpretations of radio reports and 27 earlier models. The best single compromise is close to Howland at (0, −2), but its worst efficiency is only 14.28%. With three squares the worst efficiency reaches 33.57%. No shared hotspot survives all these choices.

## What did the Waitt sonar actually cover?

See [MOSAICS](MOSAICS.md) for the survey data, attribution, licence and reproduction. All derived survey measurements here are for noncommercial research under [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). This is a support calculation on the published images. Blank areas may have been searched by other means.

Sample the 100 TIFFs on a 10 m grid in UTM 1N, counting nonwhite pixels once across overlaps. Projected union area is 2,197.492 square NM. Shifting both mesh phases from 0.50 to 0.15 gives 2,197.491. In the first calculation 3.47% of this area falls outside the digitized gray mask. The mask itself spans about 4,092 square NM at the chart calibration, with about 1,962 square NM lacking a Waitt sample. This drawn area differs from the earlier figure of 3,610 square NM in [Wonder R244](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). The chart has finite line widths and uncertain registration. It cannot supply a survey-quality ledger.

| Square, s and b | Gray area in square | Nearest 96 m Waitt block centre outside edge | Nonzero SRTM15+ v2.7 source IDs |
| --- | ---: | ---: | ---: |
| Southwest B26 (−48, −26) | 0.00% | 2.86 NM | 44.13% |
| Northwest N28 (72, −28) | 4.29% | 19.68 NM | 80.61% |
| East E16 (16, 24) | 0.11% | 8.45 NM | 11.36% |
| East E26 (16, 26) | 0.00% | 10.42 NM | 7.14% |

None contains a Waitt sample. The last column is the fraction of sampled chart cell centres with evidence of a depth data source, as in [SEABED](SEABED.md). Survey depth soundings cannot exclude a small object. Within E16, a disc around 1.277° N, 176.350° W has about 6.28 NM to the nearest positive source centre or square edge. The disc is a data gap only.

## Which assumption makes B26 competitive?

[credit.csv](credit.csv) separates the chart from actual Waitt support on each held-out flight. Normalize within the 240 forecast, chart point, ship and seed combinations per fix. Before a survey update, mean weight is 73.35% outside both, 10.83% in gray alone, 0.46% in Waitt alone and 15.36% in both.

* No survey penalty gives B26 only 67.92–75.64% of the best square's weight. Giving 90% detection only to Waitt gives 75.45–92.02% and shifts the average peak to (51, −23). Giving that rate to the union instead recovers 98.40–100%. The question about chart-only water raised in R349 and R368 also matters after introducing timed banked turns.
* For a second test, pool the normalized pre-survey strata before updating. Hold Waitt at 90%. Let d vary from 0 to 1 for gray outside Waitt. Each candidate score before common renormalization is A − d B. For all 79,781 centres solve the linear inequalities for B26 to retain a given fraction of each competing score. To reach 95% across all 13 cases requires d of at least 33.14%. To reach 98% requires 48.99%. Even 100% detection on Waitt alone cannot achieve 95% in any of the 13. These are model thresholds. No survey probability was measured.

## Earlier surface search

Combine the held-out flight locations and release times with [modern drift analogues](OCEAN.md) and daylight search tracks. Use 1 NM cells inside each candidate, linearly interpolating between half-hour release times. Given floating material with no added windage, the gradient model gives roughly 30.3–30.4% of the comparison east square (14, 22) within 7 NM of a daylight ship track in 48 hours. At G (88, −12) it gives 2.77–2.87%, at N28 0.14–0.15%, at B26 below 0.001%. These figures are conditional on the selected motions and durations. They are especially uncertain near zero. The plane might have sunk immediately.

[reach.csv](reach.csv) includes four matching methods, three windage fractions and other time, light and distance limits. For these fixed choices B26 exceeds the other eight in every 48-hour daylight comparison, even varying a common probability of notice given reach between zero and one. The comparison is linear in that unknown multiplier, so checking the endpoints suffices. Different flight assumptions can still change the lead.

## Reproduce

Run the main [NIGHT](NIGHT.md) and [CIRCLES](CIRCLES.md) experiments. The combined test also needs [CHOICE](CHOICE.md)'s earlier runs. For ocean replays prepare the drift and weather archives through the six-hour hindcast step of [OCEAN](OCEAN.md). For coverage prepare [MOSAICS](MOSAICS.md) and the [Scripps data](SEABED.md). Keep one shared sources directory.

```sh
python3 coverage.py direct
python3 coverage.py combined --circles --old
python3 holdout.py
python3 seareach.py
python3 holdreport.py --csv sources/reach-test.csv
python3 bottom.py
python3 bottom.py --waitt
python3 footprint.py --check
python3 footprint.py --phase .15
python3 credit.py --csv sources/credit-test.csv
```

Published CSVs here use fractions, rounded to eight significant digits. Geographic names label the centres.
