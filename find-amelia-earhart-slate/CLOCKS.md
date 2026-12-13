# Circling, clock errors and a closer pass

A short series of circles and a long hold can yield different priorities. Even with the more local [winds](WEATHER.md), a hold through 19:30 can favor the northwest. A model requiring a close 19:30 pass **and** comparable range at the last transmission instead puts a common review square 23 NM east-northeast of Howland. This is a way of quantifying the implications of a radio interpretation. No measured radio range is available.

## Circling under local winds

Use the [CIRCLES](CIRCLES.md) seeds 0–11 and the paired surface and upper fit only after intercept. Each cell gives the best s, b coordinates of a 20 NM square, then its normalized weight. The axes run toward 337° and 067° respectively. Take the no-extra-fix, sign-balanced sight case. The second column uses the standard broad controls. The third requires the plane to have been closer to Howland at 19:28 than at both 19:12 and 20:13. The last weights range ordering, two earlier distance estimates in statute miles, an estimated position near the island at 19:12 and an estimated position near the line at the last call. See [the filters](orbits.py) and [432 results](coupled.csv).

| Hold | Basic | Closest at 19:28 | Joint soft test |
| --- | --- | --- | --- |
| None | (16, 24) 3.60% | (24, 28) 3.65% | (88, −14) 3.01% |
| Three turns | (16, 24) 3.58% | (22, 26) 3.67% | (88, −12) 3.23% |
| Through 19:30 | (88, −16) 4.03% | (14, 22) 5.09% | (90, −8) 3.66% |
| Through 19:45 | (88, −18) 4.20% | (88, 10) 4.47% | (88, −14) 3.82% |

## A hypothetical near pass

[Nauticos](https://nauticos.com/2024/01/) discusses a possible near pass at 08 ship time, or 19:30 UTC. Compare the [equatorial islands report, PDF pp.7–8](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/126_PI_154_1-O_Box14_9_12_21_Equatorial_Islands_Aviation_1936_1951.pdf#page=7), [Thompson, p.42](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=42) and [the log discussion](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/finalflight3.html). The reports differ on times, circling, reception and remaining fuel. A literal 30 minutes of usable fuel at 19:12 conflicts with continued flight at 20:13. That statement could have referred to a reserve or been heard incorrectly.

Use 13,859,760 new approach rows, seeds 24–35. Correct the modeled wind through the descent as well as after the turn. Add the locally weighted discrepancy to each inbound velocity at the midpoint of the time used in its five-minute step, leaving the baseline field evaluated on its original path. The forecast used by the crew remains unchanged. Keep the earlier chart assumption. Apply each added condition **after** normalizing the basic scenario strata. The final columns show how selective the assumptions are. Effective counts are concentration diagnostics for dependent weights.

| Added condition, no extra fix or hold | Best centre | Weight in square | Fraction of parent weight retained | Effective count |
| --- | --- | ---: | ---: | ---: |
| None | (12, 24) | 3.97% | 100% | 178,270 |
| 10–30 NM at 19:30 | (12, 24) | 5.12% | 28.15% | 52,664 |
| Also within 0.5–2 times that distance at 20:13 | (12, 24) | 5.95% | 16.80% | 29,169 |
| These two tests and exhaustion by 20:28 | (12, 24) | 22.46% | **0.45%** | 330 |
| Smooth distance and time penalties | (12, 24) | 8.23% | 3.15% | 16,583 |

Use Howland as the range origin, a proxy for the nearby cutter. The 10–30 band, ratio and time limits are **assumptions**. The smooth version takes Gaussian weights at 20 ± 10 NM, zero ± 0.7 in natural log range ratio and exponential decay with 30-minute time constant from the last call. None is a calibrated likelihood. The large 22% number is the consequence of an especially restrictive selection and should not be read as odds for a wreck location.

* With just the two range conditions, compare the three sight choices and both low-wind treatments including persistence. The best common square on a 2 NM grid has centre (6, 22), about 1.042° N, 176.318° W. It holds 4.38–5.63% and at least 94.38% of the individual maxima. The most efficient common square across the wider 90-case direction and hold test has only 27.72% minimum efficiency.
* The [forecasts available at Lae](https://tighar.org/Projects/Earhart/Archives/Documents/Chater_Report.html) matter too. An earlier ENE 15 kt case with the local descent treatment gives the northwest (74, −26), 3.26%, barely above E16 at 3.19%. A 20 kt ENE assumption gives eastern (12, 28), 4.65%, with E16 at 4.41%. Reception of the updated forecast is uncertain. [Radio scenarios](radius.csv).

## A separate check on the earlier distance calls

Revisit [Wonder R79](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) using the crew's estimate instead of true range. The [original radio log](https://www.archives.gov/files/college-park/highlights/6210268-2016-002-ac.jpg) motivates the 17:45 and 18:16 UTC reading. Extrapolate the 18:15 estimate back 30 minutes, update the estimated coordinate across the line, and advance one minute. The first range precedes the hypothetical Sun update. Alternate clocks, nautical or statute units, and no update before the second report test this approximation. Each approximate range gets an independent Gaussian weight with a nominal 25-unit scale. Also try 12.5 and 50. The two messages could share a chart, a rounding convention and a position error.

Use a fresh set of 20,807,028 approach rows over 18 seeds, [Olive's central seabed treatment](TERRAIN.md) sampled at the endpoint, and the [historical local wind transfer](ISLAND.md). Change the **estimated** position only. The reversed-sign stress case is motivated by the past example of a Sirius intercept in [Noonan's report, PDF p.4](https://tighar.org/Projects/Earhart/Archives/Documents/Reports/NoonanPanAm.pdf#page=4). There is no record establishing a similar error on July 2.

| Treatment of the intercept at nominal burn, base approach | Peak before adding the two range weights | Weight |
| --- | --- | ---: |
| Take full correction | (20, 32) | 4.29% |
| Take half | (90, −10) | 3.56% |
| Skip | (88, −14) | 2.97% |
| Reverse sign | (90, −14) | 2.23% |
| Double | (16, 44) | 4.45% |

For the first row the mean correction is −31.52 NM. Apply both earlier distance weights in statute miles and it shrinks to −5.29 NM, with peak (32, 34) at 3.50%. In nautical miles the mean correction is +0.81 NM. This is strong selection on an uncertain navigation variable. It illustrates the risk of treating the reported distances as current and exact.

An 8% fuel-burn increase brings the basic local maximum to (20, 28), 6.11%. An 8% decrease puts it at (36, 42), 2.40%, **with a serious limitation**. About 20.47% of the latter weight uses the edge of the weather table, which ends at 24 UTC, and the fuel model also censors extremely late outcomes. In the most affected low-burn case 53.83% encounter the table boundary, versus at most 0.61% at nominal consumption. Treat the entire low-burn group as a stress test. The tables include clip fractions and mass retained in the displayed domain.

For the locked E16 square, central consumption and local transfer, [daylight ship opportunity](reckon-reach.csv) at 7 NM in the first 48 hours ranges from 23.4 to 30.7% given floating material, across three approaches, four matchers and three windage choices. With any common probability of notice given reach, E16 stays ahead of B26, N28 and (88, −12) in those 36 comparisons. Under the old persistent wind, E16 beats the strongest of those three in **none** of the 36 comparisons even with no penalty. See [full flight table](reckon.csv). These fixed-window comparisons omit many other possible areas.

## Reproduce

Use the data and environment from [WEATHER](WEATHER.md) and [TERRAIN](TERRAIN.md). Run the blocks separately. The reports expect these block boundaries. The first two short checks compare the navigation kernel with a finer integration and with the unchanged code when the new controls are turned off.

```sh
python3 coupled.py --small --n 4000 --count 1
python3 coupled.py --csv sources/coupled.csv
python3 radius.py --small --n 4000
for first in 24 28 32; do python3 radius.py --first "$first" --count 4; done
python3 radius_report.py --csv sources/radius.csv
python3 reckon.py --ocean
for first in 60 66 72; do python3 reckon.py --first "$first" --count 6; done
python3 reckon_report.py --out sources/reckon
```
