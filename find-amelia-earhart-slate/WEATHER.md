# Could a change in the wind put the search east of Howland?

**Yes, and there is a reason to test it.** The earlier [southwest result](PRIORITY.md) carries the discrepancy between the simulated wind and the atmospheric reconstruction at 8,000 feet through the final search at 1,000 feet. When the simulated low-altitude wind follows the local ship observations instead, the leading area can cross to the other side of Howland. How the crew steered is equally important. If they compensated for a strong forecast headwind that weakened as they descended, that would carry them east across their intended search line.

## Measurements and proxies

The cutter's [deck log](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=6) shows east force 1 at 07 and 08 ship time. [Jacobson's weather compilation](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF#page=7) gives E11, E7, E7, E11 and ESE11 from 17:30 to 21:30 UTC inclusive. I model the numbers as knots. They are **converted surface observations**. An example of the uncertainty is [Thompson's transcript](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=41), which gives 8 mph at 03 ship time when the force column reads 2. [Richard Black's report, PDF p.7](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/040_NC54_1_Box591_File_83272_126_Information_on_Amelia_Earharts_flight_from_New_Guinea_to_Howland_Island.pdf#page=7) records ESE16 on the surface, ESE15 at 1,000 feet and E17 at 2,000 feet at local noon, hours after the last call.

I used [NOAA NCEI IGRA](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive) as a way of testing which observations tend to be informative. Through 2015 I get 2,082 paired surface and 1,000 ft observations at Kanton, 4,651 at Tarawa and 5,052 at Funafuti. None passed at Nauru. A reading must be within 30 m of 304.8 m or bracket it with both sides within 175 m. Interpolate vector components for 1,694, 9 and 13 launches respectively. Use heights above sea level at these low stations. Speed and direction must pass the bounds in [soundings.py](soundings.py).

Of those 11,785 pairs, 2,490 also have readings within 250 m of 8,000 feet. Fit the east and north components of the 1,000 ft wind by linear regression. Hold out each station in turn. Measure the root mean squared prediction error in knots on axis b toward 067° true, perpendicular to 157°.

| Wind used | All 2,490 | 389 with surface within 3 kt of E7 |
| --- | ---: | ---: |
| Upper, unmodified | 9.15 | 8.48 |
| Surface, unmodified | 5.39 | 5.79 |
| Fitted from upper | 7.15 | 5.15 |
| Fitted from surface | 4.56 | 4.45 |
| Fitted from both | 4.42 | 4.26 |

A resample of 504 station-months with predictions held fixed gives a 2.5–97.5 percentile range of −2.93 to −2.25 kt for the surface fit minus the upper fit. For both versus surface alone the change is much smaller, −0.21 to −0.07 kt. [All results](vertical.csv) include 100 and 450 m upper tolerances and year holdouts. These comparisons concern **wind itself**. They cannot establish the vertical correlation of errors in the 1937 reanalysis. A separate attempt to retrieve a historical 975 hPa subset timed out. No numbers from that attempt enter any result.

## The 1937 local check

Revisit Rose's [Wonder R286](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) with an independent predictor. Pair 1,000 ft with surface readings on June 18, 21 and 24–30 from [MSG7](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG7.PDF#page=30) pp. 30, 39, 50, 54, 60, 62, 66, 70 and 80, then July 1 from [MSG8](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=6) p. 6. Compare to Rose's transcribed 23 UTC 20CRv3 series. The dates refer to the local observations, with uncertainties from the time of relay. Reserve Black's July 2 noon observation as a check.

| Estimator | b error RMS if speeds are kt | If mph |
| --- | ---: | ---: |
| 20CRv3 | 4.80 | 4.72 |
| Raw local surface | 3.80 | 3.30 |
| IGRA surface fit | 5.46 | 4.91 |

The unmodified surface winds beat the 20CRv3 estimates in absolute error on seven of ten dates with the knot reading, six if mph. Leave out June 28 in the knot case and the RMS advantage reverses. The fitted two-height model gives 5.54 kt across the eight days with an upper reading, against 3.94 for unmodified surface. These are short, correlated **island** series. Transfer to a ship at a different hour and to an aircraft dozens of miles away is uncertain. See [data, dates and page checks](local_check.py) and the [individual errors](local_check.csv). This motivated the separate historical test in [ISLAND](ISLAND.md).

## How the peak changes

Keep [NIGHT's](NIGHT.md) banked turns and intercept, full forecast wind compensation, random initial direction, empirical sight magnitudes with random signs, silence and visibility tests, and 90% nominal detection in the gray [Nauticos chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg). The comparison is conditional on searching until exhaustion over water near Howland. It cannot weigh island landings or other outcomes. Centre pairs below are in NM along 337° and 067° from Howland, respectively. The 20 NM squares follow those axes.

1. On the original twelve runs, restrict to no extra fix and balanced first turns. The old discrepancy gives a maximum at (−48, −26), 3.20%. Resetting that discrepancy to zero locally gives (12, 24), 3.80%. Substitute a profile drawn around the station means conditional on each hourly ship reading. Kanton gives (14, 24) 3.66%, Tarawa (20, 26) 3.87%, Funafuti (20, 30) 4.04%. [580 cases](profiles.csv) include controls that recover 32 earlier maps per seed.
2. On the [13 held-out cases](PRIORITY.md) with 13,782,348 approach rows, predict the near-island vector with both the ship series and the 18:15 simulated upper wind. Add one recentered vector residual per flight from the station holdouts. At the island substitute this prediction for the low-level field, retaining spatial gradients. Fade the correction by exp(−0.5 × (distance / 100 NM)²) and the fraction of descent from 18:30 to 19:12. This experiment applies that correction **after the turn**. The [next experiment](CLOCKS.md) extends it through the inbound descent.
3. Choose the square with the best worst fraction of the model-specific maximum across the 13 cases. On a 2 NM grid the paired estimate gives **E16, (16, 24)**, at 1.208° N, 176.353° W, holding 3.287–3.780% of model weight and at least 98.64% of each maximum. Interpolate only halfway from the old model and the compromise is southwest of Baker at (−48, −24), with efficiency down to 85.02%. At three quarters it moves east to (12, 24). The ship-only fit gives (16, 26). Replace the 7/11 kt conversion by 3/6 and the paired result moves to (14, 30). Use 10/14 and it moves to (88, −18) northwest of Howland. [Results](altitude.csv).
4. Compare the **previously specified** east square (14, 22) and southwest square B26. In all 156 paired seed and fix comparisons the eastern one ranks higher. Apply the [drifter and daylight ship-track test](OCEAN.md). Over 48 h, with no windage and the gradient matcher, roughly 30.5% of the eastern floating material comes within 7 NM, compared with about 0.001% at B26. Pool the seeds and cross 13 fixes, four matching methods and three windages. If a quarter of such opportunities would yield a recorded discovery, all 156 combinations keep the eastern lead. At one half, seven reverse it. This cannot tell us what floated or whether anyone would have seen it.

## Reproduce

Prepare [NIGHT](NIGHT.md) and [PRIORITY](PRIORITY.md), including the held-out data and ocean matcher. Use the same environment and ignored sources directory. ZIPs of active stations change, so the hash list checks parsed records through 2015. The reports write higher precision than the eight significant digits in the tables here. Separate processes may split the seed ranges with the first and count options.

```sh
python3 soundings.py
python3 profile_check.py
python3 crosswind.py --csv sources/vertical.csv
python3 local_check.py --csv sources/local_check.csv
python3 profile_run.py
python3 profile_report.py --csv sources/profiles.csv
python3 altitude.py --ocean
python3 altitude.py
python3 altitude_report.py --csv sources/altitude.csv
python3 credit.py --paired --lock E16 --csv sources/credit16.csv
```
