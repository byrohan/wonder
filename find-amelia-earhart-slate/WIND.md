# Floating material in a wind

This experiment follows [the paired buoy comparison](HOWLAND.md). Keep the initial locations, observation times and seven-ship search convention, including Itasca only from 22:10 UTC when it set out. Add 0 to 3% of 10 m winds to the velocity of a buoy drogued near 15 m. This is an imposed differential motion to test sensitivity. No floating object was reported at the test locations and there is no measured leeway coefficient for such an object.

## Reproduce

Use the environment from HOWLAND.md, including numcodecs and a C++17 compiler. Run `python3 drift_fetch.py` once, then `python3 windage.py`. The result is in `sources/windage.csv`. The script reads [NOAA-CIRES-DOE 20CRv3](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html) from NOAA PSL using reanalysis.py and winds.sha256 copied from [Pink's folder](https://github.com/byrohan/wonder/tree/b62538cd507e23ad625b5318f71bcf79c47ba46d/find-amelia-earhart).

* For the grid method, evaluate the wind at the translated square centre plus the accumulated offset by a three-hour midpoint scheme. Rotate the additional drift by 0 or ±20° relative to downwind. The main calculation stays inside the weather grid for the first 48 hours. Over the full run, up to 2.1% of evaluations use the nearest boundary, so treat late results with caution. One-hour steps check the 3% downwind case.
* For the ship method, interpolate hourly wind vectors linearly in time on the cutter's track and integrate them exactly between six-hour displacement knots. Apply the same wind history to all locations. This substitutes a moving weather station, sometimes far away. The underlying ship entries are Beaufort force observations. See [Jacobson's weather tables, PDF pp.7–11](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF#page=7), [the field definitions](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WXEXPLAN.PDF#page=2) and the [Itasca scale and original watch, pp.2 and 10](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=2). Force 2 and 3 correspond to 11.3 and 15.6 kt in this log. The transcription uses 11 and 16 kt.

## Where the wind histories disagree

The 48 hourly ship reports following the final call give mean wind components of 8.2 kt west and 5.1 kt north. At the same times and estimated cutter positions the reanalysis gives 10.9 west and 1.3 north. Hold the departure proxy one mile west of Howland until Itasca leaves. The original deck page dated July 3 gives WSW force 2 at 23:00 and WSW force 3 at 24:00. These two hours, July 4 at 10:30 and 11:30 UTC, have the largest vector discrepancies. At the latter time the implied wind blows about 14.8 kt east, while the grid estimate is 10.6 kt west. A single ship’s report in passing showers is a weak guide to winds elsewhere.

## Geographic reach in the first two days

Percentages use the same paired displacement histories across N/E/E2 and separately across A/B. Count a daytime approach within 7 NM of any of the ships by each deadline. A, B and N show zero in the first 24 h in all runs here.

| Added velocity | E at 24 h | A at 48 h | B | N | E | E2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| None | 20.22 | 8.36 | 2.95 | 12.38 | 22.44 | 19.53 |
| 1% grid wind | 22.10 | 3.92 | 0.57 | 9.52 | 24.18 | 20.59 |
| 2% grid wind | 23.97 | 2.06 | 0.00 | 7.42 | 26.24 | 22.13 |
| 3% grid wind | 25.68 | 2.31 | 0.01 | 6.23 | 28.49 | 24.15 |
| 3% ship wind | 23.69 | 5.47 | 0.37 | 7.71 | 27.23 | 22.44 |

Under 3% downwind, using the cutter's history adds 11.8 NM west and 7.3 NM north over 48 hours. Using grid winds around N adds about 15.5 NM west and 2.0 NM north. At 3% with all three angles the grid method gives E 23.77–26.27% on day one. If material stayed afloat, the corresponding range of ship and flight reach through the last flight is 55.5–61.3% for E against 39.6–49.9% for N. All simulations interpolate total displacement linearly between six-hour knots. Modern water motion, uncertain windage, travel between wind observations and changing sea conditions limit the interpretation.
