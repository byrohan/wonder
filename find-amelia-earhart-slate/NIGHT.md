# Was 157° a fresh Sun line?

The direction reported by Earhart is consistent with an **earlier** Sun line advanced using estimated progress. It fits very poorly as a newly calculated local Sun line at the last call if the plane was close to Howland. The test constrains a particular reading of the radio message. It cannot choose which way the plane flew.

## What the record says

On July 7 the San Francisco Division relayed an expectation, based on consultations, that a fix before dawn would be used to correct the course toward the destination. Near the end of the estimated run the navigator might take a line of position. See the [message at 0752 GMT in the Jacobson transcription](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG9.PDF#page=81) and [message 8006, printed page 84 in the Thompson papers](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=85). These are versions of the same item. They supply an itinerary to test. We have no observation log establishing those sights.

### A timing test

For a local tangent to a Sun circle of equal altitude, subtract 90° from 157° to get a morning Sun azimuth of 67° true. Allow a half degree of rounding. At each time, find the smallest WGS84 distance from Howland at which the azimuth can fit. Search the boundary of an expanding disc and check the result on a dense radial mesh. The minimum is zero when Howland itself fits. Times below use July 2, 1937 GMT and the [usual radio chronology](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/finalflight3.html).

| Time | Sun azimuth at Howland | Range of azimuths on circle of radius 87 NM | Minimum distance for the reported direction |
| --- | ---: | ---: | ---: |
| 18:15 | 66.92° | 66.77–67.07° | 0 NM |
| 18:45 | 66.53° | 66.20–66.85° | 0 NM |
| 19:12 | 65.85° | 65.35–66.34° | 115.9 NM |
| 19:28 | 65.27° | 64.67–65.87° | 179.8 NM |
| 20:13 | 62.84° | 61.90–63.76° | 346.5 NM |

If the plane was within 87 NM at the three loud calls, give it up to 180 knots over ground in between and beforehand. At time t use the nearest call's time difference times 180 plus 87 for an upper bound on distance. The numerical deadline for the local tangent matching within 0.5° is about **19:08**. Increasing the allowed error to 1° moves that deadline to 19:26 and 2° to 19:58. Even with a tolerance of 2°, the 20:13 minimum is 205 NM. Using a 100 NM range cap, two minutes of timing slack and 200 kt moves the half-degree result to 19:11. The seconds in the code only describe numerical precision.

A planned bearing, a direction computed at an assumed position, a rounded or mistranscribed number, an earlier sight, chart conventions or a weak range inference could all break the inference. Even a reliable early line can be many miles from its later dead-reckoned position. The test does **not** locate the plane 346 NM away. Sun directions agree with Skyfield and [JPL DE421](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de421.bsp) to within 0.00007° in 36 cross-checks at three elevations.

## Predawn fix and turn experiment

The geometry of the sights matters more than the number of bodies. On a reference approach reaching Howland at 19:00 with 122 kt east and 23 kt north, a Jupiter sight at 17:06 and Venus at 17:12 give lines only 5.45° apart. Without a prior, equal independent sight errors would be amplified by a factor of 14.9 along the 337° axis. Substitute Achernar for Jupiter and the angle is 87.25°, multiplier 1.00. This is geometry in a clear sky. We cannot tell whether a body was identified, the horizon usable or conditions clear. Checks against DE421 on 288 positions, times and bodies give maximum altitude and azimuth discrepancies under 0.014 arcminutes for Sun, Moon, Venus and Jupiter.

* Retain the earlier [speed, fuel and weather inputs](PAIRED.md) and [timed Sun line](DAWN.md). The possible earlier sighting of Ontario or a steamer, time of a navigation reset at 11–14 GMT, and winds from an earlier part of the approach affect the path. Estimate actual and navigated position separately. Before daybreak, add a running fix with the earlier sight advanced by estimated displacement to the last sight. Solve the two-coordinate linear least squares problem with an isotropic 40 NM dead-reckoning prior, or 150 NM for the weak-prior cases. Use one fresh error per body. Set the course for the estimated destination, optionally 30 NM off along the line. The control omits this extra fix.
* At 18:15 let one Sun observation replace the estimated coordinate normal to the line. Advance the estimate at the forecast velocity and keep turns from 18:42 through 19:18. Exclude observations starting past the estimated line and flights unable to last through 20:13. The main error law draws the eleven [Weems group magnitudes](DAWN.md) with random signs. It is a proxy from a different flight. The fine alternative uses independent 5′ normal errors throughout.
* Fly the actual course with weather until the estimated turn. Bank at 20° to start the first leg, use exact arcs for motion through the air and integrate the weather at midpoints. Alternate the turn sense after the first leg with random initial handedness. Keep the speed and fuel schedule unchanged during turns. For a straight leg, default to full forecast correction, equal initial direction chances, gamma shape four and a per-flight mean of 15–45 minutes. Other choices include a first leg toward the estimated island, fixed starts, widening searches and local wind estimates. These choices test sensitivity. No heading log was recovered.
* Use the [radio and visibility assumptions](REPEATS.md), with the 87 NM cap and relative distance screen. For Howland, compare the **best** viewing opportunity across all visits, using a 20 NM outer radius in the favorable half-plane and 10 NM elsewhere, with tapering probability. The earlier control uses closest approach and the original 20 and 8 NM limits. Apply the Baker visibility screen, missed-call weights and nominal 90% discount on the [illustrated search area](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg). This last convention has major consequences.
* Normalize within each of 12 seeds × five forecasts × two chart points × two ship hypotheses. The tested forecasts after the switch are ENE at 15, 18 or 20 kt, E by N at 20 and E at 20. Average equally. Draws share simulated weather and aircraft histories, often across hundreds of comparisons. Counts of models are never counts of independent witnesses.

### Results at a fixed scale

Maximize surviving simulation weight in a 20 × 20 NM square on a 2 NM lattice. As elsewhere in this folder s points toward 337° true, b toward 067°, from Howland at 0.8067° N 176.6167° W, with 60 NM per degree. The coordinate pairs are square centres. Totals include off-grid weight. There is substantial overlap across nearby windows.

| Change from no extra fix, empirical errors, normal turns | s, b | Share in best square |
| --- | ---: | ---: |
| Main control | −48, −26 | 3.240% |
| Earlier visibility rule and instantaneous turns | −48, −22 | 3.972% |
| New visibility rule and instantaneous turns | −48, −24 | 3.858% |
| Jupiter and Venus | −48, −24 | 3.264% |
| Achernar and Venus | −48, −26 | 3.703% |
| Deneb, Achernar and Venus | −48, −24 | 3.831% |
| Achernar and Venus, aim 30 NM north along the line | 16, 22 | 3.020% |
| Fine sights, no extra fix | 88, −16 | 4.638% |
| North first | 76, −26 | 3.483% |
| South first | −48, −26 | 3.751% |
| First leg toward estimated Howland | 76, −26 | 3.408% |
| Local wind with 3 kt error | 12, 22 | 3.517% |
| Hold headings of 157° and 337° without wind correction | 8, −58 | 4.073% |

The southern peak survives many plausible changes in the predawn sky. Choosing which way to search or how to correct for wind can move it by more than 100 NM. The 560 rows of [night.csv](night.csv) also give the earlier fixed comparison squares NW, east, Baker, the new peaks at two resolutions, the grid fraction, turn and range diagnostics, conditional passage fractions and effective weight counts. Fractions there are on 0–1 scale. The first three fixed squares still use (88, −12), (14, 22) and (−48, −20). For one-reversal flights the map can omit a large part of the tails. Use the broader map of the circling experiment for that question.

### Checks and reproduction

The running-fix solver matched 3,225 separate matrix solutions within 4 × 10⁻¹³ NM. Constant-turn cases match analytic arcs to 10⁻¹² NM. For 3,168 matched intercepts, zero-bank trajectories agree with the earlier kernel to better than 10⁻¹² NM. Refining 2-minute straights and 12° arc steps to one minute and 3° changed tested endpoints by at most 0.0033 NM, and ranges or closest distances by at most 0.0111 NM. These checks address numerical error. The dominant uncertainties concern assumptions. Against the previous flight calculation the ENE 18 control differs by up to 399 NM on extreme, rejected approaches, but at most 0.035 NM among 22,171 selected intercepts. The post-turn weather lookup clips at its boundaries, including 24 GMT. The clip fraction is recorded in the table.

Use Python 3.11+, a C++17 compiler and curl. From this directory run the commands below. All outputs under sources are local caches. Use a fresh cache when changing the model. To reduce runtime use one seed in both count arguments. The files in this directory provide the flight and wind functions, with the earlier contributions credited in [PAIRED.md](PAIRED.md).

```sh
python3 -m pip install numpy scipy pillow pyproj pymupdf ephem skyfield shapely
python3 predawn.py
python3 sunclock.py
python3 verify_sky.py
python3 course_run.py --count 12
python3 skyreport.py --count 12 --csv sources/night/full.csv
```
