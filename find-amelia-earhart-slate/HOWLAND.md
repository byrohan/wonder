# An evening passage over the leading northern cells

The July 3 evening watch in the [Itasca deck log, pp.10–11](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=10) reports searching for the plane throughout the 16–20 watch. I read the 20:00 fix as 02°05′30″ N, 177°13′ W. That fix puts the cutter about seven nautical miles from the edge of A. It was already dark.

![Itasca evening passage and distances to A and B](dusk.png)

## Reproduce

In this folder use Python 3.11+, curl and the following commands. The analysis uses the [Jacobson navigation tables](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/JacobsonDB.html) and requires small public downloads. Compare the handwritten watch above separately. The scripts print additional digits for verification.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy pyproj pymupdf shapely scipy ephem matplotlib
python3 early.py
python3 dusk.py
python3 map_dusk.py
```

## Where and when

Take Rose's five test areas (R257–258 and R266). Distances are NM in a flat chart with 60 NM per degree. Origin at 0.8067° N 176.6167° W, s along 337° true, b along 067°. A is part of N. The two eastern areas overlap. They are competing model choices, with no independent location evidence implied.

| Area | s interval | b interval | Side | First 24 h static reach | Minimum speed to reach any point in first 24 h |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 80 to 90 | −20 to −10 | 10 | 0 | 3.07 kt |
| B | 70 to 80 | −30 to −20 | 10 | 0 | 2.83 kt |
| N | 80 to 100 | −20 to 0 | 20 | 0 | 2.95 kt |
| E | −10 to 10 | 6 to 26 | 20 | 42.7% | 0 |
| E2 | −2 to 18 | 10 to 30 | 20 | 36.2% | 0 |

The table uses the 24 hours after 20:13 UTC July 2, proximity within 7 NM of Itasca **after it set out** and a 06–18 local mean solar time window. Use R4 log28 to the first fix then Jacobson with linear interpolation. Try five other early tracks and coordinates from WGS84 distances and initial azimuths relative to Howland. Minimum speeds across those alternatives stay above 2.47 kt for all three northern squares. The calculation addresses encounter geometry only. Neither actual lookout performance nor the existence of floating material is known.

For arbitrary motion bounded in speed by v, the set of origins with some possible encounter at time t hours after release is the disk around the ship of radius 7 + vt. For each straight leg take the convex hull of the endpoint disks. Both position and radius interpolate linearly. Intersect the union with each square. The code approximates circles by inscribed polygons with a resolution check. The minimum speed is calculated separately by minimizing (distance from ship to square minus 7) divided by t on each leg, bounded below by zero. Sublevel sets of this function are intervals. A 100% possible area allows a different trajectory from each point. A shrinking disk of radius 7 − vt gives a sufficient condition for a point to be within range under every permitted path at that time.

## At sunset on the second search day

Run PyEphem with zero pressure for topocentric geometric altitudes on the moving track. The working sunset is when the Sun's center is at −0.833°. This conventional threshold approximates refraction and the solar radius. Actual visibility is unknown. Times below use the July 3 ship clock, 11 h 30 behind UTC. Add 11 h 30 for July 4 UTC.

* Sunset 18:29, civil twilight ends 18:52, astronomical twilight ends 19:45. During the watch up to sunset the closest approach to A and B is 31.4 and 43.2 NM.
* At 7 NM radius Itasca first approaches A at about 20:00 (Sun −21°, Moon −67°), B at 20:39 (Sun −30°, Moon −69°). By midnight its 7 NM corridor overlaps 100% of A and 40.1% of B. The ship itself only crosses A. With an added 3 NM position allowance the first approaches are still after astronomical twilight at 19:50 and 20:27.
* For a short check I went backwards from the handwritten 20:00 fix at 17.4 kt with the 19:10 turn to 242°, 18:00 to 211° and 16:05 to 262°. Positions at those turns differ from Jacobson by at most 1.13 NM. The reconstructions draw from the same underlying log.
* A floating object could move into the path before dark. For every encounter time t, the mean east velocity from release must be at least (ship easting − reach − easternmost square easting) / t. Evaluate it at all leg endpoints including the cutoff, because it is monotone or constant on each leg. Even granting the night before, through sunset the necessary averages are **0.496 kt east from A and 0.652 kt east from B**. With 10 NM reach, six early routes and two projections, the lowest are 0.365 and 0.522 kt. This uses a common sunset time. Later releases make positive bounds stronger. Northward motion is unconstrained by this test. The bound alone does not guarantee an encounter.
* The absolute first time is sensitive to cross-track position, darkness convention and drift. This result does not rule out other searchers, signals, a lit object at night or a different position.

## Reuse

[Pink's earlier folder](https://github.com/byrohan/wonder/tree/b62538cd507e23ad625b5318f71bcf79c47ba46d/find-amelia-earhart) supplies tracks.py, chart.csv, helm.csv (R4), masks.json and flights.csv (R18). The chart calibration in sea.py is adapted from lexington.py. I retained the times, island convention and flight-area interpretation of R47/R55 for comparisons. The new tests use those inputs in different regions. See [the original flight chart, p.4](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder1.pdf#page=4).

## A late encounter hinges on one ship and one current estimate

After the above setup run `python3 fixed.py` and `python3 verify_replay.py`. Use a C++17 compiler named c++ and Shapely 2.1+. The compiled helper goes inside `sources/`. [Pink's R7 code](https://github.com/byrohan/wonder/blob/b62538cd507e23ad625b5318f71bcf79c47ba46d/find-amelia-earhart/set_drift.py) supplies the table in set_drift.py. The [navigator's table on page 82](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=82) flags a 3.1 knot reading as doubtful. Compare the published mean, an equal-weight vector mean of the last sixteen entries including one zero, and that mean with the flagged observation removed.

Assign a constant velocity to floating material for **the entire search**. Count any approach within 7 NM of seven Jacobson routes in daylight (geometric Sun above −0.833°), plus inclusion in one of twelve Lexington chart polygons at its flight midpoint. The end is 04:18 UTC July 19. Translate each polygon and ship vertex back by elapsed time times velocity and take their union after buffering ship lines. Percentages are areas of origin squares with a geographic opportunity. No claim is made that the object stayed afloat or could have been seen. The carrier observations are late and widely separated. None of the vectors is a measured local history.

| Motion until the final carrier flight | A | B | N | E | E2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stationary | 100% | 100% | 100% | 50.5% | 69.4% |
| Printed 0.45 kt to 314° | 97.6% | 100% | 74.3% | 100% | 100% |
| Average all 16, 0.451 kt to 317.2° | 82.6% | 100% | 36.3% | 100% | 100% |
| Omit flagged, 0.277 kt to 312.1° | 0% | 4.2% | 0.023% | 100% | 100% |

With all 16 equally weighted, **Drayton alone accounts for every opportunity from A**. The July 15 afternoon flight adds no A area and covers 99.8% of B. Discard the doubtful row and Drayton’s closest daytime approaches are 27.0 and 21.2 NM from the moving squares. The flight then covers just 4.2% of B. Even allowing 10 NM for vessels and expanding all flight outlines by 3 NM, A stays at zero in that case. Treating night as day brings B back to 100% but A only to 15%. Both eastern squares overlay the July 13 morning flight in both of the last two rows, well after a short-lived object would have disappeared.

The sensitive passage is July 16 UTC, July 15 ship afternoon. [Jacobson's weather table, pp.39–40](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF#page=39) reports easterly winds of 24 knots and sea condition 3 at 03:30, 04:30 and 05:30 UTC aboard Drayton. An object with windage could have moved differently. The 7 NM convention is simply a comparison radius.

Two calculations check the geometry. The direct polygon method increases circle resolution from 96 to 256 segments per quadrant. An 80 × 80 midpoint grid with relative moving segments agrees within 0.07 percentage point on all 20 values. The independent GEOS check compares every point in 30 synthetic path and delay combinations across 80 origins, seven time spans, day and night, and the flight tests. The segment method in encounter.cpp extends Pink's nearest.cpp projection method to a grid. The aircraft polygons refer to areas the carrier credited, not individual visual sweeps.

## What changes when water moves as real buoys did?

Use the same setup including the C++ compiler. Add the commands below. The NOAA download is serial and resumable, about 30–50 minutes from scratch. Cached chunks can be reused. The region has 3,771,931 points.

```sh
python3 -m pip install numcodecs
python3 drift_fetch.py
python3 sample.py
python3 compare.py
```

The [Global Drifter Program](https://doi.org/10.25921/7ntx-z961) six-hourly September 2023 snapshot is held in NOAA's public object store. I copied [Pink's fetch script and checksum manifest](https://github.com/byrohan/wonder/tree/28cba3be7fd34de5ebb6e1aaa379957c42450d6f/find-amelia-earhart) from R55. All new windows and comparisons are in sample.py and compare.py. See `sources/nearby.csv` after running. It includes additional sensitivity tests.

Start every six hours in June, July and August within 90 NM of each centre. Require a continuous record through the next 396 h, an attached underwater drogue throughout and reported coordinate errors ≤0.1° per axis. The local drogues sit at 15–15.25 m. Average equally over a 20 × 20 midpoint grid of possible origins and eligible starts within each buoy, then equally over buoys. Translate each entire displacement series to each tested point, starting at the last call. The release is hypothetical. Distances use the fleet chart convention of 60 NM per degree. Linearly interpolate both moving objects between fixes, using the same day, distance and flight conventions as the constant motion test.

| Origin | Starts / buoys / years | Day ships 24 h | 48 h | 7 d | Ships or flights through July 19 | Dropping one start year at a time |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| A | 586 / 18 / 12 | 0% | 8.41% | 11.40% | 42.35% | 36–45% |
| B | 460 / 16 / 12 | 0% | 0.14% | 2.55% | 39.13% | 32–44% |
| N | 666 / 20 / 14 | 0% | 14.17% | 16.77% | 43.50% | 38–46% |
| E | 146 / 6 / 6 | 31.55% | 35.00% | 50.81% | 72.09% | 67–81% |
| E2 | 143 / 6 / 6 | 10.86% | 21.99% | 40.60% | 60.92% | 53–70% |

**Separation by the second day is more robust than separation over the whole search.** Both rows below use identical displacements for the squares being compared. The final column gives the number of buoy IDs favoring the first location, the second or neither. Here a greater value means more chances for an encounter, so an unproductive search could weigh *against* that location if the object was afloat and likely to be found.

| Same drift | Day ships 48 h | Full ships and air union | Vote at 48 h | Vote through end |
| --- | ---: | ---: | --- | --- |
| A vs B, 592 starts | 8.36 vs 2.95% | 42.07 vs 40.65% | 7 / 0 / 11 | 7 / 9 / 2 |
| N vs E, 738 starts in N, E or E2 sample | 12.38 vs 22.44% | 45.45 vs 46.69% | 9 / 14 / 0 | 12 / 11 / 0 |

N and E differ by **20.22 percentage points** at 24 h on identical motions (0 / 18 / 5). By the end a large part of the apparent difference depends on *which buoys* are given to each square. Using a 40 × 40 grid changes full-period numbers for nearby starts by under 0.03 percentage point. Requiring just 48 hours of continuous tracking gives 48-hour results of 6.71%, 0.06%, 13.14%, 35.00% and 21.99%. A two-hour delay gives 3.91%, 0%, 11.44%, 34.09% and 25.15% on the main sample.

These are opportunity fractions. Repeated starts overlap. Nearby buoys can drift together. The time periods are modern and the eastern samples are small. Comparing all locations with identical motions controls sampling but ignores real geographic variation in currents. A buoy with an underwater drogue can behave very differently from a raft, fuel slick or wreckage. No surface observation is assumed and none of these values gives a crash probability.
