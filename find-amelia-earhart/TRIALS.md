# Replaying measured ocean motion against the 1937 search

The search gap in [R47](FLEET.md) depends on a narrow set of velocities. For a hypothetical release 131 nautical miles toward 337° from Howland, all of those velocities miss. With the same generous geometric test, **51% of a set of modern buoy trajectories have a search opportunity**, after equal weighting by buoy. This demonstrates sensitivity to drift. It gives no probability that anyone would have seen anything in 1937.

![Overlap with ship and flight search corridors as we vary the start along and across the reported line](trials.png)

### Reproduce

From this folder with Python 3.10 or later, curl and a C++17 compiler. The initial [NOAA GDP download](BUOYS.md) is about 1 GB and takes roughly half an hour here. The script caches it. Seven small public ship navigation tables are fetched separately. Set `GDP_ROOT` or `OCEAN_ROOT` to reuse existing buoy or ship caches.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt 'shapely>=2.1' scipy pymupdf numcodecs
python3 drift_fetch.py
mkdir -p out
c++ -std=c++17 -O3 -shared -fPIC nearest.cpp -o out/nearest.so
python3 fleet_trials.py
python3 fleet_summary.py
python3 fleet_paired.py
```

For just the default no-compiler comparison at 131 NM, use `python3 fleet_trials.py --slow --axis 131` after the download. For the full grid, run the following with the environment active. Allow tens of minutes for this part.

```sh
sh grid_motion.sh
sh fleet_grid.sh
python3 fleet_summary.py --grid
```

### What counts

* Take the [same seven tracks, 12 flights, projection and clock as R47](FLEET.md). Start at 20:13 GMT on July 2 and follow the same translated trajectory through the July 18 afternoon return at 04:18 GMT July 19. The study does not include every observer or aircraft. There is no evidence placing floating wreckage at any trial point.
* Take each six-hour start within 90 NM of the hypothetical origin in the September 2023 NOAA GDP archive. Require the [same continuity and error rules as R35](BUOYS.md) over all 67 data points including the fix just after the final flight, with drogues attached throughout. Translate each complete displacement from its observed origin to the test point. Interpolate linearly. No splicing or additional motion in the main test. These instruments track water about 15 m deep. Debris or a raft can behave very differently.
* R35 selected one closest start **before** quality control, over a much shorter time. Here we use **all qualifying starts** and average first within each buoy, then across buoys. The closest variant takes the nearest qualifying start for each ID, breaking ties by earliest time. Successive windows overlap extensively. Neither starts nor buoy IDs should be treated as independent weather draws.
* Daylight is 06:00–18:00 local mean solar time on the moving ship. The nominal test is proximity within 7 NM to any included vessel by day **or** presence inside a charted polygon at a flight midpoint. More generous variants include darkness, increase the radii and allow any instant in each flight window. The strict case requires approach within 3 NM by day or containment for a whole flight window. Neither geographic criterion is a probability of detection.

### At the 131 NM example

| Sampling | IDs | Starts | Strict | Day and midpoint | All hours and midpoint | Wider ships and any flight time | Same margins as R47 |
|---|---:|---:|---:|---:|---:|---:|---:|
| June–August, ID balanced | 23 | 1,004 | 20.2% | 30.2% | 41.0% | 50.4% | 51.1% |
| June–August, closest | 23 | 23 | 17.4% | 17.4% | 39.1% | 56.5% | 56.5% |
| All months, ID balanced | 77 | 3,572 | 29.3% | 35.3% | 42.6% | 50.5% | 51.1% |
| All months, closest | 77 | 77 | 28.6% | 32.5% | 39.0% | 51.9% | 51.9% |

The last two columns use all hours and 10 NM ship radii, 17 NM for Swan. The last column also allows 3 NM around each flight polygon. It is produced separately by `fleet_paired.py`. The seasonal subset occurs inside the all-month sample. The similar final values are not independent confirmations.

The June–August starts span 14 years. Under the daylight and midpoint criterion, 9 buoys have no qualifying overlap, 13 have some and one has overlap at every start. Ignoring ID weights gives 34.4%. Dropping one year of starts and recomputing weights gives a range of 23.7–33.1%. Daytime ships contribute 21.2%, flights 16.0%, and both together on the same path 7.0%. Subtract the overlap to obtain 30.2%. Only 1.2% come near the early Itasca route before the July 3 turn. Later ship approaches without an early or flight opportunity add 13.0 percentage points. Using the full R47 margins, **21 of 23 IDs** give at least one qualifying path.

### Sensitivity to the assumed origin

* Holding the same 1,004 modern displacement records fixed and moving the release point along the 337° line gives 52.6% at 90 NM, 41.5% at 110, 30.2% at 131, 30.1% at 143 and 24.6% at 160. These use the daylight and midpoint criterion. The falloff extends outside the previously defined interval. Transplanting distant tracks tests geometry only.
* In the main grid reselect the sample each time. June–August, 131 NM, varying just the selection radius between 60, 90 and 120 NM gives 23.9–30.2%. Also move the origin sideways by 0, ±11 or ±20 NM along 067° and the range becomes 16.1–30.2%. Add a constant velocity of 0 to 0.6 kt by 0.1 kt toward 270°, 285°, 300°, 315° or 330° and the range is 7.7–58.6%. The extrema describe the grid only.
* The separate early cutter and later flight test in `moving_line.py` uses the original R4 log reconstruction and daylight convention for Itasca. At +130 NM, the early route alone reaches 1.3% of the balanced summer sample, and adding the later Lexington flights brings this to 17.5%. The seven-track calculation with Jacobson positions gives 29.4%. At +30 NM, shifted 11 NM toward 247°, the three figures are 23.0%, 76.2% and 74.4%. This illustrates why the static result for a shifted line in R33 need not hold for returning drifters. There are only seven IDs for this last example. The two route and clock conventions can also disagree, so the difference does not isolate the effect of extra ships.

### Numerical checks

Split each ship leg at observed times, buoy knots and local daylight boundaries. For every relative segment take the minimum distance to the origin by projecting onto the segment with clipping. A separate path uses GEOS distances to relative linestrings. Compare 120 synthetic paths, then the first three paths from each sampled cohort. The pure GEOS run for +131 NM agrees for all 20 rows of the default table. Check nested opportunity fractions and every matching flight result across 76,260 pairs of rows from the two grids. The seven-ship grid has 79,980 rows including 131 and 143 NM. These are numerical tests of a common chart interpretation.
