# Did drift close the gaps in the Lexington air search?

The July 1937 searchers deliberately left some water unsearched. The legend of the [original chart, p.4](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder1.pdf#page=4) credits drift into later areas. The [carrier report, pp.87–88](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf#page=87) says the last two days largely compensated for the rain losses. What motion would make that work?

**It can work, but direction and speed matter together.** A sustained 1.175 kt toward 310° carries nearly all of three test regions into later flight areas in this model. At the navigator's regional mean of 0.45 kt toward 314°, only about 54% of the eastern gap, 22% of the July 14 squall and 81% of the July 15 squall enter those areas. Due west at 1 kt works for the eastern gap but misses most of the July 15 squall. The mean describes the ship's observations, not the motion of a raft. There is no evidence an object started in any of these regions.

![Three unsearched regions and the share moving into later flight areas under three velocity scenarios](lexington.png)

### Run the study

With Python 3.10+ in this folder, run the following. To review the scans separately, run `python3 fetch.py maps navy`. The computations themselves run offline after package installation.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 lexington.py
python3 gaps.py
python3 drift_limit.py
python3 check_lex.py
python3 draw_lex.py
```

For a denser direction and speed scan use `python3 gaps.py --grid out/grid.csv --step 0.5`. This takes several minutes. Each of the 36,873 rows tests a heading at 0.5° intervals from 240° to 360° and a speed from 0.1 to 2 kt at 0.0125 kt intervals. The bound below uses a separate subdivision algorithm with **all** directions.

### What is measured

The calculation tracks uniform area within each drawn gap starting at the midpoint of the relevant flight. For each later flight, move its boundary back by the hypothetical target displacement between the two times. Take the union of the resulting polygons, intersect with the gap and divide the overlap by the gap area. Each release location counts at most once. The resulting percentage describes positions in a chart, without probabilities for the aircraft location, survival, seeing an object or an actual aircraft pass.

* A is the narrow hatched strip just west of the July 13 morning outline. Its upper and lower limits follow the first and last visible hatch strokes. The reference is July 13 at 08:27 ship time. At the printed current, moving the reference to 14:12 changes 54.15% to 47.95%.
* B and C are the two labelled rain intrusions in the western edges of the July 14 afternoon and July 15 morning outlines. Their open sides are closed by short lines between the adjoining edge endpoints. The later diagonal on July 18 crosses the July 15 intrusion. I continued the earlier dashed edge under the later outline. The chart does not specify exact squall outlines or times.
* See [the current arithmetic](CURRENT.md) for the full 16-row mean, its doubtful entry, the alternate mean, and why the printed and reconstructed means differ. A regional current cannot be presumed spatially uniform across these sites. On p.58 the Navy planning document discusses northwest at 0.75 kt and west at 1.5 kt. The plot on p.4 also shows wind, which could add leeway to floating objects. In `gaps.py` additive speeds along 300° are illustrative, without calibrating any object. A 2% increment from 15 kt raises the eastern figure to about 91%.

### How strong must a single drift be?

I chose **90% of each of the two rain gaps** as an explicit, testable criterion. It is not a number the Navy gave for recovery of these two particular notches. The calculation allows every direction, imposes the same constant velocity at both sites and fixes both source epochs at their respective flight midpoints.

| Later search timing | No common speed up to this value works | Example that works |
|---|---:|---:|
| Each flight at midpoint | 0.94 kt | 0.95 kt toward 307.5° |
| Each point may count at any instant in a flight window | 0.90 kt | 0.925 kt toward 307.5° |
| Require presence for a whole later window per point | 0.94 kt also ruled out by midpoint test | 0.975 kt toward 307.5° |

At 0.95 kt toward 307.5°, the midpoint test gives 90.44% and 91.25%. At 1.175 kt toward 310°, the whole-window figures are 94.95% and 99.01%. These are sufficient scenarios, not unique velocities or estimates of historical current. **The narrow speed brackets describe numerical geometry conditional on the tracing.** A few NM matter greatly for the smaller rain notches. If release times may also vary across their flights and later flight boundaries expand 3 NM in all directions, the algorithm still excludes speeds through 0.70 kt. This sensitivity test does not vary the original shape of either rain notch.

The inner and outer sets in `gaps.py` address timing. The outer set sweeps the flight polygon backward along a line segment, adding the parallelograms swept out by each edge. The inner set subtracts the sweep of its complement within a sufficiently large local box, so concavities are preserved. A point that stays inside one chart boundary throughout the relevant flight is in the inner set. Being inside for even a moment suffices for the outer set. Neither model describes individual plane tracks.

`drift_limit.py` tests polar velocity cells. For each cell, enclose the possible velocity errors from its centre by a disk whose radius is the greatest distance to a corner. Squared distance increases with angular separation over these cells and is convex in speed. Sweep the polygon for the central velocity, then expand by an axis-aligned square of half-width equal to velocity error times maximum elapsed hours, plus any specified margin. This encloses every displacement in the cell. If either gap has under 90% in this enlarged union, reject the entire cell. Otherwise subdivide. A successful exclusion means every cell was rejected. A depth limit would report unresolved. This uses floating-point planar geometry, not a formal exact-arithmetic proof.

### Different question, the July 16 estimate

The cutter supplied a four-corner estimate for a floating target at noon on July 16 ([pp.69–70](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf#page=69)). Those vertices in degrees (east, north) are (179.5, 2), (178.25, 5), (175.75, 5), (177, 2). The quadrilateral spans 27,000 square NM in the chart convention. Overlap with the rough July 16 rectangle in the text is 83.33%. Tracing the two actual July 16 envelopes gives **73.29%** for stationary points. That grows to **79.25% through July 17** and **95.10% through July 18**. Precise contemporaneous coverage and cumulative overlap answer different questions. With the seven drift cases in `scenarios()`, the cumulative midpoint overlap by July 18 is 94.5–97.9%. Positions are advanced or reversed relative to noon, including the morning flight before the dispatch. A high overlap cannot establish a successful visual search, and neither the polygon nor the dispatch is an observed location.

### Source and scale checks

* Use the colour sheet on p.4 of RG 181 search charts folder 1. Render the page to width 6000 pixels, then take a 2000 × 1810 crop from (2080,1490) measured from top left. `masks.json` contains my picks in this crop. The thick boundaries are the flight limits. The thin and dashed ship tracks are not flight limits. I extended earlier lines behind overlaps using the short broken lines visible on the scan. For ambiguous corners the drawn polygon is a working interpretation.
* `lexington.py` fits east and north components separately to visible graticule strokes at the margins, 18 per component, relative to (0°, 180°), positive east and north. Each degree is 60 NM. The chart fit has root mean square residuals 0.31 NM east and 0.52 NM north, before allowance for line width, navigation or search errors. The rectangular projection ignores the small change in longitude scale over 2°S–6°N.
* `flights.csv` takes operational windows from Navy report pp.67–72. I used reported starts and returns, not an assertion that the whole interval was spent scouting. July 13 morning uses the designated start, and its short afternoon flight uses last landing. Relative times are on one ship clock. July 13 launch conditions and timing are less secure than those of later flights.
* The twelve traced flight areas sum to 148,657 square NM before overlap, 1.9% below the 151,556 sum in the report on p.73. Daily differences range from −5.85% to +0.44%. Their geographic union is about 126,364 square NM. Repeated passes, approximated contours and rain account for different concepts of area. The numbers do not demonstrate any error in the official accounting.
* `check_lex.py` advances gridded points directly into the flight outlines with a separate containment algorithm. It checks timing bounds, tests a concave synthetic gap and compares twenty overlap estimates within 0.15 percentage point. This checks arithmetic, leaving source interpretation open to review.
