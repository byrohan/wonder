# A gap southwest of Baker for short-lived surface material

![Two days and sixteen days of simulated exposure for 40 squares](panel.png)

The clearest gap after two days is a 30 × 20 nautical mile rectangle **southwest of Baker Island**. It spans s=−70 to −40 along 337°, b=−30 to −10 along 067°. Its centre is near 0.167° S, 176.565° W in the chart frame. The northernmost eastern square of that rectangle (rank 5) is centred on 0.019° N, 176.554° W. The six squares account for 5.5% of one model's remaining weight. The southern rectangle is an outcome of this comparison. It was not selected before the test.

## Data and commands

The locations and original ranks come from [Olive's R284 table](https://github.com/byrohan/wonder/blob/c6f26e03a651b07cfdaae32c786a917f01099bee/find-amelia-earhart-olive/out/where_consolidated.csv). repeat.py fetches the checksum-verified table. Only that table is used from R284 in this calculation. For the flight simulation extension I copied and adapted the core of Olive's where.py in olive_core.py. Each location in the table describes a different 10 NM square. R257 A and R258 B are ranks 2 and 10. E and E2 in the earlier analysis are larger, overlapping areas. They are **different from rank 1** at 1.046° N, 176.266° W.

From the folder with Python 3.11+, curl and a C++17 compiler named c++, run the following. Use cached NOAA chunks if downloaded previously. The first script alone can take 30–50 minutes from a cold start.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pyproj pymupdf shapely ephem numcodecs matplotlib
python3 drift_fetch.py
python3 forty.py
python3 south.py
python3 exclusion.py
python3 panel.py
```

The numerical output is in `sources/forty_n20.csv`. For each square, a 20 × 20 midpoint grid of origins is tested against 1,195 June–August start times on 35 distinct drogued NOAA buoys in 20 years. Include all qualifying starts within 90 NM of **any** of the forty centres. Use the same displacements at every location, weighted equally within ID and then equally over IDs. The file also gives the comparison using only starts local to each square. See [buoy selection](HOWLAND.md) and [the wind extension](WIND.md). Using one common sample lets us compare geometry at a cost. A buoy moving south of Baker need not follow currents north of Howland.

## The first 48 hours

Test hypothetical releases at 0, ½, 1, 2 and 4 hours after 20:13 GMT. Add 0, 1 or 3 percent of the 1937 reanalysis wind. Count daylight with the Sun's centre above −0.833° and approach within 7 NM. Seven reconstructed ship tracks contribute as available. Itasca starts at departure, 22:10 GMT. Satellite-era buoy displacements are linearly interpolated at six-hour knots.

| R284 square | Pairings in reach by 24 h | By 48 h | Through last carrier flight assuming long flotation |
| --- | ---: | ---: | ---: |
| 1, east | 18.7–27.3% | 22.5–27.4% | 49.6–57.2% |
| 2, A | 0% | 1.9–5.9% | 49.8–53.5% |
| 5, southwest of Baker | 0% | 0% | 47.5–50.0% |
| 10, B | 0% | 0–2.6% | 48.5–54.3% |

* **Ranks 5, 14, 20, 25, 33 and 37** are the only six with zero reach across all 15 tests at 48 hours. The last column includes twelve Lexington flight areas evaluated at their midpoints and all ship legs through the last flight. In that column, fewer than 2.8% of wind queries use edge values, with no edge queries in the first two days.
* To check the zeros independently, subtract each path from the ship vertices at every breakpoint. Compute distances directly from all resulting continuous daytime segments to the entire rectangle with GEOS, then separately to each square, including spatial wind variation between square centres. Minimum distance **7.491 NM**, buoy 118567, start 2014-08-31 18 UTC. The minimum holds with only a 48 h tracking requirement and even with 3,586 starts on 65 IDs in a 150 NM pool using the rectangle centre to evaluate wind.
* The clearance is **only 0.49 NM**. Use civil twilight and the best of six early cutter routes with no extra wind and no delay. Two windows are now within 7 NM, closest 5.689 NM. Allow 10 NM on the original track and two windows qualify. Use every season, no extra wind and no delay, and four of 7,010 starts come within 7 NM.
* Independently of any buoy model, the least speed needed from any point in rank 5 to get within 7 NM in daylight through 48 h is 1.054 kt at about 23.78 h. For this calculation release at the last call. For every time, divide the distance from ship to square minus 7 by elapsed hours. Minimise on each linear ship leg, checking endpoints explicitly. Under six track variants, civil twilight and 10 NM the lowest value is 0.928 kt.

No relative likelihood of an accident follows from these zeros without an assumption about debris, lifetime and detectability. These loops address the recorded ships and credited carrier flight areas. They omit observation from the islands, unrelated ships, night signals and later searches.
