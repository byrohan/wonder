# If an aircraft disappeared without a trace, how much does the search change the ranking?

**The answer depends on what floated.** For one day of flotation, the eastern window has a sizeable disadvantage in the 1937 surface search. In Olive’s flight model the eastern window leads before that test. The northwest gap overtakes it only if there was a substantial chance of recovering a clue at close range. Two days can shift the lead to a third window near Baker.

## Combine the two replays

Use the [256 flight sets](REPEATS.md) with individual endpoints and exhaustion times. The starting distribution already accounts for radio silence, glare and the published sonar chart. Test every model position inside a 33,600 sq NM rectangle in the local chart frame, s from −130 to 150 and b from −60 to 60. This includes 96.99% of the model weight. Rankings here compare windows entirely inside that grid. We leave the remaining 3.01% unresolved and report fractions of the original total without renormalizing.

For each 1 NM cell and 15 release times spaced half an hour from 20:13 UTC to seven hours later, apply the [same 35 drogued buoys](FORTY.md), 1,195 overlapping displacements, plus 0%, 1% or 3% windage. The wind follows each moving 10 NM tile centre. Weight the search fractions at the cell containing each flight endpoint, interpolating between the two adjacent release times. The sensitivity grid includes 3 NM, 7 NM and 10 NM ship radii. Count daylight from geometric Sun above −0.833°. Late tests include Lexington flight areas as before.

Define q as a common, hypothetical chance of a visible sign *and* its detection given geographic opportunity. For every window subtract q times its exposed weight. If no material ever surfaced, q is zero. Each line in crossover.py gives the values of q where a new 20 × 20 NM square becomes best. It checks all integer-NM centres across the grid, finding successive intersections of the linear scores. q is a way to test a negative result. Real detectability could vary by vessel, object type, day, sea state and observer.

| Time afloat | Ship radius | Windage | When a northwestern square overtakes the eastern leaders | When a southern square takes over |
| --- | ---: | ---: | ---: | ---: |
| 24 h | 3 NM | 0% | 81.2% | never |
| 24 h | 7 NM | 0% | 23.8% | never |
| 24 h | 10 NM | 0% | 13.2% | never |
| 48 h | 7 NM | 0% | 16.9% | 24.7% |
| 48 h | 7 NM | 1% | 14.7% | 32.8% |
| 48 h | 7 NM | 3% | 12.0% | 51.1% |

The northwest centre is s88 b−12. The southern centre is s−47 b−20. The eastern optimum moves slightly from s13 b22 as q rises. If nights are counted equally with days, the 48 h, 7 NM, 0% comparison goes straight from east to south at 12.9%. Changing the flight model to [paired fuel with 18 NM spread](PAIRED.md) makes s−47 b−21 the leader even without surface search information. That model has 91.37% of its weight inside this domain.

## Numerical and selection checks

* For the **fixed** eastern s14 b22 vs northwest s88 b−12 comparison, using 24 h, 7 NM and zero added motion, the weights before surface search are 4.522% and 4.405%. About 12.46% vs under 0.01% of each is in reach. They trade places at q=20.69%. Other nearby eastern windows can still lead after those two tie.
* Halve both mesh sizes, using 0.5 NM cells and 15-minute release knots, and compute wind for each whole 20 NM window. The fixed comparison gives 12.43% versus 0.001% exposure, q=20.74%. Leaving out one buoy start year at a time shifts it to 18.96–23.17%. Northwest against s16 b22 crosses at 23.83% (21.79–26.76%). At 48 h the refined northwest versus southern s−47 b−20 transition is 24.73%, ranging from 22.61 to 48.75% if one year is removed. The reported ratios in fine.py are algebraic intersections. Values above one do not represent feasible probabilities.
* Test the aggregation independently against forty.py on its 40 initially published candidates. For uniform weights on 1 NM cells the largest discrepancy is 0.421 percentage point. At the same 20 × 20 resolution of both methods, the difference is below 0.0001 point.
* The smaller A square has 0.0% in reach on day one and 5.3% through day two under the nominal zero-windage comparison. The larger northwest window has a tiny positive fraction on day one in the refined check. The near-zero estimates depend on sample, lighting and radius. These calculations do not establish that any wreck or flotsam was at any tested location.

## Reproduction

Run in this directory with Python 3.11 or later, curl and a C++17 compiler named c++. Use a single copy of the downloads and calculations from the previous studies. Cold reproduction involves bulk NOAA buoy downloads and several long local runs. The fixed input checksums are in this folder.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow pyproj pymupdf shapely ephem numcodecs
python3 drift_fetch.py
python3 repeat.py --count 256
python3 forty.py
python3 exposure.py
python3 exposure.py --grid 20 --only40
python3 exposure_check.py
python3 exposure_check.py --grid 20
python3 linkpaths.py --count 256
python3 linkpaths.py --count 256 --grid 20 --only40
python3 crossover.py
python3 fine.py
```

To check the paired comparison after PAIRED.md, use `python3 linkpaths.py --model paired --count 12` and `python3 crossover.py --model paired --count 12`. Other available model names are narrow, high, low, partial, heading, forecast and noon.
