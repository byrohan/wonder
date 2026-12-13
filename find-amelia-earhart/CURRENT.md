# One doubtful observation has the largest influence on Lexington's current estimate

The navigator's table reports a vector average of **0.45 knots toward 314° true**. Its own footnote singles out a 3.1-knot northwest set at 1°N, 176½°E as doubtful, likely due to a dead-reckoning error. Dropping that observation reduces the magnitude of the equal-weight mean by about **39%**. Under ordinary rounding, that reduced list cannot yield the printed mean.

Read the [NARA RG 38 copy, p.76](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf#page=76) and the [clearer RG 181 copy, p.82](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=82). They are copies of one table. Both show the flagged entry, the same bearings and the same summary. For the scans run `python3 fetch.py navy nav2`. To reproduce the arithmetic offline run `python3 set_drift.py` with Python 3.10+ and no packages.

| Equal-weight reconstruction | Speed (kt) | Set (° true) | Conservative maximum from rounding (kt) |
|---|---:|---:|---:|
| Final 16 rows, “None” treated as zero | 0.45117 | 317.18 | 0.50919 |
| Omit the flagged row | 0.27713 | 312.10 | 0.33388 |
| Omit both the flagged row and “None” | 0.29693 | 312.10 | 0.35416 |
| Replace the flagged row with the preceding 17th observation | 0.25160 | 309.99 | 0.30804 |

### Why the difference matters

That one deletion changes the vector by 0.17684 kt, the largest leave-one-out change of the 16. The next is 0.13862 kt for the 2.0 kt reading at 051°. Were the first difference sustained for two weeks, it would separate two ideal tracers by 59.4 nautical miles. That distance illustrates sensitivity only. The table samples several days and locations, after the disappearance. A regional mean is not a track, a life raft would also respond to wind and waves, and neither current estimate can locate the airplane.

The footnote matters even if the printed bearing came from higher-precision data. The result is evidence that the flagged observation mattered to the reported value **if** the calculation was an equal-weight average of the final rows. It cannot prove what the original calculator did. There may have been different inputs, time weights or graphical averaging.

### Two checks on rounding

Each velocity is represented as speed times the unit vector (cos θ, sin θ) in north, east order. If speeds round to 0.1 kt and headings round to 1°, the vector error per row is at most 0.05 + 2s sin(0.25°) kt, with s the printed speed. The first term covers radial error, the second the chord for a half-degree turn. Average those bounds and add to the length of the mean. The upper bounds without the suspect datum are far below even 0.445 kt. This assumes rounding only. It is not an observation-error model.

For all 16 rows the printed speed is reproduced after rounding, but the direction differs by 3.18°. Keeping the printed directions fixed, can sub-0.05 kt changes yield 0.45 at 314° exactly? Yes. The script finds a set of changes of magnitude at most 0.047832 kt, verifies that every input still rounds back and checks both output components. The calculation minimises the largest speed change. It projects the required change onto normals to each course. For a chosen normal, the maximum attainable projection is the permitted change times the sum of the absolute projected unit vectors. This gives a lower bound on the required change. The script constructs a feasible solution matching the strongest bound. Feasibility says nothing about the likelihood of this particular combination.
