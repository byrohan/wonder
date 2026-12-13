# Which way did the plane turn first?

The **first search direction** can undo the apparent agreement on a search region. In a full forecast correction case with sign-balanced 1935 sight errors, start toward 337° and the 20 NM peak moves northwest of Howland. Start instead toward 157° and the peak moves southwest of Baker. The comparison of the fixed NW and Baker areas reverses in **each of 12 seeds**. This identifies a question for the historical record. The flight simulations cannot tell us which turn happened.

## Reproduce

In this folder, use Python 3.11+, curl and a C++17 compiler. The first experiment needs the [dawn positions and forecasts](DAWN.md). They can be regenerated directly by steering.py. All positions below are in the same s, b chart as before, with s toward 337°, b toward 067°. G = (88, −12), E = (14, 22), S = (−48, −20). Each comparison square has a side of 20 nautical miles. Values are shares of the modeled weight. The aircraft is assumed to remain at sea on a search until fuel exhaustion.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow shapely pyproj pymupdf
python3 steering.py
python3 controls.py
```

## Steering choices

Cross each of three trial sight laws with 35 policies. Retain the same approach, fuel, weather and turn draws for each comparison. Vary the airspeed component across the line to offset a fraction of the forecast wind. In an alternative experiment, 0, 10, 30 or 60 minutes after the first turn, measure the actual local wind component once with independent 0, 3 or 6 kt normal error. Use this to hold a new airspeed component until exhaustion. This cannot recover displacement that already occurred before that reading. The same correction applies in both directions of travel. The steady unobserved discrepancy in the winds makes one measurement more useful than it would be in rapidly changing weather. The measurement is hypothetical.

| Sign-balanced 1935 sight cases | Best s, b | Best mass | G | E | S |
| --- | --- | ---: | ---: | ---: | ---: |
| No compensation | 14, −53 | 4.71% | 0.51% | 0.002% | 0.57% |
| Half forecast | 14, −44 | 4.89% | 1.58% | 0.50% | 2.05% |
| 70% of forecast | 61, −34 | 4.42% | 2.36% | 1.34% | 3.24% |
| 75% of forecast | −47, −29 | 4.30% | 2.46% | 1.58% | 3.50% |
| Full forecast | −47, −23 | 4.01% | 3.22% | 2.88% | 3.91% |
| 120% of forecast | 14, 24 | 3.48% | 2.96% | 3.39% | 3.12% |
| Local reading immediately, 3 kt SD | 15, 23 | 4.00% | 3.86% | 3.99% | 3.72% |
| Local after 10 min, 3 kt SD | −48, −19 | 4.66% | 4.13% | 3.44% | 4.65% |
| Local after 30 min, 3 kt SD | −47, −21 | 5.22% | 3.94% | 3.02% | 5.18% |
| Local after 60 min, 3 kt SD | −48, −22 | 5.09% | 3.84% | 3.16% | 5.04% |
| Full forecast, north first | 89, −13 | 4.05% | 4.01% | 3.04% | 3.14% |
| Full forecast, south first | −48, −23 | 4.54% | 2.60% | 2.71% | 4.46% |

* At 5′ sight SD the same directional change moves G vs S from 7.72 vs 4.61% to 5.07 vs 6.74%. Retain the signed 1935 data instead and eastern windows lead either way. With sign-balanced errors shorten the individual gamma leg times by 30% or lengthen by 50%, the peak stays south. Force exactly 15 minutes per leg and the peak is (61, 22). Force 45 minutes and it is (−47, −22). Perfectly regular legs are extreme synchronization tests.
* Repeating [the worst relative performance test](CHOICE.md) across all three sight laws with 75–100% compensation in 5% steps gives (−48, −23). The worst ratio is 81.8% and the absolute mass ranges 2.86–6.96%. Expand the lower limit to 50%, adding 50, 60, 65 and 70%, and the choice shifts to (−47, −27), worst ratio 65.15%. Add 40%, 25% and zero and it shifts to (64, −31), worst ratio 34.64%. Across the 36 local wind cases it is (88, −13), but **two separate clusters** come within 5% of its worst ratio. Across all 105 cases even the best compromise achieves just 11.77% of the best in its weakest case.
* These comparisons cannot identify actual direction or gain. All use no turn radius, the 87 NM radio ceiling, shared fuel model and hypothetical grey area detection. The calculation checks all 105 policies in all twelve seeds and compares unmodified flights against the earlier kernel. Seed splits use different random approaches and leg plans, while sharing the weather library and the fixed sequence of residual-day indices.
