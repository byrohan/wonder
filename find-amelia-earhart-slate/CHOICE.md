# Which areas hold up when the flight model changes?

**Southwest of Baker** is the most consistent single area across the 27 tested variants that allow a full correction for forecast wind or model the remaining drift directly after correction. Allow partial and zero correction as well, and a different compromise wins **northwest of Howland**. Both sets of numbers describe a decision problem under assumptions. There is no new position measurement of the aircraft.

## The question

Suppose we could check only one square 20 nautical miles on each side. For a given model, divide its simulated mass inside that square by the mass in the *best* square for that model. A ratio of 0.8 means the candidate gets 80% of what that model could put in any single square. Choose the location that maximizes the **lowest** ratio across models. This gives every model veto power without assigning probabilities to the models. An extreme assumption can drive the result. Contrast the choice with maximizing the worst absolute mass and maximizing the mean mass. All masses are after the modeled filters and before any adjustment for subsequent surface search.

Repeat for two or three disjoint equal squares against each model's own best set of the same size. The sets are optimized jointly from scratch each time. A one-square location need not reappear. The objective does not include cost of transit between areas, survey conditions, bottom relief, safety or the availability of vessels.

## Single-area results

Use s along 337°, b along 067°, 60 NM per degree, origin 0.8067° N 176.6167° W. Coordinates are approximate chart centres. The square sides follow the two axes. The column headed “relative” is a performance ratio. Only the mass column gives a fraction of simulated outcomes.

| Assumptions | Side NM | s, b | Chart centre | Worst / median relative | Mass range across cases |
| --- | ---: | --- | --- | ---: | ---: |
| 27 with compensation | 20 | −48, −20 | 0.060° S 176.611° W | 52.0 / 97.2% | 2.24–5.79% |
| 27 with compensation | 10 | −43, −19 | 0.023° N 176.628° W | 55.8 / 97.7% | 0.63–1.81% |
| All 31 | 20 | 74, −27 | 1.766° N 177.513° W | 27.4 / 72.7% | 1.29–4.45% |
| All 31 | 10 | 69, −26 | 1.696° N 177.465° W | 27.0 / 71.9% | 0.35–1.23% |

* **The southern choice is a small group of overlapping windows.** Across the 27, the 37 centres within 5% of the maximum minimum ratio for 20 NM sides all lie in s −51 to −46, b −24 to −16. With 10 NM sides, 25 centres qualify in s −49 to −42, b −21 to −16. These bounds describe competing *centres*. They do not delimit the aircraft's position. For each side, dropping one case at a time gives the identical winner in 26/27 tests. The exception drops an assumed −10′ offset. Its removal moves the 20 NM choice to (−47, −17).
* **Allowing uncorrected headings changes the answer.** In all 31, the corresponding 17 centres for a 20 NM square are in s 70–79, b −28 to −27. The worst case at the chosen centre is the timed heading-only model. This is west and south of the [northwest depth gap](SEABED.md) at (88, −12). On the 22 timed models alone, dropping only heading-only moves the 20 NM choice from (74, −27) back to (−48, −23). The northwest winner is a compromise between differing model peaks.
* **Objective matters too.** Maximizing minimum absolute mass gives (−48, −22) for 27 and (74, −27) for 31. Maximizing the unweighted mean of mass gives (−47, −20) and (−47, −21) respectively. These means count correlated settings equally, including multiple variants of the same flight model.
* **All three main regions survive in the compensated comparison.** For 27 cases at 20 NM, two squares centre on (−47, −19) and (3, 17), worst ratio 59.36%, containing 3.71–9.55%. Three centre on (−46, −21), (8, 22) and (77, −16), worst ratio 65.24%, containing 5.63–13.38%. Even combined, the bulk of simulated weight remains outside. For 31 cases, two move to (−48, −20) and (57, −39), worst ratio 34.33%. Three move to (−47, −24), (−9, 14), (11, −51), worst ratio 39.27%.

## Inputs and checks

Use all 22 [timed-turn cases](DAWN.md), the [pooled 256 runs](REPEATS.md) and all eight [compact paired fuel cases](PAIRED.md). For the 27-case comparison remove the timed half-correction and heading-only cases, and the compact partial and heading-only cases. The rest range over 1935 sight errors, normal errors, signed offsets, 18:15–18:45 sights, alternatives for missed calls, visibility, radio range limits, weather, fuel burn, a chart mask and its removal. Several share the same assumptions. The cases vary one factor at a time in most comparisons. They cannot span all combinations or alternatives to the sea-loss theory.

The full grid contains 79,781 centres for 20 NM and 85,701 for 10 NM in a 380 × 240 NM rectangle, with locations spaced one NM apart. Preserve model weight outside this rectangle in the mass denominator. Use an integral image per model. Split rectangular sets of possible centres recursively into halves. A sum of within-rectangle maxima for each model bounds every choice of one centre from each rectangle. Use the minimum over models as an upper bound and prune if it cannot improve the incumbent. Prune pairs whose maximum possible separation is smaller than a side on both axes. Allow touching edges.

The C++ search agrees with independent Python enumeration on 36 small random and tied grids. An independent sweep of separating cuts agrees on all per-model maxima at both scales for up to three squares. Three disjoint squares have a pair of disjoint projections on at least one axis for each pair of squares. At least two pairs share the same separating axis, so a cut on it can separate a single from a pair. With the 22 timed cases split on six simulation seeds vs the other six, both halves independently choose (74, −27). The first half’s three-square plan evaluated on the second achieves 39.79% vs 40.18% if selected on the second half. The split tests simulation noise only. It reuses the same physical assumptions, historical records and fixed sequence of weather-day indices.

## Run

From this directory with Python 3.11+, curl and a C++17 compiler. The full calculation downloads several small public sources and keeps several GB of intermediate results locally. The analysis commands reuse caches from the linked analyses. The checks expect all seven comparison groups, both sizes and all three counts from the command shown.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow pyproj pymupdf shapely
python3 repeat.py --count 256
python3 pairflight.py --runs 12
python3 sight.py --count 12
python3 bundle.py --archive --cases correct dawn train test prior broad all
python3 pack_check.py
```
