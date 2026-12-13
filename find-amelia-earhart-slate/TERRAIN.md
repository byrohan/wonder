# How much ocean is still in play?

If the plane stayed near Howland searching until fuel ran out, even the most productive 800 square NM can hold surprisingly little of the model weight. The estimates below are a way of comparing archives to review. The surveys and navigation assumptions do not justify a probability of finding the Electra.

## How small could a shortlist be?

Take the 13 held-out [flight cases](PRIORITY.md) under each of two [wind choices](WEATHER.md), giving 26 cases. Use a 90% detection assumption for gray on the [Nauticos graphic](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg). Do not require square or even connected search areas. On the 2 NM grid give each cell a decision variable between zero and one. Minimize the area subject to taking a specified mass in **every** case, or maximize the minimum mass under an area constraint. Mass within each cell is uniform for this calculation.

| Target across all 26 | Minimum fractional area, square NM | Area rounding all fractions up | Range for individual cases using whole cells |
| --- | ---: | ---: | ---: |
| 10% | 1,270 | 1,300 | 1,000–1,152 |
| 25% | 3,598 | 3,628 | 2,976–3,396 |
| 50% | 8,903 | 8,932 | 7,624–8,588 |
| 75% | 18,066 | 18,088 | 15,764–17,572 |

* At 50%, the rounded pooled plan has 28 separate pieces by edge connectivity. Fit on the first six seeds and round up to 8,928 square NM. The minimum coverage drops to 49.56% on the last six. Reverse this test and it is 49.47%.
* With **400 square NM**, the best minimum is 3.37%, and with 800 it is 6.52%. These are optimistic limits under those particular grids. Requiring one square gives 2.58% at (88, −16). Asking for two disjoint squares and maximizing the worst fraction of each case's own optimum gives (−48, −22) and (16, 24), 5.68–6.64% combined. Positions use s toward 337° and b toward 067° from Howland in NM, with the sides parallel to those directions.
* Include the same cases before applying any survey filter and the pooled 50% minimum grows to 9,980 square NM. The objective says nothing about operational access, bottom slope, gaps, currents or cost.
* [Linear program](allocation.py) with dual bounds, small enumeration checks and [square optimizer](coverage.py). See [pooled free](pooled-free.csv), [pooled squares](pooled-squares.csv), [split free](allocation-free.csv), [split squares](allocation-squares.csv), [reversed free](reverse-free.csv) and [reversed squares](reverse-squares.csv). The field `individual_min` is mass for a fixed budget and area for a fixed mass.

## What if sonar effectiveness changes with the seabed?

I adapted Olive's [seabed method and published data](https://github.com/byrohan/wonder/blob/b34ea2fe212b9bc41251ae252e9f777474be358e/find-amelia-earhart-olive/where_final.py), R373 and R376 on [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). This reproduces the composite calculation **using** their target insertion results. I did not redo the raw insertion experiment. See [MOSAICS](MOSAICS.md) for the survey attribution and terms. Waitt, Rissolo and Dessner, MGDS [314108](https://doi.org/10.1594/IEDA/314108) and [314653](https://doi.org/10.1594/IEDA/314653), and SJ0901/02. Derived sonar measurements are for noncommercial research and shared under [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/).

1. Use Olive's native grid. Apply 95% detection on well-imaged smooth ground scaled by relative synthetic target recovery at each measured roughness. Assign 40% to poor range, 80% to unknown and 90% to any additional fraction on the gray chart. Test whole and partial targets, several echo strengths and false alarm rates. Recovered all seven published integrated detection fractions within rounding, and all seven areas holding half the remaining mass exactly. The central case for Olive's pooled arrival model gives 34.717% and 5,604 square NM.
2. Map these scenarios onto the rotated grid by polygon intersections. Assume uniform densities within cells. Preserve outside weight. Apply the update to each of our 26 pre-survey distributions after pooling their normalized strata. The central detection assumption removes on average 22.37% for the persistent wind and 20.87% for the revised wind. On Olive's distribution the best 20 NM square is (14, 22) at 4.41%. Under the revised wind, (16, 24) has mean weight 3.51%. Under persistent wind, (−48, −26) has 3.39%. The [1 NM check](terrain1.csv) agrees with the [2 NM comparison](terrain.csv) at these fixed squares within 0.01 percentage point in the means.
3. Across 27 distributions and seven sonar scenarios, maximize the worst ratio to each case's own optimum with the same number of disjoint 20 NM squares. All choices use the 2 NM grid. The 189 combinations share data and assumptions. They are sensitivity tests.

| Squares | Centres | Weight range | Minimum fraction of the matched optimum |
| ---: | --- | ---: | ---: |
| 1 | (88, −16) | 2.42–4.24% | 67.78% |
| 2 | (−48, −22) and (16, 24) | 5.37–8.68% | 81.08% |
| 3 | (−48, −26), (−6, 20) and (14, 22) | 7.77–12.59% | 82.54% |

The two-square choice is near **0.073° S, 176.642° W** southwest of Baker and **1.208° N, 176.353° W** northeast of Howland. The one-square choice at **2.053° N, 177.435° W** is a compromise. It need not be the first choice of any individual model. In the independent [chart support calculation](PRIORITY.md), none of the E16 or B26 square overlaps a nonblank Waitt pixel. This cannot exclude other surveys.

## Why the earlier survey boundaries matter

Varying credit for water **on the chart but outside Waitt** changes the comparison more than switching among the seven planted shapes and echo settings. Replace the common 90% assumption by a group of 0%, 30%, 60%, 90% under the central seabed model. The two-square compromise moves to (10, 20) and (72, −20), or east and northwest. Add a case with no survey effect to the 0% and 90% alternatives and the two choices are (60, −22) and (14, 20).

In a separate [1 NM point-coverage test](credit16.csv) with low winds tied to surface and upper readings, E16 holds at least 98.29% of each optimum with the 90% chart assumption. With 90% detection only inside the actual Waitt mosaic the minimum falls to 78.42% and the average map peaks at (51, −17). Use [the analytical threshold method](PRIORITY.md), pooling normalized pre-survey strata, holding the Waitt rate at 90% and solving for all 79,781 competing centres. The additional effective detection in chart-only water needed for E16 to reach 95% across all 13 models is 18.13%. To reach 98% requires 42.60%. None of these calculations measures real detection success. Access to georeferenced tracks, gaps and review quality for the other surveys would materially change what we could conclude.

## Reproduce

Finish [WEATHER](WEATHER.md) and its dependencies. The transfer also needs Shapely 2 and SciPy. Hashes pin the public inputs from Olive. The scripts never import or run those remote programs.

```sh
python3 allocation.py --out sources/allocation
python3 allocation.py --reverse --out sources/reverse
python3 allocation.py --pool --out sources/pooled
python3 terrain.py --check
python3 terrain.py --csv sources/terrain.csv
python3 terrain.py --step 1 --csv sources/terrain1.csv
```
