# Testing an eastern strip and smaller areas

**The east is more stable as a long strip than as a single small square.** One 40 × 10 NM strip beats a preselected square of equal area in all 45 pooled regional steering comparisons on fresh simulations. With the shape fixed, the best lateral offset still depends on the assumed wind correction. The 157°/337° direction gives no measured offset from Howland.

## Select the shape on one set of flights

Use [FOCUS](FOCUS.md), [LADDER](LADDER.md) and [ENDTIME](ENDTIME.md). Split the seed blocks in half **within each study**. Optimize on the first half, then use the chosen positions on the other half. Compare a square parallel to s and b, a north-up square, a disc and 2:1 and 4:1 rectangles with either long axis. All shapes in this table have 400 square NM. For each case, divide its share by its own best share using any of the seven shapes. Choose the location and shape with the highest minimum ratio. The last column evaluates this ratio again on the second half.

| Cases and shape | Centre (s, b) | Held-out weight range | Median | Minimum ratio |
| --- | --- | ---: | ---: | ---: |
| 9 regional forecast cases, square parallel to s and b | (16, 28) | 3.32–4.21% | 3.73% | 93.02% |
| Same 9, preferred 40 × 10 NM | (18, 28) | 3.40–4.36% | 3.87% | 95.92% |
| 45 including steering changes, square parallel to s and b | (4, 20) | 2.61–4.58% | 3.91% | 59.98% |
| Same 45, preferred 40 × 10 NM | (6, 20) | 2.84–5.38% | 4.43% | 68.39% |

For the 45 cases, maximizing the minimum absolute weight instead also selects the strip at **1.0290° N, 176.3489° W**. For the nine forecast cases the absolute criterion selects (10, 24). These comparisons use 2 NM grids, integrating the part of each cell inside a shape. Assume uniform density within a cell. See [shape scores](plans-shapes.csv) for both goals, both areas and the limiting flight case. Group `steady` uses nine forecast and fix combinations. `adjusted` adds steering changes, including re-estimation of drift and further Sun observations. `observed` adds routes with parallel runs or fixed leg lengths. These are hypothetical routes.

## Test fixed boundaries on 18,467,424 more approach rows

Using seeds 172–187, count simulated endpoints **directly**, including those close to each edge. For the 45 regional cases the earlier strip at (6, 20) captures 2.91–5.49%, median 4.49%, against 2.67–4.57%, median 3.96%, for the square at (4, 20). The strip leads in 690 of 720 case-by-seed comparisons and 220 of 225 case-by-forecast comparisons. It beats G2 in 42 pooled cases and B26 in 41. Those models share their input draws, so the counts are descriptive.

* Rotate the (6, 20) strip by either 3° and the median changes by under 0.02 percentage points. Move its centre by 3 NM across the line and the median falls to 3.79% or 4.07%. Individual cases can prefer these alternatives.
* With forecast correction alone, (18, 28) holds 3.50–4.37% versus 3.38–4.27% for the square at (16, 28). That strip leads in 119 of 144 seed comparisons and 43 of 45 forecast comparisons.
* Keep the simulated upper wind error through descent and the (6, 20) strip beats G2 only 125 times in 336 seed comparisons. Allowing deliberate sideways steps can move the peak much further. See [LADDER](LADDER.md).

The [raw comparisons](strips.csv) call these two strips `adaptive` and `constant`, after the families used to select them. Their shapes stay fixed. `winsAlt` and `winsSteady` use their respective squares as controls. `winsG` and `winsB` compare the first strip to the two western alternatives. The suffixes M3, P3, M10 and P10 are rotations. SW and NE shift b by −3 and +3 NM. [Forecast breakdown](strips-forecasts.csv). The [cross-study strip](SCALE.md) at (13, 24) came later and was **not** part of this prospective retest.

## Can one shrink the cross-study choice?

Use the same 150 related scenarios as [SCALE](SCALE.md). Choose a square by its worst ratio to the best **square of that size** anywhere in each case. Allow integer centre coordinates. The smaller areas are optimized separately. Their centres move along the strip as the boundaries change.

| Side | Restriction | Centre (s, b) | Weight across cases | Minimum ratio |
| --- | --- | --- | ---: | ---: |
| 10 NM | Free | (21, 23) | 0.81–1.25% | 83.14% |
| 10 NM | Inside the strip | (22, 24) | 0.83–1.19% | 79.17% |
| 8 NM | Either | (18, 23) | 0.54–0.81% | 81.42% |
| 6 NM | Either | (27, 23) | 0.29–0.45% | 79.47% |
| 4 NM | Either | (27, 23) | 0.12–0.20% | 75.13% |

The 10 NM square inside the strip lies at **1.3005° N, 176.3918° W**. NOAA's [depth inventory](COVERAGE26.md) colours 17.45% of it. In two separate halves of the 45-case steering comparison with the original survey adjustment it falls to just 38.79% and 38.74% of the corresponding best square in the weakest case. The preferred unrestricted 10 NM centre in those halves moves to (15, 19) and (15, 18). Coordinates to four digits are for finding the boundaries again. The data do not locate an aircraft that precisely.

[Small-area results](nested.csv). The pooled study uses related flight maps. In `split` rows optimize on the named half and evaluate on the other. In `joint` rows apply the cross-study location to the indicated evaluation set. The pooled selection already used information from these halves, so only the split choices test within-study selection out of sample.

## Two or three squares

Choose all 20 NM squares together with no overlap, normalizing by each case's best packing of that many squares. The 45-case pair at (18, 26) and (88, −16) assigns one square to each of the east and northwest. It holds 5.40–7.82% on the test half and 5.46–7.80% on the fresh unbinned flights. Three squares at (−4, 24), (88, −18) and (16, 24) hold 8.21–12.43% on the test half. Add parallel runs and the best three-square compromise on the first half holds only 3.38–11.46% on the other. [Square scores](plans-squares.csv) and [estimates allowing many fragments](SPREAD.md).

## Reproduce

Use the inputs and environments for [FOCUS](FOCUS.md), [LADDER](LADDER.md), [ENDTIME](ENDTIME.md) and [SCALE](SCALE.md). The square and convolution tests compare independent calculations. The strip simulation checks four fixed controls against the earlier counting code. The results with prior survey assumptions use the noncommercial data credited in [TERRAIN](TERRAIN.md).

```sh
python3 plans.py --test
python3 plans.py --out sources/plans
python3 strips.py --small --n 4000
for first in 172 176 180 184; do python3 strips.py --first "$first" --count 4; done
python3 strips.py --out sources/strips
python3 nested.py --out sources/nested
```

## What if the eastern strip is already selected?

The second area depends on which flight assumptions we want to cover. For a **simple continuation** of the [cross-study corridor](SCALE.md), extending it another 40 NM on 337° gives an 80 × 10 NM rectangle holding **6.20–7.78%** of the modeled endings across the 150 scenarios. Even doubling the area leaves over 92% of the modeled weight outside. Its two halves are centred at (13, 24) and (53, 24). The extended rectangle runs from −7 to 73 NM on s and from 19 to 29 NM on b.

Hold the original 40 × 10 fixed. For each map find the largest **additional** share in any disjoint 20 × 20, 40 × 10 or 10 × 40 rectangle. Normalize each pair's total by the sum of that map's first and best additional shares. Then select the second area with the strongest minimum ratio. This compares all second choices with the first held fixed. Another experiment above selects two squares simultaneously.

| Second area | Weight in both | Minimum fraction of the best total with the first area fixed |
| --- | ---: | ---: |
| Optimized strip at (55, 23) | 6.12–7.73% | 85.74% |
| Straight continuation toward 337° at (53, 24) | 6.20–7.78% | 85.64% |
| Straight continuation toward 157° at (−27, 24) | 6.10–7.89% | 81.90% |
| Northwest square at (83, −13) | 5.47–8.93% | 65.08% |

Optimizing only the additional share relative to each case's best increment selects (54, 23). Optimizing its minimum absolute value selects (53, 25). The three choices are close to extending the strip north. **This agreement disappears when the assumed flying changes.** The same combined criterion applied to Olive alone adds a northwest square at (85, −13). On the 45 steering cases with the original survey treatment it adds a southern strip at (−27, 19). With the 21 persistent-error variants included it adds a northwest square at (89, −18). These are reasons to look for records of the final flight direction before expanding the area.

[All second-region tests](second.csv). Use the [SCALE](SCALE.md) inputs. The script checks the rectangle sums against direct cell counts, verifies disjointness and verifies each straight pair against one 80 NM rectangle. Centres use a 1 NM grid with at least 20 NM of room in each direction. All results are scenario comparisons on existing grids.

```sh
python3 second_region.py --out sources/second
```
