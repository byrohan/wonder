# What if they stepped sideways between runs?

The [December 2026 Nauticos interview](https://www.popularmechanics.com/science/a74493023/amelia-earhart-old-radio-search/) prompted a test of parallel search tracks. The [last message](https://www.archives.gov/files/college-park/highlights/6210268-2016-002-ac.jpg) does not give a spacing or which side of the line they would try. Those details can separate the preferred 20 NM squares by **106 NM**. That uncertainty matters more here than the precise wind transfer.

## How I flew the patterns

* Use [the timed approach and descent](ISLAND.md), with the island and cutter, fitted or persistent wind error. Cross with three predawn fixes including the no-extra-fix control. Use the speed-linked fuel duration. Across seeds 128–143 there are 18,460,548 dependent approach rows. Routes share the same underlying flights.
* Work on a chart with s toward 337° and b toward 067° from Howland. For each flight choose a half-length uniformly between 20 and 50 NM. Fly first toward the estimated island along s and reverse at the programmed limits on either side of estimated Howland. Account for 20° bank throughout, correcting for forecast wind on each straight. Start measuring lateral spacing just after the inbound turn. A positive step moves toward 067°, a negative one toward 247°.
* Try 8 and 16 NM spacings both ways. For a control make a short banked turn with no programmed step. That control can drift and has different reversal times from [FOCUS](FOCUS.md). Add four variants for the no-extra-fix case, starting 12 NM steps on reversals after 19:30 UTC or centring the endpoints along s about the initial turn with random first direction.
* `basic` uses [the ordinary radio and visibility cuts and terrain adjustment](TERRAIN.md). Add the [hypothetical ranges](CLOCKS.md) at 19:30 and 20:13 and require a straight search run during the last transmission for `radio`. In `heading` the course on that segment must additionally be within 10° of the line. The extra tests are applied after weighting the parent in each forecast, chart and ship case.

## Compare like-sized areas

For each family pick one square maximizing the minimum fraction of any member's optimum. The last column repeats the selection on only the first eight seeds and evaluates that choice on the other eight. Fractions in the final column are relative to the best available share in each held-out case.

| With both range conditions and straight run | Cases | Centre (s, b) | Share | Worst relative score on holdout |
| --- | ---: | --- | ---: | ---: |
| No programmed step | 9 | (18, 32) | 9.75–13.85% | 83.84% |
| Step toward 067° | 18 | (12, 56) | 5.19–9.60% | 62.55% |
| Step toward 247° | 18 | (16, −50) | 5.87–12.63% | 67.06% |
| All including later starts and shifted centres | 57 | (0, 6) | 0.013–4.79% | 0.12% |

* The two step centres are near **1.3555° N, 175.8357° W** and **0.7266° N, 177.4880° W**. Even with no added range or course requirements, the eastward family favours (34, 62). The group file gives the other centres.
* Across the 57 cases, optimizing two disjoint squares together gives (14, −42) and (12, 44), 2.77–13.75% combined. Three give (0, 26), (22, −52) and (14, 56), 5.58–13.66%. These are pooled comparisons. Adding the third area changes the other two choices.
* The added conditions retain 17.0–30.5% of parent weight in the control and only 3.1–8.7% with 16 NM eastward spacing. The modeled range and direction constraints select different subsets. This experiment neither measures a bearing nor shows that repeated cross-line steps happened.

## Reproduce

Start with the [feedback dependencies](FEEDBACK.md). The pilot reduces 12° turn segments to 3° and halves the maximum straight time step. The maximum resulting endpoint change in that test was below 0.013 NM. Each simulation checks the programmed spacing and reversal points in the navigator's estimated position. The map comparison checks the fixed squares against direct point counts.

```sh
python3 ladder.py --small --n 4000
for first in 128 132 136 140; do python3 ladder.py --first "$first" --count 4; done
python3 patterns.py ladder --out sources/ladder
```

[Route code](ladder.cpp) · [Individual cases](ladder.csv) · [Group comparisons](ladder-areas.csv). All locations refer to simulated endpoints. The 2 NM grids have a finite extent. Total weights include off-grid tails. `retained` is relative to the parent, `completed` counts full lateral steps and `offset` sums the intended spacing through the last complete step.
