# Start with the 1937 balloon observations

**The regional weather transfers lead east.** An older wind assumption puts the same flights southwest of Baker. In a fourth comparison, retaining the reconstructed winds near Howland and adding the observed local reanalysis errors, the peak returns east. The agreement on the eastern side is useful when deciding which historical survey records to seek. It cannot establish what the crew did.

## Decompose the wind assumption

I ran four batches of six new seeds with 27,640,152 shared approach rows. The chart origin is 0.8067° N, 176.6167° W. Use s toward 337° and b toward 067°, both in NM from Howland. Use [the timed flight model](NIGHT.md), the inbound descent correction from [CLOCKS](CLOCKS.md) and the central seabed treatment from [TERRAIN](TERRAIN.md) evaluated in the 2 NM cell containing the endpoint. The three main approach choices are no extra predawn fix, Jupiter with Venus, or Achernar with Venus. The other assumptions include a hypothetical 18:15 Sun observation, compensation for the forecast crosswind, 20° banks, random initial search direction and alternating leg times.

* **Island and cutter.** For each flight draw one of the ten earlier [Howland weather reports](WEATHER.md). Add its 1,000 ft minus surface vector to the hourly cutter series. Preserve the paired components and hold that difference through the search. Allow it to replace the local 1,000 ft estimate fully near the island, fading with distance and starting during descent. This uses a difference observed on another day, with unknown differences between air over the island and over the sea.
* **Fitted profile.** Use the surface and modeled upper winds with a surface-to-altitude relationship fitted on Pacific stations, resampling errors from held-out stations.
* **Replayed error.** Instead of using the cutter observations, draw the difference between one of the ten 1,000 ft reports and the reconstructed wind for that date, using Rose's R286 values.
* **Persistent error.** Continue using the 18:15 simulated upper-air wind error at low altitude. This is the original [southwest control](PRIORITY.md).

The table gives single-flight-model optima for the no-extra-fix case. The other columns average **fixed** window scores across the three approach choices. Each square is 20 NM on a side, parallel to s and b.

| Treatment | Peak centre and weight, base only | E16 (16, 24) | E30 (16, 30) | B26 (−48, −26) | N28 (72, −28) | G (88, −12) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Island and cutter | (26, 32) 4.33% | 3.85% | 4.22% | 0.93% | 0.85% | 1.93% |
| Fitted profile | (20, 26) 3.81% | 3.67% | 3.54% | 2.06% | 1.93% | 2.53% |
| Replayed error | (20, 26) 3.66% | 3.59% | 3.49% | 2.09% | 1.92% | 2.56% |
| Persistent error | (−48, −26) 3.19% | 2.54% | 2.14% | 3.32% | 2.96% | 2.49% |

For island and cutter, E16 beats B26 and N28 on each of the 24 seeds in all three approaches. Omitting the flights assigned to any one of the ten earlier dates leaves the smallest of these pooled differences at 2.63 percentage points. The common 20 NM square at **(24, 32), 1.383° N, 176.282° W**, retains at least 99.69% of each approach's maximum. It contains 4.10–4.41% of the normalized weight. A high fraction of the best available square can still leave over 95% outside.

* With no survey effect the base peak for the island and cutter treatment stays at (26, 32), 3.77%. With only Waitt included it holds 3.99%. Three circles give (24, 30) at 4.33%. A hold to 19:30 gives (18, 26) at 3.74%. Starting north gives (28, 32), starting south gives (4, 32).
* Use 75% of forecast compensation and the base maximum becomes (18, 26) at 4.01%. With half the correction it moves to (16, 22), 3.23%, barely ahead of N28 at 3.12%. With no correction it moves west to (14, −44). Under the local transfer, the mean near-island cross-line wind around 19:30 in the base calculation is approximately −6 kt while the pilot can be allowing for 15–20 kt. Overcompensation moves the flight east. A navigator measuring actual drift could reduce the effect.
* Keep all 14 weather alternatives and all three fix choices but use full forecast compensation and equal initial directions. The common single choice is (12, 24) with only 64.58% of the best in its weakest case. Expand to 330 combinations including holds, different amounts of correction, viewing range and time assumptions. Even three disjoint squares retain only 35.36% in the weakest case. The lead depends on the assumptions.

## Compare with the cutter's conjecture

At [01:32 UTC July 3, MSG8 p.18](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=18) Itasca said it lacked a reference for the line and had no bearing from Earhart. It suggested passage north and west around 08 ship time and a later descent in the sector clockwise from 337° to 090° within 100 miles of Howland. A position in the **northeast** is inside that suggested sector. The earlier direction and the presumed ending should be tested separately. Neither is independent evidence.

* Represent a near northwest pass by positive northing, negative easting and at most 30 NM at 19:30 UTC. The 30 NM bound is my choice. Represent the endpoint by the stated sector within 100 NM, with 100 statute miles as a second case. The [table](island.csv) fields `passNW`, `sector` and `sector86` show these tests. The additional `wedge40` measure is a narrower geometrical comparison.
* Under island and cutter, averaging the three approaches, 40.98% of base endpoints fall in the 100 NM sector. Just 4.41% have the near northwest pass. Only 1.41% have both properties. Under persistent wind the figures fall at 18.88%, 5.25% and 0.53% respectively. In the no-extra-fix case requiring the near northwest pass alone moves the island and cutter peak to (90, 0) with 6.26% of the reweighted outcomes. This conditional result is highly sensitive to a premise the ship could not confirm.

## Reproduce

Use the [weather](WEATHER.md) and [seabed](TERRAIN.md) dependencies and the updated orbit kernel. The report also checks every stored fixed-square total against an independent sum from the maps and compares disjoint six-seed batches. The [forecast breakdown](island-forecasts.csv) contains selected filters separately. Differences among seeds describe simulation variation within the assumed model.

```sh
python3 island_run.py --small --n 4000
for first in 36 42 48 54; do python3 island_run.py --first "$first" --count 6; done
python3 island_report.py --out sources/island
```
