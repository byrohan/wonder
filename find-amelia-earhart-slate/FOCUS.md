# A fresh test of the two eastern squares

**One part of the ocean keeps scoring well when the crew corrects for the forecast crosswind.** The two 20 NM squares in [CLOCKS](CLOCKS.md) and [ISLAND](ISLAND.md) overlap in a 12 NM square centred 34.41 NM northeast of Howland at **1.29588° N, 176.31737° W**. More than 98% of the weight in each of the nine standard regional cases is outside this smaller square. Its value is as a common place to check survey records.

## Set the boundaries before the test

Use s toward 337° and b toward 067°, measured in nautical miles from Howland. E16 has centre (16, 24) and E32 has centre (24, 32). The intersection has 14 < s < 26 and 22 < b < 34. I fixed both, their midpoint (20, 28), smaller areas and reference squares before generating new flights. A [separate check of NOAA's maps](COVERAGE26.md) found a band of soundings in the intersection.

On seeds 112–127 the generator produced 18,440,016 dependent approach rows. Each weather and chart combination is reused under many hypotheses. The steering and fuel history follow [FEEDBACK](FEEDBACK.md) and [ISLAND](ISLAND.md). In the first comparison the crew corrects headings for the full forecast and makes alternating runs without a deliberate lateral step. Use three possibilities for a predawn fix, crossed with three ways to estimate low winds from regional observations. No extra range restrictions apply in this comparison.

| Area | Square NM | Minimum to maximum model share across nine cases | Worst fraction of each case's own best square of this size |
| --- | ---: | ---: | ---: |
| E16 or E32, union | 656 | 5.23–6.60% | — |
| 20 NM side at the midpoint | 400 | 3.33–4.26% | 94.97% |
| 12 NM overlap | 144 | 1.22–1.60% | 91.55% |
| 10 NM side at the midpoint | 100 | 0.85–1.12% | 89.71% |

On 16 individual seeds × nine cases, the midpoint square beats B26 southwest of Baker on 144 comparisons and G2 on the northwest rim on 143. These comparisons share model assumptions and simulation inputs. The three wind methods share historical data. Neither the number of rows nor the win count measures the historical odds.

## What can reverse that preference?

Every entry below gives the range of **normalized simulated endpoint weight** across those same nine combinations after changing one condition. Each 20 NM square has the same area. The labels B26 and G2 refer to (−48, −26) and (88, −16).

| Assumption | Midpoint | Northwest G2 | Southwest B26 | 12 NM overlap |
| --- | ---: | ---: | ---: | ---: |
| Forecast steering, main survey adjustment | 3.33–4.26% | 1.67–2.69% | 0.80–2.37% | 1.22–1.60% |
| Ignore earlier seabed searches | 2.67–3.71% | 1.44–2.15% | 0.67–1.86% | 0.98–1.39% |
| Widen the turn time to 18:15–19:25 UTC | 3.06–4.20% | 2.01–2.93% | 1.21–2.88% | 1.14–1.59% |
| Apply two late range conditions | 5.00–6.00% | 1.45–2.46% | 0.90–2.91% | 1.71–2.31% |
| Make one new Sun observation with fresh error | 3.55–4.68% | 2.11–3.56% | 0.49–1.67% | 1.32–1.80% |
| Use drift to revise the last position as well as the next heading | 1.85–2.60% | 4.48–4.93% | 3.55–4.99% | 0.56–0.82% |

The two late conditions require 10–30 NM from Howland at 19:30 UTC and 0.5–2 times that distance at 20:13. They retain 15.79–16.66% of parent weight. Neither range was measured. Across all 66 basic cases including the persistent wind control and steering changes, the midpoint spans 1.11–5.60% and falls as low as 23.71% of an individual optimum. This result motivates testing other shapes and a second region.

## Would the surface search have crossed debris?

Replay [matched drifters and windage](OCEAN.md) using the endpoint locations and times within the windows. Use a 7 NM radius in daylight through the 48-hour comparison. Under the island and cutter model with forecast steering, 23.67–30.62% of the midpoint releases come within reach. Even if every such encounter were noticed, this square still leads G2 and B26 in all 36 combinations of approach, windage and drifter matching. Under the fitted and replayed winds it leads in all 36 each at 50% detection within reach, falling to 24 of 36 each at 100%. This does not establish the presence or visibility of debris.

## Reproduce

Use [ISLAND](ISLAND.md), [FEEDBACK](FEEDBACK.md) and the [ocean replay inputs](OCEAN.md). The program checks the intersection geometrically for every row. It verifies grid sums against direct counts and resolves possible square centres at 1 NM spacing. The ordinary turn window is 18:42–19:18 UTC. The largest fraction with weather clipping across these cases was under 0.09%.

```sh
python3 seareach.py --labels B26
python3 focus.py --ocean
python3 focus.py --small --n 4000
for first in 112 116 120 124; do python3 focus.py --first "$first" --count 4; done
python3 focus_report.py --out sources/focus
```

[All comparisons](focus.csv), [forecast groups](focus-forecasts.csv), [grid optima](focus-windows.csv), [surface reach](focus-reach.csv). In the files `common` is the 12 NM overlap, `inner` the 10 NM square and `inE` the union. `gap` is a square at (20, 26) while `disk` is a radius of 6 NM there. `left25` to `left100` are surviving weights before renormalization. Effective counts describe concentration of the weights.
