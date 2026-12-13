# How much could another Sun sight or drift check matter?

**A second Sun sight can still leave the northeast in front.** A more consequential choice is whether to use a drift measurement just to correct the next leg or also to revise the estimated position at the end of the previous leg. Correcting both can move the maximum northwest. The reason is that wind during the completed leg can already have displaced the flight away from the intended line.

## The test

I adapted the ideas in [Wonder R343, R354 and R355](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) to the [descent winds](ISLAND.md) and [terrain calculations](TERRAIN.md). [Noonan's 1935 account](https://tighar.org/Projects/Earhart/Archives/Documents/Reports/NoonanPanAm.pdf#page=3) and [the June chart](ATLANTIC.md) are reasons to test successive observations. Their availability at Howland is unknown.

* Use 18,506,316 dependent approach rows on seeds 78–93. Keep five forecasts, both chart positions, the two ship cases, three approaches, three wind treatments, 20° bank and the same linked fuel histories. Use the sign-balanced [1935 Sun errors](DAWN.md) unless specified. All reported areas are 20 NM squares with axes s along 337° and b along 067° from Howland. Choose one common square per row by maximizing the minimum fraction of each approach's optimum.
* Keep track of the navigator's estimated position separately, through the turns too. For recentering, aim to remove the predicted cross-line displacement over the next straight leg or 15 minutes, whichever is longer. Account for drift and air displacement in the turn. Limit the additional sideways speed to 40% of airspeed. That limit is a modelling choice. Each observation is processed at once.
* For a drift observation, use mean crosswind along the previous straight leg plus a Gaussian error of 3 kt standard deviation. Require a leg of at least five minutes. Use this estimate fully or blend halfway with the previous estimate. The retrospective variant applies that change over the completed straight. There is no evidence of a particular instrument, error, measurement or correction here.
* For the Sun use the first reversal from 19:28:12 through 20:30 UTC. Hold estimated s fixed, compute the new altitude residual and adjust b by the local derivative. Allow full or half gain. The repeated variant, called `hourly` in the code, uses eligible reversals at least 15 minutes apart. The label is shorthand and does not impose a one-hour cadence. A repeated shared error is exactly the first draw, while a fresh error is independent. The fine-error cases assume a 5 arcminute Gaussian standard deviation.

## Results under the island and cutter winds

The weight, mean b and cross-line standard deviation columns are means over the three approaches. Standard deviations are computed separately for each approach before averaging. Last column shows a separate optimization for the no-extra-fix case with the two late range assumptions in [CLOCKS](CLOCKS.md).

| Rule | Best common centre | Weight | Mean b in NM | SD in NM | With late ranges, base only |
| --- | --- | ---: | ---: | ---: | --- |
| Forecast through each straight, open | (22, 32) | 4.27% | 23.05 | 24.36 | (6, 28) |
| Drift, change next heading | (16, 24) | 4.20% | 1.89 | 24.39 | (4, 22) |
| Drift, revise position too | (88, −20) | 4.79% | −2.65 | 20.37 | (2, 16) |
| Half drift revision | (8, 20) | 5.51% | 3.42 | 20.17 | (2, 18) |
| One Sun sight, shared error | (18, 26) | 5.53% | 17.28 | 19.57 | (4, 26) |
| One Sun sight, fresh error | (20, 26) | 4.79% | 16.44 | 18.96 | (8, 24) |
| Repeat fresh sights | (80, 16) | 4.62% | 10.91 | 18.31 | (6, 20) |
| Half drift and half fresh Sun | (90, −8) | 5.96% | 0.26 | 15.30 | (0, 12) |
| Repeated fine sights, including fine first sight | (90, 4) | 10.12% | 8.13 | 11.31 | (0, 6) |

A tighter cross-line distribution can raise an already narrow peak. That does not make the underlying policy more likely. In the no-extra-fix case with full retrospective drift, changing the treatment of earlier surveys moves the best s from 88 to 52 using only Waitt and to 34 without survey credit. The best b is −20 in all three. The sharp northern edge is sensitive to the sonar assumption.

The clock variants separately test the meaning of 150 mph on [the Atlantic chart](ATLANTIC.md). Change only the speed assumed for advancing the line from 18:15 and for back-projecting a reported distance from the same estimate. Leave airspeed, true inbound motion and fuel unchanged. Under island and cutter with recentering, the common maxima with 135, 150 and 165 mph are (12, 38), (18, 32) and (90, −6). Some faster and slower experiments omit the fitted profile. No measured July speed is inferred.

## Planning across the alternatives

Use ten rules including the above realistic-error variations, recentering without any new measurement and an initial direction toward estimated Howland with a fresh sight. See the precise list in [paired_sites.py](paired_sites.py). Test two wind transfers using local surface observations, then add the persistent error control. Each case is normalized separately. These are related scenarios.

| Family | One square and weight | Two squares and total weight |
| --- | --- | --- |
| 60 with regional winds | (6, 18), 2.62–5.56% | (88, −12) and (12, 26), 5.89–8.62% |
| 90 incl. persistent error | (90, −8), 2.01–6.37% | (10, 26) and (88, −16), 4.84–8.94% |
| Same 90 × three survey treatments | (88, −10), 1.73–6.33% | (74, −16) and (16, 24), 4.30–8.71% |
| Same 90 with late range assumptions | (10, 20), 3.93–8.85% | (−8, 20) and (12, 22), 7.58–16.77% |

* The first pair is **2.079° N, 177.374° W** and **1.160° N, 176.296° W**. Choosing the pair using the first half of the seeds gives the same locations, with 5.85–8.74% in the other half. Across all 90 the two centres chosen using the first eight seeds also match the full-data choice. Across survey treatments the two-square northwest centre shifts 2 NM on that split.
* In the 60 regional cases, imposing the two late range conditions alone moves the best single square to **1.103° N, 176.344° W** with 4.46–8.55% of reweighted outcomes. Both range conditions are assumptions. The narrower studies do not include parallel tracks, a diversion or an early end forced at the last transmission.
* The steering cap was used at least once on 30.9% of retained island-and-cutter flights with one fresh sight, compared with 2.1% with a shared error. The size of the resulting change is model-dependent. No forecast, error law or route receives historical odds.

## Reproduce

Use [ISLAND](ISLAND.md) and a C++17 compiler. The pilot compares 300 altitudes to PyEphem with a maximum difference of 0.144 arcminute. It checks the open rule against the existing trajectory code and halves the maximum straight step while reducing the maximum turn step from 12° to 3°. All pilot endpoint differences were under 0.03 NM. Fixed windows are also checked directly against every grid. At most 0.28% of weight has weather-table clipping in these 1,320 cases.

```sh
python3 feedback.py --small --n 4000
for first in 78 82 86 90; do python3 feedback.py --first "$first" --count 4; done
python3 correction_report.py feedback --out sources/feedback
python3 paired_sites.py --csv sources/paired_sites.csv
```

[Case statistics](feedback.csv), [forecast breakdown](feedback-forecasts.csv) and [selected and held-out areas](paired_sites.csv). `retained` is mean relative weight, `jointPair` is the old E16 and B22 combination and `sdB` refers to the endpoint. The paired comparison holds whole simulation blocks out of area selection. It cannot validate the historical assumptions or establish a probability of finding wreckage.
