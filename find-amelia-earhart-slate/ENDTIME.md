# The final transmission and the end of the flight

Treating 20:13 UTC as the end can produce a misleadingly tight region. On one assumed series of parallel runs, the preferred square moves **62 NM** from east of Howland to the west when the plane keeps flying until the modeled fuel runs out. In other cases the centre barely moves, but the fraction in the square falls sharply.

## Comparison with the island and cutter winds

Use a [near pass and comparable final range](CLOCKS.md) plus a straight run at the last call. Choose the best 20 NM square separately for each column and row. Figures give s toward 337° and b toward 067° from Howland, in nautical miles, followed by normalized share. The 8 and 16 NM values are [assumed step distances](LADDER.md). The hold is through 19:30 UTC. Positions at the last call are a diagnostic of what would happen if the flight ended there.

| Route assumption | At 20:13 | Within 15 minutes | 15–45 minutes later | Linked fuel | 8% more burn |
| --- | --- | --- | --- | --- | --- |
| Ordinary reversals | (6, 24) 19.08% | (4, 26) 16.22% | (12, 28) 8.82% | (4, 30) 6.36% | (4, 26) 10.51% |
| Hold then reverse | (10, 22) 16.75% | (6, 22) 15.22% | (10, 24) 8.16% | (14, 26) 6.02% | (4, 22) 9.89% |
| 8 NM toward 067° | (18, 40) 19.61% | (8, 44) 16.32% | (52, 32) 9.60% | (34, 58) 9.16% | (14, 46) 11.01% |
| 8 NM toward 247° | (4, 16) 12.01% | (2, 16) 13.88% | (16, −38) 10.09% | (18, −44) 11.29% | (14, −38) 10.66% |
| 16 NM toward 067° | (20, 30) 19.27% | (20, 36) 18.29% | (36, 46) 10.25% | (30, 72) 6.61% | (26, 46) 10.17% |
| 16 NM toward 247° | (16, −42) 23.92% | (14, −42) 22.15% | (16, −44) 16.23% | (28, −50) 10.07% | (16, −44) 15.92% |

Across these six routes and three weather assumptions, with those same additional filters, mean straight-line separation of the endpoint from the final call is 14.5–15.9 NM for a delay up to 15 minutes. With [linked fuel](PAIRED.md) it is 29.3–55.8 NM. A moving aircraft's last radio position can be far from its endpoint even if both are known to lie near the same line.

## What can three squares cover?

Select three disjoint 20 NM squares together across six routes, three wind models and two immediate endings (at the call or up to 15 minutes later). The objective maximizes the worst ratio to each case's own three-square optimum. Use the first six seeds to choose the regions and the last six to measure them, with code in [plans.py](plans.py).

* With the two ranges and the straight-run assumption, the three centres are (4, 14), (12, −44) and (24, 26). The held-out weight range is **16.10–30.13%**.
* Add another 36 cases requiring a minimum 10 NM from each island and treating all the gray on the [Nauticos chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg) as excluded in place of the terrain adjustment. The joint centres are (10, 16), (12, −38) and (14, 36), with **12.16–35.34%**. The printed chart and the daylight distance do not warrant such absolute cutoffs.
* The 36 conditions in the first comparison leave only 1.33–6.01% of their reference weight. This is a **conditional** shortlist. In the separate pooled test allowing both linked fuel treatments, all three squares together fall to 4.01–9.27% on the same route and wind alternatives. No fuel time is established by these calculations.

## Assumptions and checks

Use 13,846,536 dependent approach rows on seeds 144–155, without an extra predawn fix. Cross the six routes with the island and cutter, fitted, and persistent wind assumptions. The chart, forecasts, ship cases and speed history use the same assumptions as [LADDER](LADDER.md). Keep direct distances at 19:12, 19:28 and 20:13 at most 87 NM and no greater than at 18:15. In each forecast, chart and ship stratum, divide by this reference weight before applying additional visibility, silence, terrain or range tests. The column `retained` includes those extra conditions. It differs from the normalization in the ladder study.

All draws survive to 20:13 under the baseline fuel model. The high-burn scenario drops rows that fail to survive with an 8% increase in burn. The fixed delays are uniform within 0–15, 15–45 and 45–90 minutes **before** reweighting. They deliberately override remaining fuel. Across the 18 routes and wind combinations with the additional range and straight-run conditions, the choice exceeds the nominal fuel duration for 0.17–0.43%, 1.65–4.32% and 10.44–19.04% of weighted cases respectively. See `excess`. In the high-burn set, the filters for nominal endurance of at most 15 minutes and for a negative high-burn margin each give 18 empty cells. Those outcomes are blank. The smallest weight-based effective count on the 324 maps exceeds 3,555. Results from tiny unplotted subsets are unreliable.

Use the same dependencies as [LADDER](LADDER.md). Every row is checked against its replay up to the call, with a tolerance of 0.1 NM on the combined coordinates and ranges to allow for the last integration step. At zero extra time the endpoint must agree with the radio position to within 0.00000001 NM.

```sh
python3 endtime.py --small --n 4000
for first in 144 147 150 153; do python3 endtime.py --first "$first" --count 3; done
python3 patterns.py endtime --out sources/endtime
```

[Individual cases](endtime.csv) · [Area comparisons](endtime-areas.csv). The column `high` is remaining minutes in the high-burn model. The filters `radio` and `exclude` are the two prompt tests above. For the split comparison generate [FOCUS](FOCUS.md) and [LADDER](LADDER.md) too and use `python3 plans.py --out sources/plans`.
