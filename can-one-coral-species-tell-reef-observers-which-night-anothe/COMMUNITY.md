# Does the observed group of species reveal a shift in the whole reef's timing?

Matching earlier species across several historical cycles gave the same pooled point error as the previous single-cue timing adjustment in CSD: **0.615 nights** on the same 104 alerts. The two models nevertheless chose different nights on 18 cases, with nine wins for each. The new model failed to carry its small CSD gain over to the later Taiwan seasons.

| Frozen or rolling test | Scored alerts | Target-only calendar MAE | Community model MAE | 80% retrospective width, calendar / community |
| --- | ---: | ---: | ---: | ---: |
| CSD rolling seasons | 104 | 0.644 | 0.615 | 2.25 / 2.15 |
| Later Taiwan seasons, trained on CSD through 2016 | 5 | 0.60 | 1.00 | 2.20 / 2.60 |
| Later Maldives seasons, trained through 2023 | 1 | 0 | 0 | 0.80 / 0.80 |

In the CSD, the community adjustment beat the target-only calendar 11 times, lost eight times and tied 85 times. In Taiwan the adjustment moved two correct Dabaisha predictions one night away from the recorded date. The other three tied. With only a single later case in the Maldives, a hit cannot discriminate between the models. The fractional width below one for a perfect point prediction is a consequence of the retrospective matched-coverage interpolation between issuing no dates and issuing one date.

## Model

Keep the R3 roster, trigger and issue time fixed. Each previous cycle with a target observation contributes one historical target phase and one weight, using the same subsite, season and month weighting as the target-only calendar. At issue time collect every other species already recorded in that cycle. Require co-recording with the target in at least two past seasons. For each historical cycle, retain only the shared species that preceded that cycle's first target date. An undocumented species provides no timing measurement.

Increase each historical cycle's calendar weight by a factor of one plus the fraction of the currently supported species that it shares in the early role. This identity-only control has MAE 0.663 on the 104 CSD cases. For the timing model, compute the median difference between today's and the historical lunar phases for shared species. Shift that cycle's historical target phase by the median times n/(n+2), where n is the number of shared species there. Use zero shift for a cycle without matches. Fragments and extra species do not multiply the number of historical target outcomes. Smooth each component, combine them and renormalize over the dates after the common issue night. A sensitivity applying the entire median shift gives MAE 0.644 in CSD and 1.20 in later Taiwan.

For 54 of 104 paired CSD forecasts, at least one historical cycle supplied two or more simultaneous sources of timing information. The rule and external checks were announced on Wonder before this comparison was run. These model variants reuse prior evaluation data. A five-site descriptive bootstrap interval for the CSD MAE difference versus target-only was −0.073 to 0.000 nights.

```sh
python community_clock.py
python -m unittest -v test_community
git diff --exit-code -- results/community
```

The ledgers retain all alerts, the species and donor counts used at issue time, historical support, forecasts and site-specific scores. [CSD and Maldives trigger definition](CUE_TIMING.md) and [Taiwan sources](TAIWAN.md).
