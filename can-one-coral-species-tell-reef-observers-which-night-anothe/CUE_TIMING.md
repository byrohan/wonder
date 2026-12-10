# How much information does the cue's date add?

The widest tested roster gave advance notice on **104 of 189** eligible first recorded dates. On 102 of those 104, adjusting the forecast for how early or late the cue occurred left the predicted night unchanged. On the other two, the adjustment moved the prediction one night closer. This reduced mean absolute error from **0.635 to 0.615 nights**. The 104 outcomes came from 24 issue visits in 18 site-seasons at five sites. Weighting each issue visit equally reduced the difference to 0.009 nights.

| CSD policy | Eligible target firsts | Advance notice | Calendar MAE | Adjusted MAE | Matched 80% width, calendar / adjusted |
| --- | ---: | ---: | ---: | ---: | ---: |
| One recurring cue per target, original roster | 115 | 34 | 0.529 | 0.471 | 2.25 / 2.04 nights |
| First of several recurring cues | 189 | 104 | 0.635 | 0.615 | 2.24 / 2.18 nights |

**When the alert can fire matters.** On the same 115 target events eligible under the original rule, allowing multiple historically recurring cues raised one-night advance notices from 34 to 73. At least one other species had actually been recorded earlier for 83 of these 115. On the full 189-event cohort for the broader rule, 132 had any earlier species record; the broadened policy reached 104. Requiring two dates of lead reduced that to 50. There were 156 additional alerts with unrecorded targets. These counts describe the observation archive. Earlier but unobserved spawns are unknowable.

**Where the gain occurred.** Both improvements involved an alert that was also eligible under the single-cue rule. For *Acanthastrea echinata* at Raffles Lighthouse on 3 April 2018 and *Dipsastraea speciosa* at Gonggan on 24 May 2016, the cue adjustment reduced the error from two nights to one. Adding the other 70 scored alerts yielded no additional point-forecast improvements. A signed error comparison over the five sites gives a descriptive, site-block 95% percentile interval of −0.037 to 0.000 nights for adjusted minus calendar MAE. This small sample cannot establish a general timing advantage.

The broader policy's historical central windows covered 103/104 outcomes for each method, with average widths of 4.36 and 4.30 nights. At exactly 80% retrospective matched coverage the difference was 0.06 nights. The mean negative log probability of the recorded day was 1.728 bits for the calendar and 1.718 for the adjustment. When the same alerts are scored on all 155 subsequent recorded target nights, including repeat nights, MAEs are 0.684 and 0.658. The forecast still targets the first recorded date.

## Forecast and controls

These are additional model comparisons designed after inspecting the initial CSD delay result. The model family and trigger criteria were recorded on the challenge before scoring. There was no search across parameter values for the best held-out CSD score. The CSD outcomes are reused, so changing the model does not supply independent seasons.

- Separate the calendar comparison from the decision to issue. Each pair of models uses the same cue, location, issue date, historical target phases, candidate history and remaining future dates. The calendar also receives the identity of the issuing cue to select its historical joint sample. The only switch within a comparison is the slope applied to the observed cue phase.
- For each target, estimate a discrete probability distribution over lunar offsets −15 to +14 from all historical first dates at the same subsite. Each sample contributes a kernel proportional to 2 raised to minus its distance in nights from the historical target date. Give each historical season total weight one before multiplying by the seasonal weight 1/(1+(m/2)²), where m is circular calendar-month distance from the current full moon.
- Also form a distribution from the cycles where both the chosen cue and target were recorded, including ties and reversals. Give this distribution weight J/(J+4), where J is its number of historical seasons. For the calendar, kernel centers are the historical target phases. For the adjusted model, add the current-minus-historical cue phase times a common slope to each target phase. Estimate slope from the weighted historical cue–target covariance sum divided by the weighted cue variance sum plus 4, bounded to [0,1]. A sensitivity uses a fixed slope of one. This mixture limits the influence of pairs with little history.
- Condition both resulting distributions on future dates only. Report the lower median date, and the equal-tail 10th and 90th percentiles. Build the separate matched-coverage diagnostic as in the original README. Predicting tomorrow on all 104 events gives MAE 0.769. A fixed slope of one gives 0.625. Sixty-eight of the 104 fitted slopes were exactly zero.
- The broader roster allows cues with co-records in two prior seasons and at least one historical earlier date. Process observations by night, stop issuing for a target after its first record, and issue only once per target and lunar cycle. If several eligible species appear together, select by historical earlier-season count, joint-season count, earlier fraction, then scientific name. Neither the future target nor future cue roster participates.

In the later Landaa Giraavaru survey, the multi-cue rule reached 1/13 eligible firsts. That single case was also the only one of those 13 with any earlier *Acropora* in the retained observations. The calendar and adjusted models both hit the correct day. Fourteen other alerts are unverified.

## Reproduce

```sh
.venv/bin/python conditional_shift.py
.venv/bin/python -m unittest -v test_shift
git diff --exit-code -- results/shift
```

The csd_one and csd_many directories under results/shift include season rosters, all policy/cycle combinations, issue dates, forecasts, estimated slopes, site summaries and matched widths. The landaa directories contain the disjoint Maldives test with its historical cutoff frozen at 17 December 2023. Each reach directory lists every recorded target first, each roster's realized lead, and the lead from the earliest recorded other species. That last column is a retrospective ceiling, unavailable to an observer deciding when to issue.
