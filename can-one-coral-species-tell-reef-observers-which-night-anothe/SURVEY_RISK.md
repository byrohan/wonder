# Tomorrow's chance of a recorded spawn on a survey visit

For two Taiwan reefs in 2017–20, we scored nightly probabilities on **188** reef/species/date combinations where a dive was marked and the target had yet to be recorded in that cycle. There were 34 first detections. On the 21 combinations where an eligible earlier species had already been seen, eight targets were detected. A model with lunar timing and prior survey effort had a Brier score of **0.2467** on those 21. Adding the identities and recency of the earlier species gave **0.2494**. Lower scores indicate more accurate probabilities. The difference changes sign between the two reefs and when individual years are omitted.

| Next-night model | Brier score, all 188 | Brier score, 21 after a cue | Log loss in bits, 21 after a cue |
| --- | ---: | ---: | ---: |
| Historical rate at reef for target | 0.1453 | 0.2866 | 1.2146 |
| Reef, target and lunar calendar | 0.1399 | 0.2583 | 1.0820 |
| Calendar plus preceding survey effort | 0.1395 | 0.2467 | 1.0139 |
| Calendar, effort and observed species | 0.1399 | 0.2494 | 1.0488 |

The two effort-aware models expected about four detections in the 21 after-cue cases, versus eight recorded. The pooled detection fraction was higher after a cue than on the remaining 167 trials (26 recorded). This comparison mixes different species, dates and survey histories. It does not by itself show that using the particular earlier species improves a forecast. The 21 after-cue trials spanned 12 reef-nights and nine reef-cycles.

## Evaluation

Use the published pre-2017 species dates and monitoring grid from Lin and Nozawa. Freeze the historically eligible cue roster and model at the end of 2016. An eligible pair had co-records in two earlier seasons and at least one earlier cue. On every candidate night in each published full-moon window, predict before looking at attendance or spawning. Exclude targets already recorded that cycle. After each date, reveal the visit and any focal species recorded. A subsequent date's cue state records whether each eligible species was first seen yesterday, earlier in the cycle, or has yet to be recorded.

Learn from 278 marked pre-2017 target trials. For each target at each reef, the base rate adds one half to the positive count and one to the number of trials. The calendar weights prior trials by two raised to minus the sum of absolute full-moon month and phase differences. The effort control further halves the weight per difference in prior visit count, capped at two visits. When a cue has been recorded, the cue model halves the effort weight for each mismatching cue state, rescaling weights to preserve total support. Each kernel estimate uses two additional trial equivalents at the local base rate. No parameters were selected by searching the holdout scores. The model was designed after examining the separate frozen-date replay at these reefs.

The forecast ledger covers 842 candidate trials. Only marked survey dates enter the score. The event is the first *recorded detection* for that reef, cycle and species. A source table that lists a visit without a species record supplies a nondetection for this endpoint. One unlisted positive is retained in the observer's history and excluded from scoring. One of 53 marked reef-nights occurred after every focal species had already been recorded in that cycle; 52 had at least one species still at risk. Future attendance, future temperatures, and target-day observations are absent from the forecast features.

```sh
python survey_risk.py
python -m unittest -v test_survey_risk
git diff --exit-code -- results/survey_risk
```

[Source, surveys and discrepancies](TAIWAN.md). The output includes prior visits, earlier cue states, issue dates, all predictions and year/reef breakdowns.
