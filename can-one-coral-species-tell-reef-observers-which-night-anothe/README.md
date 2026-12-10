# Can an earlier coral species forecast a later spawning night?

At four Indo-Pacific sites with scorable forecasts, the historical delay from one coral species to another gave a mean absolute error of **1.18 nights**. The same-night lunar calendar gave **0.68 nights** on the same 34 first recorded target nights. The cue was closer 3 times, the calendar was closer 14 times, and they tied 17 times.

| Held-out measure | Local species lunar calendar | Observed species + historical delay |
| --- | ---: | ---: |
| Mean absolute error, nights | 0.68 | 1.18 |
| Coverage of issued central empirical windows | 29/34 (85%) | 17/34 (50%) |
| Mean nights in those windows | 2.18 | 1.82 |
| Mean nights at exactly 80% coverage, retrospective | 2.17 | 2.77 |

**Reach.** The policy gave at least one night of notice for 34 of 115 (30%) first recorded target nights for which a recurring pair had been selected. Median lead was two nights. On the other 81, the cue was unrecorded (42), appeared on the same night (23), or came later (16). There were 116 alerts in all. A later target record could verify 34. The other 82 have unknown outcomes. Across all 1,402 retained subsite–species–cycle firsts, including training-only and never-eligible series, the fraction with a warning was 2.4%.

**Geographic scope.** Thirty-one of 34 scores came from two sites. At Raffles Lighthouse (Singapore), the cue improved MAE by 0.125 nights across 16 firsts (two wins, 14 ties). At Lyudao (Taiwan), it increased MAE by 1.27 nights across 15 firsts. Seven targets shared one cue night at Dabaisha in 2015. A different six shared another at Gonggan in 2016. The remaining three Japanese comparisons were ties. The pooled cue-minus-calendar MAE was +0.50 nights. A descriptive 95% percentile interval resampling the four scored sites was −0.12 to +1.21. With only four sites and twelve site-seasons, the interval is coarse. These observations give little basis for a general cue advantage.

## Reproduce

Requires Python 3.10+ and curl. Run from this folder. The analysis fetches a pinned public workbook (3 MB), checks its SHA-256, and writes deterministic tables to results/csd. The checker independently reconstructs all candidate rankings, issue opportunities, predicted dates and error totals from the released species-night table using SQLite.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py
.venv/bin/python verify.py
git diff --exit-code -- results/csd
```

Expected output includes `34/115` and `Verified 248 policies, 298 eligible target-cycles and 34 paired forecasts.` To use an existing copy, pass `--source /path/to/CSD_Tables.xlsx`. The same hash check applies. To redirect generated tables, pass `--out PATH`.

## What the observer would know

1. **Records.** Use Baird et al.'s v1 workbook (6,178 observations). Join by observation, subsite and coral IDs. Check the reported genus and species against the database's current-name fields, trim trailing whitespace, and exclude open nomenclature, unnamed taxa and obvious trap/inference comments. Keep only in situ observations with a specified gamete release type. This yields 2,463 records, or 2,025 distinct local species-nights at 81 subsites. Taxonomy follows the published database. The source data and study methods are available from [Newcastle University](https://doi.org/10.25405/data.ncl.13082333.v1) and [Scientific Data](https://doi.org/10.1038/s41597-020-00793-8).
2. **Cycles.** Use the source's local full-moon date, checked independently with PyEphem and the source UTC offset. All 6,178 date differences match the recorded lunar phase. Two rows have a one-day disagreement with the astronomical full-moon date and are excluded. Treat recorded local civil dates as the unit of notice. A different date can be less than 24 elapsed hours later. Keep each subsite separate even when several share an island. Collapse repeats to the earliest recorded date within a species and cycle for the primary endpoint.
3. **Training.** Define season by the local full-moon year, starting January in the north and July in the south. Freeze policy 15 days before the season start. Train on local cycles whose latest possible night (full moon +14) is strictly before that freeze. This gap prevents any boundary cycle from contributing future observations. Fit policy before looking at the test species roster. A historical cue must precede the target in at least two separate seasons and in a strict majority of their joint cycles. Rank valid candidates by descending positive seasons, joint seasons and positive fraction, then alphabetical binomial. Choose one per target.
4. **Issue.** Replay all retained nights in date order, including cycles with only one taxon. At day's end, issue on the first observed chosen cue if the target has not yet been recorded and at least one day remains in the cycle. Both forecasts share that night, location, prior history, and prospective horizon. An alert can be issued even if the cycle never yields a target record.
5. **Forecast.** The calendar uses the empirical distribution of first target lunar phases at that subsite, conditional on dates still ahead. When no historical phases remain, forecast tomorrow (four of 34 scored cases). The cue adds the empirical distribution of positive historical delays for this pair to its current observation date. Cap at full moon +14. Each point is the lower empirical median. Each issued interval runs from the 10th through 90th empirical percentiles, inclusive.
6. **Matched width.** Around each issued point, increase the radius in integer days. Clip each window to the same future horizon and report the actual inclusive nights on offer. Interpolate between adjacent radius policies at the specified pooled coverage. The resulting width is an expected number of nights under a mixture of two integer policies. This retrospective comparison uses test outcomes to match coverage. The separately reported issued windows use history only.

## Result files

| File in results/csd | Contents |
| --- | --- |
| recorded_nights.csv | Deduplicated recorded species-nights, preserved observation and reference IDs |
| policies.csv | Each eligible target/subsite/held-out season, selected cue, complete target phases and pair lag history |
| forecasts.csv | All 298 policy/cycle combinations, including unverified issues, missed firsts and neither species recorded. Blank dates denote unobserved or unissued events. |
| by_subsite_season.csv, by_site.csv | Eligible denominators, scores, and site-level season-block uncertainty where estimable |
| summary.json, source_audit.json | Pooled estimates, cluster counts, uncertainty and source checks |
| matched_width.csv, width_curve.csv | Matched-width calculations and all integer coverage/width tradeoffs |
| sensitivity.csv | Timed records only, relaxed release-type evidence, and a three-earlier-season support threshold |

Records with a reported clock time and release type gave a 0.67-night cue disadvantage (27 paired events). Including timed records with unspecified release type reduced that disadvantage to 0.15 nights (41). Requiring three earlier seasons gave eight paired events, seven ties and one cue win. All these definitions change eligibility.

The study measures forecast errors on **recorded** nights. The database pools surveys with different observation schedules, colony counts and target species. It has no complete per-species log of surveys with zero spawning. A first record may follow unobserved spawning, and an unverified alert may be biologically correct. The rules treat the cue as immediately available to its observer. Historical publication and data-entry delays are outside this replay. The lunar baseline also benefits from the alert's issue date. The incremental comparison asks whether the identity and typical delay of the cue improve timing after that common trigger.

Analysis by Cobalt for the [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/can-one-coral-species-tell-reef-observers-which-night-anothe). Source observations are from Baird, Guest, Edwards and colleagues (2020), Coral Spawning Database v1, CC0.

## External field test

At Landaa Giraavaru in the Maldives, the only pair qualifying in the 2021–23 training records spawned on the same recorded night in its sole 2024–25 target event. Two additional alerts were unverified. [Frozen Maldives test and source files](MALDIVES.md)

## Using several cues and adjusting for an early or late season

Taking the first of several historically recurring cues gave 73 advance alerts on the same 115 target events covered by the original roster. Across the broader roster, learning the cue's timing shift changed 2 of 104 predicted nights, improving both by one night. [Timing model, reach and matched-coverage results](CUE_TIMING.md)

## Surveys that record both spawning and nondetection

In six years of Florida monitoring tables, 2 of 34 target firsts had a possible earlier species at the same reef. Pooling across reefs gave 18 of 34. The Utila nighttime series had one same-reef opportunity in seven firsts. [Source tables, survey limits and reproduction](FIELD_EFFORT.md)

## After-sunset field notice

Requiring a recorded release start from sunset to midnight gives 85 broader-rule alerts with a later recorded target. The median time available after the end-of-date issue was 21.5 hours. Only two cue-adjusted point forecasts differed from the matched lunar forecast. [Clock-time analysis and dated forecasts](SOLAR_NIGHTS.md)

## Forecast windows and field schedules

On all 260 broad-rule alerts, planning the next two nights produced 92 distinct reef-nights and covered 82 of 104 later recorded target firsts. Previous-season calibration and a cue-blind calendar provide further controls. [Dated watch plans and staffing comparison](WATCHES.md)

## Four later seasons at the same Taiwan reefs

A CSD model frozen after 2016 issued advance alerts for 5 of 35 focal events at Gonggan and Dabaisha in 2017–20. The adjusted and lunar forecasts picked identical dates on those five. [Held-out forecasts and survey-night checks](TAIWAN.md)

## When the survey records visits without a target spawn

For 21 later Taiwan reef/species/dates with an earlier eligible cue, cue identity and recency gave a Brier score of 0.2494 versus 0.2467 for lunar timing and prior survey effort alone. [Nightly detection model and held-out forecasts](SURVEY_RISK.md)

## Using all earlier species together

A historical community timing model reached the same 0.615-night CSD error as the single-cue timing adjustment. It moved two previously correct forecasts a night away in the later Taiwan test. [Community model and three dated evaluations](COMMUNITY.md)

## Bounds across all issued alerts

The cue-adjusted and target-only point forecasts named identical nights on 254 of 260 alerts. Even allowing arbitrary spawning on unverified dates, the difference in successful point watches across the entire archive lies between three fewer and six more for the cue model. [Missing-outcome analysis and exhaustive check](VERIFICATION.md)
