# Can the team mobilize in time?

After retaining only published release starts from local sunset through 23:59, the multi-cue replay issued advance alerts for 85 of 160 eligible target firsts. On those 85, the lunar and cue-adjusted median forecasts had absolute errors of 0.635 and 0.612 nights. Two cue-adjusted forecasts improved by a night and 83 tied. The simple one-pair delay gave 1.10 nights versus 0.70 for its lunar comparator on 20 of 84 eligible events.

| When the team gets the information | Median hours to first observed target | At least 24 hours | At least 48 hours |
| --- | ---: | ---: | ---: |
| First observed release of the eventual selected cue | 25.05 | 55 / 85 | 24 / 85 |
| Local midnight ending the issue date | 21.50 | 34 / 85 | 11 / 85 |

The midnight calculation matches the end-of-date observation batching used by the scheduler. Reacting at the first recorded release of the selected cue is an optimistic timing bound because the final set of that night's observed species is still unknown. Clock differences use the published time zones. For multiple records of a species on its first date, we use its earliest available start. Start times can be approximate observations of ongoing release. The exercise measures time between recorded events, with no allowance for reporting delay or travel.

Of 2,463 source records with confirmed release type, 1,945 have evening starts, 52 have starts between sunrise and sunset, two have predawn starts, three have only end times and 461 have neither clock. Sunset and sunrise come from the workbook for the recorded local date. Repeating the fit with the two predawn events assigned to the previous sunset night gives the same scores. These restrictions apply in training and testing. Changes in denominators reflect changes in which target histories qualify.

The wider rule issued 205 alerts, 120 without a subsequent target record. Its actively issued 10th–90th percentile windows covered 84/85 paired cases for both methods, averaging 4.32 calendar and 4.25 cue-adjusted nights. The retrospective equal-80%-coverage widths were 2.24 and 2.17 nights respectively. Four sites supplied the scored cases. The single-pair historical-delay forecast reached 20 of 84 target firsts across three sites. Its retrospective matched widths were 2.17 calendar and 2.65 delay nights.

```sh
python solar_night.py
git diff --exit-code -- results/solar
```

The output includes the issue, first target, earliest cue and target clock, UTC offset, both forecasts and durations for every scored evening event. A separate forecast ledger includes unverified alerts. The [source methodology](https://doi.org/10.1038/s41597-020-00793-8) describes the distinction between exact and approximate starts.
