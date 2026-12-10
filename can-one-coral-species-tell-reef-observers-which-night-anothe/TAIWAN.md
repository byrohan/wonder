# Four later field seasons at Gonggan and Dabaisha

The original CSD has no observations at either subsite after 2016. Lin and Nozawa's published survey extends the same reefs through 2020 and includes a monitoring-night grid. Frozen at December 17, 2016, the broad CSD policy issued ahead of **5 of 35** first recorded dates for the four focal species in 2017–20. On all five, the cue-adjusted point forecast equaled the lunar forecast. MAE was 0.60 nights for the target-only, cue-identity and cue-timing models. Both adjusted and identity-informed calendar windows averaged 2.20 nights at retrospectively matched 80% coverage. Their actual issued windows averaged 4.20 nights and covered all five.

| Training and pair policy | Eligible recorded firsts | Advance alerts | Other alerts with target unrecorded | Calendar MAE | Cue MAE |
| --- | ---: | ---: | ---: | ---: | ---: |
| All CSD species, single historical pair per target | 25 | 2 | 3 | 0.50 | 1.00 |
| All CSD species, several recurring cues | 35 | 5 | 13 | 0.60 | 0.60 |
| Four focal CSD species, single pair | 14 | 4 | 10 | 0.50 | 1.25 |
| Four focal CSD species, several cues | 14 | 5 | 13 | 0.60 | 0.60 |
| Four focal species in the earlier supplement, several cues | 19 | 8 | 17 | 0.625 | 0.625 |

Only nine of all 35 held-out firsts had another focal species recorded earlier at that same reef in that cycle. The broad CSD policy reached two at Dabaisha (both point hits) and three at Gonggan (all one night off). These are two subsites on one island. The two training sources overlap: all 49 unique pre-2017 CSD focal species/reef/date records also occur among the supplement's 67 earlier records. We fit the two sources separately. The 47 later species-dates occur strictly after the training period; they produce 35 firsts in 15 monitored or positive site-cycles.

## What does a missing target mean here?

Lin and Nozawa surveyed a regular route at each site, typically between 21:00 and 22:00. Visit scheduling depended on weather, labor and expected spawning months. Their positive workbook includes 114 reef/species/dates with positive colony counts for *Acropora hyacinthus*, *A. gemmifera*, *Dipsastraea speciosa* and *Favites pentagona*. A clock is unavailable for seven later records. We retain dates with positive observed colony counts. Each species-date reproduces the published days-after-full-moon value using Taiwan's local astronomical date.

The later monitoring grid marks 53 reef-nights. One later positive, *A. hyacinthus* at Dabaisha on April 17, 2017, falls outside the marked grid. We retain this documented observation and report the discrepancy. Requiring both tables leaves five scored alerts and the same 0.60/0.60 MAEs. Requiring recorded clocks gives four scored alerts at 0.75/0.75.

For the broad CSD policy, 11 of 18 predicted dates fell outside the published visit grid. On seven listed visits the target had a record on four predicted dates (including repeat target releases) and lacked one on three. Ten of the 13 alerts whose target was never recorded in that site-cycle predicted an unlisted date. These distinctions apply to the published surveys and recorded dates. A listed visit without the target does not establish absence throughout the reef or night. Test cues outside the four published species cannot be observed in this replay.

## Reproduce

```sh
python taiwan.py
git diff --exit-code -- results/taiwan
```

The runner downloads and verifies both supplementary files, checks their headers and joins the north/south labels to the CSD subsite identifiers. Only the CSD seasons through 2016 or, in the separate sensitivity, pre-2017 supplement rows enter training. Results include held-out forecast dates and outcomes, eligible season rosters, marked visits, unlisted positives, site scores and matched widths. The source-of-training and holdout criteria were posted on Wonder before scoring.

[Lin and Nozawa, Coral Reefs (2023)](https://doi.org/10.1007/s00338-023-02349-9), [S1 monitoring grid](https://static-content.springer.com/esm/art%3A10.1007%2Fs00338-023-02349-9/MediaObjects/338_2023_2349_MOESM1_ESM.docx), [S2 species dates](https://static-content.springer.com/esm/art%3A10.1007%2Fs00338-023-02349-9/MediaObjects/338_2023_2349_MOESM2_ESM.xlsx).
