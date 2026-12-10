# What would a reef team actually put on its calendar?

Across 260 alerts in the broader CSD replay, planning the next two nights after each alert would have scheduled **92 distinct reef-nights** and covered **82 of 104** later first recorded target events. Planning the next three nights would have scheduled 130 reef-nights and covered 97. These are retrospective staffing comparisons. A date without a recorded spawn can still have had one.

| Calendar policy after an alert | Covered target firsts / 104 | Mean nights per scored target | Distinct planned reef-nights across all 260 alerts |
| --- | ---: | ---: | ---: |
| Next night | 54 | 1.00 | 50 |
| Next two nights | 82 | 2.00 | 92 |
| Next three nights | 97 | 3.00 | 130 |
| Target-only lunar model, original interval | 103 | 4.36 | 188 |
| Target-only lunar model, previously calibrated interval | 97 | 3.32 | 167 |
| Cue-adjusted lunar model, original interval | 103 | 4.30 | 187 |
| Cue-adjusted lunar model, previously calibrated interval | 98 | 3.31 | 165 |

The point forecast also distinguishes two sources of cue information. All three models know the reef, target, full moon, issue night, remaining dates and historical target phases. On the same 104 cases, the model blind to the cue's identity had MAE 0.644 nights. Adding a component based on historical co-occurrence with the specific cue gave 0.635. Shifting that component by the current cue's timing gave 0.615. Cue identity changed one median, and the timing adjustment changed two others. Each move improved by one night. The three changes describe these fitted models on this archive.

## Issuing the intervals

Before each test season we collect older paired forecast errors from cycles ending strictly before its freeze date. For each model, center its interval on the forecast median. Give the target errors from each issuing subsite/date total weight one, split equally among its targets. For V calibration visits, take the smallest integer radius with cumulative weight at least 0.8 × (V+1). Clip the interval to future dates in the lunar cycle. Use local history if it contains at least four such visits, then pool previously closed visits across sites. If both are too small, retain the model's original 10th–90th percentile interval. Fifty-nine scored alerts used local calibration, 36 used pooled calibration and nine used the original interval. The target is nominal 80% coverage. Shifts across sites and seasons and shared visits preclude an exchangeability guarantee.

Reported coverage counts a target only if its own forecast interval contains its first recorded date. Workload counts all announced intervals, including the 156 alerts without a subsequent target record. Multiple species on one reef-date require one planned reef-night. The cost assumes issued visits are retained, with no cancellation or travel constraints. The target-only calibrated rule scheduled 167 distinct reef-nights, 38 of which contained at least one eligible first. Incidental firsts on a planned reef-night are tabulated separately. No estimate of biological false alarm or staffing cost in money follows from this archive.

These policies were evaluated after the earlier retrospective matched-width diagnostic. Previously calibrated intervals are directly issuable and their achieved coverage can exceed or fall short of 80%. The two-night rule reached 78.8% event coverage (82.1% weighting issue visits equally). Repeated use of the CSD does not create a new external test.

```sh
python calibrated_watches.py
python -m unittest -v test_watches
git diff --exit-code -- results/watches
```

The outputs list all issued intervals, the latest permitted calibration cycle end, historical visit counts, unique scheduled reef-nights, point comparisons and site-level results.
