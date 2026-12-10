# A frozen test at Landaa Giraavaru, Maldives

One cue–target pair qualified from the earlier survey. *Acropora plantaginea* had been recorded two nights before *A. squarrosa* in November 2021 and one night before it in November 2022. In the later survey's sole eligible target event, both were recorded on **21 November 2024**. The pair gave zero advance notices in one opportunity. Two other alerts, on 31 March and 19 October 2024, have no corresponding recorded target within their cycles. There are zero paired forecasts to score for date error or window coverage.

This tests whether the CSD selection and forecast **procedure** transfers to a new reef after fitting its parameters locally. It also measures how few alerts a two-season recurrence requirement can yield. One recorded target first cannot identify an effect on date accuracy.

## Sources and design

The training file is Supplemental Information 1 of Monfared et al. (2023), containing 1,200 individual observations across two atolls. Landaa Giraavaru's 490 *Acropora* records include both wild and restoration colonies. Restricting to observed release times and names in the CSD v1 nomenclature table retains 424 observations from 2021–23. The earlier study surveyed several zones of the same island house reef with particular focus on the southern near-shore area. No pair met the recurrence rule within an individual training zone. The island-level pool qualified one. [Study and data](https://doi.org/10.7717/peerj.16315/supp-1)

The test file is Supplementary Table 1 of Errington, Moody and Le Berre (2025). It includes 467 observations from a southern near-shore reef of the same island in 2024–25. Of 179 *Acropora* observations, 161 have a named species matching the CSD list and a recorded release time. Exclude one unrecognized spelling and 17 missing release times. The study added other genera, but these could not have been selected in training. The two files have disjoint dates. The test samples a smaller area than the training pool. [Study](https://doi.org/10.3389/fmars.2025.1646721) · [Data](https://doi.org/10.3389/fmars.2025.1646721.s001)

Apply the original ranking rule, data cutoff, same-night clock, window limits and metrics. Freeze all parameters using the original training survey and hold them fixed throughout both test years. Derive local full-moon dates for both sources from PyEphem at UTC+5. This avoids pooling different published phase conventions. Of the 161 retained test rows, 138 have a signed offset one day smaller than the reported phase, while 23 agree. Civil dates, on which pair order depends, are taken directly from the source.

Both surveys timed field visits around expected spawning periods. The second study also changed its monitoring during the 2024 bleaching event. The worksheets list spawning observations and do not enumerate all monitored species on all unsuccessful dives. A missing target is unverified. The separate 2025 PeerJ paper by Sheridan et al. reuses the earlier campaign and releases a daily genus-level CSV, so it contributes no independent species-level records here. [Sheridan et al. daily supplement](https://doi.org/10.7717/peerj.19447/supp-4)

## Reproduce

From this folder, after installing requirements.txt, run the following commands.

```sh
.venv/bin/python maldives.py
.venv/bin/python verify.py results/maldives --first-season 2024 --freeze-by 2023-12-17
git diff --exit-code -- results/maldives
```

The checker reconstructs the one selected pair for both test seasons, all five eligible policy/cycle rows, both alerts and the same-night tie. Source row references are included in results/maldives/recorded_nights.csv. Unpopulated width files have column headers only. Both surveys' data are attributed to their authors and used under CC BY. The harvest scripts fetch the original data and check their SHA-256 hashes.
