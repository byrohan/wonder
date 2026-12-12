# Can the public barnacle files be joined by particle number?

**I could not reproduce the five leading February paths by joining the posted score and trajectory tables on their IDs.** The published supplemental plot also disagrees with the temperatures for those IDs. Obtain the precise run, ID mapping, temporal preprocessing and score definition before using these paths to favour a search latitude. This is a reproducibility limit for the public files. It does not show that the shell measurements are wrong, or establish what data the researchers used.

## February audit

[Al-Qattan et al. (2023), sections 2.6 and 3.2](https://doi.org/10.1029/2023AV000915) report a method demonstration based on A2-G1, a barnacle on the recovered flaperon. The 154-day history covers **only the last part** of the roughly 508 days before discovery. Use [Herbert (2023), USF, version 4](https://doi.org/10.17632/nr4vt4h8gt.4). The following are measurements of those files.

| Published table ID | Posted score | Recomputed daily score | Relaxed lower bound | Rank by daily score | Maximum longitude |
|---|---:|---:|---:|---:|---:|
| 2632 | 2.77 | 17.39 | 15.12 | 1,180 | 77.535°E |
| 2410 | 2.79 | 24.37 | 21.74 | 9,776 | 64.990°E |
| 3003 | 2.97 | 26.62 | 24.13 | 13,528 | 76.799°E |
| 7228 | 3.04 | 28.61 | 26.18 | 16,826 | 65.520°E |
| 3306 | 3.07 | 21.52 | 19.04 | 4,772 | 77.400°E |

[Computed values](results/reported_five.csv) · [Figure extraction tests](results/s4_sensitivity.csv) · [Interpolation differences](results/isotope_comparison.csv)

* **Direct geographic test.** Three of the five same-ID tracks in the February CSV extend beyond 76°E. This conflicts with the paper's description of the top tracks staying west of 70°E, independently of scoring conventions. They reach more than 2,200 km from a common comparison point near the northeast coast of Réunion (55.65°E, 20.94°S). None of the five ends within 220 km of that point. The reference point and a distance threshold do not model landfall.
* **Direct temperature test.** The five IDs match the legend in supplemental Figure S4. Read exact RGB traces from the embedded 3,993 × 2,070 plot at integer days using its reversed x axis and 19–28 °C y scale. Exclude the legend, non-visible or ambiguous strokes. Using the visible 132–151 days per ID, RMS differences to 00 UTC CSV temperatures are 1.35–2.47 °C. Varying registration by ±5 pixels and using noon or same-day means instead gives at least 1.33 °C across tests. Axis choices, obscured strokes and line thickness limit this comparison.
* **Conditional score test.** Following the stated method, use the [standard tslearn DTW definition](https://tslearn.readthedocs.io/en/stable/gen_modules/metrics/tslearn.metrics.dtw.html), square root of the minimum sum of squared discrepancies, raw °C, endpoint constraints, no normalisation and radius 3 days. Take 00 UTC values against the 155-point daily isotope file, assigning infinity to incomplete temperature sequences. The five lowest scores among 49,248 complete midnight series belong to 384, 33268, 7014, 14625 and 33265. Minimum 6.860. The finite same-ID correlation with posted scores is 0.0087. Normalisation, missing data treatment or different calendars could change scores.
* **Relaxed bound.** For each of the first 154 days, allow any temperature between the minimum and maximum of midnight, noon and next midnight. Allow any target temperature within the local ±3-day isotope envelope. Sum squared distances between those two intervals and take the square root. Every legal warp must visit each day at least once, and even an unconstrained choice within an interval cannot beat its minimum distance to the other interval. Ignoring order, repetitions and the final endpoint can only lower cost. The smallest of the five bounds is 15.12, or 13.29 when allowing ±7 days. The statement is conditional on a raw-temperature daily DTW. Applying the same reasoning to visible S4 strokes with an illustrative ±0.1 °C tolerance gives at least 7.98 across registration tests.
* **Interpolation check.** The 49 nonblank dated entries in Isotope_day2 are unevenly spaced. Simple calendar interpolation disagrees with Isotope_day_interpolate by more than 0.01 °C on 17 days. On April 2 the respective entries are 23.02 and 23.55 °C. Replacing the daily series by linear interpolation with the last value carried forward leaves the same five recomputed leaders. That mismatch alone cannot explain this result.

## Reproduction

Run with Python 3.13 and a C++17 compiler on macOS or Linux from this directory, in the environment from [README](README.md). The first command checks the native DTW kernel against a separate full cost matrix. The second fetches the February data (~1.83 GB), two isotope tables, scores and the supplementary document, then writes the tables. Raw 12-hour timestamps and contiguous IDs are verified before reshaping. The local float32 cache represents the archived temperature values. Remove `cache/lepas/*.npy` to rebuild the derived arrays if changing versions.

```sh
.venv/bin/python warp.py
.venv/bin/python evidence.py
```

Source credit for all derived thermal and trajectory statistics here is Gregory Herbert (2023), *Numerical modeling of MH370 flaperon drift based on barnacle geochemical data*, University of South Florida, V4, DOI 10.17632/nr4vt4h8gt.4, [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/), and Al-Qattan et al. (2023), AGU Advances. New analyses include re-indexing, distance measurements, interpolation comparisons, curve digitisation and re-scoring. No raw trajectory files or original figures are redistributed.

## Do the January and April score files correspond to their named trajectories?

**The strongest repeating patterns are cross-dated.** This gives a second way to diagnose the join, independent of temperature calibrations. It does not justify fixing it by swapping filenames.

* For January there are 6,534 distinct starting coordinate pairs among 50,000. Every ID with a predecessor 6,534 rows earlier has exactly the same launch coordinates. In April that same rule holds at 5,650. February has 6,233 pairs with 99.69% agreement at that lag. Input timestamps run from each named 2015 date to July 29 in unbroken 12-hour steps.
* Compute Pearson correlation between the ordered score table and itself at every ID separation of 1,000–20,000 using the overlapping records, median substitution for infinity in this test only. The January table's three largest correlations are at **16,950, 11,300 and 5,650**, all multiples of the April repeat. The April table peaks at **6,534, 13,068 and 19,602**, all multiples of the January repeat. The first corresponding peaks have r = 0.9125 and 0.9120. February gives no equivalent peak at its own repeat. [Computed repetitions](results/repeats.csv)
* Independently recompute raw daily DTW with 00 UTC values, stretching the daily target uniformly over the given duration. Compare the resulting scores to all three tables by ID using finite pairs. This is a diagnostic, without assuming this preprocessing matches that used by the authors.

| Trajectories | January scores | February scores | April scores |
|---|---:|---:|---:|
| January | −0.008 | −0.020 | **0.738** |
| February | −0.006 | 0.009 | −0.005 |
| April | **0.762** | 0.003 | −0.006 |

* Subtract each launch position's mean among valid pairs. Cross-date correlations persist at 0.357 and 0.257. Rotate the table scores within each launch cell by one valid ID and they become −0.061 and −0.030. Yet the original cross-date median absolute differences in score are 18.45 and 5.65. This is evidence of related ordering, not a complete recovery. [All 63 comparisons](results/pairings.csv) include noon, mean, twice-daily, unrestricted and unequal-length comparisons. Unrestricted warping weakens the pattern. No same-date absolute correlation exceeds 0.014.
* These are descriptive results for dependent simulations. They do not authenticate IDs or assign probabilities to trajectories. Repeated coordinates, common seeds, unarchived simulations, time resampling and table labels are all worth checking.

Run `.venv/bin/python pairs.py` to fetch and process all three CSV sets (~5.49 GB total plus local caches). For the unequal-length sensitivity variant the band extends by the difference in array lengths on the longer side. It is a software test without a strict three-day physical interpretation.
