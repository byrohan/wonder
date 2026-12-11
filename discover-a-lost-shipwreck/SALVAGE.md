# Is the gap to the 1953 salvage report small?

**There is real counterevidence here.** The gap between the surveyed candidate and the 1953 *Vedamore* position is greater than in any of 16 pre-1960 comparison records. That reference set is small, and only two of those 16 positions share the coarse numerical precision of the 1953 report.

## Can rounding alone account for the gap?

The 1953 and 1969 reports are both on whole minutes of latitude and longitude. The latitude is identical, while longitude differs by exactly 17 arcminutes. No assumption of independent fixes is justified. If each component was rounded to the nearest minute, the unrounded position must lie within ±0.5 minute on each axis. I minimised WGS84 geodesic distance to the resulting rectangle, checking all four sides and corners.

| Report in the *Vedamore* history | Distance to the surveyed point | Smallest possible after rounding |
|---|---:|---:|
| 1953 | 1.493 km | 0.487 km |
| 1969 | 19.351 km | 18.725 km |

Rounding alone cannot place either fix at the unnamed wreck. The minimum is conditional on rounding to nearest, using the same datum, and treating the plotted site as exact. A work area, a buoy and the wreck itself need not coincide. The [earlier reconstruction](NAVIGATION.md) used UTM distances for comparison with the survey grids, explaining small differences here.

## How large are discrepancies elsewhere?

Use the full [UKHO wreck download](https://www.admiralty.co.uk/access-data/marine-data) rather than limiting the test to the pilot area. Look for Beazley or Beasley in the survey notes, then the closest preceding compact coordinate pair within 290 characters, without an intervening dotted date or another matching surname. Use the last preceding dotted date to retain entries from 1930–1994. The result is a set of position mentions near references to the salvor. A name nearby cannot establish who measured a position or what instrument was used.

From 485 records with a matching surname, the parser keeps 327 mentions. For a modern comparison, require a GPS positioning method, an acoustic last sensor, detection in 1990 or later, and no dead or lifted status. This leaves 142 mentions in 134 records. Retain the earliest year in each record and the first appearance in a tied year. Compare with that same record's present position. The *Vedamore* record is excluded by these criteria.

| Historical mentions | Records | Median gap | 90th percentile | At least 1.493 km |
|---|---:|---:|---:|---:|
| Full comparison | 134 | 433 m | 3.712 km | 38 |
| Before 1960 | 16 | 216 m | 432 m | 0 |
| Both coordinates on whole minutes | 12 | 3.496 km | 22.913 km | 7 |
| All other precision | 122 | 404 m | 3.087 km | 31 |
| Shorter clauses | 112 | 476 m | 3.781 km | 36 |

Counts use unrounded cutoffs. The early group's maximum is 1.127 km. Twelve of those 16 entries are from 1954, and eleven mention Decca. The whole-minute sample has just two pre-1960 records. It also contains reports of other kinds, including a reported sinking position. It would be misleading to use the whole-minute median to excuse the 1953 discrepancy.

Eight differences exceed 10 km. One differs in latitude by almost exactly five degrees. Transcription or association errors, reports about different objects, approximate positions and text parsing can dominate the tails. The [output table](results/salvage.csv) shows two wording filters and the result of dropping gaps above 10 km. These descriptive values are neither a navigation error distribution nor the odds of a match. The comparison is conditioned on eventual acoustic redetection, excluding exactly the type of dead record under investigation.

## What changes

The strongest result remains a consistent reading of two directions in one 1917 cable. The late historical positions disagree, the early fix needs more than ordinary minute rounding, and the [surveyed length](SEABED.md) is sensitive to threshold. An identification would require independent archival or diagnostic evidence.

Run with the [README environment](README.md) and the standard inventory extract.

```sh
.venv/bin/python fetch.py
.venv/bin/python salvage.py
```
