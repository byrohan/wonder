# A second size match near the 1969 position

The mapped wreck remains the better lead for physical investigation in the data. A feature near the **conflicting 1969 report** appears to match *Vedamore* more closely on length and width alone. It has less than a metre of high-pass relief and matches the local ridge direction. This is a useful demonstration of how misleading a dimensional match can be.

## Direct comparison

Use the original MAL21_01 grid and its separate backscatter product from [INFOMAR](https://www.infomar.ie/data). Select unlisted components with at least 80% valid surroundings, depth ≥4 m, local relief ≥0.9 m, length ≥12 m, score ≥4 and centre over 200 m from each inventory. Within circles around the 1969 report, minimise the absolute log length ratio plus half the absolute log width ratio relative to the 136.6 × 14.6 m ship. This screen followed inspection of the data.

| Measure | At mapped site | Best match within 1 km | Best within 2 km |
|---|---:|---:|---:|
| From 1969 position | 19.343 km | 186 m | 1.637 km |
| Component dimensions | 40 × 25 m | 111 × 33 m | 144 × 16 m |
| High-pass relief | 5.43 m | 2.49 m | 0.96 m |
| Original blind score | 14.05 | 4.56 | 4.34 |
| Neighbours aligned within 15° | 0 of 0 | 65 of 118 | 13 of 15 |
| Central minus surrounding 98th percentile of backscatter | +2.31 | +1.67 | −0.93 |

The first column is the component closest to the mapped site, shown for comparison. Its compact core is much smaller than the 140 × 20 m catalogue footprint. The [full extent depends on threshold](SEABED.md). For alignment, count elongated proposals 100–1,000 m away with aspect ≥1.5, length ≥15 m and relief ≥0.8 m. For acoustic intensity, compare the central 25 m radius with an annulus at 100–160 m using the native values resampled by nearest neighbour at 2.5 m. This statistic is sensitive to scan geometry and processing. It cannot establish material or identity.

## How unusual is the size agreement?

Hold the features around the 1969 position fixed. Substitute intact length and width pairs from other [eligible UKHO histories](HISTORY.md) with positive beam. Count how many other vessels have an equal or better best match among the same features. No other vessel in this comparison needs to have sunk nearby.

| Search radius | Features | Minimum discrepancy | All other ships | Ships 90–190 m | Ships 120–150 m |
|---|---:|---:|---:|---:|---:|
| 1 km | 5 | 0.6190 | 248/422 | 87/102 | 35/37 |
| 2 km | 10 | 0.0964 | 13/422 | 11/102 | 10/37 |
| 3 km | 16 | 0.0964 | 13/422 | 11/102 | 10/37 |
| 5 km | 24 | 0.0964 | 13/422 | 11/102 | 10/37 |

The match appears much less exceptional among ships of similar length. These counts condition on this particular set of seabed features, the chosen search region and a post hoc score. They do not estimate the chance of *Vedamore* being here or elsewhere. A second, well documented fix or identification evidence would be needed to overturn the ambiguity.

## Reproduction

Use the [main environment](README.md) with a private cache. The Mallet depth and intensity archives total about 84 MB. The backscatter ZIP has SHA-256 `9c2e9a207e38799950da3ee05636678a8cade21f602c64b0c50bd92ad09585fe`. The [survey comparison](SEABED.md) gives the depth archive hash.

```sh
.venv/bin/python fetch.py
.venv/bin/python alternatives.py
```
