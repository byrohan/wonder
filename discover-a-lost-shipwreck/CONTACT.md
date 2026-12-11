# Could the 1945 contact be the unnamed wreck?

There is a pre-salvage entry about 1.9 km away. Its measurements are compatible with the broad variation seen in the same historical records. They cannot establish a match. The entry has **no vessel name** and cannot independently identify *Vedamore*.

## How much do similar records move?

The [UK Hydrographic Office](https://www.admiralty.co.uk/access-data/marine-data) record nearest the [surveyed site](SEABED.md) describes a 360 ft (109.73 m) contact with an axis of 70°/250° in a July 1945 index. Its present coordinates are 1.846 km from the site. The actual position written in the old note gives **1.900 km** when interpreted directly on WGS84. This difference illustrates one reason to separate text and current chart coordinates.

In the regional extract, 223 entries mention the same file series, H109/45 including leading zeroes. Use the first compact position within 200 characters after its first marker, stopping at a different file number or later dated report. This yields 209 positions. Keep records with GPS positioning, an acoustic last sensor, detection since 1990 and neither dead nor lifted status. Compare the early position to the present position in that same record. The contact under study lacks a modern fix and is excluded.

| Group | Records | Median separation | 10th–90th percentile |
|---|---:|---:|---:|
| All comparable entries | 76 | 942 m | 271–2,762 m |
| Position within 100 characters | 74 | 917 m | 266–2,795 m |
| No “approx” in the parsed text | 69 | 932 m | 253–2,569 m |
| With two lengths | 35 | 952 m | 215–2,725 m |

**15 of 76** discrepancies are at least as large as the gap to this site. For the 35 length pairs, the middle half of modern sonar length divided by reported length spans 0.795–1.515. The modern catalogue length here gives 1.276. Nine entries have usable numeric reciprocal bearings and a modern orientation. Their median absolute difference modulo 180° is 25°. Association errors, precision, datum changes, different methods and occasional unrelated positions in the same record all affect these numbers. The records are conditioned on eventual detection. These are descriptive comparisons only.

## Does the geometry agree?

On the original MAL21_01 grid, take the [previous plane and patch method](SEABED.md), project the supported cell centres onto their first principal axis and measure the span. At 0.4–0.6 m minimum relief the axis is 89–92° from grid north over 150–166 m. At 0.7–0.8 m it is 79–81° over 76 m. At 1 m only a 35 m core remains.

I also measured the corresponding [GSI catalogue](https://data.gov.ie/dataset/infomar-shipwrecks) preview, a rendered graphic. Its plotted scale bar gives 450 m per 609 pixels. In the interior window specified in the code, keep green-channel values over 65 and at least 11 above blue, then vary the minimum red-minus-blue difference from −70 through +30. Exclude patches smaller than eight pixels. Two bright areas together span 90–95 m at 85–87°. Raising the cutoff to +40 drops the weaker patch and the span falls to 23 m. This checks sensitivity to the rendering, with **no** conversion of colours to depth. The plotted image may share source data with the survey grid. The comparison assumes north up and ignores small grid convergence and unknown historical bearing conventions.

The rough agreement keeps a shared object plausible. A nearby alternative or a mistaken early association would also fit. Even a positive association with the 1945 contact would leave the [salvage discrepancy](SALVAGE.md) unresolved. The strongest evidence for *Vedamore* remains the geometry of the [master's account](NAVIGATION.md).

## Reproduction

Use the [main environment](README.md). This downloads the inventories, the MAL21_01 grid and the public catalogue preview. The preview check stops if the source's SHA-256 changes because its scale and colours must be rechecked.

```sh
.venv/bin/python fetch.py
.venv/bin/python contact.py
```
