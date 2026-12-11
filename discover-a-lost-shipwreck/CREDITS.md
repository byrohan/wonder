# Sensitivity to shared survey credits

The original benchmarks use exact string equality between a GSI site's survey field and the survey's ID. This misses entries that name several surveys and those that add a qualifier. I checked a second rule on the first 75 legs. I kept the original benchmark intact.

## What changes

| Group | Additional credits | Covered credits | Hits within 50 m | Top-ten hits | Expected from local shifts |
|---|---:|---:|---:|---:|---:|
| Pilot | 8 | 5 | 3 | 3 | 1.012 |
| Extension | 12 | 8 | 7 | 3 | 1.554 |
| Regional | 39 | 35 | 25 | 12 | 1.166 |
| Total | 59 | 48 | 35 | 18 | 3.732 |

The 59 additional site–survey pairings involve 18 legs and **51 distinct GSI references**. Eight references occur in two legs. Count a site as covered if any credited leg covers it, and as found only if the *same leg* both covers and detects it. That leaves **33 of 46** covered sites found, 16 in a top ten. All 48 covered pairings have a valid control set. The shifted expectation in the table is per pairing, so it cannot be compared directly with the deduplicated total.

On the first 75 legs the original exact-string result was **218 of 254** covered records, or 85.8%. Adding the 46 newly eligible covered references gives **251 of 300**, or 83.7%. These references are distinct catalogue entries, which can still represent related physical sites. Selection by survey credit omits wrecks only identifiable from a different overlapping leg.

## Rule and checks

Match complete survey identifiers with no adjacent letter, number or underscore, excluding exact matches already counted. This deliberately does not expand abbreviated suffixes. A written first ID in a string such as `CV04_01/02` can count, while the shorthand second ID cannot. No fuzzy matches. For each added pairing, retest centre coverage on the actual depth grid and reuse the [original detector and local controls](README.md). The more inclusive rule still excludes unresolved aliases, missing credits and unlocated losses.

## Reproduction

After the [main setup](README.md), run the following. An empty cache downloads only the relevant inventories and 18 depth products. Survey downloads are spaced by 105 seconds, so allow at least half an hour. The program reuses existing detections but needs the source rasters to check coverage. Per-reference intermediate results stay local.

```sh
.venv/bin/python shared_credits.py
.venv/bin/python shared_credits.py --summary
```
