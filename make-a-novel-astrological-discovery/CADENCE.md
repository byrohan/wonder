# A two-century check every five minutes

Using the seven traditional bodies, we classified 21,038,112 chart epochs (736,333,920 unordered triple-times) at five-minute intervals from 1900 through 2099. Times start at Gregorian midnight TT. The timescale, longitude definition, body list and reference kernel are the same as in the daily-noon census. The primary orb remains 6°.

| Five-minute result | 1900–1999 | 2000–2099 |
|---|---:|---:|
| Qualifying triple-times | 270,570 | 300,120 |
| Mixed triple-times | 37,942 | 27,564 |
| Tropical mixed fraction | **14.023%** | **9.184%** |
| Range over 288 daily observation times | 12.807–15.217% | 8.317–10.166% |
| Mean across all common zodiac origins | 13.060% | 13.323% |
| Distinct sampled episodes | 950 | 954 |
| Episodes seen at noon TT | 663 | 652 |
| Median sampled duration | 17 h 5 min | 16 h 55 min |

Every one of the 288 daily phases has a lower mixed fraction in 2000–2099. A second calculation with Moshier differed from JPL on 17 individual six-degree memberships and four mixed memberships across both centuries. All 6° episode counts shown in the table agreed. At 1° the noon series has zero mixed triple-times in either century, while the finer series has 78 and 34. At that tighter orb noon caught only 17/151 and 25/165 distinct grand-trine episodes.

An episode is a maximal run of qualifying five-minute samples for a particular triple, clipped at the century endpoints. Duration counts five minutes per sample. Shorter events and short gaps between samples can escape the five-minute grid. These are deterministic grid counts. A mixed fraction counts qualifying triple-times, so longer episodes carry more weight.

## Exactly integrating shifted sign grids

Each qualifying triple contributes one circular interval of possible zodiac origins that mix its elements. Sorting all interval endpoints and adding +1 on entry and −1 on exit recovers the number mixed for every origin in [0°,30°). For numerical verification the integrated count equals the sum of all the worst side errors.

Only 4.18% of possible origins gave a 2000–2099 mixed fraction as low as or lower than the tropical origin. Rotating both centuries **together**, 16.59% gave a second-minus-first difference at least as negative as the observed −4.839 percentage points. The common rotation preserves all shapes and date dependencies. These percentages describe a reference choice of sign-grid origin. Their interpretation does not require an assumption of independent dates.

## Reproduce

Install the JPL requirements and download DE440s as in the [daily census instructions](README.md). The direct catalog path stores only triples meeting the widest 8° cutoff. Year files are written atomically, so an interrupted build can resume with the same command.

```sh
.venv/bin/python catalog.py catalog 1900 2100 --engine de440s --kernel de440s.bsp
.venv/bin/python cadence.py catalog 1900 2100 --engine de440s --orbs 1 3 6 8 --compare
```

For the independent ephemeris comparison run the following commands. The comparison matches the epoch and the identities of all three bodies, so equal totals cannot hide offsetting differences.

```sh
.venv/bin/python catalog.py catalog 1900 2100 --engine moshier
.venv/bin/python compare_catalogs.py catalog 1900 2100 de440s moshier
```

[Five-minute reference counts](reference/modern-five-minute.json) · [Ephemeris disagreements](reference/modern-ephemeris-differences.json)
