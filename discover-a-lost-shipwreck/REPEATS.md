# Does a second survey establish a wreck?

Two survey legs 17 years apart show a roughly 40 m feature at essentially the same spot. A check against surrounding ridges explains why this is insufficient for a wreck claim. This investigation also tests what repeated measurements mean across a much larger sample.

## Two vintages of the same seabed

Among unlisted pairings in CE07_02 and KRY24_01, I selected the highest geometric mean of the original scores divided by the square root of one plus the log of the product of the two neighbourhood counts. This deliberately favours conspicuous features in relatively sparse patches. The 2007 [survey report, PDF p. 48](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/CE/CE07_02_Report.pdf#page=48) records no identified wrecks. Both modern input archives are from [INFOMAR](https://www.infomar.ie/data).

| Quantity | 2007 survey | 2024 survey |
|---|---:|---:|
| Apparent length | 43.0 m | 40.3 m |
| Apparent width | 18.0 m | 17.4 m |
| Peak local relief | 4.0 m | 3.0 m |
| Elongated neighbours within 1 km | 283 | 150 |
| Of these, within 15° of the candidate axis | 130 | 68 |
| Of these neighbours, higher local relief than the candidate | 20 | 69 |

Centres differ by 1.68 m and the inferred axes by 4.32°. To characterise the setting, take elongated proposals at 50–1,000 m with length ≥15 m, aspect ratio ≥1.5 and local relief ≥0.8 m. About 45% in each survey run in much the same direction as the feature. Backscatter also shows bright adjacent relief. A persistent seabed feature in a field of aligned ridges is plausible. I found no diagnostic hull structure, and the feature should not be presented as a new wreck.

## Test across the first 75 legs

For each survey, keep components with peak high-pass relief ≥1 m, score ≥4, valid fraction ≥0.75, length ≥15 m and depth ≥5 m. Count same-location pairs in **different survey years** within 35 m. Call a pair remote if both centres are over 200 m from each of the three point inventories. A survey may contribute several components at one physical site. Some products can share data or repeat overlapping sheets, so a pair is not necessarily two independent observations.

| Measurement | Two case surveys | First 75 surveys |
|---|---:|---:|
| Input components after filters | 1,299 | 25,665 |
| Pairs in different years | 101 | 572 |
| Mean count after displacement | 13.25 | 23.08 |
| Central 95% of displaced counts | 1–25 | 8–41 |
| Remote pairs | 101 | 565 |
| Remote pairs passing consistency screen | 1 | 51 |
| Also elongated in both surveys | 0 | 23 |

For the displacement experiment, shift all later returns in a survey by the same random vector and compare with unshifted returns from earlier years. Use 2,048 draws, uniform by area over 150–500 m and seeded with 20261212. This breaks local registration while retaining within-survey clusters. The procedure does not recheck survey-edge coverage, and the remote label stays attached to its original position. This is a descriptive test for persistent relief. It cannot tell a ship from rock.

For the exploratory consistency screen, require centres within 10 m, at most five components within 200 m on each side including the detection itself, peaks over 1.5 m, axes agreeing within 12°, and a ratio of longer to shorter length no greater than 1.25. Require an aspect ratio ≥2.5 on both sides for the last row. Of the 51 consistent pairs, **37 come from one pair of survey products**. The highest scoring match across all 75, including catalogued sites, is near the known wreck of *Lusitania*. The concentration and multiple pairings preclude counting 51 distinct, independent discoveries.

## Reproduction

Use the [main environment](README.md). For the focused test, the following downloads and processes just two depth archives.

```sh
.venv/bin/python regional.py CE07_02 KRY24_01
.venv/bin/python repeat.py case
```

For the full first 75, use a separate empty cache. The rebuild spaces downloads by a minute, processes the largest sheet first and drops newly downloaded archives after analysis. Allow at least 75 minutes. Reuse local detection files when already available.

```sh
.venv/bin/python rebuild.py initial
.venv/bin/python repeat.py initial
```

These are the four pilot, twelve extension and [59 regional legs](REGIONAL.md). All inventory and survey sources are listed in the main report.
