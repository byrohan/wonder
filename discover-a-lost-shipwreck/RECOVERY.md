# What would a negative scan rule out?

A failure to see *Vedamore* at the location reported in 1969 gives only weak evidence against that position. I tested the same detector on real wreck relief placed in the five [alternative search areas](SEABED.md). At half relief, the template from the unnamed site clears a score of six **9.8%** of the time in the 1969 area. In each of the other four areas it does so **at least 82.66%** of the time.

![Detection rates for the five test backgrounds at four strengths](results/recovery.png)

## Method

1. Select wrecks in the 12 extension surveys with GSI lengths 90–165 m and reported depths over 70 m. Of 29 eligible, 13 have a fully valid 101 × 101 pixel neighbourhood in a UTM 29N sheet with 5 m cells. Use the first qualifying sheet for each in sorted order. Also test the unnamed wreck from MAL21_01 separately.
2. Subtract a plane fitted to the 95–175 m annulus. Retain both positive and negative relief, including any local scour, seabed variation and measurement errors. Taper linearly from 85 m to zero at 110 m. Rotate uniformly, add a random sub-pixel translation, and resample bilinearly.
3. For each template and background, sample 2,048 centres uniformly by area out to 750 m, rounded to the nearest grid cell relative to the central pixel. Use a seeded generator (19170503). Add the signal at 100%, 50%, 25% and 0% strength to identical patches of the modern mosaic. This gives 143,360 placements and 573,440 scored patches.
4. Apply the original component detector in 505 m windows. Count hits within 50 m of each injection centre. Score six was chosen **after** inspecting the archival circles, just above their largest observed score. The blank controls therefore cannot provide an unbiased estimate of false positives. Also report scores of nine and hits without a score threshold in [the output table](results/recovery.csv).

## Results

Each cell is the percentage of placements scoring at least six. The analogue columns pool 13 templates with equal weight.

| Location | Candidate full | Candidate half | Others full | Others half |
|---|---:|---:|---:|---:|
| Historic contact | 99.95 | 82.67 | 99.06 | 89.07 |
| 1953 | 100 | 90.67 | 99.41 | 91.4 |
| 1969 | 75.15 | 9.77 | 76.57 | 42.7 |
| 1983 | 100 | 97.75 | 99.68 | 93.3 |
| 1985 | 100 | 97.66 | 99.73 | 93.1 |

At full strength, individual analogue templates score at least six in 33.35–91.5% of placements in the 1969 area. Requiring nine drops the full-strength candidate rate there to 28.4%. At quarter strength the candidate clears six in at most one trial in 2,048 per background. All zero-strength runs stay below six, although unfiltered hits are common on rough seabed.

## Limits

This evaluates the detector on processed grids. A depth addition does not reproduce how a survey system would measure, filter or merge a real wreck. It assumes additive topography and does not model burial or break-up. The candidate was chosen for its match to an earlier record and is conspicuous in one survey. Known wrecks with fully sampled neighbourhoods may also be unusually easy to detect. The control backgrounds and placements overlap, so the number of trials does not equal the number of independent sites. A closer inventory match, an archival correction, or a different grid can all change the interpretation. These rates cannot identify a vessel.

## Reproduction

Use the [README environment](README.md) and a fresh cache. This downloads roughly 2 GB of public INFOMAR inputs and reuses the [two mosaics](SEABED.md). The [extension manifest](results/extension.sha256) and [alternative-site report](SEABED.md) identify source files. The 2,048-draw run is used throughout. The script's lower default is for shorter tests.

```sh
.venv/bin/python fetch.py
.venv/bin/python recovery.py --draws 2048
```

To redraw the figure from the committed aggregate CSV, install Matplotlib 3.11.2 in the same environment and run `.venv/bin/python recovery_plot.py`.
