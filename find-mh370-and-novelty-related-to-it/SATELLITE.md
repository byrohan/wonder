# How independent are the 23 March Pléiades candidates?

**One group accounts for every close pair among the 12 objects rated most likely to be human-made.** Pléiades scene 4, points 2–5, span 251.29 m. They generate all six class-5 pairs within 500 m in the four images. No other class-5 pair lies within that distance. A drift analysis that counts each point as independent gives this one small patch one-third of the top group's weight.

This does not establish the objects' identities. A real debris cluster, locally similar natural features and the visual selection procedure can all produce dependence. [Geoscience Australia, Minchin et al. 2017](https://pid.geoscience.gov.au/dataset/ga/111041) already reported the northeast concentration. The calculation here asks how much the very local pattern survives deleting one group.

## Source audit

The program extracts all 70 records from GA Record 2017/13, Tables 1–4. I checked the printed entry for Table 2, point 12, whose published latitude is outside the allowable range. The code swaps its two coordinates to 35.275048°S, 91.297750°E and leaves all visual ratings intact.

| Scene | Probably natural | Possibly natural | Uncertain | Possibly human-made | Probably human-made |
|---|---:|---:|---:|---:|---:|
| 1, southwest | 1 | 3 | 4 | 2 | 1 |
| 2, southeast | 1 | 4 | 1 | 6 | 0 |
| 3, northwest | 0 | 3 | 5 | 1 | 2 |
| 4, northeast | 0 | 2 | 7 | 18 | 9 |
| **Total** | **2** | **12** | **17** | **27** | **12** |

The visible rows give 27 class-4 objects. [CSIRO Part III, §2.1](https://www.atsb.gov.au/sites/default/files/media/5773371/mh370_csiro-ocean-drift-iiil.pdf) mentions 28. I use the printed rows without guessing which entry accounts for the discrepancy. The class-5 count agrees.

## Diagnostic with matched image controls

Keep all detection coordinates and the class totals of each image fixed. Randomly reassign the class-5 marks within each image. Count close pairs on the WGS84 ellipsoid at 10 radii from 50 m through 10 km. Compare the smallest upper-tail rank to the same statistic in 200,000 random assignments, seed 3700323. This corrects for searching the stated radii, not for developing the analysis after seeing the data.

| Diagnostic | Fraction at least as extreme, after scanning radii |
|---|---:|
| All 12 class-5 marks | 0.00676 |
| Also fix counts by pixel-size group in each scene (cut points 150 and 250) | 0.00770 |
| Omit scene 4, points 2–5 | 0.35278 |
| Broaden to all 39 class-4 and class-5 marks | 0.01749 |

An exact check at 300 m is possible. In scene 4, the distance graph has one complete four-point group and three separate pairs. No other scene can supply a class-5 pair this close given its locations and number of marks. To produce six or more pairs, all four group members must be marked or three must be marked along with all six members of the separate pairs. Of 94,143,280 possible nine-mark assignments in scene 4, 201,380 qualify (0.0021391). The corresponding simulation gives 0.002205 before scanning radii.

**Why this is a sensitivity diagnostic only.** GA explicitly considered proximity to similar objects during rating (printed p. 9). Random reassignment breaks that relationship by design. These fractions are neither a discovery significance nor probabilities that objects belong to MH370. Removing the quartet is a post-hoc influence check. For physical modelling, report one weight for the group as well as individual weights and retain the other detections from the same image as controls.

## Reproduction

From this folder, using the Python environment from the README, run

```sh
.venv/bin/python -m pip install -r drift-requirements.txt
.venv/bin/python -m unittest -v test_clustering
.venv/bin/python objects.py
.venv/bin/python clustering.py
```

[Near pairs](results/nearby.csv) · [All scales and controls](results/object_pairs.csv). The source is a pinned 17 MB [public report](https://d28rz98at9flks.cloudfront.net/111041/Rec2017_013.pdf), © Commonwealth of Australia (Geoscience Australia) 2017, CC BY 4.0, tables extracted and distances/statistics derived here. The underlying images credited to CNES are not redistributed.
