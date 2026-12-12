# How much can ship positions say about later coverage?

**The reconstructed 2018 chart puts R4 north outside the shading. A ship-distance cutoff alone cannot establish whether that location was searched.** In a separate 2025–26 check, two models fitted to one official area total yield very different maps. Both results suggest checking original mission files before using public proxies to exclude places. No operational coverage, discovery or impact probability is claimed.

## A mismatch between track dates and the area total

![2025−26 equal-area track-buffer comparison](results/ship_fit.png)

[Malaysia's Ministry of Transport](https://www.mot.gov.my/en/Kenyataan%20Media/Year%202026/MH370%20Search%20Operation%202025-2026%20-%20Update%20to%20Families.pdf) reports approximately **7,571 km²** under the agreement over March 25–28, 2025 and December 31, 2025 through January 23, 2026. It separately acknowledges additional work before signature. The [open map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874) uses the figure to calibrate a buffer around *all* slow sections, including the earlier operations. It labels the product approximate. The extra work is potentially real. The full-season total for fitting all those sections is unknown.

I rebuilt the geometry in Python. For successive observations in a single trip, both strictly inside 88–100°E and 40–30°S, require a gap up to 2.5 hours and infer speed from distance divided by elapsed time. Use the mean-radius spherical distance and a threshold strictly below 5 knots, following the open map's published selection. The result contains 876 one-hour intervals. Classify by midpoint, taking the dates as inclusive. UTC, UTC+6 and UTC+8 allow for uncertainty in the reporting clock.

| Assumption | Inside reported dates | Outside dates | Area unique to other dates at 2.5 km width |
|---|---:|---:|---:|
| UTC | 518 | 358 | 3,489 km² |
| UTC+6 | 526 | 350 | 3,422 km² |
| UTC+8 | 528 | 348 | 3,361 km² |

Of the 358 extra UTC intervals, 354 precede signing. Results at 5 knots are unchanged with WGS84 geodesics or a one-hour maximum gap. With round 2.5 km buffers either side of each chord in an equal-area projection the union measures 7,759 km² versus the original grid approximation of 7,502 km². Their intersection over union is 0.910. These differences quantify the effect of changing geometry algorithms. The ship tracks cannot be treated as straight lines between widely separated fixes. A six-hour in-region gap in February is excluded.

**Fit the total twice.** Vary the radius continuously until the union reaches 7,571 km². The all-dates fit needs 2.434 km and the UTC contract dates 4.808 km. Only **4,234 km²** overlap. Each has **3,337 km²** missing from the other (44.1% of each). Intersection over union is 0.388. Repeating at 3 or 7 knots gives 0.380 and 0.427. The area fit shows why there is no unique interpretation. It does not estimate where additional survey work occurred or indicate which boundary is correct. [Date counts and area partitions](results/ship_calibration.csv) · [Matched totals](results/ship_fit.csv)

## Test against an earlier search with public charts

![Comparison with Site 1 shading](results/ship_reference.png)

The 2018 government's Site 1 diagrams give a way to test a distance rule before relying on one in 2025–26. Ship, terrain, underwater vehicles, crews, conditions, missions and tracking quality could all differ. Results are a diagnostic of missing information and should not be transferred as a calibrated radius for another campaign.

1. Use the public Malaysian operational updates [10](https://web.archive.org/web/20210411182714id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=132:3-april-2018-english-version) and [18](https://web.archive.org/web/20190920215828id_/http://mh370.gov.my/en/mh370-underwater-search-2018?download=150:29-may-2018-english-version), dated April 3 and May 29. Verify their hashes, extract the embedded Site 1 panels of Diagram 2 and independently place eight graticule crosses. Omit the ambiguous central crossing at the drawn boundary. Fit an affine from pixel centres to UTM 46S. The residual RMS is 580 m and 394 m, with respective worst leave-one-out residuals of 1,683 m and 1,141 m. Pixels are roughly 0.9–1.3 km wide. The two reports reuse the same mapping and are correlated.
2. Detect the pale green survey shading using Euclidean RGB distance ≤35 to (169, 207, 194), the common interior colour. Close gaps up to two iterations, open once, then drop components under 50 pixels. Repeat with thresholds 8, 20, 50 and 65 and leave out each control in turn. Colour and registration choices intentionally test uncertainty at outlines and labels. The area varies substantially. The original progress shading is already coarse and could omit internal gaps.
3. Measure distances to the slow segments of Seabed Constructor from January 22 up to each update cutoff (April 1 or May 27 inclusive, UTC). At the primary threshold only **22.0% and 20.6%** of shaded pixel centres are within 2.5 km. At 5 km the figures are 42.0% and 41.5%. Even including vessel transits at all sampled speeds below 99 knots gives just 52.3% and 52.5% at 2.5 km. The 2018 positions have a 79-hour hole from January 31 to February 4. Vehicle separation, missing ship fixes and schematic shading can all contribute. This measures overlap with the public label, not real detection performance.

## Records priorities

* **Northern blank, 33.87390°S 94.45410°E.** The closest progress shading is 15.87 km away in Update 10 and 16.83 km in Update 18 at the primary settings. Over the 90 chart, colour and fit combinations the centre is 13.07–18.18 km away. The closest point of the simplified blank outline stays at least 12.39 km away. All twelve R15 rectangle centres stay at least 12.07 km from the extracted shading. A digitisation error of one or two pixels cannot bridge that separation.
* The nearest 2018 slow segment lies 16.34 km from that centre. In the two panels **10.4% and 8.0%** of the shaded samples are at least as far from a slow segment. These are *fractions of mapped pixels*. They are not the chance of survey at R4 north. In 2025–26 the closest slow segment is 42.85 km away. A March 28 transit passes about 8.05 km away on a straight-line interpolation at 8.6 knots, which cannot establish a survey.
* **Southern blank, 37.94154°S 87.82790°E.** Outside both Site 1 panels, so no extrapolated colour classification is assigned. The closest slow lines within the fixed selection box are hundreds of kilometres away. The box itself stops at 88°E, so ship distances in this test are explicitly regional. [All trips and cutoffs](results/ship_distances.csv) include one separately dated incomplete December 2026 snapshot through December 12 at 04:30 UTC. No forecast or result of ongoing operations is inferred.
* **Smaller margins matter.** At the primary settings R4 rank 3 changes from about 3 km inside the first panel's shading to within 20 m of the edge in the later panel. The precision here only describes calculations on fixed rasters. Several blanks are too close for a reliable binary classification.

[All 90 fits](results/map_fits.csv) · [Other R4 sites in the panels](results/later_blanks.csv) · [Pixel-distance controls](results/ship_reference.csv)

## Reproduction and credits

The 5,393 time, latitude and longitude records from seven completed trips match [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) time and position sequences exactly. The check parses JSON data without executing scripts. [Per-trip hashes](results/track_inputs.csv). CAPTION does not identify its underlying AIS provider. Positions are used with credit, with no claim to license or redistribute them. Archive addresses, checksums, dated position snapshots and the heuristic specification are from Frederik Lilani's [open search map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), CC BY 4.0 except for third-party inputs. Credit also to [Global Fishing Watch](https://globalfishingwatch.org/) for the underlying map's separate loitering-event information, noncommercial use with attribution. The analysis reimplements the track selection and chart registration independently. No raw tracks or government PDF pages are bundled.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r drift-requirements.txt
.venv/bin/python -m unittest test_tracks
.venv/bin/python run_later.py both
```

Replace `both` by `2025` or `2018` for one experiment. For offline review use the linked CSVs. Rebuilding the 2018 figures requires the two public archived PDFs. The earlier maps and sites used for context and comparison are pinned in this repository.
