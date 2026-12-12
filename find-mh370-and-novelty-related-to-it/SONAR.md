# Enclosed blanks in the public MH370 sonar mosaics

## What to check in the original survey records

Two locations clear a deliberately demanding screen. Both are enclosed blank patches big enough for a 300 m radius circle in the released 5 m imagery, and both centres fall more than 3 km outside the traced 2018 coverage. The 300 m screen selects wide gaps and was chosen after looking at the results. Full tables below allow other cutoffs. These are **records checks**, with no claim that the sites were overlooked by search crews or contain debris.

![Two candidate records checks, with native sonar and bathymetry](results/sites.png)

| Raster hole by area | WGS84 centre of a large blank circle | Enclosed blank (km²) | Conservative radius at that centre | Distance to 40,000 ft reference arc | Distance outside 2018 tracing |
|---|---|---:|---:|---:|---:|
| 6 | 33.87390° S, 94.45410° E | 1.487 | ≥358 m | 4.64 NM | 15.8 km |
| 7 | 37.94154° S, 87.82790° E | 0.864 | ≥366 m | 17.77 NM | 379.4 km |

These sites are respectively 37.6 and 101.8 km from the nearest of the public map's 40 gap polygons. Both lie in smaller gaps in the underlying mapped union. They are absent from that **list**, not necessarily from investigators' records. The ranks here index blank components by area. They are independent of the gap IDs in [the vector audit](README.md).

* **6** lies on a slope in the Go Phoenix synthetic aperture product. The ship DEM gives ~4,377 m water depth and a local gradient of ~29°. Check line ends, terrain avoidance, shadow classification, multibeam coverage and later infill. The straight-edged blank crosses steep relief. Steepness and missing imagery could have the same cause.
* **7** lies in the Fugro deep-tow side-scan product at ~3,704 m depth. The largely rectangular void suggests checking missing export tiles and line segments before drawing conclusions from its size.
* The other two >300 m sites (ranks 1 and 4) lie inside coarse 2018 shading but within ~2 km of its edge. A 3 km position uncertainty makes their later coverage ambiguous. Reducing the clearance threshold to 200 m admits two more outside the 3 km buffer, ranks 11 and 14. [All 44 tested centres](results/clearance.csv) are included to avoid relying on a single cutoff.

A useful falsifier is any original line, quality assessment or independent survey showing adequate imaging at these coordinates, including later Ocean Infinity work. The public mosaics are a visualisation product. A blank could reflect processing, filtering, a missing source line, editing, an omitted sensor product or a real acquisition gap. Nonblank pixels also do not guarantee high-quality imaging. Sparse ship tracks cannot settle this question. No search probability is calculated.

## Full scan

I streamed all four full-resolution GeoTIFFs without using overviews. The common grid has 25,000 samples per degree, 85–96.5°E and 32.5–40.2°S, for 55,343,750,000 cells. Each cell uses the native value containing its centre, without interpolation. The sample interval is smaller than both original pixel dimensions for all four products. I computed areas by integrating the WGS84 surface element between row boundaries. Every edge of the grid is clear of imagery.

The program stores horizontal blank runs. Overlapping runs on successive lines form a graph. For the primary test, even a diagonal path to the outside disqualifies a hole. I also require side contact in a second pass. A grid shifted by half a sample in both axes tests sensitivity to registration. Sizes here refer to absent pixels only.

| Measurement | Main grid | Half-cell shift |
|---|---:|---:|
| Combined nonblank area, km² | 120,536.73 | 120,536.78 |
| Enclosed blanks, diagonal exits allowed, km² | 81.79 | 81.74 |
| Enclosed blanks, side exits only, km² | 81.90 | 81.85 |
| Enclosed blank inside the 40 published shapes, km² | 7.40 | 7.40 |
| Open blank inside the 40 shapes, km² | 801.51 | 801.49 |
| Peak cell-centre radius ≥100 m, diagonal exits allowed | 34 | 36 |

The 40 shapes cover 822.55 km² on the main grid versus 822.36 km² using vectors, due to boundary sampling. Do not compare the full 81.79 km² directly with the 7.40 km² subset. Most small voids are missing from simplified maps. On the main grid, 758 components ≥1 hectare account for 48.54 km². The count of tiny components is highly sensitive to diagonal connectivity. The largest five by **radius** are all >280 m. Both headline patches retain their area ranks with the shifted grid, with peak radii within 2 m and centres within 25 m.

### Calibration and checks

1. The [GA 2022 review](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf), pp. 5–9, reported about 4,900 km² of high-resolution data within 40 NM of 33.177°S, 95.3°E. A WGS84 geodesic circle gives **4,884.86 km²** of nonblank imagery. Agreement in scale is encouraging. The 10.07 km² of enclosed blank pixels there captures only one aspect of coverage. GA's 72.79 km² includes reduced detection quality, shadow and other classes. This check does not endorse the proposed location that motivated the review.
2. Zero is the background value for deep tow, AUV and Go Phoenix. Two products lack an explicit no-data tag. DHJ has 256 as the tag and also has extensive zero fill. The primary mask treats both as absent, consistent with [Lilani's handling](https://github.com/lilani-dk/mh370-open-search-map/blob/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/src/sonar-scan.js). Keeping DHJ zeros as data changes 12 of the 44 native distances, **none** of the largest seven by radius. See [alternate native readings](results/native_check.csv).
3. The discrete Euclidean distance transform uses the row and column scales near each component centre. I retained centres with estimated radius ≥95 m and recomputed their nearest nonblank pixels in every original file using a local azimuthal equidistant projection. Subtracting 5 m covers the native pixel half-diagonal. This lower bound applies to pixel support on the released grid. It does not include underwater navigation errors. A separate program directly decodes compressed TIFF tiles with zlib and uses ellipsoidal geodesics. It agrees within 1 cm for all 44 fixed locations. That precision is numerical only.
4. The [ATSB operational report](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf) discusses 100×100 and 200×200 m scales and a ~600×200 m AF447 field. I tested a 200 m square at any rotation using its circumcircle, then a 600×200 m rectangle at bearings every 5° at each centre. Six sites have positive clearance for at least one rectangle orientation. At 6 and 7, remaining margins are ≥236 and ≥85 m respectively. Allowing a further 100 m shift leaves only 6 among those outside the 2018 buffer for the tested rectangle fits. Failure at a selected centre cannot rule out a fit elsewhere. The templates are scale tests only.
5. [Additional overlays](results/context.csv) give signed distances (negative inside) to coarse polygons, and distances to points. The 2018 shading combines traced Malaysian operational maps. Later polygons use the open map's widened slow-ship or loitering proxies, through January 2026 and a **single** December 2026 day. Entries are snapshots at the pinned commit. AUVs can work far from their support ships. The 3 km buffer is a stress test, not a confidence interval.

## Reproduce from this directory

Use the environment in the [README](README.md). Allow ~14 GB temporary free space. The fetcher downloads a 5.74 GB public ZIP, checks each extracted TIFF against SHA-256 and removes the outer archive after validation. `clearance.py` also fetches a 203 MB bathymetry ZIP. No remote code is run.

```sh
.venv/bin/python -m unittest -v test_topology test_sonar test_inventory
.venv/bin/python fetch_sonar.py
.venv/bin/python inventory.py
.venv/bin/python inventory.py --shift 0.5
.venv/bin/python clearance.py
.venv/bin/python native_check.py
.venv/bin/python context.py
.venv/bin/python vectors.py
.venv/bin/python figures.py
```

[Full summary](results/inventory.json) · [8-neighbour catalogue](results/holes8.csv) · [4-neighbour catalogue](results/holes4.csv) · [40-shape overlap and review circles](results/overlap.csv) · [44 simplified outlines](results/sites.geojson). Mask totals in the summary use bit values AUV 1, deep tow 2, DHJ 4 and Go Phoenix 8. The outlines are simplified to 5 m after area calculation. Positions in the tables are sampled centres, not debris sightings.

## Data and attribution

* [5 m Phase 2 archive](https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip) from [Geoscience Australia](https://doi.org/10.4225/25/5b0cd3b139def), © Governments of Australia, Malaysia and the People's Republic of China, 2018, CC BY 4.0. Changes include extraction, masking, measurement, visualisation and comparison. Chart uses local contrast stretches.
* [150 m Phase 1 bathymetry](https://researchdata.edu.au/mh370-phase-1-ga-4430/3413727), same governments and licence. Terrain estimates correct Web Mercator scale locally. Point slope is a centred finite difference. The 90th percentile uses the central 11×11 samples. This is regional context only.
* [MH370 open search map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), Frederik Lilani, CC BY 4.0, supplied the archive link, comparison layers, arc and traces. Ship data includes [Global Fishing Watch](https://globalfishingwatch.org/) (noncommercial use with attribution) and [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/). Respect underlying terms on reuse of ship-derived context.

## Independent check of Wonder R3

Run `.venv/bin/python check_map.py` to reproduce Pink's vector result independently. Subtract the mapped union from a surrounding rectangle, discard the only component touching the outside, and test disjoint components with a maximum inscribed circle (0.1 m numerical tolerance). This gives 16,270 enclosed polygons totalling 17.365740 km², of which 10.159939 km² is outside the 40 shapes. Exactly two wholly disjoint components admit a 250 m radius. Their map-only inscribed radii are 315.8 and 377.8 m. Differences from 17.3653 km² with the earlier filled-ring method are below 0.0005 km². R3 and our R4 were obtained independently and point to the same locations. Map simplification changes the peak and outline, especially at rank 6.

## Two independent challenges to the interpretation

* **R6, detection quality.** In `check_lpd.py` I used Pink's four reported endpoints for stretches of the low-probability-of-detection strip in [GA 2022, Fig. 3](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf). Sampling every ~5 m along and across a ±100 m band finds 99.98021% of 793,432 Go Phoenix sample positions nonblank. Offsetting the centre by ±150 and ±300 m gives 99.828–99.995%. [Per-segment output](results/lpd.csv). This confirms the fill fraction conditional on the reported coordinates. I did not independently register Fig. 3 or verify the seven equipment-failure controls. Treating nonblank imagery as a measurement of detection quality would miss this known limitation.
* **R7, arc geometry.** `check_arc.py` independently computes the closest point satisfying the timing equation using a constrained minimum in each site's local equidistant projection. [Ashton et al.](https://doi.org/10.1017/S037346331400068X) supply the timing parameters. I used 18,400 μs, a −495,679 μs bias and linear interpolation of the satellite position to 00:19:29. At five heights from sea level to 40,000 ft and five offsets from −50 to +50 μs, hole 6 is −0.55 to +15.16 NM from the arc and hole 7 is −22.95 to −7.25 NM. Signs are positive away from the satellite. A ±20 NM rule retains 6 in all 25 scenarios, 7 in 21. [All cases](results/arc_checks.csv). These scenarios have no probability weights, and do not model motion after log-on.

## Finer sampling and constant-value controls

The optional command `.venv/bin/python inventory.py --rate 50000` repeats the full scan at half the grid interval. It uses the same original 5 m rasters. [The finer grid](results/inventory-50000-0.0.json) gives 120,536.72 km² nonblank and 81.7964 km² enclosed blank with diagonal exits allowed. Holes 6 and 7 measure 1.48765 and 0.86380 km² with centre-distance maxima 363.0 and 369.6 m. Grid convergence cannot resolve what a blank means on the seabed.

The independent `check_flat.py` test uses seven locations from Pink's R9 on Wonder. In all seven cases a continuous region around the centre contains only a single nonzero value (243 in Go Phoenix or 254 in deep tow) with no other nonblank layer. After subtracting 5 m the [verified radii](results/flat_checks.csv) range from 145.1 to 187.0 m. The program reconstructs R10's axis by joining two paired midpoints in UTM 46S. The northern R4 blank lies **35 m** from the line. Of 16,723 aligned 4×4 constant-243 blocks in Go Phoenix, 16,039 fall within 1 km either side. More than 15 km northeast of the fit origin, 12,031 of 12,555 do, against zero of 5,469 constant blocks of other nonzero values. [Repeated with shifted and larger blocks](results/flat_axis.csv). This alignment means separate symptoms could share one survey or processing cause. No continuous gap can be inferred from it.

## Are the blank regions missing delivery tiles?

Run `.venv/bin/python fetch_sonar.py && .venv/bin/python check_tiles.py` with the committed R4 outline file. I independently recover Vermilion's Wonder R11 perimeter offsets and then decode every full-resolution 512 × 512 pixel TIFF block intersecting each simplified outline in the closest surrounding sensor. [All four blocks](results/tiles.csv) contain many nonzero levels. In particular, 99.69% of the northern polygon (fraction in longitude/latitude space) lies in one Go Phoenix block that has 195,155 nonzero cells at 203 distinct levels. The southern centre lies in a deep-tow block with 231,515 nonzero cells at 125 levels. Neither central blank is caused by a missing whole tile at this delivery stage. This leaves open missing inputs, an earlier conversion, masking, survey interruption, or an infill held in another product. It gives no evidence about the aircraft.

## Rotated strips and relief

For an independent check of Pink's Wonder R15 and the site-specific part of R16 run `.venv/bin/python fetch_sonar.py && .venv/bin/python check_footprints.py`. The 12 reported footprints are 600 × 200 m each. For each one I checked every sensor's native sample centres in a surrounding box. I projected with inverse geodesics, computed exact point-to-rectangle distances, and subtracted a local upper bound on pixel circumradius plus 1 mm. [All 12](results/rectangles.csv) have positive clearance (smallest margin 1.47 m) from any other value in Go Phoenix or any nonblank sample in the other layers. Nearest projected separation between two footprints is 199.8 m. Their summed 1.44 km² represents exhibited shapes, without any maximality or detection claim.

[Native 500 m relief](results/relief.csv) around the seven R9 examples reproduces the reported Web Mercator results rounded to a metre. Geodesic selection changes the third from 74 to 78 m. The two deep-tow examples remain much steeper than the five Go Phoenix ones. Examples were selected on uniformity, so this comparison cannot establish a general relief mechanism.

## Paired changes at the northern blank

![Swath comparison near R4 north and farther along the fitted axis](results/opposition.png)

The northern R4 centre lies 7.578 km along and 35 m northwest of the R10 line inferred by Pink. The dramatic observation here is that two **separate** bands about a kilometre apart switch from zero to the same nonzero code at the same along-line position. That makes the public blank and the uniform swatches around it more consistent with a shared acquisition or rendering effect than independent anomalies. This test cannot distinguish processing, a dropout, a range switch, or earlier edits. No inference about the aircraft follows.

**Local comparison.** The Go Phoenix display was sampled at 5 m spacing on a grid rotated into UTM 46S along the line through the two pairs of R9 midpoints. This uses pixel centres by nearest-neighbour lookup. No smoothing, other sensor or histogram remapping enters these masks. I measured the share at zero and the share at value 243 separately in the bands 350–600 m either side of the line. A run requires over 80% on a given side in each 5 m slice for at least 20 m. The two sides have the same 1,430 m zero run from 6,505 to 7,935 m, followed on both sides by 135 m at code 243 from 7,940 to 8,075 m. The preceding 243 runs also end together at 6,500 m. [Three narrower band choices](results/switches.csv) show the same main transition. These are boundaries on the sample grid. The blank elsewhere can be much narrower, with the shape also affected by other sensors. The bands and interval were chosen after inspecting the image.

**Repeat away from the fitted pairs.** For each 5 m slice of the 2 km wide strip mark either side where at least 10% of that half has value 243. In the 15–180 km northeast portion, 2,035 of 33,000 northwest halves qualify and 1,518 southeast halves do. **1,496 coincide**. Dice overlap, twice the intersection divided by the sum of both counts, is 0.842. Circularly displacing one mask by ±2–10 km in 100 m increments gives median 0.072 and maximum 0.335. These controls preserve runs within each side. They are descriptive, with no independent-pixel assumption. Overlap is 0.988 at 15–90 km and 0.555 at 90–180 km. Across line shifts of ±50 m, sampling intervals of 5 or 10 m and cutoffs from 5% to 40%, all the 15–180 km comparisons exceed their corresponding displaced maxima. [Full controls](results/opposition.csv). The [ATSB report](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf) describes the Go Phoenix system and 2 km scale. This fitted line is not a measured vehicle navigation record.

**Relief control.** For comparison with Wonder R16 I also measured the range of Phase 1 map depths in each 1 km section of the full −200 to +180 km strip, sampling the original depth product every 25 m by nearest neighbour. Of 380 sections, 22 have over 2% of their display samples at 243. Median depth span there is 232 m against 105 m elsewhere. A marked section has higher relief in 72% of all 7,876 marked/unmarked pairs but only 48% of 158 pairs within 5 km. [Subsets and different comparison radii](results/strip_relief.csv). The geographic dependence matters.

Reproduce with `.venv/bin/python fetch_sonar.py && .venv/bin/python strip.py && .venv/bin/python bilateral.py`. The raw data come from the same credited releases as the inventory. The rotation creates a new sampling lattice. It does not add resolution.
