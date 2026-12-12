# MH370 | A second look at apparently covered seabed

[Three-page brief](results/visibility/MH370-sonar-visibility.pdf) · [GeoJSON](results/visibility/visibility.geojson) · [KML](results/visibility/visibility.kml) · [Tables](results/visibility)

## Which records would change the conclusion?

First obtain the actual lower-probability-of-detection (LPD) polygons in [Geoscience Australia's 2022 review, pp. 8–9](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=8). Intersect them with accepted Go Phoenix sonar and multibeam footprints, quality records, repeat passes and later Ocean Infinity (OI) vehicle swaths. Start with L1. Ask for line IDs, dates, sensor, usable range, shadow and quality flags, look direction, original imagery and any resolution of the low-confidence classification. Include nearby missions even if the surface ship never entered a polygon. Drop any location for which adequate imagery is confirmed.

**No wreckage, acquisition failure or unsearched area is established.** GA identified a long LPD in the original search and concluded that an aircraft debris field was highly unlikely in the Phase 2 data reviewed. The 2022 review does not include OI imagery. The contribution here is to turn a previously reported limitation into specific, testable records queries. The geometry is conditional on a chart reading. No public visualisation substitutes for the original 10 cm Go Phoenix synthetic aperture sonar or metre-scale multibeam files reviewed by GA.

## A test using a documented limitation

[Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-mh370-and-novelty-related-to-it) R6 by Pink supplied four pairs of endpoints traced from GA Figure 3. We checked the report and used those coordinates directly. Independent registration of the chart remains outstanding. In a repeat of the approximate 5 m sampling in R6, Go Phoenix values 1–255 occur at 793,275 of 793,432 points, matching the prior check by Cobalt. We also found **zero** matching points in the other three public layers. This counts samples, with possible repeated pixels. It does not rule out between-sample data. The four line segments are disjoint. We did not connect them across intervening gaps.

* In UTM 46S, centre the 100 m half-width test on straight segments between the R6 endpoints. At each 25 m or shorter step, measure the distance to the nearest occupied native pixel centre in any other layer, capped at 1,600 m. Use intervals with distances over 418 m and more than 3,013 m from the approximate 2018 boundary. Allow 13 m for sample spacing and 5 m for pixel radius. This stress test permits a 300 m shift in a 100 m half-width band. It gives no statistical estimate of navigation or chart error.
* [Stretches](results/visibility/stretches.csv) contains four qualifying stretches. The fourth original segment comes partly inside the 2018 shading and passes close to alternate data at one end. Select the first three and round **inward** to whole or convenient fractional kilometres from their southwestern origins. The resulting intervals are 0–48, 0.4–5.4 and 1–35 km. These deliberately selected, approximate records windows total 87 km. Their assumed width of 200 m makes about 17.4 km². This is neither a measured low-detection area nor a proposed area for an expedition.
* [Native check](results/visibility/requests.csv) counts every source pixel centre in those rectangles independently on the four original grids. Go Phoenix 689,387 positive out of 689,478 in bounds. Other products have no positive centres inside. The minimum centreline-to-alternative distance is 466.82 m, inclusive of ends, using a 1 km cap per layer. No 300 m translation can bring the nearest alternative within the 100 m half-width even with a further 5 m allowance. This says nothing about original imagery within the same Go Phoenix product. Positive values are display codes.
* [Comparison strips](results/visibility/parallel.csv) sampled every 25 m along and 10 m across at 16 offsets in 1.6 km steps. Ten had at least 95% Go Phoenix display presence across the three bands combined. Nine of those sampled a second layer somewhere, and one did not. Absence of a second layer is not unique. This is a descriptive check after site selection. Nearby strips, samples and survey products are dependent.
* The polygons are at least 6.4 km from the [traced 2018 shading](https://github.com/lilani-dk/mh370-open-search-map/blob/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/oi-2018-coverage-traced.geojson). This source is an approximation. The [surface records](results/visibility/windows.csv) make later log checks essential. The 5 December 2026 Armada 86 05 positions at 08:30 and 09:00 UTC straddle L1. The connecting chord crosses it, the nearest actual fix is 598 m away. Surface tracks cannot establish where underwater vehicles worked. These are pinned snapshots, not a complete vessel inventory. See [TRIPS.md](TRIPS.md) for sources and exclusions.

![Along-track view of query bands](results/visibility/corridor.png)

## Testing 13,361,363 populated tiles

Each tile comprises 20 by 20 pixels on the native lattice of one release. Compute fully populated tiles only, with no interpolation. Use display codes 1–255, excluding zero and 256. Tiles at the incomplete image edges are discarded. Count each layer separately, so sums can double-count geographic area. The second grid starts ten pixels farther down and to the right, about 50 m per axis. [First inventory](results/visibility/inventory0.csv) · [Shifted inventory](results/visibility/inventory10.csv)

1. On the first grid 502 tiles were exactly constant. In the Go Phoenix layer 156 of 159 tiles constant at 243 were within 1 km of the [R22 planned Z2L6 line](PHOENIX.md), against 160 of 162 on the shifted grid. The fitted straight line is extended for the distance calculation. The P1 shape is an example within this already known R10/R15 anomaly, not a new contact.
2. Select a broader low-contrast group with the 380th minus 21st sorted value no greater than 10 and mean absolute horizontal and vertical neighbour difference no greater than 3, across 760 pairs. Strict cutoffs are 6 and 2. These are exploratory display choices, with no calibration to probability of detection. **No** tile in the 1,921 full-tile benchmark within 100 m of the four R6 segments passed even the broader screen. Same result on a shifted grid of 1,919 tiles and for control displacements of ±150 and ±300 m. The [negative control results](results/visibility/lpd_test.csv) prevent treating contrast as a stand-alone detector of operational limitations.
3. Retain a single-layer tile only when no intersecting tile in a different product has any positive pixel. This conservative rule can exclude edge cases. Separately, flag potential double low contrast when low tiles in other layers contribute summed overlap of at least 50% of a tile. Sort by four-neighbour connected components per product, retain the top 20 by count and rank these by WGS84 area. [Ranks](results/visibility/ranks.csv). For D1 additionally clip to actual low AUV tile polygons. The largest double-layer tow group D1 near 36.915°S retains only 0.096 km² across both grids and is near steep relief. It cannot establish whether the two surveys saw the same acoustic shadow.
4. [Lookup points](results/visibility/patches.csv) are the centres of near-maximum inscribed circles in the shared polygons. Check T1 and T2 first among display anomalies. Their areas on the first grid are 1.980 and 1.222 km². Intersecting the main rules on both grids gives 1.783 and 1.095 km². Requiring both strict rules as well leaves 0.957 and 0.469 km². [Native readback](results/visibility/native_check.csv) rechecks the exported intersection shapes independently. T3 lies farther from both reference arcs. The polygons do not describe new debris observations.
5. For each of T1 and T2 restore even diagonal neighbours and include tiles with a second layer in the surrounding low-contrast group. Of 391 and 344 deep-tow tiles, 108 and 168 had positive AUV values at all 400 tow centres. Using the containing AUV pixel at each centre, 107 and 164 tiles showed a wider central 90% tonal range in the AUV product. Median ranges went from 8 to 46.5 and from 3 to 44. This [paired comparison](results/visibility/adjacent.csv) is biased towards low tow contrast by design. Changes in processing, look direction, resolution, noise or bottom texture can all account for differences. It cannot be extrapolated to the interior.
6. [ATSB report pp. 87–88](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=96) describes the repeat work in the Geelvinck Fracture Zone. Nearby FE0108 is a separate record with a GFZ_CL source filename. Check both Fugro vessels, block 18A including alternate plans. [Line inference](LINES.md) extrapolated below its 13NW–25NW controls suggests 10/11NW for T1 and 08/09NW for T2. Search by geography first. A 9 × 9 sample of regional bathymetry spans approximately one kilometre and gives terrain context only. No altitude, vehicle track or shadow modelling follows.

![Two low-contrast patches in the southern sector](results/visibility/block18.png)

## Reproduction

Start in this folder in a fresh checkout. Use Python 3.13, curl, a C++17 compiler and about 15 GB free. Download hashes are pinned. A fresh download also needs access to the public data hosts. The screen reads the full native data twice. All commands below work locally with cached data. The last two commands render the figures and report.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt reportlab==5.1.3
python sea.py
python visibility.py
python visibility.py 10
python detail_map.py
python detail_map.py 10
python lpd_audit.py
python corridor.py
python direct_check.py
python review_patches.py
python check_visibility.py
python visibility_export.py
python visibility_graphics.py
python visibility_brief.py
```

For the LPD result alone use sea.py, lpd_audit.py, corridor.py and direct_check.py in that order. No C++ step is required for that subset. The checks compare synthetic and native tiles against independent Python calculations, read back the patch pixels, compare the two geometry formats and validate a self-overlay of all eight polygons.

To compare verified local swaths, install shapely and pyproj and run the offline tool with WGS84 longitude/latitude GeoJSON polygons. Only supply accepted usable swaths. Inspect position errors, quality decisions and any residual fragments independently.

```sh
python compare_coverage.py --sites results/visibility/visibility.geojson accepted_swaths.geojson --residual remainder.geojson
```

## Attribution

[GA Phase 2 sonar visualisations](https://doi.org/10.4225/25/5b0cd3b139def), [regional bathymetry](https://files.ausseabed.gov.au/survey/Southern%20Indian%20Ocean%20(MH370)%20Bathymetry%202017%20150m.zip), [contacts](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e) and [survey arc](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0). Sonar visualisations © Governments of Australia, Malaysia and the People's Republic of China 2018, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Tiled, measured, reprojected and annotated here. [F. Lilani](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874) supplied reference geometry, 2018 trace and preserved surface records. [December ship series](https://github.com/trise5631/trise5631.github.io/blob/0717e3541986280d1177bcb99ccef4be630c0a0e/tracking.js) from MH370-CAPTION. Wonder R6, R9, R10, R15, R22, R28 and R34 supplied control locations, context and prior tests. Data and code provenance are recorded in the individual scripts and linked notes.
