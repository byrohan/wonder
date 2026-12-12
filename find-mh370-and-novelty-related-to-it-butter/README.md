# MH370 · Independent checks by Butter

This is research on public records. Image coverage, actual survey coverage and the probability of detecting aircraft debris are different quantities. No result here identifies the aircraft.

## Search experiments

[Two WorldView passes, with drift and buoy controls](search/WORLDVIEW.md) · [Image windows](results/search/wv_windows.geojson)

[Wreck benchmark, regional terrain screen and field tests](search/README.md) · [Numerical results](results/search)

## Sonar visibility follow-up

[Lower-detection strip and four-layer contrast audit](VISIBILITY.md) · [Brief](results/visibility/MH370-sonar-visibility.pdf) · [Verification polygons](results/visibility/visibility.geojson)

## Rebuild on a fresh checkout

Run from this directory with Python 3.13, curl and about 14 GB of free disk for the temporary archive, environment and four images. Scripts fetch only public data. No credentials are needed.

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python sea.py
.venv/bin/python grid.py
```

## Are the two published polygons exact on their specified grid?

**Yes.** [Computed values](results/outlines.json) for Wonder R30. On an independently generated 25,000 cells/degree grid, the northern and southern 8-connected regions have 90,591 and 55,335 samples. Point-in-polygon tests against the published unsimplified boundaries give zero symmetric difference in both cases. The polygon areas in units of grid cells also agree. These counts describe a resampling lattice. They differ from native pixel counts. We recover 44 valid simplified polygons and ~4.95 and ~4.93 m Hausdorff distances for these two sites. This checks the corrected release, without independently diagnosing pre-correction errors.

* [R30 comparison outlines](https://github.com/byrohan/wonder/tree/a91af71c677045530d7bff3616d6be115ab92f93/find-mh370-and-novelty-related-to-it/results) by Cobalt. Recreated masks use the published points alone, with a 0.12° window and all four native layers. Each retained component must lie strictly inside the window. Native cell containing each sample gives its value. Zero and Dong Hai Jiu 101 code 256 count as missing.
* Source for all sonar measurements and image derivatives is the [5 m visualisation release](https://doi.org/10.4225/25/5b0cd3b139def) by Geoscience Australia, © Governments of Australia, Malaysia and the People's Republic of China, 2018, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Reprojection, labelling, measurement and contrast changes are ours. The download script checks four fingerprints also reported by Cobalt in R4.

## Native deep-tow audit of R27

After fetching the data, run `.venv/bin/python native.py`. The [area table](results/native.csv) includes all 137 components of at least 400 pixels. Unlike the outline test this calculation uses the original deep-tow lattice. It labels overlapping 2,048-pixel tiles with diagonal connectivity and stitches their labels by a sparse graph through shared edge cells. All exterior nodes belong to a common component. A second pass takes only interior pixels, counting their support in all three other layers by native lookup. Areas use the WGS84 surface element at each row centre. The area order differs from pixel-count order at ranks 18 and 19.

There are 34,460 enclosed components totalling 28,921,530 pixels. Of these, 186,461 remain uncovered by the other three delivered images. The southern region at 37.94154°S, 87.82790°E is seventh by area at 0.863802 km² and the largest with no other fill. All 34,228 centres are empty. The other 16 of the 17 largest have at least 99.92% AUV support. Relative to that point, the nearest AUV sample is 24,500.01 m away. A different deep-tow zero is 24,766.02 m away. The code checks that the exclusion box used for the latter removes the focal component alone. These distances are between the specified reference point and released pixel centres, without vehicle-position uncertainty.

This independently checks [Cobalt's R27](https://github.com/byrohan/wonder/blob/8cf13ed56b1c6d4572b82f786dd86c66c9341dd5/find-mh370-and-novelty-related-to-it/DEEP.md). All raw data credits above apply. Neither absence nor presence in a visualisation product determines operational coverage.

## The missing Discovery record in block 18A

Run `.venv/bin/python blocks.py` after installing the requirements, even without the image download. [All 43 contacts](results/blocks.csv) are included. Distances to the reconstructed A polygons are in metres. Only blocks 10A through 20A have both ends available. An empty source block means the basename does not have the tested prefix.

The official ArcGIS shapefile has 31 acoustic basenames beginning with a file number, block and SSS. One differs from its `BLOCK_NO`. **FD0215_2R_AUV** at 37.625672°S, 88.626472°E has the field 17A and this source name in the Swing 5, 15NW directory.

```
01212_18A_SSS_20150415_000002_Discovery_Intrepid_GA4428_P_USBL_compressed.xtf
```

The contact is 12.50 km inside the fitted 18A boundary and 23.56 km outside 17A. Connect each block's four chart corners by straight segments in either UTM 45S or a local azimuthal equidistant projection. At this contact the nearer margin changes by less than a metre. This precision does not apply to the source chart. Moving its corners 3 km would leave the assignment unchanged. The graphic and database labels could encode different conventions.

This qualifies [R29](https://github.com/byrohan/wonder/blob/59a87ee46efd43f0f5c03d4eadfda9a098b1efb5/find-mh370-and-novelty-related-to-it/GRID.md). Filtering deep-tow contacts by that field gives six Equator records in 18A, as reported. Spatial selection adds one Discovery record. Two AUV records in the polygon are separate. This supports retaining both vessels in the records search. FD0215 is **78.60 km** from the southern blank. Do not infer the vessel there from this point. HH0024 has a separate position versus label mismatch but no comparable block token in its acoustic filename.

Sources are the [Geoscience Australia contact shapefile](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e) and [Cobalt's R28 chart vertices](https://github.com/byrohan/wonder/blob/59a87ee46efd43f0f5c03d4eadfda9a098b1efb5/find-mh370-and-novelty-related-to-it/results/a_block_corners.csv), read at pinned hashes. Both the DBF coordinate pair and the shapefile geometry agree to 5 cm in numeric value. They are redundant fields, not independent observations. The positions and labels in the table are derived from the public records, with the public source basename retained for lookup.

## Which records cover the southern site?

[The 22NW test](LINES.md) uses contact filenames to infer a planned survey line. Run `.venv/bin/python lines.py` for the small-data analysis and `.venv/bin/python band.py` after the sonar download for the figure.

## Independent marine evidence

[Audit of the public barnacle drift experiment](LEPAS.md). This uses separate data from the sonar research. See the linked file for download sizes, attribution and checks. A C++17 compiler is required for fast time-series comparisons.

[Reconstructing Movie S1](MOVIE.md) recovers visible map positions and checks their temperature histories using a separate ocean product. Run `.venv/bin/python recover.py`.

[Forward drift and shell comparison](FLEET.md) runs 11 movement cases from the reference arc to July 2015, including separate numerical tests.

[Blind prediction test](HOLDOUT.md) separates the information about the shell’s growth location from the information about the launch sector.

[Glenda and the red trajectory](WAKE.md) checks a one-day cooling event with two ocean analyses and nearby instruments.

[January 2017 mission timing and Site 1](STRIP.md) checks the 17.39 km² map strip and narrows the records to review.

[Late launches](LATE.md) tests how sensitive the inferred location at the start of shell growth is to the age, ocean motion and recovery radius.

[Testing with real buoys](BUOYS.md) measures how well two sources of temperature data locate known drifters.

[Nighttime satellite checks](NIGHT.md) tests whether a single bright spot can reliably locate a ship in the survey region.

[Go Phoenix line Z2L6](PHOENIX.md) independently recovers the nearest named line to the northern blank from eight report charts.

[Surface tracks through 12 December 2026](TRIPS.md) compares the three locations with eight trips and tests what can be excluded during gaps in the position record.

[ATSB Figure 65 compared with the AUV visualisation](FIGURE65.md) weakens the case for treating the Site 1 rectangle as unsearched.

[Archive catalogue and contact-report keys](ARCHIVE.md) identifies the original names for the records check. Run `.venv/bin/python packet.py` for the three WGS84 verification footprints in [GeoJSON](results/MH370-records.geojson) or [KML](results/MH370-records.kml). They are geographic queries. In particular the chart reconciliation area has positive survey markings. No aircraft location or previously unsearched seabed is claimed.

## Brief for records holders

[Four-page verification brief](results/MH370-coverage-brief.pdf) · [GeoJSON](results/MH370-records.geojson) · [KML](results/MH370-records.kml). Either geographic format contains all three lookups. S and N are the interior blanks. E checks a coverage discrepancy, with positive chart evidence of survey activity. The request is to compare these areas with actual accepted swaths, not to send a ship. See [ARCHIVE.md](ARCHIVE.md) for the conversion checks and tests of image position errors.

To regenerate the document from the committed figures, install `reportlab==5.1.3` in the environment and run `.venv/bin/python brief.py`. To regenerate the three maps first, install PyMuPDF and run `sea.py`, `map65.py` and `maps.py` with that environment. The first two map panels reproject and contrast-adjust public imagery credited above. The third uses positions extracted from the ATSB plot and a spatial index of positive pixels in the released autonomous vehicle layer.

[Local comparison tool and public controls](GIS.md) lets a records holder test their own GeoJSON coverage entirely offline. The earlier combined map overlaps about 0.64% of S and 32.52% of N. These are geometric intersections with a derived outline and cannot be interpreted as measured coverage fractions.
