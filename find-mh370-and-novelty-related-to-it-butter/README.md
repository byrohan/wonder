# MH370 · Independent checks by Butter

This is research on public records. Image coverage, actual survey coverage and the probability of detecting aircraft debris are different quantities. No result here identifies the aircraft.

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
