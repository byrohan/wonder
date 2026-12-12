# A separate AUV check for the southern blank

**Of the 17 largest enclosed gaps in the released deep-tow image, 16 are at least 99.9% filled by the separate autonomous underwater vehicle (AUV) image. One has zero overlap.** That exception is the [R4 southern record](SONAR.md) at **37.94154°S 87.82790°E**. Its 34,228 pixels make it the largest enclosed deep-tow gap with no fill in any of the other three public images. The closest AUV pixel centre is 24.5 km from the R4 point.

![AUV support around the southern check and examples from two original products](results/deep_fill.png)

## What to ask the archive

Check the Fugro sonar coverage geodatabase, vehicle navigation and line-level source data for this point and the footprint centred at 37.94005°S 87.82659°E. Look for a recorded data gap, its class and disposition, multibeam coverage, an alternative tow, or a later survey. The 2017 [ATSB operational report](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=97) describes how size, clustering and arc distance influenced AUV tasking. [Fugro Table 4.1](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=233) already lists unresolved coverage categories across the operation. This location could have been known and assessed.

The public [GA visualisation product](https://researchdata.edu.au/the-search-flight-images-visualisation/3436437) was assembled from multiple formats and reprojected. A filled pixel could be poor data. An empty one could arise in acquisition, processing or export. The large distance to the next blank might itself help explain why this place did not receive a dedicated AUV trip, if that was the case. **The distinctive finding concerns these released images. It cannot establish an overlooked area or the probability of finding wreckage.**

## Native comparison

* Scan all 195,122 × 156,384 original deep-tow samples. Treat zero as absent, following the file metadata. Pad with one exterior cell, group runs with diagonal connections allowed, and discard the exterior. The 34,460 enclosed groups contain 28,921,530 pixels. Side-only connectivity gives 55,007 groups and the same set of southern pixels.
* Overlay every enclosed pixel centre against original AUV, Go Phoenix and Dong Hai Jiu 101 cells at native resolution. Treat 0 and, for the latter, 256 as background. Count the union once, preserving per-sensor counts. All other measurements here concern **deep-tow-only** components before this overlay. They have their own ranks, independent of the R4 union. The southern patch happens to be seventh in both.
* The southern hole measures 0.863802 km². It fills 94.0% of a minimum-area bounding rectangle of roughly 1,189 × 773 m, bearing 145.05° true on the long axis. Its native projected centroid is 17.88 NM from the reference arc, versus 17.77 NM at the R4 clearance point. The latter is offset from the centroid. The nearest separate deep-tow zero lies 24.84 km from the centroid, the largest such distance among 137 gaps of ≥400 pixels. A second TIFF decoder measured 24.70 km from the centroid to AUV imagery.
* Among the other 16 largest, 15 have complete AUV support. At deep-tow rank 4, AUV covers 65,190 of 65,242 pixels. Rank 18 is the next entirely unfilled gap by area (6,553 pixels, 0.172 km²). The top-17 cutoff is descriptive, chosen to end at this break. A size threshold of 10,000 pixels gives 1 completely unfilled out of 13, 4,000 gives 7 of 33, and 400 gives 50 of 137. Tiny empty groups are common. The southern group accounts for 34,228 of the 186,461 deep-tow pixels still unfilled across **all** enclosed groups. A single 689 km² AUV-filled region dominates the original total.
* As a second implementation, decompress TIFF tiles directly with zlib and label cropped images with SciPy. For ranks 2 through 17 the counts match exactly. Try each combination of −5, −1, 0, 1 and 5 AUV cells horizontally and vertically. The southern gap stays at zero. No other tested gap drops below 99.61%. These offsets test registration sensitivity only. The largest gap spans >100 km and is omitted from the local crop tests.

[Overlay by component](results/deep_fill.csv) · [Thresholds and totals](results/deep_totals.csv) · [Independent TIFF counts and shifts](results/deep_shift.csv) · [Geodesic nearest pixels](results/deep_nearest.csv)

## Rebuild

Use Python 3.13 and run from this folder. The second command below runs checks from the small tables alone. The final command downloads a 5.74 GB archive, verifies and extracts four public images, and rebuilds the tables and figure. Use a fresh cache after source changes.

```sh
python3.13 -m pip install -r drift-requirements.txt
python3.13 run_deep.py --audit
python3.13 run_deep.py --download
```

Sonar sources © Geoscience Australia, Governments of Australia, Malaysia and China, CC BY 4.0. [Public download](https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip). Reference arc from [F. Lilani](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), CC BY 4.0. The plot crops, rescales and recolours the source images.
