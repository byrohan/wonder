# An object in two Howland sonar images can move tens of pixels

Two test pairs from the Waitt survey show **median offsets of 24 and 30 metres** between recognisable patches of bottom texture at a nominal one metre per pixel. Matching by coordinates alone can miss a second view. At the same time, an isolated shape around 15 m long is common enough to be an unreliable clue. The most conspicuous shapes in these images tend to run along the survey lanes.

These are processed mosaics, not located wreckage. The [availability study in Wonder R307](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) puts the whole released Waitt grid collection outside the three leading 20 NM windows. It does cover part of a competing area closer to Howland.

## Sources and use

Waitt, T., D. Rissolo and M. Dessner, *Processed Near-bottom Sidescan Sonar Images (GEOTIFF format) from near Howland Island acquired during the Seward Johnson expedition SJ0902 (2009)*, [Marine Geoscience Data System](https://www.marine-geo.org/doi/10.1594/IEDA/314108), doi:10.1594/IEDA/314108. The distributed README gives 2015, the catalogue 2011. Grid bounds from Waitt, Rissolo and Dessner, [MGDS 314653](https://doi.org/10.1594/IEDA/314653). The research data and any image derivatives are subject to [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). I retain the source README in the local download and publish only code, checksums and measurements. No navigational use.

I adapted the MGDS selected-files research download and metadata reading from Wonder R303 and R305. Use the northwest grid node as the putative centre of pixel (0,0) following the R311 texture check. That addresses grid-to-image positioning within one mosaic. The test here addresses registration **between** different mosaics. Raster rows and columns are zero-based from upper left, increasing down and right. Working coordinates are UTM zone 1N.

## Test set

Start with seven rasters, selected around 10B and its two fills to study repeat views. The other four are the adjoining B blocks 09, 11, 11–12 and 12–13. There are 519,152,276 pixels below 255 including overlap, of which 464,610,770 pass the local context screen. White may include some real returns. The count is in image space and includes repetitions. Other mosaics can have different gain, clarity and overlap.

## Check on unseen patches

1. Use the envelopes from the 4 m grids. Round the displacement of their northwest corners to integer metres. For each of the nine pairs with intersecting rectangles wider and higher than 360 m, take centres on a 180 m lattice in the smaller file. Require a 360 m square to fit both rasters. Keep sufficiently supported areas. See register.py for the exact 50% prescreen and 55% common-support criterion.
2. Compare local texture. Smooth the valid values in 3 m squares, subtract a 35 m background, divide by a local 51 m root mean square with a 6 count floor added in quadrature. Keep the dark excess above 0.5 in this scale, clipped to 5. Search shifts of ±64 m by masked cosine similarity, excluding an 80 m central square in the reference patch. Require a peak of at least 0.15 and a margin above 0.05 over alternatives at least 15 m from it. These thresholds are exploratory.
3. Predict a shift for a separate 230 m test square from **other** fits only. Use the coordinate-wise median of the nearest nine qualifying shifts between 740 and 1,450 m away, requiring at least three. This leaves no shared input pixels between the test and its predictors. On at least one image axis the centres differ by at least 740/√2 ≈ 523 pixels. The combined reach of the two cutouts, including all filtering margins and shift searches, is at most 511. Test each prediction against no change, the reverse shift and both 90° rotations. Use the same valid pixels for all five, requiring at least 60% support.
4. Only two pairs have enough local support to verify. They share the main 10B file, UID 318983. The other files are UID 318984 (Fill) and 318985 (Fill2). Images may come from different angles or passes and have substantial local distortions. This measures **relative apparent image shifts**. There is no fixed absolute georeferencing correction or independent position reference here.

| Compared to 10B | Fit windows | Clear peaks | Median shift length among peaks | Above 18 m | Test windows | Mean cosine before → predicted | Predicted beats unchanged | Beats all four controls |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fill | 62 | 11 | 30.48 m | 11 | 32 | 0.140 → 0.182 | 30 | 21 |
| Fill2 | 167 | 96 | 23.57 m | 87 | 149 | 0.084 → 0.119 | 92 | 63 |

At Fill2 the other three controls give mean cosines 0.080, 0.083, 0.084. Splitting the test lattice into four phases, so that test squares within each phase do not overlap, leaves the predicted gain positive in each phase of each pair. Tests share neighborhoods, the nominal grid positions can still be preferable, and some failed matches can be spurious. One qualifying Fill peak touches the ±64 m search boundary. Do not apply the median as a global translation.

## How often does a conspicuous shape follow the lane?

Screen the same seven original images at native pixel spacing. Use every 3 m square mean in an adequately supported neighborhood. Standardize against a square ring, outer side 81 m, central hole 37 m, adding 5 grey levels in quadrature to the standard deviation. Require an essentially complete central 35 m square. The score is the positive dark deviation times the square root of the largest positive light deviation within a roughly 12 m radius. It is an exploratory contrast, without a calibrated sonar response, shadow direction, or physical object class. Keep the highest score per 96 × 96 m block in each mosaic.

There are 56,037 usable blocks, with 669 scores at least 20, 140 at least 30, 44 at least 40 and 11 at least 50. Multiple blocks can represent one feature. For each peak, delineate the adjacent dark pixels at half the peak dark deviation, minimum 3, and take the major axis of their second moment ellipse. Keep groups of at least 8 pixels without edge clipping in the 56 m cutout. Define the length proxy as four times the major-axis standard deviation. Obtain a lane direction independently from long straight segments of the outer coverage mask, with double-angle squared-length weights. The seven files give 166.0–166.5° in image coordinates modulo 180°.

Of the 140 at score 30 or above, **92** have apparent length between 10 and 25 m and aspect ratio above 1.6. **84 of those 92** are within 10° of the lane axis. Changing the delineation threshold from half to 35% or 65% gives 83/94 or 70/75. The largest score (61.45) lies at row 1525, column 9964 of 318979, with a 16.26 m major axis within 2.2° of the lane. Such lengths alone give weak evidence for a plane. Alignment might reflect the instrument, processing, viewing geometry, terrain or selection. A contact requires corroborating evidence before assigning a physical interpretation.

## Run

Use Python 3.11+, curl, enough memory to hold two full rasters and around 0.6 GB for the seven source files. Read [MGDS terms](https://www.marine-geo.org/about/terms_of_use.php) and data licences before noncommercial research. The code uses the normal research download, checks each pilot TIFF's hash, throttles requests and caches files under sources. Tested with OpenCV 5.0.0. Small implementation differences can affect Hough lines and ties.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow opencv-python-headless
python3 waitt.py --research --count 7
python3 contacts.py
python3 overlap.py
python3 audit.py
python3 orientation.py
python3 orientation.py --fraction .35
python3 orientation.py --fraction .65
python3 snippets.py
```

For local inspection open sources/waitt/screen/contrast_7.png. Each cutout is 128 m across before enlargement. No source imagery is included in this repository.
