# Finding a second view on the other side of a sonar contact

## What the files can tell us

The 09B return [studied earlier](RETURN.md) was seen from roughly the same side on both passes. Looking from opposite sides would help distinguish a feature from its apparent shadow. Another contributor tested chord geometry for this purpose in Wonder R331. Here I apply that idea to **23** one-metre images, then test the strongest qualifying contact in the actual port recordings. This is a research exercise in how to verify a sonar mark. Neither a repeating echo nor a shadow identifies an aircraft.

### Sources and reproduction

[Waitt, Rissolo and Dessner, MGDS 314108](https://doi.org/10.1594/IEDA/314108) and [314653](https://doi.org/10.1594/IEDA/314653) for mosaics and grid bounds. [SJ0901 14326](https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=14326) and [SJ0902 14327](https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=14327) for raw metadata. Michael Dessner, Dominique Rissolo and Theodore Waitt, SJ0901 raw data, March 11 and 13, 2009. [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). Review [MGDS terms](https://www.marine-geo.org/about/terms_of_use.php) before noncommercial research. No navigational use. No sonar imagery is distributed with this code. See [the seven-image study](SONAR.md) for processing, licence and credit details.

In this folder, Python 3.11+, curl, about 1.6 GB of data, throttled serial transfers. Allow over an hour from scratch. The first 23 names are fixed by waitt.py. Use an existing Python environment if it already has these packages. The last step expects the raw files fetched in the preceding step.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy pillow scipy opencv-python-headless pyproj
python3 waitt.py --research --count 23
python3 contacts.py --count 23
python3 opposite.py --research --count 23
python3 project.py --research
python3 spot.py
python3 bothsides.py
```

### Candidate selection

* Use the same 96 m block contrast as R315, keeping scores ≥20. Start with 814 blocks. In descending score order suppress neighbours within 100 m across all mosaics, leaving 686 locations. Suppression uses nominal UTM 1N positions. The contact list is not an object count. Some files and criteria were chosen to study overlaps, so frequencies need not apply elsewhere.
* Of 13,817 public JSF entries, keep both ends inside 178–175° W, 1° S–2.5° N, duration 1–900 s, apparent chord speed ≤3.5 m/s. This recovers R310's 13,215 entries, of which 12,535 have distinct endpoints on this grid. Project each candidate onto each straight vehicle chord. Require a foot ≥120 m from either end, horizontal distance 160–480 m. Of 686, 483 have one such chord, 251 have at least two and **48 have a pair of looks ≥150° apart**. Thirty-five have such a pair in different named events with start times at least 12 hours apart.
* Tighten by 40 m on all three distances and 21 remain. Tighten by 80 m and nine remain. Relax to 100–520 m and 100 m from ends, 96 remain. The contact at row 1525 column 9964 of 318979 has two nominal views but no opposing pair. The separate 10B control from R331 and R337 has four views, four opposing pairs. Raw-file availability, geometry and successful image matching are different tests.
* The strongest eligible location ranks **16th** of the 686, score 48.08. It lies at row 1486 column 5458 in 318985 (10B Fill2), zero based, nominal easting 519254.87 northing 78117.50. This is about 0.707° N 176.827° W, separate from the R337 control. Four port views are possible. The pair maximizing the smaller margin to the three cutoffs is 355159 with 355607. Their looks are 179.98° apart, with 51.85 hours between file starts. These are predictions from file endpoints without corrections for bends, terrain, navigation or acoustic range.

### Which files actually match?

The strongest geometrical pair is **not the best texture match**. Apply the envelope weight in the JSF header, smooth vehicle location and heading, interpolate isolated missing altitudes and project port samples onto a flat floor at 1 m spacing. Use 1500 m/s and compare 1538 m/s following R323. In a square 237 m across, suppress the inner 45 m radius. Scan offsets up to 120 m on both axes. Compare high-pass log intensities, taking the dark part of the mosaic as the strong return. Fit one side, test on the other, leaving 40 m between the two. A negative two in the output is the sentinel for too little common support.

| March 13 port file | Matched image | Whole outer correlation | Withheld correlations | Heading at echo | Ping / sample |
| --- | --- | ---: | ---: | ---: | --- |
| 355607 | 318983 10B | 0.518 | 0.439, 0.405 | 75.37° | 88740 / 4198 |
| 355624 | 318985 Fill2 | 0.536 | 0.528, 0.583 | 258.44° | 123888 / 3923 |

* The other two pairings of these raw files with the mosaics give withheld correlations below 0.02. The March 11 files have weak or unsupported fits. That does not establish the absence of an earlier return. With 1538 m/s the two favored fits still have withheld correlations above 0.36. This is consistent with the separate R316/337 site using March 13 recordings.
* Fit the two mosaics to each other outside a central disk of radius 45, 60, 75 or 90 m. All four fits shift the Fill2 point down 13 and right 26 pixels on the nominally aligned main mosaic. This cross-image match is weaker, r = 0.195–0.258. Predict the raw peak using the two outer fits and this offset. Within 12 m take the strongest 3-ping × 17-sample mean. It is 3.16 m from prediction for 355607 and 2.54 m for 355624, at 16.41 and 21.18 dB over local medians respectively. All four masks, the two speed choices at 4-ping heading smoothing and a second 8-ping smoothing at 1500 m/s give the same peak indices. There is no independent absolute position fix.
* Recorded times differ by 10,386.692 s, about 2 h 53 min. Use the R337 type of check on **this different mark**. On five pings find the lowest mean over 80 samples beginning 32–256 samples beyond the peak at stride 8. Both start at +64. Compare to the mean from −320 through −81. Ratios are −5.05 and −4.28 dB. Compare instead to the lowest mean among the mirrored intervals before the peak. Ratios are −4.43 and −3.89 dB. Only 0/129 and 2/128 non-overlapping same-range groups, excluding centres within twelve pings of the selected one, have a lower mirrored ratio. Across 3/5/7 pings and 48/80/112 samples, both mirrored ratios remain negative, but as many as 15 other groups give a lower ratio in one variant.
* This is an echo with a dip on the far side in opposing views. The control groups were not selected as strong echoes. The candidate was, and is one of many screened spots. These are descriptive comparisons, not a false-positive rate. Slope and ordinary bottom relief can create both parts. Nothing here distinguishes an aircraft, measures object height, or puts the leading flight windows within the survey.
