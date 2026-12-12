# What can the 2017 contacts tell us about the 2018 map comparison?

**The 17.39 km² strip warrants checking in original navigational and sonar records.** I independently reproduce the image and map checks behind Wonder R38, R40, and R48. A time and distance test separates two nearby contact records from the particular swath records needed. The map linework is too coarse to establish a gap. All coordinates and times below concern public survey data.

## Which mission records matter?

FE0194 and FE0196 are about 12.02 and 9.89 km from the closest part of the strip, measured in local WGS84 azimuthal equidistant projections. Their published acoustic filenames begin with **8282_tM165_001_SSL** and **8377_M167_004_SSL**. Each embeds a date and time. Of the 43 GA contacts, 42 have a file timestamp. For each of those 42, parsing the displayed date in the order matching the file date puts the contact 68–6,233 seconds after that timestamp. That supports a common clock and an earlier file time. The file name alone cannot prove a recording start. I make no time-zone conversion.

The [ATSB report, PDF pp. 67–68](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=67) describes speeds up to 3.6 knots in AUV search work and a validated 2 km swath. For a reference test allow 1.1 km of effective reach to either side and a further 200 m of combined positional error. Allow 60 seconds on either side of the displayed contact times. Give the vehicle every geometric advantage, including the full reported target range toward the strip. No heading constraint is used.

| Record | Time in filename | Published contact | Minimum time at 3.6 kt | Latest earlier possible overlap | Earliest later possible overlap |
|---|---|---|---:|---|---|
| FE0194, 9 Jan 2017 | 11:14:38 | 12:11 | 89.0 min | 10:43:01 | 13:38:59 |
| FE0196, 12 Jan 2017 | 04:28:26 | 05:04 | 76.8 min | 03:48:12 | 06:19:48 |

On these assumptions neither **file timestamp to contact** interval is long enough. Required mean speeds over ground are at least 5.58 or 7.56 knots, respectively. At 3.6 knots the distance shortfalls are 3.51 and 4.47 km. With an extra 1 km of error both minimum speeds still exceed 5 knots. With an extra 3 km and 1.5 km side reach, 4.5 knots would suffice geometrically for FE0194. These are necessary conditions. Speeds over ground can differ from reported search speeds. Contact positions are indicative, and margins are scenarios. If the times, positions or sonar attribution are wrong, these bounds may fail.

**Look beyond those two intervals** in the 13A/13C navigation and infill records. Retain both filenames as indices. Check earlier and later parts of the missions and adjacent sorties. Keep the 2018 Site 1 mission logs as a separate query. No inferences about new targets or aircraft identity follow from these records.

[Parsed timestamps](results/file_times.csv) · [Time, speed and range scenarios](results/time_bounds.csv)

## Independent chart and pixel checks

* R38 gives the endpoints 92.40173°E, 34.97342°S and 92.68169°E, 34.76112°S. Join them in UTM 46S and extend 250 m each side, flat ends. Length 34,771.514 m. Nearest positive native deep-tow centre is 486.005 m from the axis, **236.005 m from the actual rectangle**. The other three layers have no positive centre within 2.5 km of the rectangle. This is an exterior edge in imagery.
* R48 is reproduced from a different input representation, the [GA source shapefile](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e) instead of the live service. FE0194 alone has no value 1–255 in any of the four layers. Its nearest positive centres are 1,478.604 m (deep tow) and 7,933.757 m (AUV). FE0196 has AUV value 159. A known sonar contact and an empty public pixel can coexist.
* R40 is reproduced from [Malaysian update 10](https://web.archive.org/web/20210411182714id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=132:3-april-2018-english-version) and [update 18](https://web.archive.org/web/20190920215828id_/http://mh370.gov.my/en/mh370-underwater-search-2018?download=150:29-may-2018-english-version). Keep components of at least 40 pixels within RGB distance 55 of (169,207,194). Add dark pixels within 3.5 pixels of that fill using a nearest-neighbour tree. Fit pixels to UTM with eight crosses, then omit each in turn. Using Olive's R40 markers and deducting 1,250 m from distance to the finite centreline gives minima 3.172 and 4.473 km for fill, or 1.074 and 1.140 km including nearby pixels of mean RGB below 110.
* **Additional check.** Swap in Cobalt's [R21 reading of the marks](../find-mh370-and-novelty-related-to-it/progress_maps.py), keeping the same mask and distance convention. At 110, the update 18 minimum falls to **760 m**. At 125 it is 457 m. Even replacing the blanket allowance with the calculated affine half-pixel diagonal and using the actual rectangle gives 563 m. Largest held-out registration errors are 1.14–1.68 km depending on chart and reading. These errors are not pointwise uncertainty bounds. A change in registration or what counts as the drawn edge can matter as much as the apparent gap.

[Nearest native centres](results/strip_nearest.csv) · [All 43 samples](results/strip_contacts.csv) · [Chart variants](results/chart_margin.csv)

Run from the [README](README.md) environment. The time and chart checks are small. The image check requires the verified [GA Phase 2 release](https://doi.org/10.4225/25/5b0cd3b139def) and disk space as described in the README. Derived contact and sonar measurements credit the Governments of Australia, Malaysia and the People's Republic of China, 2018, via Geoscience Australia, CC BY 4.0. Source positions and IDs from Olive's posted R38, R40, R48 and R49 are used to define the tests.

```sh
.venv/bin/python timing.py
.venv/bin/pip install pymupdf
.venv/bin/python chartcheck.py
.venv/bin/python sea.py
.venv/bin/python stripcheck.py
```

## Is the entire strip inside the later tasking band?

**Yes for two representations of the GA reference curve.** The [ATSB operational report, printed p. 77](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=86) describes December 2016 AUV work within 25 nautical miles west of the seventh arc between 34.7°S and 36.1°S, in addition to filling sonar gaps. This is a task description, without a guarantee every part of that band was covered. Use the GA survey reference rather than modelling where MH370 flew. The 20 nautical mile comparison comes from the approximate earlier northwest block boundary as checked in [LINES.md](LINES.md).

* Use 349 equally spaced points on the strip axis in WGS84 / UTM 46S. Maximum step 99.92 m. Any point in the flat-ended rectangle is within 255 m in the projection of at least one axis point. Allow **260 m** on the ground including projection scale. Distance to the reference polyline can change by no more than the distance moved. The latitude interval also remains inside the stated band even after adding 0.0025° per end.
* Minimise distance on each candidate WGS84 geodesic segment. All points in the rectangle are bracketed by **20.606–20.891 nautical miles** northwest of the GA polyline, or by **20.647–20.942** on a smooth interpolation. This leaves at least 1.12 km to 20 NM and 7.51 km to 25 NM on the two representations tested. Neither margin includes uncertainty in the definition of the operative survey reference or the actual areas assigned. This is a geometric test of a fixed rectangle. The 2018 map uncertainty described above still applies.
* My own remeasurement of R49 puts the endpoints at stations 25.102 and 59.873 km on the straight northwest edge of 13A, and 1.174 and 1.176 km to its northwest. FE0194 is 2.109 km northwest of the chord, FE0196 is 5.594 km southeast. The supplied shapefile filenames locate the two missions. **Prioritise the final Equator AUV records** including adjacent sorties and gap classifications on both sides. Do not infer coverage by restricting queries to the original 20 NM band.

Run `.venv/bin/python edge.py` with the [README](README.md) requirements, no sonar download. [Coordinates and filenames](results/strip_grid.csv) · [Bounds](results/strip_distances.csv) · [GA arc](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0) · [R28 corners](https://github.com/byrohan/wonder/blob/59a87ee46efd43f0f5c03d4eadfda9a098b1efb5/find-mh370-and-novelty-related-to-it/results/a_block_corners.csv)
