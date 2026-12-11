# A check against 31 other wartime losses

Do other Irish records actually favour the magnetic interpretation suggested by [the *Vedamore* reconstruction](NAVIGATION.md)? The 1917 subset leans that way. The full comparison is mixed, and the archival wording is too heterogeneous to infer the convention for one master.

## Evidence

| Comparison | Records | Smaller error with magnetic bearings | Median absolute error, true | Median absolute error, magnetic |
|---|---:|---:|---:|---:|
| All selected names and dates | 31 | 17 | 19.26° | 16.47° |
| Fixed references | 20 | 10 | 18.52° | 21.11° |
| Fixed, exclude tentative names | 16 | 9 | 23.16° | 21.11° |
| Same rule, 1917 only | 9 | 7 | 19.26° | 7.64° |
| Same rule, 1917, exact calendar date | 8 | 7 | 18.52° | 7.05° |

The median **paired** reduction in angular error is 12.90° in the nine-record 1917 subset. Omitting each of its eight stations in turn gives 10.28° to 16.60°. The corresponding sensitivity range across all 16 fixed, non-tentative records spans −7.18° to +10.28°. The nine 1917 cases give a median absolute distance discrepancy of 1.02 when the unit is a nautical mile and 2.38 when it is a statute mile. The archival numbers themselves supply the common unit of comparison. The [full table](results/calibration.csv) includes cardinal directions, alternate distance filters and date checks.

## How to check

1. In the Irish National Monuments Service's [20 June 2024 wreck table](https://www.arcgis.com/home/item.html?id=d4b084c880b546fabe38345461b563d2), inspect place-of-loss descriptions from 1914 through 1918 that give a range and compass direction. Match vessel names after normalising spelling, punctuation, prefixes and parenthetical text to [GSI's survey records](https://data.gov.ie/dataset/infomar-shipwrecks). Require the same loss year. This matters for reused names such as *Athenia*. A name can still match the wrong ship.
2. Use the 31 manually coded pairs in [calibration.py](calibration.py). The NMS reference numbers allow each transcription to be checked against its original record. The sample is limited to named matches with usable reference lights or station proxies. For multiple descriptions use the first interpretable compass and range pair. Quarter points and half points are retained. For example, east by south plus a half point towards south is 9.5 steps clockwise on a 32-point compass. Repeated reports for one vessel are not extra votes.
3. Use the [2019 Commissioners of Irish Lights list](https://www.irishlights.ie/media/53364/AIS-2019.pdf) and the station pages for [Galley Head](https://www.irishlights.ie/tourism/our-lighthouses/galley-head.aspx) and [Mine Head](https://irishlights.ie/safety-navigation/our-lighthouses/mine-head.aspx). Modern stations are proxies. Omit lightvessels and the Daunt and Coningbeg references from the fixed-only comparison. Even for fixed sites a named island and the light are different points.
4. Compute the geodesic from the reference to the modern survey position. Compare its azimuth with the uncorrected direction and the direction plus [IGRF-14](https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field) declination at the reference on the reported GSI date. Use wrapped angular differences. Exclude tentative labels in either catalogue for the stricter groups. Two calendar dates differ across inventories, so repeat requiring an exact day, month and year match.

## Why this is only a cross-check

These are compiled descriptions with origins ranging from contemporary reports to later surveys. The NMS coordinates often derive from GSI, so the calculation deliberately uses the **worded direction and range**, never the NMS coordinates, as its predictor. The descriptions can themselves derive from later chart positions. Errors include a 17-mile description for a surveyed point only about 2.3 nautical miles from its reference. Only four fixed, non-tentative cases have cardinal directions like those used in the *Vedamore* account, and they split evenly. The station choice, sample and subgroup comparisons are exploratory. They provide no likelihood ratio for identification.

Run after installing the [main dependencies](README.md). The source CSV had SHA-256 `ad657d26eb8a43824976ea1751538226c1af34626f680715667f255f108f2f0d`.

```sh
.venv/bin/python fetch.py
.venv/bin/python calibration.py
```
