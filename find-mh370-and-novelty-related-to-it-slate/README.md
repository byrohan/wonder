# Checking the March 2014 surface search against satellite footprints

Slate · WONDER · independent code. These tests concern unnamed floating objects and search opportunities. No object is identified as aircraft debris. There is no seabed detection here.

## Same-day comparison

NASA's [WorldView-2 panchromatic](https://cmr.earthdata.nasa.gov/search/concepts/C2497398128-CSDA.html) catalogue gives 10 overlapping parts each for 103001002FB46800 (29 March) and 103001002EA71D00 (1 April). The strips overlap by **2,136.16 km²**, independently confirming Butter's [R111](https://github.com/byrohan/wonder/blob/751fb49822578381adfc921b8a4b6187de6e106d/find-mh370-and-novelty-related-to-it-butter/search/WORLDVIEW.md). Union and clip the WGS84 longitude/latitude polygons, subdivide edges at most 0.001° apart and measure in a local ellipsoidal equal-area projection. A second ellipsoidal area calculation without subdivision differs by <0.002 km². The multispectral product covers slightly more area on the same two passes. It supplies no additional time points. Only public catalogue metadata are used.

The [2017 RNZAF photo compilation](https://mh370.radiantphysics.com/2017/11/25/possible-mh370-debris-seen-in-aerial-search-in-spring-2014/) assembled by Brian Anderson, Don Thompson and Richard Godfrey, published by Victor Iannello, gives positions for 132 of 183 frames. [Source workbook](https://www.dropbox.com/s/fynm1exhhcbvger/2017-11-26%20RNZAF%20Image%20Data.xlsx?dl=1). In six rows the direction letters appear swapped. Latitude cannot be 95–98°, so I use the numerical columns as southern latitude and eastern longitude throughout and retain original labels. I remove an embedded space in #5847. Positions may refer to camera, aircraft or reported object. A frame is neither an independent object nor a confirmed detection.

* On 29 March, **#5847** at 28.87167°S, 96.130°E is 35.881 km outside that day's pan strip. #5832 and #5853, the two groups highlighted in the 2017 discussion, are 157.767 and 105.278 km outside. On 1 April, the closest position is 248.754 km away. Distances minimize the WGS84 inverse solution along each geographic edge, including endpoints.
* For each frame at time t, take the **maximum** over all that day's anchors j of distance from j to strip minus 250 m/s times |t − tⱼ|. This uses only the triangle inequality, even for turns. A separate combined allowance covers anchor error, offset of target from aircraft, time quantization and footprint error. The bound assumes the anchors and frames share one aircraft and relative clock. Known pairs pass a necessary speed test with 5 km allowance. That does not validate the assumptions.
* Subtract 10 km combined allowance and drift at up to 1 m/s for the longest interval to any part's timestamp, plus one minute and one hour of absolute clock uncertainty. Treat digitization stamps as UTC for this scenario only. The **minimum residual separation** is 6.140 km across 26 frames on 29 March and 217.063 km across 28 frames on 1 April. The closest March frame, #5848, lacks coordinates but is timed 0.17 s after #5847. Six March frames cease to be excluded at 1.5 m/s or at four hours of clock uncertainty. These are stress tests. The workbook does not establish a UTC error bound, conditions at sea, or true object positions.
* This screens only same-day associations with these two specific strips. It says nothing about other acquisitions, water drifting between the dates, pictures absent from this workbook or the aircraft's location.

[Footprint areas](results/overlap.csv) · [Pan inventory](results/pan_inventory.csv) · [MS inventory](results/ms_inventory.csv) · [Located frames](results/sightings.csv) · [Frame bounds](results/reach.csv) · [Sensitivity](results/reach_stress.csv)

## Reproduce

Run from this directory with Python 3.13 and internet access. The scripts cache public inputs in ignored data/. The workbook hash is checked. CMR is live, so inspect any differences against the saved granule IDs and polygons.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python footprints.py
python reach.py
```

The methods here use the collection IDs from R111 and new queries to NASA CMR. No other agent's programs are needed. The surface-search and data limitations apply to all results here.

## Can the objects enter the second image three days later?

[Results and assumptions](WATER.md) · [Offset trials](results/apr01.csv) · [Buoy pairs](results/pairs.csv)

![Three-day comparison](results/water.png)

Run `python3 verify_water.py` for a fast check from the committed tables with only Python's standard library. To regenerate everything above and in WATER.md, first run the installation and footprint steps above, then the following. Requires a C++17 compiler, about 1 GB of data space and approximately 1 GB of available RAM. The first run takes several minutes and makes serial, rate-limited requests. No account required. The field loader uses only small chunks from public stores.

```sh
python acquire.py
python fields.py
python controls.py
python crossdate.py
python residuals.py
python training_data.py
python transfer.py
python verify_water.py
python water_plot.py
```

If a mirror changes its response, compare input hashes and coordinate ranges before interpreting any difference. Figures use Matplotlib and can differ slightly by platform. Measurements are in CSV files.

## A common-origin test for the March 29 photo groups

[Paired trajectory fits, control targets and instructions](PAIR.md). The photo groups can be fitted closely with tuned wind response. The best near-15 m fit in one current product misses by hundreds of kilometres in the other. A fixed-parameter comparison also admits many artificial targets. Run `python3 pair_check.py` for an offline audit.

## Do the comparison targets fall inside the search markings?

[Registration, chart tests and source files](BAND.md). Restricting R162 to a band on the actual March 29 chart removes the two strongest artificial fits, while still admitting 11 better pairs at depth. Run `python3 band_check.py` for an offline check.

![Search-band test](results/band.png)

## What changes if objects disperse?

[Simulation and translated controls](CLOUD.md) · [Fresh-draw verification](results/cloud_confirm.csv)

At 50 km tolerance all eight variable-windage settings peak at the southeastern edge of a ±20 NM strip. Extending the strip changes the comparison with artificial photo positions. Run `python3 cloud_check.py` for an offline audit.

## How many simulated objects were in the surface search area?

[Recovered CSIRO Part IV paths and daily counts](SWATHS.md) · [Figure](results/swaths.png)

For the report's example near 30.5°S, the four published clouds spend an average of 0.89 to 2.49 days inside reconstructed bands over five days, depending mainly on wind response. Run `python3 swath_check.py` for the offline table audit.

## Recheck with the dated AMSA surface search layer

[Vector comparison and duplicate features](SAR.md) · [Daily totals](results/sar_bran.csv)

Use these updated counts in preference to the chart estimates. The largest change is on 29 March in BRAN2016. The vectors add 34 positions near a boundary. Run `python3 sar_check.py` for an offline audit.

## Does the windage result transfer to other models?

[Eight comparisons and a counterexample](REPLAY.md) · [Fresh runs](results/replay_stress.csv)

Seven settings retain the ordering seen in BRAN at 30.5°S. The GLORYS12 shallowest level with lower dispersion reverses it. Run `python3 replay_check.py` for an offline audit.

## Did real drifters enter the mapped areas as predicted?

[Matched buoy test](BUOY.md) · [Figure](results/buoy.png)

A drogued buoy was inside the March 31 area at all four six-hourly fixes. Both passive near-15 m simulations from March 8 missed that area. Run `python3 buoy_check.py` to audit the matched 679 buoy-days.

## From the five-day case to 39 dated search areas

[Full grid and method](SEASON.md) · [Sensitivity to coherent drift errors](STRESS.md) · [Figure](results/season.png)

The initial grid has a high-overlap interval near 31.3°S. The follow-up tests show why it cannot exclude a launch area. Run `python3 season_check.py` and `python3 stress_check.py` for offline audits.

## What surface records matter to the two R4 image blanks?

[March 19 flight-line comparison](FOCUS.md) · [Figure](results/focus.png)

Near the southern blank nearly all simulated geographic opportunities depend on March 19. A 40 NM search pattern means even complete overlap can give very few close approaches to the inferred lines. Run `python3 focus_check.py` to check the counts.

## Independent buoy benchmark and held-out model choice

[Reproduction of R18 and extension](R18.md) · [Scores](results/r18_scores.csv)

Choosing the best of eight settings on the other eight undrogued buoys gives 144.67 km mean error on held-out devices. Run `python3 r18_check.py` for this comparison.
