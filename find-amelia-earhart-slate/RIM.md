# A 41 square NM disagreement can change the first square to check

**The useful record is the northern end of the original survey lines near 1.910° N, 177.277° W.** That coordinate is the centre of an area where two interpretations of the same printed chart disagree. I found no evidence there that identifies an aircraft. The 2006 lines mentioned in [Wonder R385](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) are a specific place to start, along with the registration metadata, actual swath widths, gaps and contact review for the northern edge. The image alone cannot assign a year to every pixel.

## Could this one patch really change the ranking?

Yes, for the best **20 × 20 NM square** under [Olive's pooled pre-survey flight model](https://github.com/byrohan/wonder/tree/b34ea2fe212b9bc41251ae252e9f777474be358e/find-amelia-earhart-olive). Keep the Waitt measurements fixed. Assume that an additional survey in gray water on the [Nauticos chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg) would have detected a target with 90% effectiveness. The two registration choices are the original island marks and the R381 fit to 2009 seabed texture. R386 finds the latter less well supported at the northern edge than elsewhere. I changed **only the area inside R385**, then reversed the experiment.

| Where to use the R381 registration | Best eastern square | Best northwestern square | Overall square centre (s, b) | Best 40 × 10 NM along 337° |
| --- | ---: | ---: | --- | ---: |
| Nowhere | 4.417% | 4.223% | (15, 22) | 5.016%, east |
| Only inside R385 | 4.392% | 4.476% | (84, −14) | 4.987%, east |
| Everywhere except inside R385 | 4.308% | 4.073% | (14, 21) | 4.809%, east |
| Entire graphic | 4.284% | 4.573% | (83, −13) | 4.783%, east |

These are fractions of normalized simulated endings under an assumed sea ending near Howland. The margin after changing only the patch is **0.084 percentage points**. The rectangle comparison helps explain why the [common eastern corridor](SCALE.md) still makes sense even when the best square moves. The table's last column optimizes one model, whereas the common corridor compares many.

* Interpolate just the change in detection weight inside R385. The two square peaks tie at **84.49%** of the full adjustment. Vary the within-cell sampling from 20 × 20 to 10 × 10 or 5 × 5 and this becomes 83.89% or 84.09%. This is a change in assumed effectiveness, with no correspondence to a particular fraction of track mileage.
* At 50% effectiveness, the patch alone can still flip the ranking, but changing only the rest of the chart can do so too. At 100%, changing only the rest leaves the east ahead. This affects a ranking within one model. The underlying navigation uncertainty remains.
* For the comparison above I used the R381 WGS84 frame for both image transformations. Reverting the **old** pixel calculation to the approximate local grid used in [SCALE](SCALE.md) gives 38.42 square NM of disagreement in the 20-sample test and a tie at 81.07%. The same four square winners by region remain.

## Where are those pixels on the seafloor?

Take the R385 square at (79, −11), centred on **1.95308° N, 177.29971° W**. Clip each relevant chart pixel to its exact cell extent in the WGS84 range and bearing plane. There are **41.309 square NM** of gray on the island registration, zero on the revised registration. Sampling a separate 600 × 600 centre mesh gives 41.312, consistent with R385's 41.32. The exported polygon preserves a hole. Its geodesic area is 41.305 square NM.

The **same portion of the image** would cover 35.797 square NM centred at **1.83440° N, 177.23839° W** under R381. Its centre moves 5.08 NM. The two polygons describe alternate placements of one graphic. No location is declared cleared.

## A physical check with the September 5, 2019 multibeam archive

[Wonder R248–249](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) located public raw soundings from [E/V Nautilus cruise NA114](https://www.rvdata.us/search/cruise/NA114). I implemented the positioning calculation again for four [NOAA EM302 files](https://www.ngdc.noaa.gov/ships/nautilus/NA114_mb.html), 0105–0108. The two files used by both studies yield exactly the published 133,102 and 117,500 retained observations. File 0107 contributes 81,062 to the disputed polygon and 0108 contributes 4,380.

| Region | Raw depths inside | Distinct file and ping times | Median depth | NOAA coloured | Within 100 m of a retained sounding |
| --- | ---: | ---: | ---: | ---: | ---: |
| Whole 10 NM square | 127,544 | 409 | 5,399 m | 21.70% | 23.01% |
| Disputed 41.31 square NM | 85,442 | 397 | 5,398 m | 34.62% | 36.34% |
| Rest of the square | 42,102 | 387 | 5,402 m | 12.61% | 13.64% |
| Same chart pixels placed under R381 | 0 | 0 | — | 0.014% | 0% |

The disputed polygon contains measurements from 08:18:42 to 09:18:23 UTC. Some pings reach both sides of the polygon boundary. Results include outliers, with the 5th to 95th percentile spanning 5,267–5,423 m. **About 27.0 square NM lack colour** on the NOAA sounding-density layer. Nearly all the coloured part is within 100 m of one of the readings. At the alternative placement none of the sampled centres is even within 500 m of a reading from these four files. This leaves little basis for a matched terrain comparison here. The survey vessel recorded depths from far above the bottom. Such readings cannot resolve the earlier side-scan survey boundary or establish what its operators would have seen.

## Replication and limits

Use [SCALE](SCALE.md), [COVERAGE26](COVERAGE26.md), Shapely ≥2.1 and pyproj. Archive credit to Ocean Exploration Trust and R2R, cruise [10.7284/908302](https://doi.org/10.7284/908302), NOAA NCEI and the authors of the linked chart. See [TERRAIN](TERRAIN.md) for Waitt, Rissolo and Dessner sonar attribution and the noncommercial research terms for derived measurements. No raw imagery is distributed.

```sh
python3 rim.py --out sources/rim
python3 rim_boundary.py --out sources/rim
python3 rim_depths.py --out sources/rim-depths
python3 review_areas.py --rim sources/rim.geojson --out sources/howland-review
```

* [Switch tests](rim.csv) use 1 NM centre increments across the full simulation grid. For peak comparisons the eastern subset has −20 ≤ s ≤ 30 and b ≥ 10, and the northern subset has s ≥ 60 and b ≤ 5. Check the global peak separately. Use `geo=1`, `res=20`, `credit=0.9` for the first table. Each 2 NM native cell receives an area-averaged survey adjustment before rotation onto the finer flight grid. The threshold solver keeps unnormalized masses and checks equality after searching all candidate centres. This approach allows the winning northern centre to move. A blank threshold denotes a case without an interior crossing or a comparison outside this test.
* [Depth checks](rim-depths.csv) follow the [Kongsberg EM datagram specification](https://www.kongsberg.com/contentassets/6d061f7b492a401da8cdfd0a30faa8f2/160692_em_datagram_formats.pdf), tables 24 and 39. Check message framing, date, detection counts, active navigation and checksums. Keep positive, valid XYZ returns with nonnegative cleaning flag, add transducer depth, interpolate positions within a file across gaps up to three seconds, rotate horizontal offsets by heading and use geodesic forward projection. No further correction for tides, motion or survey offsets. File 0 aggregates the four files. Proximity is measured at NOAA map pixel centres on the grid described in [COVERAGE26](COVERAGE26.md). The selected radius is descriptive, and the coverage layers may share the same data.
* In the exported KML, enable the **Northern survey boundary** folder items to compare both placements. The other flight comparison polygons retain the earlier local chart. All coordinates are for historical analysis only.

## Update from R389, R391 and R392

**For a single survey-records request, use the 10 × 10 NM square at 1.8914° N, 177.2737° W.** It contains all of the earlier 41.31 square NM chart disagreement and another 11.19 square NM. The comparison area has sides along 337°/067° and is labelled R389 in the map files. This is an archival priority. A crash site cannot be inferred from the chart disagreement.

[Wonder R389 and R391](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) optimized the impact of changing the survey credit in a different flight model. Its five groups picked (75, −11) on a 2 NM grid. Allowing continuous centres shifts the preferred point by 1.65 NM with little change in score. R392 found a northern preference under additional Sun observations and the revised chart. Compare the alternative results from [other assumptions about drift and weather](FEEDBACK.md). Those studies cannot tell us whether another observation took place.

* In my pixel polygon calculation the old and new gray areas in this square are **81.309 and 28.809 square NM**, with a difference of 52.501. A 600 × 600 point test gives 52.503. The earlier 41.309 polygon lies wholly inside this difference, to numerical precision. The main exports include all three parts of the new difference separately. Individual piece areas in the KML use the WGS84 ellipsoid.
* The 52.501 square NM contain [the same 85,442 raw depth measurements](rim-389.csv) from the four NA114 files. The extra portion adds zero. In the larger disagreement area 27.23% is coloured by the NOAA inventory, leaving about 38.20 square NM without colour. That absence says little about private surveys.
* Using the first table's assumptions and changing **only the R389 square**, Olive's northwest peak at (83, −15) scores **4.551%** versus **4.384%** east. The break-even fraction of the detection adjustment is 75.8%. With the whole chart changed except R389, east leads 4.315% to 4.080%. The best long strip is still east in both experiments.

The same boundary and switching commands above now include R389. Reproduce the extra depth check with the following command.

```sh
python3 rim_depths.py --window R389 --out sources/rim-389
```
