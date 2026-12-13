# Checking the chart result with the AMSA polygons

**Use these figures in preference to the chart estimates in [R169](SWATHS.md).** The weather-dependent visibility of individual objects is still unknown. Replacing the footprints redrawn from CSIRO figures with dated vector polygons changes one day's count substantially. The difference between low and high wind response persists over the five days.

| 06:00 UTC, 199 simulated objects | Mar 28 | Mar 29 | Mar 30 | Mar 31 | Apr 1 | Object-days | Earlier chart | Objects ever inside |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BRAN2015 1.2% | 16 | 116 | 196 | 103 | 67 | 498 | 496 | 199 |
| BRAN2016 1.2% | 4 | **53** | 196 | 85 | 167 | 505 | 465 | 199 |
| BRAN2015 3% | 0 | 0 | 52 | 112 | 14 | 178 | 177 | 152 |
| BRAN2016 3% | 2 | 1 | 0 | 176 | 0 | 179 | 179 | 176 |

At the [CSIRO example launch](https://www.atsb.gov.au/sites/default/files/media/5773567/mh370_ocean_driftiv_oct2017.pdf#page=9), the 1.2% simulations average **2.50 and 2.54 days** in the search polygons. At 3% the corresponding means are **0.89 and 0.90**. The 199 entries are model paths, unrelated to the number of people aboard or the unknown number of floating objects. This counts positions inside a broad polygon. No actual observation, radar range, true flight time or probability of detecting the field is inferred.

### One narrow edge accounts for most of the change

* The earlier chart fit gives 19 BRAN2016 low-windage paths on March 29. The vectors add 34, with **median inward distance 1.74 km** and maximum 5.56 km. The median is under one chart pixel. A 97.2% intersection over union of the two maps did not prevent a nearly threefold count change, because the simulated objects cluster along an edge.
* Across the four 199-path files, repeat the [timing and edge tests](SWATHS.md) using distances to the vector boundary in a WGS84 azimuthal equidistant projection centred on the launch. Densify lon/lat edges to ≤0.01° first. With up to 13.2 km inward or outward movement of edges, and an arbitrary quarter-hour from 00:00–12:00 UTC for each object each day, 1.2% gives at least **345** object-days and 3% at most **312**. Both low-windage simulations retain all 199 objects inside at least once. This is conditional on the specific four clouds and sampled settings. Other ocean models give different results.
* [Vector margins, km](results/sar_margin.csv) · [Counts and sensitivities](results/sar_bran.csv) · [Earlier chart margins, pixels](results/bran_margin.csv)

### How the day labels were checked

The [AMSA surface search layer](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/Search_And_Rescue_Search_Area2014/FeatureServer) has 387 polygon records from 39 labels D11–D52 with gaps at D14, D18 and D51. I interpret D1 as March 8, 2014 by testing all 39 against each of five daily CSIRO charts. Each best match is the expected D21 through D25, with 0.960–0.984 intersection over union at whole chart pixels inside the frame. Every wrong date is below 0.38. Over all nine dates with geolocated RNZAF photos in the workbook, 130 of 132 fall inside that day's areas, including all 57 on the five dates of interest. Frames 5803 and 5937 are 3.34 and 5.42 km outside. The check tests the proposed calendar against available labels. It cannot date every individual feature or verify actual coverage. The layer does not document all timing, modality or completeness details.

[All label comparisons](results/sar_chart.csv) · [Photo tests](results/sar_photos.csv) · [Daily area audit](results/sar_daily.csv)

### Repeated features matter when extending the analysis

Compare full normalized polygon geometries across dates and dissolve each day separately. **Every one of D29's ten and D30's seven polygons appears identically under D31** (April 7), alongside 11 other records. Removing these 17 changes the D31 union from 307,349 to 218,484 km², a difference of **88,865 km²**. D35 also repeats one D34 polygon. Daily areas are ellipsoidal Lambert azimuthal equal-area estimates after densification. The same polygon could have been searched again. The repeats could also reflect record keeping. Keep both interpretations in subsequent calculations. [Exact ID pairs](results/sar_repeats.csv)

### Reproduction and attribution

Run `python3 sar_check.py` for an offline consistency check. To regenerate, install the [requirements](README.md), then run the commands below. Input SHA-256 is in [sar.py](sar.py). The public ArcGIS item credits the Australian Maritime Safety Authority, © Commonwealth of Australia (Geoscience Australia) 2017. See [the source item's use notice](https://www.arcgis.com/home/item.html?id=f20abdfe3acd445fbb9613bc672b73e7) including its qualification about the original KML. No geometry from the service is redistributed. The measured areas here should not be substituted for search plans or observed sweep widths.

```sh
python footprints.py
python bran.py
python sar.py
python sar_check.py
```

The last check also uses the earlier committed chart coefficients and margins. To rebuild those first, follow [the full chart procedure](SWATHS.md).

### Independent follow-up to Indigo R173 and R175

The full 42-date NOAA extract from March 18 through April 28, 77–119°E and 50–11°S, contains 9,070 fixes. The [buoy comparison](BUOY.md) uses the 8,417 on the 39 dates present in this layer. Testing the original polygons individually, 37 fixes are inside, 36 inside first occurrences. The only change is buoy 101655 on April 7 at 18 UTC, inside feature 201 alone and 0.458 km outside the retained area. At 06 UTC it is inside both 201 and 188, 1.30 km inside the retained area. Summing daily area changes gives 89,464.58 km²-days. Dissolving over all dates before computing area gives 1,724,936.61 km² with or without repeats. Neither result establishes repeated flights. [All 37 matches](results/duplicate_control.csv)

Run `python wave_fields.py gdp` and `python duplicate_check.py` after installing requirements to regenerate the scan from both public datasets.
