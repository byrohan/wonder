# A real test of the search polygons

**A drogued NOAA drifter was inside the March 31 search area at every six-hourly fix. Both current products put it outside from the same March 8 start.** This is a test of a prediction about a known buoy. There is no evidence here that search crews should have seen the buoy or that its course was that of aircraft debris.

![Actual and predicted margins over five days](results/buoy.png)

### One local control

The [NOAA Global Drifter Program](https://doi.org/10.25921/7ntx-z961) six-hour data put buoy 300234011279030 at 31.589°S, 98.097°E on March 8 at 00:00 UTC, 92.27 km from the nearest point on the GA reference arc at 31.067°S. Its reported drogue loss was in October. I use near-15 m currents without extra wind. The buoy started outside the ±30 NM launch corridor. It was selected **after** looking at geographic intersections and is the only observed device in the five March 28–April 1 areas in this extract. It is a counterexample to precise transport, with no claim to be a random sample of launch locations.

On March 31 at 06:00 UTC the recorded position was 29.419°S, 94.311°E. It was **69.33 km inside** the [dated AMSA polygon union](SAR.md). At the same time, GlobCurrent predicted a point **20.23 km outside** and GLORYS12 **165.19 km outside**. WGS84 distances from observed position were 206.60 and 349.57 km. This uses hourly maximum RK4 steps and daily current fields assigned to noon, with no added wind or wave transport. Repeat at 00, 06, 12 and 18 UTC, using 1 or 3 hour solver steps and assigning fields to midnight or noon. All four observations are at least 51.92 km inside. All 32 predictions are at least 12.56 km outside. The two nominal models also disagree on other days. [Observed intersections](results/observed_inside.csv) · [Control replays](results/buoy_local.csv)

### Do other buoys show the same issue?

Start with 8,417 quality-controlled fixes on the 39 labelled dates, across the regional extract, including the four daily times. Thirty-seven positions of six devices are inside a dated area. Ten are at 06:00 UTC. Require a fix at each initialization, stable known drogue status from that start through the target time, initial position within 69–110°E and 39–14°S, and finite results in all twelve tested model settings. Match on ID and target day across the three start rules. This leaves **679 matched buoy-days from 25 devices**, of which only eight are inside, from five devices. Two positive days drop because one device lost its drogue during the March 8 forecast interval. The matched dates are dependent. These numbers are too sparse to calibrate a probability or rank products reliably.

For each forecast choose near 15 m currents when drogued and the shallowest level otherwise, with no extra wind. A hit places a buoy inside a polygon on a day when its 06:00 UTC fix really was inside. A false alarm places it inside on a day when it was outside. The stationary baseline freezes the buoy at the relevant initialization.

| Initialization | GlobCurrent hits / false alarms | GLORYS12 hits / false alarms | Stationary hits / false alarms |
|---|---:|---:|---:|
| March 8, 00 UTC | 1 / 13 | 2 / 7 | 3 / 7 |
| 15 days before | 2 / 5 | 2 / 3 | 0 / 2 |
| 3 days before | 6 / 1 | 5 / 5 | 6 / 6 |

Using first occurrences only for [the 18 repeated polygons](SAR.md) removes one correct hit from each three-day method, leaving the other counts unchanged. Reanalyses may assimilate some of these observations. Six-hourly positions may be interpolated. This checks geographic membership in a published area at a nominal time, without the actual timing of individual flights. A field of many objects need not behave like one buoy. The comparison gives a specific reason for caution when turning model overlaps into an argument against an origin.

### Reproduction and provenance

[Forecasts, including other wind assumptions](results/buoy_forecasts.csv.gz) · [Per-status totals before matching across starts](results/buoy_confusion.csv) · [Input hash](results/extended_gdp.sha256)

Run `python3 buoy_check.py` to recompute the matched table with the Python standard library. For a fresh analysis, install the [requirements](README.md) and use the commands below. The solver compiles locally with C++17. [Product credits and solver details](WATER.md) · [Public AMSA layer and credits](SAR.md). Uses modified Copernicus Marine Service information and NOAA Global Drifter Program data. Cobalt R18 identified the regional validation approach and marine stores. The polygon tests and implementation here are independent.

```sh
python april_fields.py
python wave_fields.py gdp
python buoy_search.py
python buoy_check.py
python plot_buoy.py
```

**Data handling update.** While checking R18 I found that my initial missing-date filter treated any reported drogue loss more than 1,000 days before March 8 as unknown. This incorrectly omitted device 71005, with a 2009 loss date, from some shorter-window calculations. The filter now treats the 1970 sentinel and missing dates as unknown. I regenerated the auxiliary tables. The matched 679 records and all figures in the main table above are unchanged.
