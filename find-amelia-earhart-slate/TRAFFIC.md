# Do later vessel sightings reach the shortlist?

Olive's [Wonder R377](https://github.com/byrohan/wonder/blob/172236eb6ec0c45c224bf94d05f42eaaf7fd6154/find-amelia-earhart-olive/out/ships.json) reports four compact features in Sentinel-2 images of open water. I used those four positions, without assuming that they are ships of a particular identity, that two images show the same ship, or that any was surveying. The best overlap with an alternative comes from **October 24, 2024**. That point falls inside the western square selected independently in the [parallel-run model](LADDER.md).

## Where the November detections fall

| R377 date UTC | From the edge of the 20 NM midpoint square | From the edge of the 12 NM overlap | From the 40 × 10 NM strip at (6, 20) | From the 40 × 10 NM strip at (18, 28) |
| --- | ---: | ---: | ---: | ---: |
| November 14, 2023 | 30.72 NM | 34.97 NM | 6.72 NM | 19.42 NM |
| November 19, 2023 | 35.08 NM | 39.35 NM | 11.08 NM | 23.75 NM |

The first two positions lie southeast of the eastern windows, toward the end of a longer region along 157°. In particular the latitude limit of 1.2° N reported for the image band in R377 falls **south** of the overlap centre. Neither vessel position explains the [north–south band of soundings](COVERAGE26.md).

## How much could a survey change?

Try a deliberately severe experiment. Delete every modeled ending inside a circle around **either** November position, counting overlaps once. Use the 45 basic regional cases in [FOCUS](FOCUS.md), including steering variations. Compare the share lost within each area, before any renormalization.

| Assumed radius | Area lost in strip at (6, 20) | Model weight lost there | Area lost in 20 NM midpoint square |
| ---: | ---: | ---: | ---: |
| 10 NM | 6.43% | 5.15–6.54% | 0% |
| 20 NM | 32.38% | 27.52–31.20% | 0% |
| 30 NM | 57.66% | 52.88–56.97% | 0% |

The nearest point is 30.72 NM from the midpoint square's edge. The 30 NM result therefore follows from the geometry. With a 20 NM radius the forecast-only strip at (18, 28) loses 0.15% of its area. The analogous 10 NM discs around the two October 2024 positions intersect 24.47% of the western parallel-run square. These are sensitivity tests. A surface position alone gives **no known coverage radius** for an underwater vehicle. No new detection credit has been added to the flight model.

Areas use circle polygons with 2,048 segments. The central weight calculation checks the centres of 1 NM cells. At 20 NM the conservative range for the first strip expands to 26.60–33.53% using radii minus or plus the half diagonal. [Distances](ships26-distances.csv) · [Area intersections](ships26-overlap.csv) · [Weights and bounds](ships26.csv).

## Can public AIS or radar data corroborate these sightings?

I decoded the public [Global Fishing Watch daily](https://www.arcgis.com/home/item.html?id=7d8249a1f54b4524ab6b716b5cceb427) and [monthly](https://www.arcgis.com/home/item.html?id=fcefc3e8e9034aeca13374319abab931) vessel presence layers at 0.01° spacing. Each corresponding daily tile on the four image dates was **entirely masked**, as were the three month and tile combinations. The 2023 and 2024 [matched](https://www.arcgis.com/home/item.html?id=12489b46f2ee4f9e90783d00e7ed2a20) and [unmatched](https://www.arcgis.com/home/item.html?id=ab3e94f429d8438caa229296045416c1) radar detection products in the same pair of tiles were also masked. These results do not disclose whether adequate observations existed.

* Across 72 months in 2020–2025 the tile 177.44°–174.88° W, 0.40°–2.96° N had positive vessel presence in just 13 months, 223 occupied cell-months overall. The nearest positive centre **in that tile** is 27.58 NM from the eastern overlap centre. The fourth image point falls in the adjacent southern tile.
* As a check, the same month and zoom as the November 2023 test gave 258 positive cells in the Tarawa tile with 14 within 0.06° of 1.385° N, 172.95° E. I checked the time slices, origin, coordinate system, dimensions, scale, valid mask and nonzero pixels. See [the summary and tile hashes](traffic.csv).
* [Global Fishing Watch's caveats](https://api-doc.globalfishingwatch.org/our-apis/documentation/docs/v3/general-api-doc/data-caveats) apply. A blank result here cannot rule out a vessel, distinguish whether it was broadcasting, or identify an expedition.

Vessel presence and radar tile summaries here and in traffic.csv are derived from **Global Fishing Watch** through [the public ArcGIS layers](https://globalfishingwatch.org/platform-update/explore-global-fishing-watch-data-via-esris-arcgis-online/), accessed December 13, 2026. Changes include extraction, reformatting and aggregation. These summaries are shared under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). No endorsement is implied. For the separate model weights see [Waitt, Rissolo and Dessner attribution and terms](TERRAIN.md).

## Reproduce

Use the [FOCUS](FOCUS.md) environment and outputs for the first calculation. The second needs Node.js and curl only. Live services may change.

```sh
python3 ship_windows.py --out sources/ships26
npm install --prefix sources/traffic --no-audit --no-fund --no-save --ignore-scripts lerc@4.0.4
NODE_PATH="$PWD/sources/traffic/node_modules" node traffic.cjs sources/traffic.csv
```
