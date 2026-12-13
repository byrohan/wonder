# Public depth data near the candidate squares

![Where the depth grid has gaps](atlas.png)

Two different surveys can be present in the same area while only one is named in a compiled depth grid. The comparison with the older Argo cruise illustrates the difficulty with assigning search coverage from a map.

## Reproduce

From this directory with Python 3.11 or later and curl, run these commands. The Scripps downloads total about half a gigabyte and are checked against SHA-256. The NOAA index is a live query. Its survey count may change.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pyproj pymupdf shapely netCDF4 matplotlib
python3 sources_map.py
python3 argo.py
python3 atlas.py
```

Check the identifier by eye on [PDF page 84, printed page 83, ten-degree square 5017](https://repository.library.noaa.gov/view/noaa/13446/noaa_13446_DS1.pdf#page=84) of the 1978 marine geophysical data holdings. The NOVA01AR row gives file number **15010048**. That key matches SID 51634 in the [Scripps v2.4 source list](https://topex.ucsd.edu/pub/srtm15_plus/sid_filelist_metadata.txt.V2.4). [NOAA's map index](https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/trackline_combined_dynamic/MapServer/1) gives Scripps, Argo, NOVA leg 1, 1967. Layer 7, side scan, returns no features for this query. Privately held searches are an obvious limitation.

## Results

Rose supplied the areas in R257, R258 and R266. Here their distances are WGS84 from Howland at 0.8067° N, 176.6167° W with s along 337° and b along 067°. See the [surface searches](HOWLAND.md) for their definitions and the small projection difference in those calculations. Count the centres of 15 arc-second cells in both [SRTM15+ source grids](https://topex.ucsd.edu/pub/srtm15_plus/). Both versions give the same IDs in all five squares. [Tozer et al., section 5.1](https://topex.ucsd.edu/sandwell/publications/180_Tozer_SRTM15%2B.pdf) explains why one ID may hide other soundings in the same cell. This compares shared sources with R259, without assuming the grids are independent.

| Area | Centres with nonzero source ID | Share | Largest inscribed radius without such a centre (NM) |
| --- | ---: | ---: | ---: |
| A | 0 / 1,606 | 0% | 5.00 |
| B | 1,526 / 1,608 | 94.90% | 0.825 |
| N | 119 / 6,421 | 1.85% | 8.00 |
| E | 2,344 / 6,420 | 36.51% | 2.97 |
| E2 | 1,953 / 6,420 | 30.42% | 3.45 |

The nearest named cell centre to A is 0.990 NM outside it. B’s named centres are all attributed to NA114. The largest disc in N lies at s=88, b=−12 (2.0848° N, 177.3730° W). Search every 0.025 NM in both directions and cap the nearest-centre distance by the distance to the square boundary. The resulting radius is a lower bound within 0.018 NM by the triangle inequality. These circles only describe the grid. A cell centre can sit away from the original sounding and outside a survey footprint.

## Can a line in the archive fill the northwest gap?

The NOVA01AR index line misses A by 2.151 NM and clips B for 4.488 NM. A 90.8 NM straight segment of that simplified line crosses this region. For s from 55 to 100, 43 preserved Argo source centres are within 0.24 NM of the line. Yet there is a **14.45 NM break** between those flanking the corner. Interpolation across it would miss A by 2.01 NM and cross B for 4.18 NM. Of 80 distinct nearest grid cells sampled on that chord, 33 carry NA114, 45 have no ID and two are the endpoints. Neither the missing portion nor the earlier raw soundings can be reconstructed from that test.

In E and E2, the median separations of actual Argo-labelled cell centres from the index line are 2.94 and 1.52 NM, reaching 3.46 NM. Thus taking the archive line literally could be wrong on the scale of its clearance from A. The next useful check is the original navigation and sounding sequence for Argo. It could improve terrain knowledge. None of these tests establishes that the aircraft could have been resolved in a survey.
