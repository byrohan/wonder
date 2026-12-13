# A north–south strip through the eastern overlap

[NOAA's coverage map](https://iocm.noaa.gov/seabed-2030-bathymetry.html) shows soundings where two global grids leave an apparent gap. This is a reason to look for better survey records before calling a location unsearched. The layers here describe the availability of depths at roughly 100 to 460 m spacing. They cannot determine whether a crew could detect the Electra.

![Seabed map and enlargement of the overlap](chart26.png)

## The location

Take the overlap of [E16 and E32](ISLAND.md). It is a 12 NM square centred on **1.29588° N, 176.31737° W**, 34.41 NM northeast of Howland. In the flight chart it runs from 14 to 26 NM on s (337°) and from 22 to 34 NM on b (067°). The boundaries came from two sets of flight experiments. They were fixed before checking the NOAA layer.

* In the [Scripps data](SEABED.md) just 3 of the 2,304 grid cell centres inside this square have a source identifier. All three are 17742, associated with TR229096.cm in the older source list. The corresponding [GEBCO_2026 grid](https://www.gebco.net/data-products/gridded-bathymetry-data) has three cells with mixed or constrained depths (44) and 2,301 based on satellite gravity (40). None is classified as multibeam (11). The grids share source material.
* In the [NOAA analysis](https://noaa.maps.arcgis.com/home/item.html?id=4d7d925fc96d47d9ace970dd5040df0a) **18.26%** of that square is coloured. The higher density accounts for 17.55 percentage points. At **417** of the cell centres previously classed as gravity with zero source ID, the NOAA map is coloured. NOAA uses a higher class for three or more soundings per nominal 100 m cell or certain coverage footprints. The lower class usually means one or two soundings. The rendering is categorical and resampled.
* I checked the [separate MB3 multibeam layer](https://noaa.maps.arcgis.com/home/item.html?id=4f2d5a2a3b3d44179e23f7f060d0cf1f) using six zoom-11 tiles. Of 84,860 tile pixel centres in the overlap, 14,900 were in MB3. Of those, 14,741 coincided with the higher density colour in the first map, and 14,791 with either colour. This supports a multibeam component. The two NOAA maps are related.
* Fit a line to median coloured eastings in rows from 25 to 37 NM north of Howland and 14 to 21 NM east. The strip runs about **003°/183°**, with a median 5th-to-95th percentile width of 1.78 NM. At the latitude of the overlap centre, its approximate middle lies at **176.338° W**, 1.21 NM to the west. Fitting to higher-density pixels alone or to 26–34 NM north changes the estimated offset by less than 0.01 NM. These are descriptors of the map. The direction of travel and actual sensor track are unknown.

## What the archives establish

I have **not identified the vessel or retrieved raw returns for this strip**. In the [multibeam footprint service](https://gis.ngdc.noaa.gov/arcgis/rest/services/multibeam_footprints/MapServer/0) none of the eleven returned polygons or multipart records reaches the overlap at the requested simplification. HI-06-01 comes within about 0.14 NM of the edge. The simplification itself is 0.001° and could matter at that edge. A separate point query at the centre also gives no match. Nine surveys in the [line service](https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/multibeam_dynamic/MapServer) give a minimum line distance from the edge of 1.50 NM. Those two indexes have incomplete coverage by date and product.

I also checked the newer [NA175 expedition](https://nautiluslive.org/sites/default/files/documents/2025-09/NA175%20Expedition%20Summary%20%281%29.pdf). None of the ten bounding boxes for the [processed bathymetry image set](https://doi.org/10.60521/332722) reaches the square. The nearest box edge is about 73 NM away. That only tests the products listed in that set. Neither the coverage raster nor the absence of an index match distinguishes unpublished data, differences between inventories, or processing effects.

## How widely does the gap measure change?

| Area | GEBCO multibeam class | NOAA coloured area | Largest circle clear of NOAA pixel centres |
| --- | ---: | ---: | ---: |
| East E16 | 25.75% | 35.51% | 3.83 NM radius |
| East E32 | 0% | 10.90% | 6.54 NM |
| Midpoint square, 20 NM | 6.19% | 17.30% | 5.21 NM |
| Overlap, 12 NM | 0% | 18.26% | 3.48 NM |
| Earlier 6 NM radius disc near E16 | 0% | 20.58% | 2.80 NM |
| Southwest B26 | 70.13% | 58.02% | 4.63 NM |
| Northwest G2 | 10.70% | 5.37% | 9.72 NM |

The earlier disc near 1.283° N, 176.348° W has a coloured pixel at its centre. Within the 12 NM overlap, the largest circle without a NOAA coloured centre lies just east of the strip near 1.274° N, 176.262° W. This is an inventory result only. It does **not** justify moving a crash-location estimate there.

## Reproduce

Use the environment for [ISLAND](ISLAND.md), [SEABED](SEABED.md) and Matplotlib. GEBCO Bathymetric Compilation Group 2026 (2026), [The GEBCO_2026 Grid](https://doi.org/10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa). Thanks to NOAA, the IHO Data Centre for Digital Bathymetry, the University of New Hampshire and the Ocean Exploration Trust. Renderings and index queries used here were retrieved on December 13, 2026. Public services can change. Check the reported version hashes when repeating the analysis.

```sh
python3 seabed26.py --csv sources/seabed26.csv
python3 gaps26.py --csv sources/gaps26.csv
python3 chart26.py --output sources/chart26.png
```

[Grid comparison](seabed26.csv) and [service comparison](gaps26.csv). The 99 MB ZIP is read as a stream. The subset bytes were separately checked against a netCDF4 in-memory read of the full file. NOAA map pixels are sampled in a 3° field and a 1° enlargement with chart spacings 0.05 and 0.025 NM. The overlap fractions differ by under 0.002 percentage points. Circle radii measure distance to a pixel **centre** or a shape boundary and are maximized on those same meshes. Under the chart metric the finer mesh leaves up to about 0.018 NM of centre selection error in a fixed image. Registration, source resolution, rendering and coverage conventions can matter much more.
